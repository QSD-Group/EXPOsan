# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Native wet-feed HTG networks retaining common capacity, feed and TEA interfaces."""
from contextlib import contextmanager
from dataclasses import dataclass,replace
from uuid import uuid4
import math
import numpy as np
import biosteam as bst
import qsdsan as qs
from .._common import Feedstock,Economics,positive
from .._transport import create_feedstock_transport,physical_feeds
from .._thermal_system import ThermalResult,_market
from .markets import resolve_market,methane_credit_cases,adjusted_prices,price_sources
from .process_settings import HTGConfig,CEPCI_2020,source_assumptions,GASSNER,PNNL,MASUDA
from .chemicals import create_chemicals,GAS_IDS,FEED_FORMULAS,element_flow,ATOMIC
from .thermodynamics import HydrothermalProperties
from .equipment import audit_equipment
from .units import (WetPreparation,Pressurization,Recuperator,Conditioner,ProductCooler,
    SaltSeparator,HTGReactor,Letdown,GasLiquidSeparator,SulfurGuard,HydrogenPSA,
    WaterScrubber,GasDryer,MethaneMembrane,NitrogenRejection,ProductCompressor,OffgasBoiler)


@contextmanager
def local_cost_settings(economics):
    old_index,old_price=bst.CE,bst.PowerUtility.price
    try:
        bst.CE=economics.target_cepci;bst.PowerUtility.price=economics.electricity_buy_usd_kwh
        yield
    finally:bst.CE=old_index;bst.PowerUtility.price=old_price


class DisposalMixer(bst.Mixer):
    """Adiabatic CPA mixing at the minimum inlet pressure."""
    def _init(self,properties,**kwargs):self.properties=properties;super()._init(**kwargs)
    def _run(self):
        out=self.outs[0];out.mix_from(self.ins,energy_balance=False)
        if out.F_mass:
            h=sum(self.properties.enthalpy(s) for s in self.ins)
            out.T=self.properties.temperature_at_h(out,h)


@dataclass
class HTGResult(ThermalResult):
    """Native equipment snapshot with HTG thermodynamic and conversion diagnostics."""
    properties: object=None
    process_units: dict=None

    def tea(self,*,native_system=None,return_tea=False):
        from .tea import analyze
        return analyze(self,native_system=native_system,return_tea=return_tea)

    def to_qsdsan(self,factors=None,*,ID=None,avoided_disposal_kg_co2e_t=0.):
        if factors is None:
            return self.native_system, create_lca(self, ID=ID), self.native_streams
        from .lca import create_lca as create_inventory_lca
        return self.native_system,create_inventory_lca(self,factors,ID=ID,
            avoided_disposal_kg_co2e_t=avoided_disposal_kg_co2e_t),self.native_streams


def create_system(capacity_tpd,*,route=None,feedstock='food',config=None,economics=None,
                  characterization=None,markets=None,ID=None,cooling_price_usd_mj=0.,with_lca=True):
    """Build one route; capacity is operating wet metric tonnes/day.

    The comparison workflow already applies its 0.9 capacity convention before
    calling this factory. No second uptime or drying correction is applied here.
    """
    positive('capacity_tpd',capacity_tpd)
    c=config or HTGConfig(route=route or 'methane')
    if route is not None and route!=c.route:raise ValueError('route and HTGConfig.route disagree')
    f=Feedstock.from_name(feedstock,characterization=characterization) if isinstance(feedstock,str) else feedstock
    if not isinstance(f,Feedstock):raise TypeError('feedstock must be a named feed or common Feedstock')
    if economics is None:
        from ..pyrolysis.process_settings import existing_feed_price
        e=Economics.from_htl(feedstock_price_usd_t=existing_feed_price(f.name))
    else:e=economics
    if abs(e.target_cepci-CEPCI_2020)>1e-8:raise ValueError('HTG costs are normalized to 2020 USD, CEPCI 596.2')
    if e.engineering_fraction or e.contingency_fraction or e.site_development_usd_acre:
        raise ValueError('Generic capital adders duplicate the common TEA capital factors')
    thermo,composition=create_chemicals(f);properties=HydrothermalProperties(thermo.chemicals)
    # Gassner Table 4: four operators/shift at 20 MWth, 4.56 FTE per position,
    # salary 60000 USD/year (2006), scale exponent 0.7. Preserve common burden.
    # https://doi.org/10.1039/C0EE00629G
    import qsdsan as qs
    pce=qs.utils.tea_indices['PCEPI'];year_factor=pce[2020]/pce[2006]
    feed_lhv=sum(composition.get(k,0.)*float(thermo.chemicals[k].LHV or 0.)/thermo.chemicals[k].MW for k in FEED_FORMULAS)
    input_mw=feed_lhv*capacity_tpd*1000/24/3.6e6
    salary=4*4.56*60000*year_factor*(max(input_mw,.01)/20.)**.7
    e=replace(e,labor_usd_year=salary)
    tag=ID or 'htg_'+c.route+'_'+uuid4().hex[:8]
    streams={};units=[];named={}
    def stream(name,**kwargs):
        s=qs.SanStream(tag+'_'+name,thermo=thermo,**kwargs);streams[name]=s;return s
    def unit(cls,name,ins=(),outs=(),**kwargs):
        u=cls(tag+'_'+name,ins=ins,outs=outs,thermo=thermo,**kwargs);units.append(u);named[name]=u;return u
    agent=bst.UtilityAgent(tag+'_process_heat',thermo=thermo,N2=1.,phase='g',T=1400.,T_limit=330.,
        heat_transfer_efficiency=1.,heat_transfer_price=e.heat_buy_usd_mj/1000)
    base=dict(config=c,properties=properties,heating_agent=agent)
    feed=stream('feedstock',units='kg/hr',**{k:v*capacity_tpd*1000/24 for k,v in composition.items()})
    feed.price=e.feedstock_price_usd_t/1000
    hauled=stream('transported_feedstock');haul_surrogate=stream('feedstock_trans_surrogate')
    haul=create_feedstock_transport(tag+'_feedstock_transport',feed,e,out=hauled,surrogate=haul_surrogate)
    units.append(haul);named['feedstock_transport']=haul
    dilution=stream('dilution_water');slurry=stream('slurry')
    unit(WetPreparation,'wet_preparation',(hauled,dilution),slurry,**base)
    pressurized=stream('pressurized_slurry')
    unit(Pressurization,'feed_pump',slurry,pressurized,P=c.pressure_pa,properties=properties,heating_agent=agent)
    reactor_hot=stream('reactor_effluent');preheated=stream('preheated_slurry');recovered=stream('cooled_reactor_effluent')
    hx=unit(Recuperator,'recuperator',(pressurized,reactor_hot),(preheated,recovered),**base)
    salt_hot=stream('salt_separator_feed')
    unit(Conditioner,'salt_trim_heater',preheated,salt_hot,T=c.salt_temperature_k,**base)
    clean=stream('desalted_feed');brine=stream('hot_brine')
    salt=unit(SaltSeparator,'salt_separator',salt_hot,(clean,brine),**base)
    reactor_feed=stream('reactor_feed')
    conditioner=ProductCooler if c.temperature_k<c.salt_temperature_k else Conditioner
    unit(conditioner,'reactor_feed_conditioner',clean,reactor_feed,T=c.temperature_k,**base)
    reactor=unit(HTGReactor,'gasifier',reactor_feed,reactor_hot,**base)
    low=stream('letdown_effluent');cold=stream('separator_feed')
    unit(Letdown,'effluent_letdown',recovered,low,P=c.separation_pressure_pa,properties=properties)
    unit(ProductCooler,'product_cooler',low,cold,T=c.separation_temperature_k,**base)
    rawgas=stream('raw_gas',phase='g');aqueous=stream('aqueous_organics');solids=stream('unconverted_solids',phase='s')
    unit(GasLiquidSeparator,'gas_liquid_separator',cold,(rawgas,aqueous,solids),**base)
    cleangas=stream('sulfur_guarded_gas',phase='g');sulfur=stream('sulfur_residual')
    guard=unit(SulfurGuard,'product_sulfur_guard',rawgas,(cleangas,sulfur),**base)
    washed=stream('purified_wet_gas',phase='g');tail=stream('purification_residual')
    water_inputs=[aqueous];solid_inputs=[solids,sulfur];water_demand=[dilution]
    if c.route=='hydrogen':
        purifier=unit(HydrogenPSA,'hydrogen_PSA',cleangas,(washed,tail),**base)
        # Vacuum regeneration offgas is recompressed to the atmospheric burner.
        fuel=stream('burner_fuel',phase='g')
        unit(ProductCompressor,'tailgas_blower',tail,fuel,P=101325.,eta=.7,properties=properties,heating_agent=agent)
    elif c.methane_co2_removal=='water':
        wash=stream('scrubber_water');water_demand.append(wash)
        purifier=unit(WaterScrubber,'CO2_scrubber',(cleangas,wash),(washed,tail),**base)
        depressurized=stream('wash_water_letdown')
        unit(Letdown,'wash_water_letdown',tail,depressurized,P=101325.,properties=properties)
        fuel=stream('burner_fuel',phase='g');wash_waste=stream('spent_wash_water');wash_solids=stream('wash_solids')
        unit(GasLiquidSeparator,'solvent_degas',depressurized,(fuel,wash_waste,wash_solids),**base)
        water_inputs.append(wash_waste);solid_inputs.append(wash_solids)
    else:
        washed=cleangas;purifier=None
        fuel=stream('burner_fuel',phase='g')
    dry=stream('dry_product',phase='g');dryer_water=stream('dryer_condensate')
    unit(GasDryer,'product_dryer',washed,(dry,dryer_water),**base);water_inputs.append(dryer_water)
    membrane=None;bulk_membrane=None;nitrogen_psa=None
    if c.route=='methane':
        fuel_streams=[fuel]
        if c.methane_co2_removal=='membrane':
            bulk_product=stream('CO2_depleted_methane',phase='g');bulk_tail=stream('CO2_membrane_permeate',phase='g')
            bulk_membrane=unit(MethaneMembrane,'bulk_CO2_membrane',dry,(bulk_product,bulk_tail),bulk=True,**base)
            dry=bulk_product;fuel_streams.append(bulk_tail)
        polished=stream('polished_methane',phase='g');permeate=stream('membrane_permeate',phase='g')
        membrane=unit(MethaneMembrane,'light_gas_membrane',dry,(polished,permeate),**base)
        nitrogen_product=stream('nitrogen_rejected_methane',phase='g');nitrogen_tail=stream('nitrogen_rejection_tail',phase='g')
        nitrogen_psa=unit(NitrogenRejection,'nitrogen_rejection',polished,(nitrogen_product,nitrogen_tail),**base)
        dry=nitrogen_product;combined_fuel=stream('combined_burner_fuel',phase='g')
        unit(DisposalMixer,'fuel_mixer',(*fuel_streams,permeate,nitrogen_tail),combined_fuel,properties=properties)
        fuel=combined_fuel
    product=stream(c.route,phase='g')
    if c.product_pressure_pa> (1.8e6 if c.route=='hydrogen' else 101325.):
        unit(ProductCompressor,'delivery_compressor',dry,product,P=c.product_pressure_pa,eta=.75,properties=properties,heating_agent=agent)
    else:unit(Letdown,'product_delivery',dry,product,P=c.product_pressure_pa,properties=properties)
    coolbrine=stream('cooled_brine');lowbrine=stream('brine_disposal')
    unit(ProductCooler,'brine_cooler',brine,coolbrine,T=313.15,**base)
    unit(Letdown,'brine_letdown',coolbrine,lowbrine,P=101325.,properties=properties);water_inputs.append(lowbrine)
    air=stream('combustion_air',phase='g');stack=stream('stack',phase='g')
    boiler=unit(OffgasBoiler,'offgas_boiler',(fuel,air),stack,heated_units=list(units),**base)
    wastewater=stream('wastewater');solid_disposal=stream('solids_disposal',phase='s')
    unit(DisposalMixer,'wastewater_disposal',water_inputs,wastewater,properties=properties)
    unit(DisposalMixer,'solid_disposal',solid_inputs,solid_disposal,properties=properties)
    system=bst.System(tag,path=units,recycle=reactor_hot)
    system.operating_hours=e.operating_days*24
    with local_cost_settings(e):system.simulate()
    hours=system.operating_hours
    if markets is not None and set(markets)-{c.route}:raise ValueError('Unknown product market for '+c.route)
    market,inherited_proxy_replaced=resolve_market(c.route,product,markets,f.marketable_fraction)
    record=_market(product,market,hours,'H2' if c.route=='hydrogen' else 'CH4',2020)
    product.price=record['revenue_usd_year']/(product.F_mass*hours) if product.F_mass else 0.
    revenues={c.route:record['revenue_usd_year']}
    policy_cases={};selected_policy=None
    if c.route=='methane':
        saleable=record['marketed_kg_year']/(product.F_mass*hours) if product.F_mass else 0.
        policy_cases=methane_credit_cases(product,hours,c,saleable_fraction=saleable)
        selected_policy=policy_cases[c.rng_credit_case]
        # Tradable credits are taxable sales in the common native cash-flow
        # engine. They do not inflate commodity stream.price or after-tax credits.
        # https://www.osti.gov/servlets/purl/2439694 Section 3.1.3, Table 16
        revenues.update(RIN_credit=selected_policy['RIN_usd_year'],LCFS_credit=selected_policy['LCFS_usd_year'])
    # All imported and internally recovered heat use the same local agent.
    net_heating=sum(h.unit_duty for u in system.units for h in u.heat_utilities if h.agent and h.agent.isheating_agent)
    cooling=-sum(min(h.unit_duty,0.) for u in system.units for h in u.heat_utilities if h.agent and h.agent.iscooling_agent)
    power=float(system.power_utility.rate)
    catalyst_inventory=reactor.catalyst_kg
    # Gassner Section 4.4: one mol sulfur poisons one mol Ru (2 wt% Ru).
    # https://doi.org/10.1039/C0EE00629G
    incoming_sulfur=element_flow(reactor.ins[0])[4]
    poisoning_kg_h=incoming_sulfur*101.07/c.catalyst_ru_fraction if c.route=='methane' else 0.
    catalyst_kg_year=(catalyst_inventory/c.catalyst_lifetime_h+poisoning_kg_h)*hours
    catalyst_price=c.catalyst_price_usd_kg or 200*year_factor
    adsorbent=float((nitrogen_psa or purifier).design_results.get('Adsorbent inventory kg',0.))
    tsa_inventory=float(named['product_dryer'].design_results.get('TSA adsorbent inventory kg',0.))
    membrane_area=sum(m.design_results['Area'] for m in (membrane,bulk_membrane) if m is not None)
    inventory=dict(feedstock_kg=feed.F_mass*hours,water_kg=sum(s.F_mass for s in water_demand)*hours,
        electricity_import_kwh=max(power,0.)*hours,electricity_export_kwh=min(power,0.)*hours,
        heat_import_mj=max(net_heating,0.)/1000*hours,cooling_mj=cooling/1000*hours,
        residue_kg=solid_disposal.F_mass*hours,liquid_kg=wastewater.F_mass*hours,
        catalyst_kg=catalyst_kg_year,adsorbent_kg=adsorbent+tsa_inventory/5,
        membrane_m2=membrane_area/3,
        guard_media_kg=guard.removed_sulfur_kg_h*hours/c.sulfur_guard_capacity_kg_S_kg,
        biogenic_co2_kg=stack.imass['CO2']*hours)
    extras=dict(catalyst_replacement=catalyst_kg_year*catalyst_price,
        # Masuda Table 4: activated carbon=1.95 USD/kg; 2023 is an assumed quote
        # year because the table does not identify one. Price uncertainty retained.
        # https://doi.org/10.1039/D3RA05367A
        adsorbent_replacement=adsorbent*1.95*pce[2020]/pce[2023],
        guard_media=inventory['guard_media_kg']*c.sulfur_guard_price_usd_kg,
        # Gassner & Marechal Section 3.3.2: TSA adsorbent=9 USD/kg. 2004
        # is the cited handbook-year proxy; five-year replacement is a scenario.
        # https://doi.org/10.1016/j.biombioe.2009.08.004
        TSA_adsorbent_replacement=tsa_inventory/5*9*pce[2020]/pce[2004])
    if membrane is not None:
        # Gassner & Marechal Section 3.3.2: elements=54 USD/m2, 3-year life.
        # 1993 is the cited original publication year, used as a quote-year proxy.
        # https://doi.org/10.1016/j.biombioe.2009.08.004
        extras['membrane_replacement']=membrane_area*54*(CEPCI_2020/359.2)/3
    equipment=audit_equipment(system)
    notes=[
        'Mixed-waste component availability and relative reactivities are illustrative, not validated kinetic parameters.',
        'CPA mixture thermodynamics replaces ideal-gas equilibrium; hydrothermal binary/ionic speciation validation remains open.',
        'Minerals remain conserved inert Ash; salt-capture and brine-water scenarios do not predict individual salt solubilities.',
        'Canonical biochemical formulas contain no sulfur; missing feed sulfur characterization is not evidence of sulfur-free waste.',
        'Product sulfur guard is downstream; methane catalyst poisoning replacement is estimated separately, not assumed prevented.',
        'Methane water scrubbing is five crossflow contacts with once-through solvent; it is not Gassner countercurrent/Selexol optimization.',
        'The default methane train uses the published membrane alternative: cellulose-acetate bulk CO2 removal, polysulfone light-gas polishing, then conditional nitrogen rejection; water scrubbing remains an optional unoptimized configuration.',
        'Methane polishing uses finite-pressure differential permeation with pure-gas polysulfone data; mixed-gas performance and installed module quote need validation.',
        'Nitrogen-rich methane requires a separate CH4-adsorbing PSA scenario (90% recovery, 1 bar desorption and delivery recompression); its performance and transferred PSA cost are not validated.',
        'PSA purity/recovery are specifications; multicomponent breakthrough, adsorbent capacity and water drying need validation.',
        'PSA adsorbent replacement is one inventory per year; TSA replacement is one inventory per five years, both engineering scenarios.',
        'CPA water density at the methane reactor differs substantially from IAPWS-95; numerical closure does not establish property-model validity.',
        'High-pressure vessel correlations and Inconel-600 surrogate material require temperature-specific code/vendor qualification.',
        'A200 heat-equipment quotes apply to HTL aqueous CHG; transferring them to whole-waste streams is an explicit cost proxy.',
        'No HTL conversion train, biocrude product or HTL yield is included. Hydrogen uses a fixed DOE/NREL benchmark price; no hydrogen MSP is solved or reported.',
        'RNG RIN/LCFS cases assume pathway eligibility, transportation use and retained attributes; these conditions and regulatory CI are not verified for the mixed feed.',
        'RNG commodity sales and taxable tradable-credit revenue are separate. RIN rates use dated market quotes deflated to 2020 USD with one 20% trading discount; the historical PNNL LCFS rate is already net of that discount.',
        'Hydrogen commodity price excludes tax credits; the baseline cash flow has none. Optional exclusive 45V/45Z/45Q cash-flow scenarios are evaluated separately.',
        'Unconverted organics and scrubber wastewater cross the paid offsite boundary; no COD treatment-performance claim is made.',
        'The Masuda and Moghaddam supplements were not accessible; no parameter requiring those supplements is represented as verified.',
    ]
    if c.legacy_ignored:notes.append('Legacy drying/gas-allocation controls are ignored and recorded in config.legacy_ignored; gas composition is calculated by equilibrium.')
    design=dict(route=c.route,conversion_basis='Component availability plus CPA constrained Gibbs equilibrium',
        incoming_dry_kg_h=feed.F_mass-feed.imass['Water'],effective_wet_composition=composition,
        cooling_price_usd_mj=cooling_price_usd_mj,equilibrium=reactor.equilibrium,
        component_availability=reactor.availability,thermodynamic_model=properties.audit,
        thermodynamic_identity=properties.identity_check(),source_assumptions=source_assumptions()+price_sources(),
        gas_price_inputs_2020=adjusted_prices(),inherited_Henry_Hub_proxy_replaced=inherited_proxy_replaced,
        RNG_policy_cases=policy_cases,selected_RNG_policy_case=c.rng_credit_case if c.route=='methane' else None,
        water_property_validation=properties.water_reference_check(c.temperature_k,c.pressure_pa),
        product_quality={c.route:record['quality']},product_markets={c.route:record},
        marketable_product_kg_year=record['marketed_kg_year'],exported_energy_mj_year=record['quality']['hhv_mj_h']*hours,
        heat_recovered_mj_h=hx.recovered_kj_h/1000,offgas_heat_used_mj_h=boiler.useful_heat/1000,
        minimum_recuperator_approach_k=hx.profile_minimum_k,water_demand_kg_h=sum(s.F_mass for s in water_demand),
        catalyst_inventory_kg=catalyst_inventory,catalyst_replacement_kg_year=catalyst_kg_year,
        catalyst_poisoning_replacement_kg_h=poisoning_kg_h,
        catalyst_price_basis=dict(source=GASSNER,locator='Table 4, 200 USD/kg in 2006',price_2020=catalyst_price),
        labor_basis=dict(source=GASSNER,locator='Table 4',reference_year=2006,input_MW=input_mw,annual_salary_usd=salary),
        native_unit_count=len(system.units),legacy_parameters_ignored=c.legacy_ignored,
        product_target='H2' if c.route=='hydrogen' else 'CH4',comparison_ready=False)
    flows={name:{ch.ID:float(s.imass[ch.ID]) for ch in s.chemicals if s.imass[ch.ID]} for name,s in streams.items()}
    result=HTGResult('htg_'+c.route,f,e,capacity_tpd,equipment,flows,inventory,design,c.land_acres,
        revenues=revenues,extra_costs=extras,notes=notes,
        native_system=system,native_streams=streams,config=c,properties=properties,process_units=named)
    from .validation import review_system
    result.design['validation']=review_system(result)
    energy_in=sum(properties.enthalpy(s) for s in physical_feeds(system))
    energy_out=sum(properties.enthalpy(s) for s in system.products)
    process_heat=sum(h.unit_duty for u in system.units for h in u.heat_utilities)
    result.design['energy_audit_kj_h']=dict(material_enthalpy_in=energy_in,material_enthalpy_out=energy_out,
        process_heat=process_heat,electricity=system.power_utility.rate*3600,
        residual=result.design['validation']['energy_residual_kJ_h'],
        status='CPA formation+sensible+departure enthalpy closure; property accuracy screened separately')
    if with_lca:
        create_lca(result)
    return result


def create_lca(result, *, ID=None):
    """Link simulated streams and utilities after native TEA construction."""
    if ID is None and getattr(result, 'native_lca', None) is not None:
        return result.native_lca
    import qsdsan as qs
    from .._lca import gwp_dict, record_native_lca
    result._check_snapshot()
    _, tea = result.tea(return_tea=True)
    sys = result.native_system
    streams = result.native_streams
    lifetime = tea.duration[1] - tea.duration[0]
    tag = ID or sys.ID
    GWP = qs.ImpactIndicator.get_indicator('GWP') or qs.ImpactIndicator(
        'GWP', alias='GlobalWarmingPotential', method='GREET 2026 / ecoinvent / literature',
        category='environmental impact', unit='kg CO2-eq')
    feedstock_item = qs.StreamImpactItem(
        ID=tag+'_feedstock_item', linked_stream=streams['feedstock'],
        GWP=gwp_dict['avoided_landfill'])

    trans_feedstock_item = qs.StreamImpactItem(
        ID=tag+'_trans_feedstock_item', linked_stream=streams['feedstock_trans_surrogate'],
        functional_unit='tonne*km', GWP=gwp_dict['trans_feedstock'],
        flow_getter=lambda s: s.F_mass/1000*result.economics.feedstock_transport_distance_km)
    dilution_water_item = qs.StreamImpactItem(
        ID=tag+'_dilution_water_item', linked_stream=streams['dilution_water'],
        GWP=gwp_dict['process_water'])
    wastewater_item = qs.StreamImpactItem(
        ID=tag+'_wastewater_item', linked_stream=streams['wastewater'],
        GWP=gwp_dict['wastewater_mass'])
    solids_item = qs.StreamImpactItem(
        ID=tag+'_solids_item', linked_stream=streams['solids_disposal'],
        GWP=gwp_dict['solid_disposal'])
    # Offgas boiler burns biogenic process gas; stack CO2 is balanced by biomass uptake.
    stack_item = qs.StreamImpactItem(
        ID=tag+'_stack_item', linked_stream=streams['stack'], GWP=1.,
        flow_getter=lambda s: float(s.imass['CH4'])*gwp_dict['biogenic_methane'])
    product = streams[result.config.route]
    if result.config.route == 'methane':
        product_item = qs.StreamImpactItem(
            ID=tag+'_methane_item', linked_stream=product, functional_unit='MJ',
            flow_getter=lambda s: s.HHV/1000,
            GWP=-gwp_dict['avoided_natural_gas_supply'])
    else:
        product_item = qs.StreamImpactItem(
            ID=tag+'_hydrogen_item', linked_stream=product,
            flow_getter=lambda s: float(s.imass['H2']), GWP=-gwp_dict['avoided_H2_supply'])
    stream_items = [feedstock_item, trans_feedstock_item, dilution_water_item,
                    wastewater_item, solids_item, stack_item, product_item]
    if 'scrubber_water' in streams:
        scrubber_water_item = qs.StreamImpactItem(
            ID=tag+'_scrubber_water_item', linked_stream=streams['scrubber_water'],
            GWP=gwp_dict['process_water'])
        stream_items.append(scrubber_water_item)
    main_products = (product,)
    missing = []
    notes = ['Plant-gate gas product; downstream delivery/refueling excluded.',
             'Selected-product allocation excludes its own fossil-supply substitution.',
             'Ru/C supply uses the documented primary-Ru screening recipe.',
             'CCS requires linkage of the separately constructed capture and storage scenario.']

    e_item = qs.ImpactItem(ID=tag+'_e_item', functional_unit='kWh', GWP=gwp_dict['electricity'])
    steam_item = qs.ImpactItem(ID=tag+'_steam_item', functional_unit='MJ', GWP=gwp_dict['steam'])
    cooling_item = qs.ImpactItem(ID=tag+'_cooling_item', functional_unit='MJ', GWP=gwp_dict['cooling'])
    other_items = {
        e_item.ID: lambda: (sys.get_electricity_consumption()-sys.get_electricity_production())*lifetime,
        steam_item.ID: lambda: sys.get_heating_duty()/1000*lifetime,
        cooling_item.ID: lambda: sys.get_cooling_duty()/1000*lifetime,
    }

    from .._lca import inventory_from_result
    inventory = inventory_from_result(result)
    # Replacement catalysts, membranes and guard media have annual native design inventories.
    for name in ('catalyst_kg', 'hydrogen_PSA_adsorbent_kg', 'methane_PSA_adsorbent_kg',
                 'TSA_adsorbent_kg', 'membrane_m2', 'guard_media_kg'):
        if name not in inventory:
            continue
        record = inventory[name]
        material_item = qs.ImpactItem(
            ID=tag+'_'+name+'_item', functional_unit=record['unit'],
            GWP=gwp_dict[record['factor']])
        other_items[material_item.ID] = record['quantity']*lifetime
    # Replacement disposal is separate from fresh material supply; existing solid residuals retain their own haul.
    from .._lca import gwp_eol_case_bindings
    for name, factor in gwp_eol_case_bindings[result.technology].items():
        if name not in inventory:
            continue
        record = inventory[name]
        disposal_item = qs.ImpactItem(
            ID=tag+'_'+name+'_eol_item', functional_unit=record['unit'], GWP=gwp_dict[factor])
        other_items[disposal_item.ID] = record['quantity']*lifetime

    lca = qs.LCA(
        system=sys, lifetime=lifetime, indicators=(GWP,), simulate_system=False,
        uptime_ratio=sys.operating_hours/(365*24), **other_items)
    # Native discovery covers boundary streams; explicit entries retain selected internal streams.
    for item in stream_items:
        if item.linked_stream not in lca.lca_streams:
            lca.lca_streams.append(item.linked_stream)
    return record_native_lca(result, lca, main_products, missing=missing, notes=notes)
