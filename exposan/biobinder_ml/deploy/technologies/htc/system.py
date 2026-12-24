# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Connected HTC network and common financial/inventory snapshots."""
from dataclasses import dataclass, replace
from uuid import uuid4
import warnings
import re
import biosteam as bst
import qsdsan as qs
from .process_settings import HTCConfig, SHORT_TON_KG
from .feedstock_basis import FeedBasis, characterize_feed, blend_feeds
from .chemicals import create_thermo, feed_property_audit, SOLID_IDS
from .native import Heater, Condenser, Recuperator, ProcessWaterCenter, WaterDistribution, EnergyMixer
from .units import (WetGrinder,SlurryMixer,SlurryPump,HTCReactor,RestrictedFlash,
                    Dewatering,HydrocharDryer,GasCondensateSeparator,Pelletizer,CondensateConditioning)
from .equipment import audit_equipment, reference_benchmark, compare_reference_equipment
from .._common import Economics,positive
from .._capacity import dry_short_tpd_to_kg_h, operating_schedule, resolve_uptime_ratio
from .._thermal_system import ThermalResult,_market
from .._transport import create_feedstock_transport
from ..pyrolysis.process_settings import existing_feed_price


class HTCSystem(bst.System):
    """Scope the native cost index and restore global settings on every rerun."""
    def simulate(self,*args,**kwargs):
        old=bst.CE
        try:
            bst.CE=596.2
            return super().simulate(*args,**kwargs)
        finally:bst.CE=old


@dataclass
class HTCResult(ThermalResult):
    def tea(self,*,native_system=None,return_tea=False):
        if self.design.get('yield_model') == 'wang':
            from .wang_yields import analyze
        else:
            from .tea import analyze
        return analyze(self,native_system=native_system,return_tea=return_tea)

    def to_qsdsan(self,factors=None,*,ID=None,avoided_disposal_kg_co2e_t=0.):
        if factors is None:
            return self.native_system, create_lca(self, ID=ID), self.native_streams
        from .lca import create_lca as create_inventory_lca
        return self.native_system,create_inventory_lca(self,factors,ID=ID,
            avoided_disposal_kg_co2e_t=avoided_disposal_kg_co2e_t),self.native_streams


def create_system(capacity_tpd=None,*,dry_short_tpd=None,capacity_uptime_ratio=None,uptime_ratio=None,feedstock='food',recipe=None,
                  blend_basis='wet',feed_options=None,config=None,economics=None,markets=None,ID=None,
                  yield_model='wang',wang_options=None,with_lca=True):
    """Simulate online wet t/day OR nameplate dry US short t/day, never both.

    FeedBasis supplies an independently resolved feed. A recipe is resolved
    feed-by-feed. The comparison-driver legacy HTC remains opt-in separately.
    Uptime controls annual TEA/LCA hours only; the older capacity_uptime_ratio
    keyword is accepted as an alias for uptime_ratio.

    Wang's food-waste-anchored biochemical response and staged heat recovery
    are the defaults. Explicit wang_options override the screening assumptions.
    yield_model='k23' loads the archived conversion comparator.
    """
    if yield_model == 'wang':
        from .wang_yields import create_system as create_wang_system
        result = create_wang_system(capacity_tpd,dry_short_tpd=dry_short_tpd,
            capacity_uptime_ratio=capacity_uptime_ratio,uptime_ratio=uptime_ratio,
            feedstock=feedstock,recipe=recipe,blend_basis=blend_basis,feed_options=feed_options,
            config=config,economics=economics,markets=markets,ID=ID,wang_options=wang_options)
        if with_lca:
            create_lca(result)
        return result
    if yield_model not in ('k23','legacy_k23'):raise ValueError("yield_model must be 'wang' or explicit legacy 'k23'")
    if wang_options is not None:raise ValueError('wang_options requires yield_model=wang')
    from .legacy import create_k23_system
    result = create_k23_system(capacity_tpd,dry_short_tpd=dry_short_tpd,
        capacity_uptime_ratio=capacity_uptime_ratio,uptime_ratio=uptime_ratio,
        feedstock=feedstock,recipe=recipe,blend_basis=blend_basis,feed_options=feed_options,
        config=config,economics=economics,markets=markets,ID=ID)
    if with_lca:
        create_lca(result)
    return result


def _build_equipment_system(capacity_tpd=None,*,dry_short_tpd=None,capacity_uptime_ratio=None,uptime_ratio=None,
                  feedstock='food',recipe=None,blend_basis='wet',feed_options=None,
                  config=None,economics=None,markets=None,ID=None):
    """Shared equipment construction; conversion is supplied by its factory."""
    c=config or HTCConfig()
    if recipe is not None:
        basis=blend_feeds(recipe,basis=blend_basis,options=feed_options)
    elif isinstance(feedstock,FeedBasis):basis=feedstock
    else:basis=characterize_feed(feedstock,**(feed_options or {}))
    f=basis.feedstock;comp=basis.wet_composition
    solids=1-comp['Water']
    if (capacity_tpd is None)==(dry_short_tpd is None):raise ValueError('Specify exactly one of wet capacity_tpd and dry_short_tpd')
    if dry_short_tpd is not None:
        capacity_tpd=dry_short_tpd_to_kg_h(dry_short_tpd)*24/1000/solids
    positive('capacity_tpd',capacity_tpd)
    if economics is None:
        price=basis.feed_price_usd_wet_t
        canonical_name=basis.audit.get('canonical_feed_name',f.name)
        if price is None:price=existing_feed_price(canonical_name) if canonical_name in ('food','manure','sludge','green','fog') else None
        if price is None:raise ValueError('Custom measured feed requires explicit Economics/feed price')
        e=Economics.from_htl(feedstock_price_usd_t=price)
    else:e=economics
    selected_uptime=resolve_uptime_ratio(uptime_ratio,capacity_uptime_ratio)
    schedule=operating_schedule(selected_uptime,
        operating_days=e.operating_days if selected_uptime is None else None)
    e=replace(e,operating_days=schedule['operating_days'])
    if abs(e.target_cepci-596.2)>1e-9:raise ValueError('Use common 2020 USD CEPCI596.2')
    if e.engineering_fraction or e.contingency_fraction or e.site_development_usd_acre:
        raise ValueError('Additional capital factors duplicate the common financial framework')
    thermo=create_thermo(basis);tag=ID or 'htc_'+uuid4().hex[:8]
    pressure=c.pressure_pa or float(thermo.chemicals.Water.Psat(c.temperature_k))+c.gas_overpressure_pa
    if pressure<=float(thermo.chemicals.Water.Psat(c.temperature_k)):
        raise ValueError('Reactor pressure must exceed water saturation pressure')
    streams={};path=[];facilities=[];named={}
    def stream(name,**kwargs):
        s=qs.SanStream(tag+'_'+name,thermo=thermo,**kwargs);streams[name]=s;return s
    def unit(cls,name,ins,outs,facility=False,**kwargs):
        u=cls(tag+'_'+name,ins=ins,outs=outs,thermo=thermo,**kwargs)
        named[name]=u;(facilities if facility else path).append(u);return u
    agent=bst.UtilityAgent(tag+'_hot_oil_proxy',thermo=thermo,ThermalOil=1.,phase='l',
        T=c.heating_agent_temperature_k,T_limit=c.heating_agent_temperature_k-35.,heat_transfer_efficiency=1.,
        heat_transfer_price=e.heat_buy_usd_mj/1000)
    wet=capacity_tpd*1000/24;dry=wet*solids;hours=e.operating_days*24
    feed=stream('feedstock',units='kg/hr',**{k:v*wet for k,v in comp.items()})
    feed.price=e.feedstock_price_usd_t/1000
    hauled,haul=stream('transported_feedstock'),stream('haul_service')
    transport=create_feedstock_transport(tag+'_transport',feed,e,out=hauled,surrogate=haul)
    path.append(transport);named['feed_transport']=transport
    received=stream('received')
    unit(bst.StorageTank,'receiving',hauled,received,tau=8.,V_wf=.8,vessel_material='Stainless steel')
    grind_fraction=1.-basis.audit.get('wet_weights',{}).get('sludge',1. if f.name=='sludge' else 0.)
    ground=stream('ground_feed')
    unit(WetGrinder,'feed_grinder',received,ground,grind_fraction=grind_fraction if c.grind else 0.,heating_agent=agent)
    demand,slurry=stream('process_water_demand'),stream('slurry')
    mixer=unit(SlurryMixer,'slurry_mixer',(ground,demand),slurry,config=c,heating_agent=agent)
    pressurized=stream('pressurized_slurry')
    unit(SlurryPump,'slurry_pump',slurry,pressurized,P=pressure+c.preheater_pressure_drop_pa,config=c,heating_agent=agent)
    hot=stream('reactor_effluent');preheated=stream('preheated_slurry');cooled=stream('recovered_effluent')
    network_builder=globals().get('_wang_heat_network_builder')
    network=None
    if network_builder is not None:
        network=recovery=network_builder(unit,stream,pressurized,hot,preheated,cooled,c,agent)
    else:
        recovery=unit(Recuperator,'heat_recovery',(pressurized,hot),(preheated,cooled),dT=c.exchanger_approach_k)
        recovery.recovery_fraction=c.recovery_fraction
        recovery.cold_outlet_limit=c.preheater_max_temperature_k
    heated=stream('reactor_feed')
    heater=unit(Heater,'trim_heater',preheated,heated,T=c.temperature_k,rigorous=False,heating_agent=agent)
    # The6bar feed-preheater pressure budget is dissipated before reaction.
    @heater.add_specification(run=True)
    def set_reactor_pressure():heated.P=pressure
    reactor=unit(HTCReactor,'HTC_reactor',heated,hot,config=c,heating_agent=agent,pressure_pa=pressure)
    vap1,liq1=stream('flash1_vapor',phase='g'),stream('flash1_liquid')
    p1=float(thermo.chemicals.Water.Psat(c.temperature_k-50))
    unit(RestrictedFlash,'flash1',cooled,(vap1,liq1),config=c,heating_agent=agent,P=p1)
    vap2,liq2=stream('flash2_vapor',phase='g'),stream('flash2_liquid')
    unit(RestrictedFlash,'flash2',liq1,(vap2,liq2),config=c,heating_agent=agent,P=2e5)
    cooled_slurry=stream('cooled_slurry')
    unit(Heater,'slurry_cooler',liq2,cooled_slurry,T=313.15,rigorous=False,heating_agent=agent)
    cake,centrate=stream('hydrochar_cake'),stream('centrate')
    split={ID:(c.solids_capture if ID in SOLID_IDS else 0.) for ID in thermo.chemicals.IDs}
    unit(Dewatering,'dewatering',cooled_slurry,(cake,centrate),split=split,solids=SOLID_IDS,
        moisture_content=c.cake_moisture,strict_moisture_content=True,heating_agent=agent)
    dried,drying_vapor=stream('dried_hydrochar'),stream('dryer_vapor',phase='g')
    if network is None:
        unit(HydrocharDryer,'hydrochar_dryer',cake,(dried,drying_vapor),config=c,heating_agent=agent)
    else:
        network.build_dryer(unit,cake,(dried,drying_vapor))
    product=stream('hydrochar')
    unit(Heater,'product_cooler',dried,product,T=313.15,rigorous=False,heating_agent=agent)
    if c.pelletize:
        pellets=stream('pellets')
        unit(Pelletizer,'pelletizer',product,pellets,heating_agent=agent)
        product=pellets
    vapmix=stream('flash_vapor',phase='g')
    unit(EnergyMixer,'vapor_mixer',(vap1,vap2),vapmix)
    condensed=stream('cooled_flash_vapor')
    unit(Condenser,'vapor_condenser',vapmix,condensed,T=298.15,rigorous=False,heating_agent=agent)
    gas,condensate=stream('gas',phase='g'),stream('condensate')
    unit(GasCondensateSeparator,'gas_separator',condensed,(gas,condensate))
    recycle,purge=stream('condensate_recycle'),stream('condensate_purge')
    unit(bst.Splitter,'condensate_split',condensate,(recycle,purge),split=c.recycle_fraction)
    if c.recycle_fraction:
        conditioned=stream('conditioned_condensate')
        unit(CondensateConditioning,'condensate_conditioning',recycle,conditioned,config=c,heating_agent=agent)
        recycle=conditioned
    make_ro,make_pw=stream('makeup_RO_water'),stream('makeup_process_water')
    recycled_ro=stream('empty_recycled_RO_water')
    ro,supply,excess=stream('RO_water'),stream('water_supply'),stream('excess_water')
    pwc=unit(ProcessWaterCenter,'PWC',(recycled_ro,make_ro,recycle,make_pw),(ro,supply,excess),
        facility=True,makeup_water_streams=[],process_water_streams=[demand],process_water_price=e.water_usd_t/1000)
    pwc.heating_agent=agent
    unit(WaterDistribution,'water_distribution',supply,demand,facility=True)
    wastewater=stream('wastewater')
    # Shared biobinder boundary:aggregate residual water for paid offsite management.
    # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/biobinder/systems.py
    unit(EnergyMixer,'wastewater_disposal',(centrate,purge,excess),wastewater)
    if network is None or not network.use_explicit_execution_order:
        system=HTCSystem.from_units(tag,units=(*path,*facilities),operating_hours=hours)
    else:
        # Explicit execution order keeps terminal disposal/gas branches after
        # the coupled thermal loops rather than upstream of an inferred cycle.
        system=HTCSystem(tag,path=path,facilities=facilities,
            recycle=network.recycle_streams,operating_hours=hours)
    system.set_tolerance(mol=1e-7,rmol=1e-8,maxiter=200)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always');system.simulate()
    equipment=audit_equipment(system,named)
    market=_market(product,(markets or {}).get('hydrochar'),hours,None,2020)
    product.price=market['revenue_usd_year']/(product.F_mass*hours) if product.F_mass else 0.
    hu=[h for u in system.units for h in u.heat_utilities]
    heating=sum(max(h.duty,0) for h in hu)/1000;cooling=-sum(min(h.duty,0) for h in hu)/1000
    power=sum(u.power_utility.rate for u in system.units)
    treatment_volume=recycle.F_vol*hours
    inventory=dict(electricity_import_kwh=max(power,0)*hours,
        feedstock_kg=wet*hours,
        heat_import_mj=heating*hours,cooling_mj=cooling*hours,
        water_kg=(make_ro.F_mass+make_pw.F_mass)*hours,
        liquid_kg=wastewater.F_mass*hours,
        feed_transport_tkm=wet*hours/1000*e.feedstock_transport_distance_km,
        residue_kg=max(product.F_mass*hours-market['marketed_kg_year'],0.),
        biogenic_co2_kg=gas.imass['CO2']*hours,hydrogen_emission_kg=gas.imass['H2']*hours)
    flows={k:{ID:float(s.imass[ID]) for ID in thermo.chemicals.IDs if s.imass[ID]} for k,s in streams.items()}
    notes=[
        'PROVISIONAL:K26 final fitted scenario equations and coefficients are unavailable; no final-paper reproduction claimed.',
        'K23 Table5 lignin gas parameters are implemented literally; their fast gas formation conflicts with plotted behavior. Resolve before interpreting yields or IRR.',
        'K23 additive isothermal PFR/batch-equivalent comparator; nonstructural carbohydrates,unresolved organics,protein and lipid are retained unconverted. Wet-waste kinetics are not calibrated.',
        'Char CHO closure endmembers,density,Cp,aqueous residual speciation and unresolved feed formula are screening assumptions; measured ultimate/property calibration remains required.',
        'Pure-water flashes bypass all nonvolatile organics/solids; organic volatility and dissolved gases require validation. Condensate recycle does not represent untreated centrate recycling.',
        'HTC pressure-vessel costs use native material factors/design stress; ASME-temperature corrosion assessment and vendor quotes remain unresolved.',
        'Heat is an imported common utility service; no duplicate boiler capital or purchased methane is charged. D17 fired-heater plant is not reproduced.',
        'Offsite wastewater/unsold solid management, common staffing and other operating tariffs are screening financial assumptions.',
        'No incentives or avoided-disposal climate credits are assumed. Hydrochar is unpriced unless an explicit product market is supplied.',
    ]
    design=dict(scenario=c.kinetic_model,cost_year=2020,published_model_reproduced=False,comparison_ready=False,
        incoming_wet_kg_h=wet,incoming_dry_kg_h=dry,dry_short_tpd=dry*24/SHORT_TON_KG,
        nominal_dry_short_tpd=dry_short_tpd,
        capacity_uptime_ratio=schedule['uptime_ratio'],uptime_ratio=schedule['uptime_ratio'],
        operating_days=e.operating_days,operating_hours=hours,
        capacity_basis='Online nameplate feed; annual quantities use the common operating hours',
        feed_basis=basis.audit,wet_composition=dict(comp),dry_composition=basis.dry_composition,
        elemental_property_audit=feed_property_audit(basis,thermo),conversion=reactor.conversion_audit,
        reactor=dict(reactor.design_results),operating_temperature_C=c.temperature_k-273.15,
        operating_pressure_bar=pressure/1e5,solids_loading_actual=dry/slurry.F_mass,
        solids_loading_target=c.slurry_solids,residence_time_h=c.residence_time_h,
        residence_interpretation='Isothermal PFR/batch-equivalent holding time; no CSTR solution',
        heat_recovered_mj_h=float(recovery.total_heat_transfer)/1000,
        product_quality={'hydrochar':market['quality']},product_markets={'hydrochar':market},
        marketable_product_kg_year=market['marketed_kg_year'],
        exported_energy_mj_year=market['quality']['hhv_mj_h']*hours if market['marketed_kg_year'] else 0.,
        cooling_price_usd_mj=0.,cooling_price_basis='Common cooling tariff unresolved; duty retained for LCA and disclosure',
        D17_reference=reference_benchmark(),
        native_warnings=list(dict.fromkeys(re.sub(r'\x1b\[[0-9;]*m','',str(w.message)) for w in caught)),
        process_units={k:dict(u.design_results) for k,u in named.items()},
        recycle_basis='Restricted-flash condensate only;centrate fully purged to offsite WWT',
        source_assumptions=notes)
    result=HTCResult('htc_composition_resolved',f,e,capacity_tpd,equipment,flows,inventory,design,c.land_acres,
        revenues={'hydrochar':market['revenue_usd_year']},
        extra_costs={'recycle_water_treatment':treatment_volume*(c.treatment_usd_m3 or 0.)},
        notes=notes,native_system=system,native_streams=streams,config=c)
    from .validation import review_system
    design['D17_equipment_comparison']=compare_reference_equipment(result)
    areas=('Feedstock processing','HTC process','Upgrading/finishing','Disposal','OSBL/others')
    design['installed_cost_by_area']={area:sum(row['installed_usd'] for row in equipment if row['area']==area) for area in areas}
    design['validation']=review_system(result)
    design['energy_audit_kj_h']=dict(boundary_residual=design['validation']['overall_energy_residual_kJ_h'],
        heat_import=heating*1000,cooling=cooling*1000,shaft_power=power*3600,
        internal_heat_recovered=float(recovery.total_heat_transfer))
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
        ID=tag+'_trans_feedstock_item', linked_stream=streams['haul_service'],
        functional_unit='tonne*km', GWP=gwp_dict['trans_feedstock'],
        flow_getter=lambda s: s.F_mass/1000*result.economics.feedstock_transport_distance_km)
    ro_water_item = qs.StreamImpactItem(
        ID=tag+'_makeup_RO_water_item', linked_stream=streams['makeup_RO_water'],
        GWP=gwp_dict['process_water'])
    process_water_item = qs.StreamImpactItem(
        ID=tag+'_process_water_item', linked_stream=streams['makeup_process_water'],
        GWP=gwp_dict['process_water'])
    wastewater_item = qs.StreamImpactItem(
        ID=tag+'_wastewater_item', linked_stream=streams['wastewater'],
        GWP=gwp_dict['wastewater_mass'])
    # Biogenic CO2 release and biomass uptake balance within the comparison boundary.
    gas = streams['gas']
    gas_item = qs.StreamImpactItem(
        ID=tag+'_gas_item', linked_stream=gas, GWP=1.,
        flow_getter=lambda s: float(s.imass['CH4'])*gwp_dict['biogenic_methane']
            if 'CH4' in s.chemicals.IDs else 0.)
    hydrochar = streams.get('pellets', streams['hydrochar'])
    saleable = (result.design['marketable_product_kg_year']/(hydrochar.F_mass*result.hours)
                if hydrochar.F_mass else 0.)
    # Main-product allocation excludes the hydrochar displacement item.
    hydrochar_item = qs.StreamImpactItem(
        ID=tag+'_hydrochar_item', linked_stream=hydrochar, functional_unit='MJ',
        flow_getter=lambda s: s.HHV/1000*saleable, GWP=-gwp_dict['avoided_boiler_fuel'])
    stream_items = (feedstock_item, trans_feedstock_item, ro_water_item,
        process_water_item, wastewater_item, gas_item, hydrochar_item)
    main_products = (hydrochar,)
    missing = []
    notes = ['Hydrochar product CI excludes its own fuel-displacement credit.',
             'Sold hydrochar displaces residual-oil supply by HHV; equal 80% boiler efficiencies assumed; own credit excluded from product CI.',
             'Generic industrial wastewater treatment is characterized on wet mass; COD-specific refinement remains available.']

    e_item = qs.ImpactItem(ID=tag+'_e_item', functional_unit='kWh', GWP=gwp_dict['electricity'])
    steam_item = qs.ImpactItem(ID=tag+'_steam_item', functional_unit='MJ', GWP=gwp_dict['steam'])
    cooling_item = qs.ImpactItem(ID=tag+'_cooling_item', functional_unit='MJ', GWP=gwp_dict['cooling'])
    other_items = {
        e_item.ID: lambda: (sys.get_electricity_consumption()-sys.get_electricity_production())*lifetime,
        steam_item.ID: lambda: sys.get_heating_duty()/1000*lifetime,
        cooling_item.ID: lambda: sys.get_cooling_duty()/1000*lifetime,
    }

    unsold_hydrochar_item = qs.ImpactItem(
        ID=tag+'_unsold_hydrochar_item', functional_unit='kg', GWP=gwp_dict['solid_disposal'])
    other_items[unsold_hydrochar_item.ID] = lambda: hydrochar.F_mass*(1-saleable)*sys.operating_hours*lifetime
    lca = qs.LCA(
        system=sys, lifetime=lifetime, indicators=(GWP,), simulate_system=False,
        uptime_ratio=sys.operating_hours/(365*24), **other_items)
    # Native discovery covers boundary streams; explicit entries retain selected internal streams.
    for item in stream_items:
        if item.linked_stream not in lca.lca_streams:
            lca.lca_streams.append(item.linked_stream)
    return record_native_lca(result, lca, main_products, missing=missing, notes=notes)
