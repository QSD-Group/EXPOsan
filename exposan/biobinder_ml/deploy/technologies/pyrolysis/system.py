# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Build paired pyrolysis systems on the common wet-feed and financial basis."""
from dataclasses import dataclass, replace, asdict
from uuid import uuid4
import warnings
import numpy as np
import biosteam as bst
import qsdsan as qs
from .._common import Feedstock, Economics, positive
from .._transport import create_feedstock_transport
from .._thermal_system import ThermalResult, _market, _native_cost_metadata
from .._thermal_basis import default_product_markets
from .process_settings import (PyrolysisConfig, CEPCI_2020, GAL, operating_prices,
                               labor_basis, existing_feed_price, bio_oil_market)
from .chemicals import create_chemicals
from .equipment import cost_audit, EXCLUDED_ITEMS
from .incentives import liquid_rin_revenues
from .scrubber import SprayTowerFGD, ScrubberConfig
from .units import (FeedDryer, Conversion, Quench, OilFilter, OilStorage, Upgrading,
    HeavySplit, Hydrocracking, ProductFinishing, HydrogenPlant, HydrogenDistribution,
    HeatRecovery, BalanceOfPlant, ProductStorage, WaterDistribution, InventoryMaterials,
    ProcessWaterCenter, SteamDrivers, elements, net_h)


class PyrolysisSystem(bst.System):
    """Keep native reruns on the 2020 cost basis without changing global settings."""
    def simulate(self,*args,**kwargs):
        old_ce=bst.CE
        old_price=bst.stream_utility_prices.get('Process water')
        try:
            bst.CE=CEPCI_2020
            bst.stream_utility_prices['Process water']=operating_prices()['process_water']['price_2020']
            return super().simulate(*args,**kwargs)
        finally:
            bst.CE=old_ce
            if old_price is None:bst.stream_utility_prices.pop('Process water',None)
            else:bst.stream_utility_prices['Process water']=old_price


@dataclass
class PyrolysisResult(ThermalResult):
    """Native system plus reproducible, validated TEA/LCA inventory snapshots."""

    def tea(self, *, native_system=None, return_tea=False):
        from .tea import analyze
        return analyze(self, native_system=native_system, return_tea=return_tea)

    def to_qsdsan(self, factors=None, *, ID=None, avoided_disposal_kg_co2e_t=0.):
        if factors is None:
            return self.native_system, create_lca(self, ID=ID), self.native_streams
        from .lca import create_lca as create_inventory_lca
        self._check_snapshot()
        return self.native_system, create_inventory_lca(self, factors, ID=ID,
            avoided_disposal_kg_co2e_t=avoided_disposal_kg_co2e_t), self.native_streams


def create_system(capacity_tpd, *, feedstock='food', config=None, economics=None,
                  characterization=None, markets=None, ID=None, with_lca=True):
    """Return a PyrolysisResult; capacity is wet metric tonnes/operating day.

    ``economics`` retains the common financing, utility tariffs and feed price.
    Report labor/material/disposal bases replace only plant operating inputs.
    """
    positive('capacity_tpd', capacity_tpd)
    c = config or PyrolysisConfig()
    f = Feedstock.from_name(feedstock, characterization=characterization) if isinstance(feedstock,str) else feedstock
    if not isinstance(f, Feedstock): raise TypeError('feedstock must be a named feed or Feedstock')
    e = economics or Economics.from_htl(feedstock_price_usd_t=existing_feed_price(f.name))
    if abs(e.target_cepci-CEPCI_2020) > 1e-8:
        raise ValueError('Equipment and operating costs must share the fixed 2020 USD basis (CEPCI 596.2)')
    if e.engineering_fraction or e.contingency_fraction or e.site_development_usd_acre:
        raise ValueError('Additional generic capital adders would duplicate the common HTL capital factors')
    prices = operating_prices()
    thermo,composition,pyro,hydro = create_chemicals(f,c)
    dry = capacity_tpd*1000/24*(1-composition['Water'])
    e = replace(e, water_usd_t=prices['process_water']['price_2020']*1000,
        residue_disposal_usd_t=prices['ash_disposal']['price_2020']*1000,
        liquid_disposal_usd_t=0.)
    tag = ID or 'pyrolysis_'+c.scenario+'_'+uuid4().hex[:8]
    streams, path, facilities, named = {}, [], [], {}
    def stream(name,**kwargs):
        cls=bst.Stream if kwargs.pop('native',False) else qs.SanStream
        s = cls(tag+'_'+name, thermo=thermo, **kwargs)
        streams[name] = s
        return s
    def unit(cls,name,ins=(),outs=(),facility=False,**kwargs):
        u = cls(tag+'_'+name,ins=ins,outs=outs,thermo=thermo,**kwargs)
        (facilities if facility else path).append(u); named[name] = u
        return u
    agent = bst.UtilityAgent(tag+'_process_heat', thermo=thermo, N2=1., phase='g',
        T=1400., T_limit=350., heat_transfer_efficiency=1.,
        heat_transfer_price=e.heat_buy_usd_mj/1000)
    feed = stream('feedstock', units='kg/hr',
                  **{k:v*capacity_tpd*1000/24 for k,v in composition.items()})
    feed.price = e.feedstock_price_usd_t/1000
    hauled,haul_surrogate = stream('transported_feedstock'),stream('feedstock_trans_surrogate')
    haul = create_feedstock_transport(tag+'_feedstock_transport',feed,e,out=hauled,surrogate=haul_surrogate)
    path.append(haul); named['feedstock_transport'] = haul
    dried,vapor = stream('dried_feed'),stream('dryer_vapor',phase='g')
    dryer = unit(FeedDryer,'dryer',hauled,(dried,vapor),config=c,heating_agent=agent)
    condensable,char,gas = stream('pyrolysis_vapors',native=True,phase='g'),stream('char',phase='s'),stream('pyrolysis_gas',phase='g')
    reactor = unit(Conversion,'conversion',dried,(condensable,char,gas),
                   config=c,yields=pyro,composition=composition,heating_agent=agent)
    crude,tail = stream('quenched_oil'),stream('quench_tail',phase='g')
    unit(Quench,'quench',(condensable,gas),(crude,tail),config=c,reactor=reactor,heating_agent=agent)
    filtered,retentate = stream('filtered_oil'),stream('filter_retentate')
    unit(OilFilter,'filter',crude,(filtered,retentate),config=c,reactor=reactor)
    oil = stream('bio_oil')
    unit(OilStorage,'oil_storage',filtered,oil,config=c)
    water_inputs, solids_inputs, process_reactors, demands = [], [], [], []
    recovered_water = stream('reformer_condensate')
    if c.scenario == 'hydrotreated':
        ht_h2,hck_h2 = stream('hydrotreater_hydrogen',phase='g'),stream('hydrocracker_hydrogen',phase='g')
        sulfide = stream('sulfiding_agent')
        upgraded,ww,htgas = stream('hydrotreated_oil'),stream('hydrotreater_water'),stream('hydrotreater_gas',phase='g')
        upgrading = unit(Upgrading,'upgrading',(oil,ht_h2,sulfide),(upgraded,ww,htgas),
                          config=c,yields=hydro,heating_agent=agent)
        process_reactors.append(upgrading); demands.extend((ht_h2,hck_h2)); water_inputs.append(ww)
        light,heavy = stream('light_hydrotreated_oil'),stream('heavy_hydrotreated_oil')
        heavy_split=unit(HeavySplit,'heavy_split',upgraded,(light,heavy),heating_agent=agent,enabled=c.include_hydrocracking,cutoff_c=c.diesel_end_temperature_c)
        cracked,crackwater,crackgas = stream('hydrocracked_oil'),stream('hydrocracker_water'),stream('hydrocracker_gas',phase='g')
        if c.include_hydrocracking:
            hck = unit(Hydrocracking,'hydrocracking',(heavy,hck_h2),(cracked,crackwater,crackgas),config=c,heating_agent=agent)
            hck.high_temperature_service = True; process_reactors.append(hck)
            water_inputs.append(crackwater)
        else:
            # No heavy fraction or H2 demand is generated when bypassed.
            pass
        gasoline,diesel = stream('gasoline'),stream('diesel')
        unit(ProductFinishing,'finishing',(light,cracked),(gasoline,diesel),heating_agent=agent,heavy_split=heavy_split,cutoff_c=c.gasoline_cut_temperature_c)
        upgrading_gas = stream('upgrading_offgas',phase='g')
        unit(bst.Mixer,'upgrading_gas_mixer',(htgas,crackgas),upgrading_gas)
        to_reforming,to_burner = stream('offgas_to_reformer',phase='g'),stream('offgas_to_burner',phase='g')
        unit(bst.Splitter,'offgas_split',upgrading_gas,(to_reforming,to_burner),split=c.upgrading_gas_reformed_fraction)
        gasmix = stream('reformer_offgas',phase='g')
        unit(bst.Mixer,'offgas_mixer',(tail,to_reforming),gasmix)
        ng,steam,h2,psatail = stream('natural_gas',phase='g'),stream('reformer_water'),stream('hydrogen_supply',phase='g'),stream('PSA_tail',phase='g')
        hplant = unit(HydrogenPlant,'hydrogen_plant',(gasmix,ng,steam),(h2,psatail,recovered_water),
            facility=True,config=c,demands=demands,heating_agent=agent)
        hplant.high_temperature_service = True; process_reactors.append(hplant)
        unit(HydrogenDistribution,'hydrogen_distribution',h2,(ht_h2,hck_h2),facility=True)
        driver_water,driver_vent = stream('steam_driver_makeup'),stream('steam_driver_vent',phase='g')
        drivers = unit(SteamDrivers,'steam_drivers',driver_water,driver_vent,facility=True,
                       hydrogen_plant=hplant,heating_agent=agent)
        unit(ProductStorage,'product_storage',facility=True,config=c,gasoline=gasoline,diesel=diesel,sulfur=sulfide)
        fuelgas = stream('combined_burner_gas',phase='g')
        fg = unit(bst.Mixer,'fuelgas_mixer',(psatail,to_burner),fuelgas,facility=True)
        fg.network_priority = 1
        products = ('gasoline','diesel')
        water_demands = [steam,driver_water]
    else:
        fuelgas = tail
        products = ('bio_oil',)
        water_demands = []
    air,stack,ash = stream('combustion_air',phase='g'),stream('stack_gas',phase='g'),stream('combustor_ash',phase='s')
    raw_stack = stream('raw_flue_gas',phase='g') if c.flue_gas_desulfurization else stack
    thermal_units = list(path)+([hplant,drivers] if c.scenario == 'hydrotreated' else [])
    recovery = unit(HeatRecovery,'heat_recovery',(char,retentate,fuelgas,air),(raw_stack,ash),
        facility=True,config=c,process_units=thermal_units,reactor=reactor,heating_agent=agent)
    solids_inputs.append(ash)
    scrubber = None
    if c.flue_gas_desulfurization:
        scrubber_water = stream('scrubber_water')
        scrubber_lime = stream('scrubber_lime',phase='s',price=prices['scrubber_lime']['price_2020'])
        scrubber_air = stream('scrubber_oxidation_air',phase='g')
        scrubber_purge = stream('scrubber_slurry')
        scrubber = unit(SprayTowerFGD,'flue_gas_scrubber',
            (raw_stack,scrubber_water,scrubber_lime,scrubber_air),(stack,scrubber_purge),
            facility=True,config=ScrubberConfig(**(c.scrubber_options or {})),heating_agent=agent)
        scrubber.network_priority = recovery.network_priority+.1
        water_demands.append(scrubber_water)
        solids_inputs.append(scrubber_purge)
    cw,evap,blowdown = stream('cooling_makeup'),stream('cooling_evaporation',phase='g'),stream('cooling_blowdown')
    bop = unit(BalanceOfPlant,'balance_of_plant',cw,(evap,blowdown),facility=True,
        config=c,process_units=thermal_units+[recovery]+([scrubber] if scrubber is not None else []),reactor=reactor,heating_agent=agent)
    water_demands.append(cw); water_inputs.append(blowdown)
    materials,spent = stream('consumables'),stream('spent_materials',phase='s')
    im = unit(InventoryMaterials,'materials',materials,spent,facility=True,
        config=c,operating_hours=e.operating_days*24,reactors=process_reactors,bop=bop,
        boiler_water_streams=[streams[name] for name in ('reformer_water','steam_driver_makeup') if name in streams])
    im.network_priority = 4
    solids_inputs.append(spent)
    make_ro,make_pw,recycle_pw = stream('makeup_RO_water'),stream('makeup_process_water'),stream('recycled_process_water')
    supply,ro,excess = stream('process_water_supply'),stream('RO_water'),stream('excess_water')
    pwc = unit(ProcessWaterCenter,'PWC',(recovered_water,make_ro,recycle_pw,make_pw),(ro,supply,excess),
        facility=True,makeup_water_streams=[],process_water_streams=water_demands,
        process_water_price=prices['process_water']['price_2020'])
    pwc.network_priority = 5
    # RO water in excess is eligible process water; distribute all demand
    # streams through the native PWC instead of treating each as a fresh feed.
    if c.scenario == 'bio_oil': water_demands.append(stream('unused_reformer_water'))
    unit(WaterDistribution,'water_distribution',supply,water_demands,facility=True)
    wastewater,solids = stream('wastewater'),stream('solids_disposal',phase='s')
    water_inputs.append(excess)
    # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/biobinder/systems.py
    # WWdisposalMixer and SolidsDisposalMixer define the offsite waste boundary.
    wwunit = unit(qs.sanunits.Mixer,'WWdisposalMixer',water_inputs,wastewater,facility=True,init_with='SanStream')
    solidsunit = unit(qs.sanunits.Mixer,'SolidsDisposalMixer',solids_inputs,solids,facility=True,init_with='SanStream')
    ordered = sorted(facilities[:-2],key=lambda u:u.network_priority)+[wwunit,solidsunit]
    system = PyrolysisSystem(tag,path=path,facilities=ordered)
    system.operating_hours = e.operating_days*24
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        system.simulate()
    if c.scenario=='hydrotreated':
        streams.update(upgrading.stage_streams)
    equipment = []
    for u in system.cost_units:
        if hasattr(u,'appendix_items'): equipment.extend(cost_audit(u))
        else:
            for name,value in u.installed_costs.items():
                equipment.append(dict(name=u.ID+': '+name,owner=u.ID,installed_usd=float(value),
                    purchase_usd=float(u.purchase_costs[name]),target_year=2020,
                    source_cost_audit=u.cost_metadata() if isinstance(u,SprayTowerFGD) else _native_cost_metadata(u,name),
                    source=u.cost_metadata()['source'] if isinstance(u,SprayTowerFGD) else 'https://biosteam.readthedocs.io/en/latest/API/units/index.html'))
    hours = system.operating_hours
    # NREL/TP-6A20-62548 section 6.5.7.1 scales integrated staffing with
    # physical annual fuel gallons, independently of prices or marketability.
    # https://docs.nlr.gov/docs/fy15osti/62548.pdf
    annual_fuel_gallons = (sum(float(streams[name].F_vol)*hours/GAL
                              for name in ('gasoline', 'diesel'))
                          if c.scenario == 'hydrotreated' else None)
    labor = labor_basis(dry, scenario=c.scenario,
                        annual_fuel_gallons=annual_fuel_gallons)
    e = replace(e, labor_usd_year=labor['annual_salary_usd'],
                labor_burden=labor['labor_burden'])
    fuel_price_audit={};bio_oil_price_audit={}
    if isinstance(markets,str):
        if markets!='saf' or c.scenario!='hydrotreated':
            raise ValueError("The 'saf' market option applies only to hydrotreated gasoline/diesel")
        from .process_settings import saf_fuel_markets
        markets,fuel_price_audit=saf_fuel_markets(streams,f.marketable_fraction)
    if markets is None:
        if c.scenario == 'bio_oil':
            market,bio_oil_price_audit=bio_oil_market(f.marketable_fraction)
            markets={'bio_oil':market}
        else:
            markets=default_product_markets(products,2020,f.marketable_fraction)
    if set(markets)-set(products): raise ValueError('Unknown product markets for this scenario')
    market_results = {name:_market(streams[name],markets.get(name),hours,None,2020) for name in products}
    for name,record in market_results.items():
        record['quality']['molecular_speciation']='Appendix F molecular components; no bulk product surrogate'
        mass = streams[name].F_mass*hours
        streams[name].price = record['revenue_usd_year']/mass if mass else 0.
    rin_policy = liquid_rin_revenues(streams, hours, c, market_results)
    power = sum(float(u.power_utility.rate) for u in system.units)
    heat = sum(float(hu.duty) for u in system.units for hu in u.heat_utilities
               if hu.agent and hu.agent.isheating_agent)/1000
    cooling = -sum(float(hu.duty) for u in system.units for hu in u.heat_utilities
                   if hu.agent and hu.agent.iscooling_agent)/1000
    inventory = dict(feedstock_kg=feed.F_mass*hours,electricity_import_kwh=max(power,0.)*hours,
        heat_import_mj=max(heat,0.)*hours,cooling_mj=max(cooling,0.)*hours,
        water_kg=(make_ro.F_mass+make_pw.F_mass)*hours,
        natural_gas_kg=streams['natural_gas'].F_mass*hours if 'natural_gas' in streams else 0.,
        residue_kg=solids.F_mass*hours,liquid_kg=wastewater.F_mass*hours,
        biogenic_co2_kg=stack.imass['CO2']*hours,
        methane_emission_kg=stack.imass['CH4']*hours,
        sulfur_dioxide_kg=stack.imass['SO2']*hours)
    inventory['electricity_export_kwh'] = min(power,0.)*hours
    component_prices = dict(StabilizerCatalyst='stabilizer_catalyst',HydrotreaterCatalyst='hydrotreater_catalyst',
        HydrocrackerCatalyst='hydrocracker_catalyst',CoolingChemicals='cooling_chemicals',BoilerChemicals='boiler_chemicals')
    extras = {key:float(materials.imass[chem])*hours*prices[key]['price_2020'] for chem,key in component_prices.items()}
    for chem,key in component_prices.items(): inventory[key+'_kg'] = float(materials.imass[chem])*hours
    extras['natural_gas'] = inventory['natural_gas_kg']*prices['natural_gas']['price_2020']
    if scrubber is not None:
        inventory['scrubber_lime_kg'] = scrubber_lime.F_mass*hours
        extras['scrubber_lime'] = inventory['scrubber_lime_kg']*prices['scrubber_lime']['price_2020']
    inventory['sulfiding_agent_kg'] = streams['sulfiding_agent'].F_mass*hours if 'sulfiding_agent' in streams else 0.
    extras['sulfiding_agent'] = inventory['sulfiding_agent_kg']*prices['sulfiding_agent']['price_2020']
    hydrogen = streams['hydrogen_supply'].F_mass if 'hydrogen_supply' in streams else 0.
    extras['hydrogen_plant_catalysts'] = hydrogen*hours*prices['hydrogen_catalysts']['price_2020']
    # PNNL-19009 Table 2-3 specifies H2-plant catalyst expense per H2 throughput, not a
    # physical mass. LCA requires a separate factor per kg hydrogen supplied.
    inventory['hydrogen_catalyst_basis_kg_H2'] = hydrogen*hours
    fossil_carbon = 0.
    for name in ('natural_gas','sulfiding_agent'):
        if name in streams: fossil_carbon += float(elements(streams[name])[0])*hours
    fossil_co2 = fossil_carbon*thermo.chemicals.CO2.MW
    inventory['biogenic_co2_kg'] = max(inventory['biogenic_co2_kg']-fossil_co2,0.)
    inventory['fossil_co2_kg'] = fossil_co2
    extras['wastewater_volume'] = wastewater.F_vol*hours*prices['wastewater_disposal']['price_2020']
    flows = {k:{ch.ID:float(s.imass[ch.ID]) for ch in thermo.chemicals if s.imass[ch.ID]} for k,s in streams.items()}
    notes = [
        'PNNL wood design-point calibration is extrapolated to biochemical waste feeds; waste-specific measured yields/properties remain necessary.',
        'Upgrading is an element-constrained F-6 molecular yield model: Appendix C overall yields and hydrogen uptake are inconsistent, and reported targets are not silently renormalized.',
        'Molecular shortcut-column cuts and HHV price proxies do not establish fuel certification or buyer acceptance.',
        'Catalyst packed density, dosing rates, storage time, staffing scaling and air-cooling fraction are explicit engineering scenarios.',
        'Dryer cost uses the native DrumDryer correlation; milling/contaminant removal are outside the PNNL conversion-plant equipment boundary.',
        'Wastewater and ash use the biobinder offsite-disposal boundary; aerobic WWT capital is excluded.',
        'H2-plant catalyst expense follows PNNL-19009 Table 2-3: 0.044 USD/1000 scf H2 (2008), escalated to 2020 with PCEPI.',
        'Hydrogen PSA recoveries follow the report basis; gas partition, steam-driver efficiency and transfer to waste feeds require independent validation.',
        'F-3 omits oligomer Cp/transport data; analogue estimates and ideal liquid activity coefficients require sensitivity review.',
        'F-3 cellobiose Psat and printed normal Tb are inconsistent; the printed correlation is retained and audited.',
        'Native column key recoveries/reflux and equal mild-reaction branch extents are explicit assumptions, not measured report parameters.',
        'Feed sulfur is uncharacterized unless a measured CHONS ultimate analysis is specified.',
    ]
    design = dict(scenario=c.scenario,cost_year=2020,conversion_basis='PNNL Table 5/Appendix C constrained yield calibration at 500 C',
        conversion_source=c.calibration_source or prices['process_water']['source'],incoming_wet_kg_h=feed.F_mass,incoming_dry_kg_h=dry,
        effective_wet_composition=dict(composition),pyrolysis_calibration=pyro,hydrotreating_calibration=hydro,
        reactor=dict(reactor.design_results),
        native_equipment={name:dict(u.design_results) for name,u in named.items() if hasattr(u,'native_units')},
        molecular_property_audit=pyro['chemical_property_audit'],table_resolutions=pyro['table_resolutions'],
        product_quality={k:v['quality'] for k,v in market_results.items()},
        product_markets=market_results,fuel_price_audit=fuel_price_audit,
        bio_oil_price_audit=bio_oil_price_audit,
        marketable_product_kg_year=sum(v['marketed_kg_year'] for v in market_results.values()),
        exported_energy_mj_year=sum(v['quality']['hhv_mj_h']*hours for v in market_results.values()),
        labor_basis=labor,operating_price_audit=prices,excluded_equipment=EXCLUDED_ITEMS,
        heat_recovered_mj_h=recovery.recovered/1000,cooling_price_usd_mj=0.,
        steam_driver_power_kw=drivers.generated_kw if c.scenario == 'hydrotreated' else 0.,
        cooling_cost_basis='Onsite tower: water, chemicals and power explicitly inventoried; no duplicate cooling-service charge.',
        native_warnings=list(dict.fromkeys(str(w.message) for w in caught)),comparison_ready=False)
    design['RIN_policy'] = rin_policy
    design['flue_gas_scrubber'] = (dict(scrubber.design_results, **scrubber.cost_metadata())
                                  if scrubber is not None else {'enabled':False})
    if scrubber is not None:
        notes.append('Wet spray-tower FGD: prescribed 92% SO2 removal, CaO/SO2=1.2 mol/mol; hydraulic assumptions and EPA spray-tower capital range are recorded in flue_gas_scrubber. Wet sulfate purge uses the existing solids-disposal boundary. Lime uses the USGS 2020 at-plant price. The Appendix B CFB package remains unchanged; supplier scope reconciliation is required for detailed capital estimates.')
    if rin_policy['enabled']:
        notes.append('D3 gasoline (Row M) and D7 diesel (Row L) RIN sales assume approved cellulosic final-fuel pathways; sold eligible gallons only. Dated market D3 price is the D7 parity proxy, deflated to 2020 USD with the 20% trading discount applied once; taxable RIN revenue is separate from fuel prices. Mixed-waste eligibility and biomass-only process-energy requirements remain explicit approval assumptions.')
    result = PyrolysisResult('fast_pyrolysis_'+c.scenario,f,e,capacity_tpd,equipment,flows,inventory,design,c.land_acres,
        revenues={**{k:v['revenue_usd_year'] for k,v in market_results.items()},
                  **rin_policy['annual_revenues'],
                  'electricity':-inventory['electricity_export_kwh']*e.electricity_sell_usd_kwh},
        extra_costs=extras,notes=notes,
        native_system=system,native_streams=streams,config=c)
    from .validation import review_system
    design['validation'] = review_system(result)
    if with_lca:
        create_lca(result)
    return result


def create_scenarios(capacity_tpd, **kwargs):
    """Build raw-oil and hydrotreated cases from identical input assumptions."""
    base = kwargs.pop('config',None) or PyrolysisConfig()
    return {scenario:create_system(capacity_tpd,config=replace(base,scenario=scenario),**kwargs)
            for scenario in ('bio_oil','hydrotreated')}


def create_lca(result, *, ID=None):
    """Link stream burdens and utilities after the simulated system's TEA."""
    if ID is None and getattr(result, 'native_lca', None) is not None:
        return result.native_lca
    import qsdsan as qs
    from .._lca import gwp_dict, record_native_lca
    result._check_snapshot()
    _, tea = result.tea(return_tea=True)
    sys, streams = result.native_system, result.native_streams
    lifetime = tea.duration[1]-tea.duration[0]
    tag = ID or sys.ID
    GWP = qs.ImpactIndicator.get_indicator('GWP') or qs.ImpactIndicator(
        'GWP', alias='GlobalWarmingPotential', method='GREET 2026 / ecoinvent / literature',
        category='environmental impact', unit='kg CO2-eq')
    feedstock_item = qs.StreamImpactItem(
        ID=tag+'_feedstock_item', linked_stream=streams['feedstock'],
        GWP=gwp_dict['avoided_landfill'])
    transport = next(u for u in sys.units if getattr(u, 'is_feedstock_transport', False))
    trans_feedstock_item = qs.StreamImpactItem(
        ID=tag+'_trans_feedstock_item', linked_stream=transport.ins[1],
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
    # One material-stream item resolves catalyst and chemical component masses.
    recipes = {'StabilizerCatalyst':'stabilizer_catalyst',
        'HydrotreaterCatalyst':'HTcatalyst', 'HydrocrackerCatalyst':'HCcatalyst',
        'CoolingChemicals':'cooling_chemicals', 'BoilerChemicals':'boiler_chemicals'}
    consumables_item = qs.StreamImpactItem(
        ID=tag+'_consumables_item', linked_stream=streams['consumables'], GWP=1.,
        flow_getter=lambda s: sum(float(s.imass[k])*gwp_dict[v] for k,v in recipes.items()))
    # Mixed solids include spent catalysts: component-specific treatment replaces their bulk haul proxy.
    spent_factors = {'StabilizerCatalyst':'spent_RuC_recycling',
        'HydrotreaterCatalyst':'spent_catalyst', 'HydrocrackerCatalyst':'spent_catalyst'}
    solids_item = qs.StreamImpactItem(
        ID=tag+'_solids_item', linked_stream=streams['solids_disposal'], GWP=1.,
        flow_getter=lambda s: (s.F_mass-float(s.imass['Ash'])-
            sum(float(s.imass[k]) for k in spent_factors))*gwp_dict['solid_disposal']
            +float(s.imass['Ash'])*gwp_dict['ash_disposal']
            +sum(float(s.imass[k])*gwp_dict[v] for k,v in spent_factors.items()))
    # Fossil carbon comes from purchased NG/sulfiding agent; biomass uptake balances biogenic stack CO2.
    co2 = float(streams['stack_gas'].imass['CO2'])*result.hours
    fossil_share = result.inventory_annual.get('fossil_co2_kg',0.)/co2 if co2 else 0.
    stack_item = qs.StreamImpactItem(
        ID=tag+'_stack_item', linked_stream=streams['stack_gas'], GWP=1.,
        flow_getter=lambda s: float(s.imass['CO2'])*fossil_share*gwp_dict['fossil_co2']
            +float(s.imass['CH4'])*gwp_dict['biogenic_methane'])
    stream_items = [feedstock_item, trans_feedstock_item, ro_water_item,
        process_water_item, wastewater_item, consumables_item, solids_item, stack_item]
    if 'natural_gas' in streams:
        natural_gas_item = qs.StreamImpactItem(
            ID=tag+'_natural_gas_item', linked_stream=streams['natural_gas'],
            GWP=gwp_dict['natural_gas_supply'])
        stream_items.append(natural_gas_item)
    if 'sulfiding_agent' in streams:
        sulfiding_agent_item = qs.StreamImpactItem(
            ID=tag+'_sulfiding_agent_item', linked_stream=streams['sulfiding_agent'],
            GWP=gwp_dict['dimethyl_sulfide'])
        stream_items.append(sulfiding_agent_item)
    if 'scrubber_lime' in streams:
        scrubber_lime_item = qs.StreamImpactItem(
            ID=tag+'_scrubber_lime_item', linked_stream=streams['scrubber_lime'], GWP=gwp_dict['lime'])
        stream_items.append(scrubber_lime_item)
    notes = ['Char and process gas are internal fuels; bio-oil is an intermediate in hydrotreated mode.',
             'Biogenic stack CO2 balanced by feed-carbon uptake; fossil CO2 characterized separately.',
             'Cooling power, water and chemicals are explicit; cooling-service factor is zero for the onsite tower.']
    missing = []
    if result.config.scenario == 'bio_oil':
        oil = streams['bio_oil']
        saleable = (result.design['product_markets']['bio_oil']['marketed_kg_year']/(oil.F_mass*result.hours)
                    if oil.F_mass else 0.)
        bio_oil_item = qs.StreamImpactItem(
            ID=tag+'_bio_oil_item', linked_stream=oil, functional_unit='MJ',
            flow_getter=lambda s: s.HHV/1000*saleable, GWP=-gwp_dict['avoided_boiler_fuel'])
        stream_items.append(bio_oil_item)
        main_products = (streams['bio_oil'],)
        notes.append('Sold bio-oil displaces residual-oil supply by HHV; equal 80% boiler efficiencies assumed; own credit excluded from product CI.')
    else:
        gasoline_item = qs.StreamImpactItem(
            ID=tag+'_gasoline_item', linked_stream=streams['gasoline'],
            GWP=-gwp_dict['avoided_gasoline_supply'])
        diesel_item = qs.StreamImpactItem(
            ID=tag+'_diesel_item', linked_stream=streams['diesel'],
            GWP=-gwp_dict['avoided_diesel_supply'])
        stream_items.extend((gasoline_item,diesel_item))
        main_products = (streams['gasoline'], streams['diesel'])
    e_item = qs.ImpactItem(ID=tag+'_e_item', functional_unit='kWh', GWP=gwp_dict['electricity'])
    steam_item = qs.ImpactItem(ID=tag+'_steam_item', functional_unit='MJ', GWP=gwp_dict['steam'])
    cooling_item = qs.ImpactItem(ID=tag+'_cooling_item', functional_unit='MJ', GWP=0.)
    other_items = {
        e_item.ID: lambda: (sys.get_electricity_consumption()-sys.get_electricity_production())*lifetime,
        steam_item.ID: lambda: sys.get_heating_duty()/1000*lifetime,
        cooling_item.ID: lambda: sys.get_cooling_duty()/1000*lifetime,
    }
    if 'hydrogen_supply' in streams:
        # PNNL-24176 Table A.1: replacement already annualized for three-year life.
        # Catalyst kg/h=(1.8/11753)*combined reformer-feed CH4 kg/h.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-24176.pdf
        hydrogen_catalyst_item = qs.ImpactItem(
            ID=tag+'_hydrogen_catalyst_item', functional_unit='kg', GWP=gwp_dict['hydrogen_plant_catalyst'])
        other_items[hydrogen_catalyst_item.ID] = lambda: (1.8/11753.)*sum(
            float(streams[name].imass['CH4']) for name in ('reformer_offgas','natural_gas'))*sys.operating_hours*lifetime
        hydrogen_catalyst_eol_item = qs.ImpactItem(
            ID=tag+'_hydrogen_catalyst_eol_item', functional_unit='kg', GWP=gwp_dict['mineral_media_landfill'])
        other_items[hydrogen_catalyst_eol_item.ID] = other_items[hydrogen_catalyst_item.ID]
    lca = qs.LCA(
        system=sys, lifetime=lifetime, indicators=(GWP,), simulate_system=False,
        uptime_ratio=sys.operating_hours/(365*24), **other_items)
    for item in stream_items:
        if item.linked_stream not in lca.lca_streams:
            lca.lca_streams.append(item.linked_stream)
    return record_native_lca(result, lca, main_products, missing=missing, notes=notes)
