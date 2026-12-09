# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Optional post-combustion capture using native BioSTEAM equipment."""
import biosteam as bst
import thermosteam as tmo
from types import SimpleNamespace
from .system import local_cost_settings

NATIVE='https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/_carbon_capture.html'
REPO='https://github.com/wenjung2/hydrogen/blob/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c/biorefinery/system.py'
NETL='https://www.netl.doe.gov/projects/files/QualityGuidelinesforEnergySystemStudiesCarbonDioxideTransportandStorageCostsinNETLStudies_073124.pdf'


class ClosedAmineAbsorption(bst.AmineAbsorption):
    """Native capture/cost algorithm with an explicit spent-makeup outlet."""
    _N_outs=3
    def _run(self):
        proxy=SimpleNamespace(ins=self.ins,outs=self.outs[:2],
            CO2_recovery=self.CO2_recovery,MEA_to_CO2=self.MEA_to_CO2)
        bst.AmineAbsorption._run(proxy)
        self.outs[2].mix_from(self.ins[1:],energy_balance=False)


def create_capture_system(result, *, recovery=.95, transport_storage_2023_usd_t=10.):
    """Return a separate native CCS train and its incremental financial inventory.

    Existing reactor settings, H2 output and boiler heat recovery stay fixed.
    Storage is a third-party service including monitoring, not a plant-owned well.
    """
    if not 0 < recovery <= 1:
        raise ValueError('capture recovery must be in (0, 1]')
    import qsdsan as qs
    pce=qs.utils.tea_indices['PCEPI']
    stack=result.native_streams['stack']
    ids=[c.ID for c in stack.chemicals if stack.imass[c.ID]]
    chemicals=tmo.Chemicals([c for c in stack.chemicals]+
        [tmo.Chemical('MEA',search_ID='141-43-5',phase='l')])
    if 'Water' not in ids:chemicals.append(tmo.Chemical('Water'))
    chemicals.compile();thermo=tmo.Thermo(chemicals)
    feed=bst.Stream('ccs_flue_gas',thermo=thermo,phase='g',T=stack.T,P=stack.P,
        units='kg/hr',**{i:float(stack.imass[i]) for i in ids})
    bridge=bst.Junction('ccs_thermo_bridge',upstream=stack,downstream=feed,thermo=thermo)
    def stream(name,**kw):return bst.Stream('ccs_'+name,thermo=thermo,**kw)
    gas=stream('conditioned_gas',phase='g');condensate=stream('condensate',phase='l')
    conditioner=bst.Flash('ccs_conditioner',ins=feed,outs=(gas,condensate),
        T=313.15,P=101325.,thermo=thermo)
    mea=stream('makeup_MEA',phase='l');water=stream('makeup_water',phase='l')
    vent=stream('vent',phase='g');concentrated=stream('concentrated_CO2',phase='g')
    # Repository A301: CO2_recovery=0.95. Native defaults: 1.5 kg neat MEA/t CO2,
    # 30 wt% solution; reboiler duty=3611 kJ/kg CO2. Native 2009-CEPCI cost
    # decorators (n=0.6 and individual BM factors) remain unmodified.
    # https://github.com/wenjung2/hydrogen/blob/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c/biorefinery/system.py
    spent=stream('spent_solvent',phase='l')
    absorption=ClosedAmineAbsorption('ccs_amine',ins=(gas,mea,water),
        outs=(vent,concentrated,spent),CO2_recovery=recovery,thermo=thermo)
    compressed=stream('compressed_CO2',phase='l')
    compression=bst.CO2Compression('ccs_compression',ins=concentrated,outs=compressed,thermo=thermo)
    native=bst.System('hydrogen_CCS',path=(bridge,conditioner,absorption,compression))
    native.operating_hours=result.hours
    with local_cost_settings(result.economics):native.simulate()
    # Native absorption omits the spent solvent outlet. Account for its makeup
    # mass separately as paid spent-solvent disposal; no carbon-storage credit.
    tonnes=float(compressed.imass['CO2'])*result.hours/1000
    heating=sum(max(h.unit_duty,0.) for u in native.units for h in u.heat_utilities)/1000*result.hours
    cooling=-sum(min(h.unit_duty,0.) for u in native.units for h in u.heat_utilities)/1000*result.hours
    power=native.power_utility.rate*result.hours
    # Neat MEA=1.44 USD/kg; repository price dictionary uses 2023 USD.
    # Do not multiply neat makeup by 0.3 again; dilution water is a separate feed.
    # https://github.com/wenjung2/hydrogen/blob/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c/biorefinery/_process_settings.py
    mea_price=1.44*pce[2020]/pce[2023]
    # NETL 2024/4852 Exhibit ES-0-1 and Exhibit 3-8: Midwest hub T&S=10.00
    # USD2023/t (2.35 transport + 7.65 storage). Includes third-party lifecycle
    # service; 4.31 Mt/y hub proxy, not a standalone small-plant pipeline quote.
    # https://www.netl.doe.gov/projects/files/QualityGuidelinesforEnergySystemStudiesCarbonDioxideTransportandStorageCostsinNETLStudies_073124.pdf
    storage_price=transport_storage_2023_usd_t*pce[2020]/pce[2023]
    equipment=[]
    for u in native.cost_units:
        for name,value in u.installed_costs.items():
            item=getattr(u,'cost_items',{}).get(name)
            equipment.append(dict(owner=u.ID,name=name,unit_class=type(u).__name__,
                purchase_usd=float(u.purchase_costs[name]),installed_usd=float(value),
                source=NATIVE if item is not None else 'https://biosteam.readthedocs.io/en/latest/API/units/Flash.html',
                reference_cepci=float(item.CE) if item is not None else None,
                reference_size=float(item.S) if item is not None else None,
                exponent=float(item.n) if item is not None else None,
                design_basis=dict(u.design_results),installation_factors=dict(u.F_BM)))
    incoming=feed.F_mass+mea.F_mass+water.F_mass
    outgoing=sum(s.F_mass for s in (vent,condensate,compressed,spent))
    if abs(incoming-outgoing)>max(1e-6,incoming*1e-8):
        raise ValueError('CCS mass closure failed')
    streams={s.ID:dict(temperature_K=s.T,pressure_Pa=s.P,mass_kg_h=s.F_mass,
        composition_kg_h={c.ID:float(s.imass[c.ID]) for c in s.chemicals if s.imass[c.ID]})
        for s in (feed,gas,condensate,mea,water,vent,concentrated,compressed,spent)}
    return dict(native_system=native,equipment=equipment,streams=streams,
        captured_tonnes_year=tonnes,stored_tonnes_year=tonnes,
        installed_cost=float(native.installed_equipment_cost),
        purchase_cost=sum(x['purchase_usd'] for x in equipment),
        electricity_kwh_year=power,heat_mj_year=heating,cooling_mj_year=cooling,
        water_kg_year=water.F_mass*result.hours,liquid_kg_year=(spent.F_mass+condensate.F_mass)*result.hours,
        MEA_kg_year=mea.F_mass*result.hours,MEA_usd_kg=mea_price,
        transport_storage_usd_t=storage_price,
        annual_extra_costs=dict(MEA_makeup=mea.F_mass*result.hours*mea_price,
            CO2_transport_storage=tonnes*storage_price),
        mass_residual_kg_h=incoming-outgoing,
        scope='95% native post-combustion capture from boiler stack; contracted hub storage/MRV; no CCS in other scenarios',
        limitations=['Native amine and compression empirical utilities/costs transferred unchanged; not vendor-validated at this scale.',
            'NETL shared-hub transport/storage tariff excludes a dedicated plant-owned small pipeline.',
            'Native capture model supplies empirical reboiler duty; it is not a rigorous solvent-cycle energy balance.'])
