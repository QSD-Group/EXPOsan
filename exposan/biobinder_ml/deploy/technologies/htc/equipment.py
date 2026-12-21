# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""One cost owner per installed item and an unmodified D17 benchmark ledger."""
from .._thermal_system import _native_cost_metadata, _cost_owner
import biosteam as bst

D17='https://doi.org/10.3390/en10020211'
# D17 Table4:2015 EUR BARE-MODULE costs; rounded rows sum to1260288EUR.
# Native designs are compared to these data, not rescaled to match their total.
D17_BM_EUR_2015={
 'Heat exchangers':32983.,'Agitator':5110.,'Direct fired heaters':354063.,
 'Reactor':436051.,'Flash tanks':145276.,'Pumps':57237.,'Centrifuge':55028.,
 'Crusher':10739.,'Dryer':131535.,'Filter':1359.,'Pelletizer':30907.,
}


def audit_equipment(system,named):
    rows=[];names={u:k for k,u in named.items()}
    for unit in system.units:
        for name,installed in unit.installed_costs.items():
            owner,item=_cost_owner(unit,name)
            metadata=_native_cost_metadata(owner,item)
            from .native import Vessel
            if isinstance(owner,Vessel):
                metadata.update(source='https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/design_tools/pressure_vessel.html',
                    reference_cepci=567.,reference_cost_year=2013,reference='Native Seider pressure-vessel correlation')
            elif isinstance(owner,bst.ProcessWaterCenter):
                metadata['source']='https://biosteam.readthedocs.io/en/latest/_modules/biosteam/facilities/_process_water_center.html'
            elif isinstance(owner,bst.PelletMill):
                metadata['source']='https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/size_enlargement.html'
            elif isinstance(owner,bst.Pump):
                metadata['source']='https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/_pump.html'
            elif isinstance(owner,bst.SolidsCentrifuge):
                metadata['source']='https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/solids_separation.html'
            if hasattr(owner,'cost_source'):metadata['source']=owner.cost_source
            decorated=getattr(owner,'cost_items',{}).get(item)
            row=dict(name=name,owner=unit.ID,unit=names.get(unit,unit.ID),
                model_class=type(owner).__name__,installed_usd=float(installed),
                purchase_usd=float(unit.purchase_costs.get(name,0.)),
                target_year=2020,target_cepci=596.2,bare_module_factor=float(owner.F_BM.get(item,1.)),
                material_factor=float(owner.F_M.get(item,1.)),pressure_factor=float(owner.F_P.get(item,1.)),
                design_factor=float(owner.F_D.get(item,1.)),
                number_parallel=float(unit.parallel.get('self',1)),
                design=dict(owner.design_results),**metadata)
            label=row['unit']
            row['area']=('Feedstock processing' if label in ('receiving','feed_grinder','slurry_mixer','slurry_pump') else
                'Upgrading/finishing' if label=='pelletizer' else 'Disposal' if 'disposal' in label else
                'OSBL/others' if label in ('PWC','condensate_conditioning') else 'HTC process')
            if decorated is not None:
                size=owner.design_results.get(decorated._basis,0.) if hasattr(decorated,'_basis') else None
                row.update(reference_size=float(decorated.S),exponent=float(decorated.n),
                    reference_cepci=float(decorated.CE),basis=getattr(decorated,'_basis',None),
                    current_driver=size,source_cost=float(decorated.cost),
                    lower_bound=decorated.lb,upper_bound=decorated.ub)
                row['reference_cost_year']=None
                row['cost_year_note']='Native reference CEPCI retained exactly; no inferred calendar year for this decorator'
            if type(owner).__name__=='WetGrinder':
                row.update(reference_size=2500.,basis='Grinding flow',size_unit='kg wet feed/h',
                    current_driver=float(owner.design_results['Grinding flow']),reference_cost_year=2015,
                    source_currency='EUR',source_bare_module=10739.,usd_per_eur=1/.87,
                    source_locator='D17 Table4 and §3.6',purchase_usd=None,
                    basis_kind='bare-module; no additional installation factor',
                    exponent_status='0.60 engineering screening exponent, not a D17 fit')
            rows.append(row)
    if abs(sum(r['installed_usd'] for r in rows)-system.installed_equipment_cost)>1e-5:
        raise ArithmeticError('Installed equipment ledger does not match native system')
    return rows


def compare_reference_equipment(result):
    """Show native costs in D17's original money with boundary differences explicit."""
    mapping={'Heat exchangers':('heat_recovery','low_temperature_recovery','high_temperature_recovery',
                              'dryer_loop_recovery','trim_heater','slurry_cooler','product_cooler','vapor_condenser'),
        'Agitator':('slurry_mixer',),'Reactor':('HTC_reactor',),'Flash tanks':('flash1','flash2'),
        'Pumps':('slurry_pump',),'Centrifuge':('dewatering',),'Crusher':('feed_grinder',),
        'Dryer':('hydrochar_dryer',),'Pelletizer':('pelletizer',)}
    rows=[]
    for category,source in D17_BM_EUR_2015.items():
        current=sum(r['installed_usd'] for r in result.equipment if r['unit'] in mapping.get(category,()))
        modeled=category in mapping and (category!='Pelletizer' or result.config.pelletize)
        rows.append(dict(category=category,D17_BM_EUR_2015=source,
            current_USD_2020=current if modeled else None,
            current_EUR_2015=current*557./596.2*.87 if modeled else None,
            note=('Native correlation/equipment boundary; not fitted to D17 cost' if modeled else
                  'Purchased utility/offsite service or omitted optional operation; no matching capital unit')))
    return dict(source=D17,rows=rows,source_wet_kg_h=2500.,
        current_wet_kg_h=result.design['incoming_wet_kg_h'],
        current_slurry_kg_h=result.native_streams['slurry'].F_mass,
        ratio_wet_capacity=result.design['incoming_wet_kg_h']/2500.,
        method='Reverse targetCEPCI596.2 to557 and historical0.87EUR/USD once; compare native installed to published BM on source money only',
        source_model_reproduced=False,
        open_scope='Different conversion/properties/heat topology and source capital-arithmetic gap; operating-hour/capacity differences are explicit')


def reference_benchmark():
    """Return source data and algebraic design checks; not a source reproduction claim."""
    wet=20000000/8000;dry=wet*.35
    solid_yield=-.0018*220+1.0949
    return dict(source=D17,locator='§3.6,Tables1,4-6;SupplementTableS1',
        reference_wet_kg_h=wet,reference_dry_kg_h=dry,operating_h_year=8000.,
        DB_W=.19,slurry_kg_h=dry+dry/.19,slurry_density_kg_m3=920.,
        reactor_gross_m3=(dry+dry/.19)/920/.75,reported_reactor_m3=8.,
        design_pressure_bar=50.,temperature_C=220.,residence_h=1.,
        solid_yield_dry=solid_yield,gas_yield_dry=.0007*220-.1085,
        pellet_kg_h=dry*solid_yield/.92,
        bare_module_costs_2015_EUR=dict(D17_BM_EUR_2015),
        rounded_rows_sum_EUR=sum(D17_BM_EUR_2015.values()),reported_total_BM_EUR=1260288.,
        reported_TCI_EUR=1773811.,Table5_all_rows_sum_EUR=1804062.,
        Table5_arithmetic_gap_EUR=30251.,
        Table5_note='Sum of all printed line items exceeds reported TCI by30251EUR; no silent correction or use of that total in shared TEA',
        FX_USD_per_EUR=1/.87,CEPCI_2015=557.,
        reported_heat_kWh_kg_wet=.31,reported_electricity_kWh_kg_wet=.04,
        status='D17 reference data/design cross-check only; no claim of reproducing D17 utilities/capital build-up',
        deviations='Current native vessel/exchanger/dryer correlations and connected effluent recuperation differ from D17. Shared capital factors replace D17 Table5 build-up.')
