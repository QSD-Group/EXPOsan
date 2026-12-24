# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""System material, equipment, product and utility reviews before TEA use."""
import math
import numpy as np
from .._transport import physical_feeds,physical_inputs
from .units import elements, net_h
from .._thermal_chemistry import ATOMIC, ELEMENTS
from .process_settings import HYDROCRACKING_H2_REPORT_TARGET
from .appendix_f import (REPORT,RAW_IDS,UPGRADED_IDS,INTERMEDIATE_IDS,BIO_OIL,
    UPGRADED_OIL,USER_PROPERTIES,CHAR_WT_PERCENT,CHAR_HHV_MJ_KG,normalized_profile,group_mass)


def review_molecules(result):
    """Expose stage composition, source residuals and native auxiliary closure."""
    streams=result.native_streams
    def profile(stream,rows):
        total=group_mass(stream,tuple(row[0] for row in rows))
        target=normalized_profile(rows)
        return {ID:dict(simulated_wt_percent=float(stream.imass[ID])/total*100 if total else 0.,
            report_wt_percent=z*100,
            residual_percentage_points=(float(stream.imass[ID])/total-z)*100 if total else -z*100)
            for ID,z in target.items()}
    raw=profile(streams['bio_oil'],BIO_OIL)
    thermo=streams['bio_oil'].thermo
    # PNNL-23053 Table F-3: verify implemented SI property constants rather
    # than inferring property agreement from an overall energy balance.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    properties={}
    for ID,(tb,tc,pc,vc,tm,hf,gf,coefficients) in USER_PROPERTIES.items():
        c=thermo.chemicals[ID]
        expected=dict(Tb=(tb-32)*5/9+273.15,Tc=(tc-32)*5/9+273.15,
            Pc=pc*6894.757293,Vc=vc*.028316846592/453.59237,
            Tm=(tm-32)*5/9+273.15,Hf=hf*2.326)
        errors={name:float(getattr(c,name)-value) for name,value in expected.items()}
        properties[ID]=dict(SI_constant_errors=errors,
            implemented_Psat_at_report_Tb_Pa=float(c.Psat(c.Tb)),
            constants_match=all(abs(v)<1e-6 for v in errors.values()))
    auxiliaries={}
    for owner in result.native_system.units:
        for u in getattr(owner,'native_units',()):
            residual=(sum(net_h(s) for s in u.outs)-sum(net_h(s) for s in u.ins)
                -sum(h.unit_duty for h in u.heat_utilities)-u.power_utility.rate*3600)
            # Quench flash shares its thermal duty with the explicit HX.
            # Native fixed-bed geometry units are material pass-throughs.
            shared=type(u).__name__=='DesignFlash' and u.report_tag=='quench_separator'
            auxiliaries[owner.ID+':'+u.report_tag]=dict(unit_class=type(u).__name__,
                material_residual_kg_h=float(sum(s.F_mass for s in u.outs)-sum(s.F_mass for s in u.ins)),
                energy_residual_kJ_h=float(residual),shared_condensation_duty=shared,
                power_kW=float(u.power_utility.rate),
                heating_kJ_h=float(sum(max(h.unit_duty,0.) for h in u.heat_utilities)),
                cooling_kJ_h=float(-sum(min(h.unit_duty,0.) for h in u.heat_utilities)))
    output=dict(source=REPORT,raw_oil_table='F-2',raw_oil_profile=raw,
        F3_property_checks=properties,raw_component_count=len(RAW_IDS),
        intermediate_component_count=len(INTERMEDIATE_IDS),upgraded_component_count=len(UPGRADED_IDS),
        native_auxiliaries=auxiliaries,
        forbidden_bulk_surrogates_present=[ID for ID in ('PyrolysisOil','HydrotreatedOil','LightOil',
            'HeavyOil','HydrocrackedOil','Gasoline','Diesel') if ID in thermo.chemicals],
        char_properties=dict(table='F-4',
            simulated_whole_ultimate=result.design['pyrolysis_calibration']['char_whole_ultimate'],
            simulated_ash_fraction=result.design['pyrolysis_calibration']['char_ash_fraction'],
            simulated_HHV_MJ_kg=result.design['pyrolysis_calibration']['char_whole_hhv_mj_kg'],
            report_whole_wt_percent=CHAR_WT_PERCENT,report_HHV_MJ_kg=CHAR_HHV_MJ_KG))
    if result.config.scenario=='hydrotreated':
        # Table F-6 composition is checked before light-end removal, not
        # against a separated fuel whose composition must differ from F-6.
        output['upgraded_oil_table']='F-6'
        output['upgraded_oil_profile']=profile(streams['second_stage_reactor_product'],UPGRADED_OIL)
        # Table F-5 lists intermediates, not measured intermediate fractions.
        output['mild_intermediates_kg_h']={name:{ID:float(streams[name].imass[ID])
            for ID in INTERMEDIATE_IDS} for name in ('stabilized_oil','mild_hydrotreated_oil')}
    return output


def review_system(result):
    """Return observed residuals; never infer experimental validation from closure."""
    system,streams = result.native_system,result.native_streams
    inputs,outputs = physical_feeds(system),tuple(system.products)
    mass_in = sum(s.F_mass for s in inputs)
    mass_out = sum(s.F_mass for s in outputs)
    incoming = sum((elements(s) for s in inputs),np.zeros(5))*ATOMIC
    outgoing = sum((elements(s) for s in outputs),np.zeros(5))*ATOMIC
    residual = outgoing-incoming
    ash = sum(s.imass['Ash'] for s in outputs)-sum(s.imass['Ash'] for s in inputs)
    tolerance = max(1e-6,mass_in*1e-7)
    failures = []
    molecular=review_molecules(result)
    if molecular['forbidden_bulk_surrogates_present']:failures.append('bulk product surrogate')
    if not all(v['constants_match'] for v in molecular['F3_property_checks'].values()):
        failures.append('F-3 property transcription')
    if any(abs(v['material_residual_kg_h'])>1e-6 for v in molecular['native_auxiliaries'].values()):
        failures.append('native auxiliary mass balance')
    if any(abs(v['energy_residual_kJ_h'])>.1 for v in molecular['native_auxiliaries'].values()
           if not v['shared_condensation_duty']):
        failures.append('native auxiliary energy balance')
    if abs(mass_out-mass_in)>tolerance: failures.append('boundary total mass')
    if np.max(np.abs(residual))>tolerance: failures.append('boundary CHONS')
    if abs(ash)>tolerance: failures.append('boundary ash')
    negatives = [s.ID for s in system.streams if np.min(s.mol.to_array()) < -1e-8]
    if negatives: failures.append('negative streams')
    unit_residuals = {u.ID:float(sum(s.F_mass for s in u.outs)-sum(s.F_mass for s in physical_inputs(u))) for u in system.units}
    if any(abs(v)>tolerance for v in unit_residuals.values()): failures.append('unit total mass')
    unit_elements = {u.ID:(sum((elements(s) for s in u.outs),np.zeros(5))-
                          sum((elements(s) for s in physical_inputs(u)),np.zeros(5)))*ATOMIC for u in system.units}
    if any(np.max(np.abs(v))>tolerance for v in unit_elements.values()): failures.append('unit CHONS')
    equipment_sum = sum(r['installed_usd'] for r in result.equipment)
    if abs(equipment_sum-system.installed_equipment_cost)>max(1e-5,equipment_sum*1e-9): failures.append('capital reconciliation')
    for key,value in result.inventory_annual.items():
        export = key.endswith(('_export_kwh','_export_mj'))
        if not math.isfinite(value) or (value>1e-7 if export else value < -1e-7):
            failures.append('invalid inventory '+key)
    if any(not math.isfinite(v['hhv_mj_kg']) or v['hhv_mj_kg']<=0 for v in result.design['product_quality'].values()):
        failures.append('product HHV')
    pwc = next(u for u in system.units if u.ID.endswith('_PWC'))
    demanded = sum(s.imass['Water'] for s in pwc.process_water_streams)
    water_residual = float(pwc.outs[1].imass['Water']-demanded)
    if abs(water_residual)>tolerance: failures.append('PWC demand reconciliation')
    heat = sum(float(hu.unit_duty) for u in system.units for hu in u.heat_utilities)
    power = sum(float(u.power_utility.rate) for u in system.units)*3600
    losses = sum(float(getattr(u,'heat_loss',0.)) for u in system.units)
    energy_residual = sum(net_h(s) for s in outputs)-sum(net_h(s) for s in inputs)-heat-power+losses
    energy_scale = max(float(streams['feedstock'].LHV), abs(heat), abs(power),1.)
    if abs(energy_residual)>max(.1,energy_scale*1e-8): failures.append('energy balance')
    dry = result.design['incoming_dry_kg_h']
    product = streams['filtered_oil']
    oil_yield = group_mass(product,RAW_IDS)/dry
    reactor_char = streams['char'].F_mass/dry
    gas_yield = streams['pyrolysis_gas'].F_mass/dry
    pyro = result.design['pyrolysis_calibration']
    gaps = list(result.notes)
    if max(abs(v) for v in pyro['target_residuals'].values())>.02:
        gaps.append('Element/property constraints move pyrolysis yields by more than 2 percentage points from the report targets.')
    ratios = [r['scale_ratio'] for r in result.equipment if 'scale_ratio' in r]
    if ratios and min(ratios)<.1:
        gaps.append('At least one Appendix B item is scaled below one tenth of the design basis; small-plant extrapolation needs vendor review.')
    hck_hydrogen = float(streams['hydrocracker_hydrogen'].F_mass)/max(group_mass(product,RAW_IDS),1e-12) if 'hydrocracker_hydrogen' in streams else 0.
    scrubber_review = {'enabled':False}
    if result.config.flue_gas_desulfurization:
        scrubber = streams['raw_flue_gas'].sink
        raw_so2 = float(streams['raw_flue_gas'].imass['SO2'])
        emitted_so2 = float(streams['stack_gas'].imass['SO2'])
        expected = raw_so2*(1-scrubber.config.removal)
        energy_error = (sum(net_h(s) for s in scrubber.outs)
            -sum(net_h(s) for s in scrubber.ins)-scrubber.power_utility.rate*3600
            -sum(h.unit_duty for h in scrubber.heat_utilities))
        if abs(emitted_so2-expected)>tolerance: failures.append('FGD SO2 removal')
        if abs(energy_error)>.1: failures.append('FGD energy balance')
        if not scrubber.cost_metadata()['within_reference_flow_range']:
            gaps.append('Spray-tower standard gas flow is outside the EPA 0.7-47 m3/s reference range.')
        scrubber_review = dict(enabled=True,inlet_SO2_kg_h=raw_so2,
            emitted_SO2_kg_h=emitted_so2,removal_fraction=scrubber.config.removal,
            energy_residual_kJ_h=float(energy_error))
    return dict(numerical_checks_passed=not failures,failures=failures,
        comparison_ready=False,interpretation_gaps=gaps,
        molecular_review=molecular,
        flue_gas_scrubber=scrubber_review,
        mass_residual_kg_h=float(mass_out-mass_in),element_residual_kg_h=dict(zip(ELEMENTS,map(float,residual))),
        ash_residual_kg_h=float(ash),unit_mass_residuals_kg_h=unit_residuals,
        unit_max_element_residual_kg_h={k:float(np.max(np.abs(v))) for k,v in unit_elements.items()},
        negative_streams=negatives,PWC_demand_residual_kg_h=water_residual,
        energy_audit_kj_h=dict(material_in=sum(net_h(s) for s in inputs),
            material_out=sum(net_h(s) for s in outputs),net_process_heat=heat,
            electricity=power,heat_loss=losses,residual=energy_residual,
            relative_residual=abs(energy_residual)/energy_scale),
        filtered_dry_oil_yield_dry_feed=oil_yield,char_and_ash_yield_dry_feed=reactor_char,
        gas_yield_dry_feed=gas_yield,product_quality=result.design['product_quality'],
        hydrocracker_hydrogen_kg_kg_dry_oil=hck_hydrogen,
        hydrocracker_hydrogen_report_target=HYDROCRACKING_H2_REPORT_TARGET,
        equipment_count=len(result.equipment),equipment_total_usd=equipment_sum,
        boundary_inputs=[s.ID for s in inputs],boundary_outputs=[s.ID for s in outputs])


def reference_review():
    """Compare the simulated wood design point with PNNL's reported metrics."""
    from .system import create_scenarios
    from .process_settings import PyrolysisConfig, GAL, SCF_KMOL, LB, CEPCI_2020, CEPCI_2011
    from .conversion import WOOD_ULTIMATE
    from .equipment import EQUIPMENT
    from .._common import Feedstock, Economics
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    # Table 2: 30% wet moisture, 0.9% dry ash, 2000 dry metric tonnes/day.
    feed = Feedstock(name='wood_reference',total_solids=.7,vs_fraction=.991,
        composition=dict(Water=.3,Ash=.0063,Carbohydrates=.6937))
    cases = create_scenarios(2000/.7,feedstock=feed,
        config=PyrolysisConfig(ultimate_daf=dict(zip(ELEMENTS,WOOD_ULTIMATE))),
        economics=Economics.from_htl(feedstock_price_usd_t=0.))
    raw,up = cases['bio_oil'],cases['hydrotreated']
    s = up.native_streams
    dry = up.design['incoming_dry_kg_h']
    organic = dry*.991
    fuel_gal_h = sum(s[k].F_vol/GAL for k in ('gasoline','diesel'))
    hours = up.hours
    p = raw.design['pyrolysis_calibration']
    quality = raw.design['product_quality']['bio_oil']
    metrics = {}
    def metric(name,actual,expected,unit,tolerance,locator):
        error = (actual-expected)/expected if expected else 0.
        metrics[name] = dict(simulated=float(actual),report=float(expected),unit=unit,
            relative_error=float(error),relative_tolerance=tolerance,
            within_tolerance=bool(abs(error)<=tolerance),locator=locator)
    metric('reactor_dry_oil_yield',p['oil']*.991,.64,'kg/kg dry feed',.01,'Table 5')
    metric('filtered_dry_oil_yield',raw.design['validation']['filtered_dry_oil_yield_dry_feed'],.62,'kg/kg dry feed',.01,'Table 5; Appendix C quench recovery adds a separate 0.4% loss')
    metric('char_and_ash_yield',raw.design['validation']['char_and_ash_yield_dry_feed'],.12,'kg/kg dry feed',.01,'Table 5')
    metric('gas_yield',raw.design['validation']['gas_yield_dry_feed'],.12,'kg/kg dry feed',.01,'Table 5')
    metric('reaction_water_yield',p['water']*.991,.12,'kg/kg dry feed',.01,'Table 5')
    metric('whole_oil_HHV',quality['hhv_mj_kg'],16.9,'MJ/kg wet oil',.02,'Table 5')
    hydro = up.design['hydrotreating_calibration']
    metric('hydrotreated_oil_yield',hydro['oil'],.44,'kg/kg dry pyrolysis oil',.10,'Appendix C, overall hydrotreating')
    metric('hydrotreated_oil_carbon_retention',hydro['oil']*hydro['oil_ultimate'][0]/p['oil_ultimate'][0],.68,'kg C/kg oil-feed C',.05,'Table 8')
    metric('gasoline_yield',s['gasoline'].F_vol/GAL/(dry/(2000*LB)),39.9,'gal/dry short ton',.10,'Executive summary')
    metric('diesel_yield',s['diesel'].F_vol/GAL/(dry/(2000*LB)),43.7,'gal/dry short ton',.10,'Executive summary')
    metric('hydrogen_makeup',s['hydrogen_supply'].F_mol*SCF_KMOL*24/1e6,44.5,'MMscf/day H2',.20,'Table 12')
    metric('hydrocracker_hydrogen',up.design['validation']['hydrocracker_hydrogen_kg_kg_dry_oil'],.009,'kg H2/kg dry pyrolysis oil',.02,'Appendix C; calculated molecular heavy-cut hydrogen uptake')
    metric('natural_gas',s['natural_gas'].F_mol*SCF_KMOL*24/1e6,3.7,'MMscf/day natural gas',.20,'Table 12')
    metric('electricity',up.inventory_annual['electricity_import_kwh']/hours/fuel_gal_h,1.27,'kWh/gal blendstocks',.20,'Executive summary; model additionally includes wet-feed drying')
    metric('water',up.inventory_annual['water_kg']/hours/1000/GAL/fuel_gal_h,1.49,'gal makeup/gal blendstocks',.20,'Executive summary')
    imported_heat = float(up.inventory_annual['heat_import_mj']/hours/3600)
    metrics['imported_heat'] = dict(simulated=imported_heat,report=0.,unit='MW',
        absolute_tolerance=.001,within_tolerance=bool(imported_heat<=.001),
        locator='Sections 3.5-3.6; inferred from internally generated process steam and burner heat')
    # PNNL-23053 Tables F-2/F-6: molecular profile residuals in percentage
    # points. Table F-4 gives whole-char HHV; F-7 gives dry upgraded-oil HHV,
    # oxygen and density. These are independent checks, not fitted HHV values.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    for name,key,case in (('F2_profile','raw_oil_profile',raw),('F6_profile','upgraded_oil_profile',up)):
        error=max(abs(v['residual_percentage_points']) for v in case.design['validation']['molecular_review'][key].values())
        metrics[name]=dict(simulated=error,report=0.,unit='max absolute wt percentage points',
            absolute_tolerance=1.,within_tolerance=bool(error<=1.),locator='Table '+('F-2' if name.startswith('F2') else 'F-6'))
    metric('char_HHV',p['char_whole_hhv_mj_kg'],28.81,'MJ/kg whole char',.02,'Table F-4')
    molecular_oil=s['second_stage_reactor_product'].copy(None)
    molecular_oil.phase='l';molecular_oil.T=313.15;molecular_oil.P=101325.
    for ch in molecular_oil.chemicals:
        if ch.ID not in UPGRADED_IDS:molecular_oil.imol[ch.ID]=0.
    metric('upgraded_oil_HHV',molecular_oil.HHV/molecular_oil.F_mass/1000,44.3,'MJ/kg dry oil',.05,'Table F-7')
    metric('upgraded_oil_density',molecular_oil.F_mass/molecular_oil.F_vol/1000,.848,'g/mL',.05,'Table F-7; model at 40 C')
    metric('upgraded_oil_oxygen',elements(molecular_oil)[2]*ATOMIC[2]/molecular_oil.F_mass*100,.52,'wt%',.10,'Table F-7')
    registered = sum(row[5] for group in EQUIPMENT.values() for row in group)
    expected = 386_562_550-3_215_268
    if registered != expected:
        raise ValueError('Appendix B line items do not reconcile with the report subtotal excluding onsite WWT')
    scale_errors = []
    for r in up.equipment:
        if 'normalized_installed_usd' in r:
            calculated = r['normalized_installed_usd']*(r['size']/r['reference_size'])**r['exponent']*CEPCI_2020/CEPCI_2011
            scale_errors.append(abs(calculated-r['installed_usd']))
    factors = {key:(i+1)/10 for i,key in enumerate(up.inventory_annual)}
    expected_lca = up.lca(factors,avoided_disposal_kg_co2e_t=25.)['annual_kg_co2e']
    _,lca,_ = up.to_qsdsan(factors,avoided_disposal_kg_co2e_t=25.)
    actual_lca = next(iter(lca.get_total_impacts(annual=True).values()))
    return dict(metrics=metrics,
        numerical_checks_passed=all(r.design['validation']['numerical_checks_passed'] for r in cases.values()),
        all_reference_metrics_within_tolerance=all(v['within_tolerance'] for v in metrics.values()),
        appendix_B_installed_2011_usd_excluding_WWT=registered,
        max_decorator_scaling_error_usd=max(scale_errors),
        qsdsan_LCA_inventory_reconciliation_error_kg_co2e_year=actual_lca-expected_lca,
        LCA_check_basis='Distinct synthetic factors verify inventory accounting only; these are not environmental characterization data.',
        validation={k:r.design['validation'] for k,r in cases.items()},
        inventory_annual={k:r.inventory_annual for k,r in cases.items()},
        comparison_ready=False)
