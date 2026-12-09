# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Mass, CHONS, minerals, CPA energy, equilibrium and installed-capital audits."""
import numpy as np
from .chemicals import element_flow,ATOMIC,GAS_IDS,FEED_FORMULAS
from .._transport import physical_feeds,physical_inputs


def literature_benchmark(chemicals,properties):
    """Screen a reconstructed fruit/vegetable case, separating fit from prediction."""
    from .equilibrium import solve_equilibrium
    from .process_settings import MOGHADDAM
    # Moghaddam Tables 3/4: 11% solids, dry C/H/ash=46.3/5.6/7.2%,
    # total N=628 mg/L, sulfur=94.8 mg/kg wet; 560 C, 240 bar, CGE=83.3%,
    # dry-feed CH4/H2=8.1/8.3 mol/kg. Density=1 kg/L and oxygen by difference
    # are reconstruction assumptions; this is not the full ionic/mineral model.
    # https://doi.org/10.1039/D0SE01635G
    N=.000628/.11;S=.0000948/.11
    elemental=np.array([.463,.056,1-.463-.056-.072-N-S,N,S])
    atoms=elemental/ATOMIC*.833
    water=(1/.11-1)/18.01528
    atoms+=np.array([0.,2*water,water,0.,0.])
    predicted,diagnostic=solve_equilibrium(atoms,chemicals,properties,833.15,24e6)
    fixed={'CH4':.0081,'H2':.0083}
    try:
        calibrated,fit=solve_equilibrium(atoms,chemicals,properties,833.15,24e6,fixed)
        calibration=dict(feasible=True,fixed_species_kmol_h=fixed,diagnostic=fit,
            interpretation='Constraint feasibility only: imposed CH4/H2 agreement is calibration, not independent validation')
    except ValueError as error:
        calibration=dict(feasible=False,fixed_species_kmol_h=fixed,error=str(error),
            interpretation='The proportional availability and reconstructed CHONS basis cannot reproduce the full measured constraints with this species set; this does not imply inconsistency in the experimental data')
    comparison={k:dict(measured_mol_kg_dry=fixed[k]*1000,
        predicted_mol_kg_dry=float(predicted[GAS_IDS.index(k)]*1000),
        relative_error=float(predicted[GAS_IDS.index(k)]/fixed[k]-1)) for k in fixed}
    return dict(source=MOGHADDAM,locator='Tables 3/4',basis='One kg dry fruit/vegetable waste; reconstructed CHONS and 8.091 kg water',
        assumptions=['Density 1 kg/L for nitrogen conversion','Oxygen by mass difference',
            'CGE applied as proportional biochemical availability for this screen only','No ionic/mineral speciation'],
        unconstrained_product_predictions=comparison,equilibrium_diagnostic=diagnostic,
        fixed_product_calibration=calibration,
        transfers_to_mixed_baseline=False)


def review_system(result):
    system=result.native_system;p=result.properties;failures=[]
    inputs=physical_feeds(system);outputs=list(system.products)
    mass_in=sum(s.F_mass for s in inputs);mass_out=sum(s.F_mass for s in outputs)
    element_residual=sum((element_flow(s) for s in outputs),np.zeros(5))-sum((element_flow(s) for s in inputs),np.zeros(5))
    tolerance=max(1e-5,mass_in*1e-8)
    if abs(mass_out-mass_in)>tolerance:failures.append('boundary mass')
    if max(abs(element_residual*ATOMIC))>tolerance:failures.append('boundary CHONS')
    ash=sum(s.imass['Ash'] for s in outputs)-sum(s.imass['Ash'] for s in inputs)
    if abs(ash)>tolerance:failures.append('boundary minerals')
    power=system.power_utility.rate*3600
    heat=sum(h.unit_duty for u in system.units for h in u.heat_utilities)
    energy_out=sum(p.enthalpy(s) for s in outputs);energy_in=sum(p.enthalpy(s) for s in inputs)
    energy_residual=energy_out-energy_in-heat-power
    unit_rows={}
    for u in system.units:
        ins=physical_inputs(u)
        mass=sum(s.F_mass for s in u.outs)-sum(s.F_mass for s in ins)
        elements=sum((element_flow(s) for s in u.outs),np.zeros(5))-sum((element_flow(s) for s in ins),np.zeros(5))
        q=sum(h.unit_duty for h in u.heat_utilities);w=u.power_utility.rate*3600
        residual=sum(p.enthalpy(s) for s in u.outs)-sum(p.enthalpy(s) for s in ins)-q-w
        name=u.ID.removeprefix(system.ID+'_')
        unit_rows[name]=dict(mass_residual_kg_h=float(mass),element_residual_kg_h=(elements*ATOMIC).tolist(),
            energy_residual_kJ_h=float(residual),heat_kJ_h=float(q),power_kW=float(u.power_utility.rate))
        if abs(mass)>tolerance:failures.append(name+' mass')
        if max(abs(elements*ATOMIC))>tolerance:failures.append(name+' CHONS')
        if abs(residual)>max(1.,abs(energy_in)*1e-7):failures.append(name+' energy')
    if abs(energy_residual)>max(1.,abs(energy_in)*1e-7):failures.append('boundary energy')
    negative=[name for name,s in result.native_streams.items() if np.min(np.asarray(s.mol))<-1e-9]
    if negative:failures.append('negative component flows')
    costs=sum(v['installed_usd'] for v in result.equipment)
    if abs(costs-system.installed_equipment_cost)>max(1e-5,costs*1e-9):failures.append('installed capital')
    eq=result.design['equilibrium']
    if eq['relative_element_residual']>1e-8 or eq['stationarity_RT']>1e-3:failures.append('equilibrium convergence')
    identity=result.design['thermodynamic_identity']
    if identity['relative_error']>1e-5:failures.append('EOS fugacity/enthalpy consistency')
    approach=result.design['minimum_recuperator_approach_k']
    if approach is not None and approach+1e-5<result.config.minimum_approach_k:failures.append('heat-recovery temperature cross')
    product=result.native_streams[result.config.route];target=result.design['product_target']
    dry=product.F_mol-product.imol['Water'];purity=float(product.imol[target]/dry) if dry else 0.
    if purity+1e-6<result.config.product_purity:failures.append('product dry purity')
    feed=result.native_streams['feedstock'];dry_feed=feed.F_mass-feed.imass['Water']
    reactor=result.process_units['gasifier'];C_in=element_flow(reactor.ins[0])[0]
    out=reactor.outs[0];C_gas=sum(float(out.imol[k])*out.chemicals[k].atoms.get('C',0.) for k in GAS_IDS)
    return dict(numerical_checks_passed=not failures,failures=failures,
        comparison_ready=False,mass_residual_kg_h=float(mass_out-mass_in),
        element_residual_kg_h=(element_residual*ATOMIC).tolist(),ash_residual_kg_h=float(ash),
        energy_residual_kJ_h=float(energy_residual),unit_checks=unit_rows,negative_streams=negative,
        product_purity_dry_mol=purity,product_rate_kg_h=float(product.F_mass),
        target_rate_kg_h=float(product.imass[target]),target_yield_kg_dry_metric_tonne=float(product.imass[target]/dry_feed*1000),
        carbon_to_molecular_fluid_fraction=float(C_gas/C_in) if C_in else None,
        unconverted_biochemical_kg_h=float(reactor.unconverted_kg_h),
        process_heating_import_mj_h=result.inventory_annual['heat_import_mj']/result.hours,
        heat_recovered_mj_h=result.design['heat_recovered_mj_h'],
        equilibrium_stationarity_RT=eq['stationarity_RT'],thermodynamic_identity=identity,
        independent_water_property_check=result.design['water_property_validation'],
        experimental_mixed_feed_validation_passed=False,
        open_gaps=list(result.notes))
