# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Material, energy, carbon-target and cost closure on the real native system."""
import numpy as np
from .chemicals import elements, CHAR_IDS, SOLID_IDS
from .native import enthalpy
from .._transport import physical_inputs, physical_feeds


def review_system(result):
    """Return numerical checks separately from published-model readiness."""
    system=result.native_system;failures=[];rows=[]
    for unit in system.units:
        ins=physical_inputs(unit);outs=tuple(unit.outs)
        mi=sum(s.F_mass for s in ins);mo=sum(s.F_mass for s in outs)
        atoms=sum((elements(s) for s in outs),np.zeros(5))-sum((elements(s) for s in ins),np.zeros(5))
        ash=sum(s.imass['Ash'] for s in outs)-sum(s.imass['Ash'] for s in ins)
        q=sum(h.duty for h in unit.heat_utilities);w=unit.power_utility.rate*3600
        energy=sum(enthalpy(s) for s in outs)-sum(enthalpy(s) for s in ins)-q-w
        scale=max(1.,abs(sum(enthalpy(s) for s in ins)),abs(q),abs(w))
        passed=abs(mo-mi)<=max(1e-5,mi*2e-8) and np.max(np.abs(atoms))<=max(1e-7,mi*1e-8) and abs(ash)<=max(1e-6,mi*1e-9)
        row=dict(unit=unit.ID,mass_residual_kg_h=float(mo-mi),CHONS_residual_kmol_h=atoms.tolist(),
                 ash_residual_kg_h=float(ash),energy_residual_kJ_h=float(energy),
                 energy_relative=float(energy/scale),material_passed=bool(passed))
        rows.append(row)
        if not passed:failures.append(unit.ID+': material/element balance')
        if any(np.min(np.asarray(s.mol))<-1e-8 for s in (*ins,*outs)):failures.append(unit.ID+': negative flow')
    feeds=physical_feeds(system);products=tuple(system.products)
    mi=sum(s.F_mass for s in feeds);mo=sum(s.F_mass for s in products)
    overall_atoms=sum((elements(s) for s in products),np.zeros(5))-sum((elements(s) for s in feeds),np.zeros(5))
    energy=sum(enthalpy(s) for s in products)-sum(enthalpy(s) for s in feeds)
    q=sum(h.duty for u in system.units for h in u.heat_utilities)
    w=sum(u.power_utility.rate for u in system.units)*3600
    overall_energy=energy-q-w
    if abs(mi-mo)>max(1e-5,mi*2e-8):failures.append('Overall physical mass balance')
    if np.max(np.abs(overall_atoms))>max(1e-7,mi*1e-8):failures.append('Overall CHONS balance')
    installed=sum(row['installed_usd'] for row in result.equipment)
    if abs(installed-system.installed_equipment_cost)>max(1e-5,installed*1e-9):failures.append('Installed cost ledger')
    conv=result.design['conversion']
    if abs(conv['target_char_C_kmol_h']-conv['realized_char_C_kmol_h'])>1e-7:failures.append('Char carbon target')
    dry=result.design['incoming_dry_kg_h'];feed=result.native_streams['feedstock']
    product=result.native_streams.get('pellets',result.native_streams['hydrochar'])
    product_dry=product.F_mass-product.imass['Water']
    quality=result.design['product_quality']['hydrochar']
    energy_pass=bool(abs(overall_energy)<max(1.,abs(q)+abs(w))*1e-5)
    if not energy_pass:failures.append('Overall energy balance')
    return dict(numerical_checks_passed=not failures,failures=failures,
        published_model_reproduced=False,comparison_ready=False,
        unit_balances=rows,overall_mass_residual_kg_h=float(mo-mi),
        overall_CHONS_residual_kmol_h=overall_atoms.tolist(),
        overall_energy_residual_kJ_h=float(overall_energy),
        energy_checks_passed=energy_pass,
        yield_dry_product_kg_kg_dry_feed=float(product_dry/dry),
        new_char_organic_yield_kg_kg_dry_feed=float(conv['new_char_organic_kg_h']/dry),
        collected_product_kg_h=float(product.F_mass),
        ash_in_product_kg_h=float(product.imass['Ash']),product_water_wt=quality['water_wt'],
        elemental_audit=result.design['elemental_property_audit'],
        retained_unconverted_kg_h=float(sum(product.imass[k] for k in SOLID_IDS if k not in (*CHAR_IDS,'Ash'))),
        missing_kinetics='Final K26 equations/parameters and published lignin-gas inconsistency',
        economic_interpretation='Screening cash flow only; do not rank technologies from this uncalibrated conversion case')
