# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Local thermo with explicit hydrochar CHO endmembers and aqueous molecules."""
import numpy as np
from .._thermal_chemistry import pseudo, FEED_FORMULAS, atom_vector, ATOMIC, ELEMENTS
from .feedstock_basis import IDS

CHAR_IDS=('HydrocharA','HydrocharB','HydrocharC')
AQ_IDS=('Glucose','Xylose','HMF','Furfural','AceticAcid','Phenol')
SOLID_IDS=(*IDS,*CHAR_IDS)


def create_thermo(basis):
    """Create isolated ThermoSTEAM chemicals; never replace global thermo."""
    import thermosteam as tmo
    chemicals=[tmo.Chemical('Water')]
    chemicals.extend(tmo.Chemical(ID,phase='g') for ID in ('CO2','H2','N2','O2','CO','CH4','NH3','H2S','SO2'))
    formulas={**FEED_FORMULAS,'NonstructuralCarbohydrates':'C6H12O6','UnresolvedOrganics':'C6H12O6'}
    for ID in IDS:
        if ID=='Ash':
            ash=tmo.Chemical.blank('Ash',MW=1.,phase='s');ash.default()
            ash.V.add_model(1/2500000.,top_priority=True)
            ash.Cn.add_model(.8,top_priority=True);ash.Hf=ash.HHV=ash.LHV=0.
            chemicals.append(ash)
        else:
            # Shared feed formulas and Cp=1.5 kJ/(kg K), rho=1400 kg/m3.
            # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_components.py
            chemicals.append(pseudo(ID,formulas[ID],'s',1400.))
    # Element-constrained screening endmembers, NOT measured hydrochar formulae.
    # H/C=.6-1.2, O/C=.15-.6 span a bounded closure region. Infeasible targets
    # raise explicitly. Ash-free char mass is C flow / organic carbon fraction.
    # HHV follows Channiwala-Parikh; Hf is set from HHV by the shared helper.
    # https://doi.org/10.1016/S0016-2361(01)00186-7
    for ID,formula in zip(CHAR_IDS,('C1H0.8O0.3','C1H0.6O0.6','C1H1.2O0.15')):
        chemicals.append(pseudo(ID,formula,'s',1500.,cp=1.5))
    # D17 AppendixA.5:diathermic oil Cp2.5kJ/(kg K),300->265C.
    # C20H42 formula and800kg/m3 are utility-only screening surrogates.
    # https://doi.org/10.3390/en10020211
    chemicals.append(pseudo('ThermalOil','C20H42','l',800.,cp=2.5))
    # K23 §2.2: glucose/HMF, xylose/furfural and residual acids/phenolics.
    # https://doi.org/10.1016/j.biteb.2023.101643
    # Liquid locks keep the restricted pure-water flash from inventing VLE
    # for glucose/HMF. Aqueous nonideality/dissolved gas are unmodeled.
    for ID,search in [('Glucose','50-99-7'),('Xylose','58-86-6'),('HMF','67-47-0'),
                      ('Furfural','98-01-1'),('AceticAcid','64-19-7'),('Phenol','108-95-2')]:
        c=tmo.Chemical(ID,search_ID=search,phase='l');c.default();chemicals.append(c)
    chems=tmo.Chemicals(chemicals);chems.compile()
    return tmo.Thermo(chems, cache=True)


def elements(stream):
    """CHONS in kmol atoms/h; ash is an independent inert inventory."""
    return sum((float(stream.imol[c.ID])*atom_vector(c) for c in stream.chemicals),np.zeros(5))


def feed_property_audit(basis,thermo):
    """Quantify the formula reinterpretation caused by resolving a glucose lump."""
    chems=thermo.chemicals
    resolved=sum((v/chems[k].MW*atom_vector(chems[k]) for k,v in basis.wet_composition.items()),np.zeros(5))*ATOMIC
    legacy=np.zeros(5)
    for k,v in basis.feedstock.composition.items():
        if k in ('Water','Ash'):continue
        formula=FEED_FORMULAS.get(k,'C6H12O6')
        # The legacy molecular formula is evaluated, not fitted to the split.
        from chemicals.elements import simple_formula_parser
        atoms=simple_formula_parser(formula)
        mw=sum(atoms.get(e,0)*a for e,a in zip(ELEMENTS,ATOMIC))
        legacy+=v/mw*np.array([atoms.get(e,0) for e in ELEMENTS])*ATOMIC
    water=basis.wet_composition['Water']
    legacy+=water/chems.Water.MW*atom_vector(chems.Water)*ATOMIC
    hhv=sum(v*max(chems[k].HHV or 0.,0)/chems[k].MW/1000 for k,v in basis.wet_composition.items())
    return dict(resolved_CHONS_kg_per_kg_wet=dict(zip(ELEMENTS,resolved.tolist())),
        legacy_CHONS_kg_per_kg_wet=dict(zip(ELEMENTS,legacy.tolist())),
        delta_CHONS_kg_per_kg_wet=dict(zip(ELEMENTS,(resolved-legacy).tolist())),
        resolved_HHV_MJ_kg_wet=hhv,
        reconciliation='Mass totals preserved; structural chemical identities replace glucose-lump ultimate assumptions. No claim of unchanged elemental analysis.',
        measured_ultimate_analysis_available=False,unresolved_formula='glucose screening surrogate')
