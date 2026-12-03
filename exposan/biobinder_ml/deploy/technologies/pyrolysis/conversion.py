# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Element-constrained calibration of pyrolysis and hydroprocessing yields."""
import numpy as np
from scipy.optimize import minimize, linprog
from .._thermal_chemistry import ATOMIC, ELEMENTS, atom_vector

GASES = ('CO', 'CO2', 'CH4', 'Ethane', 'H2', 'Water', 'NH3', 'H2S')
# PNNL-23053 Table 2, dry-feed CHONS wt%; normalize the organic fraction.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
WOOD_ULTIMATE = np.array((.5094, .0604, .4190, .0017, .0003))/.9908


def mass_elements(chemical):
    return atom_vector(chemical)*ATOMIC/chemical.MW


def _fit(A, b, rows, targets, weights, inequalities=None):
    weights = np.asarray(weights)/max(weights)
    R = np.asarray(rows)*weights[:, None]
    t = np.asarray(targets)*weights
    feasible = linprog(np.zeros(A.shape[1]), A_eq=A, b_eq=b,
                       A_ub=-inequalities if inequalities is not None else None,
                       b_ub=np.zeros(len(inequalities)) if inequalities is not None else None,
                       bounds=(0, None), method='highs')
    if not feasible.success:
        raise ValueError('No nonnegative element-balanced conversion is feasible')
    constraints = [{'type':'eq', 'fun':lambda x:A@x-b, 'jac':lambda x:A}]
    if inequalities is not None:
        constraints.append({'type':'ineq', 'fun':lambda x:inequalities@x,
                            'jac':lambda x:inequalities})
    result = minimize(lambda x: .5*np.sum((R@x-t)**2), feasible.x,
        jac=lambda x: R.T@(R@x-t), bounds=[(0., None)]*len(feasible.x),
        constraints=constraints,
        method='SLSQP', options={'ftol':1e-13, 'maxiter':2000})
    if not result.success or np.max(np.abs(A@result.x-b)) > 1e-8:
        raise ValueError(f'Yield calibration did not converge: {result.message}')
    return np.maximum(result.x, 0.)


def molecular_pyrolysis_yields(ultimate,chemicals,config,ash_daf):
    """Fit F-2 molecular yields and F-4 char targets with exact feed CHONS."""
    from .appendix_f import BIO_OIL, RAW_IDS, CHAR_WT_PERCENT, normalized_profile
    # PNNL-23053 Tables F-2/F-4 and Table 5: dry organic oil 64%, water 12%,
    # gas 12%, char+ash 12%; char at 500 C is 83.03%C/1.14%H/6.56%O/1.37%N.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    profile=normalized_profile(BIO_OIL)
    n=len(RAW_IDS); count=n+5+len(GASES); eye=np.eye(count)
    A=np.column_stack((*[mass_elements(chemicals[k]) for k in RAW_IDS],np.eye(5),
                       *[mass_elements(chemicals[k]) for k in GASES]))
    oil=np.r_[np.ones(n),np.zeros(count-n)]
    char=np.r_[np.zeros(n),np.ones(5),np.zeros(len(GASES))]
    water=eye[n+5+GASES.index('Water')]
    gas=np.zeros(count)
    for j,key in enumerate(GASES):
        if key!='Water': gas[n+5+j]=1.
    targets=config.yield_targets_daf or dict(oil=.64/.991,char=.111/.991,gas=.12/.991,water=.12/.991)
    rows=[oil,char,gas,water]; values=[targets[k] for k in ('oil','char','gas','water')]; weights=[30.]*4
    for j,ID in enumerate(RAW_IDS):
        rows.append(eye[j]-profile[ID]*oil); values.append(0.)
        weights.append(50./max(profile[ID],.002)**.25)
    # Table 5 gas composition: CO/CO2/CH4/C2+ = 46/43/6/5 wt%; ethane
    # represents the C2+ fraction. No gas mass is assigned to reaction water.
    for j,value in enumerate((.46,.43,.06,.05,0.,0.,0.,0.)):
        if GASES[j]=='Water': continue
        rows.append(eye[n+5+j]-value*gas); values.append(0.); weights.append(50.)
    organic_char=np.array([CHAR_WT_PERCENT[e] for e in ELEMENTS]); organic_char/=organic_char.sum()
    for j,value in enumerate(organic_char):
        rows.append(eye[n+j]-value*char); values.append(0.); weights.append(25.)
    inequalities=np.array((eye[n]-.65*char,.98*char-eye[n],.06*char-eye[n+1],
                           .30*char-eye[n+2],.15*char-eye[n+3],.10*char-eye[n+4]))
    x=_fit(A,np.asarray(ultimate),rows,values,weights,inequalities)
    oil_mass=float(oil@x); char_mass=float(char@x)
    oil_elements=A[:,:n]@x[:n]
    return dict(oil=oil_mass,char=char_mass,gas=float(gas@x),water=float(water@x),
        oil_ultimate=(oil_elements/oil_mass).tolist(),char_ultimate=(x[n:n+5]/char_mass).tolist(),
        oil_components_daf={k:float(x[j]) for j,k in enumerate(RAW_IDS)},
        oil_mass_fractions={k:float(x[j]/oil_mass) for j,k in enumerate(RAW_IDS)},
        species={k:float(x[n+5+j]) for j,k in enumerate(GASES)},targets=targets,
        target_residuals={k:float(row@x-targets[k]) for k,row in (('oil',oil),('char',char),('gas',gas),('water',water))},
        element_residual=(A@x-ultimate).tolist(),
        feed_distance_from_wood=float(np.max(np.abs(np.asarray(ultimate)-WOOD_ULTIMATE))))


HYDRO_GASES=('CO','CO2','CH4','Ethane','Propane','Butane','Pentane','H2','Water','NH3','H2S')


def molecular_hydrotreating_yields(oil_ultimate,chemicals,hydrogen):
    """Reconcile F-6 molecular output and Table 8 carbon retention with CHONS."""
    from .appendix_f import UPGRADED_OIL, UPGRADED_IDS, normalized_profile
    # PNNL-23053 Table F-6 dry molecular profile, F-7 bulk properties;
    # Table 8 carbon retention=0.68; Appendix C H2 uptake=0.058 kg/kg dry oil.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    profile=normalized_profile(UPGRADED_OIL)
    n=len(UPGRADED_IDS); count=n+len(HYDRO_GASES); eye=np.eye(count)
    A=np.column_stack([mass_elements(chemicals[k]) for k in (*UPGRADED_IDS,*HYDRO_GASES)])
    b=np.asarray(oil_ultimate).copy(); b[1]+=hydrogen
    oil=np.r_[np.ones(n),np.zeros(len(HYDRO_GASES))]
    water=eye[n+HYDRO_GASES.index('Water')]
    gas=np.r_[np.zeros(n),np.ones(len(HYDRO_GASES))]-water
    carbon=np.r_[A[0,:n],np.zeros(len(HYDRO_GASES))]
    rows=[oil,gas,water,carbon]; targets=[.44,.26,.29,.68*oil_ultimate[0]]; weights=[60.,15.,30.,100.]
    for j,ID in enumerate(UPGRADED_IDS):
        rows.append(eye[j]-profile[ID]*oil); targets.append(0.); weights.append(100./max(profile[ID],.002)**.25)
    # Appendix C second-stage offgas yields, normalized within the gas phase.
    gas_profile=np.array((.005,.099,.047,.037,.026,.026,.035,0.,0.,0.,.000025)); gas_profile/=gas_profile.sum()
    for j,ID in enumerate(HYDRO_GASES):
        if ID=='Water':continue
        rows.append(eye[n+j]-gas_profile[j]*gas);targets.append(0.);weights.append(20.)
    x=_fit(A,b,rows,targets,weights)
    oil_mass=float(oil@x)
    return dict(oil=oil_mass,gas=float(gas@x),water=float(water@x),hydrogen=hydrogen,
        oil_ultimate=((A[:,:n]@x[:n])/oil_mass).tolist(),
        oil_components={k:float(x[j]) for j,k in enumerate(UPGRADED_IDS)},
        oil_mass_fractions={k:float(x[j]/oil_mass) for j,k in enumerate(UPGRADED_IDS)},
        species={k:float(x[n+j]) for j,k in enumerate(HYDRO_GASES)},
        target_residuals=dict(oil=oil_mass-.44,gas=float(gas@x)-.26,water=float(water@x)-.29),
        element_residual=(A@x-b).tolist())


def formula(ultimate):
    atoms = np.asarray(ultimate)/ATOMIC
    atoms /= atoms[0] if atoms[0] > 1e-14 else max(atoms)
    # ThermoSTEAM's formula parser does not accept scientific notation for
    # atom counts. Keep small heteroatom contents in fixed-point notation.
    return ''.join(e+format(float(value), '.16f').rstrip('0').rstrip('.')
                   for e,value in zip(ELEMENTS,atoms) if value > 1e-14)
