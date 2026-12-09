# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Atom-constrained nonideal Gibbs minimization without product-allocation fallback."""
import numpy as np
from scipy.optimize import minimize, linprog
from .chemicals import GAS_IDS, atom_vector
from .process_settings import R


def solve_equilibrium(atoms,chemicals,properties,T,P,fixed=None):
    """Return kmol/h and elemental, stationarity and solver diagnostics."""
    A=np.stack([atom_vector(chemicals[k]) for k in GAS_IDS],axis=1)
    atoms=np.asarray(atoms,dtype=float)
    allowed=np.array([not np.any((A[:,i]>0)&(atoms<1e-14)) for i in range(len(GAS_IDS))])
    rows=atoms>1e-14;indices=np.flatnonzero(allowed);scale=max(float(atoms.max()),1.)
    eq=A[rows][:,allowed];rhs=atoms[rows]/scale
    for ID,amount in (fixed or {}).items():
        row=np.array([1. if GAS_IDS[i]==ID else 0. for i in indices])
        if not row.any() and amount:raise ValueError('Fixed species has unavailable elements: '+ID)
        eq=np.vstack((eq,row));rhs=np.r_[rhs,amount/scale]
    rank=np.linalg.matrix_rank(eq)
    if rank<len(rhs):raise ValueError('Dependent or inconsistent equilibrium constraints')
    # Interior feasible seed from a max-min linear program; no allocated gas slate.
    interior=linprog(np.r_[np.zeros(len(indices)),-1.],
        A_ub=np.c_[-np.eye(len(indices)),np.ones(len(indices))],b_ub=np.zeros(len(indices)),
        A_eq=np.c_[eq,np.zeros(len(rhs))],b_eq=rhs,bounds=(0,None),method='highs')
    if not interior.success:raise ValueError('Reacting inventory/fixed gas constraints are infeasible: '+interior.message)
    def full(v):
        n=np.zeros(8);n[indices]=v;return n
    def mu(v):return properties.chemical_potentials(T,P,full(v))/(R*T)
    def fun(v):return float(full(v)@mu(v))
    def jac(v):return mu(v)[indices]
    seeds=[interior.x[:-1]]
    # Distinct feasible vertices avoid relying on a single initial composition.
    for target in [GAS_IDS.index('H2'),GAS_IDS.index('CH4')]:
        if target not in indices:continue
        obj=np.zeros(len(indices));obj[list(indices).index(target)]=-1.
        lp=linprog(obj,A_eq=eq,b_eq=rhs,bounds=(0,None),method='highs')
        if lp.success:seeds.append(.85*lp.x+.15*seeds[0])
    candidates=[]
    for seed in seeds:
        result=minimize(fun,seed,jac=jac,method='SLSQP',bounds=[(1e-16,None)]*len(indices),
            constraints=[dict(type='eq',fun=lambda v:eq@v-rhs,jac=lambda v:eq)],
            options=dict(ftol=1e-11,maxiter=1500))
        residual=float(np.max(np.abs(eq@result.x-rhs)))
        if result.success and residual<1e-8:candidates.append(result)
    if not candidates:raise RuntimeError('Nonideal HTG equilibrium failed; no empirical fallback: '+result.message)
    result=min(candidates,key=lambda r:r.fun);n=full(result.x)*scale
    positive=result.x>1e-8
    lagrange=np.linalg.lstsq(eq[:,positive].T,jac(result.x)[positive],rcond=None)[0]
    stationarity=float(np.max(np.abs(jac(result.x)[positive]-eq[:,positive].T@lagrange)))
    phi=properties.log_phi(T,P,np.maximum(n,1e-30)/np.maximum(n,1e-30).sum())
    diagnostics=dict(method='CPA-SRK Gibbs minimization, analytic chemical-potential gradient, multi-start SLSQP',
        converged=True,iterations=int(result.nit),feasible_starts=len(candidates),
        element_residual_kmol_h=(A@n-atoms).tolist(),
        relative_element_residual=float(np.max(np.abs(A@n-atoms))/scale),
        stationarity_RT=stationarity,log_fugacity_coefficients=dict(zip(GAS_IDS,phi.tolist())),
        fixed_species_kmol_h=dict(fixed or {}),species_kmol_h=dict(zip(GAS_IDS,n.tolist())),
        candidate_phase='Single supercritical molecular fluid; no electrolyte or graphite equilibrium')
    if stationarity>1e-3:raise RuntimeError('Equilibrium stationarity check failed: '+str(stationarity))
    return n,diagnostics
