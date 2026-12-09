# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Association-EOS interface for reaction chemical potentials, flash and energy."""
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from .chemicals import GAS_IDS, EOS_IDS
from .process_settings import R, THERMOPACK


class HydrothermalProperties:
    """CPA-SRK mixtures with database ideal-gas standard states.

    Biochemical residues use their native Hf/Cp models, remain outside reactive
    fluid equilibrium, and contribute explicitly to total enthalpy and volume.
    The model excludes electrolyte speciation and mineral solubility equilibria.
    """
    def __init__(self,chemicals):
        try:
            from thermopack.cpa import cpa
        except ImportError as error:
            raise ImportError('HTG needs thermopack==2.2.3; no ideal-gas fallback is provided') from error
        from thermo import ChemicalConstantsPackage
        self.eos=cpa(EOS_IDS,eos='SRK');self.chemicals=chemicals
        constants,correlations=ChemicalConstantsPackage.from_IDs(
            ['water','carbon dioxide','methane','hydrogen','carbon monoxide','nitrogen','hydrogen sulfide','ammonia'])
        self.Hfg=np.asarray(constants.Hfgs);self.S0g=np.asarray(constants.S0gs)
        self.Cpg=correlations.HeatCapacityGases
        # Water, CO2 and NH3 have association parameters; the other species
        # use the same mixture's nonassociating cubic contribution, not ideal gas.
        # https://thermotools.github.io/thermopack/vcurrent/Component-name-mapping.html
        self.audit=dict(backend='ThermoPack 2.2.3 CPA-SRK',source=THERMOPACK,
            association_species=['Water','CO2','NH3'],nonassociating_species=['CH4','H2','CO','N2','H2S'],
            ideal_reference='Database ideal-gas Hf/S0 and integrated Cp at 298.15 K, 1 bar',
            limitations=['No electrolyte dissociation or mineral solubility model',
                'Default binary parameters and high-temperature extrapolation are not calibrated to the mixed waste',
                'Unconverted biochemical Cp/density remain common-framework estimates'])

    @lru_cache(maxsize=512)
    def ideal_h(self,T):
        return self.Hfg+np.array([c.T_dependent_property_integral(298.15,T) for c in self.Cpg])

    @lru_cache(maxsize=256)
    def standard_mu(self,T):
        entropy=self.S0g+np.array([c.T_dependent_property_integral_over_T(298.15,T) for c in self.Cpg])
        return self.ideal_h(T)-T*entropy

    def log_phi(self,T,P,z):
        return np.asarray(self.eos.thermo(float(T),float(P),np.asarray(z),self.eos.VAPPH)[0])

    def chemical_potentials(self,T,P,n):
        z=np.maximum(n,1e-30);z=z/z.sum()
        return self.standard_mu(T)+R*T*(np.log(z*P/1e5)+self.log_phi(T,P,z))

    @lru_cache(maxsize=32768)
    def fluid_state(self,T,P,z_tuple):
        z=np.array(z_tuple);z=z/z.sum();e=self.eos
        if T>647.096:
            phase=e.VAPPH
            h=float(e.enthalpy(T,P,z,phase,residual=True)[0]);v=float(e.specific_volume(T,P,z,phase)[0])
            return h,v,tuple(z),tuple(z),1.,0.
        flash=e.two_phase_tpflash(T,P,z)
        # ThermoPack returns betaV=betaL=-1 for SINGLEPH. Determine the
        # single-root phase with its EOS classification, not fraction signs.
        # https://thermotools.github.io/thermopack/vcurrent/thermo_methods.html
        if flash.phase==e.SINGLEPH:
            phase=e.guess_phase(T,P,z)
            bv,bl=(1.,0.) if phase==e.VAPPH else (0.,1.)
        elif flash.phase==e.VAPPH:bv,bl=1.,0.
        elif flash.phase==e.LIQPH:bv,bl=0.,1.
        else:bv=float(flash.betaV);bl=float(flash.betaL)
        if bv<1e-12:bv,bl=0.,1.;xl=z;yv=z
        elif bl<1e-12:bv,bl=1.,0.;xl=z;yv=z
        else:xl=np.asarray(flash.x);yv=np.asarray(flash.y)
        h=v=0.
        for fraction,comp,phase in [(bv,yv,e.VAPPH),(bl,xl,e.LIQPH)]:
            if fraction:
                h+=fraction*float(e.enthalpy(T,P,comp,phase,residual=True)[0])
                v+=fraction*float(e.specific_volume(T,P,comp,phase)[0])
        return h,v,tuple(xl),tuple(yv),bv,bl

    def fluid_moles(self,s):return np.array([float(s.imol[k]) for k in GAS_IDS])

    def enthalpy(self,s,T=None,P=None):
        """Total formation+sensible+mixture-departure enthalpy, kJ/h."""
        T=float(s.T if T is None else T);P=float(s.P if P is None else P)
        n=self.fluid_moles(s);total=float(n.sum());h=0.
        if total:
            state=self.fluid_state(T,P,tuple(n/total));h=float(n@self.ideal_h(T))+total*state[0]
        for c in s.chemicals:
            if c.ID in GAS_IDS:continue
            m=float(s.imol[c.ID])
            if m:
                sensible=c.H(T,P) if c.locked_state else c.H(c.phase_ref,T,P)
                h+=m*(float(c.Hf or 0.)+float(sensible))
        return h

    def volume(self,s,T=None,P=None):
        """Mixture volume, m3/h, including separate biochemical/mineral volume."""
        T=float(s.T if T is None else T);P=float(s.P if P is None else P)
        n=self.fluid_moles(s);total=float(n.sum())
        v=total*1000*self.fluid_state(T,P,tuple(n/total))[1] if total else 0.
        for c in s.chemicals:
            if c.ID not in GAS_IDS:
                m=float(s.imass[c.ID]);v+=m/(2500. if c.ID=='Ash' else 1400.)
        return float(v)

    def temperature_at_h(self,s,h,low=278.15,high=1200.):
        f=lambda T:self.enthalpy(s,T=T)-h
        if f(low)*f(high)>0:
            raise ValueError(f'CPA enthalpy target not bracketed: {s.ID}, P={s.P}, target={h}, '
                f'H({low})={f(low)+h}, H({high})={f(high)+h}, fluid_kmol_h={self.fluid_moles(s).tolist()}')
        return brentq(f,low,high,xtol=1e-7)

    def flash(self,s,T,P):
        n=self.fluid_moles(s);total=n.sum()
        if not total:return np.zeros(8),np.zeros(8)
        state=self.fluid_state(float(T),float(P),tuple(n/total))
        return total*state[4]*np.array(state[3]),total*state[5]*np.array(state[2])

    def identity_check(self,T=673.15,P=30e6):
        """Check residual enthalpy against the fugacity temperature derivative."""
        z=np.array([.80,.07,.07,.03,.01,.01,.005,.005]);dt=.01
        h=float(self.eos.enthalpy(T,P,z,self.eos.VAPPH,residual=True)[0])
        derivative=(self.log_phi(T+dt,P,z)-self.log_phi(T-dt,P,z))/(2*dt)
        calculated=-R*T*T*float(z@derivative)
        return dict(temperature_k=T,pressure_pa=P,residual_H_J_mol=h,
            fugacity_derived_H_J_mol=calculated,relative_error=abs(calculated-h)/max(abs(h),1.))

    def water_reference_check(self,T,P):
        """Independent pure-water density screen against IAPWS-95."""
        from chemicals.iapws import iapws95_rho
        z=np.zeros(8);z[0]=1.
        phase=self.eos.VAPPH if T>647.096 else self.eos.LIQPH
        predicted=.01801528/float(self.eos.specific_volume(T,P,z,phase)[0])
        reference=float(iapws95_rho(T,P));error=predicted/reference-1
        return dict(temperature_K=T,pressure_Pa=P,CPA_density_kg_m3=predicted,
            IAPWS95_density_kg_m3=reference,relative_error=error,
            screening_tolerance=.05,passed=abs(error)<=.05,
            source='https://iapws.org/relguide/IAPWS-95.html',
            scope='Pure-water density screen only; passing does not validate mixture fugacities')
