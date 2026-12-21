# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Native heat-transfer and pressure-vessel algorithms with consistent water H."""
import math
import biosteam as bst
from biosteam.units.design_tools import PressureVessel
from .._thermal_units import WaterHX, WaterRecuperator, BoundedCentrifuge
from CoolProp.CoolProp import PropsSI


def sensible_h(s,T=None):
    """Sensible mixture enthalpy with phase-explicit IAPWS water at saturation."""
    T=s.T if T is None else T
    clone=s.copy();clone.T=T
    water=float(s.imass['Water'])
    if not water:return float(clone.H)
    gas=s.phase=='g'
    pure=bst.Stream(thermo=s.thermo,Water=1.,units='kg/hr',T=T,P=s.P,phase='g' if gas else 'l')
    psat=PropsSI('P','T',T,'Q',0,'Water')
    P=min(s.P,psat*(1-2e-6)) if gas else max(s.P,psat*(1+2e-6))
    h=(PropsSI('Hmass','T',T,'P',P,'Water')-PropsSI('Hmass','T',298.15,'P',101325.,'Water'))/1000
    return float(clone.H)+water*(h-float(pure.H))


def enthalpy(s):return sensible_h(s)+float(s.Hf)


def add_duty(unit,q,T=493.15):
    if abs(q)<1e-6:return
    unit.add_heat_utility(q,298.15 if q>0 else max(T,320.),max(T,310.) if q>0 else 298.15,
        agent=unit.heating_agent if q>0 else None,heat_transfer_efficiency=1.)


class Heater(WaterHX):
    """Native HX area/cost, with an isolated high-temperature heating agent."""
    def _init(self,heating_agent,**kwargs):
        self.heating_agent=heating_agent;super()._init(heat_transfer_efficiency=1.,**kwargs)
    def _design(self,duty=None):
        from biosteam.units.heat_exchange import HX
        q=enthalpy(self.outs[0])-enthalpy(self.ins[0]) if duty is None else duty
        inlet,outlet=self.ins[0],self.outs[0]
        self.add_heat_utility(q,min(inlet.T,outlet.T) if q>0 else max(inlet.T,outlet.T),
            max(inlet.T,outlet.T) if q>0 else min(inlet.T,outlet.T),
            agent=self.heating_agent if q>0 else None,heat_transfer_efficiency=1.,hxn_ok=True)
        HX._design(self)


class Recuperator(WaterRecuperator):
    """Connected cold/hot streams; internal heat recovered exactly once."""
    def _run(self):
        from scipy.optimize import brentq
        cold,hot=self.ins;co,ho=self.outs;co.copy_like(cold);ho.copy_like(hot)
        self.total_heat_transfer=0.
        if not cold.F_mass or not hot.F_mass or hot.T<=cold.T+self.dT:return
        hc,hh=sensible_h(cold),sensible_h(hot)
        q=max(0.,self.recovery_fraction*min(sensible_h(cold,hot.T-self.dT)-hc,
                    hh-sensible_h(hot,cold.T+self.dT)))
        limit=getattr(self,'cold_outlet_limit',hot.T-self.dT)
        q=min(q,max(0.,sensible_h(cold,min(limit,hot.T-self.dT))-hc))
        if q:
            co.T=brentq(lambda T:sensible_h(cold,T)-hc-q,cold.T,hot.T-self.dT)
            ho.T=brentq(lambda T:sensible_h(hot,T)-hh+q,cold.T+self.dT,hot.T)
        self.total_heat_transfer=q


class Condenser(Heater):
    """Restricted total condensation of solvent; permanent gas removed downstream."""
    def _run(self):
        self.outs[0].copy_like(self.ins[0]);self.outs[0].phase='l'
        self.outs[0].T=self.T


class EnergyMixer(bst.Mixer):
    """Native mixing with an IAPWS-consistent adiabatic temperature solve."""
    def _run(self):
        from scipy.optimize import brentq
        super()._run()
        out=self.outs[0]
        if not out.F_mass:return
        target=sum(enthalpy(s) for s in self.ins)
        def objective(T):
            out.T=T
            return enthalpy(out)-target
        low=max(273.16,min(s.T for s in self.ins if s.F_mass)-5)
        high=max(s.T for s in self.ins if s.F_mass)+5
        if objective(low)*objective(high)>0:
            raise ValueError('Mixer temperature not bracketed on the stated phase basis')
        out.T=brentq(objective,low,high)


class Vessel(bst.Unit,PressureVessel):
    _units={**PressureVessel._units,'Total volume':'m3','Working volume':'m3','Number of vessels':'-'}
    _F_BM_default=dict(PressureVessel._F_BM_default)
    _vessel_type='Vertical';_vessel_material='Stainless steel 316'
    def _init(self,config,heating_agent,pressure_pa=None,holding_h=.1):
        self.config,self.heating_agent=config,heating_agent
        self.pressure_pa=pressure_pa;self.holding_h=holding_h
        self.vessel_material='Stainless steel 316'
    def _run(self):self.outs[0].copy_like(self.ins[0])
    def _design(self):
        c=self.config
        working=float(self.ins[0].F_vol)*self.holding_h
        total=working/c.working_volume_fraction
        pressure=self.pressure_pa or self.ins[0].P
        n=max(1,math.ceil(total/c.max_vessel_m3))
        for _ in range(100):
            diameter=(4*max(total,1e-6)/n/(3*math.pi))**(1/3)
            d=self._vessel_design(pressure*c.design_pressure_factor/6894.757293,diameter/.3048,3*diameter/.3048)
            if d['Weight']<=1e6 and d['Length']<=40:break
            n+=1
        else:raise ValueError('No native vessel arrangement within correlation bounds')
        self.design_results.update(d)
        self.design_results.update({'Total volume':total,'Working volume':working,'Number of vessels':n,
            'Operating pressure Pa':pressure,'Design pressure Pa':pressure*c.design_pressure_factor,
            'Operating temperature K':float(self.ins[0].T),
            'Design temperature K':float(self.ins[0].T)+c.design_temperature_margin_k})
    def _cost(self):
        d=self.design_results
        # Native Seider vertical-vessel range:4200-1e6lb,12-40ft.
        # Minimum rated weight/length for undersized service is conservative.
        # https://biosteam.readthedocs.io/en/latest/API/units/design_tools/PressureVessel.html
        w=max(d['Weight'],4200.);length=max(d['Length'],12.)
        d['Cost-rated weight lb']=w;d['Cost-rated length ft']=length
        for name,value in self._vessel_purchase_cost(w,d['Diameter'],length).items():
            self.baseline_purchase_costs[name]=value*d['Number of vessels']


class ProcessWaterCenter(bst.ProcessWaterCenter):
    """Native PWC with local price and its actual mixing/pumping heat balance."""
    network_priority=5
    @property
    def process_water_price(self):return self._local_process_water_price
    @process_water_price.setter
    def process_water_price(self,value):self._local_process_water_price=float(value)
    def _design(self):
        q=sum(enthalpy(s) for s in self.outs)-sum(enthalpy(s) for s in self.ins)
        add_duty(self,q,320.)
    def _cost(self):
        super()._cost()
        add_duty(self,-self.power_utility.rate*3600,320.)


class WaterDistribution(bst.Facility):
    """Connect the PWC supply to independently specified process-water demand."""
    network_priority=6
    _N_ins=1;_N_outs=1
    def _run(self):pass
