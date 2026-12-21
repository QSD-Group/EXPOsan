# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""HTC conversion, wet handling and restricted water flashing as BioSTEAM Units."""
import math
import biosteam as bst
from biosteam.units.decorators import cost
from scipy.optimize import brentq
from CoolProp.CoolProp import PropsSI
from .native import Vessel, BoundedCentrifuge, enthalpy, add_duty
from .chemicals import SOLID_IDS, AQ_IDS


# D17 Table4 crusher BM=10739 EUR2015, §3.6 reference2500kg wet GM/h,
# 1USD=.87EUR; CEPCI2015=557 in installed BioSTEAM index table. BM=1
# prevents a second installation factor. n=.60 is an engineering scaling
# assumption, not a reported D17 exponent. Quoted BM base is not purchase cost.
# https://doi.org/10.3390/en10020211
@cost('Grinding flow',S=2500.,units='kg/hr',cost=10739/.87,CE=557.,n=.6,BM=1.)
class WetGrinder(bst.Unit):
    _units={'Grinding flow':'kg/hr'}
    cost_kind='bare-module base; purchase cost unavailable'
    cost_source='https://doi.org/10.3390/en10020211'
    def _init(self,grind_fraction,heating_agent):
        self.grind_fraction,self.heating_agent=grind_fraction,heating_agent
    def _run(self):self.outs[0].copy_like(self.ins[0])
    def _design(self):
        flow=self.ins[0].F_mass*self.grind_fraction
        self.design_results['Grinding flow']=flow
        # D17 AppendixA.1 EqA1: Wi13kWh/t,20->.8mm, mechanicaleta=.40.
        # Sludge share bypasses size reduction by default.
        power=.3162*flow/1000*13*(1/math.sqrt(.8)-1/math.sqrt(20))/.4
        self.add_power_utility(power);add_duty(self,-power*3600,320.)


class SlurryMixer(bst.MixTank):
    """Native tank sizing/cost with D17 impeller-power relation."""
    _N_ins=2
    def _init(self,config,heating_agent):
        self.config,self.heating_agent=config,heating_agent
        super()._init(tau=config.mixing_time_h,V_wf=.8,kW_per_m3=0.,vessel_material='Stainless steel')
    def _run(self):
        feed,water=self.ins;water.empty()
        dry=feed.F_mass-feed.imass['Water']
        water.imass['Water']=max(dry/self.config.slurry_solids-feed.F_mass,0.)
        self.outs[0].mix_from(self.ins)
    def _cost(self):
        super()._cost()
        V=self.design_results['Total volume'];n=self.parallel.get('self',1)
        diameter=(4*V/n/math.pi)**(1/3);impeller=.892*diameter
        rho=self.outs[0].F_mass/self.outs[0].F_vol
        # D17 AppendixA.2 EqsA2,A3:70rpm,mu1Pa.s,Np94.043Re^-0.599,
        # Di/Dm=.892,motoreta=.80. Slurry viscosity is a screening proxy.
        speed=70/60;Re=rho*speed*impeller**2/1.
        power=94.043*Re**(-.599)*speed**3*impeller**5*rho/.8/1000
        self.power_utility.consumption=power
        q=enthalpy(self.outs[0])-sum(enthalpy(s) for s in self.ins)-power*n*3600
        # BioSTEAM multiplies heat utilities by parallel['self']; q is the
        # total train duty, so register one tank's share before that scaling.
        # https://biosteam.readthedocs.io/en/latest/API/Unit.html
        add_duty(self,q/n,320.)
        self.design_results['Slurry density kg/m3']=rho


class SlurryPump(bst.Pump):
    """Native pump cost/parallelization, with D17 eta=.5 hydraulic demand."""
    def _init(self,config,heating_agent,P):
        self.config,self.heating_agent=config,heating_agent
        super()._init(P=P,material='Stainless steel')
    def _design(self):
        super()._design()
        if not self.design_results:return
        n=self.parallel.get('self',1)
        power=self.ins[0].F_vol*max(self.P-self.ins[0].P,0.)/3600/1000/self.config.pump_efficiency
        self.design_results['Power']=power*1.341/n
        self.design_results['Efficiency']=self.config.pump_efficiency
        from biosteam.units.design_tools import nearest_NEMA_motor_size
        self.design_results['Motor size']=nearest_NEMA_motor_size(self.design_results['Power'])
        self.power_utility.consumption=power/n
        q=enthalpy(self.outs[0])-enthalpy(self.ins[0])-power*3600
        add_duty(self,q,320.)


class HTCReactor(Vessel):
    """Isothermal PFR/batch-equivalent trajectory, not a solved CSTR."""
    def _init(self,config,heating_agent,pressure_pa):
        super()._init(config,heating_agent,pressure_pa,holding_h=config.residence_time_h)
    def _run(self):
        from .legacy.conversion import convert
        self.conversion_audit=convert(self.ins[0],self.outs[0],self.config)
        self.outs[0].P=self.pressure_pa
    def _design(self):
        super()._design()
        # Hf + sensible H route. No additional500kJ/kg D17 exotherm is added.
        # https://doi.org/10.3390/en10020211 AppendixA.5 reaction-heat sensitivity.
        q=enthalpy(self.outs[0])-enthalpy(self.ins[0])
        self.design_results['Reaction duty kJ/h']=q
        add_duty(self,q,self.config.temperature_k)


class RestrictedFlash(Vessel):
    """Adiabatic pure-water flash with all nonvolatile solids/organics bypassed."""
    _N_outs=2
    def _init(self,config,heating_agent,P):
        super()._init(config,heating_agent,P,holding_h=.1)
    def _run(self):
        feed=self.ins[0];vapour,liquid=self.outs
        vapour.empty();vapour.phase='g';liquid.copy_like(feed);liquid.phase='l'
        pressure=min(self.pressure_pa,feed.P)
        tsat=PropsSI('T','P',pressure,'Q',0,'Water')
        # D17 Fig2/AppendixA.7:staged flash, secondstage2bar.
        # Restricted solvent approximation; gas dissolution/organic VLE omitted.
        # https://doi.org/10.3390/en10020211
        for ID in ('CO2','H2'):
            vapour.imol[ID]=liquid.imol[ID];liquid.imol[ID]=0.
        for s in self.outs:s.P=pressure;s.T=min(tsat,feed.T)
        water=float(feed.imass['Water']);target=enthalpy(feed)
        def balance(m):
            liquid.imass['Water']=water-m;vapour.imass['Water']=m
            return enthalpy(liquid)+enthalpy(vapour)-target
        if feed.T>=tsat and balance(0)<0:
            if balance(water)<0:raise ValueError('Flash would fully vaporize solvent; expand flash model')
            evaporation=brentq(balance,0.,water);balance(evaporation)
        else:
            liquid.imass['Water']=water
            def thermal(T):
                vapour.T=liquid.T=T
                return enthalpy(liquid)+enthalpy(vapour)-target
            if thermal(273.16)*thermal(max(feed.T,tsat))<=0:
                T=brentq(thermal,273.16,max(feed.T,tsat));thermal(T)
            else:raise ValueError('Restricted flash cannot close energy')
        self.flash_energy_residual=enthalpy(liquid)+enthalpy(vapour)-target
    def _design(self):
        # Gas disengagement:5s vapor plus6min liquid holdup, engineering rule.
        self.holding_h=(self.outs[0].F_vol*5/3600+self.outs[1].F_vol*.1)/max(self.ins[0].F_vol,1e-12)
        super()._design()
        self.design_results['Vapor volume m3/h']=float(self.outs[0].F_vol)
        self.design_results['Energy residual kJ/h']=self.flash_energy_residual


class Dewatering(BoundedCentrifuge):
    """Native centrifuge cost with explicit D17 scroll-bowl mechanical power."""
    def _init(self,heating_agent,**kwargs):
        self.heating_agent=heating_agent;super()._init(**kwargs)
    def _run(self):
        feed=self.ins[0]
        solids=sum(float(feed.imass[ID])*float(self.isplit[ID]) for ID in SOLID_IDS)
        dissolved=sum(float(feed.imass[ID]) for ID in AQ_IDS)
        water=float(feed.imass['Water']);m=self.moisture_content
        denominator=water*(1-m)-m*dissolved
        entrainment=min(1.,m*solids/denominator) if denominator>0 else 1.
        # Native cake moisture is a water fraction; mother liquor carries its
        # dissolved organics with entrained water, not a pure-water wash.
        # D17 AppendixA.8 uses50wt%aqueous solution instead. This explicit
        # water-only moisture convention is a documented small difference.
        # https://doi.org/10.3390/en10020211
        for ID in AQ_IDS:self.isplit[ID]=entrainment
        super()._run()
    def _cost(self):
        super()._cost()
        # D17 AppendixA.8 EqA5:bowlD=.25m,5000rpm;
        # printed speed convention omega*D_discharge, Dsolid=.5Dbowl,
        # Dliquid=.6Dbowl,Wnl=.5(Ws+Wl),eta=.85. The source uses discharge
        # diameter rather than radius; retain/report that convention explicitly.
        # https://doi.org/10.3390/en10020211
        omega=5000*2*math.pi/60;diameter=.25
        solid_flow=sum(float(self.ins[0].imass[ID]) for ID in SOLID_IDS)
        liquid_flow=self.ins[0].F_mass-solid_flow
        ws=solid_flow/3600*(omega*diameter*.5)**2
        wl=liquid_flow/3600*(omega*diameter*.6)**2
        n=self.parallel.get('self',1)
        power=1.5*(ws+wl)/.85/1000
        self.power_utility.consumption=power/n
        self.design_results['Mother-liquor entrainment fraction']=float(self.isplit['AceticAcid'])
        self.design_results['D17 motor kW']=power
        q=sum(enthalpy(s) for s in self.outs)-enthalpy(self.ins[0])-power*3600
        add_duty(self,q,320.)


# Native DrumDryer correlation:CE525.4,S1235.35m2,BM2.06,n.6.
# https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/drying.html
@cost('Peripheral drum area',CE=525.4,ub=7854.,BM=2.06,S=1235.35,
      units='m2',n=.6,cost=.52*2268000,kW=938.866)
class HydrocharDryer(bst.Unit):
    _N_outs=2
    _units={'Peripheral drum area':'m2'}
    def _init(self,config,heating_agent):self.config,self.heating_agent=config,heating_agent
    def _run(self):
        feed=self.ins[0];product,vapour=self.outs
        product.copy_like(feed);vapour.empty();vapour.phase='g'
        dry=feed.F_mass-feed.imass['Water']
        retained=min(feed.imass['Water'],dry*self.config.product_moisture/(1-self.config.product_moisture))
        vapour.imass['Water']=feed.imass['Water']-retained;product.imass['Water']=retained
        # Indirect evaporation at1atm:water vapor100C, cake cooled separately.
        # D17 moisture50->8wt%; native drum geometry is a different cost proxy.
        # https://doi.org/10.3390/en10020211 AppendixA.9
        product.T=373.15;vapour.T=373.15;product.P=vapour.P=101325.
    def _design(self):
        evaporation=self.outs[1].F_mass
        volume=evaporation/20.
        D=(4*volume/(25*math.pi))**(1/3) if volume else 0.
        area=math.pi*D**2*25
        self.design_results['Peripheral drum area']=area
        self.design_results['Evaporated water kg/h']=evaporation
        self.design_results['Volume m3']=volume
        power=938.866*area/1235.35
        q=sum(enthalpy(s) for s in self.outs)-enthalpy(self.ins[0])-power*3600
        add_duty(self,q,373.15)


class GasCondensateSeparator(bst.Unit):
    """Restricted permanent-gas removal; all water enters the liquid outlet."""
    _N_outs=2
    def _run(self):
        gas,water=self.outs;water.copy_like(self.ins[0]);gas.empty();gas.phase='g'
        water.phase='l'
        gas.T=water.T;gas.P=water.P
        for ID in ('CO2','H2'):
            gas.imol[ID]=water.imol[ID];water.imol[ID]=0.


class Pelletizer(bst.PelletMill):
    def _init(self,heating_agent):
        self.heating_agent=heating_agent;super()._init(kW=.051)
    def _cost(self):
        super()._cost()
        # D17 AppendixA.10:51kWh/tonne pellets; all motor heat rejected.
        # https://doi.org/10.3390/en10020211
        add_duty(self,-self.power_utility.rate*3600,320.)


class CondensateConditioning(bst.MixTank):
    """Hold recovered solvent with explicit conditioning power and service price."""
    _N_ins=1
    def _init(self,config,heating_agent):
        self.config,self.heating_agent=config,heating_agent
        # Engineering hold-up15min; native tank capital, not a complete GAC train.
        # https://biosteam.readthedocs.io/en/latest/API/units/tank.html
        super()._init(tau=.25,V_wf=.8,kW_per_m3=0.,vessel_material='Stainless steel')
    def _cost(self):
        super()._cost()
        n=self.parallel.get('self',1)
        power=self.ins[0].F_vol*(self.config.treatment_kwh_m3 or 0.)
        self.power_utility.consumption=power/n
        add_duty(self,-power/n*3600,320.)
