# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Optional connected feed/dryer recovery with native exchanger cost owners."""
import math
import biosteam as bst
from scipy.optimize import brentq
from .native import Recuperator, sensible_h, enthalpy, add_duty
from .units import SlurryPump, HydrocharDryer

# https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_units.py
# Explicit HXprocess/HXutility and auxiliary exchanger design/cost pattern.
# https://biosteam.readthedocs.io/en/latest/API/units/HXprocess.html
# Screening engineering inputs: U=0.30 kW/m2/K for slurry services,
# U=0.25 kW/m2/K for dryer heating surfaces, LMTD correction=0.80.
# Floating-head stainless shell/tubes provide a native cost proxy; passage
# geometry, cleaning frequency and corrosion need vendor confirmation.
SLURRY_U=.30
DRYER_U=.25
LMTD_FACTOR=.80
LOOP_RETURN_K=403.15  # 130 C: 30 K above 100 C drying temperature.
LOOP_SUPPLY_K=423.15  # 150 C; pressurized liquid water.
LOOP_PUMP_PA=1e6
LOOP_HOT_PA=9e5
LOOP_RETURN_PA=8e5


class RecoveryHX(Recuperator):
    """Native HXprocess sizing/cost with pressure-consistent stream enthalpies."""
    def _run(self):
        cold,hot=self.ins;co,ho=self.outs
        co.copy_like(cold);ho.copy_like(hot)
        co.P=max(101325.,cold.P-self.dP0)
        ho.P=max(101325.,hot.P-self.dP1)
        self.total_heat_transfer=0.
        hc,hh=sensible_h(cold),sensible_h(hot)
        def bypass():
            for inlet,outlet,target in ((cold,co,hc),(hot,ho,hh)):
                if inlet.F_mass:
                    outlet.T=brentq(lambda T:sensible_h(outlet,T)-target,inlet.T-2.,inlet.T+2.)
        if not cold.F_mass or not hot.F_mass or hot.T<=cold.T+self.dT:
            bypass();return
        cap=min(self.cold_outlet_limit,hot.T-self.dT)
        q=max(0.,min(sensible_h(co,cap)-hc,hh-sensible_h(ho,cold.T+self.dT)))
        if not q:
            bypass();return
        co.T=brentq(lambda T:sensible_h(co,T)-hc-q,cold.T-2.,cap+1e-6)
        ho.T=brentq(lambda T:sensible_h(ho,T)-hh+q,cold.T+self.dT-1e-6,hot.T+2.)
        self.total_heat_transfer=q


def dryer_geometry(evaporation):
    volume=evaporation/20.
    diameter=(4*volume/(25*math.pi))**(1/3) if volume else 0.
    area=math.pi*diameter**2*25
    return volume,area,938.866*area/1235.35


class LoopPump(SlurryPump):
    """Native costed pump with a closed-loop flow set by recoverable duty."""
    def _run(self):
        self.network.set_loop_flow()
        super()._run()


class RecoveryDryer(HydrocharDryer):
    """Existing drum capacity proxy plus a separately costed indirect surface.

    Three physical outlets: dried product, evaporated water, returning loop
    water. Auxiliary HXprocess represents the added dryer heating surface;
    it does not add a second heat utility or a second recovered-duty credit.
    """
    _N_ins=2;_N_outs=3
    auxiliary_unit_names=('heating_surface',)

    def _init(self,config,heating_agent):
        super()._init(config,heating_agent)
        self.heating_surface=bst.HXprocess('.'+self.ID+'_surface',thermo=self.thermo,
            U=DRYER_U,ft=LMTD_FACTOR,dT=config.exchanger_approach_k,
            material='Stainless steel/stainless steel',heat_exchanger_type='Floating head')

    def _run(self):
        cake,loop=self.ins;product,vapour,return_water=self.outs
        product.copy_like(cake);vapour.empty();vapour.phase='g'
        dry=cake.F_mass-cake.imass['Water']
        retained=min(cake.imass['Water'],dry*self.config.product_moisture/(1-self.config.product_moisture))
        vapour.imass['Water']=cake.imass['Water']-retained
        product.imass['Water']=retained
        product.T=vapour.T=373.15;product.P=vapour.P=101325.
        return_water.copy_like(loop);return_water.T=LOOP_RETURN_K;return_water.P=LOOP_RETURN_PA

    def required_heat(self):
        self._run()
        _,_,power=dryer_geometry(self.outs[1].F_mass)
        return max(0.,enthalpy(self.outs[0])+enthalpy(self.outs[1])-enthalpy(self.ins[0])-power*3600)

    def _design(self):
        evaporation=self.outs[1].F_mass
        volume,area,power=dryer_geometry(evaporation)
        self.design_results.update({'Peripheral drum area':area,'Evaporated water kg/h':evaporation,
            'Volume m3':volume})
        q=sum(enthalpy(s) for s in self.outs)-sum(enthalpy(s) for s in self.ins)-power*3600
        recovered=enthalpy(self.ins[1])-enthalpy(self.outs[2])
        if q<-1e-3:raise ValueError('Recovered dryer heat exceeds its physical duty')
        add_duty(self,max(q,0.),373.15)
        self.design_results.update({'Recovered heating kJ/h':recovered,'External heating kJ/h':max(q,0.)})
        hx=self.heating_surface;hx._setup()
        ci,hi=hx.ins;co,ho=hx.outs
        ci.empty();ci.phase='l';ci.T=373.15;ci.P=101325.
        ci.imass['Water']=1.
        co.copy_like(ci);co.phase='g'
        latent=co.H-ci.H
        ci.imass['Water']=co.imass['Water']=max(recovered,0.)/latent
        hi.copy_like(self.ins[1]);ho.copy_like(self.outs[2])
        hx.total_heat_transfer=max(recovered,0.)
        hx._summary()


class StagedHeatNetwork:
    """Build explicit high/low feed exchangers and an isolated dryer-water loop."""
    use_explicit_execution_order=True
    def __init__(self,unit,stream,cold,hot,preheated,cooled,config,agent):
        self.config,self.agent=config,agent
        self.dryer=None
        low_feed=stream('low_temperature_preheated_feed')
        high_effluent=stream('high_temperature_recovered_effluent')
        loop_effluent=stream('dryer_heat_recovered_effluent')
        self.loop_return=stream('dryer_loop_return',T=LOOP_RETURN_K,P=LOOP_RETURN_PA)
        self.recycle_streams=(hot,self.loop_return,loop_effluent)
        loop_cold=stream('dryer_loop_pressurized',T=LOOP_RETURN_K,P=LOOP_PUMP_PA)
        self.loop_hot=stream('dryer_loop_supply',T=LOOP_SUPPLY_K,P=LOOP_HOT_PA)
        params=dict(dT=config.exchanger_approach_k,U=SLURRY_U,ft=LMTD_FACTOR,
            material='Stainless steel/stainless steel',heat_exchanger_type='Floating head')
        self.low=unit(RecoveryHX,'low_temperature_recovery',(cold,loop_effluent),(low_feed,cooled),
            dP0=config.preheater_pressure_drop_pa/2,dP1=5e4,**params)
        self.low.cold_outlet_limit=LOOP_RETURN_K
        self.high=unit(RecoveryHX,'high_temperature_recovery',(low_feed,hot),(preheated,high_effluent),
            dP0=config.preheater_pressure_drop_pa/2,dP1=5e4,**params)
        self.high.cold_outlet_limit=config.preheater_max_temperature_k
        self.pump=unit(LoopPump,'dryer_loop_pump',self.loop_return,loop_cold,
            config=config,heating_agent=agent,P=LOOP_PUMP_PA)
        self.pump.network=self
        self.loop=unit(RecoveryHX,'dryer_loop_recovery',(loop_cold,high_effluent),(self.loop_hot,loop_effluent),
            dP0=1e5,dP1=5e4,**params)
        self.loop.cold_outlet_limit=LOOP_SUPPLY_K

    def build_dryer(self,unit,cake,outs):
        self.dryer=unit(RecoveryDryer,'hydrochar_dryer',(cake,self.loop_hot),(*outs,self.loop_return),
            config=self.config,heating_agent=self.agent)

    def set_loop_flow(self):
        hot=self.high.outs[1]
        need=self.dryer.required_heat() if self.dryer is not None and self.dryer.ins[0].F_mass else 0.
        q=0.
        if hot.F_mass and hot.T>=LOOP_SUPPLY_K+self.config.exchanger_approach_k:
            q=min(need,max(0.,sensible_h(hot)-sensible_h(hot,LOOP_RETURN_K+self.config.exchanger_approach_k)))
        probe=self.loop_return.copy();probe.empty();probe.imass['Water']=1.
        probe.T=LOOP_RETURN_K;probe.P=LOOP_PUMP_PA
        h0=sensible_h(probe)
        probe.T=LOOP_SUPPLY_K;probe.P=LOOP_HOT_PA
        delta=sensible_h(probe)-h0
        self.loop_return.empty();self.loop_return.imass['Water']=q/delta if q else 0.
        self.loop_return.T=LOOP_RETURN_K;self.loop_return.P=LOOP_RETURN_PA

    @property
    def total_heat_transfer(self):
        return sum(hx.total_heat_transfer for hx in (self.low,self.high,self.loop))

    def audit(self):
        rows=[]
        for hx in (self.low,self.high,self.loop,self.dryer.heating_surface):
            ci,hi,co,ho=hx.get_streams()
            approaches=[hi.T-co.T,ho.T-ci.T]
            rows.append(dict(unit=hx.ID,duty_MJ_h=hx.total_heat_transfer/1000,
                cold_in_C=ci.T-273.15,cold_out_C=co.T-273.15,
                hot_in_C=hi.T-273.15,hot_out_C=ho.T-273.15,
                terminal_approaches_K=approaches,area_m2=hx.design_results.get('Area',0.)/10.763,
                installed_usd=hx.installed_cost))
            if hx.total_heat_transfer>1e-3 and min(approaches)<self.config.exchanger_approach_k-1e-4:
                raise ValueError('Heat-network terminal approach violation: '+hx.ID)
        if self.high.outs[0].T>self.config.preheater_max_temperature_k+1e-5:
            raise ValueError('Feed fouling-temperature cap exceeded')
        return dict(exchangers=rows,loop_water_kg_h=self.loop_hot.F_mass,
            loop_pump_kW=self.pump.power_utility.rate,slurry_U_kW_m2_K=SLURRY_U,
            dryer_U_kW_m2_K=DRYER_U,LMTD_factor=LMTD_FACTOR,
            feed_temperature_cap_C=self.config.preheater_max_temperature_k-273.15,
            minimum_approach_K=self.config.exchanger_approach_k,
            duty_based_exchangers=True,
            effectiveness_basis='Temperature/approach-constrained duties and native UA/area sizing; no additional fixed 75% duty derating',
            dryer_cost_basis='Existing drum capacity proxy plus native HXprocess indirect heating-surface cost; vendor indirect-dryer quote unresolved',
            loop_basis='Closed pressurized water 130-150 C; pump 8 to 10 bar; 1 bar loss per loop exchanger and dryer surface; no continuous loop makeup or heat loss assumed')
