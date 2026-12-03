# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Native design/utility algorithms with capital owned by Appendix B decorators."""
from contextlib import contextmanager
import math
import biosteam as bst
from thermosteam.equilibrium import DewPoint,BubblePoint
from biosteam.units.heat_exchange import HX
from biosteam.units.design_tools import PressureVessel


@contextmanager
def process_heat(agent):
    """Make a local high-temperature agent available to native column auxiliaries."""
    original=bst.HeatUtility.heating_agents
    try:
        bst.HeatUtility.heating_agents=[*original,agent]
        yield
    finally:
        bst.HeatUtility.heating_agents=original


def suppress_capital(unit):
    """Keep native design and utilities; avoid a duplicate capital correlation."""
    unit._cost=lambda:None
    for auxiliary in unit.auxiliary_units: suppress_capital(auxiliary)


class DesignHX(bst.HXutility):
    """Native enthalpy, phase change, LMTD, U and area; report capital externally."""
    def _init(self,heating_agent=None,**kwargs):
        self.heating_agent=heating_agent
        super()._init(heat_transfer_efficiency=1.,**kwargs)
    def _design(self,duty=None):
        q=self.Hnet if duty is None else duty
        if abs(q)<1e-7:return
        inlet,outlet=self.ins[0],self.outs[0]
        a,b=inlet.T,outlet.T
        if q>0 and b<a:b=a
        if q<0 and b>a:a=b
        self.add_heat_utility(q,a,b,agent=self.heating_agent if q>0 else None,
                              heat_transfer_efficiency=1.,hxn_ok=True)
        HX._design(self)
    def _cost(self):pass


class DesignRecuperator(bst.HXprocess):
    """Native counter-current heat recovery and exchanger geometry."""
    def _cost(self):pass


class DesignPump(bst.Pump):
    """Native liquid-flow, head, efficiency, parallel-pump and motor design."""
    def _design(self):
        super()._design()
        heat=self.outs[0].H-self.ins[0].H-self.power_utility.rate*3600
        if abs(heat)>1e-7:
            self.add_heat_utility(heat,max(self.ins[0].T,320.),313.15,heat_transfer_efficiency=1.)
        self.design_results['Isothermal pumping heat kJ/h']=heat
    def _cost(self):pass


class DesignCompressor(bst.IsothermalCompressor):
    """Native compression work, intercooling and motor sizing."""
    def _design(self):
        super()._design()
        motor_heat=self.outs[0].H-self.ins[0].H-sum(h.unit_duty for h in self.heat_utilities)-self.power_utility.rate*3600
        if abs(motor_heat)>1e-7:
            self.add_heat_utility(motor_heat,max(self.ins[0].T,320.),313.15,heat_transfer_efficiency=1.)
        self.design_results['Motor and compression dissipation kJ/h']=motor_heat
    def _cost(self):pass


class DesignFlash(bst.Flash):
    """Native VLE, disengagement volume and pressure-vessel sizing."""
    def _cost(self):pass


class DesignColumn(bst.ShortcutColumn):
    """Native multicomponent FUG stages, reflux, reboiler and condenser design."""
    def _simulate_components(self):
        # Exact column first law, including native circulation-pump work.
        # The native shortcut's maximum-of-two reboiler estimate can otherwise
        # exceed the enthalpy demand of a multicomponent molecular feed.
        condenser=self.condenser
        qc=condenser.outs[0].H-condenser.ins[0].H
        qb=self.Hnet-qc-self.pump.power_utility.rate*3600
        self.reboiler.simulate(run=False,design_kwargs=dict(duty=qb))
        condenser.simulate(run=False,design_kwargs=dict(duty=qc))
        self.design_results['Enthalpy-balanced reboiler duty kJ/h']=qb
    def _cost(self):pass


class DesignBoilingColumn(DesignColumn):
    """Normal-Tb non-key routing with native FUG design and thermal sizing."""
    def _init(self,cutoff_c,**kwargs):
        self.cutoff_c=cutoff_c
        super()._init(**kwargs)
    def _run(self):
        for s in self.outs:s.empty()
        self._run_binary_distillation_mass_balance()
        feed=self.mixed_feed;top,bottom=self.outs
        # SAF BiocrudeSplitter normal-Tb ordering defines non-key cuts.
        # Key recoveries remain finite for native Fenske stage calculations.
        # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_units.py
        for c in self.chemicals:
            if c.ID in self.LHK:continue
            light=c.locked_state=='g' or (c.locked_state is None and c.Tb and c.Tb<=self.cutoff_c+273.15)
            amount=feed.imol[c.ID]
            top.imol[c.ID]=amount if light else 0.
            bottom.imol[c.ID]=0. if light else amount
        chemicals=feed.vle_chemicals
        self._dew_point=DewPoint(chemicals,self.thermo)
        self._bubble_point=BubblePoint(chemicals,self.thermo)
        self._IDs_vle=self._dew_point.IDs
        self._vle_chemicals=chemicals
        self._LHK_vle_index=[self._IDs_vle.index(ID) for ID in self.LHK]
        self._update_distillate_and_bottoms_temperature()


class DesignFixedBed(bst.Unit,PressureVessel):
    """Catalyst LHSV sets volume; BioSTEAM calculates vessel geometry and wall."""
    _units={**PressureVessel._units,'Total volume':'m3','Catalyst volume':'m3'}
    _F_BM_default=dict(PressureVessel._F_BM_default)
    _vessel_type='Vertical'
    _vessel_material='Stainless steel 316'
    def _init(self,volume=1.,N=1,P=101325.,aspect=4.):
        self.volume,self.N,self.P,self.aspect=volume,N,P,aspect
    def _run(self):self.outs[0].copy_like(self.ins[0])
    def _design(self):
        diameter=(4*self.volume/self.N/(math.pi*self.aspect))**(1/3)
        design=self.design_results
        design.update(self._vessel_design(self.P/6894.757293,diameter/.3048,diameter*self.aspect/.3048))
        design.update({'Total volume':self.volume,'Catalyst volume':self.volume,'Number of vessels':self.N})
    def _cost(self):pass


def auxiliary(owner,cls,tag,ins=None,outs=None,**kwargs):
    """Create one native auxiliary under its owning process area."""
    if ins is None:
        ins=[bst.Stream(None,thermo=owner.thermo) for _ in range(getattr(cls,'_N_ins',1))]
    if outs is None:
        count=getattr(cls,'_N_outs',1)
        outs=[bst.Stream(None,thermo=owner.thermo) for _ in range(count)]
    unit=cls('.'+owner.ID+'_'+tag,ins=ins,outs=outs,thermo=owner.thermo,**kwargs)
    unit.owner=owner
    unit.report_tag=tag
    suppress_capital(unit)
    owner.native_units.append(unit)
    return unit


def native_hx(owner,tag,feed,T,*,rigorous=False,product=None):
    """Simulate a native HX or size its jacket around a specified reaction output."""
    unit=auxiliary(owner,DesignHX,tag,T=T,rigorous=rigorous,heating_agent=owner.heating_agent)
    unit.ins[0].copy_like(feed)
    if product is None:unit.simulate()
    else:
        unit.outs[0].copy_like(product)
        unit.simulate(run=False)
    return unit


def native_compressor(owner,tag,stream,inlet_P,outlet_P,*,mass=None):
    unit=auxiliary(owner,DesignCompressor,tag,P=outlet_P,eta=.75,
                   compressor_type='Reciprocating',driver='Electric motor',vle=False)
    unit.ins[0].copy_like(stream)
    unit.ins[0].phase='g';unit.ins[0].P=inlet_P
    if mass is not None:unit.ins[0].F_mass=mass
    with process_heat(owner.heating_agent):unit.simulate()
    return unit


def auxiliary_audit(owner):
    """Serialize native sizing and utilities without serializing live units."""
    result={}
    for u in owner.native_units:
        result[u.report_tag]=dict(unit_class=type(u).__name__,
            design={k:float(v) if isinstance(v,(int,float)) else v for k,v in u.design_results.items()},
            power_kW=float(u.power_utility.rate),
            heat_kJ_h=[float(h.unit_duty) for h in u.heat_utilities],
            input_kg_h=[float(s.F_mass) for s in u.ins],output_kg_h=[float(s.F_mass) for s in u.outs])
    return result
