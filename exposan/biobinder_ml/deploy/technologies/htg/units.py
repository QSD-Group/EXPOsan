# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Wet-feed HTG equipment using CPA stream properties and native vessel design."""
import math
import numpy as np
import biosteam as bst
from biosteam.units.design_tools import PressureVessel
from biosteam.units.decorators import cost
from .chemicals import GAS_IDS,FEED_FORMULAS,element_flow,ATOMIC
from .conversion import component_availability
from .equilibrium import solve_equilibrium
from .equipment import quote_cost
from .process_settings import GASSNER,MASUDA


def add_duty(unit,q,T):
    """Book one external service duty in kJ/h; recovered heat is internal."""
    if abs(q)<1e-6:return
    unit.add_heat_utility(q,298.15 if q>0 else max(T,320.),T if q>0 else 298.15,
        agent=unit.heating_agent if q>0 else None,heat_transfer_efficiency=1.)
    unit.external_duty=q


class WetPreparation(bst.Unit):
    _N_ins=2
    def _init(self,config,properties,heating_agent):self.config,self.properties,self.heating_agent=config,properties,heating_agent
    def _run(self):
        feed,water=self.ins;water.empty()
        dry=feed.F_mass-feed.imass['Water']
        water.imass['Water']=max(dry/self.config.slurry_solids-feed.F_mass,0.)
        self.outs[0].mix_from(self.ins);self.outs[0].T=feed.T;self.outs[0].P=feed.P
    def _design(self):
        self.design_results['Wet feed kg/h']=self.outs[0].F_mass
        # Wet blending only: no thermal dryer or feed-water evaporation.
        self.add_power_utility(self.outs[0].F_mass*.001)
        add_duty(self,self.properties.enthalpy(self.outs[0])-sum(self.properties.enthalpy(s) for s in self.ins)-self.power_utility.rate*3600,320.)


@quote_cost('P240')
class Pressurization(bst.Unit):
    """Plunger-pump work from actual CPA volume; PNNL equipment quote scaling."""
    _units={'Shaft power':'kW'};quote_code='P240'
    def _init(self,P,properties,heating_agent):
        self.P,self.properties,self.heating_agent=P,properties,heating_agent
    def _run(self):self.outs[0].copy_like(self.ins[0]);self.outs[0].P=self.P
    def _design(self):
        # PNNL Appendix B P240: 15186 lb/h, 21.23 MPa service. Converting
        # the quote's mass flow to shaft power assumes 1000 kg/m3 and eta=0.70.
        # Actual work uses the simulated slurry volume; no centrifugal-head extrapolation.
        # https://www.osti.gov/servlets/purl/2439694
        volume=self.properties.volume(self.ins[0]);work=volume*max(self.P-self.ins[0].P,0.)/3600/1000/.7
        self.add_power_utility(work);self.design_results['Shaft power']=work
        self.design_results['Inlet volume m3/h']=volume
        self.property_energy=self.properties.enthalpy(self.outs[0])-self.properties.enthalpy(self.ins[0])
        add_duty(self,self.property_energy-self.power_utility.rate*3600,max(self.ins[0].T,self.outs[0].T,320.))


class NativeVessel(bst.Unit,PressureVessel):
    _units={**PressureVessel._units,'Total volume':'m3','Number of vessels':'-'}
    _F_BM_default=dict(PressureVessel._F_BM_default)
    _vessel_type='Vertical'
    _vessel_material='Stainless steel 316'
    cost_source='https://biosteam.readthedocs.io/en/latest/API/units/design_tools/PressureVessel.html'
    def _init(self,config,properties,heating_agent,volume=1.,P=None,material=None):
        self.config,self.properties,self.heating_agent=config,properties,heating_agent
        self.volume=volume;self.P=P or config.pressure_pa
        hot_service=type(self).__name__ in ('SaltSeparator','HTGReactor')
        self.vessel_material=material or ('Inconel-600' if config.route=='hydrogen' and hot_service else 'Stainless steel 316')
    def _run(self):self.outs[0].copy_like(self.ins[0])
    def _vertical_vessel_design(self,pressure,diameter,length):
        if self._vessel_material!='Inconel-600':
            return PressureVessel._vertical_vessel_design(self,pressure,diameter,length)
        # Native BioSTEAM has the Inconel cost factor but no density entry.
        # INCONEL 600 density=8.47 g/cm3 (Special Metals technical bulletin).
        # https://www.specialmetals.com/documents/technical-bulletins/inconel/inconel-alloy-600.pdf
        material=self._vessel_material;self._vessel_material='Stainless steel 316'
        try:d=PressureVessel._vertical_vessel_design(self,pressure,diameter,length)
        finally:self._vessel_material=material
        d['Weight']*=8470./(499.4*16.01846337396)
        return d
    def _design(self):
        volume=max(self.volume,1e-4);count=max(1,math.ceil(volume/self.config.max_vessel_m3))
        pairs=getattr(self,'active_spare_pairs',False)
        if pairs:count=2*math.ceil(count/2)
        for _ in range(100):
            D=(4*volume/count/(3*math.pi))**(1/3)
            design=self._vessel_design(self.P/6894.757293,D/.3048,3*D/.3048)
            if design['Weight']<=1e6 and design['Length']<=40:break
            count=max(count+1,math.ceil(count*max(design['Weight']/1e6,(design['Length']/40)**3)))
            if pairs:count=2*math.ceil(count/2)
        else:raise ValueError('No parallel vessel arrangement fits native cost bounds')
        self.design_results.update(design)
        self.design_results.update({'Total volume':volume,'Number of vessels':count})
    def _cost(self):
        d=self.design_results
        # Native purchase correlations: weight 4200-1e6 lb, length 12-40 ft.
        # Apply a conservative minimum rating for small vessels, preserving
        # actual process dimensions separately; reject upper-range extrapolation.
        # https://biosteam.readthedocs.io/en/latest/API/units/design_tools/PressureVessel.html
        if d['Weight']>1e6 or d['Length']>40:raise ValueError('Vessel exceeds native cost range; subdivide or obtain a vendor quote')
        weight=max(d['Weight'],4200.);length=max(d['Length'],12.)
        d['Cost-rated weight lb']=weight;d['Cost-rated length ft']=length
        items=self._vessel_purchase_cost(weight,d['Diameter'],length)
        for name,value in items.items():self.baseline_purchase_costs[name]=value*d['Number of vessels']


class SaltSeparator(NativeVessel):
    """Hot mineral withdrawal; no unsupported equilibrium salt-speciation claim."""
    _N_outs=2
    def _run(self):
        feed=self.ins[0];clean,brine=self.outs;clean.copy_like(feed);brine.empty()
        brine.imass['Ash']=feed.imass['Ash']*self.config.salt_capture
        brine.imass['Water']=min(feed.imass['Water'],brine.imass['Ash']*self.config.brine_water_per_kg_ash)
        for ID in FEED_FORMULAS:brine.imass[ID]=feed.imass[ID]*self.config.organic_brine_loss
        clean.mol-=brine.mol;brine.T=clean.T=feed.T;brine.P=clean.P=feed.P
        self.volume=self.properties.volume(feed)/60/self.config.working_volume_fraction
    def _design(self):
        super()._design();self.design_results['Ash removed kg/h']=self.outs[1].imass['Ash']


class HTGReactor(NativeVessel):
    """Partial biochemical availability followed by atom-constrained CPA equilibrium."""
    def _run(self):
        feed=self.ins[0];out=self.outs[0];out.copy_like(feed)
        reacting=bst.Stream(None,thermo=self.thermo);fractions,audit=component_availability(self.config)
        reacting.imol['Water']=feed.imol['Water'];out.imol['Water']=0.
        for ID,fraction in fractions.items():
            amount=float(feed.imol[ID])*fraction;reacting.imol[ID]=amount;out.imol[ID]-=amount
        for ID in GAS_IDS[1:]:reacting.imol[ID]=feed.imol[ID];out.imol[ID]=0.
        atoms=element_flow(reacting)
        n,self.equilibrium=solve_equilibrium(atoms,self.chemicals,self.properties,
            self.config.temperature_k,self.config.pressure_pa,self.config.fixed_species_kmol_h)
        for ID,value in zip(GAS_IDS,n):out.imol[ID]+=value
        out.T=self.config.temperature_k;out.P=self.config.pressure_pa;out.phase='l'
        self.availability=audit
        self.daf_feed=sum(float(feed.imass[k]) for k in FEED_FORMULAS)
        if self.config.route=='methane':
            self.active_spare_pairs=True
            self.catalyst_kg=self.daf_feed/self.config.catalyst_whsv
            self.volume=2*self.catalyst_kg/self.config.catalyst_bulk_density
        else:
            self.catalyst_kg=0.
            self.volume=self.properties.volume(out)*self.config.residence_time_h/self.config.working_volume_fraction
        self.unconverted_kg_h=sum(float(out.imass[k]) for k in FEED_FORMULAS)
    def _design(self):
        super()._design()
        q=self.properties.enthalpy(self.outs[0])-self.properties.enthalpy(self.ins[0])
        add_duty(self,q,max(self.ins[0].T,self.outs[0].T))
        self.design_results.update({'Catalyst inventory kg':self.catalyst_kg,
            'Unconverted biochemical kg/h':self.unconverted_kg_h,
            'CPA reacting-fluid volume m3/h':self.properties.volume(self.outs[0]),
            'Reaction and sensible duty kJ/h':q})


@quote_cost('H240')
class Recuperator(bst.Unit):
    """Countercurrent heat recovery with an internal composite-curve pinch check."""
    _N_ins=2;_N_outs=2;_units={'Area':'m2'};quote_code='H240'
    def _init(self,config,properties,heating_agent):
        self.config,self.properties,self.heating_agent=config,properties,heating_agent
    def _run(self):
        cold,hot=self.ins;co,ho=self.outs;co.copy_like(cold);ho.copy_like(hot)
        self.recovered_kj_h=0.;self.area=0.;self.profile_minimum_k=None
        if not cold.F_mass or not hot.F_mass or hot.T<=cold.T+self.config.minimum_approach_k:return
        p=self.properties;delta=self.config.minimum_approach_k
        cT=np.linspace(cold.T,hot.T-delta,75);hT=np.linspace(cold.T+delta,hot.T,75)
        ch=np.array([p.enthalpy(cold,T=float(T)) for T in cT]);hh=np.array([p.enthalpy(hot,T=float(T)) for T in hT])
        if np.any(np.diff(ch)<=0) or np.any(np.diff(hh)<=0):raise RuntimeError('Non-monotonic exchanger enthalpy profiles')
        hc0,hh0=ch[0],hh[-1];upper=min(ch[-1]-hc0,hh0-hh[0]);x=np.linspace(0,1,101)
        def profile(q):
            Tc=np.interp(hc0+q*x,ch,cT);Th=np.interp(hh0-q+q*x,hh,hT)
            return Th-Tc
        low=0.
        for _ in range(45):
            q=(low+upper)/2
            if profile(q).min()>=delta:low=q
            else:upper=q
        q=low;self.recovered_kj_h=q
        co.T=p.temperature_at_h(cold,hc0+q,low=cT[0],high=cT[-1])
        ho.T=p.temperature_at_h(hot,hh0-q,low=hT[0],high=hT[-1])
        dT=profile(q);self.profile_minimum_k=float(dT.min())
        self.area=float(np.trapz(np.ones_like(x)/dT,x)*q/3600/self.config.heat_transfer_kw_m2_k)
    def _design(self):
        self.design_results['Area']=self.area
        self.design_results['Heat recovered kJ/h']=self.recovered_kj_h
        self.design_results['Minimum internal approach K']=self.profile_minimum_k or 0.
        # Quote pressure correction is an explicit wall-loading proxy; alloy and
        # whole-waste fouling costs need vendor qualification, not another BM.
        self.F_P['Feed/product exchanger']=max(self.config.pressure_pa/21.23e6,1.)


@quote_cost('H241')
class Conditioner(bst.Unit):
    _units={'Duty':'kJ/hr'};quote_code='H241'
    def _init(self,T,config,properties,heating_agent):
        self.T,self.config,self.properties,self.heating_agent=T,config,properties,heating_agent
    def _run(self):self.outs[0].copy_like(self.ins[0]);self.outs[0].T=self.T
    def _design(self):
        q=self.properties.enthalpy(self.outs[0])-self.properties.enthalpy(self.ins[0])
        self.design_results['Duty']=abs(q);add_duty(self,q,max(self.T,self.ins[0].T))


@quote_cost('H251')
class ProductCooler(Conditioner):
    _units={'Treatment flow':'kg/hr'};quote_code='H251'
    def _design(self):
        self.design_results['Treatment flow']=self.ins[0].F_mass
        q=self.properties.enthalpy(self.outs[0])-self.properties.enthalpy(self.ins[0])
        add_duty(self,q,max(self.T,self.ins[0].T))
    def _cost(self):
        # Only the cooler quote is owned here, not the inherited trim-heater quote.
        item=self.cost_items['Product cooler'];S=self.design_results[item.basis]
        self.baseline_purchase_costs['Product cooler']=item.cost*(S/item.S)**item.n*bst.CE/item.CE if S else 0.


class Letdown(bst.Unit):
    """Isenthalpic letdown with full CPA phase/enthalpy accounting."""
    def _init(self,P,properties):self.P,self.properties=P,properties
    def _run(self):
        feed=self.ins[0];out=self.outs[0];out.copy_like(feed);out.P=self.P
        out.T=self.properties.temperature_at_h(out,self.properties.enthalpy(feed),low=278.15,high=1200.)


class GasLiquidSeparator(NativeVessel):
    _N_outs=3
    def _run(self):
        feed=self.ins[0];gas,water,solids=self.outs
        for s in self.outs:s.empty();s.T=feed.T;s.P=feed.P
        gas.phase='g';water.phase='l';solids.phase='s'
        vapor,liquid=self.properties.flash(feed,feed.T,feed.P)
        for ID,v,l in zip(GAS_IDS,vapor,liquid):gas.imol[ID]=v;water.imol[ID]=l
        for c in self.chemicals:
            if c.ID in GAS_IDS:continue
            (solids if c.ID in ('Ash','Cellulose','Hemicellulose','Lignin') else water).imol[c.ID]=feed.imol[c.ID]
        self.volume=self.properties.volume(water)*5/60+self.properties.volume(gas)*10/3600
        self.P=feed.P


class SulfurGuard(NativeVessel):
    _N_outs=2
    def _run(self):
        feed=self.ins[0];clean,spent=self.outs;clean.copy_like(feed);spent.empty();spent.T=feed.T;spent.P=feed.P
        spent.imol['H2S']=feed.imol['H2S']*self.config.sulfur_guard_removal
        clean.imol['H2S']-=spent.imol['H2S']
        self.removed_sulfur_kg_h=float(spent.imol['H2S'])*ATOMIC[4]
        # Guard capacity and 30-day bed cycle are explicit engineering scenarios;
        # Gassner Section 4.4 justifies sulfur protection, not these capacities.
        # https://doi.org/10.1039/C0EE00629G
        self.guard_mass_kg=self.removed_sulfur_kg_h*24*30/self.config.sulfur_guard_capacity_kg_S_kg
        self.volume=max(self.guard_mass_kg/600.,.01);self.P=feed.P
    def _design(self):
        super()._design()
        add_duty(self,sum(self.properties.enthalpy(s) for s in self.outs)-self.properties.enthalpy(self.ins[0]),320.)


# Reuse only the QSDsan PSA package correlation, not hydrotreating chemistry.
# 1.75M USD (2004), 10 million standard ft3/day, n=0.8, BM=2.47.
# https://github.com/QSD-Group/QSDsan/blob/main/qsdsan/sanunits/_hydroprocessing.py
@cost('Standard gas flow',ID='PSA package',units='mmscfd',S=10.,cost=1750000.,CE=444.2,n=.8,BM=2.47)
class HydrogenPSA(bst.Unit):
    _N_outs=2;_units={'Standard gas flow':'mmscfd'}
    cost_source='https://github.com/QSD-Group/QSDsan/blob/main/qsdsan/sanunits/_hydroprocessing.py'
    cost_locator='Hydrotreating PSA decorator only, 2004 USD; Masuda Section 2.5 performance specification'
    def _init(self,config,properties,heating_agent):self.config,self.properties,self.heating_agent=config,properties,heating_agent
    def _run(self):
        feed=self.ins[0];product,tail=self.outs;product.empty();tail.copy_like(feed)
        hydrogen=float(feed.imol['H2'])*self.config.recovery
        impurities=[k for k in GAS_IDS if k not in ('H2','Water','H2S','NH3')]
        available=sum(float(feed.imol[k]) for k in impurities)
        leak=min(hydrogen*(1/self.config.product_purity-1),available)
        product.imol['H2']=hydrogen
        for ID in impurities:product.imol[ID]=leak*float(feed.imol[ID])/available if available else 0.
        product.T=tail.T=feed.T;product.P=min(feed.P,1.8e6);tail.P=2e4;product.phase=tail.phase='g'
        tail.mol-=product.mol
    def _design(self):
        feed=self.ins[0]
        self.design_results['Standard gas flow']=feed.F_mol*8.314462618*1000*288.7055556/101325/.028316846592*24/1e6
        # Masuda Table 13: 300 s switch, 0.18 m/s superficial velocity. The
        # uptake 2 mol/kg and 600 kg/m3 bulk density are explicit sizing scenarios.
        # https://doi.org/10.1039/D3RA05367A
        removed=max(feed.F_mol-self.outs[0].F_mol,0.)
        adsorbent=removed*1000*300/3600/2.
        self.design_results['Adsorbent inventory kg']=2*adsorbent
        self.design_results['Two-bed packed volume m3']=2*adsorbent/600.
        vacuum=self.outs[1].F_mol*8.314462618*self.outs[1].T*math.log(101325./2e4)/3600/.7
        self.add_power_utility(feed.F_mol*.02+vacuum)
        q=sum(self.properties.enthalpy(s) for s in self.outs)-self.properties.enthalpy(feed)-self.power_utility.rate*3600
        add_duty(self,q,320.)


class WaterScrubber(NativeVessel):
    """Five crossflow equilibrium water contacts using the same CPA flash model."""
    _N_ins=2;_N_outs=2
    cost_source=GASSNER;cost_locator='Table 3, Sections 4.5/6.1; crossflow approximation to five theoretical water contacts'
    def _run(self):
        feed,water=self.ins;product,rich=self.outs
        target=self.config.scrubber_co2_fraction;count=5
        def contact(water_kg_h,save=False):
            gas=self.properties.fluid_moles(feed);liquid_total=np.zeros(8)
            for _ in range(count):
                s=bst.Stream(None,thermo=self.thermo,T=feed.T,P=feed.P)
                for ID,n in zip(GAS_IDS,gas):s.imol[ID]=n
                s.imass['Water']+=water_kg_h/count
                gas,liquid=self.properties.flash(s,s.T,s.P);liquid_total+=liquid
            dry=gas.sum()-gas[0];co2_fraction=gas[1]/dry if dry else 0.
            return co2_fraction,gas,liquid_total
        initial=contact(0.)
        if initial[0]<=target:amount=0.;final=initial
        else:
            low=0.;high=max(feed.F_mass,1.);final=contact(high)
            for _ in range(18):
                if final[0]<=target:break
                high*=2;final=contact(high)
            else:raise RuntimeError('Water washing cannot meet methane purity: light-gas polishing or a revised design is required')
            for _ in range(30):
                mid=(low+high)/2;trial=contact(mid)
                if trial[0]<=target:high=mid;final=trial
                else:low=mid
            amount=high;final=contact(amount)
        water.empty();water.imass['Water']=amount;water.T=feed.T;water.P=101325.
        for s in self.outs:s.empty();s.T=feed.T;s.P=feed.P
        product.phase='g';rich.phase='l'
        for ID,v,l in zip(GAS_IDS,final[1],final[2]):product.imol[ID]=v;rich.imol[ID]=l
        self.P=feed.P;self.volume=max(self.properties.volume(feed)/3600/.1*5/.15*.45,.01)
        self.wash_water_kg_h=amount
        # Once-through wash water is pressurized explicitly; no unmodeled recycle
        # or free solvent regeneration is assumed. Native quote sizes the column.
        self.pump_power_kw=amount/1000*max(feed.P-101325.,0.)/.7/3600/1000
    def _design(self):
        super()._design();self.design_results['Wash water kg/h']=self.wash_water_kg_h
        self.design_results['Theoretical contacts']=5;self.design_results['Tray efficiency']=.15
        self.add_power_utility(self.pump_power_kw)
        q=sum(self.properties.enthalpy(s) for s in self.outs)-sum(self.properties.enthalpy(s) for s in self.ins)-self.power_utility.rate*3600
        add_duty(self,q,320.)


class NitrogenRejection(HydrogenPSA):
    """Performance-specified CH4-adsorbing PSA for nitrogen-rich waste gas.

    This is an engineering addition, not a reproduction of the Gassner woody
    biomass train. Product is desorbed at 1 bar and recompressed explicitly.
    Dynamic adsorption and transfer of the generic PSA cost remain open.
    """
    cost_locator='Generic QSDsan PSA cost transferred to methane service; unvalidated engineering addition'
    def _run(self):
        feed=self.ins[0];product,tail=self.outs
        dry=feed.F_mol-float(feed.imol['Water'])
        if not dry or float(feed.imol['CH4'])/dry>=self.config.product_purity:
            product.copy_like(feed);tail.empty();self.active=False;return
        self.active=True;product.empty();tail.copy_like(feed)
        methane=float(feed.imol['CH4'])*self.config.nitrogen_rejection_recovery
        impurities=[k for k in GAS_IDS if k!='CH4']
        available=sum(float(feed.imol[k]) for k in impurities)
        leak=min(methane*(1/self.config.product_purity-1),available)
        product.imol['CH4']=methane
        for ID in impurities:product.imol[ID]=leak*float(feed.imol[ID])/available if available else 0.
        tail.mol-=product.mol
        product.T=tail.T=feed.T;product.P=tail.P=101325.;product.phase=tail.phase='g'
    def _design(self):
        if not self.active:self.design_results['Standard gas flow']=0.;return
        feed=self.ins[0]
        self.design_results['Standard gas flow']=feed.F_mol*8.314462618*1000*288.7055556/101325/.028316846592*24/1e6
        # Explicit sizing scenario: 2 mol CH4/kg working capacity, 300 s
        # adsorption, two beds. No binary adsorption isotherm is claimed.
        self.design_results['Adsorbent inventory kg']=2*float(self.outs[0].imol['CH4'])*1000*300/3600/2
        self.add_power_utility(feed.F_mol*.02)
        q=sum(self.properties.enthalpy(s) for s in self.outs)-self.properties.enthalpy(feed)-self.power_utility.rate*3600
        add_duty(self,q,320.)


class GasDryer(NativeVessel):
    _N_outs=2
    def _run(self):
        feed=self.ins[0];dry,condensate=self.outs;dry.copy_like(feed);condensate.empty()
        condensate.imol['Water']=float(feed.imol['Water'])*.999
        dry.imol['Water']-=condensate.imol['Water'];condensate.T=feed.T;condensate.P=feed.P
        # Gassner & Marechal Sections 3.1.7/3.3.2: two columns, 12 h cycle,
        # 0.12 kg H2O/kg adsorbent, density 800 kg/m3; regeneration 11 MJ/kg.
        # https://doi.org/10.1016/j.biombioe.2009.08.004
        self.adsorbent_kg=2*float(condensate.imass['Water'])*12/.12
        self.volume=max(self.adsorbent_kg/800.,.01);self.P=feed.P
    def _design(self):
        super()._design()
        self.design_results['Water removed kg/h']=self.outs[1].F_mass
        self.add_power_utility(self.ins[0].F_mol*.005)
        self.design_results['TSA adsorbent inventory kg']=self.adsorbent_kg
        regeneration=self.outs[1].F_mass*11000.
        add_duty(self,regeneration,448.15)
        q=sum(self.properties.enthalpy(s) for s in self.outs)-self.properties.enthalpy(self.ins[0])-self.power_utility.rate*3600-regeneration
        add_duty(self,q,320.)


# Gassner & Marechal Table 3, Section 3.3.2: polysulfone properties and
# 108 USD/m2 initial modules. The 1993 publication year is a cost-year proxy;
# BM=1.8 is an explicit installation scenario, not a reported installation quote.
# https://doi.org/10.1016/j.biombioe.2009.08.004
@bst.units.decorators.cost('Area',ID='Polymeric membrane modules',units='m2',
    S=1.,cost=108.,n=1.,BM=1.8,CE=359.2)
class MethaneMembrane(bst.Unit):
    """Isothermal differential crossflow permeation with finite permeate pressure."""
    _N_outs=2;_units={'Area':'m2'}
    cost_source='https://doi.org/10.1016/j.biombioe.2009.08.004'
    cost_locator='Table 3; Section 3.3.2; quote-year proxy 1993; installation BM=1.8 scenario'
    def _init(self,config,properties,heating_agent,bulk=False):
        self.config,self.properties,self.heating_agent=config,properties,heating_agent
        self.bulk=bulk
    def _run(self):
        from scipy.integrate import solve_ivp
        from scipy.optimize import brentq
        feed=self.ins[0];retentate,permeate=self.outs
        initial=self.properties.fluid_moles(feed)*1000/3600
        if initial.sum()-initial[0]<=1e-15 or initial[2]<=1e-15:
            retentate.copy_like(feed);permeate.empty()
            self.design_results.update({'Area':0.,'CH4 recovery':0.})
            return
        # 1 Barrer=3.348e-16 mol m/(m2 s Pa); selective layer=1e-7 m.
        # Water/NH3/H2S permeance is provisionally CO2-like; the dryer/guard
        # removes most of these traces. Mixed-gas plasticization is not modeled.
        alpha,h2,co2=(21.1,6.2,9.) if self.bulk else (22.4,56.,5.6)
        kch4=co2/alpha*3.348e-16/1e-7
        k=kch4*np.array([alpha,alpha,1.,h2,1.,1.,alpha,alpha])
        pperm=101325.;pfeed=feed.P
        if pfeed<=pperm:raise ValueError('Membrane requires pressure above permeate pressure')
        def flux(area,n):
            x=np.maximum(n,0.);x/=x.sum()
            a=k*pfeed*x;b=k*pperm
            J=brentq(lambda j:np.sum(a/(j+b))-1.,0.,max(a.sum(),1e-20),xtol=1e-18)
            return -a*J/(J+b)
        # N2/CH4 selectivity is approximately unity for this polymer. Set the
        # light-gas target on a nitrogen-free basis; nitrogen rejection is a
        # separately costed operation and is never assigned to this membrane.
        def quality(area,n):
            if self.bulk:return self.config.scrubber_co2_fraction-n[1]/max(n.sum()-n[0],1e-20)
            return n[2]/max(n.sum()-n[0]-n[5],1e-20)-max(.98,self.config.product_purity)
        quality.terminal=True;quality.direction=1
        if quality(0.,initial)>=0:area=0.;final=initial
        else:
            sol=solve_ivp(flux,(0.,1e7),initial,events=quality,rtol=2e-7,atol=1e-10,max_step=200.)
            if not sol.success or not len(sol.t_events[0]):
                raise RuntimeError('Membrane cannot reach specified methane purity with selected permeances')
            area=float(sol.t_events[0][0]);final=sol.y_events[0][0]
        retentate.empty();permeate.empty()
        for ID,n0,n1 in zip(GAS_IDS,initial,final):
            retentate.imol[ID]=max(n1,0.)*3.6
            permeate.imol[ID]=max(n0-n1,0.)*3.6
        retentate.T=permeate.T=feed.T;retentate.P=feed.P;permeate.P=pperm
        retentate.phase=permeate.phase='g';self.design_results['Area']=area
        self.design_results['CH4 recovery']=float(final[2]/initial[2]) if initial[2] else 0.
        self.design_results['Membrane material']='Cellulose acetate' if self.bulk else 'Polysulfone'
    def _design(self):
        q=sum(self.properties.enthalpy(s) for s in self.outs)-self.properties.enthalpy(self.ins[0])
        add_duty(self,q,320.)


class ProductCompressor(bst.IsothermalCompressor):
    """Native compressor selection/capital with CPA isothermal work and cooling."""
    def _init(self,properties,heating_agent,**kwargs):
        self.properties,self.heating_agent=properties,heating_agent
        kwargs.setdefault('driver','Electric motor')
        super()._init(**kwargs)
    def _design(self):
        super()._design()
        from scipy.integrate import quad
        feed=self.ins[0]
        reversible=quad(lambda P:self.properties.volume(feed,P=float(P)),feed.P,self.P,
            epsrel=1e-6)[0]/3.6e6 if feed.F_mass else 0.
        self.design_results['CPA reversible isothermal work kW']=reversible
        self.power_utility.consumption=max(reversible,0.)/self.eta/self.design_results['Driver efficiency']
        q=self.properties.enthalpy(self.outs[0])-self.properties.enthalpy(self.ins[0])-self.power_utility.rate*3600
        self.heat_utilities.clear();add_duty(self,q,max(self.ins[0].T,self.outs[0].T))
    def _cost(self):
        d=self.design_results;alg=self.baseline_cost_algorithms[d['Type']]
        power=self.power_utility.get_property('consumption','hp')
        count=max(d['Compressors in parallel'],math.ceil(power/alg.hp_bounds[1]))
        d['Compressors in parallel']=count
        rated=max(power/count,alg.hp_bounds[0]) if power else 0.
        d['Cost-rated power per compressor hp']=rated
        # Retain native CE=567, algorithm, driver and installation factors.
        # Use the minimum published power rating instead of low-power extrapolation.
        # https://biosteam.readthedocs.io/en/latest/_modules/biosteam/units/compressor.html
        self.baseline_purchase_costs['Compressor(s)']=count*bst.CE/alg.CE*alg.cost(rated) if rated else 0.
        self.F_D['Compressor(s)']=self.design_factors[d['Driver']]


@quote_cost('H241')
class OffgasBoiler(bst.Unit):
    """Complete offgas combustion, bounded useful heat and explicit rejected heat."""
    _N_ins=2;_units={'Duty':'kJ/hr'};quote_code='H241'
    def _init(self,config,properties,heating_agent,heated_units):
        self.config,self.properties,self.heating_agent=config,properties,heating_agent
        self.heated_units=heated_units
    def _run(self):
        fuel,air=self.ins;stack=self.outs[0];stack.copy_like(fuel);air.empty()
        oxygen=0.
        for ID,o2,co2,water,nitrogen,sulfur in [('CH4',2.,1.,2.,0.,0.),('H2',.5,0.,1.,0.,0.),
                ('CO',.5,1.,0.,0.,0.),('NH3',.75,0.,1.5,.5,0.),('H2S',1.5,0.,1.,0.,1.)]:
            n=float(fuel.imol[ID]);oxygen+=o2*n;stack.imol[ID]=0.
            stack.imol['CO2']+=n*co2;stack.imol['Water']+=n*water
            stack.imol['N2']+=n*nitrogen;stack.imol['SO2']+=n*sulfur
        air.imol['O2']=oxygen*1.2;air.imol['N2']=air.imol['O2']*79/21
        air.phase='g';air.T=298.15;air.P=101325.
        stack.imol['O2']+=air.imol['O2']-oxygen;stack.imol['N2']+=air.imol['N2']
        stack.phase='g';stack.T=423.15;stack.P=101325.
    def _design(self):
        released=sum(self.properties.enthalpy(s) for s in self.ins)-self.properties.enthalpy(self.outs[0])
        demand=sum(max(h.unit_duty,0.) for u in self.heated_units for h in u.heat_utilities)
        # 80% recoverable combustion heat is an explicit boiler-efficiency
        # scenario. Heat credit cannot exceed modeled process heating demand.
        self.useful_heat=min(max(released,0.)*.8,demand)
        self.design_results['Duty']=max(released,0.)
        self.design_results['Useful heat kJ/h']=self.useful_heat
        if self.useful_heat:
            h=self.add_heat_utility(self.useful_heat,298.15,1000.,agent=self.heating_agent,heat_transfer_efficiency=1.)
            h.reverse()
        add_duty(self,-released+self.useful_heat,423.15)
