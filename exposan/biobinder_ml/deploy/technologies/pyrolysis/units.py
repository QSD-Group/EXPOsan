# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Lumped PNNL conversion areas with individually decorated equipment costs."""
import math
import numpy as np
import biosteam as bst
from biosteam.units.decorators import cost
from .._thermal_chemistry import FEED_FORMULAS, atom_vector, ATOMIC
from .process_settings import LB, GAL, MMBTU, SCF_KMOL, REFERENCE_DRY_KG_H, NATURAL_GAS
from .equipment import equipment_costs, EQUIPMENT
from .appendix_f import RAW_IDS, UPGRADED_IDS, CRACKED_PROFILE, group_mass
from .native import (DesignHX,DesignPump,DesignCompressor,DesignFixedBed,DesignFlash,
    DesignColumn,DesignBoilingColumn,DesignRecuperator,auxiliary,native_hx,native_compressor,auxiliary_audit,process_heat)


def net_h(stream):
    return float(stream.H+stream.Hf)


def elements(stream):
    return sum((float(stream.imol[c.ID])*atom_vector(c)
                for c in stream.chemicals), np.zeros(5))


def duty(unit, q, temperature=450.):
    if abs(q) < 1e-7:
        return
    if q > 0:
        unit.add_heat_utility(q, 298.15, temperature, agent=unit.heating_agent,
                              heat_transfer_efficiency=1.)
    else:
        unit.add_heat_utility(q, max(temperature, 320.), 313.15,
                              heat_transfer_efficiency=1.)


def recovered_heat(unit, q):
    if q > 0:
        hu = unit.add_heat_utility(q, 298.15, 800., agent=unit.heating_agent,
                                   heat_transfer_efficiency=1.)
        hu.reverse()


@cost('Peripheral drum area', CE=525.4, ub=7854., BM=2.06,
      S=1235.35, units='m2', n=.6, cost=.52*2268000, kW=938.866)
class FeedDryer(bst.Unit):
    """Drum-dryer correlation and native water properties; no fictitious water."""
    _N_ins = 1
    _N_outs = 2
    _units = {'Peripheral drum area':'m2'}

    def _init(self, config, heating_agent):
        self.config, self.heating_agent = config, heating_agent

    def _run(self):
        feed, = self.ins
        dried, vapor = self.outs
        dried.copy_like(feed); vapor.empty()
        dry = feed.F_mass-feed.imass['Water']
        retained = min(feed.imass['Water'], dry*self.config.dryer_moisture/(1-self.config.dryer_moisture))
        vapor.imass['Water'] = feed.imass['Water']-retained
        dried.imass['Water'] = retained
        dried.T = vapor.T = (160-32)*5/9+273.15
        dried.P = vapor.P = 101325.
        vapor.phase = 'g'

    def _design(self):
        evaporation = self.outs[1].F_mass
        # Native DrumDryer defaults: H=20 kg water/(m3 h), L/D=25.
        volume = evaporation/20
        diameter = (4*volume/(25*math.pi))**(1/3) if volume else 0.
        self.design_results['Peripheral drum area'] = math.pi*diameter**2*25
        self.design_results['Evaporated water kg/h'] = evaporation
        motor = 938.866*self.design_results['Peripheral drum area']/1235.35
        duty(self, sum(net_h(s) for s in self.outs)-net_h(self.ins[0])-motor*3600, 433.15)


@equipment_costs('pyrolysis')
class Conversion(bst.Unit):
    """PNNL calibrated oil/char/gas/water conversion, with exact CHONS balance."""
    _N_ins = 1
    _N_outs = 3

    auxiliary_unit_names=('native_units',)

    def _init(self, config, yields, composition, heating_agent):
        self.config, self.yields, self.composition = config, yields, composition
        self.heating_agent = heating_agent
        self.native_units=[]

    def _run(self):
        feed, = self.ins
        condensable, char, gas = self.outs
        for s in self.outs:
            s.empty(); s.T = self.config.temperature_k; s.P = self.config.pressure_pa
        organic = sum(float(feed.imass[k]) for k in FEED_FORMULAS)
        expected = np.array([self.composition.get(k, 0.) for k in FEED_FORMULAS])
        actual = np.array([float(feed.imass[k]) for k in FEED_FORMULAS])
        if not np.allclose(actual/organic, expected/expected.sum(), atol=1e-10):
            raise ValueError('Rebuild the local property package after changing feed composition')
        y = self.yields
        condensable.phase='l'
        for ID,value in y['oil_components_daf'].items(): condensable.imass[ID]=organic*value
        condensable.imass['Water'] = feed.imass['Water']+organic*y['water']
        condensable.vle(T=self.config.temperature_k,P=self.config.pressure_pa)
        char.imass['Biochar'] = organic*y['char']
        char.imass['Ash'] = feed.imass['Ash']; char.phase = 's'
        gas.phase = 'g'
        for k,v in y['species'].items():
            if k != 'Water': gas.imass[k] = organic*v
        self.dry_flow = organic+float(feed.imass['Ash'])
        self.heat_loss = self.config.heat_loss_fraction*float(feed.LHV)

    def _design(self):
        self.native_units=[]
        d=self.design_results
        # PNNL-23053 Table 6: 14.5 kg sand and 3 kg fluidizing recycle gas per
        # kg dry feed; Appendix C vapor residence time approximately 2 s.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        d['CFB']=self.dry_flow*24/1000
        d['Sand circulation kg/h']=self.config.sand_ratio*self.dry_flow
        d['Fluidizing recycle gas kg/h']=self.config.fluidizing_gas_ratio*self.dry_flow
        d['Vapor residence time s']=2.
        gas=self.outs[2].copy(None);gas.T=318.15;gas.P=101325.;gas.phase='g'
        fan=native_compressor(self,'fluidizing_gas_fan',gas,101325.,self.config.pressure_pa,
                              mass=d['Fluidizing recycle gas kg/h'])
        hot=native_hx(self,'recycle_gas_heater',fan.outs[0],self.config.temperature_k)
        self.recycle_hot=hot.outs[0]
        self.power_kw=fan.power_utility.rate
        volume=(float(self.outs[0].F_vol)+float(self.outs[2].F_vol)+hot.outs[0].F_vol)*2/3600
        bed=auxiliary(self,DesignFixedBed,'CFB_vessel',volume=volume,N=2,P=self.config.pressure_pa)
        bed.ins[0].copy_like(self.ins[0]);bed.simulate()
        q=sum(net_h(v) for v in self.outs)-net_h(self.ins[0])+self.heat_loss
        d['Net reactor heat kJ/h']=q
        duty(self,q,self.config.temperature_k)
        d['Native equipment']=auxiliary_audit(self)


class Quench(bst.Unit):
    """F-2 molecular condensation at the specified Appendix C organic capture."""
    _N_ins=2
    _N_outs=2
    auxiliary_unit_names=('native_units',)
    def _init(self,config,reactor,heating_agent):
        self.config,self.reactor,self.heating_agent=config,reactor,heating_agent
        self.native_units=[]
    def _run(self):
        vapor,gas=self.ins;oil,tail=self.outs
        oil.empty();tail.empty();oil.phase='l';tail.phase='g'
        oil.mol=vapor.mol
        tail.mol=gas.mol
        # PNNL-23053 Appendix C: 99.6% organic capture; final quench 113 F.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        for ID in RAW_IDS:
            lost=float(vapor.imass[ID])*(1-self.config.quench_recovery)
            oil.imass[ID]-=lost;tail.imass[ID]+=lost
        oil.T=tail.T=318.15;oil.P=tail.P=101325.
    def _design(self):
        self.native_units=[]
        mixed=bst.Stream(None,thermo=self.thermo)
        mixed.mix_from(self.ins,conserve_phases=True)
        collected=bst.Stream(None,thermo=self.thermo)
        collected.mix_from(self.outs,conserve_phases=True)
        hx=native_hx(self,'two_stage_condensation',mixed,318.15,product=collected)
        # Internal fluidizing-gas loop is cooled before recycling; its real
        # molecular heat capacity, not an imposed bulk Cp, determines this load.
        native_hx(self,'recycle_gas_cooler',self.reactor.recycle_hot,318.15)
        separator=auxiliary(self,DesignFlash,'quench_separator',T=318.15,P=101325.)
        separator.ins[0].copy_like(collected)
        separator.outs[0].copy_like(self.outs[1]);separator.outs[1].copy_like(self.outs[0])
        separator.simulate(run=False)
        # Flash design utilities duplicate the condenser already sized above.
        separator.heat_utilities.clear()
        self.design_results['Quench cooling kJ/h']=-hx.Hnet
        self.design_results['Native equipment']=auxiliary_audit(self)


@equipment_costs('filtration')
class OilFilter(bst.Unit):
    """Cold filter sends the Table 6 dry-feed oil loss to the sand heater."""
    _N_ins = 1
    _N_outs = 2

    def _init(self, config, reactor):
        self.config, self.reactor = config, reactor

    def _run(self):
        feed, = self.ins
        oil, retentate = self.outs
        organic = group_mass(feed,RAW_IDS)
        loss = min(self.config.filter_oil_loss_dry*self.reactor.dry_flow, organic)
        fraction = loss/organic if organic else 0.
        feed.split_to(retentate, oil, fraction)

    def _design(self):
        self.design_results['F151'] = self.ins[0].F_vol/GAL*24
        self.design_results['S158'] = self.outs[1].F_mass/LB
        power = self.ins[0].F_vol/3600*200000/.65/1000
        self.add_power_utility(power)
        self.add_heat_utility(-power*3600,318.15,313.15,heat_transfer_efficiency=1.)


@equipment_costs('oil_storage')
class OilStorage(bst.Unit):
    def _init(self, config): self.config = config
    def _run(self): self.outs[0].copy_like(self.ins[0])
    def _design(self):
        self.design_results['OILT'] = self.ins[0].F_vol*self.config.storage_hours/GAL/.90


@equipment_costs('upgrading')
class Upgrading(bst.Unit):
    """F-5 staged reactions, F-6 oil and native thermal/separation equipment."""
    _N_ins=3
    _N_outs=3
    auxiliary_unit_names=('native_units',)
    def _init(self,config,yields,heating_agent):
        from .reactions import mild_reactions
        self.config,self.yields,self.heating_agent=config,yields,heating_agent
        self.native_units=[]
        self.stabilization_reactions=mild_reactions(self.chemicals,0)
        self.first_stage_reactions=mild_reactions(self.chemicals,1)

    def _run(self):
        self.native_units=[]
        feed,hydrogen,sulfur=self.ins;oil,water,gas=self.outs
        dry=self.dry_oil=group_mass(feed,RAW_IDS)
        self.stage_streams={}
        # PNNL-23053 Table 8/Appendix C chemical uptake is reconciled with the
        # F-6 molecular output; any H2 produced by that molecular fit is removed
        # before calculating net chemical consumption.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        chemical_H2=dry*(self.yields['hydrogen']-self.yields['species'].get('H2',0.))
        # Appendix A S243/S247: 21634/19470 lb H2 per hour to/from recycle PSA.
        # Table 14 and Appendix B S260: sulfiding agent 50 lb/h at base scale.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        psa_H2=dry*21634*LB/(.62*REFERENCE_DRY_KG_H)
        recycled=psa_H2*self.config.hydrotreater_recycle_psa_recovery
        self.hydrogen_psa_loss=psa_H2-recycled
        sulfur.empty();sulfur.imass['SulfidingAgent']=50*LB*dry/(.62*REFERENCE_DRY_KG_H)
        sulfur_H2=2*float(sulfur.imol['SulfidingAgent'])*self.chemicals.H2.MW
        hydrogen.empty();hydrogen.phase='g';hydrogen.T=313.15;hydrogen.P=283*6894.757293
        hydrogen.imass['H2']=chemical_H2+self.hydrogen_psa_loss+ sulfur_H2
        initial_h2=min(dry*.055,float(hydrogen.F_mass))
        def h2_stream(mass,P):
            return bst.Stream(None,thermo=self.thermo,H2=mass,units='kg/hr',phase='g',T=313.15,P=P)
        def mix(*streams):
            out=bst.Stream(None,thermo=self.thermo)
            out.mix_from(streams,conserve_phases=True)
            return out
        def single_copy(target,source,phase):
            target.empty();target.phase=phase;target.mol=source.mol;target.T=source.T;target.P=source.P
        def react_and_size(tag,source,reactions,T,P):
            product=source.copy(None);product.phase='l'
            before=float(product.imass['H2'])
            reactions.force_reaction(product)
            if product.imass['H2'] < -1e-7 or product.imass['Water'] < -1e-7:
                raise ValueError('Insufficient H2/water for the Appendix F mild reaction network')
            product.vle(T=T,P=P)
            inlet=source;cooled_product=None
            if tag=='mild_hydrotreated_oil':
                # Appendix A/B E215: first-stage feed/product exchanger.
                # 20 K minimum approach is an explicit heat-recovery assumption.
                # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
                rec=auxiliary(self,DesignRecuperator,'E215',dT=20.)
                rec.ins[0].copy_like(source);rec.ins[1].copy_like(product);rec.simulate()
                inlet=rec.outs[0];cooled_product=rec.outs[1]
            heater=native_hx(self,tag+'_preheater',inlet,T,rigorous=True)
            jacket=native_hx(self,tag+'_reactor_jacket',heater.outs[0],T,product=product)
            self.stage_streams[tag]=jacket.outs[0]
            self.stage_hydrogen[tag]=before-float(product.imass['H2'])
            return jacket.outs[0] if cooled_product is None else cooled_product
        self.stage_hydrogen={}
        # Table 8: stabilization 140 C/1200 psia; 1st HDO 180 C/2000 psia;
        # 2nd HDO 410 C/2000 psia. Native pumps retain their actual inlet flow.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        pump=auxiliary(self,DesignPump,'P200',P=1200*6894.757293)
        pump.ins[0].copy_like(feed);pump.simulate()
        stabilized=react_and_size('stabilized_oil',mix(pump.outs[0],h2_stream(initial_h2,pump.P)),
            self.stabilization_reactions,413.15,1190*6894.757293)
        cooler=native_hx(self,'E205',stabilized,313.7055556,rigorous=True)
        flash=auxiliary(self,DesignFlash,'V203',T=313.7055556,P=1185*6894.757293)
        flash.ins[0].copy_like(cooler.outs[0]);flash.simulate()
        compressor252=native_compressor(self,'C252',hydrogen,283*6894.757293,735*6894.757293)
        recycle=h2_stream(recycled+hydrogen.F_mass,735*6894.757293)
        compressor254=native_compressor(self,'C254',recycle,735*6894.757293,1200*6894.757293)
        later_h2=compressor254.outs[0].copy(None);later_h2.imass['H2']-=initial_h2
        compressor208=native_compressor(self,'C208',mix(flash.outs[0],later_h2),
                                         1185*6894.757293,2065*6894.757293)
        first_gas=compressor208.outs[0].copy(None);first_gas.mol*=.30
        bypass_gas=compressor208.outs[0].copy(None);bypass_gas.mol*=.70
        pump206=auxiliary(self,DesignPump,'P206',P=2070*6894.757293)
        pump206.ins[0].copy_like(flash.outs[1]);pump206.simulate()
        mild=react_and_size('mild_hydrotreated_oil',mix(pump206.outs[0],first_gas),
            self.first_stage_reactions,453.15,2030*6894.757293)
        # Appendix B P210 sulfiding-agent pumps; Appendix A second-stage feed
        # pressure 2010 psia. Keep the liquid additive from setting the mixed
        # reactor feed to atmospheric pressure.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        sulfur_pump=auxiliary(self,DesignPump,'P210',P=2010*6894.757293)
        sulfur_pump.ins[0].copy_like(sulfur);sulfur_pump.simulate()
        cold=mix(mild,bypass_gas,sulfur_pump.outs[0])
        final=bst.Stream(None,thermo=self.thermo,phase='l',T=683.15,P=1990*6894.757293)
        # PNNL-23053 Tables F-6/F-7: explicit upgraded molecules, not a new
        # empirical formula. Overall element-constrained yields supply gas/water.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        for ID,value in self.yields['oil_components'].items():final.imass[ID]+=dry*value
        final.imass['Water']=feed.imass['Water']+dry*self.yields['water']
        for ID,value in self.yields['species'].items():
            if ID not in ('Water','H2'):final.imass[ID]+=dry*value
        final.imass['H2']=psa_H2
        # Dimethyl sulfide conditioning: C2H6S + 2H2 -> 2CH4 + H2S.
        # PNNL-23053 Table 14; agent identity in Table F-8.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        final.imol['CH4']+=2*sulfur.imol['SulfidingAgent']
        final.imol['H2S']+=sulfur.imol['SulfidingAgent']
        final.vle(T=683.15,P=1990*6894.757293)
        recuperator=auxiliary(self,DesignRecuperator,'E221',dT=20.)
        recuperator.ins[0].copy_like(cold);recuperator.ins[1].copy_like(final)
        recuperator.simulate()
        trim=native_hx(self,'second_stage_preheater',recuperator.outs[0],683.15,rigorous=True)
        jacket=native_hx(self,'second_stage_reactor_jacket',trim.outs[0],683.15,product=final)
        self.stage_streams['second_stage_reactor_product']=jacket.outs[0]
        air_cooler=native_hx(self,'E227',recuperator.outs[1],333.15,rigorous=True)
        cooler2=native_hx(self,'E229',air_cooler.outs[0],313.15,rigorous=True)
        separator=auxiliary(self,DesignFlash,'V230',T=313.15,P=750*6894.757293)
        separator.ins[0].copy_like(cooler2.outs[0]);separator.simulate()
        aqueous=bst.Stream(None,thermo=self.thermo,phase='l',T=313.15)
        column_feed=separator.outs[1].copy(None)
        aqueous.imass['Water']=column_feed.imass['Water'];column_feed.imass['Water']=0.
        # Appendix A V232 removes residual noncondensables from the liquid
        # before T290. Complete removal of C1-C4/H2/acid gases is an explicit
        # degassing specification; native vessel/HX design uses both outlets.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        degas=bst.Stream(None,thermo=self.thermo,phase='g',T=313.15,P=20*6894.757293)
        for ID in ('H2','CO','CO2','CH4','Ethane','Propane','Butane','NH3','H2S','N2','O2'):
            degas.imol[ID]=column_feed.imol[ID];column_feed.imol[ID]=0.
        degasser=auxiliary(self,DesignFlash,'V232',T=313.15,P=20*6894.757293)
        degasser.ins[0].copy_like(separator.outs[1]);degasser.ins[0].imass['Water']=0.
        degasser.outs[0].copy_like(degas);degasser.outs[1].copy_like(column_feed)
        degasser.simulate(run=False)
        column_preheater=native_hx(self,'E293',column_feed,350.,rigorous=True)
        # Table 8 T290: 65 psia and tray efficiency 0.75; native light-ends
        # column separates C5/C6. Recoveries/reflux are explicit assumptions.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        column=auxiliary(self,DesignColumn,'T290',LHK=('Pentane','Hexane'),
            Lr=.95,Hr=.995,k=1.5,P=65*6894.757293,partial_condenser=True,stage_efficiency=.75)
        column.ins[0].copy_like(column_preheater.outs[0])
        with process_heat(self.heating_agent):column.simulate()
        tail=mix(separator.outs[0],degas,column.outs[0])
        conditioned=tail.copy(None);conditioned.phase='g';conditioned.T=313.15
        native_hx(self,'PSA_feed_conditioner',tail,313.15,product=conditioned)
        tail=conditioned
        tail.imass['H2']-=recycled
        if tail.imass['H2'] < -1e-7:raise ValueError('Hydrotreater PSA recycle exceeds its available hydrogen')
        psa_heater=native_hx(self,'E294',tail,333.15)
        blowdown=native_hx(self,'E298',psa_heater.outs[0],313.15)
        native_compressor(self,'C251',blowdown.outs[0],20*6894.757293,50*6894.757293)
        product_cooler=native_hx(self,'E228_product',column.outs[1],313.15,rigorous=False)
        single_copy(oil,product_cooler.outs[0],'l')
        single_copy(water,aqueous,'l');single_copy(gas,tail,'g')
        gas.T=313.15;gas.P=50*6894.757293
        # Recycle leaves at the same reference state as the internal return.
        self.stage_streams['hydrotreater_PSA_return']=h2_stream(recycled,735*6894.757293)
        self.stage_streams['hydrotreater_PSA_return'].T=313.15
        self.actual_oil_yield=oil.F_mass/dry

    def _design(self):
        feed,h2,sulfur=self.ins;oil,water,gas=self.outs;d=self.design_results
        # PNNL-23053 Table 8 LHSV: 0.5, 0.5, 0.22 h^-1. Actual molecular
        # liquid volumes determine catalyst volume; Appendix B has 1/1/4 vessels.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        def liquid_volume(stream):
            clone=stream.copy(None);clone.phase='l'
            for ID in ('H2','CO','CO2','CH4','Ethane','Propane','NH3','H2S','N2','O2'):clone.imass[ID]=0.
            return float(clone.F_vol)
        volumes=(liquid_volume(feed)/.5,liquid_volume(self.stage_streams['stabilized_oil'])/.5,
                 liquid_volume(self.stage_streams['mild_hydrotreated_oil'])/.22)
        self.catalyst_kg=dict(stabilizer_catalyst=(volumes[0]+volumes[1])*self.config.catalyst_density_kg_m3,
                             hydrotreater_catalyst=volumes[2]*self.config.catalyst_density_kg_m3)
        for tag,volume,N,P in zip(('R205S','R205H','R215'),volumes,(1,1,4),(1200,2000,2000)):
            bed=auxiliary(self,DesignFixedBed,tag,volume=volume,N=N,P=P*6894.757293)
            bed.ins[0].copy_like(feed);bed.simulate()
            d[tag]=feed.F_vol/.028316846592
        by_tag={u.report_tag:u for u in self.native_units}
        def q(tag):return abs(float(by_tag[tag].Hnet))/MMBTU if tag in by_tag else 0.
        d.update(P200a=feed.F_vol/GAL/60/2,P210=sulfur.F_mass/LB,
            V203=by_tag['V203'].ins[0].F_mass/LB,V230=by_tag['V230'].ins[0].F_mass/LB,
            V232=oil.F_mass/LB,C231=gas.F_vol/.028316846592/60,
            T290=by_tag['T290'].ins[0].F_mass/LB,V290=by_tag['T290'].outs[0].F_vol/GAL/60/2,
            P206=by_tag['P206'].ins[0].F_vol/GAL/60,V222=gas.F_mass/LB)
        for tag in ('C251','C208','C252','C254'):d[tag]=by_tag[tag].power_utility.rate/1000
        # Appendix B HX duty sizing; actual native duties replace fixed
        # reference-duty multipliers. E215/E221 are process recuperation duties.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        d.update(E205=q('E205'),E215=abs(by_tag['E215'].total_heat_transfer)/MMBTU,
            E221=abs(by_tag['E221'].total_heat_transfer)/MMBTU,
            E228=q('E228_product')+q('PSA_feed_conditioner'),E229=q('E229'),E294=q('E294'),
            E298=q('E298'),H222=q('second_stage_preheater'),E227=q('E227'),E293=q('E293'))
        col=by_tag['T290']
        d['E2900']=abs(col.design_results['Enthalpy-balanced reboiler duty kJ/h'])/MMBTU
        d['E2901']=abs(col.condenser.Hnet)/MMBTU
        d['Actual hydrotreated oil yield']=self.actual_oil_yield
        d['Hydrotreater PSA hydrogen loss kg/h']=self.hydrogen_psa_loss
        d['Stabilizer H2 reacted kg/h']=self.stage_hydrogen['stabilized_oil']
        d['First stage H2 reacted kg/h']=self.stage_hydrogen['mild_hydrotreated_oil']
        d['Native equipment']=auxiliary_audit(self)


def boiling_cut_keys(stream,cutoff_c):
    """Return the adjacent populated molecular keys bracketing a normal Tb cut."""
    # SAF BiocrudeSplitter sorts molecules by normal Tb before defining keys.
    # Retain the actual molecular masses here; no gross-crude reallocation.
    # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_units.py
    ordered=sorted((c for c in stream.chemicals if c.Tb and c.locked_state is None
                    and float(stream.imass[c.ID])>max(stream.F_mass*1e-9,1e-10)),key=lambda c:c.Tb)
    lower=[c for c in ordered if c.Tb<=cutoff_c+273.15]
    upper=[c for c in ordered if c.Tb>cutoff_c+273.15]
    if not lower or not upper:raise ValueError('The molecular feed does not bracket the selected boiling cut')
    return lower[-1].ID,upper[0].ID


class HeavySplit(bst.Unit):
    """Native diesel/heavy separation on explicit F-6 compounds."""
    _N_outs=2
    auxiliary_unit_names=('native_units',)
    def _init(self,enabled,heating_agent,cutoff_c=325.):
        self.enabled,self.heating_agent=enabled,heating_agent
        self.cutoff_c=cutoff_c
        self.native_units=[]
    def _run(self):
        self.native_units=[]
        feed,=self.ins;light,heavy=self.outs
        if not self.enabled:
            light.copy_like(feed);heavy.empty();return
        # PNNL-23053 Table 10: T320 top pressure 15 psia, efficiency 0.75.
        # Appendix A/F-6 identify the heavy PAHs. Normal Tb determines the
        # bracketing keys. 99% key recoveries and k=1.5 are explicit
        # separation assumptions; the resulting heavy fraction is calculated.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        col=auxiliary(self,DesignBoilingColumn,'T320',cutoff_c=self.cutoff_c,LHK=boiling_cut_keys(feed,self.cutoff_c),
            Lr=.99,Hr=.99,k=1.5,P=15*6894.757293,partial_condenser=False,stage_efficiency=.75)
        col.check_LHK=False
        col.ins[0].copy_like(feed)
        with process_heat(self.heating_agent):col.simulate()
        for target,source in zip(self.outs,col.outs):
            target.phase='l';target.mol=source.mol;target.T=source.T;target.P=source.P
        self.column=col
    def _design(self):
        self.design_results['Normal-boiling cutoff C']=self.cutoff_c
        if self.enabled:self.design_results['Light/heavy keys']=list(self.column.LHK)
        self.design_results['Actual heavy fraction']=self.outs[1].F_mass/max(self.ins[0].F_mass,1e-12)
        self.design_results['Native equipment']=auxiliary_audit(self)


@equipment_costs('hydrocracking')
class Hydrocracking(bst.Unit):
    """Appendix C cracked molecules and atom-balanced hydrogen uptake."""
    _N_ins=2
    _N_outs=3
    auxiliary_unit_names=('native_units',)
    def _init(self,config,heating_agent):
        self.config,self.heating_agent=config,heating_agent
        self.native_units=[]
    def _run(self):
        self.native_units=[]
        feed,h2=self.ins;oil,water,gas=self.outs
        for s in self.outs:s.empty();s.T=313.15;s.P=101325.
        gas.phase='g';oil.phase=water.phase='l'
        C,H,O,N,S=elements(feed)
        # PNNL-23053 Appendix C: nonane/methylcyclohexane/octane 35.8/44.4/
        # 19.8 wt%. Table F-8 supplies identities. Carbon conservation fixes
        # the liquid mass; heteroatom removal fixes H2O, NH3 and H2S.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        carbon_fraction=sum(z*self.chemicals[ID].atoms['C']*ATOMIC[0]/self.chemicals[ID].MW
                            for ID,z in CRACKED_PROFILE.items())
        mass=C*ATOMIC[0]/carbon_fraction
        for ID,z in CRACKED_PROFILE.items():oil.imass[ID]=mass*z
        water.imol['Water']=O;gas.imol['NH3']=N;gas.imol['H2S']=S
        consumed=(elements(oil)[1]+2*O+3*N+2*S-H)/2
        h2.empty();h2.phase='g';h2.T=313.15;h2.P=283*6894.757293
        h2.imol['H2']=max(consumed,0.);gas.imol['H2']=max(-consumed,0.)
        # Appendix C: 1382 F, 1270 psia. Table 10 rounds these to 1380 F,
        # 1300 psia. LHSV=1 h^-1 is an engineering sizing assumption.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        pressure=1270*6894.757293;temperature=(1382-32)*5/9+273.15
        compressor=native_compressor(self,'C522',h2,h2.P,pressure)
        pump=auxiliary(self,DesignPump,'hydrocracker_feed_pump',P=pressure)
        pump.ins[0].copy_like(feed);pump.simulate()
        mixed=bst.Stream(None,thermo=self.thermo)
        mixed.mix_from((pump.outs[0],compressor.outs[0]),conserve_phases=True)
        final=bst.Stream(None,thermo=self.thermo,T=temperature,P=pressure)
        final.mix_from(self.outs);final.vle(T=temperature,P=pressure)
        rec=auxiliary(self,DesignRecuperator,'E513',dT=20.)
        rec.ins[0].copy_like(mixed);rec.ins[1].copy_like(final);rec.simulate()
        preheat=native_hx(self,'H508',rec.outs[0],temperature,rigorous=True)
        native_hx(self,'R510_jacket',preheat.outs[0],temperature,product=final)
        # Prescribed water/gas outlets and liquid temperature define the net
        # cooler/separator duty, including all actual molecular phase changes.
        target=bst.Stream(None,thermo=self.thermo)
        target.mix_from(self.outs,conserve_phases=True)
        native_hx(self,'E516_E517',rec.outs[1],313.15,product=target)
        vessel=auxiliary(self,DesignFixedBed,'R510',volume=feed.F_vol,P=pressure)
        vessel.ins[0].copy_like(feed);vessel.simulate()
        self.catalyst_kg=dict(hydrocracker_catalyst=feed.F_vol*self.config.catalyst_density_kg_m3)
    def _design(self):
        self.design_results.update(HCK=self.ins[0].F_vol/GAL/42*24,
            **{'Temperature K':(1382-32)*5/9+273.15,'Native equipment':auxiliary_audit(self)})


@equipment_costs('finishing')
class ProductFinishing(bst.Unit):
    """Native molecular gasoline/diesel separation and Appendix B sizing."""
    _N_ins=2
    _N_outs=2
    auxiliary_unit_names=('native_units',)
    def _init(self,heating_agent,heavy_split,cutoff_c=140.):
        self.heating_agent,self.heavy_split=heating_agent,heavy_split
        self.cutoff_c=cutoff_c
        self.native_units=[]
    def _run(self):
        self.native_units=[]
        mixed=bst.Stream(None,thermo=self.thermo)
        mixed.mix_from(self.ins,conserve_phases=True)
        # PNNL-23053 Table 10: T310 25 psia, efficiency 0.75; F-6 slate.
        # Appendix A/F-6 normal-boiling cut selects the adjacent keys.
        # 99% recoveries and reflux multiplier
        # k=1.5 define an explicit boiling-range cut, not a fuel-yield ratio.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        col=auxiliary(self,DesignBoilingColumn,'T310',cutoff_c=self.cutoff_c,LHK=boiling_cut_keys(mixed,self.cutoff_c),
            Lr=.99,Hr=.99,k=1.5,P=25*6894.757293,partial_condenser=False,stage_efficiency=.75)
        col.check_LHK=False
        col.ins[0].copy_like(mixed)
        with process_heat(self.heating_agent):col.simulate()
        for target,source,tag in zip(self.outs,col.outs,('E315','E325')):
            cooler=native_hx(self,tag,source,313.15)
            target.phase='l';target.mol=cooler.outs[0].mol;target.T=313.15;target.P=101325.
        self.column=col
    def _design(self):
        d=self.design_results;col=self.column
        d['Normal-boiling cutoff C']=self.cutoff_c
        d['Light/heavy keys']=list(col.LHK)
        other=getattr(self.heavy_split,'column',None)
        # PNNL-23053 Appendix B: columns lb/h; exchangers MMBtu/h; reflux
        # drums/pumps gpm. All inputs below come from native column designs.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        for suffix,c in (('310',col),('320',other)):
            d['T'+suffix]=c.ins[0].F_mass/LB if c else 0.
            d['E'+suffix+'0']=abs(c.design_results['Enthalpy-balanced reboiler duty kJ/h'])/MMBTU if c else 0.
            d['E'+suffix+'1']=abs(c.condenser.Hnet)/MMBTU if c else 0.
            d['V'+suffix]=c.outs[0].F_vol/GAL/60 if c else 0.
        d['P332']=col.outs[1].F_vol/GAL/60/2
        d['P333']=other.outs[1].F_vol/GAL/60/2 if other else 0.
        for u in self.native_units:
            if u.report_tag in ('E315','E325'):d[u.report_tag]=abs(u.Hnet)/MMBTU
        d['Native equipment']=auxiliary_audit(self)


@equipment_costs('hydrogen')
class HydrogenPlant(bst.Facility):
    """80% methane reforming, 98% CO shift, 85% PSA recovery; demand driven."""
    network_priority = 0
    auxiliary_unit_names=('native_units',)
    _N_ins = 3
    _N_outs = 3

    def _init(self, config, demands, heating_agent):
        self.config, self.demands, self.heating_agent = config, demands, heating_agent
        self.native_units=[]

    def _run(self):
        offgas, ng, water = self.ins
        h2, tail, condensate = self.outs
        required = sum(float(s.imol['H2']) for s in self.demands)
        ng.empty(); water.empty()
        ng_atoms = sum((z*atom_vector(self.chemicals[k]) for k,z in NATURAL_GAS.items()),np.zeros(5))
        def reform(makeup):
            amounts = elements(offgas)+makeup*ng_atoms
            C,H,O,N,S = amounts
            inert_n2 = float(offgas.imol['N2'])+makeup*NATURAL_GAS['N2']
            N -= 2*inert_n2
            unreformed = .2*(offgas.imol['CH4']+makeup*NATURAL_GAS['CH4'])
            co = .02*max(C-unreformed,0.)
            co2 = max(C-unreformed-co,0.)
            reaction_water = co+2*co2-O
            hydrogen = H/2-2*unreformed-1.5*N-S+reaction_water
            return hydrogen,unreformed,co,co2,reaction_water,N,S,inert_n2
        base = reform(0.)[0]
        increment = reform(1.)[0]-base
        makeup = max((required/.85-base)/increment,0.)
        for name,z in NATURAL_GAS.items(): ng.imol[name] = makeup*z
        ng.phase = 'g'
        hydrogen,ch4,co,co2,consumed,N,S,inert_n2 = reform(makeup)
        carbon = elements(offgas)[0]+makeup*ng_atoms[0]
        steam = max(2.4*carbon,consumed,0.)
        water.imol['Water'] = steam
        for s in self.outs: s.empty(); s.T = 313.15; s.P = 101325.
        h2.phase = tail.phase = 'g'; condensate.phase = 'l'
        h2.imol['H2'] = required; h2.P = 283*6894.757293
        tail.imol['H2'] = max(hydrogen-required,0.)
        tail.imol['CH4'],tail.imol['CO'],tail.imol['CO2'] = ch4,co,co2
        tail.imol['NH3'],tail.imol['H2S'] = N,S
        tail.imol['N2'] = inert_n2
        condensate.imol['Water'] = max(steam-consumed,0.)
        self.psa_production = hydrogen*.85

    def _design(self):
        d = self.design_results
        d['SMR'] = self.psa_production*SCF_KMOL*24/1e6
        d['Steam-to-carbon ratio'] = 2.4
        d['Methane conversion'] = .8; d['PSA recovery'] = .85
        d['Hydrogen demand kg/h'] = self.outs[0].F_mass
        # Appendix A S600/S609: process offgas compression 50 -> 405 psia.
        self.native_units=[]
        compressor=native_compressor(self,'reformer_offgas_compressor',self.ins[0],
                                     50*6894.757293,405*6894.757293)
        # Isothermal compressor work and intercooling close within its native
        # auxiliary; the reaction boundary therefore needs the material Hnet.
        net = sum(net_h(s) for s in self.outs)-sum(net_h(s) for s in self.ins)
        # Reaction water enters as liquid. Its evaporation/boiler duty is
        # below 270 C and must not be charged as 850 C reaction heat.
        from chemicals.iapws import iapws95_properties, iapws95_Tsat
        steam_pressure = 670*6894.757293
        boiling_T = iapws95_Tsat(steam_pressure)
        vapor_h = iapws95_properties(boiling_T+.001,steam_pressure)[3]/1000
        liquid_h = iapws95_properties(self.ins[2].T,101325.)[3]/1000
        consumed_water = max(self.ins[2].F_mass-self.outs[2].F_mass,0.)
        self.low_temperature_heat_duty = min(consumed_water*(vapor_h-liquid_h),max(net,0.))
        hot=self.ins[0].copy(None);hot.phase='g';hot.T=1123.15
        sensible=max(hot.H-self.ins[0].H,0.)
        high_heat = max(net-self.low_temperature_heat_duty,sensible*.25,0.)
        duty(self,self.low_temperature_heat_duty,boiling_T)
        duty(self,high_heat,1123.15)
        duty(self,net-high_heat-self.low_temperature_heat_duty,683.15)
        d['Low-temperature boiler heat kJ/h'] = self.low_temperature_heat_duty
        d['High-temperature reforming heat kJ/h'] = high_heat
        d['Native equipment']=auxiliary_audit(self)


class HydrogenDistribution(bst.Facility):
    network_priority = 1
    _N_ins = 1
    _N_outs = 2
    def _run(self): pass


class SteamDrivers(bst.Facility):
    """Closed steam-driver loop, including boiler, condenser and 1% vent loss."""
    network_priority = 1.5
    _N_ins = _N_outs = 1

    def _init(self, hydrogen_plant, heating_agent):
        self.hydrogen_plant,self.heating_agent = hydrogen_plant,heating_agent

    def _run(self):
        water, = self.ins
        vent, = self.outs
        capacity = self.hydrogen_plant.design_results['SMR']/44.5
        # Appendix A S733: 127950 lb/h, 750 F, 670 psia. S763/S764:
        # 1% extraction at 155 psia; balance at 17 psia, 219 F, x=0.98.
        # Table D-3: 75% steam-driver efficiency (engineering transfer from
        # the alternate reformer; the base-case table gives the stream states).
        self.steam_kg_h = mass = 127950*LB*capacity
        # https://chemicals.readthedocs.io/chemicals.iapws.html
        # IAPWS-95 steam at pressure; ideal-gas water overestimates shaft work.
        from chemicals.iapws import iapws95_properties, iapws95_Tsat
        pressure = 17*6894.757293
        saturated_T = iapws95_Tsat(pressure)
        hot_h = iapws95_properties((750-32)*5/9+273.15,670*6894.757293)[3]/1000
        vapor_h = iapws95_properties(saturated_T+.001,pressure)[3]/1000
        liquid_h = iapws95_properties(saturated_T-.001,pressure)[3]/1000
        returned_h = iapws95_properties((150-32)*5/9+273.15,pressure)[3]/1000
        exhaust_h = .98*vapor_h+.02*liquid_h
        self.generated_kw = max(mass*(hot_h-exhaust_h)*.75/3600,0.)
        self.boiler_duty = max(mass*(hot_h-returned_h),0.)
        water.empty(); water.imass['Water'] = .01*mass
        vent.copy_like(water); vent.phase = 'g'; vent.T = (482-32)*5/9+273.15
        vent.P = 155*6894.757293

    def _design(self):
        water, = self.ins
        vent, = self.outs
        self.power_utility.production = self.generated_kw
        duty(self,self.boiler_duty,(750-32)*5/9+273.15)
        # Qnet = Hout-Hin + generated electricity for a power-producing cycle.
        condenser = net_h(vent)-net_h(water)+self.generated_kw*3600-self.boiler_duty
        duty(self,condenser,450.)
        self.design_results.update({'Steam circulation kg/h':self.steam_kg_h,
            'Recovered shaft power kW':self.generated_kw,'Boiler heat kJ/h':self.boiler_duty,
            'Condenser heat kJ/h':-condenser})


@equipment_costs('heat_recovery')
class HeatRecovery(bst.Facility):
    """Char, retentate and purge combustion with temperature-limited recovery."""
    network_priority = 2
    auxiliary_unit_names=('native_units',)
    _N_ins = 4
    _N_outs = 2

    def _init(self, config, process_units, reactor, heating_agent):
        self.config, self.process_units = config, process_units
        self.reactor, self.heating_agent = reactor, heating_agent
        self.native_units=[]

    def _run(self):
        char,retentate,tail,air = self.ins
        stack,ash = self.outs
        air.empty(); stack.empty(); ash.empty()
        C,H,O,N,S = sum((elements(s) for s in self.ins[:3]),np.zeros(5))
        required = max(C+H/4+S-O/2,0.)
        air.imol['O2'] = required*(1+self.config.excess_air)
        air.imol['N2'] = air.imol['O2']*.79/.21
        air.phase = stack.phase = 'g'; ash.phase = 's'
        stack.imol['CO2'],stack.imol['Water'],stack.imol['SO2'] = C,H/2,S
        stack.imol['N2'] = N/2+air.imol['N2']
        stack.imol['O2'] = air.imol['O2']-required
        ash.imass['Ash'] = sum(float(s.imass['Ash']) for s in self.ins[:3])
        stack.T = 343.15; ash.T = 343.15
        stack.P = ash.P = 101325.

    def _design(self):
        d = self.design_results
        loss = self.reactor.heat_loss
        # C101 air compression is part of the pyrolysis/heat-recovery boundary.
        # Appendix C combustor pressure=21 psia; mechanical work is rejected
        # by the native isothermal-compressor intercooling utility.
        self.native_units=[]
        compressor=native_compressor(self,'C101_air',self.ins[3],101325.,self.config.pressure_pa)
        air_power=compressor.power_utility.rate
        available = max(sum(net_h(s) for s in self.ins)-sum(net_h(s) for s in self.outs)-loss,0.)
        # Table 12 reformer burners operate at 1800 F (982 C), separately
        # from the 609 C char/sand heater. Only the fuel-gas portion can supply
        # the 850 C reformer and 750 C hydrocracker; char heat remains low-grade.
        high_available = 0.
        if self.config.scenario == 'hydrotreated':
            fuel = self.ins[2]
            C,H,O,N,S = elements(fuel)
            oxygen = max(C+H/4+S-O/2,0.)
            burner_air = bst.Stream(None,thermo=self.thermo,phase='g')
            burner_air.imol['O2'] = oxygen*(1+self.config.excess_air)
            burner_air.imol['N2'] = burner_air.imol['O2']*.79/.21
            exhaust = bst.Stream(None,thermo=self.thermo,phase='g',
                T=(1800-32)*5/9+273.15,CO2=C,Water=H/2,SO2=S,
                N2=N/2+burner_air.imol['N2'],O2=burner_air.imol['O2']-oxygen)
            high_available = max(net_h(fuel)+net_h(burner_air)-net_h(exhaust),0.)
        high_demand = sum(max(float(hu.duty),0.) for u in self.process_units
            for hu in u.heat_utilities if getattr(u,'high_temperature_service',False))
        low_demand = sum(max(float(hu.duty),0.) for u in self.process_units
            for hu in u.heat_utilities if not getattr(u,'high_temperature_service',False))
        lower_boiler_heat = sum(getattr(u,'low_temperature_heat_duty',0.) for u in self.process_units)
        high_demand = max(high_demand-lower_boiler_heat,0.)
        low_demand += lower_boiler_heat
        self.high_recovered = min(high_available,high_demand,available)
        self.recovered = self.high_recovered+min(max(available-self.high_recovered,0.),low_demand)
        self.heat_loss = loss
        recovered_heat(self,self.recovered)
        self.dumped = max(available-self.recovered,0.)
        duty(self,-self.dumped,882.15)
        # Appendix B equipment specifications: 8.7 MMBtu/h at 104 ft2 and
        # 26.2 MMBtu/h at 476 ft2. Hold U and approach temperatures fixed and
        # recalculate duty from the actual exhaust's native sensible enthalpy.
        flue = self.outs[0].copy(None)
        flue.T = 882.15; h_hot = flue.H
        flue.T = 580.; h_mid = flue.H
        high = min(max(h_hot-h_mid,0.),available)
        low = min(max(h_mid-self.outs[0].H,0.),max(available-high,0.))
        d['E180'] = 104*high/(8.7*MMBTU)
        d['E181'] = 476*low/(26.2*MMBTU)
        d['E180 exhaust sensible duty kJ/h'] = high
        d['E181 exhaust sensible duty kJ/h'] = low
        d['C101'] = self.reactor.dry_flow*24/1000
        d['C101 shaft demand kW'] = air_power
        d['Available combustion heat kJ/h'] = available
        d['Recovered heat kJ/h'] = self.recovered
        d['High-temperature fuel-gas recovery kJ/h'] = self.high_recovered
        d['High-temperature fuel-gas availability kJ/h'] = high_available
        d['High-temperature process demand kJ/h'] = high_demand
        d['Rejected surplus heat kJ/h'] = self.dumped
        d['Native equipment']=auxiliary_audit(self)


@equipment_costs('balance_of_plant')
class BalanceOfPlant(bst.Facility):
    """Report cooling circulation, water losses and common plant auxiliaries."""
    network_priority = 3
    _N_ins = 1
    _N_outs = 2

    def _init(self, config, process_units, reactor, heating_agent):
        self.config, self.process_units, self.reactor = config,process_units,reactor
        self.heating_agent = heating_agent

    def _run(self):
        # Heat-utility duties are available in the facility design stage.
        pass

    def _design(self):
        cooling = -sum(min(float(hu.duty),0.) for u in self.process_units
                       for hu in u.heat_utilities if hu.agent and hu.agent.iscooling_agent)
        # Section 3.6: air coolers precede cooling-water trim. The 20% fraction
        # is an engineering assumption; water losses use Table 13, 29/4902 gpm.
        circulation = cooling*.20/(4.184*(20*5/9))
        makeup = circulation*29/4902
        water, = self.ins
        evaporation,blowdown = self.outs
        water.empty(); water.imass['Water'] = makeup
        water.split_to(evaporation,blowdown,.80)
        evaporation.phase = 'g'; evaporation.T = 305.37
        blowdown.T = 305.37
        self.design_results['CTW'] = circulation/1000/GAL/60
        for tag,_,_,units,*_ in EQUIPMENT['balance_of_plant']:
            if units == 'dry t/day': self.design_results[tag] = self.reactor.dry_flow*24/1000
        self.design_results['Cooling demand kJ/h'] = cooling
        self.design_results['Cooling circulation kg/h'] = circulation
        power = circulation/1000/3600*200000/.75/1000+cooling/3600*.005
        self.add_power_utility(power)
        # Evaporation draws heat from the process cooling load, not a fresh
        # heating utility. Reverse a cooling duty to retain that heat within
        # the cooling network while closing material/shaft/heat energy.
        retained = sum(net_h(s) for s in self.outs)-net_h(water)-power*3600
        if retained > 0:
            hu = self.add_heat_utility(-retained,320.,313.15,heat_transfer_efficiency=1.)
            hu.reverse()
        else:
            duty(self,retained,320.)


@equipment_costs('product_storage')
class ProductStorage(bst.Facility):
    network_priority = 3
    _N_ins = _N_outs = 0
    def _init(self, config, gasoline, diesel, sulfur):
        self.config, self.gasoline, self.diesel, self.sulfur = config,gasoline,diesel,sulfur
    def _run(self): pass
    def _design(self):
        self.design_results.update(GAST=self.gasoline.F_vol*self.config.storage_hours/GAL/.90,
            DIST=self.diesel.F_vol*self.config.storage_hours/GAL/.90,
            SULT=self.sulfur.F_vol/GAL*24)


class WaterDistribution(bst.Facility):
    """Connect native PWC aggregate supply to its specified demand streams."""
    network_priority = 6
    _N_ins = 1
    _N_outs = 2
    _outs_size_is_fixed = False
    def _run(self): pass


class ProcessWaterCenter(bst.ProcessWaterCenter):
    """Native PWC mass/cost algorithms with recycle cooling and pump heat."""
    network_priority = 5
    @property
    def process_water_price(self):return self._local_process_water_price
    @process_water_price.setter
    def process_water_price(self,value):self._local_process_water_price=float(value)
    def _design(self):
        q = sum(net_h(s) for s in self.outs)-sum(net_h(s) for s in self.ins)
        if abs(q)>1e-7:
            self.add_heat_utility(q, 320.,313.15,heat_transfer_efficiency=1.)
    def _cost(self):
        super()._cost()
        power = self.power_utility.rate
        if power:
            self.add_heat_utility(-power*3600,320.,313.15,heat_transfer_efficiency=1.)


class InventoryMaterials(bst.Facility):
    """Annual replacement/dosing streams; catalysts are not reaction reactants."""
    network_priority = 3
    _N_ins = _N_outs = 1
    def _init(self, config, operating_hours, reactors, bop, boiler_water_streams=()):
        self.config,self.operating_hours,self.reactors,self.bop = config,operating_hours,reactors,bop
        self.boiler_water_streams = boiler_water_streams
    def _run(self): pass
    def _design(self):
        feed, = self.ins
        spent, = self.outs
        feed.empty()
        keys = dict(stabilizer_catalyst='StabilizerCatalyst',
                    hydrotreater_catalyst='HydrotreaterCatalyst',
                    hydrocracker_catalyst='HydrocrackerCatalyst')
        for reactor in self.reactors:
            for key,kg in getattr(reactor,'catalyst_kg',{}).items():
                feed.imass[keys[key]] += kg/self.config.catalyst_lifetime_years/self.operating_hours
        flow = self.bop.ins[0].F_mass
        feed.imass['CoolingChemicals'] = flow*self.config.cooling_chemical_mg_kg/1e6
        steam = sum(float(s.F_mass) for s in self.boiler_water_streams)
        feed.imass['BoilerChemicals'] = steam*self.config.boiler_chemical_mg_kg/1e6
        spent.copy_like(feed)
