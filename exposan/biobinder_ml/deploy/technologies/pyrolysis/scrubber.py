# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Reactive wet spray-tower FGD with explicit makeup and purge streams."""
from dataclasses import dataclass
from math import isfinite, pi, sqrt
import biosteam as bst
import thermosteam as tmo
from biosteam.units.decorators import cost

EPA_FACT = 'https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=P1008OGT.TXT'
BOILER = 'https://biosteam.readthedocs.io/en/latest/_modules/biosteam/facilities/_boiler_turbogenerator.html'


@dataclass(frozen=True)
class ScrubberConfig:
    # BioSTEAM BoilerTurbogenerator: 92% SO2 removal, lime/SO2=1.2 mol/mol.
    # https://biosteam.readthedocs.io/en/latest/_modules/biosteam/facilities/_boiler_turbogenerator.html
    removal: float = .92
    lime_ratio: float = 1.2
    # Preliminary hydraulic assumptions: A=Q/u, H=u*t; recycle=L/G*Q.
    # EPA-452/F-03-016 describes an empty spray tower, low gas pressure drop,
    # nozzle-driven liquid contact and high recirculation; https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=P1008OGT.TXT
    gas_velocity_m_s: float = 2.
    contact_time_s: float = 3.
    liquid_gas_L_m3: float = 10.
    pump_head_m: float = 20.
    pressure_drop_pa: float = 1000.
    pump_efficiency: float = .70
    fan_efficiency: float = .65
    slurry_solids_fraction: float = .15
    outlet_temperature_k: float = 333.15

    def __post_init__(self):
        for key, value in vars(self).items():
            if not isfinite(value) or value <= 0:
                raise ValueError(f'{key} must be finite and positive')
        if self.removal > 1 or self.lime_ratio < self.removal:
            raise ValueError('Removal must be <=1 and lime must cover reacted SO2')
        if any(getattr(self, k) > 1 for k in ('pump_efficiency', 'fan_efficiency')):
            raise ValueError('Efficiency must be <=1')
        if self.slurry_solids_fraction >= 1:
            raise ValueError('Slurry solids fraction must be <1')
        if not 298.15 <= self.outlet_temperature_k <= 343.15:
            raise ValueError('Wet scrubber outlet temperature must be 25-70 C')


# EPA-452/F-03-016: spray-tower capital $4200-13000/(standard m3/s),
# 2002 USD; midpoint $8600, linear flow normalization, CEPCI2002=395.6.
# BM=1 treats the quoted capital allowance as installed; pumps/fan are included.
# Standard flow uses 293.15 K and 101325 Pa; EPA range 0.7-47 standard m3/s.
# https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=P1008OGT.TXT
@cost('Standard gas flow', ID='Wet spray-tower FGD package', units='m3/s',
      S=1., cost=8600., CE=395.6, n=1., BM=1.)
class SprayTowerFGD(bst.Facility):
    """Gas, water demand, CaO and oxidation air -> cleaned gas and wet sulfate purge.

    Internal slurry recirculation is a design flow; only makeup crosses the
    process boundary. Removal is prescribed, with geometry and utility sizing.
    """
    _N_ins = 4
    _N_outs = 2
    network_priority = 2.1
    _units = {'Standard gas flow': 'm3/s', 'Actual gas flow': 'm3/s',
              'Diameter': 'm', 'Contact height': 'm', 'Tower volume': 'm3',
              'Recycle liquid': 'm3/hr', 'Pressure drop': 'Pa',
              'SO2 inlet': 'kg/hr', 'SO2 removed': 'kg/hr',
              'Makeup water': 'kg/hr', 'Purge solids': 'kg/hr'}

    def _init(self, config=None, heating_agent=None):
        self.config = config or ScrubberConfig()
        self.heating_agent = heating_agent
        c = self.config
        # Same net oxidation chemistry as BioSTEAM's CaO boiler FGD branch.
        # https://biosteam.readthedocs.io/en/latest/_modules/biosteam/facilities/_boiler_turbogenerator.html
        self.reaction = tmo.Reaction('SO2 + CaO + 0.5 O2 -> CaSO4',
                                     'SO2', c.removal, chemicals=self.chemicals)

    def _run(self):
        gas, water, lime, air = self.ins
        clean, purge = self.outs
        c = self.config
        lime.empty(); air.empty(); clean.empty(); purge.empty()
        n = float(gas.imol['SO2'])
        lime.imol['CaO'] = n*c.lime_ratio
        lime.T = air.T = 298.15
        air.phase = 'g'
        air.imol['O2'] = max(.5*n*c.removal-float(gas.imol['O2']), 0.)
        air.imol['N2'] = air.imol['O2']*.79/.21
        reacted = gas.copy(None)
        reacted.mix_from((gas, lime, air), energy_balance=False)
        if n: self.reaction(reacted)
        purge.copy_flow(reacted, ('CaO', 'CaSO4'), remove=True)
        dry_solids = purge.F_mass
        liquid = dry_solids*(1-c.slurry_solids_fraction)/c.slurry_solids_fraction
        # Outlet water vapour follows pure-water saturation at scrubber T/P.
        # https://thermosteam.readthedocs.io/en/latest/Chemical.html
        y = float(self.chemicals.Water.Psat(c.outlet_temperature_k))/gas.P
        if y >= 1: raise ValueError('Wet FGD requires pressure above water saturation')
        dry_mol = reacted.F_mol-float(reacted.imol['Water'])
        vapor_water = dry_mol*y/(1-y)*self.chemicals.Water.MW
        incoming_water = float(reacted.imass['Water'])
        water.imass['Water'] = max(liquid+vapor_water-incoming_water, 0.)
        water.T = 298.15
        clean.copy_like(reacted)
        clean.imass['Water'] = vapor_water
        purge.imass['Water'] = incoming_water+water.imass['Water']-vapor_water
        clean.phase = 'g'; purge.phase = 'l'
        clean.T = purge.T = c.outlet_temperature_k
        clean.P = purge.P = gas.P

    def _design(self):
        gas, water, lime, air = self.ins
        clean, purge = self.outs
        c = self.config
        actual = max(gas.F_vol, clean.F_vol)/3600
        standard = (gas.F_mol+air.F_mol)*8.314462618*293.15/101325/3.6
        area = actual/c.gas_velocity_m_s
        height = c.gas_velocity_m_s*c.contact_time_s
        recycle = actual*c.liquid_gas_L_m3/1000
        pump_kw = recycle*1000*9.80665*c.pump_head_m/c.pump_efficiency/1000
        fan_kw = actual*c.pressure_drop_pa/c.fan_efficiency/1000
        self.add_power_utility(pump_kw+fan_kw)
        self.design_results.update({'Standard gas flow': standard,
            'Actual gas flow': actual, 'Diameter': sqrt(4*area/pi),
            'Contact height': height, 'Tower volume': area*height,
            'Recycle liquid': recycle*3600, 'Pressure drop': c.pressure_drop_pa,
            'SO2 inlet': float(gas.imass['SO2']),
            'SO2 removed': float(gas.imass['SO2']-clean.imass['SO2']),
            'Makeup water': water.F_mass, 'Purge solids': purge.F_mass-purge.imass['Water']})
        # Qutility=sum(Hout+Hfout)-sum(Hin+Hfin)-W; reaction/evaporation included.
        q = sum(s.H+s.Hf for s in self.outs)-sum(s.H+s.Hf for s in self.ins)-(pump_kw+fan_kw)*3600
        if abs(q) > 1e-7:
            self.add_heat_utility(q, 333.15, c.outlet_temperature_k,
                agent=self.heating_agent if q > 0 else None, heat_transfer_efficiency=1.)

    def cost_metadata(self):
        q = self.design_results['Standard gas flow']
        return dict(source=EPA_FACT, reference='EPA-452/F-03-016 spray-tower capital range',
            original_quote_year=2002, original_cost_basis='capital allowance',
            reference_cepci=395.6, target_cepci=596.2, target_year=2020,
            reference_size=1., size=q, size_unit='standard m3/s at 293.15 K, 101325 Pa',
            exponent=1., bare_module_factor=1., capital_2002_usd_per_sm3_s=[4200.,13000.],
            standard_flow_range_sm3_s=[.7,47.], within_reference_flow_range=.7 <= q <= 47.,
            installed_2020_range_usd=[v*q*596.2/395.6 for v in (4200.,13000.)],
            hydraulic_basis='Specified velocity/contact time/L:G/head/dP/efficiencies; prescribed removal',
            chemistry_source=BOILER)
