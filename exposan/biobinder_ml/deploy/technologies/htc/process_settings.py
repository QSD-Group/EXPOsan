# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""HTC design specifications; uncalibrated extensions remain identifiable."""
from dataclasses import dataclass
from math import isfinite

from .._capacity import SHORT_TON_KG


@dataclass(frozen=True)
class HTCConfig:
    # D17 Fig.2, §3.6, Appendix A: 220 C, 1 h; liquid water plus 10 bar gas.
    # https://doi.org/10.3390/en10020211
    temperature_k: float = 493.15
    residence_time_h: float = 1.
    pressure_pa: float | None = None
    gas_overpressure_pa: float = 1e6
    design_pressure_factor: float = 1.5
    design_temperature_margin_k: float = 25.  # Engineering design allowance; not a D17 fit.
    slurry_solids: float = .20
    working_volume_fraction: float = .75
    max_vessel_m3: float = 50.
    # D17 Appendix A.2: 3 m3 mixing tank at 5.48 m3/h reference slurry.
    # Residence-time scaling is an engineering extension, not a D17 fit.
    mixing_time_h: float = 3./5.48
    recovery_fraction: float = .75
    exchanger_approach_k: float = 30.
    preheater_max_temperature_k: float = 428.15  # D17 AppendixA.4:155C fouling limit.
    # D17 Appendix A.3: 3 bar per preheater, eta_piston=.50.
    pump_efficiency: float = .50
    preheater_pressure_drop_pa: float = 6e5
    cake_moisture: float = .50
    product_moisture: float = .08
    solids_capture: float = .99
    # D17 Appendix A.10: 51 kWh/metric tonne pellets; optional outlet scenario.
    pelletize: bool = False
    grind: bool = True
    # A fully purged water loop is the conservative baseline. Recycle requires
    # an explicit treatment cost/factor: no cost-free organic removal is assumed.
    recycle_fraction: float = 0.
    treatment_usd_m3: float | None = None
    treatment_kwh_m3: float | None = None
    heating_agent_temperature_k: float = 573.15
    land_acres: float = 3.
    cost_year: int = 2020
    kinetic_model: str = 'wang'
    allow_extrapolation: bool = False
    heating_period_min: float = 0.
    # K23 hemicellulose time includes heating, unlike cellulose and lignin.
    # https://doi.org/10.1016/j.biteb.2023.101643 §2.3.2
    # Zero denotes an isothermal comparator, not a reproduced heating trajectory.

    def __post_init__(self):
        for name, value in self.__dict__.items():
            if isinstance(value, (int, float)) and not isinstance(value, bool):
                if not isfinite(value) or value < 0:
                    raise ValueError(f'{name} must be finite and nonnegative')
        for name in ('residence_time_h', 'max_vessel_m3', 'mixing_time_h'):
            if getattr(self, name) <= 0: raise ValueError(f'{name} must be positive')
        for name in ('slurry_solids', 'working_volume_fraction', 'pump_efficiency'):
            if not 0 < getattr(self, name) < 1: raise ValueError(f'{name} must be in (0,1)')
        for name in ('recovery_fraction', 'solids_capture', 'recycle_fraction'):
            if not 0 <= getattr(self, name) <= 1: raise ValueError(f'{name} must be in [0,1]')
        if not 0 <= self.product_moisture < self.cake_moisture < 1:
            raise ValueError('Require 0 <= product moisture < cake moisture < 1')
        if self.design_pressure_factor < 1: raise ValueError('Design pressure factor must be >=1')
        if not 373.15 < self.temperature_k < 647.096:raise ValueError('HTC requires subcritical hot water')
        if self.pressure_pa is not None and self.pressure_pa<=0:raise ValueError('Operating pressure must be positive')
        if self.heating_agent_temperature_k<=self.temperature_k+10:raise ValueError('Heating agent must exceed reactor temperature by at least10K')
        if self.recycle_fraction and (self.treatment_usd_m3 is None or self.treatment_kwh_m3 is None):
            raise ValueError('Water recycle requires explicit treatment USD/m3 and kWh/m3')
        if self.cost_year != 2020: raise ValueError('This implementation uses the shared 2020 USD basis')
        if self.kinetic_model == 'k26_published':
            raise NotImplementedError('K26 final scenario equations/parameters are not verified; no thesis substitution')
        if self.kinetic_model not in ('wang','k23_additive_screening'):
            raise ValueError('Unknown kinetic model')
        if self.kinetic_model=='k23_additive_screening' and not self.allow_extrapolation and not (473.15 <= self.temperature_k <= 533.15 and self.residence_time_h > .5):
            raise ValueError('Outside K26 stated comparison domain: 200-260 C, time >30 min; opt in to extrapolation')
