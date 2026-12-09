# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Route specifications and auditable HTG assumptions in constant 2020 USD."""
from dataclasses import dataclass, field, fields, MISSING
from math import isfinite

GASSNER='https://doi.org/10.1039/C0EE00629G'
MOGHADDAM='https://doi.org/10.1039/D0SE01635G'
MASUDA='https://doi.org/10.1039/D3RA05367A'
PNNL='https://www.osti.gov/servlets/purl/2439694'
THERMOPACK='https://thermotools.github.io/thermopack/vcurrent/cpa_methods.html'
BIOHYDROGEN='https://github.com/wenjung2/hydrogen/tree/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c'
CEPCI_2020=596.2
CEPCI_2017=567.5
R=8.314462618

# Gassner Table 3: 400 C, 300 bar, 20% feed solids, 480 C salt separator;
# Section 6.1: WHSV=2 kg DAF/(kg catalyst h), catalyst bulk density=260 kg/m3.
# Masuda Sections 2.4/2.5 and Tables 11-13: 650 C, 26 MPa, 5% glucose,
# 30 bar/25 C separator, 99.99 vol% H2; L/u=5.32/0.21=25.33 s at inlet.
# Mixed-waste hydrogen concentration scenario: 20 wt% total solids. The
# 5 wt% glucose reference does not validate conversion at this concentration.
# https://doi.org/10.1039/C0EE00629G
# https://doi.org/10.1039/D3RA05367A
@dataclass(frozen=True, init=False)
class HTGConfig:
    route: str='methane'
    temperature_k: float | None=None
    pressure_pa: float | None=None
    slurry_solids: float | None=None
    residence_time_h: float | None=None
    salt_temperature_k: float=753.15
    salt_capture: float=.95
    brine_water_per_kg_ash: float=4.
    organic_brine_loss: float | None=None
    catalyst_whsv: float=2.
    catalyst_bulk_density: float=260.
    catalyst_lifetime_h: float=7920.
    catalyst_ru_fraction: float=.02
    catalyst_price_usd_kg: float=0.
    sulfur_guard_capacity_kg_S_kg: float=.1
    sulfur_guard_price_usd_kg: float=0.
    sulfur_guard_removal: float=.99
    recovery: float | None=None
    product_purity: float | None=None
    separation_pressure_pa: float | None=None
    product_pressure_pa: float | None=None
    separation_temperature_k: float=298.15
    scrubber_co2_fraction: float=.02
    methane_co2_removal: str='membrane'
    nitrogen_rejection_recovery: float=.90
    rng_credit_case: str='PNNL_D3_LCFS_conditional'
    rng_eligible_fraction: float=1.
    rng_retained_share: float=1.
    minimum_approach_k: float=16.
    heat_transfer_kw_m2_k: float=.580
    working_volume_fraction: float=.8
    max_vessel_m3: float=10.
    land_acres: float=3.
    cost_year: int=2020
    gasification_conversion: float | None=None
    component_conversion: dict=field(default_factory=dict)
    relative_reactivity: dict=field(default_factory=lambda:dict(
        Lipids=.7,Proteins=.6,Carbohydrates=1.,Cellulose=.7,Hemicellulose=.8,Lignin=.25))
    fixed_species_kmol_h: dict=field(default_factory=dict)
    calibration_source: str=''
    legacy_ignored: dict=field(default_factory=dict)
    ultimate_daf: dict=field(default_factory=dict)
    cost_overrides: dict=field(default_factory=dict)

    def __init__(self,**kwargs):
        # Removed allocation and drying controls are retained only as an audit
        # of comparison configurations. None constrains the equilibrium gas slate.
        obsolete={'methanation_completion','co_carbon_fraction','dryer_moisture',
            'cake_moisture','product_moisture','solids_capture','impurity_recovery',
            'conversion_basis','oil_latent_reference','oil_retention','char_retention','aqueous_retention'}
        aliases={'gas_recovery':'recovery','conversion_source':'calibration_source'}
        ignored=dict(kwargs.pop('legacy_ignored',{}))
        for key in tuple(kwargs):
            if key in obsolete:ignored[key]=kwargs.pop(key)
            elif key in aliases:kwargs[aliases[key]]=kwargs.pop(key)
        for f in fields(type(self)):
            value=kwargs.pop(f.name,MISSING)
            if value is MISSING:value=f.default if f.default is not MISSING else f.default_factory()
            object.__setattr__(self,f.name,value)
        if kwargs:raise TypeError('Unknown HTG settings: '+', '.join(kwargs))
        object.__setattr__(self,'legacy_ignored',ignored)
        if self.route not in ('methane','hydrogen'):raise ValueError('route must be methane or hydrogen')
        if self.methane_co2_removal not in ('membrane','water'):raise ValueError('methane_co2_removal must be membrane or water')
        if self.rng_credit_case not in ('uncredited','PNNL_D3_LCFS_conditional','PNNL_D5_LCFS_conditional'):
            raise ValueError('Unknown RNG policy-price case')
        for key in ('rng_eligible_fraction','rng_retained_share'):
            if not isfinite(getattr(self,key)) or not 0<=getattr(self,key)<=1:raise ValueError('Invalid RNG allocation: '+key)
        defaults=(dict(temperature_k=673.15,pressure_pa=30e6,slurry_solids=.20,
            residence_time_h=.05,organic_brine_loss=.10,recovery=.98,product_purity=.96,
            separation_pressure_pa=7e6,product_pressure_pa=7e6) if self.route=='methane' else
            dict(temperature_k=923.15,pressure_pa=26e6,slurry_solids=.20,
            residence_time_h=5.32/.21/3600,organic_brine_loss=0.,recovery=.90,
            product_purity=.9999,separation_pressure_pa=3e6,product_pressure_pa=3e6))
        for key,value in defaults.items():
            if getattr(self,key) is None:object.__setattr__(self,key,value)
        if self.temperature_k<=647.096 or self.pressure_pa<=22.064e6:raise ValueError('HTG requires supercritical reactor conditions')
        if self.cost_year!=2020:raise ValueError('Cost and financial basis is fixed at 2020 USD')
        for key in ('slurry_solids','salt_capture','organic_brine_loss','recovery','product_purity','working_volume_fraction','sulfur_guard_removal','scrubber_co2_fraction','nitrogen_rejection_recovery'):
            if not 0<getattr(self,key)<=1 and not (key=='organic_brine_loss' and getattr(self,key)==0):raise ValueError('Invalid fraction: '+key)
        for key in ('residence_time_h','catalyst_whsv','catalyst_bulk_density','catalyst_lifetime_h','max_vessel_m3','minimum_approach_k','heat_transfer_kw_m2_k'):
            if not isfinite(getattr(self,key)) or getattr(self,key)<=0:raise ValueError('Invalid positive setting: '+key)
        if self.gasification_conversion is not None and not 0<=self.gasification_conversion<=1:raise ValueError('Invalid conversion fraction')
        if self.cost_overrides:raise ValueError('Use equipment-specific cost algorithms; legacy bundled cost_overrides are unsupported')
        if self.ultimate_daf:raise ValueError('HTG elements must come from chemical components, not an ultimate-analysis overwrite')


def source_assumptions():
    """Return source, locator, value and scope for each adopted design basis."""
    return [
        dict(item='Methane reactor and feed',source=GASSNER,locator='Table 3; Sections 4.4, 6.1',value='400 C; 300 bar; 20 wt% TS; WHSV 2; catalyst 260 kg/m3',scope='Whole-biomass process design, not mixed-waste calibration'),
        dict(item='Salt protection',source=GASSNER,locator='Sections 4.3/4.4; Table 3',value='480 C; 10% organic loss in brine; 2 wt% Ru',scope='Salt recovery, brine water and guard capacity remain engineering scenarios'),
        dict(item='Hydrogen reactor',source=MASUDA,locator='Section 2.4; Table 11',value='650 C; 26 MPa; 5 wt% glucose; 0.99 conversion; L/u=25.33 s',scope='Glucose calibration anchor only; relative biochemical reactivities are scenarios'),
        dict(item='Hydrogen slurry concentration',source=MASUDA,locator='Section 2.4; concentration scope',value='20 wt% total solids scenario; reference glucose concentration=5 wt%',scope='Mixed-waste concentration scenario; conversion dependence on concentration is not experimentally validated'),
        dict(item='Hydrogen purification',source=MASUDA,locator='Section 2.5; Tables 12/13',value='25 C; 30 bar flash; 99.99 vol% H2; 300 s switch; u=0.18 m/s',scope='Purity/recovery specification; not a dynamic multicomponent PSA validation'),
        dict(item='Methane polishing',source='https://doi.org/10.1016/j.biombioe.2009.08.004',locator='Table 3; Sections 3.1.7 and 3.3.2',value='Polysulfone: CO2 5.6 Barrer; CO2/CH4=22.4; H2/CH4=56; thickness 1000 angstrom; modules 108 USD/m2; elements 54 USD/m2 every 3 years',scope='Differential crossflow approximation; finite permeate pressure; 1993 quote-year proxy and BM=1.8 installation scenario; 2 mol% scrubber CO2 target is a design scenario'),
        dict(item='Constrained equilibrium',source=MOGHADDAM,locator='Equations 1-5; Table 4',value='FV waste: 560 C/240 bar; CGE 0.833; CH4 8.1 and H2 8.3 mol/kg dry',scope='Separate calibration benchmark; not imposed on the mixed baseline'),
        dict(item='High-pressure properties',source=THERMOPACK,locator='CPA-SRK; fugacity, residual enthalpy and TP flash',value='ThermoPack 2.2.3',scope='Association for water/CO2/NH3; cubic nonassociating gases; hydrothermal mixture validation remains open'),
        dict(item='CHG cost benchmarks',source=PNNL,locator='Section 2.4; Tables 8/9; Appendix B A200',value='2017 USD; H240 136 m2/1.790691M purchase/3.939520M installed; R240 2.349670M/4.699341M',scope='HTL aqueous CHG equipment only; no HTL reactor, oil or yield assumptions'),
        dict(item='Repository audit',source=BIOHYDROGEN,locator='biorefinery/_units.py: EquilibriumGasifier, GibbsGasifier, PSASeparator',value='57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c',scope='Organization and separation patterns; no drying, ideal-Gibbs or empirical fallback copied'),
    ]
