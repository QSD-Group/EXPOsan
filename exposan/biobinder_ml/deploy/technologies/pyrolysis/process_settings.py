# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""PNNL process conditions and constant-2020-dollar operating prices."""
from dataclasses import dataclass
from math import isfinite
import ast
from pathlib import Path

REPORT = 'https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf'
CEPCI_2011 = 585.7
CEPCI_2020 = 596.2
LB = .45359237
GAL = .003785411784  # m3/US gallon
SCF = .028316846592  # m3/scf, 60 F and 1 atm
SCF_KMOL = 8.314462618*1000*288.7055556/101325/SCF
MMBTU = 1055055.85262  # kJ/MMBtu
REFERENCE_DRY_KG_H = 2_000_000/24
HYDROCRACKING_H2_REPORT_TARGET = .009  # kg H2/kg dry pyrolysis oil; Appendix C
# EIA 2020 U.S. residual fuel oil, sales for resale, excluding taxes:
# 1.143 USD/US gal; average sulfur grades, used as the residual-heating-oil proxy.
# https://www.eia.gov/dnav/pet/PET_PRI_REFOTH_DCU_NUS_A.htm
# EPA December 2020, Appendix A Table A-1: No. 6 residual oil HHV=0.150 MMBtu/gal.
# https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=P101AWWT.TXT
# Badger et al. (2011), Economic Analysis: 15% residual-heating-oil discount
# for switching/end-use modifications. HHV parity already accounts for dilution.
# https://bioresources.cnr.ncsu.edu/resources/techno-economic-analysis-preliminary-assessment-of-pyrolysis-oil-production-costs-and-material-energy-balance-associated-with-a-transportable-fast-pyrolysis-system/
product_price_dct = {
    'bio_oil': dict(
        fossil_price_USD_gal=1.143, fossil_HHV_MMBtu_gal=.150,
        discount=.15, price_year=2020, target_year=2020,
        source='https://www.eia.gov/dnav/pet/PET_PRI_REFOTH_DCU_NUS_A.htm',
        heat_content_source='https://nepis.epa.gov/Exe/ZyPURL.cgi?Dockey=P101AWWT.TXT',
        discount_source='https://bioresources.cnr.ncsu.edu/resources/techno-economic-analysis-preliminary-assessment-of-pyrolysis-oil-production-costs-and-material-energy-balance-associated-with-a-transportable-fast-pyrolysis-system/',
        benchmark='U.S. residual fuel oil, average sulfur grades, sales for resale, excluding taxes',
    ),
}


def bio_oil_market(saleable_fraction=1.):
    """Return the residual-heating-oil HHV market and its price audit."""
    from .._thermal_basis import ProductMarket
    basis = dict(product_price_dct['bio_oil'])
    # 1 MMBtu=1055.05585262 MJ; no escalation for a 2020 price in 2020 USD.
    # https://www.eia.gov/energyexplained/units-and-calculators/british-thermal-units.php
    price = (basis['fossil_price_USD_gal']/basis['fossil_HHV_MMBtu_gal']
             *(1-basis['discount'])/(MMBTU/1000))
    basis.update(USD_MJ_HHV=price, USD_GJ_HHV=price*1000,
                 USD_MMBtu_HHV=price*MMBTU/1000,
                 MJ_per_MMBtu=MMBTU/1000)
    market = ProductMarket(price=price, unit='USD/MJ-HHV', currency='USD',
        price_year=basis['price_year'], target_year=basis['target_year'],
        source=basis['source'], basis='energy_proxy',
        outlet='Plant-gate boiler fuel at 85% of 2020 residual-heating-oil HHV value; no delivery or incentive premium',
        saleable_fraction=saleable_fraction)
    return market,basis


# Table 14 natural gas mole fractions; sum=1.0000.
NATURAL_GAS = dict(CH4=.94, Ethane=.033, N2=.01, Propane=.01,
                   Butane=.0035, CO2=.003, Pentane=.0004, Hexane=.0001)


@dataclass(frozen=True)
class PyrolysisConfig:
    """PNNL design-point yield model; off-design kinetics are not inferred."""
    scenario: str = 'bio_oil'
    temperature_k: float = 773.15
    pressure_pa: float = 21*6894.757293
    dryer_moisture: float = .10
    quench_recovery: float = .996
    filter_oil_loss_dry: float = .02
    # Table 6: sand/dry biomass=14.5, gas/dry biomass=3 kg/kg.
    sand_ratio: float = 14.5
    fluidizing_gas_ratio: float = 3.
    excess_air: float = .20
    heat_loss_fraction: float = .01
    hydrotreater_hydrogen_dry_oil: float = .058
    hydrotreater_recycle_psa_recovery: float = .90
    # Reformer/burner split scenario. Table 12 supplies the overall natural-
    # gas demand for comparison, not this split. The molecular offgas slate
    # differs from the detailed Appendix A S601/S602 streams.
    upgrading_gas_reformed_fraction: float = .64
    include_hydrocracking: bool = True
    # PNNL-23053 Appendix A S311/S325/S337 and Tables F-6/F-8 route octane
    # (Tb~126 C) to gasoline, methylnonane (~166 C) to diesel, and the PAHs
    # (>330 C) to hydrocracking. 140/325 C are inferred normal-boiling cuts,
    # not the Appendix B equipment design temperatures or printed setpoints.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    gasoline_cut_temperature_c: float = 140.
    diesel_end_temperature_c: float = 325.
    catalyst_lifetime_years: float = 1.
    # Engineering inputs: packed catalyst density=500 kg/m3, CT/boiler dosing
    # 2/1 mg/kg water. Table 14 supplies prices, not these consumption rates.
    catalyst_density_kg_m3: float = 500.
    cooling_chemical_mg_kg: float = 2.
    boiler_chemical_mg_kg: float = 1.
    storage_hours: float = 72.
    land_acres: float = 0.
    cost_year: int = 2020
    ultimate_daf: dict | None = None
    # Measured dry organic oil/char/gas/reaction-water yields on DAF feed may
    # replace the Table 5 targets. Ash remains a separate conserved stream.
    yield_targets_daf: dict | None = None
    calibration_source: str = ''

    def __post_init__(self):
        if self.scenario not in ('bio_oil', 'hydrotreated'):
            raise ValueError('scenario must be bio_oil or hydrotreated')
        if self.cost_year != 2020:
            raise ValueError('This cost basis is fixed at 2020 USD')
        if not (0 < self.gasoline_cut_temperature_c < self.diesel_end_temperature_c < 500):
            raise ValueError('Normal-boiling cut temperatures must satisfy 0 < gasoline < diesel < 500 C')
        if abs(self.temperature_k-773.15) > 1e-6:
            raise ValueError('PNNL calibration is at 500 C; supply an off-design kinetic model before changing temperature')
        for name in ('dryer_moisture', 'quench_recovery', 'filter_oil_loss_dry',
                     'heat_loss_fraction', 'upgrading_gas_reformed_fraction',
                     'hydrotreater_recycle_psa_recovery'):
            value = getattr(self, name)
            if not isfinite(value) or not 0 <= value < 1:
                raise ValueError(f'{name} must be finite in [0, 1)')
        for name in ('pressure_pa', 'sand_ratio', 'fluidizing_gas_ratio',
                     'catalyst_density_kg_m3', 'catalyst_lifetime_years', 'storage_hours'):
            if not isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f'{name} must be finite and positive')
        for name in ('hydrotreater_hydrogen_dry_oil',
                     'excess_air', 'cooling_chemical_mg_kg', 'boiler_chemical_mg_kg', 'land_acres'):
            if not isfinite(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if self.yield_targets_daf:
            if set(self.yield_targets_daf) != {'oil', 'char', 'gas', 'water'}:
                raise ValueError('Yield targets require oil, char, gas and water')
            if any(not isfinite(v) or v < 0 for v in self.yield_targets_daf.values()) or abs(sum(self.yield_targets_daf.values())-1) > 1e-8:
                raise ValueError('DAF yield targets must sum to one')
            if not self.calibration_source.startswith('https://'):
                raise ValueError('Custom calibration requires a source URL')
        if self.ultimate_daf:
            if set(self.ultimate_daf)-set('CHONS') or any(not isfinite(v) or v < 0 for v in self.ultimate_daf.values()) or abs(sum(self.ultimate_daf.values())-1) > 1e-8:
                raise ValueError('ultimate_daf must be CHONS mass fractions summing to one')


def operating_prices():
    """Return Table 14 prices and their original year/unit, escalated by PCEPI."""
    import qsdsan as qs
    import thermosteam as tmo
    index = qs.utils.tea_indices['PCEPI']
    ng_mw = sum(z*tmo.Chemical(name).MW for name,z in NATURAL_GAS.items())
    # Table 14, USD/lb; water is cents/1000 US gal; waste tons are US short tons.
    entries = dict(
        stabilizer_catalyst=(60., 2011, 'USD/lb', 1/LB),
        hydrotreater_catalyst=(15.5, 2007, 'USD/lb', 1/LB),
        hydrocracker_catalyst=(15.5, 2007, 'USD/lb', 1/LB),
        hydrogen_catalysts=(3.6, 2007, 'USD/1000 scf H2', SCF_KMOL/1000/2.01588),
        sulfiding_agent=(.799, 2007, 'USD/lb', 1/LB),
        natural_gas=(5.1, 2011, 'USD/1000 scf', SCF_KMOL/1000/ng_mw),
        process_water=(100.08, 2007, 'cent/1000 US gal', .01/(1000*GAL*1000)),
        cooling_chemicals=(2.27, 2011, 'USD/lb', 1/LB),
        boiler_chemicals=(1.36, 2011, 'USD/lb', 1/LB),
        ash_disposal=(18., 2007, 'USD/short ton', 1/(2000*LB)),
        solids_disposal=(18., 2007, 'USD/short ton', 1/(2000*LB)),
        wastewater_disposal=(2.07, 2007, 'USD/100 ft3', 1/(100*.028316846592)),
    )
    return {k:dict(source=REPORT, locator='Table 14', original_value=v,
        original_year=y, original_unit=u, year_factor=index[2020]/index[y],
        index='QSDsan PCEPI', target_year=2020,
        price_2020=v*factor*index[2020]/index[y],
        unit_2020='USD/m3' if k == 'wastewater_disposal' else 'USD/kg')
        for k,(v,y,u,factor) in entries.items()}


def labor_basis(dry_kg_h):
    """Table 15 roster, both scenarios; sublinear throughput staffing scenario."""
    import qsdsan as qs
    # Table 15 publishes rounded position totals and a 4,055,000 USD/yr total.
    positions = (('Plant manager', 161400, 1), ('Plant engineer', 76800, 1),
        ('Maintenance supervisor', 62600, 1), ('Lab manager', 61500, 1),
        ('Shift supervisor', 52700, 5), ('Lab technician', 43900, 3),
        ('Maintenance technician', 43900, 16), ('Shift operator', 52700, 40),
        ('Yard employee', 30700, 12), ('Clerks and secretaries', 39500, 3))
    factor = qs.utils.tea_indices['PCEPI'][2020]/qs.utils.tea_indices['PCEPI'][2011]
    scale = (dry_kg_h/REFERENCE_DRY_KG_H)**.25
    return dict(positions=positions, reference_salaries_usd_2011=4_055_000.,
        original_year=2011, target_year=2020, year_index='QSDsan PCEPI',
        year_factor=factor, scale_factor=scale, scaling_exponent=.25,
        scaling_status='staffing scenario; Table 15 supplies only the 2000 dry t/day roster',
        annual_salary_usd=4_055_000*factor*scale, source=REPORT, locator='Table 15')


def existing_feed_price(name):
    """Evaluate the existing feed-price assignment without importing ML models."""
    import qsdsan as qs
    path = Path(__file__).resolve().parents[3]/'_process_settings.py'
    tree = ast.parse(path.read_text(encoding='utf-8-sig'))
    keys = {'_ton_to_kg', 'cost_year', 'FOG_year', 'FOG_factor', 'SnowdenSwan_year',
            'SnowdenSwan_factor', 'Green_year', 'Green_factor', 'Badgett_year',
            'Badgett_factor', 'feedprice_dct'}
    nodes = [n for n in tree.body if isinstance(n, ast.Assign)
             and any(isinstance(t, ast.Name) and t.id in keys for t in n.targets)]
    namespace = {'PCE_indices': qs.utils.tea_indices['PCEPI']}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), 'exec'), namespace)
    return float(namespace['feedprice_dct'][name])*1000


def saf_fuel_markets(streams,saleable_fraction=1.):
    """Price molecular blendstocks at SAF's 2020-adjusted USD/US-gallon basis."""
    import qsdsan as qs
    from .._thermal_basis import ProductMarket
    # SAF price_dct: AEO 2023 Table 12, projected 2024 gasoline/diesel
    # 3.32/4.29 USD/US gal in 2022 dollars; PCEPI converts to 2020 dollars.
    # Actual molecular liquid density converts USD/gal to USD/kg.
    # https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py
    # https://www.eia.gov/outlooks/aeo/data/browser/
    index=qs.utils.tea_indices['PCEPI'];factor=index[2020]/index[2022]
    markets={};audit={}
    for name,price in (('gasoline',3.32),('diesel',4.29)):
        stream=streams[name]
        kg_per_gallon=float(stream.F_mass/stream.F_vol)*GAL
        adjusted=price*factor
        markets[name]=ProductMarket(price=adjusted/kg_per_gallon,unit='USD/kg',
            currency='USD',price_year=2020,target_year=2020,
            source='https://github.com/QSD-Group/EXPOsan/blob/main/exposan/saf/_process_settings.py',
            outlet='Plant-gate blendstock at SAF module volumetric price proxy',
            basis='literature_proxy',saleable_fraction=saleable_fraction)
        audit[name]=dict(original_USD_gal=price,original_dollar_year=2022,
            target_dollar_year=2020,PCEPI_factor=factor,USD_gal_2020=adjusted,
            density_kg_m3=float(stream.F_mass/stream.F_vol),kg_per_US_gallon=kg_per_gallon,
            USD_kg_2020=adjusted/kg_per_gallon,volume_reference_temperature_K=float(stream.T))
    return markets,audit
