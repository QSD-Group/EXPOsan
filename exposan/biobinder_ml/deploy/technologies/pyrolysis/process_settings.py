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
HYDROGEN_CATALYST_REPORT = 'https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-19009.pdf'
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
    flue_gas_desulfurization: bool = True
    scrubber_options: dict | None = None
    rin_credit_case: str = 'D3_D7'
    rin_eligible_fraction: float = 1.
    rin_retained_share: float = 1.
    rin_prices_2020: dict | None = None
    rin_equivalence_values: dict | None = None

    def __post_init__(self):
        if self.scenario not in ('bio_oil', 'hydrotreated'):
            raise ValueError('scenario must be bio_oil or hydrotreated')
        if self.rin_credit_case not in ('uncredited', 'D3_D7'):
            raise ValueError('rin_credit_case must be uncredited or D3_D7')
        for name in ('rin_eligible_fraction', 'rin_retained_share'):
            value = getattr(self, name)
            if not isfinite(value) or not 0 <= value <= 1:
                raise ValueError(f'{name} must be finite in [0, 1]')
        for name, allowed in (('rin_prices_2020', {'D3', 'D7'}),
                              ('rin_equivalence_values', {'gasoline', 'diesel'})):
            values = getattr(self, name)
            if values is not None and (set(values)-allowed or any(
                    not isfinite(v) or v < 0 for v in values.values())):
                raise ValueError(f'{name} requires finite nonnegative values for {sorted(allowed)}')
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
    """Return PNNL operating prices and their original year/unit, escalated by PCEPI."""
    import qsdsan as qs
    import thermosteam as tmo
    index = qs.utils.tea_indices['PCEPI']
    ng_mw = sum(z*tmo.Chemical(name).MW for name,z in NATURAL_GAS.items())
    # Table 14, USD/lb; water is cents/1000 US gal; waste tons are US short tons.
    entries = dict(
        stabilizer_catalyst=(60., 2011, 'USD/lb', 1/LB),
        hydrotreater_catalyst=(15.5, 2007, 'USD/lb', 1/LB),
        hydrocracker_catalyst=(15.5, 2007, 'USD/lb', 1/LB),
        # PNNL-19009 Table 2-3: 0.044 USD/1000 scf H2, escalated to 2008 USD.
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-19009.pdf
        hydrogen_catalysts=(.044, 2008, 'USD/1000 scf H2', SCF_KMOL/1000/2.01588),
        sulfiding_agent=(.799, 2007, 'USD/lb', 1/LB),
        natural_gas=(5.1, 2011, 'USD/1000 scf', SCF_KMOL/1000/ng_mw),
        process_water=(100.08, 2007, 'cent/1000 US gal', .01/(1000*GAL*1000)),
        cooling_chemicals=(2.27, 2011, 'USD/lb', 1/LB),
        boiler_chemicals=(1.36, 2011, 'USD/lb', 1/LB),
        ash_disposal=(18., 2007, 'USD/short ton', 1/(2000*LB)),
        solids_disposal=(18., 2007, 'USD/short ton', 1/(2000*LB)),
        wastewater_disposal=(2.07, 2007, 'USD/100 ft3', 1/(100*.028316846592)),
        # USGS MCS2024 Lime: 2020 quicklime at-plant value=$131.4/metric tonne.
        # https://pubs.usgs.gov/periodicals/mcs2024/mcs2024-lime.pdf
        scrubber_lime=(131.4, 2020, 'USD/metric tonne', .001),
    )
    return {k:dict(source=('https://pubs.usgs.gov/periodicals/mcs2024/mcs2024-lime.pdf' if k == 'scrubber_lime' else HYDROGEN_CATALYST_REPORT if k == 'hydrogen_catalysts' else REPORT),
        locator=('Salient Statistics, 2020 quicklime' if k == 'scrubber_lime' else 'Table 2-3' if k == 'hydrogen_catalysts' else 'Table 14'), original_value=v,
        original_year=y, original_unit=u, year_factor=index[2020]/index[y],
        index='QSDsan PCEPI', target_year=2020,
        price_2020=v*factor*index[2020]/index[y],
        unit_2020='USD/m3' if k == 'wastewater_disposal' else 'USD/kg')
        for k,(v,y,u,factor) in entries.items()}


def labor_basis(dry_kg_h, *, scenario, annual_fuel_gallons=None):
    """Return scenario-specific staffing, payroll and overhead in 2020 USD.

    The raw-oil route uses a fixed 110-dry-short-ton/day HTL roster proxy.
    The integrated route scales positions with annual gasoline/diesel volume.
    Position counts cover all shifts and may be fractional under NREL scaling.
    """
    if not isfinite(dry_kg_h) or dry_kg_h <= 0:
        raise ValueError('dry_kg_h must be finite and positive')
    dry_short_tpd = dry_kg_h*24/(2000*LB)
    if scenario == 'bio_oil':
        # PNNL-37046 Table 10, p. 39: 110 dry short tons/day; salaries in
        # 2020 USD/year; benefits and general overhead=90% of salaries.
        # Published extended costs retain the table's dollar rounding.
        # https://www.osti.gov/servlets/purl/2481290
        positions = (('Plant manager', 178304, 1), ('Plant engineer', 84907, 1),
            ('Maintenance supervisor', 69138, 1), ('Lab manager', 67925, 1),
            ('Shift supervisor', 58222, 3), ('Lab technician', 48518, 1),
            ('Maintenance technician', 48518, 1), ('Shift operator', 58222, 4),
            ('Yard employee', 33963, 1), ('Clerks and secretaries', 43666, 1))
        extended_costs = (178304, 84907, 69138, 67925, 174665, 48518,
                          48518, 232887, 33963, 43666)
        rows = [dict(position=name, reference_positions=count, positions=count,
                     annual_salary_usd=salary, scaling_exponent=0.,
                     annual_cost_usd=cost)
                for (name, salary, count), cost in zip(positions, extended_costs)]
        salary = float(sum(extended_costs))
        burden = .90
        basis = dict(positions=positions, staffing=rows,
            reference_salaries_usd=salary, original_year=2020, target_year=2020,
            year_index='Already 2020 USD', year_factor=1.,
            reference_dry_short_tpd=110., actual_dry_short_tpd=dry_short_tpd,
            scale_factor=1., scaling_exponent=0.,
            scaling_status='Fixed 110-dry-short-ton/day HTL roster proxy; no off-design staffing scaling',
            source='https://www.osti.gov/servlets/purl/2481290',
            locator='Table 10, printed page 39')
    elif scenario == 'hydrotreated':
        if (annual_fuel_gallons is None or not isfinite(annual_fuel_gallons)
                or annual_fuel_gallons < 0):
            raise ValueError('annual_fuel_gallons must be finite and nonnegative for hydrotreating')
        import qsdsan as qs
        # NREL/TP-6A20-62548 Figure 5 and section 6.5.7.1, pp. 19-20:
        # Iowa-default salaries (2011 USD/year), 60.6 million US gal/year,
        # exponent=0.225 for the four listed operating/technical roles;
        # other positions remain fixed. Employer labor overhead=28%.
        # https://docs.nlr.gov/docs/fy15osti/62548.pdf
        positions = (('Plant manager', 156983, 1), ('Plant engineer', 74698, 1),
            ('Maintenance supervisor', 60887, 1), ('Lab manager', 59817, 1),
            ('Shift supervisor', 51258, 5), ('Lab technician', 42698, 3),
            ('Maintenance technician', 42698, 16), ('Shift operator', 51258, 40),
            ('Yard employee', 29860, 12), ('Clerks and secretaries', 38419, 3))
        scaled_roles = {'Lab technician', 'Maintenance technician',
                        'Shift operator', 'Yard employee'}
        factor = qs.utils.tea_indices['PCEPI'][2020]/qs.utils.tea_indices['PCEPI'][2011]
        ratio = annual_fuel_gallons/60_600_000.
        rows = []
        for name, salary_2011, count in positions:
            exponent = .225 if name in scaled_roles else 0.
            staff = count*ratio**exponent
            annual_salary = salary_2011*factor
            rows.append(dict(position=name, reference_positions=count,
                positions=staff, annual_salary_usd=annual_salary,
                scaling_exponent=exponent, annual_cost_usd=annual_salary*staff))
        salary = sum(row['annual_cost_usd'] for row in rows)
        burden = .28
        basis = dict(positions=positions, staffing=rows,
            reference_salaries_usd=sum(wage*count for _, wage, count in positions),
            original_year=2011, target_year=2020, year_index='QSDsan PCEPI',
            year_factor=factor, location_basis='Iowa default salaries',
            location_factor=1., actual_dry_short_tpd=dry_short_tpd,
            annual_fuel_US_gallons=annual_fuel_gallons,
            reference_fuel_US_gallons_year=60_600_000., scale_factor=ratio,
            scaling_exponent=None,
            scaling_status='Position-specific annual fuel-volume scaling; fixed supervisory and management positions',
            source='https://docs.nlr.gov/docs/fy15osti/62548.pdf',
            locator='Figure 5 and section 6.5.7.1, printed pages 19-20')
    else:
        raise ValueError('scenario must be bio_oil or hydrotreated')
    basis.update(annual_salary_usd=salary, labor_burden=burden,
        annual_labor_overhead_usd=salary*burden,
        annual_labor_cost_usd=salary*(1+burden),
        total_positions=sum(row['positions'] for row in rows))
    return basis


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
