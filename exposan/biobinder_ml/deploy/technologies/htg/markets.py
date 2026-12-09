# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Fixed plant-gate gas prices and separately identified taxable RNG credits."""
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
from dataclasses import asdict,is_dataclass
import sys
from .._thermal_basis import ProductMarket
from .._gas_markets import METHANE_PRICE_BASIS, MJ_PER_MMBTU, methane_commodity_price
from .._rin_markets import rin_prices_2020

PNNL='https://www.osti.gov/servlets/purl/2439694'
H2A='https://www.energy.gov/cmei/fuels/doe-technical-targets-hydrogen-production-biomass-gasification'
PCE='https://fred.stlouisfed.org/series/PCEPI'
REPOSITORY='https://github.com/wenjung2/hydrogen/blob/57ae9f63d5dfe1cb7b07fa1cbc8e8da5cffc9d1c/biorefinery/_tea.py'

# DOE/NREL H2A biomass gasification table: 2011-status plant-gate benchmark
# 2.20 USD/kg H2 in 2007 dollars (footnotes a/b/c), not the future target.
# https://www.energy.gov/cmei/fuels/doe-technical-targets-hydrogen-production-biomass-gasification
HYDROGEN_PRICE_BASIS=dict(value=2.20,unit='USD/kg H2',price_year=2007,
    source=H2A,locator='Technical Targets table, 2011 Status; footnotes a/b/c',
    basis='Fixed literature benchmark sales proxy; not an observed offtake contract')

# PNNL-36528 Section 3.1.3/Table 16: citygate commodity 4.01 USD/MMBtu
# (2017); LCFS 85.8 USD/t CO2e (2018), already net of 20% trading discount.
# D3/D5 use the shared dated market quotes and one explicit trading discount.
# https://www.osti.gov/servlets/purl/2439694
RNG_CREDIT_BASIS=dict(LCFS=85.8,price_year=2018,
    benchmark_ci_g_mj=94.7,source=PNNL,
    locator='Sections 1.2, 3.1.3/3.1.4; Table 16',
    qualification='Conditional market-priced RIN and historical PNNL LCFS scenarios; pathway, transport use, ownership and regulatory CI are assumed, not verified')


def adjusted_prices():
    import qsdsan as qs
    p=qs.utils.tea_indices['PCEPI']
    rins,rin_audit=rin_prices_2020()
    return dict(hydrogen_usd_kg_H2=2.20*p[2020]/p[2007],
        methane_usd_mmbtu=methane_commodity_price()*MJ_PER_MMBTU,
        D3_usd_RIN=rins['D3'],
        D5_usd_RIN=rins['D5'],
        RIN_price_audit=rin_audit,
        LCFS_usd_tonne=85.8*p[2020]/p[2018],
        PCEPI={str(y):p[y] for y in (2007,2017,2018,2020)})


def route_market(route,product,saleable_fraction=1.):
    """Return a commodity-only market; policy credits never enter stream.price."""
    prices=adjusted_prices()
    if route=='hydrogen':
        purity=float(product.imass['H2']/product.F_mass) if product.F_mass else 0.
        return ProductMarket(price=prices['hydrogen_usd_kg_H2']*purity,unit='USD/kg',
            currency='USD',price_year=2020,target_year=2020,source=H2A,
            outlet='Fixed DOE/NREL H2A plant-gate benchmark in 2020 USD; price per kg H2 times actual product mass purity; policy tax credits excluded',
            basis='literature_proxy',saleable_fraction=saleable_fraction)
    return ProductMarket(price=prices['methane_usd_mmbtu']/MJ_PER_MMBTU,unit='USD/MJ-HHV',
        currency='USD',price_year=2020,target_year=2020,source=PNNL,
        outlet='PNNL Table 16 citygate natural-gas commodity proxy, converted from 2017 to 2020 USD; simulated cleanup and compression cost separately',
        basis='literature_proxy',saleable_fraction=saleable_fraction)


def resolve_market(route,product,markets,saleable_fraction):
    """Migrate only the recognizable common Henry Hub gas proxy."""
    supplied=None if markets is None else markets.get(route)
    replaced=False
    if supplied is not None:
        values=asdict(supplied) if is_dataclass(supplied) else supplied
        replaced=(values.get('unit')=='USD/MJ-HHV' and
            'rngwhhda' in values.get('source','') and
            abs(values.get('price',0.)-2.03/MJ_PER_MMBTU)<1e-12)
    if markets is None or replaced:return route_market(route,product,saleable_fraction),replaced
    return supplied,False


def _incentive_helpers():
    """Import the deployment's existing incentive module without package side effects."""
    name='_htg_deployment_incentives'
    if name not in sys.modules:
        path=Path(__file__).resolve().parents[2]/'_incentives.py'
        spec=spec_from_file_location(name,path);module=module_from_spec(spec)
        sys.modules[name]=module;spec.loader.exec_module(module)
    return sys.modules[name]


def methane_credit_cases(product,hours,config,*,saleable_fraction=1.):
    """Compute conditional RIN/LCFS revenue from exported methane LHV."""
    helpers=_incentive_helpers();prices=adjusted_prices()
    ch4=product.chemicals['CH4']
    # Only CH4 energy is credited. Hydrogen traces and gas burned internally
    # are excluded. RIN equivalence uses 77000 Btu LHV/RIN in rng_rin_support.
    # https://www.ecfr.gov/current/title-40/section-80.1415
    lhv_mj_kg=float(ch4.LHV/ch4.MW/1000)
    energy=float(product.imass['CH4'])*hours*lhv_mj_kg*saleable_fraction
    cases={}
    for name,code,reduction in [('uncredited',None,0.),
            ('PNNL_D3_LCFS_conditional','D3',.60),
            ('PNNL_D5_LCFS_conditional','D5',.50)]:
        eligible=code is not None
        rin=helpers.rng_rin_support(energy,prices[code+'_usd_RIN'] if code else 0.,
            eligible_fraction=config.rng_eligible_fraction,eligible=eligible,
            retained_share=config.rng_retained_share,realization=1.)
        # PNNL's 94.7 g/MJ petroleum comparison and 60/50% reductions are
        # historical illustrative cases, not a current CARB-approved CNG CI.
        # https://www.osti.gov/servlets/purl/2439694 Sections 1.2, 3.1.3/3.1.4
        benchmark=RNG_CREDIT_BASIS['benchmark_ci_g_mj']
        pathway=benchmark*(1-reduction)
        lcfs=helpers.clean_fuel_support(energy*config.rng_eligible_fraction,
            benchmark,pathway,prices['LCFS_usd_tonne'],eligible=eligible,
            retained_share=config.rng_retained_share,realization=1.)
        cases[name]=dict(case=name,RIN_usd_year=rin,LCFS_usd_year=lcfs,
            total_policy_revenue_usd_year=rin+lcfs,CH4_LHV_MJ_year=energy,
            CH4_LHV_MJ_kg=lhv_mj_kg,D_code=code,
            RIN_rate_usd_RIN=prices.get((code or 'D3')+'_usd_RIN',0.) if code else 0.,
            RIN_price_basis=prices['RIN_price_audit'],
            LCFS_rate_usd_tonne=prices['LCFS_usd_tonne'],
            benchmark_ci_g_mj=benchmark,pathway_ci_g_mj=pathway,
            eligible_fraction=config.rng_eligible_fraction,retained_share=config.rng_retained_share,
            qualification=RNG_CREDIT_BASIS['qualification'],
            accounting='Taxable tradable-credit receipts net of trading discount, before income tax; not a tax-credit incentive array',
            current_pathway_eligibility_verified=False,
            price_year=2020,annual_price_basis='Constant 2020 USD scenario over the common project life')
    return cases


def price_sources():
    """Source-to-assumption rows for normalized commodity and policy prices."""
    return [
        dict(item='Hydrogen commodity sales',source=H2A,locator=HYDROGEN_PRICE_BASIS['locator'],
            value='2.20 USD/kg H2 in 2007 dollars; PCEPI to 2020; multiply by actual H2 mass',
            scope='Fixed benchmark proxy; no MSP solving and no policy value embedded'),
        dict(item='Hydrogen TEA accounting',source=REPOSITORY,locator='Product-stream sales and separate incentive accounting',
            value='Sales priced per kg product; policy credits separate',
            scope='Accounting pattern only; the repository hydrogen-credit label/rate is not automatically adopted'),
        dict(item='Methane commodity and LCFS cases',source=PNNL,locator='Sections 1.2, 3.1.3/3.1.4; Table 16',
            value='4.01 USD/MMBtu (2017); LCFS=85.8 USD/t (2018)',
            scope='PCEPI to 2020; credits conditional; no second 20% trading discount'),
        dict(item='D3/D5 RIN prices',source=adjusted_prices()['RIN_price_audit']['source'],
            locator='Page 3, 4 December 2026 current-vintage bid/ask midpoints',
            value='D3=2.1725 and D5=1.7525 USD2026/RIN; PCEPI2020/October2026=104.635/132.703; net of 20% trading discount',
            scope='Shared market-price scenario for liquid/RNG credits; credit eligibility unchanged'),
        dict(item='Policy calculations',source='https://www.ecfr.gov/current/title-40/section-80.1415',
            locator='Deployment rng_rin_support and clean_fuel_support',
            value='77000 Btu LHV/RIN; eligible CH4 LHV only; LCFS delta-CI/EER=1 scenario',
            scope='D3 and D5 are alternate cases; no automatic mixed-feed classification'),
        dict(item='Price-year normalization',source=PCE,locator='Common QSDsan PCEPI annual index',
            value='PCEPI: 2007=86.607; 2017=100; 2018=102.047; 2020=104.635',
            scope='Sales and policy prices use the common price deflator; credit rates are historical scenarios, not current quotations')]

