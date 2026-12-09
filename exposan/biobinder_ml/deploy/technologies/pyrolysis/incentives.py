# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Separate taxable D3 gasoline and D7 diesel RIN sales on sold liquid fuels."""
from math import floor
from exposan.biobinder_ml.deploy._incentives import rin_support
from .._rin_markets import RIN_PRICE_BASIS, rin_prices_2020
from .process_settings import GAL


# 40 CFR 80.1426 Table 1: Row M gasoline=D3; Row L cellulosic diesel=D7.
# Both require qualifying feedstocks and biomass-derived process energy, with
# natural gas only for upgrading H2 and <=0.5 Btu NG per Btu finished fuel.
# Manure/sludge pyrolysis eligibility is an explicit approval scenario;
# neither wet-feed mass shares nor radiocarbon alone establish cellulosic yield.
# https://www.epa.gov/renewable-fuel-standard/approved-pathways-renewable-fuel
# https://www.ecfr.gov/current/title-40/section-80.1426


def liquid_rin_revenues(streams, hours, config, product_markets):
    """Return annual taxable credit sales and an auditable product ledger.

    Pathway approval and final-fuel cellulosic eligibility are scenario
    assumptions. Eligible fraction applies to marketed output, not wet feed.
    All revenues are constant 2020 USD and never enter commodity stream prices.
    """
    active = config.scenario == 'hydrotreated' and config.rin_credit_case == 'D3_D7'
    policy = dict(enabled=active, case=config.rin_credit_case if active else 'uncredited',
        EPA_pathway_approval_assumed=active, cellulosic_product_eligibility_assumed=active,
        eligible_fraction=config.rin_eligible_fraction,
        retained_share=config.rin_retained_share, price_year=2020,
        price_basis=dict(RIN_PRICE_BASIS), products={}, annual_revenues={},
        total_RIN_revenue_usd_year=0.,
        regulatory_pathways=dict(gasoline=dict(row='M', D_code='D3'),
                                 diesel=dict(row='L', D_code='D7')),
        preapproved_pathway_compliance_verified=False,
        process_energy_requirement='Biomass-derived lignin/char/coke/syngas supplies all thermal and electrical process energy; NG only for upgrading hydrogen',
        cellulosic_allocation_basis='Explicit eligible-final-fuel fraction; not inferred from food/manure/sludge wet mass or carbon-14 renewable content',
        accounting='Taxable RIN sales in BioSTEAM TEA sales; excluded from commodity stream prices and tax-credit incentive arrays',
        annual_price_basis='Constant 2020 USD policy-price scenario over operating life; no statutory RFS sunset assumed')
    if not active:
        return policy
    prices, policy['price_basis'] = rin_prices_2020()
    fuel_lhv = sum(float(streams[name].LHV) for name in ('gasoline', 'diesel'))
    gas = streams['natural_gas']
    ratio = float(gas.LHV)/fuel_lhv if fuel_lhv > 0 else None
    policy['natural_gas_cap_check'] = dict(
        total_natural_gas_kg_h=float(gas.F_mass),
        methane_in_natural_gas_kg_h=float(gas.imass['CH4']),
        NG_LHV_kJ_h=float(gas.LHV), finished_fuel_LHV_kJ_h=fuel_lhv,
        NG_to_finished_fuel_energy_ratio=ratio, limit=.5,
        within_LHV_screen=ratio is not None and ratio <= .5,
        basis='LHV screening of complete purchased NG and finished fuel production; does not verify other pathway conditions')
    for name, code in (('gasoline', 'D3'), ('diesel', 'D7')):
        product = streams[name]
        # 40 CFR 80.1426(f)(8): standard liquid gallons at 60 F.
        # https://www.ecfr.gov/current/title-40/section-80.1426
        standard = product.copy(None)
        standard.phase = 'l'
        standard.T = 288.7055556
        standard.P = 101325.
        gallons_h = float(standard.F_vol)/GAL
        total_kg = float(product.F_mass)*hours
        sold_fraction = (product_markets[name]['marketed_kg_year']/total_kg
                         if total_kg else 0.)
        lhv_btu_gal = float(product.LHV)/1.05505585262/gallons_h if gallons_h else 0.
        # 40 CFR 80.1415(b)(4): non-ester diesel >=123500 Btu LHV/gal => 1.7.
        # Section 80.1415(c): EqV=(R/0.972)*(EC/77000), nearest tenth;
        # R=1 is the fully renewable final-fuel scenario. LHV-derived values
        # are assumed approved equivalence values, not a laboratory certificate.
        # https://www.ecfr.gov/current/title-40/section-80.1415
        equivalence = (1.7 if name == 'diesel' and lhv_btu_gal >= 123500.
                       else floor(lhv_btu_gal/(.972*77000.)*10+.5)/10)
        overrides = config.rin_equivalence_values or {}
        equivalence = overrides.get(name, equivalence)
        # Price overrides are net 2020 USD/RIN; no second trading discount.
        rate = (config.rin_prices_2020 or {}).get(code, prices[code])
        eligible_gallons = gallons_h*hours*sold_fraction*config.rin_eligible_fraction
        revenue = rin_support(eligible_gallons, rate, equivalence, eligible=True,
                              retained_share=config.rin_retained_share)
        policy['products'][name] = dict(D_code=code,
            marketed_US_gallons_year=gallons_h*hours*sold_fraction,
            eligible_US_gallons_year=eligible_gallons,
            volume_reference_temperature_K=standard.T,
            LHV_Btu_per_US_gallon=lhv_btu_gal, renewable_content_energy_fraction=1.,
            equivalence_value=equivalence,
            equivalence_basis=('Explicit approved-equivalence scenario override' if name in overrides
                               else 'LHV-derived approved-equivalence scenario'),
            RINs_generated_year=eligible_gallons*equivalence,
            RINs_retained_year=eligible_gallons*equivalence*config.rin_retained_share,
            price_usd_RIN_2020=rate,
            price_override=code in (config.rin_prices_2020 or {}),
            revenue_usd_year=revenue)
        policy['annual_revenues'][f'RIN_{code}_{name}'] = revenue
    policy['total_RIN_revenue_usd_year'] = sum(policy['annual_revenues'].values())
    return policy
