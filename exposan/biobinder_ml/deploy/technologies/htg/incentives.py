# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Mutually exclusive H2 tax-credit cases and native calendar-year receipts."""
from dataclasses import dataclass,asdict
from math import isfinite
from .markets import _incentive_helpers

IRS_RATES='https://www.irs.gov/irb/2026-29_irb'
IRS_MANURE='https://www.irs.gov/pub/irs-drop/n-26-53.pdf'
GREET='https://www.energy.gov/documents/45zcf-greet-rev-september-2026-amended-user-manual'


@dataclass(frozen=True)
class HydrogenCreditConfig:
    """Explicit conditional CI/monetization assumptions, separate from HTGConfig."""
    operating_start_year: int=2026
    hydrogen_ci_45v: float=0.
    manure_ci_45z: float=-100.
    nonmanure_ci_45z: float=0.
    administrative_eligible: bool=True
    transportation_sale: bool=True
    unused_credit_realization: float=1.
    manure_allocation_basis: str='primary_wet_mass'
    def __post_init__(self):
        if type(self.operating_start_year) is not int:
            raise ValueError('integer operating_start_year required')
        for x in (self.hydrogen_ci_45v,self.manure_ci_45z,self.nonmanure_ci_45z):
            if not isfinite(x):raise ValueError('finite conditional CI required')
        if not 0<=self.unused_credit_realization<=1:
            raise ValueError('credit realization must be in [0,1]')
        if self.manure_allocation_basis not in ('primary_wet_mass','primary_dry_mass'):
            raise ValueError('explicit primary feedstock mass basis required')


def credit_rates_2020():
    """Convert the 2026 published policy-rate scenario to constant 2020 USD."""
    import qsdsan as qs
    pce=qs.utils.tea_indices['PCEPI']
    # IRS Notice 2026-41 Section 3.02: four PWA rates=5*(.131,.164,.219,.656)
    # USD2026/kg; Section 3.03: non-SAF=1.09 USD2026/45Z gallon-equivalent.
    # https://www.irs.gov/irb/2026-29_irb
    # Constant-dollar convention: reverse the IRS 2026 indexing factor 1.0929
    # to a 2022 policy-price proxy, then PCEPI2020/2022=104.635/116.043.
    # This declared proxy avoids inventing a full-year 2026 PCEPI observation.
    factor=pce[2020]/pce[2022]/1.0929
    # IRC45Q(b),(h): 17*5=85 USD/t in 2026, 12-year term, industrial threshold
    # 12500 t/y. All three policy rates use the same constant-dollar factor.
    # https://uscode.house.gov/us/usc/t26/s45Q/
    return dict(dollar_factor=factor,rate_45v_2026=[.655,.820,1.095,3.280],
        rate_45v_2020=[x*factor for x in (.655,.820,1.095,3.280)],
        rate_45z_2026=1.09,rate_45z_2020=1.09*factor,
        rate_45q_2026=85.,rate_45q_2020=85.*factor,
        inflation_scenario='2026 indexed rates normalized by IRS factor to 2022, then common PCEPI to 2020; frozen real rates, no future index forecast')


def feedstock_allocation(recipe,config):
    """Return inspectable primary-feed mass allocation, not reaction provenance."""
    from .._common import Feedstock
    rows=[]
    for name,weight in recipe.items():
        f=Feedstock.from_name(name)
        rows.append(dict(feedstock=name,wet_share=weight,total_solids=f.total_solids,
                         dry_mass=weight*f.total_solids))
    dry=sum(r['dry_mass'] for r in rows)
    # 45ZCF-GREET Section 2.6, printed p10: mixed primary feedstocks receive
    # separate emissions rates and mass-balance product allocation. For an
    # unlisted direct mixed-wet-waste HTG pathway, primary-wet-mass allocation
    # is an explicit illustrative extension, not an approved GREET calculation.
    # https://www.energy.gov/documents/45zcf-greet-rev-september-2026-amended-user-manual
    for row in rows:
        row['dry_share']=row['dry_mass']/dry
        row['product_share']=row['wet_share'] if config.manure_allocation_basis=='primary_wet_mass' else row['dry_share']
    if abs(sum(r['product_share'] for r in rows)-1)>1e-8:
        raise ValueError('feedstock allocation must sum to one')
    return rows


def hydrogen_credit_cases(result,recipe,*,config=None,ccs=None):
    """Return the four standalone credit quantities and bounded year schedules."""
    c=config or HydrogenCreditConfig();h=_incentive_helpers();rates=credit_rates_2020()
    product=result.native_streams['hydrogen']
    kg=float(product.imass['H2'])*result.hours
    allocation=feedstock_allocation(recipe,c)
    annual_v=h.section45v_support(kg,c.hydrogen_ci_45v,rates['rate_45v_2020'],eligible=c.administrative_eligible)
    z_rows=[]
    for row in allocation:
        manure=row['feedstock']=='manure'
        ci=c.manure_ci_45z if manure else max(c.nonmanure_ci_45z,0.)
        allocated_kg=kg*row['product_share']
        # Notice2026-53 Sections3.02/4.02: negative CI retained only for manure.
        # -100 is a conditional farm/pathway sensitivity, not a measured CI.
        # https://www.irs.gov/pub/irs-drop/n-26-53.pdf
        # DOE September2026 manual Table1: H2 LHV=51585 Btu/lb; 116090
        # Btu/45Z gallon-equivalent. Per-pound conversion rounded to 5 decimals
        # by the shared section45z_gaseous_support helper; pure H2 mass only.
        # https://www.energy.gov/documents/45zcf-greet-rev-september-2026-amended-user-manual
        cash=h.section45z_gaseous_support(allocated_kg/.45359237,ci,
            rates['rate_45z_2020'],lhv_Btu_per_pound=51585.,
            btu_per_gallon_equivalent=116090.,baseline=50.,negative_rate_allowed=manure,
            eligible=c.administrative_eligible and c.transportation_sale)
        z_rows.append(dict(**row,CI_kg_CO2e_MMBtu=ci,H2_kg_year=allocated_kg,
                           credit_usd_year=cash,emissions_factor=round(max(0.,(50-ci)/50),1)))
    annual_z=sum(r['credit_usd_year'] for r in z_rows)
    tonnes=ccs['stored_tonnes_year'] if ccs else 0.
    annual_q=h.section45q_support(tonnes,rates['rate_45q_2020'],
        eligible=c.administrative_eligible and ccs is not None)
    start=c.operating_start_year
    specs=[('No incentives',0.,0),('45V',annual_v,10),('45Z',annual_z,max(0,2030-start)),('45Q',annual_q,12)]
    cases=[]
    for name,cash,years in specs:
        schedule={year:cash for year in range(start,start+years)} if years else {}
        cases.append(dict(case=name,annual_gross_credit_usd=cash,credit_years=years,
            credit_first_year=start if years else None,credit_last_year=start+years-1 if years else None,
            gross_credit_schedule=schedule,requires_CCS=name=='45Q',rates=rates,
            assumptions=asdict(c),feedstock_credit_allocation=z_rows if name=='45Z' else [],
            H2_kg_year=kg,stored_CO2_tonnes_year=tonnes if name=='45Q' else 0.,
            status='Conditional CI and administrative eligibility; full monetization assumption, exclusive credit cases'))
    return cases


def make_incentivized_tea(base, economics, case):
    """Reuse the native TEA and its tax/incentives hook with a single claim ledger."""
    h=_incentive_helpers()
    class HydrogenIncentivesTEA(h.with_incentives(type(base))):
        """Native HTG cash flows with separately metered H2/CO2 tax credits."""
    e=economics;start=case['assumptions']['operating_start_year']
    tea=HydrogenIncentivesTEA(system=base.system,IRR=e.discount_rate,
        duration=(start,start+e.lifetime),depreciation=e.depreciation,income_tax=e.income_tax,
        operating_days=e.operating_days,lang_factor=None,construction_schedule=e.construction_schedule,
        startup_months=e.startup_months,startup_FOCfrac=e.startup_FOCfrac,
        startup_VOCfrac=e.startup_VOCfrac,startup_salesfrac=e.startup_salesfrac,
        WC_over_FCI=e.working_capital_fraction,finance_interest=e.finance_interest,
        finance_years=e.finance_years,finance_fraction=e.finance_fraction)
    # The native sales startup factor also represents first-year saleable output.
    # Credit receipts use that output factor, not a full production year during startup.
    startup_factor=1-e.startup_months/12*(1-e.startup_salesfrac)
    schedule={int(y):v*(startup_factor if int(y)==start else 1.)
              for y,v in case['gross_credit_schedule'].items()}
    tea.monetized_tax_credit_schedule=schedule
    tea.unused_credit_realization=case['assumptions']['unused_credit_realization']
    return tea,schedule
