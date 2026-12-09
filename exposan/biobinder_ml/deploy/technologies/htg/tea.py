# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Common BioSTEAM TEA policy after explicit physical verification."""
from .._thermal_system import ThermalResult
from dataclasses import replace
import numpy as np
from scipy.optimize import brentq
from .markets import MJ_PER_MMBTU


def cashflow_irr(tea):
    """Return a bracketed equity cash-flow IRR, or an explicit unavailable status."""
    flows=np.asarray(tea.cashflow_array,dtype=float)
    periods=np.asarray(tea._get_duration_array(),dtype=float)
    if not np.any(flows>0) or not np.any(flows<0):
        return None,'No IRR: equity cash flows contain no sign change'
    def npv(rate):return float(np.sum(flows/(1+rate)**periods))
    grid=np.r_[np.linspace(-.99,0.,150),np.linspace(.001,1.,200),np.geomspace(1.01,100.,100)]
    roots=[]
    for a,b in zip(grid[:-1],grid[1:]):
        if npv(a)*npv(b)<0:
            value=brentq(npv,a,b)
            if not roots or abs(value-roots[-1])>1e-7:roots.append(value)
    if len(roots)==1:
        terminal_only=not np.any(flows[:-1]>0) and flows[-1]>0
        return roots[0],('Negative IRR from terminal capital recovery; all earlier equity cash flows are negative'
            if terminal_only else 'Unique bracketed equity cash-flow root')
    return None,'No root in -99% to 10000%' if not roots else 'Multiple IRR roots'



def analyze(result,*,native_system=None,return_tea=False):
    from .validation import review_system
    review=review_system(result)
    if not review['numerical_checks_passed']:raise ValueError('HTG physical checks failed: '+str(review['failures']))
    data,tea=ThermalResult.tea(result,native_system=native_system,return_tea=True)
    rate,status=cashflow_irr(tea)
    data.update(validation=review,route=result.config.route,comparison_ready=False,
        IRR=rate,IRR_status=status,source_assumptions=result.design['source_assumptions'],
        pricing_method='Fixed commodity sales price; no hydrogen MSP calculation',
        taxable_policy_revenue_usd_year=sum(result.revenues.get(k,0.) for k in ('RIN_credit','LCFS_credit')))
    if result.config.route=='methane':
        cases=[]
        commodity=result.revenues['methane']
        energy_hhv=result.design['product_quality']['methane']['hhv_mj_h']*result.hours
        for name,policy in result.design['RNG_policy_cases'].items():
            scenario=replace(result,revenues=dict(methane=commodity,
                RIN_credit=policy['RIN_usd_year'],LCFS_credit=policy['LCFS_usd_year']))
            alternate,native=ThermalResult.tea(scenario,return_tea=True)
            irr,reason=cashflow_irr(native)
            gas_sales=commodity+policy['total_policy_revenue_usd_year']
            cases.append(dict(case=name,commodity_sales_usd_year=commodity,
                RIN_sales_usd_year=policy['RIN_usd_year'],LCFS_sales_usd_year=policy['LCFS_usd_year'],
                gas_and_credit_sales_usd_year=gas_sales,
                effective_gas_usd_MMBtu_HHV=gas_sales/energy_hhv*MJ_PER_MMBTU if energy_hhv else None,
                gate_income_usd_year=alternate['annual_revenues']['gate_fee'],
                annual_revenue_usd=alternate['annual_revenue'],annual_opex_usd=alternate['annual_opex'],
                EBITDA_usd=alternate['EBITDA'],NPV_usd=alternate['NPV'],IRR=irr,IRR_status=reason,
                cashflows_usd=alternate['cashflows'],tax_usd=alternate['tax_usd'],
                policy=policy,selected=name==result.config.rng_credit_case))
        data['methane_policy_case_comparison']=cases
    return (data,tea) if return_tea else data


def analyze_hydrogen_credit_scenarios(result,recipe,*,config=None,ccs=None):
    """Compare exclusive native tax-credit cash flows at unchanged H2 sales price."""
    from .incentives import hydrogen_credit_cases,make_incentivized_tea
    import biosteam as bst
    if result.config.route!='hydrogen':raise ValueError('hydrogen result required')
    baseline,_=analyze(result,return_tea=True)
    cases=hydrogen_credit_cases(result,recipe,config=config,ccs=ccs)
    output=[]
    for case in cases:
        physical=result
        if case['requires_CCS'] and ccs is not None:
            inv=dict(result.inventory_annual)
            for key,extra in (('electricity_import_kwh','electricity_kwh_year'),
                ('heat_import_mj','heat_mj_year'),('cooling_mj','cooling_mj_year'),
                ('water_kg','water_kg_year'),('liquid_kg','liquid_kg_year')):
                inv[key]=inv.get(key,0.)+ccs[extra]
            inv['biogenic_co2_kg']-=ccs['stored_tonnes_year']*1000
            combined=bst.System('hydrogen_with_CCS_cost_boundary',
                path=(*result.native_system.path,*ccs['native_system'].path))
            combined.operating_hours=result.hours
            physical=replace(result,native_system=combined,
                equipment=result.equipment+ccs['equipment'],inventory_annual=inv,
                extra_costs=dict(result.extra_costs,**ccs['annual_extra_costs']))
        # Financial aggregation reads actual native installed costs. The original
        # HTG validation applies to its original boundary; CCS is reviewed separately.
        data,base=ThermalResult.tea(physical,return_tea=True)
        tea,schedule=make_incentivized_tea(base,physical.economics,case)
        table=tea.get_cashflow_table()
        rate,reason=cashflow_irr(tea)
        native_tax=table['Tax [MM$]'].to_numpy()*1e6
        receipts=table['Incentives [MM$]'].to_numpy()*1e6
        before=base.get_cashflow_table()['Tax [MM$]'].to_numpy()*1e6
        cash=tea.cashflow_array
        years=[int(x) for x in table.index]
        gross=[schedule.get(y,0.) for y in years]
        tax_offset=before-native_tax
        realized=tax_offset+receipts
        # At par realization, every eligible dollar is either a tax offset or
        # cash proceeds. Commodity sales and EBITDA contain neither benefit.
        if case['assumptions']['unused_credit_realization']==1 and not np.allclose(realized,gross,atol=.01):
            raise ValueError('Native incentive/tax credit reconciliation failed')
        data.update(IRR=rate,IRR_status=reason,NPV=float(tea.NPV),
            cashflows=cash.tolist(),cashflow_years=years,
            depreciation_usd=(table['Depreciation [MM$]']*1e6).tolist(),
            tax_usd=native_tax.tolist(),incentives_usd=receipts.tolist(),
            gross_tax_credit_usd=gross,tax_offset_usd=tax_offset.tolist(),
            realized_tax_credit_usd=realized.tolist(),total_lifetime_credit_usd=float(sum(realized)),
            annual_gross_credit_usd=case['annual_gross_credit_usd'],
            annual_commodity_and_gate_revenue_usd=data['annual_revenue'],
            annual_receipts_during_full_credit_year_usd=data['annual_revenue']+case['annual_gross_credit_usd'],
            H2_tonnes_year=case['H2_kg_year']/1000,
            stored_CO2_tonnes_year=case['stored_CO2_tonnes_year'],
            credit=case,financial_assumptions=dict(data['financial_assumptions'],
                duration=list(tea.duration),constant_dollar_year=2020,
                calendar_change='Operating years relabeled 2026-2055; relative construction/startup/debt terms unchanged'),
            native_cashflow_table={str(k):[float(v) for v in table[k]] for k in table.columns},
            inventory_annual=inv if case['requires_CCS'] and ccs is not None else result.inventory_annual)
        if case['case']=='No incentives':
            if not np.allclose(cash,baseline['cashflows'],atol=.01):
                raise ValueError('Calendar relabeling changed baseline cash flows')
        output.append(data)
    return output
