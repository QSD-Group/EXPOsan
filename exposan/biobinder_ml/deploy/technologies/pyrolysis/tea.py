# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Common HTL capital factors and cash-flow policy with PNNL operating costs."""
from .._thermal_system import ThermalResult


def analyze(result, *, native_system=None, return_tea=False):
    """Require physical review before returning the common TEA cash flows."""
    from .validation import review_system
    review = review_system(result)
    if not review['numerical_checks_passed']:
        raise ValueError('Pyrolysis physical validation failed: '+str(review['failures']))
    data,tea = ThermalResult.tea(result,native_system=native_system,return_tea=True)
    data.update(validation=review,scenario=result.config.scenario,
        comparison_ready=review['comparison_ready'],labor_basis=result.design['labor_basis'],
        operating_price_audit=result.design['operating_price_audit'],
        RIN_policy=result.design['RIN_policy'],
        taxable_policy_revenue_usd_year=sum(
            result.revenues.get(key, 0.) for key in ('RIN_D3_gasoline', 'RIN_D7_diesel')))
    return (data,tea) if return_tea else data
