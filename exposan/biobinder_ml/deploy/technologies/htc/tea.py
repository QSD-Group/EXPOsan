# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Use the shared BioSTEAM cash-flow engine and common capital factors once."""
from .._thermal_system import ThermalResult
from ..htg.tea import cashflow_irr


def analyze(result,*,native_system=None,return_tea=False):
    from .validation import review_system
    review=review_system(result)
    if not review['numerical_checks_passed']:raise ValueError('HTC physical checks failed: '+str(review['failures']))
    data,tea=ThermalResult.tea(result,native_system=native_system,return_tea=True)
    irr,status=cashflow_irr(tea)
    # Utilities and product quality do not certify a kinetic extension or outlet.
    data.update(IRR=irr,IRR_status=status,validation=review,comparison_ready=False,
        published_model_reproduced=False,incentives_usd_year=0.,
        product_kg_year=review['collected_product_kg_h']*result.hours,
        product_revenue_usd_year=result.revenues['hydrochar'],
        yield_dry_product_kg_kg_dry_feed=review['yield_dry_product_kg_kg_dry_feed'],
        economic_interpretation=review['economic_interpretation'],
        labor_basis='Shared Economics labor_usd_year*(1+labor_burden); no unsupported HTC staffing fit')
    return (data,tea) if return_tea else data
