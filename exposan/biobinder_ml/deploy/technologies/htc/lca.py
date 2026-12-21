# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Explicit inventory characterization through the shared QSDsan LCA bridge."""


def create_lca(result,factors,*,ID=None,avoided_disposal_kg_co2e_t=0.):
    """Require a factor for every nonzero activity, including explicit zeros.

    Use consistent water, electricity, heat, transport and disposal boundaries.
    Negative feed prices supply service income; they create no automatic GHG
    credit. Char storage permanence/end use is outside the default boundary.
    """
    result._check_snapshot()
    result.lca(factors,avoided_disposal_kg_co2e_t=avoided_disposal_kg_co2e_t)
    import qsdsan as qs
    tag=ID or result.native_system.ID
    indicator=qs.ImpactIndicator(tag+'_GWP',unit='kg CO2-eq')
    lca=qs.LCA(result.native_system,lifetime=result.economics.lifetime,
        indicators=(indicator,),uptime_ratio=result.native_system.operating_hours/(365*24),simulate_system=False)
    quantities=dict(result.inventory_annual)
    if avoided_disposal_kg_co2e_t:
        quantities['avoided_disposal_t']=-result.annual_tonnes
        factors=dict(factors,avoided_disposal_t=avoided_disposal_kg_co2e_t)
    for key,value in quantities.items():
        if not value:continue
        unit=('kWh' if key.endswith('_kwh') else 'MJ' if key.endswith('_mj') else
              'tonne*km' if key.endswith('_tkm') else 'tonne' if key.endswith('_t') else 'kg')
        item=qs.ImpactItem(tag+'_'+key,functional_unit=unit,**{indicator.ID:factors[key]})
        lca.add_other_item(item,value*result.economics.lifetime)
    return lca
