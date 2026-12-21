# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""QSDsan characterization of every explicit HTG inventory activity."""
import qsdsan as qs


def create_lca(result,factors,*,ID=None,avoided_disposal_kg_co2e_t=0.):
    result.lca(factors,avoided_disposal_kg_co2e_t=avoided_disposal_kg_co2e_t)
    tag=ID or result.native_system.ID
    indicator=qs.ImpactIndicator(tag+'_GWP',unit='kg CO2-eq')
    lca=qs.LCA(result.native_system,lifetime=result.economics.lifetime,
        indicators=(indicator,),uptime_ratio=result.native_system.operating_hours/(365*24),simulate_system=False)
    for key,value in result.inventory_annual.items():
        if not value:continue
        unit='kWh' if key.endswith('_kwh') else 'MJ' if key.endswith('_mj') else 'm2' if key.endswith('_m2') else 'kg'
        item=qs.ImpactItem(tag+'_'+key,functional_unit=unit,**{indicator.ID:factors[key]})
        lca.add_other_item(item,value*result.economics.lifetime)
    if avoided_disposal_kg_co2e_t:
        item=qs.ImpactItem(tag+'_avoided_disposal',functional_unit='tonne',**{indicator.ID:avoided_disposal_kg_co2e_t})
        lca.add_other_item(item,-result.annual_tonnes*result.economics.lifetime)
    return lca
