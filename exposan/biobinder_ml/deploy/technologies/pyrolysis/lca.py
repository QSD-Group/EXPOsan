# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""QSDsan StreamImpactItem and utility-item LCA on the simulated system."""
import qsdsan as qs


def create_lca(result, factors, *, ID=None, avoided_disposal_kg_co2e_t=0.):
    """Use explicit factors for every nonzero annual inventory activity.

    Factors are kg CO2-eq per inventory unit (kg, kWh or MJ). Natural-gas
    factors cover upstream supply; fossil_co2_kg separately covers combustion.
    No product displacement or avoided disposal is assumed by default.
    """
    result.lca(factors,avoided_disposal_kg_co2e_t=avoided_disposal_kg_co2e_t)
    tag = ID or result.native_system.ID
    indicator = qs.ImpactIndicator(tag+'_GWP',unit='kg CO2-eq')
    stream_keys = dict(feedstock_kg='feedstock',natural_gas_kg='natural_gas',residue_kg='solids_disposal',
                       liquid_kg='wastewater',sulfiding_agent_kg='sulfiding_agent',
                       scrubber_lime_kg='scrubber_lime')
    others = []
    for key,value in result.inventory_annual.items():
        if not value: continue
        unit = 'kWh' if key.endswith('_kwh') else 'MJ' if key.endswith('_mj') else 'kg'
        stream = result.native_streams.get(stream_keys.get(key,''))
        if stream is not None:
            qs.StreamImpactItem(tag+'_'+key,linked_stream=stream,functional_unit=unit,
                                **{indicator.ID:factors[key]})
        else:
            item = qs.ImpactItem(tag+'_'+key,functional_unit=unit,**{indicator.ID:factors[key]})
            others.append((item,value*result.economics.lifetime))
    lca = qs.LCA(result.native_system,lifetime=result.economics.lifetime,
        indicators=(indicator,),uptime_ratio=result.native_system.operating_hours/(365*24),
        simulate_system=False)
    for item,quantity in others:
        lca.add_other_item(item,quantity)
    if avoided_disposal_kg_co2e_t:
        item = qs.ImpactItem(tag+'_avoided_disposal',functional_unit='tonne',
                            **{indicator.ID:avoided_disposal_kg_co2e_t})
        lca.add_other_item(item,-result.annual_tonnes*result.economics.lifetime)
    return lca
