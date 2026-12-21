# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Preserve per-feed LHS characterization and the common comparison boundary."""
from .feedstock_basis import blend_feeds,FIBERS
from .process_settings import HTCConfig
from .system import create_system
from .._common import Feedstock


def create_comparison_system(wet_tpd,*,sample,recipe,economics,config=None,markets=None,feed_options=None,**kwargs):
    """Build only HTC, using the already-converted operating wet capacity."""
    component=sample.get('component_compositions')
    if not component or set(recipe)-set(component):raise ValueError('HTC comparison needs individual component compositions')
    feeds={}
    for name in recipe:
        composition=dict(component[name]);ts=1-composition['Water']
        original=Feedstock.from_name(name)
        ratio=composition.get('Carbohydrates',0.)/original.composition.get('Carbohydrates',1.)
        fibers={k:v*ratio for k,v in original.carbohydrate_fractions.items()}
        feeds[name]=Feedstock(name=name,total_solids=ts,vs_fraction=1-composition['Ash']/ts,
            composition=composition,carbohydrate_fractions=fibers)
    basis=blend_feeds(recipe,basis='wet',options=feed_options,feedstocks=feeds)
    for name,value in sample['composition'].items():
        realized=(sum(basis.wet_composition[k] for k in (*FIBERS,'NonstructuralCarbohydrates','UnresolvedOrganics'))
                  if name=='Carbohydrates' else basis.wet_composition[name])
        if abs(realized-value)>1e-9:raise ValueError('HTC resolved feed differs from shared sample: '+name)
    result=create_system(wet_tpd,feedstock=basis,config=config or HTCConfig(),
        economics=economics,markets=markets,**kwargs)
    result.design['comparison_capacity_basis']=sample.get('capacity',{})
    return result
