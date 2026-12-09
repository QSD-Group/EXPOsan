# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Wet-feed hydrogen and methane HTG with nonideal constrained equilibrium."""
from .process_settings import HTGConfig
from .incentives import HydrogenCreditConfig

__all__=('HTGConfig','HydrogenCreditConfig','create_system','create_scenarios',
         'analyze_hydrogen_credit_scenarios')


def create_system(*args,**kwargs):
    """Build a route-specific native system; capacity is wet metric tonnes/day."""
    from .system import create_system as build
    return build(*args,**kwargs)


def create_scenarios(capacity_tpd,**kwargs):
    return {route:create_system(capacity_tpd,route=route,**kwargs)
            for route in ('methane','hydrogen')}


def analyze_hydrogen_credit_scenarios(*args,**kwargs):
    """Compare no credit, 45V, 45Z and 45Q using native TEA cash flows."""
    from .tea import analyze_hydrogen_credit_scenarios as analyze
    return analyze(*args,**kwargs)
