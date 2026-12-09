# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Waste-treatment alternatives with explicit conversion and economic bases."""
from ._common import Feedstock, Economics, Equipment, Result, FEEDSTOCKS
from .ad import ADConfig, create_system as create_ad_system, adbc_dairy_costs
from .composting import CompostConfig, create_system as create_composting_system
from ._pactea import PaCTEAConfig
from .htc import HTCConfig, create_system as create_htc_system
from .htg import HTGConfig, create_system as create_htg_system
from ._thermal_basis import CostBasis, ProductMarket, default_product_markets

__all__ = ('Feedstock','Economics','Equipment','Result','FEEDSTOCKS','ADConfig',
           'CompostConfig','PaCTEAConfig','create_ad_system','create_composting_system','adbc_dairy_costs',
           'FastPyrolysisConfig','HTCConfig','HTGConfig','CostBasis','ProductMarket','default_product_markets',
           'create_fast_pyrolysis_system','create_htc_system','create_htg_system')


def __getattr__(name):
    """Load archived pyrolysis compatibility names only when explicitly used."""
    if name in ('FastPyrolysisConfig','create_fast_pyrolysis_system'):
        from importlib import import_module
        archived = import_module('.legacy.fast_pyrolysis', __name__)
        value = getattr(archived, 'create_system' if name == 'create_fast_pyrolysis_system' else name)
        globals()[name] = value
        return value
    raise AttributeError(f'module {__name__!r} has no attribute {name!r}')
