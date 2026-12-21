# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Composition-resolved HTC; published-reproduction status is explicit."""
from .process_settings import HTCConfig
from .feedstock_basis import FeedBasis, characterize_feed, blend_feeds

__all__ = ('HTCConfig', 'FeedBasis', 'characterize_feed', 'blend_feeds',
           'create_system', 'review_system')


def create_system(capacity_tpd=None, **kwargs):
    """Build HTC at wet metric t/day, or supply dry_short_tpd explicitly."""
    from .system import create_system as build
    return build(capacity_tpd, **kwargs)


def review_system(result):
    if result.design.get('yield_model') == 'wang':
        from .wang_yields import review_system as review
    else:
        from .validation import review_system as review
    return review(result)
