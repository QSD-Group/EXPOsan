# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Nameplate feed conversion and one annual operating schedule."""
from math import isclose, isfinite

SHORT_TON_KG = 2000 * 0.45359237
DEFAULT_DRY_SHORT_TPD = 110.
DEFAULT_OPERATING_DAYS = 330.
DEFAULT_UPTIME_RATIO = DEFAULT_OPERATING_DAYS / 365.


def dry_short_tpd_to_kg_h(value):
    """Convert dry US short tons per online day, without adjusting for uptime."""
    if not isfinite(value) or value <= 0:
        raise ValueError('Dry nameplate capacity must be positive and finite')
    return value * SHORT_TON_KG / 24.


def operating_schedule(uptime_ratio=None, *, operating_days=None):
    """Resolve equivalent annual days/hours; reject contradictory inputs."""
    if operating_days is not None and (not isfinite(operating_days) or not 0 < operating_days <= 365):
        raise ValueError('Operating days must be finite and in (0,365]')
    if uptime_ratio is None:
        days = DEFAULT_OPERATING_DAYS if operating_days is None else operating_days
        uptime_ratio = days / 365.
    if not isfinite(uptime_ratio) or not 0 < uptime_ratio <= 1:
        raise ValueError('Uptime ratio must be finite and in (0,1]')
    # https://biosteam.readthedocs.io/en/latest/API/TEA.html
    # TEA operating_days sets system.operating_hours = 24 * operating_days.
    days = 365. * uptime_ratio
    if operating_days is not None and not isclose(days, operating_days, rel_tol=0., abs_tol=1e-9):
        raise ValueError('Operating days conflict with the common uptime ratio')
    return dict(uptime_ratio=float(uptime_ratio), operating_days=days,
                operating_hours=24. * days)


def resolve_uptime_ratio(uptime_ratio=None, capacity_uptime_ratio=None):
    """Accept the older keyword as an annual-uptime alias, never a flow factor."""
    if uptime_ratio is not None and capacity_uptime_ratio is not None:
        if not isclose(uptime_ratio, capacity_uptime_ratio, rel_tol=0., abs_tol=1e-12):
            raise ValueError('uptime_ratio and capacity_uptime_ratio disagree; specify only uptime_ratio')
    return uptime_ratio if uptime_ratio is not None else capacity_uptime_ratio


def comparison_schedule(config):
    """Read shared uptime and check any explicit HTL/TEA day overrides."""
    uptime = resolve_uptime_ratio(config.get('uptime_ratio'), config.get('capacity_uptime_ratio'))
    overrides = [config.get('htl', {}).get('system_kwargs', {}).get('tea_overrides', {}),
                 config.get('tea_overrides', {})]
    days = [item['operating_days'] for item in overrides if 'operating_days' in item]
    schedule = operating_schedule(uptime, operating_days=days[-1] if days else None)
    for value in days:
        operating_schedule(schedule['uptime_ratio'], operating_days=value)
    return schedule
