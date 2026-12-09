# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Component availability constraints with explicit unconverted residuals."""
from math import exp,log
from .chemicals import FEED_FORMULAS
from .process_settings import MASUDA,GASSNER


def component_availability(config):
    """Return conversion fractions and distinguish calibration from scenarios."""
    result={};audit={}
    if config.route=='hydrogen' and abs(config.temperature_k-923.15)>1e-6:
        if config.gasification_conversion is None and len(config.component_conversion)<len(FEED_FORMULAS):
            raise ValueError('The glucose availability fit is defined only at 650 C; supply explicit component conversion for other temperatures')
    for ID in FEED_FORMULAS:
        if ID in config.component_conversion:
            value=config.component_conversion[ID];basis='Explicit component calibration/assumption'
        elif config.gasification_conversion is not None:
            value=config.gasification_conversion;basis='Explicit common availability scenario; not measured conversion'
        elif config.route=='hydrogen':
            # Masuda Table 11: glucose X=0.99 at 650 C, inlet L/u=25.33 s.
            # An effective first-order fit reproduces this one design point;
            # it is not the published order-1.3 kinetic law (Section 2.4).
            # https://doi.org/10.1039/D3RA05367A
            k=log(100)/(5.32/.21/3600)
            value=1-exp(-k*config.residence_time_h*config.relative_reactivity.get(ID,1.))
            basis='Glucose design-point effective-rate fit; other biochemical relative rates are uncalibrated scenarios; no temperature extrapolation'
        else:
            # Gassner Section 4.4: near-equilibrium gasification at WHSV<=2.
            # X=0.99 at that loading is an engineering interpretation, not a
            # reported mixed-waste conversion. Recalibrate with measured data.
            # https://doi.org/10.1039/C0EE00629G
            value=1-exp(-log(100)*2/config.catalyst_whsv*config.relative_reactivity.get(ID,1.))
            basis='Near-complete catalytic conversion scenario at WHSV 2; component relative reactivities uncalibrated'
        if not 0<=value<=1:raise ValueError('Invalid component conversion: '+ID)
        result[ID]=float(value);audit[ID]=dict(fraction=float(value),basis=basis,
            source=config.calibration_source or (MASUDA if config.route=='hydrogen' else GASSNER))
    return result,audit
