# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Common biochemical feed, explicit gas species, conserved inert minerals."""
from .._thermal_chemistry import create_thermo, FEED_FORMULAS, ATOMIC, ELEMENTS, atom_vector
from .._thermal_basis import ThermalConfig

GAS_IDS=('Water','CO2','CH4','H2','CO','N2','H2S','NH3')
EOS_IDS='H2O,CO2,C1,H2,CO,N2,H2S,NH3'


def create_chemicals(feedstock):
    """Keep water, biochemical and separately resolved fiber masses unchanged."""
    thermo,composition,_,_=create_thermo(feedstock,ThermalConfig(),'htg')
    return thermo,composition


def element_flow(stream):
    import numpy as np
    return sum((float(stream.imol[c.ID])*atom_vector(c) for c in stream.chemicals),np.zeros(5))
