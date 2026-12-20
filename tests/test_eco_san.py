#!/usr/bin/env python3
# -*- coding: utf-8 -*-

'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:

    Yalin Li <mailto.yalin.li@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''

__all__ = ('test_eco_san',)

def test_eco_san():
    from numpy.testing import assert_allclose
    from exposan import eco_san as es

    es.load()
    rtol = 0.01
    assert_allclose(es.teaA.NPV, -96683.16022233004, rtol=rtol)
    assert_allclose(es.teaB.NPV, -81255.78348803855, rtol=rtol)
    assert_allclose(es.teaC.NPV, -61440.05399335716, rtol=rtol)
    assert_allclose(es.lcaA.total_impacts['GlobalWarming'], 241165.71154204957, rtol=rtol)
    assert_allclose(es.lcaB.total_impacts['GlobalWarming'], 249041.5259576491, rtol=rtol)
    assert_allclose(es.lcaC.total_impacts['GlobalWarming'], 200491.29199872492, rtol=rtol)


if __name__ == '__main__':
    test_eco_san()