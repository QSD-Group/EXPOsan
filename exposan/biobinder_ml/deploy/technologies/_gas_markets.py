# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Shared commodity-only methane benchmark for AD-RNG and HTG gas."""
MJ_PER_MMBTU = 1055.05585262
PNNL = 'https://www.osti.gov/servlets/purl/2439694'
# PNNL-36528 Section 3.1.3/Table 16: 4.01 USD/MMBtu-HHV (2017 citygate).
# https://www.osti.gov/servlets/purl/2439694
METHANE_PRICE_BASIS = dict(value=4.01,unit='USD/MMBtu-HHV',price_year=2017,
    source=PNNL,locator='Section 3.1.3, Table 16',
    boundary='Common citygate commodity proxy; plant cleanup/compression separate; RIN/LCFS excluded')


def methane_commodity_price():
    """Return the common PCEPI-normalized 2020 USD/MJ-HHV sale price."""
    import qsdsan as qs
    p = qs.utils.tea_indices['PCEPI']
    return METHANE_PRICE_BASIS['value']*p[2020]/p[2017]/MJ_PER_MMBTU


def methane_sales(ch4_kg_h, hours):
    """Value an AD pure-CH4 ledger with the same Thermosteam HHV as HTG."""
    import thermosteam as tmo
    methane = tmo.Chemical('CH4')
    hhv = float(methane.HHV/methane.MW/1000)
    price = methane_commodity_price()
    return dict(**METHANE_PRICE_BASIS,target_year=2020,
        price_usd_mj_hhv=price,price_usd_mmbtu_hhv=price*MJ_PER_MMBTU,
        hhv_mj_kg=hhv,price_usd_kg_ch4=price*hhv,
        annual_revenue_usd=ch4_kg_h*hours*hhv*price,
        credit_accounting='Commodity only; RIN/LCFS are separate taxable sales')
