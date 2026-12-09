# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Shared dated liquid/RNG RIN price scenarios in constant 2020 dollars."""

# PFL Weekly Recap, 7 December 2026, p3 daily breakdown, 4 December quotes:
# D3-26=217.00/217.50 cents/RIN; D5-26=173.50/177.00 cents/RIN.
# Midpoints are market-price proxies, not executed trades or annual averages.
# https://pflpetroleum.com/reports/wp-content/uploads/2026/12/PFL_RIN_RECAP_V6_2026_12_7.pdf
RIN_PRICE_BASIS = dict(
    nominal_usd_RIN=dict(D3=2.1725, D5=1.7525, D7=2.1725),
    bid_ask_cents_RIN=dict(D3=(217., 217.5), D5=(173.5, 177.)),
    price_year=2026, vintage=2026, target_year=2020,
    quote_date='2026-12-04', publication_date='2026-12-07',
    source='https://pflpetroleum.com/reports/wp-content/uploads/2026/12/PFL_RIN_RECAP_V6_2026_12_7.pdf',
    locator='Page 3, PFL Daily Breakdown, 12/4/2026 bid/ask columns',
    quotation_basis='Bid/ask midpoint, gross before trading discount',
    D7_price_basis='D3 parity scenario proxy; no independent D7 quotation',
    # Latest released monthly index, not a completed 2026 annual index.
    # BEA/FRED PCEPI, October 2026=132.703 (2017=100), released 25 Nov 2026.
    # https://fred.stlouisfed.org/series/PCEPI
    # Target PCEPI2020=104.635 retains the common QSDsan annual-index basis.
    deflator_source='https://fred.stlouisfed.org/series/PCEPI',
    deflator_period='2026-10', deflator_release_date='2026-11-25',
    PCEPI_2026_month=132.703, PCEPI_2020=104.635,
    # PNNL-36528 Section 3.1.3: 20% trading discount, applied once to gross
    # market quotes, independently of contractual credit ownership shares.
    # https://www.osti.gov/servlets/purl/2439694
    trading_discount=.20,
    trading_discount_source='https://www.osti.gov/servlets/purl/2439694')


def rin_prices_2020():
    """Return net sale prices and the gross-to-net constant-dollar audit."""
    basis = RIN_PRICE_BASIS
    factor = basis['PCEPI_2020']/basis['PCEPI_2026_month']
    gross = {code:price*factor for code,price in basis['nominal_usd_RIN'].items()}
    net = {code:price*(1-basis['trading_discount']) for code,price in gross.items()}
    audit = dict(basis, index='PCEPI', year_factor=factor,
        deflator_basis='Latest available monthly 2026 PCEPI against common annual 2020 PCEPI',
        gross_usd_RIN_2020=gross, net_usd_RIN_2020=net,
        trading_discount_already_included=basis['trading_discount'])
    return net, audit
