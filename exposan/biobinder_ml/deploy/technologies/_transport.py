# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Common plant-paid truck haul and SAF transportation accounting streams."""
from math import isfinite

# PNNL-32731 pp. 32-34: regional truck haul, mean one-way distance 78 km,
# 50 USD/dry metric tonne. Match SAF's 2016-to-2020 PCEPI factor once.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-32731.pdf
# https://fred.stlouisfed.org/series/PCEPI
DEFAULT_DISTANCE_KM = 78.
DEFAULT_RATE_USD_DRY_T_KM = 50.*1.0646188596312727/78.


def transport_basis(economics, wet_kg_h, dry_kg_h, hours):
    """Return a 2020-USD trucking tariff applied to undiluted incoming waste."""
    distance = economics.feedstock_transport_distance_km
    rate = economics.feedstock_transport_usd_dry_t_km
    if not all(isfinite(v) and v >= 0 for v in (wet_kg_h,dry_kg_h,hours,distance,rate)):
        raise ValueError('Transport masses, hours, distance and tariff must be finite and nonnegative')
    if dry_kg_h > wet_kg_h+1e-8:
        raise ValueError('Transport dry mass cannot exceed incoming wet mass')
    price = rate*distance*dry_kg_h/wet_kg_h/1000 if wet_kg_h else 0.
    return dict(mode='truck',payment_responsibility='plant',price_year=2020,
        origins='Common waste aggregation points; no route-specific origin premium',
        distance_km=distance,rate_usd_dry_t_km=rate,
        wet_kg_h=wet_kg_h,dry_kg_h=dry_kg_h,price_usd_kg_wet=price,
        annual_cost_usd=price*wet_kg_h*hours,
        source='https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-32731.pdf',
        scope='Inbound waste only, before water addition/drying; tipping income separate. Regional tariff proxy, not a geospatial trucking design.')


def create_feedstock_transport(ID, feed, economics, *, out=None, surrogate=None):
    """Insert the native SAF unit; its second inlet represents a paid service."""
    from exposan.saf._units import Transportation
    thermo = feed.thermo
    stream_class = type(feed)
    if out is None: out = stream_class(ID+'_received',thermo=thermo)
    if surrogate is None: surrogate = stream_class(ID+'_surrogate',thermo=thermo)
    unit = Transportation(ID,ins=(feed,surrogate),outs=out,thermo=thermo,
        init_with='Stream',transportation_distance=economics.feedstock_transport_distance_km)
    unit.is_feedstock_transport = True

    @unit.add_specification(run=True)
    def update_tariff():
        basis = transport_basis(economics,feed.F_mass,feed.F_mass-feed.imass['Water'],
                                economics.operating_days*24)
        unit.transportation_distance = economics.feedstock_transport_distance_km
        unit.transportation_unit_cost = (economics.feedstock_transport_usd_dry_t_km
            *(basis['dry_kg_h']/feed.F_mass if feed.F_mass else 0.)/1000)
        unit.feedstock_transport_basis = basis
    return unit


def physical_inputs(unit):
    """Exclude the financial service surrogate from physical unit balances."""
    return tuple(unit.ins[:1]) if getattr(unit,'is_feedstock_transport',False) else tuple(unit.ins)


def physical_feeds(system):
    """Retain physical waste and reagent feeds, excluding haul-accounting mass."""
    accounting = {u.ins[1] for u in system.units if getattr(u,'is_feedstock_transport',False)}
    return tuple(s for s in system.feeds if s not in accounting)


def feedstock_transport_cost(result, native_system=None):
    """Read the native paid service once, or price an aggregate result directly."""
    system = native_system if native_system is not None else getattr(result,'native_system',None)
    units = [] if system is None else [u for u in system.units if getattr(u,'is_feedstock_transport',False)]
    wet = result.capacity_tpd*1000/24
    basis = transport_basis(result.economics,wet,wet*result.feedstock.total_solids,result.hours)
    if units:
        if len(units) != 1: raise ValueError('Expected one inbound feedstock transportation service')
        unit = units[0]
        actual = unit.ins[1].F_mass*unit.ins[1].price*result.hours
        if abs(actual-basis['annual_cost_usd']) > max(1e-6,basis['annual_cost_usd']*1e-9):
            raise ValueError('Native transport charge differs from the common incoming-feed basis')
        basis['annual_cost_usd'] = actual
    result.design['feedstock_transport'] = basis
    return basis['annual_cost_usd']
