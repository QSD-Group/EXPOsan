# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Equipment-level native cost ownership and normalized CHG reference quotes."""
from .process_settings import PNNL,CEPCI_2017

# PNNL-36528 Appendix B A200, normalized 2017 USD. Purchased costs and
# installation factors are distinct; the normalized installed cost is not
# passed through another equipment installation factor.
# https://www.osti.gov/servlets/purl/2439694
CHG_QUOTES={
    'P240':dict(name='High-pressure plunger pump',basis='Shaft power',
        size=(15186*.45359237/1000)*21.23e6/3600/1000/.7,unit='kW',
        purchased=78327.,installed=136289.,exponent=.8),
    'H240':dict(name='Feed/product exchanger',basis='Area',size=1463*.09290304,unit='m2',
        purchased=1790691.,installed=3939520.,exponent=.6),
    'H241':dict(name='Fired trim heater',basis='Duty',size=2.7*1055055.85262,unit='kJ/hr',
        purchased=329746.,installed=428670.,exponent=.65),
    'H251':dict(name='Product cooler',basis='Treatment flow',size=15186*.45359237,unit='kg/hr',
        purchased=131205.,installed=156134.,exponent=.6),
}
for quote in CHG_QUOTES.values():quote.update(source=PNNL,locator='Appendix B, A200; Section 2.4',
    reference_year=2017,reference_cepci=CEPCI_2017,
    valid_range='Not published; off-reference extrapolation is reported',
    pressure_material_basis='HTL aqueous CHG service near 21.23 MPa/350 C; whole-waste/high-temperature transfer is a cost proxy')


def quote_cost(code):
    from biosteam.units.decorators import cost
    q=CHG_QUOTES[code]
    return cost(q['basis'],ID=q['name'],units=q['unit'],S=q['size'],cost=q['purchased'],
                n=q['exponent'],BM=q['installed']/q['purchased'],CE=q['reference_cepci'])


def audit_equipment(system):
    """Return every purchased/installed item with its actual sizing and provenance."""
    from .._thermal_system import _native_cost_metadata
    rows=[]
    for u in system.cost_units:
        for name,installed in u.installed_costs.items():
            quote=CHG_QUOTES.get(getattr(u,'quote_code',''))
            item=u.cost_items.get(name) if hasattr(u,'cost_items') else None
            native=_native_cost_metadata(u,name)
            rows.append(dict(owner=u.ID,name=name,unit_class=type(u).__name__,
                purchase_usd=float(u.purchase_costs[name]),installed_usd=float(installed),target_year=2020,
                design_basis=dict(u.design_results),design_units=dict(u._units),
                source=quote['source'] if quote else getattr(u,'cost_source',native['source']),
                locator=quote['locator'] if quote else getattr(u,'cost_locator','Native sizing/cost algorithm'),
                cost_type='Purchased correlation plus one native/decorator BM installation factor',
                exponent=float(item.n) if item is not None else None,
                reference_cepci=float(item.CE) if item is not None else native['reference_cepci'],
                reference_size=float(item.S) if item is not None else None,
                actual_size=float(u.design_results[item.basis]) if item is not None else None,
                pressure_material_correction=dict(pressure=u.P if hasattr(u,'P') else None,
                    material=getattr(u,'vessel_material',None),F_P=dict(u.F_P),F_M=dict(u.F_M)),
                installation_factors=dict(u.F_BM),design_factors=dict(u.F_D),
                native_bounds=dict(getattr(u,'_bounds',{})),
                validity=quote['valid_range'] if quote else 'Native algorithm bounds; high-pressure/alloy extrapolations require vendor review'))
            if hasattr(u,'baseline_cost_algorithms') and 'Type' in u.design_results:
                alg=u.baseline_cost_algorithms[u.design_results['Type']]
                rows[-1]['native_bounds']=dict(power_hp=alg.hp_bounds,inlet_acfm=alg.acfm_bounds,maximum_psig=alg.psig_max)
    return rows
