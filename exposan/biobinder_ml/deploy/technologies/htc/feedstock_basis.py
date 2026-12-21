# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Resolve each feed before dry-flow weighting; preserve common mass lumps."""
from dataclasses import dataclass, field
from math import isfinite
from .._common import Feedstock

FIBERS = ('Cellulose', 'Hemicellulose', 'Lignin')
IDS = (*FIBERS, 'NonstructuralCarbohydrates', 'UnresolvedOrganics', 'Proteins', 'Lipids', 'Ash')

# F23 §3.1: food cellulose9.4%, hemi8.5%, acid-soluble lignin1.0% dry.
# Acid-insoluble residue9.7% is NOT assigned wholly to lignin.
# https://doi.org/10.3390/su152316349
# S23 Table2: primary sludge 195.5/194.5/87.1 mg/gVS, VS/TS=.435.
# https://doi.org/10.1016/j.watres.2023.119920
# M23 Table1: 125/170/80 mg/g dry manure.
# https://doi.org/10.3390/fermentation9060551
# G25: structural ratio39/29/32, not whole-feed structural share.
# https://doi.org/10.1186/s40643-025-00955-9
PROXIES = {
    'food': dict(ratio=(.094, .085, .010), structural_share=None, source='F23; acid-soluble lignin only'),
    'sludge': dict(ratio=(.1955, .1945, .0871), structural_share=None, source='S23 Table2 primary-sludge screening proxy'),
    'manure': dict(ratio=(.125, .170, .080), structural_share=None, source='M23 Table1 dry manure'),
    'green': dict(ratio=(.39, .29, .32), structural_share=.70, source='G25 structural ratio; 70% umbrella share is a screening assumption'),
    'fog': dict(ratio=(1., 0., 0.), structural_share=0., source='No structural characterization; unresolved umbrella retained'),
}


@dataclass(frozen=True)
class FeedBasis:
    feedstock: Feedstock
    wet_composition: dict
    dry_composition: dict
    audit: dict = field(default_factory=dict)
    feed_price_usd_wet_t: float | None = None


def _validate(composition):
    if set(composition) - {'Water', *IDS}: raise ValueError('Unknown resolved feed components')
    if any(not isfinite(x) or x < 0 for x in composition.values()): raise ValueError('Negative/nonfinite feed fractions')
    if abs(sum(composition.values())-1) > 1e-9: raise ValueError('Feed fractions must close without normalization')
    if not 0 <= composition.get('Water', 0) < 1: raise ValueError('Feed must contain dry matter')


def characterize_feed(feed='food', *, mode='legacy_lump_preserved', structural_share=None,
                      structural_ratio=None, nonstructural_share=.5, measured_composition=None):
    """Return wet/dry characterization and an auditable partition, without mutation."""
    f = Feedstock.from_name(feed) if isinstance(feed, str) else feed
    if not isinstance(f, Feedstock): raise TypeError('Expected Feedstock or canonical name')
    if mode == 'measured_composition':
        if measured_composition is None or not {'Water', *IDS} <= set(measured_composition):
            raise ValueError('Measured mode requires all resolved fractions, including explicit zeros')
        comp = dict(measured_composition); _validate(comp)
        ts = 1-comp['Water']
        resolved = Feedstock(name=f.name+'_measured', total_solids=ts, vs_fraction=1-comp['Ash']/ts,
                            composition=comp)
        return FeedBasis(resolved, comp, {k:v/ts for k,v in comp.items() if k!='Water'},
                         dict(mode=mode, common_totals_preserved=False, independently_measured_scenario=True,
                              canonical_feed_name=f.name))
    if mode != 'legacy_lump_preserved': raise ValueError('Unknown characterization mode')
    if not 0 <= nonstructural_share <= 1: raise ValueError('Nonstructural share must be in [0,1]')
    old = dict(f.composition)
    if not old: raise ValueError('Use a characterized Feedstock.from_name record')
    ts = 1-old['Water']; umbrella = old.get('Carbohydrates', 0.)
    proxy = PROXIES.get(f.name)
    if f.carbohydrate_fractions and structural_share is None and structural_ratio is None:
        if not set(FIBERS)<=set(f.carbohydrate_fractions):raise ValueError('Existing fiber partition must specify all three components')
        fibers = {k:f.carbohydrate_fractions[k] for k in FIBERS}
        origin = 'Existing canonical optional fiber partition'
    else:
        if proxy is None and (structural_share is None or structural_ratio is None):
            raise ValueError('Custom feed requires structural share and ratio, or a canonical fiber partition')
        ratio = structural_ratio if structural_ratio is not None else proxy['ratio']
        if len(ratio)!=3 or min(ratio)<0 or sum(ratio)<=0: raise ValueError('Invalid structural ratio')
        if structural_share is None:
            structural_share = proxy['structural_share']
            if structural_share is None:
                observed = sum(ratio)*(.435 if f.name=='sludge' else 1.)*ts
                if not umbrella and observed>1e-10:raise ValueError('Structural proxy conflicts with an empty carbohydrate umbrella')
                structural_share = observed/umbrella if umbrella else 0.
        if not 0 <= structural_share <= 1: raise ValueError('Structural share conflicts with common umbrella; supply an independent measured scenario')
        fibers = {k:umbrella*structural_share*x/sum(ratio) for k,x in zip(FIBERS,ratio)}
        origin = proxy['source'] if proxy else 'Explicit independent structural partition'
    remainder = umbrella-sum(fibers.values())
    if remainder < -1e-10: raise ValueError('Fiber mass exceeds legacy umbrella')
    comp = {k:old.get(k,0.) for k in ('Water','Proteins','Lipids','Ash')}
    comp.update(fibers, NonstructuralCarbohydrates=max(remainder,0)*nonstructural_share,
                UnresolvedOrganics=max(remainder,0)*(1-nonstructural_share))
    _validate(comp)
    return FeedBasis(f,comp,{k:v/ts for k,v in comp.items() if k!='Water'},
        dict(mode=mode, common_totals_preserved=True, source=origin,
             umbrella_wet_fraction=umbrella, structural_share=sum(fibers.values())/umbrella if umbrella else 0.,
             nonstructural_share=nonstructural_share,
             caution='Structural formulas alter the legacy glucose-lump elemental/property interpretation; see elemental audit.'))


def blend_feeds(recipe, *, basis='wet', options=None, feedstocks=None):
    """Blend independently resolved feeds; input weights must sum to one."""
    if basis not in ('wet','dry'): raise ValueError('Blend basis must be wet or dry')
    if not recipe or any(not isfinite(v) or v<0 for v in recipe.values()) or abs(sum(recipe.values())-1)>1e-9:
        raise ValueError('Feed recipe must be nonnegative and sum to one')
    parts={k:characterize_feed((feedstocks or {}).get(k,k),**(options or {}).get(k,{})) for k in recipe}
    weights={k:v/(1-parts[k].wet_composition['Water']) if basis=='dry' else v for k,v in recipe.items()}
    total=sum(weights.values());weights={k:v/total for k,v in weights.items()}
    comp={ID:sum(weights[k]*parts[k].wet_composition.get(ID,0) for k in weights) for ID in ('Water',*IDS)}
    _validate(comp);ts=1-comp['Water']
    dry_weights={k:weights[k]*(1-parts[k].wet_composition['Water'])/ts for k in weights}
    # Negative prices remain one incoming-waste service income, not product sales.
    from ..pyrolysis.process_settings import existing_feed_price
    price=sum(weights[k]*existing_feed_price(k) for k in weights)
    f=Feedstock(name='htc_blend',total_solids=ts,vs_fraction=1-comp['Ash']/ts,composition=comp)
    return FeedBasis(f,comp,{k:v/ts for k,v in comp.items() if k!='Water'},
        dict(mode='individually_characterized_blend', input_basis=basis, input_recipe=dict(recipe),
             wet_weights=weights,dry_weights=dry_weights,components={k:p.audit for k,p in parts.items()}),price)
