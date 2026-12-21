# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Opt-in Wang solid-yield/property correlations and conditional CHONS closure.

``predict`` reproduces the published mixture correlations. ``WangOptions``
supplies the independent assumptions needed to build a complete HTC system.
Use ``htc.create_system(..., yield_model='wang', wang_options=options)``.
No settings, registries, functions or chemicals in another run are patched.
"""
from dataclasses import dataclass, field, asdict
from itertools import combinations
from math import isclose, isfinite
from types import FunctionType

SOURCE = 'https://doi.org/10.1016/j.renene.2021.11.001'
COMPONENTS = ('Cellulose', 'Hemicellulose', 'Lignin', 'Proteins', 'Lipids')
PAIRS = tuple(combinations(range(5), 2))
# Wang et al., Renewable Energy183(2022)575-585, Table2 / Eq7.
# Inputs are dry component mass fractions summing to1, NOT percentages.
# Pair order: C*H,C*Lig,C*P,C*Lip,H*Lig,H*P,H*Lip,Lig*P,Lig*Lip,P*Lip.
# https://doi.org/10.1016/j.renene.2021.11.001
COEFFICIENTS = {
    'MY_percent': ((60.12,33.6,62.5,2.15,-1.97),
                   (-30.52,-5.77,67.57,60.53,79.75,59.19,84.09,33.12,-6.53,68.09)),
    'HHV_MJ_kg': ((19.77,26.3,26.09,30.49,5.73),
                  (6.23,-15.25,-20.05,46.72,-6.75,2.37,71.51,-9.14,66.17,73.45)),
    'EY_percent': ((68.4,53.78,76.59,3.79,-6.64),
                   (-11.56,-38.81,63.97,44.28,100.55,82.33,91.53,36.86,-12.82,92.8)),
    'MCe_percent': ((68.25,69.52,64.13,17.48,10.63),
                    (30.75,-32.74,66.47,94.21,57.79,32.26,-29.,139.83,72.81,13.92)),
}
# Section2.2:220C,2h after reaching setpoint,20g feed+200g DI water;
# stirred100rpm,initial nitrogen precharge1MPa. These are batch conditions.
REFERENCE_CONDITIONS = dict(temperature_k=493.15,residence_time_h=2.,slurry_solids=1/11)
FOOD_WASTE_SOURCE = 'https://doi.org/10.3390/en15155342'
# https://doi.org/10.3390/en15155342 Table 1, dry wt%: NDF=15.2,
# ADF=6.8, ADL=3.1, oil=19.7, protein=15.9, ash=2.3.
# Cellulose=ADF-ADL, hemicellulose=NDF-ADF. The 46.9% unassigned
# organic remainder is mapped to the cellulose predictor, consistently with
# the nonstructural-carbohydrate proxy; it is not measured cellulose.
FOOD_REFERENCE_DRY = dict(Cellulose=.506,Hemicellulose=.084,Lignin=.031,
                          Proteins=.159,Lipids=.197,Ash=.023)


def food_waste_responses(temperature_k, residence_time_h, slurry_solids):
    """Evaluate Table 6 SY [%] and HHV [MJ/kg], without clipping.

    Slurry solids is dry feed / total wet slurry; the polynomial uses percent.
    Experimental ranges: 160–260 C, 6.4–73.6 min, 12–28 wt% solids.
    Values outside these ranges are extrapolations, not additional experiments.
    """
    if not all(isfinite(v) for v in (temperature_k,residence_time_h,slurry_solids)):
        raise ValueError('Food-waste correlation inputs must be finite')
    if residence_time_h<=0 or not 0<slurry_solids<1:
        raise ValueError('Require positive residence time and solids fraction in (0,1)')
    T=temperature_k-273.15;t=residence_time_h*60.;S=slurry_solids*100.
    # https://doi.org/10.3390/en15155342 Table 6: T [C], RT [min], SL [%].
    # SY R2=0.74; HHV R2=0.90. These whole-food-waste fits supply condition
    # anchors; transferring them to ash-free mixed waste is conditional.
    sy=(175-1.674*T+.469*t+5.87*S+.00426*T*T-.00342*t*t
        -.0425*S*S-.00065*T*t-.0143*T*S-.0046*t*S)
    hhv=(-37.6+.526*T-.126*t+.593*S-.001070*T*T+.000329*t*t
         -.0251*S*S+.000188*T*t+.00058*T*S-.00363*t*S)
    return dict(MY_percent=sy,HHV_MJ_kg=hhv,
        conditions=dict(temperature_k=temperature_k,residence_time_h=residence_time_h,
                        slurry_solids=slurry_solids),
        outside_experimental_ranges=not (160<=T<=260 and 6.4<=t<=73.6 and 12<=S<=28))


def predict_at_conditions(fractions, config, options, *, actual_solids=None):
    """Optionally anchor Wang composition responses to food-waste Table 6.

    Enable with WangOptions(food_waste_correction=True,
    allow_condition_extrapolation=True). For 220 C, 60 min, 20% solids use
    HTCConfig(temperature_k=493.15, residence_time_h=1., slurry_solids=.20).
    SY(x,T,t,S)=SY_food_organic(T,t,S)*Wang_MY(x)/Wang_MY(x_food).
    HHV uses its own analogous composition ratio. No food-waste response is
    evaluated at Wang's 120 min, 9.09% conditions. The separability of
    composition and operating-condition effects is a conditional transfer
    assumption, not an experimentally fitted mixed-waste interaction model.
    """
    values=predict(fractions)
    condition=check_conditions(config,options,actual_solids=actual_solids)
    if not options.food_waste_correction:return values
    target=food_waste_responses(**condition['actual'])
    if target['outside_experimental_ranges']:
        raise ValueError('Food-waste anchor requires 160-260 C, 6.4-73.6 min and 12-28 wt% solids')
    organic=1-FOOD_REFERENCE_DRY['Ash']
    reference_fractions={k:FOOD_REFERENCE_DRY[k]/organic for k in COMPONENTS}
    reference=predict(reference_fractions)
    # Table 6 SY and HHV refer to total dried product. Remove the retained
    # reference-feed ash before transferring organic yield/HHV. Ash retention
    # remains an explicit common assumption, not a fitted Table 6 response.
    ref_total=target['MY_percent']/100
    ref_organic_product=ref_total-FOOD_REFERENCE_DRY['Ash']*options.ash_retention
    if ref_organic_product<=0 or target['HHV_MJ_kg']<=0:
        raise ValueError('Food-waste reference response has no positive organic solid/HHV')
    anchor=dict(MY_percent=100*ref_organic_product/organic,
                HHV_MJ_kg=target['HHV_MJ_kg']*ref_total/ref_organic_product)
    raw={key:values[key] for key in COEFFICIENTS}
    factors={key:anchor[key]/reference[key] for key in ('MY_percent','HHV_MJ_kg')}
    for key,factor in factors.items():values[key]*=factor
    if not 0<values['MY_percent']<=100 or not isfinite(values['HHV_MJ_kg']) or values['HHV_MJ_kg']<=0:
        raise ValueError('Corrected Wang yield/HHV is nonphysical; no clipping: '+str(values))
    # EY and MCe remain published fixed-condition diagnostics, not corrected
    # output properties. Physical energy yield is calculated from system streams.
    values['food_waste_correction']=dict(source=FOOD_WASTE_SOURCE,table=6,
        target=target,organic_anchor=anchor,reference_dry_composition=FOOD_REFERENCE_DRY.copy(),
        reference_wang=reference,factors=factors,uncorrected_wang=raw,
        uncorrected_diagnostics=('EY_percent','MCe_percent'),
        normalization_extrapolated=False,mixed_waste_transfer_validated=False,
        composition_condition_interactions_fitted=False,
        calibration_scope='Published food-waste RSM plus Wang composition polynomials; no new joint experimental fit',
        basis='Food-waste condition response times relative Wang biochemical response; reference ash removed before transfer')
    return values


def predict(fractions, *, strict=True):
    """Evaluate all four Table2 polynomials; never clip nonphysical predictions."""
    unknown=set(fractions)-set(COMPONENTS)
    if unknown:raise ValueError('Unknown Wang components: '+str(sorted(unknown)))
    x=[float(fractions.get(k,0.)) for k in COMPONENTS]
    if any(not isfinite(v) or v<0 for v in x) or not isclose(sum(x),1.,abs_tol=1e-9):
        raise ValueError('Five dry component fractions must be nonnegative and sum to1')
    values={key:sum(a*v for a,v in zip(linear,x))+
        sum(b*x[i]*x[j] for b,(i,j) in zip(pair,PAIRS))
        for key,(linear,pair) in COEFFICIENTS.items()}
    physical=(0<values['MY_percent']<=100 and values['HHV_MJ_kg']>0 and
              0<=values['EY_percent']<=100 and 0<=values['MCe_percent']<100)
    if strict and not physical:
        raise ValueError('Wang polynomial is nonphysical for this composition; no clipping: '+str(values))
    return dict(values,component_fractions=dict(zip(COMPONENTS,x)),
                physically_admissible=physical,source=SOURCE,
                basis='Recovered dried material, including retained heavy oil; not newly formed carbon alone')


def map_feed(masses, extra_component_mapping=None):
    """Map only predictor identities; preserve original masses/formulas for closure.

    Extra mappings explicitly distribute nonstructural/unresolved organic mass
    among the five predictor components. They do not change the actual feed.
    """
    if any(not isfinite(v) or v<0 for v in masses.values()):
        raise ValueError('Feed masses must be finite, nonnegative kg/h')
    if set(extra_component_mapping or {}) & set((*COMPONENTS,'Water','Ash')):
        raise ValueError('Mappings cannot replace measured components, water or ash')
    mapped={k:float(masses.get(k,0.)) for k in COMPONENTS};audit={}
    for ID,mass in masses.items():
        if ID in (*COMPONENTS,'Water','Ash') or not mass:continue
        split=(extra_component_mapping or {}).get(ID)
        if split is None:
            raise ValueError('Explicit extra_component_mapping required for '+ID)
        if set(split)-set(COMPONENTS) or any(not isfinite(v) or v<0 for v in split.values()) or not isclose(sum(split.values()),1.,abs_tol=1e-9):
            raise ValueError('Each extra mapping must allocate exactly one unit of mass among Wang components')
        for target,share in split.items():mapped[target]+=mass*share
        audit[ID]=dict(split)
    total=sum(mapped.values())
    if total<=0:raise ValueError('Feed must contain organic material')
    return dict(fractions={k:v/total for k,v in mapped.items()},organic_kg_h=total,
                predictor_mapping=audit,original_feed_kg_h=dict(masses))


@dataclass(frozen=True)
class WangOptions:
    """Independent conversion assumptions; none is inferred from HHV alone.

    solid_ultimate: ash-free recovered-organic CHONS mass fractions.
    gas_carbon_fraction: fraction of incoming organic C released as CO2.
    ash_retention: incoming mineral mass retained in recovered solids.
    extra_component_mapping: explicit nonstructural/unresolved predictor proxies.
    Solid yield/HHV are extended to ash-free organic feed, with ash separate.
    Off-domain use requires explicit acknowledgement. food_waste_correction
    enables Table 6 condition-dependent MY/HHV anchors and relative Wang
    biochemical responses. reaction_heat_target_kJ_kg_dry optionally constrains
    the molecular reconciliation to a declared operating-temperature duty;
    None retains the unforced species-based duty and audits its feasible range.
    heat_network='staged' selects costed high/low feed recovery and a closed
    indirect dryer-water loop by default. 'legacy' loads the archived single
    recuperator configuration; 'existing' is its compatibility alias.
    Published vacuum-filter MCe is reported, not used to set a
    centrifuge moisture target or to size drying automatically.
    """
    solid_ultimate: dict
    gas_carbon_fraction: float
    ash_retention: float
    extra_component_mapping: dict = field(default_factory=dict)
    allow_condition_extrapolation: bool = False
    solid_density_kg_m3: float = 1500.
    solid_cp_kJ_kg_K: float = 1.5
    food_waste_correction: bool = False
    reaction_heat_target_kJ_kg_dry: float | None = None
    heat_network: str = 'staged'

    def __post_init__(self):
        if self.heat_network=='existing':object.__setattr__(self,'heat_network','legacy')
        if self.heat_network not in ('legacy','staged'):
            raise ValueError('heat_network must be staged or legacy (existing is a legacy alias)')
        if not isinstance(self.food_waste_correction,bool):
            raise ValueError('food_waste_correction must be a boolean')
        if self.food_waste_correction and not self.allow_condition_extrapolation:
            raise ValueError('Food-waste anchor requires allow_condition_extrapolation=True for transfer of Wang composition effects')
        if self.reaction_heat_target_kJ_kg_dry is not None and not isfinite(self.reaction_heat_target_kJ_kg_dry):
            raise ValueError('Reaction heat target must be finite kJ/kg dry feed')
        if set(self.solid_ultimate)-set('CHONS'):
            raise ValueError('solid_ultimate supports only CHONS')
        v=[self.solid_ultimate.get(k,0.) for k in 'CHONS']
        if any(not isfinite(x) or x<0 for x in v) or not isclose(sum(v),1.,abs_tol=1e-9) or v[0]<=0:
            raise ValueError('Ash-free solid CHONS fractions must sum to1 and contain carbon')
        for key in ('gas_carbon_fraction','ash_retention'):
            value=getattr(self,key)
            if not isfinite(value) or not 0<=value<=1:raise ValueError(key+' must be in[0,1]')
        for key in ('solid_density_kg_m3','solid_cp_kJ_kg_K'):
            if not isfinite(getattr(self,key)) or getattr(self,key)<=0:raise ValueError(key+' must be positive')


def check_conditions(config, options, *, actual_solids=None):
    """Return reference deviations; require explicit opt-in for extrapolation."""
    actual=dict(temperature_k=config.temperature_k,residence_time_h=config.residence_time_h,
                slurry_solids=config.slurry_solids if actual_solids is None else actual_solids)
    differences={key:dict(actual=actual[key],reference=value) for key,value in REFERENCE_CONDITIONS.items()
                 if not isclose(actual[key],value,rel_tol=0.,abs_tol=1e-7)}
    if differences and not options.allow_condition_extrapolation:
        raise ValueError('Wang conditions are220C,2h,20g feed/200g water; explicitly acknowledge extrapolation: '+str(differences))
    return dict(actual=actual,reference=dict(REFERENCE_CONDITIONS),deviations=differences,
                condition_extrapolation=bool(differences),temperature_time_predictive=False,
                empirical_time_solids_correction=options.food_waste_correction)


def reconcile(feed, out, config, options, prediction):
    """Apply recovered-solid mass/HHV targets and solve remaining CHONS.

    CO2-C fraction and solid ultimate analysis are explicit assumptions.
    Aqueous acids/phenol/glucose/ethanol, ammonia and sulfide close residual elements;
    they are representative inventory species, not predicted speciation.
    """
    import numpy as np
    from scipy.optimize import linprog
    from .chemicals import elements,atom_vector
    fractions=options.extra_component_mapping
    masses={c.ID:float(feed.imass[c.ID]) for c in feed.chemicals if feed.imass[c.ID]}
    mapped=map_feed(masses,fractions)
    condition=check_conditions(config,options,actual_solids=(feed.F_mass-feed.imass['Water'])/feed.F_mass)
    local=predict_at_conditions(mapped['fractions'],config,options,
        actual_solids=(feed.F_mass-feed.imass['Water'])/feed.F_mass)
    if any(abs(local[key]-prediction[key])>1e-7 for key in ('MY_percent','HHV_MJ_kg')):
        raise ValueError('Feed/recycle composition or conditions changed; rebuild the Wang thermo and system')
    out.empty();out.T=config.temperature_k;out.P=feed.P;out.phase='l'
    solid=mapped['organic_kg_h']*local['MY_percent']/100
    out.imass['HydrocharA']=solid
    out.imass['Ash']=float(feed.imass['Ash'])*options.ash_retention
    out.imass['WangDissolvedAsh']=float(feed.imass['Ash'])-out.imass['Ash']
    atoms=elements(feed);remaining=atoms-elements(out)
    if np.min(remaining)<-1e-8:
        raise ValueError('Assumed solid ultimate analysis exceeds available feed elements')
    names=('AceticAcid','Phenol','Glucose','WangEthanol','WangAmmonia','WangSulfide','CO2','Water')
    matrix=np.stack([atom_vector(feed.chemicals[k]) for k in names],axis=1)
    gas_C=atoms[0]*options.gas_carbon_fraction
    gas_row=np.zeros(len(names));gas_row[names.index('CO2')]=1.
    rows=np.vstack((matrix,gas_row))
    rhs=np.r_[remaining,gas_C]
    from .native import enthalpy
    probe=out.copy();probe.empty()
    heat_coefficients=[]
    for name in names:
        probe.empty();probe.imol[name]=1.
        heat_coefficients.append(enthalpy(probe))
    heat_coefficients=np.asarray(heat_coefficients)
    fixed_heat=enthalpy(out)-enthalpy(feed)
    dry=feed.F_mass-float(feed.imass['Water'])
    extrema=[linprog(sign*heat_coefficients,A_eq=rows,b_eq=rhs,
        bounds=(0,None),method='highs') for sign in (1.,-1.)]
    if any(not item.success for item in extrema):
        raise ValueError('Wang targets and imposed CHONS/CO2 split are infeasible')
    feasible=[float((fixed_heat+heat_coefficients@item.x)/dry) for item in extrema]
    target=options.reaction_heat_target_kJ_kg_dry
    if target is not None:
        if not feasible[0]-1e-5<=target<=feasible[1]+1e-5:
            raise ValueError('Reaction heat target is outside the CHONS/species-feasible range [kJ/kg dry]: '+str(feasible))
        scale=max(1.,float(np.max(abs(heat_coefficients))))
        rows=np.vstack((rows,heat_coefficients/scale))
        rhs=np.r_[rhs,(target*dry-fixed_heat)/scale]
    # Linear objective is a declared representative-speciation choice, NOT a
    # Wang correlation. Prefer acetic acid, then phenol, glucose, ethanol; conserve
    # CHONS and fix CO2 carbon. Water may be generated or consumed.
    result=linprog([0.,.1,.2,.3,0.,0.,0.,0.],A_eq=rows,b_eq=rhs,
        bounds=(0,None),method='highs')
    if not result.success:
        raise ValueError('Wang mass target / assumed CHONS / gas split are infeasible; no yield relaxation: '+result.message)
    for name,value in zip(names,result.x):out.imol[name]=float(value)
    error=elements(out)-atoms
    if np.max(np.abs(error))>max(1.,float(np.max(abs(atoms))))*2e-8:
        raise ArithmeticError('Wang CHONS reconciliation failed')
    carbon=float(out.imol['HydrocharA'])*out.chemicals.HydrocharA.atoms['C']
    realized_heat=(enthalpy(out)-enthalpy(feed))/dry
    if target is not None and abs(realized_heat-target)>1e-4:
        raise ArithmeticError('Reaction energy constraint failed')
    # https://doi.org/10.3390/en10020211 Appendix A.5: zero reaction
    # heat conservative case and -500 kJ/kg dry poplar-based sensitivity.
    # These are plausibility benchmarks, not calorimetry for mixed wet wastes.
    heat_audit=dict(realized_kJ_kg_dry=float(realized_heat),
        feasible_species_range_kJ_kg_dry=feasible,target_kJ_kg_dry=target,
        benchmark_kJ_kg_dry=[-500.,0.],benchmark_source='https://doi.org/10.3390/en10020211',
        within_benchmark=bool(-500.-1e-5<=realized_heat<=1e-5),
        experimentally_validated=False,
        basis='Operating-temperature enthalpy difference; explicit CHONS and species, no added empirical reaction heat')
    # Compatibility fields support the common physical audit. New-char mass
    # is not resolved by a recovered-solid-yield regression.
    return dict(model='wang_2022_mixture_yield',prediction=local,conditions=condition,
        mapped_feed=mapped,assumptions=asdict(options),source=SOURCE,
        target_char_C_kmol_h=carbon,realized_char_C_kmol_h=carbon,
        new_char_organic_kg_h=0.,new_char_formation_resolved=False,
        recovered_organic_solid_kg_h=solid,CHONS_residual_kmol_h=error.tolist(),
        recovered_solid_includes_unreacted_and_retained_oil=True,
        speciation_basis='Conditional representative aqueous closure and imposed CO2-C fraction; no H2 closure gas',
        remaining_speciation_kmol_h=dict(zip(names,map(float,result.x))),reaction_heat_audit=heat_audit)


def assess_heat_network(result):
    """Return an ideal shifted-temperature heat-cascade target, not free heat.

    Existing recuperator segments are included exactly once. Piecewise sensible
    enthalpies use the system thermo; dryer evaporation and reaction duties
    are isothermal loads. Existing approach temperature is retained. No HEN
    capital, utility offsets, or stream changes are booked from this estimate.
    """
    from .native import sensible_h
    def unit(name):
        return next(u for u in result.native_system.units if u.ID.endswith('_'+name))
    segments=[];point_loads=[]
    shift=result.config.exchanger_approach_k/2
    def sensible(stream,Tin,Tout):
        if abs(Tout-Tin)<1e-7:return
        hot=Tout<Tin
        ts=[Tin+(Tout-Tin)*i/24 for i in range(25)]
        for a,b in zip(ts[:-1],ts[1:]):
            q=abs(sensible_h(stream,b)-sensible_h(stream,a))/1000
            offset=-shift if hot else shift
            segments.append((min(a,b)+offset,max(a,b)+offset,q*(1 if hot else -1)))
    hx=unit('heat_recovery')
    for inlet,outlet in zip(hx.ins,hx.outs):sensible(inlet,inlet.T,outlet.T)
    for name in ('trim_heater','slurry_cooler','product_cooler','vapor_condenser'):
        u=unit(name);sensible(u.ins[0],u.ins[0].T,u.outs[0].T)
    dryer=unit('hydrochar_dryer');cake=dryer.ins[0]
    sensible_duty=(sensible_h(cake,373.15)-sensible_h(cake))/1000
    sensible(cake,cake.T,373.15)
    drying_duty=sum(h.duty for h in dryer.heat_utilities)/1000
    residual=drying_duty-sensible_duty
    point_loads.append((373.15+(shift if residual>0 else -shift),-residual))
    reactor=unit('HTC_reactor');duty=sum(h.duty for h in reactor.heat_utilities)/1000
    point_loads.append((result.config.temperature_k+(shift if duty>0 else -shift),-duty))
    nodes=sorted({t for lo,hi,_ in segments for t in (lo,hi)}|
                 {t for t,_ in point_loads},reverse=True)
    cascade=0.;minimum=0.
    for i,T in enumerate(nodes):
        cascade+=sum(q for t,q in point_loads if t==T)
        minimum=min(minimum,cascade)
        if i+1==len(nodes):break
        low=nodes[i+1]
        cascade+=sum(q*max(0.,min(T,hi)-max(low,lo))/(hi-lo) for lo,hi,q in segments)
        minimum=min(minimum,cascade)
    hot=max(0.,-minimum)
    existing=result.inventory_annual['heat_import_mj']/result.hours
    return dict(existing_recovered_MJ_h=result.design['heat_recovered_mj_h'],
        existing_external_heat_MJ_h=existing,ideal_minimum_external_heat_MJ_h=hot,
        potential_additional_recovery_MJ_h=max(0.,existing-hot),
        minimum_approach_K=result.config.exchanger_approach_k,
        estimated_savings_applied=False,
        basis='Ideal heat cascade with 24 sensible intervals per stream; excludes fouling, pressure-drop and new-HEN capital; existing 155 C preheater cap is not enforced in this ideal network target')


def default_options():
    """Screening assumptions for the condition-anchored default Wang system."""
    # https://doi.org/10.3390/en15155342 Tables 1 and 6; composition transfer
    # https://doi.org/10.1016/j.renene.2021.11.001 Table 2. CHONS, CO2-C=2%,
    # mineral retention=90% and predictor mappings are explicit screening
    # assumptions, not measured mixed-waste conversion or mineral speciation.
    return WangOptions(solid_ultimate=dict(C=.60,H=.06,O=.29,N=.05),
        gas_carbon_fraction=.02,ash_retention=.90,
        extra_component_mapping={'NonstructuralCarbohydrates':{'Cellulose':1.},
                                 'UnresolvedOrganics':{'Lignin':1.}},
        allow_condition_extrapolation=True,food_waste_correction=True)


def create_system(*args, wang_options=None, **kwargs):
    """Build the ordinary HTC equipment system with an isolated Wang conversion.

    All equipment, financial/LCA settings and operating schedules are reused.
    Reactor volume and duties use the actual explicit config and new streams.
    The shared equipment body and all module globals remain isolated.
    """
    from . import system as base
    from . import units as units_module
    from . import chemicals as chem_module
    from .feedstock_basis import FeedBasis,blend_feeds,characterize_feed
    from .process_settings import HTCConfig
    from .._thermal_chemistry import pseudo,empirical_formula,ATOMIC
    import numpy as np
    import thermosteam as tmo
    options=default_options() if wang_options is None else (wang_options if isinstance(wang_options,WangOptions) else WangOptions(**wang_options))
    c=kwargs.get('config') or HTCConfig()
    check_conditions(c,options)
    recipe=kwargs.get('recipe');feed=kwargs.get('feedstock','food');feed_options=kwargs.get('feed_options')
    if recipe is not None:
        basis=blend_feeds(recipe,basis=kwargs.get('blend_basis','wet'),options=feed_options)
    elif isinstance(feed,FeedBasis):basis=feed
    else:basis=characterize_feed(feed,**(feed_options or {}))
    mapped=map_feed(basis.wet_composition,options.extra_component_mapping)
    prediction=predict_at_conditions(mapped['fractions'],c,options)

    def local_thermo(basis):
        original=chem_module.create_thermo(basis)
        formula=empirical_formula(np.array([options.solid_ultimate.get(e,0.) for e in 'CHONS'])/ATOMIC)
        solid=pseudo('HydrocharA',formula,'s',options.solid_density_kg_m3,cp=options.solid_cp_kJ_kg_K)
        # Organic HHV target: Wang Table 2 or food-waste-anchored response.
        # Retain ash separately and derive Hf consistently; never add a
        # second empirical reaction-heat allowance to this enthalpy ledger.
        # https://doi.org/10.1016/j.renene.2021.11.001 Table 2
        # https://doi.org/10.3390/en15155342 Tables 1 and 6
        heat=prediction['HHV_MJ_kg']*1000*solid.MW
        solid.Hf+=heat-solid.HHV;solid.HHV=heat
        solid.LHV=max(heat-solid.atoms.get('H',0.)/2*44010.,0.)
        nitrogen=pseudo('WangAmmonia',original.chemicals.NH3.formula,'l',997.,cp=4.18)
        sulfur=pseudo('WangSulfide',original.chemicals.H2S.formula,'l',997.,cp=4.18)
        # Dissolved-residual inventory surrogates: no acid/base or electrolyte
        # speciation. Use standard gas formation enthalpies as a screening
        # reference; no unverified heat of dissolution is added.
        for item,gas_name in ((nitrogen,'NH3'),(sulfur,'H2S')):
            source=original.chemicals[gas_name]
            item.Hf=source.Hf;item.HHV=source.HHV;item.LHV=source.LHV
        mineral=tmo.Chemical.blank('WangDissolvedAsh',MW=1.,phase='l');mineral.default()
        mineral.V.add_model(1/2500000.,top_priority=True)
        mineral.Cn.add_model(.8,top_priority=True);mineral.Hf=mineral.HHV=mineral.LHV=0.
        ethanol=tmo.Chemical('WangEthanol',search_ID='64-17-5',phase='l');ethanol.default()
        chems=tmo.Chemicals([solid if ch.ID=='HydrocharA' else ch for ch in original.chemicals]+
                            [nitrogen,sulfur,mineral,ethanol]);chems.compile()
        return tmo.Thermo(chems,cache=True)

    class WangReactor(base.HTCReactor):
        def _run(self):
            self.conversion_audit=reconcile(self.ins[0],self.outs[0],self.config,options,prediction)
            self.outs[0].P=self.pressure_pa

    # Reuse the centrifuge algorithm with additional dissolved inventories;
    # edit only the per-factory function namespace, never units_module.AQ_IDS.
    dewater_run=FunctionType(units_module.Dewatering._run.__code__,
        dict(units_module.Dewatering._run.__globals__,AQ_IDS=(*chem_module.AQ_IDS,
             'WangAmmonia','WangSulfide','WangDissolvedAsh','WangEthanol')),
        name='_run',closure=units_module.Dewatering._run.__closure__)
    class WangDewatering(units_module.Dewatering):
        _run=dewater_run

    equipment_factory=base._build_equipment_system
    globals_=dict(equipment_factory.__globals__,create_thermo=local_thermo,
                  HTCReactor=WangReactor,Dewatering=WangDewatering)
    network_holder={}
    if options.heat_network=='staged':
        from .heat_network import StagedHeatNetwork
        network_class=StagedHeatNetwork
    else:
        from .legacy.heat_network import LegacyHeatNetwork
        network_class=LegacyHeatNetwork
    def network_builder(*args):
        network_holder['network']=network=network_class(*args)
        return network
    globals_['_wang_heat_network_builder']=network_builder
    factory=FunctionType(equipment_factory.__code__,globals_,name='create_wang_system',
                         argdefs=equipment_factory.__defaults__,closure=equipment_factory.__closure__)
    factory.__kwdefaults__=equipment_factory.__kwdefaults__.copy()
    # Reuse the shared construction body with local conversion, thermo,
    # aqueous adapters and the selected heat-network builder.
    result=factory(*args,**kwargs)
    result.notes[:4]=[
        'Wang Table2 solid-property correlations reproduced; mixed-waste phase partitioning remains conditional.',
        'Recovered solid includes retained oil and surviving organics; newly formed char is not independently quantified.',
        'Extra-organic mapping, solid CHONS, CO2 fraction and ash retention are explicit assumptions.',
        'Organic-basis extension separates ash; predicted vacuum-filter MCe does not replace centrifuge cake moisture.',
        'Density/Cp and dissolved nitrogen/sulfur thermodynamics are screening proxies; aqueous speciation is not predicted.',
    ]
    result.design.update(scenario='wang_2022_mixture_yield',yield_model='wang',
        correlation_reproduction_verified=True,published_model_reproduced=False,comparison_ready=False,
        wang_prediction=prediction,wang_options=asdict(options),
        residence_interpretation=('Equipment holding time and optional empirical food-waste MY/HHV correction; not kinetic conversion'
            if options.food_waste_correction else
            'Explicit equipment holding time; fixed-condition yield correlation, no kinetic time dependence'))
    if options.food_waste_correction:
        result.notes.append('Food-waste Tables 1 and 6 anchor MY/HHV at actual conditions; relative Wang biochemical response transfers composition effects; unassigned reference organics use the cellulose predictor; mixed-waste validation remains incomplete.')
    result.design['reaction_heat_audit']=result.design['conversion']['reaction_heat_audit']
    result.design['heat_network']=options.heat_network
    if options.heat_network=='staged':
        result.design['staged_heat_network']=network_holder['network'].audit()
        result.design['heat_network_assessment']=dict(
            existing_recovered_MJ_h=result.design['heat_recovered_mj_h'],
            existing_external_heat_MJ_h=result.inventory_annual['heat_import_mj']/result.hours,
            estimated_savings_applied=False,
            basis='Explicit connected exchangers and circulating-water loop; actual duties/capital booked; no ideal heat-cascade savings applied')
    else:result.design['heat_network_assessment']=assess_heat_network(result)
    result.design['validation']=review_system(result)
    return result


def review_system(result):
    """Retain the common balance/cost checks with recovered-solid terminology."""
    import numpy as np
    from .validation import review_system as original
    from .._transport import physical_inputs,physical_feeds
    review=original(result)
    # Dissolved minerals and captured ash are two phases of one inert ledger.
    # The unchanged K23 audit tracks only Ash; include both for Wang.
    for row,unit in zip(review['unit_balances'],result.native_system.units):
        ins=physical_inputs(unit);mi=sum(s.F_mass for s in ins)
        row['ash_residual_kg_h']+=float(sum(s.imass['WangDissolvedAsh'] for s in unit.outs)-
                                      sum(s.imass['WangDissolvedAsh'] for s in ins))
        passed=(abs(row['mass_residual_kg_h'])<=max(1e-5,mi*2e-8) and
                np.max(np.abs(row['CHONS_residual_kmol_h']))<=max(1e-7,mi*1e-8) and
                abs(row['ash_residual_kg_h'])<=max(1e-6,mi*1e-9))
        row['material_passed']=bool(passed)
        failure=unit.ID+': material/element balance'
        if passed and failure in review['failures']:review['failures'].remove(failure)
        if not passed and failure not in review['failures']:review['failures'].append(failure)
    minerals=lambda streams:sum(float(s.imass['Ash']+s.imass['WangDissolvedAsh']) for s in streams)
    residual=minerals(result.native_system.products)-minerals(physical_feeds(result.native_system))
    if abs(residual)>max(1e-6,result.design['incoming_dry_kg_h']*1e-9):review['failures'].append('Overall mineral balance')
    review['overall_mineral_residual_kg_h']=residual
    review['numerical_checks_passed']=not review['failures']
    review.pop('new_char_organic_yield_kg_kg_dry_feed',None)
    review.update(new_char_organic_yield_kg_kg_dry_feed=None,
        recovered_organic_solid_yield_kg_kg_dry_feed=
            result.design['conversion']['recovered_organic_solid_kg_h']/result.design['incoming_dry_kg_h'],
        missing_kinetics=('Wang plus empirical food-waste time/solids correction; no kinetics'
            if result.design['wang_options']['food_waste_correction'] else
            'Wang is a fixed-condition mixture correlation; no time/temperature kinetics'),
        economic_interpretation='Conditional Wang conversion plus common equipment/TEA; mixed-waste calibration incomplete')
    return review


def analyze(result, *, native_system=None, return_tea=False):
    """Reuse common TEA with Wang-specific scientific readiness reporting."""
    from .._thermal_system import ThermalResult
    from ..htg.tea import cashflow_irr
    review=review_system(result)
    if not review['numerical_checks_passed']:
        raise ValueError('Wang HTC physical checks failed: '+str(review['failures']))
    data,tea=ThermalResult.tea(result,native_system=native_system,return_tea=True)
    irr,status=cashflow_irr(tea)
    data.update(IRR=irr,IRR_status=status,validation=review,comparison_ready=False,
        published_model_reproduced=False,incentives_usd_year=0.,
        product_kg_year=review['collected_product_kg_h']*result.hours,
        product_revenue_usd_year=result.revenues['hydrochar'],
        yield_dry_product_kg_kg_dry_feed=review['yield_dry_product_kg_kg_dry_feed'],
        economic_interpretation=review['economic_interpretation'],
        yield_model='wang',wang_prediction=result.design['wang_prediction'],
        labor_basis='Shared Economics labor_usd_year*(1+labor_burden)')
    return (data,tea) if return_tea else data
