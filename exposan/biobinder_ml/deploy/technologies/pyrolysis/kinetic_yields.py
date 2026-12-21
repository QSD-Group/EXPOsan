# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Optional component kinetics and molecular closure for the existing flowsheet.

``create_system(..., yield_model='pnnl'|'kinetic', recipe=...)`` selects the
conversion layer. Existing source modules, global factories, equipment models,
and the caller's common feed are never modified. The kinetic calculation uses
reference-component mass yields, reconciled to the common feed's exact CHONS.
It is a hybrid screening model, not a validated wet-waste mechanism.
"""
from dataclasses import dataclass, asdict
from types import FunctionType
import math
import numpy as np
from scipy.linalg import expm, qr
from .conversion import GASES, mass_elements, _fit
from .appendix_f import RAW_IDS
from .._thermal_chemistry import FEED_FORMULAS, ELEMENTS

BIOMASS_SOURCE = 'https://doi.org/10.1016/j.jaap.2018.06.022'
ALGAE_SOURCE = 'https://doi.org/10.1016/j.jaap.2017.08.007'
ORNL_SOURCE = 'https://info.ornl.gov/sites/publications/Files/Pub170923.pdf'
PINNED_SOURCE = 'https://github.com/wigging/batch-cstr-pyrolysis/tree/76411a8818c4b7b9d40ce32ca0da700984cc23c1'

# ORNL/TM-2021/2335 Tables 9-10: atoms and first-order reactions; E in cal/mol.
# https://info.ornl.gov/sites/publications/Files/Pub170923.pdf
# Pinned softwood transcription supplies identities and balanced stoichiometry.
# https://github.com/wigging/batch-cstr-pyrolysis/blob/76411a8818c4b7b9d40ce32ca0da700984cc23c1/data/debiagi_sw.cti
BIOMASS_SPECIES = {'CELL': {'C': 6.0, 'H': 10.0, 'O': 5.0},
 'CELLA': {'C': 6.0, 'H': 10.0, 'O': 5.0},
 'CH2OHCHO': {'C': 2.0, 'H': 4.0, 'O': 2.0},
 'CHOCHO': {'C': 2.0, 'H': 2.0, 'O': 2.0},
 'CH3CHO': {'C': 2.0, 'H': 4.0, 'O': 1.0},
 'C6H6O3': {'C': 6.0, 'H': 6.0, 'O': 3.0},
 'C2H5CHO': {'C': 3.0, 'H': 6.0, 'O': 1.0},
 'CH3OH': {'C': 1.0, 'H': 4.0, 'O': 1.0},
 'CH2O': {'C': 1.0, 'H': 2.0, 'O': 1.0},
 'CO': {'C': 1.0, 'O': 1.0},
 'GCO': {'C': 1.0, 'O': 1.0},
 'CO2': {'C': 1.0, 'O': 2.0},
 'H2': {'H': 2.0},
 'H2O': {'H': 2.0, 'O': 1.0},
 'GCH2O': {'C': 1.0, 'H': 2.0, 'O': 1.0},
 'HCOOH': {'C': 1.0, 'H': 2.0, 'O': 2.0},
 'CH2OHCH2CHO': {'C': 3.0, 'H': 6.0, 'O': 2.0},
 'CH4': {'C': 1.0, 'H': 4.0},
 'GH2': {'H': 2.0},
 'CHAR': {'C': 1.0},
 'C6H10O5': {'C': 6.0, 'H': 10.0, 'O': 5.0},
 'GCOH2': {'C': 1.0, 'H': 2.0, 'O': 1.0},
 'GMSW': {'C': 5.0, 'H': 8.0, 'O': 4.0},
 'HCE1': {'C': 5.0, 'H': 8.0, 'O': 4.0},
 'HCE2': {'C': 5.0, 'H': 8.0, 'O': 4.0},
 'C5H8O4': {'C': 5.0, 'H': 8.0, 'O': 4.0},
 'FURFURAL': {'C': 5.0, 'H': 4.0, 'O': 2.0},
 'GCO2': {'C': 1.0, 'O': 2.0},
 'GCH4': {'C': 1.0, 'H': 4.0},
 'C2H4': {'C': 2.0, 'H': 4.0},
 'GC2H4': {'C': 2.0, 'H': 4.0},
 'GC2H6': {'C': 2.0, 'H': 6.0},
 'C2H5OH': {'C': 2.0, 'H': 6.0, 'O': 1.0},
 'CH3CO2H': {'C': 2.0, 'H': 4.0, 'O': 2.0},
 'GCH3OH': {'C': 1.0, 'H': 4.0, 'O': 1.0},
 'LIGH': {'C': 22.0, 'H': 28.0, 'O': 9.0},
 'LIGOH': {'C': 19.0, 'H': 22.0, 'O': 8.0},
 'C2H6': {'C': 2.0, 'H': 6.0},
 'LIGO': {'C': 20.0, 'H': 22.0, 'O': 10.0},
 'LIGC': {'C': 15.0, 'H': 14.0, 'O': 4.0},
 'LIGCC': {'C': 15.0, 'H': 14.0, 'O': 4.0},
 'VANILLIN': {'C': 8.0, 'H': 8.0, 'O': 3.0},
 'C6H5OCH3': {'C': 7.0, 'H': 8.0, 'O': 1.0},
 'CRESOL': {'C': 7.0, 'H': 8.0, 'O': 1.0},
 'LIG': {'C': 11.0, 'H': 12.0, 'O': 4.0},
 'C24H28O4': {'C': 24.0, 'H': 28.0, 'O': 4.0},
 'C2H3CHO': {'C': 3.0, 'H': 4.0, 'O': 1.0},
 'TGL': {'C': 57.0, 'H': 100.0, 'O': 7.0},
 'MLINO': {'C': 19.0, 'H': 34.0, 'O': 2.0},
 'U2ME12': {'C': 13.0, 'H': 22.0, 'O': 2.0},
 'TANN': {'C': 15.0, 'H': 12.0, 'O': 7.0},
 'C6H5OH': {'C': 6.0, 'H': 6.0, 'O': 1.0},
 'GC6H5OH': {'C': 6.0, 'H': 6.0, 'O': 1.0},
 'ITANN': {'C': 8.0, 'H': 4.0, 'O': 4.0},
 'ACQUA': {'H': 2.0, 'O': 1.0}}
# Table9 takes precedence for reaction17 A=.083 (repository830), and
# reaction31 A=1e8 (repository1.8e8); no guessed correction is hidden.
BIOMASS_REACTIONS = (('CELL => CELLA', (150000000000000.0, 0, 47000)),
 ('CELLA => 0.40 CH2OHCHO + 0.03 CHOCHO + 0.17 CH3CHO + 0.25 C6H6O3 + 0.35 C2H5CHO + 0.20 CH3OH + 0.15 CH2O '
  '+ 0.49 CO + 0.05 GCO + 0.43 CO2 + 0.13 H2 + 0.93 H2O + 0.05 GCH2O + 0.02 HCOOH + 0.05 CH2OHCH2CHO + 0.05 '
  'CH4 + 0.1 GH2 + 0.66 CHAR',
  (2500000.0, 0, 19100)),
 ('CELLA => C6H10O5', (3.3, 1, 10000)),
 ('CELL => 4.45 H2O + 5.45 CHAR + 0.12 GCOH2 + 0.18 GCH2O + 0.25 GCO + 0.125 GH2 + 0.125 H2',
  (90000000.0, 0, 31000)),
 ('GMSW => 0.70 HCE1 + 0.30 HCE2', (10000000000.0, 0, 31000)),
 ('HCE1 => 0.25 C5H8O4 + 0.25 C6H10O5 + 0.16 FURFURAL + 0.13 C6H6O3 + 0.09 CO2 + 0.1 CH4 + 0.54 H2O + 0.06 '
  'CH2OHCH2CHO + 0.1 CHOCHO + 0.02 H2 + 0.1 CHAR',
  (16.0, 1, 12900)),
 ('HCE1 => 0.4 H2O + 0.39 CO2 + 0.05 HCOOH + 0.49 CO + 0.01 GCO + 0.51 GCO2 + 0.05 GH2 + 0.4 CH2O + 0.43 '
  'GCH2O + 0.3 CH4 + 0.325 GCH4 + 0.1 C2H4 + 0.075 GC2H4 + 0.975 CHAR + 0.37 GCOH2 + 0.1 H2 + 0.2 GC2H6',
  (0.003, 1, 3600)),
 ('HCE2 => 0.3 CO + 0.5125 CO2 + 0.1895 CH4 + 0.5505 H2 + 0.056 H2O + 0.049 C2H5OH + 0.035 CH2OHCHO + 0.105 '
  'CH3CO2H + 0.0175 HCOOH + 0.145 FURFURAL + 0.05 GCH4 + 0.105 GCH3OH + 0.1 GC2H4 + 0.45 GCO2 + 0.18 GCH2O + '
  '0.7125 CHAR + 0.21 GH2 + 0.78 GCOH2 + 0.2 GC2H6',
  (7000000000.0, 0, 30500)),
 ('LIGH => LIGOH + 0.5 C2H5CHO + 0.4 C2H4 + 0.2 CH2OHCHO + 0.1 CO + 0.1 C2H6', (6700000000000.0, 0, 37500)),
 ('LIGO => LIGOH + CO2', (330000000.0, 0, 25500)),
 ('LIGC => 0.35 LIGCC + 0.1 VANILLIN + 0.1 C6H5OCH3 + 0.27 C2H4 + H2O + 0.17 GCH2O + 0.4 GCOH2 + 0.22 CH2O + '
  '0.21 CO + 0.1 CO2 + 0.36 GCH4 + 5.85 CHAR + 0.2 GC2H6 + 0.1 GH2',
  (100000000000.0, 0, 37200)),
 ('LIGCC => 0.25 VANILLIN + 0.15 CRESOL + 0.15 C6H5OCH3 + 0.35 CH2OHCHO + 0.7 H2O + 0.45 CH4 + 0.3 C2H4 + '
  '0.7 H2 + 1.15 CO + 0.4 GCO + 6.80 CHAR + 0.4 C2H6',
  (10000.0, 0, 24800)),
 ('LIGOH => 0.9 LIG + H2O + 0.1 CH4 + 0.6 CH3OH + 0.3 GCH3OH + 0.05 CO2 + 0.65 CO + 0.6 GCO + 0.05 HCOOH + '
  '0.45 GCH2O + 0.40 GCOH2 + 0.25 GCH4 + 0.1 GC2H4 + 0.15 GC2H6 + 4.25 CHAR + 0.025 C24H28O4 + 0.1 C2H3CHO',
  (150000000.0, 0, 30000)),
 ('LIG => VANILLIN + 0.1 C6H5OCH3 + 0.5 C2H4 + 0.6 CO + 0.3 CH3CHO + 0.1 CHAR', (4.0, 1, 12000)),
 ('LIG => 0.6 H2O + 0.3 CO + 0.1 CO2 + 0.2 CH4 + 0.4 CH2O + 0.2 GCO + 0.4 GCH4 + 0.5 GC2H4 + 0.4 GCH3OH + '
  '1.25 GCH2O + 0.65 GCOH2 + 6.1 CHAR + 0.1 GH2',
  (0.083, 1, 8000)),
 ('LIG => 0.6 H2O + 2.6 CO + 0.6 CH4 + 0.4 CH2O + 0.75 C2H4 + 0.4 CH3OH + 4.5 CHAR + 0.5 C2H6',
  (1500000000.0, 0, 31500)),
 ('TGL => C2H3CHO + 2.5 MLINO + 0.5 U2ME12', (7000000000000.0, 0, 45700)),
 ('TANN => 0.85 C6H5OH + 0.15 GC6H5OH + GCO + H2O + ITANN', (20.0, 0, 10000)),
 ('ITANN => 5 CHAR + 2 CO + H2O + 0.55 GCH2O + 0.45 GCOH2', (1000.0, 0, 25000)),
 ('GCO2 => CO2', (1000000.0, 0, 24500)),
 ('GCO => CO', (5000000000000.0, 0, 52500)),
 ('GCH3OH => CH3OH', (2000000000000.0, 0, 50000)),
 ('GCH2O => 0.8 CHAR + 0.8 H2O + 0.2 CO + 0.2 H2', (60000000000.0, 0, 50000)),
 ('GC2H6 => C2H6', (100000000000.0, 0, 52000)),
 ('GCH4 => CH4', (100000000000.0, 0, 53000)),
 ('GC2H4 => C2H4', (100000000000.0, 0, 54000)),
 ('GC6H5OH => C6H5OH', (1500000000000.0, 0, 55000)),
 ('GCOH2 => 0.2 CHAR + 0.2 H2O + 0.8 CO + 0.8 H2', (1000000000.0, 0, 59000)),
 ('GH2 => H2', (100000000.0, 0, 70000)),
 ('ACQUA => H2O', (1.0, 1, 8000)))

# Debiagi 2017 Appendix A, Tables A1-A2. Distinct AL_ identities prevent
# accidental merging of the 2017 and 2018 metaplastic-release mechanisms.
# https://doi.org/10.1016/j.jaap.2017.08.007
ALGAE_FORMULAS = {
    'PROTO':'C250H500O200N72','PROTH':'C400H900O150N86','PROTC':'C500H450O65N80',
    'PROTOH':'C45H70O25N10','PROTCC':'C90H70O3N15',
    'SUGAR':'C6H8O6','SUGAR1':'C6H8O6','SUGAR2':'C6H8O6',
    'LIPID':'C18H32O2','HLIPID':'C18H32O2','FFA':'C18H32O2',
    'TARO1':'C6H8O6','TARO2':'C5H6O3','TARO3':'C10H26O9','TARN':'C13H15O3N4',
    'CHAR':'C','CHARN':'N','C6H6':'C6H6','H2O':'H2O','NH3':'NH3','NO':'NO',
    'HCN':'HCN','CO':'CO','CO2':'CO2','H2':'H2','CH4':'CH4','C2H4':'C2H4',
    'GNH3':'NH3','GHCN':'HCN','GCO':'CO','GCO2':'CO2',
    'GCOH2':'CH2O','GH2':'H2','GCH4':'CH4','GC2H4':'C2H4',
}
# A1 prints .10*10^05=1e4 s^-1, not 1e5 s^-1. The numerical Ea in
# kcal/kmol equals cal/mol; R=1.98720425864 cal/(mol K) avoids a factor1000.
# Appendix A2 PROTCC formula closes A1; the main-text alternative does not.
ALGAE_REACTIONS = (
 ('PROTO => 2.5 PROTOH + 0.6 PROTCC + 25 NH3 + 9 NO + TARN + 12.75 C2H4 + 37.3 CO + 7.7 CO2 + 71 H2O',(1e4,0,15500)),
 ('PROTH => 5 PROTOH + 27 NH3 + 7 HCN + 0.5 TARN + 20.75 GH2 + 21.5 CH4 + 70 C2H4 + 23.5 H2O',(1e4,0,15500)),
 ('PROTC => 4.5 PROTCC + 7.5 HCN + 2 NH3 + 0.5 TARN + 29 CO + NO + 23.5 C2H4 + 5 CO2 + 10 H2O',(1e4,0,15500)),
 ('PROTOH => 27.5 CHAR + 2 CHARN + 0.5 TARN + 1.0833333333333333 C6H6 + 3 GNH3 + 3 GHCN + 1.5 GCO + 22 H2O',(1e3,0,15000)),
 ('PROTCC => 42.75 CHAR + 2 CHARN + 0.5 TARN + 3.5 C6H6 + NH3 + 10 GHCN + 3.375 C2H4 + 3 CH4 + 1.5 H2O',(1e3,0,15000)),
 ('SUGAR => 0.47 SUGAR1 + 0.53 SUGAR2',(8e9,0,26000)),
 ('SUGAR1 => 0.6 TARO1 + 0.4 TARO2 + 0.4 GCO2 + 0.4 H2O',(1.5e4,0,16000)),
 ('SUGAR2 => 1.6 CHAR + 0.25 GCH4 + 0.1 GC2H4 + 0.73 GCOH2 + 0.62 GCO + 1.3 GCO2 + 0.13 TARO3 + 0.88 H2O',(20.,0,20000)),
 ('LIPID => 0.75 FFA + 0.25 HLIPID',(800.,0,18000)),
 ('HLIPID => 9 CHAR + 2 GCOH2 + 6 GH2 + 3 GC2H4 + GCH4',(7e11,0,49700)),
 ('GNH3 => NH3',(5.5,0,13500)),('GHCN => HCN',(5.5,0,13500)),
 ('GCO2 => CO2',(1e6,0,25000)),('GCO => CO',(5e12,0,50000)),
 ('GCOH2 => CO + H2',(1.5e12,0,71000)),('GH2 => H2',(5e11,0,75000)),
 ('GCH4 => CH4',(5e12,0,71500)),('GC2H4 => C2H4',(5e12,0,71500)),
)


@dataclass(frozen=True)
class KineticConfig:
    """Independent conversion assumptions; process/economic settings stay fixed."""
    # ORNL section4.2: 773.15 K batch benchmark held20s; a screening solid
    # reaction time, separate from the existing PNNL2s vapor-sizing basis.
    # https://info.ornl.gov/sites/publications/Files/Pub170923.pdf
    solid_residence_time_s: float = 20.
    hemicellulose_type: str = 'grass'
    # Equal-mass lignin/protein references are explicit screening assumptions;
    # three fractions follow LIGC/LIGH/LIGO and PROTC/PROTH/PROTO ordering.
    lignin_mass_fractions: tuple = (1/3,1/3,1/3)
    protein_mass_fractions: tuple = (1/3,1/3,1/3)
    rate_variant: str = 'table9_original'
    nonstructural_share: float = .5

    def __post_init__(self):
        if not math.isfinite(self.solid_residence_time_s) or self.solid_residence_time_s<=0:
            raise ValueError('Positive finite solid reaction time required')
        if self.hemicellulose_type not in ('softwood','hardwood','grass'):
            raise ValueError('Unknown hemicellulose type')
        if self.rate_variant not in ('table9_original','ornl_modified_metaplastics'):
            raise ValueError('Unknown rate variant')
        if not 0<=self.nonstructural_share<=1:raise ValueError('Invalid remainder split')
        for values in (self.lignin_mass_fractions,self.protein_mass_fractions):
            if len(values)!=3 or any(not math.isfinite(v) or v<0 for v in values) or abs(sum(values)-1)>1e-10:
                raise ValueError('Reference fractions must be nonnegative and sum to one')


def _network(settings,T):
    from chemicals.elements import simple_formula_parser, periodic_table
    species=dict(BIOMASS_SPECIES)
    species.update({'AL_'+k:simple_formula_parser(v) for k,v in ALGAE_FORMULAS.items()})
    reactions=list(BIOMASS_REACTIONS)
    reactions += [('XYHW => 0.35 HCE1 + 0.65 HCE2',(1.25e11,0,31400)),
                  ('XYGR => 0.12 HCE1 + 0.88 HCE2',(1.25e11,0,30000))]
    species.update(XYHW=dict(C=5,H=8,O=4),XYGR=dict(C=5,H=8,O=4))
    for equation,rate in ALGAE_REACTIONS:
        left,right=equation.split(' => ')
        terms=[]
        for term in right.split(' + '):
            bits=term.split();terms.append((' '.join(bits[:-1])+' ' if len(bits)>1 else '')+'AL_'+bits[-1])
        reactions.append(('AL_'+left+' => '+' + '.join(terms),rate))
    ids=tuple(species);index={k:i for i,k in enumerate(ids)}
    atoms=np.array([[species[k].get(e,0.) for k in ids] for e in ELEMENTS])
    atomic=np.array([periodic_table[e].MW for e in ELEMENTS]);mw=atomic@atoms
    matrix=np.zeros((len(ids),len(ids)));maximum_error=0.;rate_audit=[]
    for equation,(A,b,Ea) in reactions:
        left,right=equation.split(' => ');j=index[left];nu=np.zeros(len(ids));nu[j]=-1.
        for term in right.split(' + '):
            bits=term.split();nu[index[bits[-1]]]+=float(bits[0]) if len(bits)>1 else 1.
        error=float(np.max(np.abs(atoms@nu)));maximum_error=max(maximum_error,error)
        if error>1e-7:raise ValueError('Unbalanced published reaction: '+equation+': '+str(atoms@nu))
        if settings.rate_variant=='ornl_modified_metaplastics' and left.startswith('G') and not left.startswith('AL_') and left!='GMSW':b+=1
        k=A*T**b*math.exp(-Ea/(1.98720425864*T))
        matrix[:,j]+=k*nu*mw/mw[j]
        rate_audit.append(dict(reaction=equation,A=A,b=b,Ea_cal_mol=Ea,k_s_inverse=k))
    if np.max(np.abs(matrix.sum(axis=0)))>1e-6:raise ArithmeticError('Mass generator does not close')
    return ids,index,atoms,atomic,mw,matrix,rate_audit,maximum_error


def kinetic_targets(feedstock,config,*,recipe=None,settings=None,feed_options=None):
    """Resolve the HTC five-part umbrella; return four mass yields on DAF feed."""
    from .._common import Feedstock
    from ..htc.feedstock_basis import characterize_feed
    settings=settings or KineticConfig()
    f=Feedstock.from_name(feedstock) if isinstance(feedstock,str) else feedstock
    if recipe is None:
        parts=[(1.,f)]
    else:
        if any(v<0 or not math.isfinite(v) for v in recipe.values()) or abs(sum(recipe.values())-1)>1e-10:
            raise ValueError('Recipe must contain wet mass fractions summing to one')
        parts=[(v,Feedstock.from_name(k)) for k,v in recipe.items()]
        common={k:sum(w*p.composition.get(k,0.) for w,p in parts) for k in f.composition}
        if any(abs(common[k]-v)>1e-9 for k,v in f.composition.items()):
            raise ValueError('Recipe characterization differs from common feed; pass a consistent feed')
    ids,index,atoms,atomic,mw,matrix,rates,error=_network(settings,config.temperature_k)
    initial=np.zeros(len(ids));partition={};component_initial={}
    hemi={'grass':'XYGR','hardwood':'XYHW','softwood':'GMSW'}[settings.hemicellulose_type]
    mapping={'Cellulose':(('CELL',1.),),'Hemicellulose':((hemi,1.),),
        'Lignin':tuple(zip(('LIGC','LIGH','LIGO'),settings.lignin_mass_fractions)),
        'NonstructuralCarbohydrates':(('AL_SUGAR',1.),),'UnresolvedOrganics':(('TANN',1.),),
        'Proteins':tuple(zip(('AL_PROTC','AL_PROTH','AL_PROTO'),settings.protein_mass_fractions)),
        'Lipids':(('AL_LIPID',1.),)}
    # HTC characterize_feed preserves the common five-lump masses and supplies
    # its per-feed source audit. Unresolved->TANN is a screening assignment.
    # https://doi.org/10.3390/su152316349 (food structural dry9.4/8.5/1.0%)
    # https://doi.org/10.1016/j.watres.2023.119920 (sludge195.5/194.5/87.1mg/gVS)
    # https://doi.org/10.3390/fermentation9060551 (manure125/170/80mg/g dry)
    for weight,p in parts:
        options=dict(nonstructural_share=settings.nonstructural_share,**(feed_options or {}).get(p.name,{}))
        basis=characterize_feed(p,**options);partition[p.name]=dict(basis.audit,wet_weight=weight,wet_composition=basis.wet_composition)
        for group,branches in mapping.items():
            amount=weight*basis.wet_composition.get(group,0.)
            vector=component_initial.setdefault(group,np.zeros(len(ids)))
            for ID,z in branches:vector[index[ID]]+=amount*z;initial[index[ID]]+=amount*z
    daf=sum(f.composition.get(k,0.) for k in FEED_FORMULAS)
    if abs(initial.sum()-daf)>1e-9:raise ArithmeticError('Kinetic feed partition changed organic mass')
    propagator=expm(matrix*settings.solid_residence_time_s)
    final=propagator@initial
    if final.min() < -1e-10:raise ArithmeticError('Negative kinetic species')
    final=np.maximum(final,0.)
    gas={'C2H4','C2H6','CH2O','CH4','CO','CO2','H2'}
    liquid={'C2H3CHO','C2H5CHO','C2H5OH','C5H8O4','C6H10O5','C6H5OCH3','C6H5OH',
        'C6H6O3','C24H28O4','CH2OHCH2CHO','CH2OHCHO','CH3CHO','CH3CO2H','CH3OH',
        'CHOCHO','CRESOL','FURFURAL','HCOOH','MLINO','U2ME12','VANILLIN'}
    gas.update('AL_'+k for k in ('NH3','NO','HCN','CO','CO2','H2','CH4','C2H4'))
    liquid.update('AL_'+k for k in ('FFA','TARO1','TARO2','TARO3','TARN','C6H6'))
    def pool(ID):return 'water' if ID in ('H2O','AL_H2O') else 'gas' if ID in gas else 'oil' if ID in liquid else 'char'
    selectors={p:np.array([pool(k)==p for k in ids]) for p in ('oil','char','gas','water')}
    yields={p:float(final[mask].sum()/daf) for p,mask in selectors.items()}
    if abs(sum(yields.values())-1)>1e-9:raise ArithmeticError('Kinetic yields do not close')
    ultimate={p:((atoms[:,mask]@(final[mask]/mw[mask]))*atomic/(final[mask].sum() or 1)).tolist() for p,mask in selectors.items()}
    gas_profile={k:0. for k in GASES}
    oil_profile={k:0. for k in RAW_IDS}
    # Family surrogates use only the existing Appendix F package. These are
    # reconciliation targets, not claims of chemical identity or measured oil.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf TablesF-2/F-8.
    oil_map={'C6H10O5':'Levoglucosan','C5H8O4':'Levoglucosan','VANILLIN':'Vanillin',
        'C6H5OCH3':'Isoeugenol','C6H5OH':'Hydroquinone','CRESOL':'Hydroquinone',
        'C24H28O4':'LigninOligomerA','CH2OHCHO':'Hydroxyacetone','CH2OHCH2CHO':'Hydroxyacetone',
        'CHOCHO':'Hydroxyacetone','CH3CHO':'Vanillin','C2H3CHO':'Vanillin','C2H5CHO':'Vanillin',
        'HCOOH':'CrotonicAcid','CH3CO2H':'CrotonicAcid','CH3OH':'Hydroquinone','C2H5OH':'Hydroquinone',
        'C6H6O3':'Cellobiose','FURFURAL':'Vanillin','MLINO':'DehydroabieticAcid','U2ME12':'DehydroabieticAcid',
        'AL_FFA':'DehydroabieticAcid','AL_TARO1':'Cellobiose','AL_TARO2':'Hydroxyacetone',
        'AL_TARO3':'CrotonicAcid','AL_TARN':'Trimethylpyridine','AL_C6H6':'Dibenzofuran'}
    for ID,mass in zip(ids,final/daf):
        if ID in liquid:oil_profile[oil_map[ID]]+=mass/yields['oil']
        if ID in gas:
            name=ID.removeprefix('AL_')
            surrogate='Ethane' if name in ('C2H4','C2H6') else 'CO' if name=='CH2O' else 'NH3' if name in ('HCN','NO') else name
            gas_profile[surrogate]+=mass/yields['gas']
    survivors=float(sum(final[index[k]] for k in ('CELL','CELLA','XYHW','XYGR','GMSW','HCE1','HCE2','LIGC','LIGH','LIGO','LIGOH','LIGCC','LIG','TANN','ITANN','AL_PROTO','AL_PROTH','AL_PROTC','AL_PROTOH','AL_PROTCC','AL_SUGAR','AL_SUGAR1','AL_SUGAR2','AL_LIPID','AL_HLIPID'))/daf)
    matrix_char=float((final[index['CHAR']]+final[index['AL_CHAR']])/daf)
    bound_n=float(final[index['AL_CHARN']]/daf)
    retained_meta=float(sum(v for k,v in zip(ids,final) if
        (k.startswith('G') and k!='GMSW') or k.startswith('AL_G'))/daf)
    components={k:{p:float((propagator@v)[mask].sum()/(v.sum() or 1)) for p,mask in selectors.items()} for k,v in component_initial.items()}
    return dict(yields=yields,ultimate=ultimate,oil_profile=oil_profile,gas_profile=gas_profile,
        settings=asdict(settings),partition=partition,component_yields=components,
        terminal_species_kg_per_kg_daf={k:float(v/daf) for k,v in zip(ids,final) if v>1e-15},
        unconverted_and_intermediate_solid_daf=survivors,
        organic_solid_categories_daf=dict(carbon_matrix=matrix_char,bound_nitrogen=bound_n,
            retained_metaplastics=retained_meta,unconverted_and_intermediate=survivors),
        reference_feed_ultimate=((atoms@(initial/mw))*atomic/daf).tolist(),
        reaction_atom_residual_max=error,mass_residual=float(final.sum()-initial.sum()),rates=rates,
        references=[BIOMASS_SOURCE,ALGAE_SOURCE,ORNL_SOURCE,PINNED_SOURCE],
        assumptions=['HTC five-part mass partition; unresolved organics assigned to tannins.',
            'Grass hemicellulose and equal-mass protein/lignin references are screening defaults.',
            'Reference-feed elemental composition differs from the unchanged common feed; molecular closure reconciles this difference.',
            'Solid residue includes unconverted material and retained metaplastics, not pure newly formed char.',
            'Primary isothermal additive kinetics; heat/mass transfer, secondary vapor reactions and mineral catalysis are not resolved.'])


def reconcile(ultimate,chemicals,config,ash_daf,*,targets):
    """Hold all four kinetic mass yields exactly; reconcile existing molecules."""
    n=len(RAW_IDS);count=n+5+len(GASES);eye=np.eye(count)
    A=np.column_stack((*[mass_elements(chemicals[k]) for k in RAW_IDS],np.eye(5),
                       *[mass_elements(chemicals[k]) for k in GASES]))
    oil=np.r_[np.ones(n),np.zeros(count-n)];char=np.r_[np.zeros(n),np.ones(5),np.zeros(len(GASES))]
    water=eye[n+5+GASES.index('Water')];gas=np.r_[np.zeros(n+5),np.ones(len(GASES))]-water
    groups={'oil':oil,'char':char,'gas':gas,'water':water};y=targets['yields']
    all_A=np.vstack((A,*groups.values()));all_b=np.r_[ultimate,[y[k] for k in groups]]
    # Remove redundant elemental/mass equations, retaining their full audit.
    _,r,piv=qr(all_A.T,pivoting=True,mode='economic');rank=np.linalg.matrix_rank(r)
    selected=piv[:rank];rows=[];values=[];weights=[]
    for j,ID in enumerate(RAW_IDS):
        rows.append(eye[j]);values.append(y['oil']*targets['oil_profile'][ID]);weights.append(8.)
    for p,mask in (('oil',slice(0,n)),('char',slice(n,n+5)),('gas',slice(n+5,count))):
        elemental=A.copy();elemental[:,:mask.start]=0.;elemental[:,mask.stop:]=0.
        if p=='gas':elemental[:,n+5+GASES.index('Water')]=0.
        for row,v in zip(elemental,targets['ultimate'][p]):
            rows.append(row);values.append(y[p]*v);weights.append(35.)
    for j,ID in enumerate(GASES):
        if ID=='Water':continue
        rows.append(eye[n+5+j]);values.append(y['gas']*targets['gas_profile'][ID]);weights.append(10.)
    x=_fit(all_A[selected],all_b[selected],rows,values,weights)
    residual=all_A@x-all_b
    if np.max(np.abs(residual))>1e-8:raise ArithmeticError('Kinetic yield/CHONS constraints failed')
    oil_e=A[:,:n]@x[:n];char_e=x[n:n+5]
    return dict(oil=y['oil'],char=y['char'],gas=y['gas'],water=y['water'],
        oil_ultimate=(oil_e/y['oil']).tolist(),char_ultimate=(char_e/y['char']).tolist(),
        oil_components_daf={k:float(x[j]) for j,k in enumerate(RAW_IDS)},
        oil_mass_fractions={k:float(x[j]/y['oil']) for j,k in enumerate(RAW_IDS)},
        species={k:float(x[n+5+j]) for j,k in enumerate(GASES)},targets=dict(y),
        target_residuals={k:float(row@x-y[k]) for k,row in groups.items()},
        element_residual=(A@x-ultimate).tolist(),feed_distance_from_wood=None,
        kinetic_layer=targets,reconciliation=dict(
            maximum_equality_residual=float(np.max(np.abs(residual))),
            reference_to_common_feed_CHONS_delta=(np.asarray(ultimate)-targets['reference_feed_ultimate']).tolist(),
            oil_ultimate_target=targets['ultimate']['oil'],oil_ultimate_actual=(oil_e/y['oil']).tolist(),
            char_ultimate_target=targets['ultimate']['char'],char_ultimate_actual=(char_e/y['char']).tolist(),
            oil_profile_L1=float(sum(abs(x[j]/y['oil']-targets['oil_profile'][k]) for j,k in enumerate(RAW_IDS)))))


def _bind(function,**overrides):
    """Use the original function code with an isolated dependency namespace.

    This narrow injection avoids modifying or monkeypatching shared modules.
    It substitutes only the named chemistry dependency for this factory call.
    """
    namespace=dict(function.__globals__);namespace.update(overrides)
    bound=FunctionType(function.__code__,namespace,function.__name__,function.__defaults__,function.__closure__)
    bound.__kwdefaults__=function.__kwdefaults__
    return bound


def create_system(capacity_tpd,*,yield_model='pnnl',recipe=None,kinetic_config=None,
                  feed_options=None,**kwargs):
    """Build either yield case with the unchanged process/TEA implementation.

    Capacity remains wet metric tonnes/operating day. ``recipe`` contains wet
    feed shares and must match the supplied common ``feedstock``. Use the
    ordinary package factory or this wrapper's ``pnnl`` mode for the baseline.
    """
    from .system import create_system as original_system
    from .chemicals import create_chemicals as original_chemicals
    from .process_settings import PyrolysisConfig
    if yield_model=='pnnl':return original_system(capacity_tpd,**kwargs)
    if yield_model!='kinetic':raise ValueError('yield_model must be pnnl or kinetic')
    config=kwargs.get('config') or PyrolysisConfig()
    from .._common import Feedstock
    feed=kwargs.get('feedstock','food')
    if isinstance(feed,str):feed=Feedstock.from_name(feed,characterization=kwargs.get('characterization'))
    targets=kinetic_targets(feed,config,recipe=recipe,
        settings=kinetic_config,feed_options=feed_options)
    def conversion(ultimate,chemicals,config,ash_daf):
        return reconcile(ultimate,chemicals,config,ash_daf,targets=targets)
    chemistry=_bind(original_chemicals,molecular_pyrolysis_yields=conversion)
    factory=_bind(original_system,create_chemicals=chemistry)
    result=factory(capacity_tpd,**kwargs)
    result.design.update(conversion_basis='Component-resolved Debiagi kinetics; hard four-yield constraints with common-feed CHONS molecular reconciliation',
        conversion_source=BIOMASS_SOURCE,kinetic_yield_layer=targets)
    result.design['pyrolysis_calibration']['char_property_basis']='Kinetic solid-element targets reconciled to common feed; F-3 Schobert HHV and unchanged graphite Cp/density analogue; F-4 remains a comparison benchmark only'
    result.notes=[n for n in result.notes if not n.startswith('PNNL wood design-point calibration')]
    result.notes.extend(targets['assumptions'])
    result.notes.append('PNNL downstream upgrading, fixed hydrogen-uptake assumption and package cost correlations are retained; kinetic primary yields do not validate upgraded product yields.')
    reconciliation=result.design['pyrolysis_calibration']['reconciliation']
    oil_delta=float(np.max(np.abs(np.asarray(reconciliation['oil_ultimate_actual'])-reconciliation['oil_ultimate_target'])))
    result.design['kinetic_reconciliation_review']=dict(
        maximum_oil_element_mass_fraction_change=oil_delta,
        oil_profile_L1=reconciliation['oil_profile_L1'],
        composition_target_preserved_within_2_percentage_points=oil_delta<=.02,
        four_yield_constraints_preserved=True,common_feed_CHONS_preserved=True,
        experimentally_validated=False)
    result.design['kinetic_reactor_basis']=dict(solid_reaction_time_s=targets['settings']['solid_residence_time_s'],
        vapor_sizing_time_s=2.,geometry_validates_solid_reaction_time=False,
        dry_feed_holdup_at_assumed_time_kg=result.design['incoming_dry_kg_h']*targets['settings']['solid_residence_time_s']/3600)
    if oil_delta>.02:
        result.notes.append(f'Molecular reconciliation changes kinetic oil elemental mass fractions by up to {oil_delta*100:.2f} percentage points; four yields are held, but kinetic product composition is not reproduced.')
    from .validation import review_system
    result.design['validation']=review_system(result)
    return result
