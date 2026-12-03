# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Stage-specific molecular definitions and published Appendix F properties."""
REPORT = 'https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf'

# PNNL-23053 Table F-2: ID, database identity, molecular formula, dry wt%.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
BIO_OIL = (
 ('CrotonicAcid','107-93-7','C4H6O2',5.57),
 ('Hydroquinone','123-31-9','C6H6O2',6.97),
 ('Hydroxyacetone','116-09-6','C3H6O2',8.29),
 ('Vanillin','121-33-5','C8H8O3',6.97),
 ('Isoeugenol','5932-68-3','C10H12O2',4.98),
 ('Levoglucosan','498-07-7','C6H10O5',5.97),
 ('Cellobiose','528-50-7','C12H22O11',33.86),
 ('DimethoxyStilbene','15638-14-9','C16H16O2',10.95),
 ('Dibenzofuran','132-64-9','C12H8O',2.21),
 ('DehydroabieticAcid','1740-19-8','C20H28O2',2.99),
 ('LigninOligomerA',None,'C20H26O8',9.15),
 ('LigninOligomerB',None,'C21H26O8',1.99),
 ('Trimethylpyridine','108-75-8','C8H11N',.070),
 ('Dibenzothiophene','132-65-0','C12H8S',.025),
)

# PNNL-23053 Table F-3: Tb/F, Tc/F, Pc/psia, Vc/(ft3/lbmol), Tm/F,
# Hf/(Btu/lbmol), Gf/(Btu/lbmol), and A/B/C/D/E in
# Psat/Pa = exp(A + B/(T/K) + C*ln(T/K) + D*(T/K)**E).
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
USER_PROPERTIES = {
 'Isoeugenol': (507.2,987.5,476.4,7.8,57.2,-88516.7,-16887.1,(50.75,-9430.29,-3.46,-1.17e-6,2)),
 'Levoglucosan': (772.8,1056.,668.9,3.,99.5,-412740.,-255625.,(149.33,-18972.6,-16.826,-4.57e-9,2)),
 'Cellobiose': (1234.2,1281.5,340.,6.8,462.2,-958499.,-503968.,(53.01,-19999.5,-4.4294,-1.5e-7,2)),
 'LigninOligomerA': (1198.4,1482.2,241.9,15.9,218.3,-498806.,-297590.,(81.08,-20000.,-7.036,2.279e-7,2)),
 'LigninOligomerB': (1172.4,1468.2,243.7,16.,252.3,-496040.,-284159.,(85.84,-20000.,-7.72,3.84e-7,2)),
}

# PNNL-23053 Table F-4 base case at 500 C, whole dry char wt%.
# Sulfur is omitted from the printed rows: 100 - sum(CHON+ash) = 0.23 wt%.
# Table F-3 text gives the Schobert HHV equation; Table F-4 HHV=28.81 MJ/kg.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
CHAR_WT_PERCENT = dict(C=83.03,H=1.14,O=6.56,N=1.37,S=.23,Ash=7.67)
CHAR_HHV_MJ_KG = 28.81

# PNNL-23053 Table F-5: intermediates formed in stabilization and mild HDO.
# Table F-5 provides no properties for C19H28; its property estimates must
# remain distinguishable from the Table F-3 property definitions.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
INTERMEDIATES = (
 ('ButyricAcid','107-92-6','C4H8O2'),
 ('Propanediol','57-55-6','C3H8O2'),
 ('SugarGlucose','50-99-7','C6H12O6'),
 ('Sorbitol','50-70-4','C6H14O6'),
 ('HTDehydroabieticAcid',None,'C19H28'),
 ('Pinosylvin','22139-77-1','C14H12O2'),
 ('Indene','95-13-6','C9H8'),
 ('Methylphenanthrene','832-64-4','C15H12'),
)

# PNNL-23053 Table F-6: dry upgraded-oil wt%. The printed "Pentane" row
# has formula C18H38; octadecane implements that formula, not C5H12.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
UPGRADED_OIL = (
 ('Hexane','110-54-3','C6H14',10.61),
 ('Dodecane','112-40-3','C12H26',6.11),
 ('Octadecane','593-45-3','C18H38',3.88),
 ('Methylhexane','589-34-4','C7H16',3.89),
 ('Methylnonane','17301-94-9','C10H22',6.15),
 ('Ethylcyclopentane','1640-89-7','C7H14',3.79),
 ('Ethylmethylcyclopentane','16747-50-5','C8H16',5.03),
 ('Cyclohexane','110-82-7','C6H12',4.86),
 ('Butylcyclohexane','1678-93-9','C10H20',3.67),
 ('Bicyclohexyl','92-51-3','C12H22',3.37),
 ('Dimethyladamantane','702-79-4','C12H20',3.44),
 ('oXylene','95-47-6','C8H10',7.90),
 ('Ethylstyrene','3454-07-7','C10H12',3.34),
 ('Methylphenanthrene','832-64-4','C15H12',6.45),
 ('Pyrene','129-00-0','C16H10',6.24),
 ('Diphenylethane','103-29-7','C14H14',1.08),
 ('Indane','496-11-7','C9H10',1.72),
 ('Trimethylindene','4773-83-5','C12H14',1.29),
 ('Hexyltetralin','66325-11-9','C16H24',2.51),
 ('Dimethylnaphthalene','582-16-1','C12H12',4.31),
 ('Phenylnaphthalene','605-02-7','C16H12',5.32),
 ('Thymol','89-83-8','C10H14O',4.86),
 ('Trimethylpyridine','108-75-8','C8H11N',.157),
 ('Dibenzothiophene','132-65-0','C12H8S',.025),
)

# PNNL-23053 Table F-8 generic names; explicit molecular identities remain
# stage-specific where F-8 differs from F-2/F-6 or gives the wrong S formula.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
GENERIC_NAMES = {
 'Acids':'CrotonicAcid','Acids Intermediates':'ButyricAcid',
 'Alcohols':'Hydroquinone','Aldehydes':'Vanillin','Ketones':'Hydroxyacetone',
 'Guaiacols':'Isoeugenol','High MW sugars':'Cellobiose','Low MW sugars':'Levoglucosan',
 'Low MW lignin derived A':'DimethoxyStilbene','Low MW lignin derived B':'Dibenzofuran',
 'High MW lignin derived A':'LigninOligomerA','High MW lignin derived B':'LigninOligomerB',
 'Extractives':'DehydroabieticAcid','Extractive intermediates':'HTDehydroabieticAcid',
 'Carbonyl intermediates':'Propanediol','Sugar intermediate A':'SugarGlucose',
 'Sugar intermediate B':'Sorbitol','Low MW lignin compound intermediates':'Pinosylvin',
 'High MW lignin compound intermediates':'Indene','Phenanthrenes':'Methylphenanthrene',
 'Pyrenes':'Pyrene','Short chain n-paraffins':'Hexane','Medium chain n-paraffins':'Dodecane',
 'Iso-paraffin A':'Methylhexane','Iso-paraffin B':'Methylnonane',
 'Cyclo C5 A':'Ethylcyclopentane','Cyclo C5 B':'Ethylmethylcyclopentane',
 'Cyclo C6 A':'Cyclohexane','Cyclo C6 B':'Butylcyclohexane',
 'Bicyclos':'Bicyclohexyl','Cyclo C7+':'Dimethyladamantane',
 'Aromatic A':'oXylene','Aromatic B':'Ethylstyrene','Diphenyl compounds':'Diphenylethane',
 'Indans':'Indane','Indenes':'Trimethylindene','1,2,3,4-Naphthalenes':'Hexyltetralin',
 'Naphthalenes':'Dimethylnaphthalene','Polynuclear aromatics':'Phenylnaphthalene',
 'Phenols':'Thymol','Nitrogen compounds':'Trimethylpyridine',
 'Sulfur compounds':'Dibenzothiophene','N-paraffin-HCK product A':'Nonane',
 'N-paraffin-HCK product B':'Octane','Cyclo C6-HCK product':'Methylcyclohexane',
}

TABLE_RESOLUTIONS = (
 dict(table='F-6',printed='Pentane, C18H38',implemented='Octadecane, C18H38',basis='Molecular formula takes precedence over the inconsistent name.'),
 dict(table='F-2/F-8',printed='Isoeugenol / Guaiacol',implemented='Isoeugenol in raw oil; Guaiacol separately available',basis='F-2 defines the raw-oil composition; F-8 supplies an alternate generic mapping.'),
 dict(table='F-2/F-8',printed='Dibenzofuran / Diphenylethane for low MW lignin B',implemented='Dibenzofuran in raw oil; Diphenylethane in upgraded oil',basis='Keep the oxygenated precursor and hydrocarbon product chemically distinct.'),
 dict(table='F-2/F-6/F-8',printed='Dibenzothiophene C12H8S / Dibenzofuran C12H8O',implemented='Dibenzothiophene for sulfur compounds',basis='The sulfur-bearing formula in F-2/F-6 takes precedence.'),
 dict(table='F-4',printed='CHON+ash sum=99.77 wt%',implemented='0.23 wt% sulfur inferred by difference',basis='Omitted elemental fraction; not a measured sulfur row.'),
)

RAW_IDS = tuple(row[0] for row in BIO_OIL)
UPGRADED_IDS = tuple(row[0] for row in UPGRADED_OIL)
INTERMEDIATE_IDS = tuple(row[0] for row in INTERMEDIATES)
# PNNL-23053 Appendix C hydrocracking liquid-product wt fractions;
# Table F-8 identifies the molecular names for the three product categories.
# https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
CRACKED_PROFILE = dict(Nonane=.358,Methylcyclohexane=.444,Octane=.198)


def normalized_profile(rows):
    """Normalize printed dry weight percentages, retaining molecular identities."""
    total = sum(row[3] for row in rows)
    return {row[0]:row[3]/total for row in rows}


def group_mass(stream, IDs):
    """Return the sum of actual component masses in kg/h."""
    return float(stream.imass[list(IDs)].sum())
