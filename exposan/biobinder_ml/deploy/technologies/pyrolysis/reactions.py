# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Atom-balanced molecular pathways to the Table F-5 mild-HDO intermediates."""
import thermosteam as tmo


def mild_reactions(chemicals,stage):
    """Return native parallel reactions; conversions are fractions of reactant."""
    # PNNL-23053 Appendix C stabilization conversions: acids 19.9%, ketones
    # 19.8%, extractives 5%, low-MW lignin A 8%. Table F-5 gives the molecular
    # intermediates. Product allocation within sugar/lignin branches is an
    # explicit equal-extent assumption; atom balance determines H2 and water.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    stabilization=(
        ('CrotonicAcid + H2 -> ButyricAcid','CrotonicAcid',.199),
        ('Hydroxyacetone + H2 -> Propanediol','Hydroxyacetone',.198),
        ('DehydroabieticAcid -> HTDehydroabieticAcid + CO2','DehydroabieticAcid',.05),
        ('DimethoxyStilbene + 2H2 -> Pinosylvin + 2CH4','DimethoxyStilbene',.08),
    )
    # PNNL-23053 Appendix C first-stage conversions: acids, ketones, low-MW
    # sugars, extractives and low-MW lignin A 80%; high-MW lignin A 20%.
    # Table F-5 specifies glucose/sorbitol and indene/methylphenanthrene.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    first=(
        ('CrotonicAcid + H2 -> ButyricAcid','CrotonicAcid',.8),
        ('Hydroxyacetone + H2 -> Propanediol','Hydroxyacetone',.8),
        ('Levoglucosan + Water -> SugarGlucose','Levoglucosan',.4),
        ('Levoglucosan + Water + H2 -> Sorbitol','Levoglucosan',.4),
        ('DehydroabieticAcid -> HTDehydroabieticAcid + CO2','DehydroabieticAcid',.8),
        ('DimethoxyStilbene + 2H2 -> Pinosylvin + 2CH4','DimethoxyStilbene',.8),
        ('LigninOligomerA + 7H2 -> 2Indene + 2CH4 + 8Water','LigninOligomerA',.1),
        ('LigninOligomerA + 11H2 -> Methylphenanthrene + 5CH4 + 8Water','LigninOligomerA',.1),
    )
    return tmo.ParallelReaction([tmo.Reaction(reaction,reactant,X,chemicals=chemicals,
        check_atomic_balance=True) for reaction,reactant,X in (stabilization if stage==0 else first)])
