# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Appendix F molecular property package and element-balanced product profiles."""
import math
import numpy as np
import thermosteam as tmo
from scipy.optimize import brentq
from .._thermal_chemistry import create_thermo as common_thermo, FEED_FORMULAS, ATOMIC, atom_vector
from .._thermal_basis import ThermalConfig
from .appendix_f import (REPORT, BIO_OIL, UPGRADED_OIL, INTERMEDIATES, USER_PROPERTIES,
    GENERIC_NAMES, TABLE_RESOLUTIONS, RAW_IDS, UPGRADED_IDS, INTERMEDIATE_IDS,
    CHAR_WT_PERCENT, normalized_profile)
from .conversion import mass_elements, molecular_pyrolysis_yields, molecular_hydrotreating_yields, formula


def _fahrenheit(value):
    return (value-32)*5/9+273.15


def _molecular(ID, search, molecular_formula, audit):
    """Use database identities and explicit F-3 data; estimate only missing models."""
    tables=[label for label,rows in (('F-2',BIO_OIL),('F-5',INTERMEDIATES),('F-6',UPGRADED_OIL))
            if any(row[0]==ID for row in rows)]
    item = dict(source=REPORT, tables=[*tables,'F-8'],
                identity=search, formula=molecular_formula, estimated_properties=[])
    data = {}
    if ID in USER_PROPERTIES:
        # PNNL-23053 Table F-3: Fahrenheit -> K, psia -> Pa,
        # ft3/lbmol -> m3/mol, Btu/lbmol -> J/mol (factor=2.326).
        # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
        tb,tc,pc,vc,tm,hf,gf,coefficients = USER_PROPERTIES[ID]
        data = dict(Tb=_fahrenheit(tb),Tc=_fahrenheit(tc),Pc=pc*6894.757293,
                    Vc=vc*.028316846592/453.59237,Tm=_fahrenheit(tm),Hf=hf*2.326)
        item.update(tables=[*tables,'F-3','F-8'],reported_properties_SI=dict(data,Gf_J_mol=gf*2.326),
                    Psat_equation='exp(A+B/T+C*ln(T)+D*T**E), Pa; T in K',
                    Psat_coefficients=list(coefficients),formation_enthalpy_reference='liquid reference phase; report does not state the phase')
    if search:
        c = tmo.Chemical(ID,search_ID=search,phase_ref='l',**data)
        if ID not in USER_PROPERTIES and c.Tc and c.Tb and c.Tc<=c.Tb:
            # Database critical/normal-boiling estimates can be inconsistent
            # for decomposing sugars and resin acids. Keep molecular identity
            # and Tb; flag the Tc=Tb/0.7 engineering estimate explicitly.
            item['database_Tc_K']=c.Tc
            c=tmo.Chemical(ID,search_ID=search,phase_ref='l',Tc=c.Tb/.7)
            item['estimated_properties'].append('Tc=Tb/0.7; database Tc was below normal Tb')
        if ID == 'SugarGlucose':
            # F-5 dissolved glucose is distinct from the phase-locked common
            # carbohydrate feed lump, although both resolve to CAS 50-99-7.
            c = c.copy(ID,CAS=ID)
    else:
        if ID == 'HTDehydroabieticAcid':
            # Table F-5 defines C19H28 and its structure, but no properties.
            # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
            # Decarboxylated aromatic extractive: physical-property analogue
            # is retene; Hf is estimated by the same elemental HHV correlation
            # used for unmeasured feed components, not claimed as F-3 data.
            reference = tmo.Chemical('retene')
            data = dict(Tb=reference.Tb,Tc=reference.Tc,Pc=reference.Pc,
                        Vc=reference.Vc,omega=reference.omega,Tm=reference.Tm)
            item['estimated_properties'].append('Critical/boiling/transport properties: retene analogue for C19H28')
        c = tmo.Chemical.blank(ID,formula=molecular_formula,phase_ref='l',**data)
    if c.atoms != tmo.Chemical.blank('_formula',formula=molecular_formula).atoms:
        raise ValueError(f'Appendix F identity/formula mismatch: {ID}, {c.formula}, {molecular_formula}')
    if ID in USER_PROPERTIES:
        A,B,C,D,E = USER_PROPERTIES[ID][-1]
        c.Psat.add_model(lambda T,A=A,B=B,C=C,D=D,E=E: math.exp(max(-700.,min(700.,A+B/T+C*math.log(T)+D*T**E))),
                         top_priority=True)
        # Table F-3 Psat derivative, Clausius-Clapeyron: R*T^2*d(ln P)/dT,
        # J/mol. This retains consistency with the actual report correlation.
        c.Hvap.add_model(lambda T,B=B,C=C,D=D,E=E: max(8.314462618*(-B+C*T+D*E*T**(E+1)),0.),top_priority=True)
        item['Psat_at_report_Tb_Pa'] = float(c.Psat(c.Tb))
        item['Tb_Psat_relative_discrepancy'] = float(c.Psat(c.Tb)/101325.-1)
    elif ID == 'Methylphenanthrene':
        # F-5/F-6/F-8 identify CAS 832-64-4. The installed database Tb=433.15 K
        # is a reduced-pressure value; its LANDOLT Psat gives a normal Tb.
        # https://webbook.nist.gov/cgi/cbook.cgi?ID=C832644&Mask=4
        old_tb = c.Tb
        normal_tb = brentq(lambda T:c.Psat(T)-101325.,400.,.98*c.Tc)
        c.Tb = normal_tb
        item.update(database_Tb_K=old_tb,Tb_basis='Normal boiling point solved from installed LANDOLT Psat',
                    resolved_Tb_K=normal_tb)
    # No molecular component is phase-locked or filled with water Cp/density.
    # F-3 supplies no Cp, viscosity or thermal conductivity for oligomers.
    analogue = tmo.Chemical('DimethoxyAnalogue',search_ID='15638-14-9') if ID.startswith('LigninOligomer') else tmo.Chemical('retene')
    for phase in ('l','g','s'):
        handle = getattr(c.Cn,phase)
        if not handle:
            ref = getattr(analogue.Cn,phase)
            scale = c.MW/analogue.MW
            handle.add_model(lambda T,ref=ref,scale=scale: ref(T)*scale,top_priority=True)
            item['estimated_properties'].append(f'{phase} Cp: mass-scaled {analogue.ID} correlation')
    for name in ('mu','kappa','sigma'):
        if not getattr(c,name):
            c.copy_models_from(analogue,(name,))
            item['estimated_properties'].append(name+': '+analogue.ID+' analogue')
    # Native distillation evaluates trace light species at hot-bottoms states.
    # Hold liquid transport properties at their correlation validity bounds
    # instead of extrapolating VDI_PPDS through its singularities.
    for name in ('mu','kappa'):
        model=getattr(getattr(c,name),'l',None)
        if model is not None and hasattr(model,'extrapolation'):
            model.extrapolation='constant'
    item['transport_extrapolation']='constant at liquid-correlation validity bounds'
    # V.l is generated from the critical properties by ThermoSTEAM correlations.
    if not c.V.l:
        from chemicals.volume import Rackett
        c.V.l.add_model(lambda T,P=101325.,Tc=c.Tc,Pc=c.Pc,Zc=c.Zc: Rackett(min(T,.99*Tc),Tc,Pc,Zc),top_priority=True)
        item['estimated_properties'].append('Liquid volume: Rackett from critical properties')
    if not c.V.s:
        c.V.s.add_model(lambda T,P=101325.,model=c.V.l: model(T,P),top_priority=True)
        item['estimated_properties'].append('Solid volume: liquid-volume analogue')
    if c.Hf is None:
        C,H,O,N,S = mass_elements(c)*100
        hhv = max(.3491*C+1.1783*H+.1005*S-.1034*O-.0151*N,0.)
        a = atom_vector(c)
        c.Hf = float(a[0]*-393522.+a[1]/2*-285830.+a[4]*-296842.+hhv*1000*c.MW)
        item['estimated_properties'].append('Hf: Channiwala-Parikh HHV estimate, MJ/kg')
    if c.Hfus is None: c.Hfus = 0.
    if c.Sfus is None: c.Sfus = 0.
    c.reset_combustion_data(); c.reset_free_energies()
    item.update(CAS=c.CAS,Tb_K=c.Tb,Tc_K=c.Tc,Pc_Pa=c.Pc,Hf_J_mol=c.Hf,
                HHV_MJ_kg=c.HHV/c.MW/1000,phase_locked=c.locked_state)
    audit[ID] = item
    return c


def create_chemicals(feedstock,config):
    """Return local thermo, unchanged common feed and molecular yield profiles."""
    base,composition,_,_ = common_thermo(feedstock,
        ThermalConfig(ultimate_daf=config.ultimate_daf or {},oil_retention={},char_retention={},aqueous_retention={}),
        'fast_pyrolysis')
    chemicals = [c.copy(c.ID,CAS=c.CAS) for c in base.chemicals]
    chemicals.extend(tmo.Chemical(k) for k in ('Ethane','Propane','Butane','Pentane'))
    # CaO wet-FGD branch: SO2 + CaO + 0.5 O2 -> CaSO4, BioSTEAM boiler chemistry.
    # https://biosteam.readthedocs.io/en/latest/_modules/biosteam/facilities/_boiler_turbogenerator.html
    for ID in ('CaO', 'CaSO4'):
        if ID not in {ch.ID for ch in chemicals}:
            chemical = tmo.Chemical(ID, phase='s')
            chemical.default()
            chemicals.append(chemical)
    by_ID = {c.ID:c for c in chemicals}
    audit = {}
    rows = list(BIO_OIL)+list(INTERMEDIATES)+list(UPGRADED_OIL)+[
        ('Nonane','111-84-2','C9H20'),('Octane','111-65-9','C8H18'),
        ('Methylcyclohexane','108-87-2','C7H14'),('Guaiacol','90-05-1','C7H8O2')]
    for row in rows:
        ID,search,molecular_formula = row[:3]
        if ID not in by_ID:
            chemical = _molecular(ID,search,molecular_formula,audit)
            chemicals.append(chemical); by_ID[ID] = chemical
    daf = sum(composition.get(k,0.) for k in FEED_FORMULAS)
    if daf <= 0: raise ValueError('Pyrolysis requires a positive organic feed fraction')
    ultimate = sum((composition.get(k,0.)*mass_elements(by_ID[k]) for k in FEED_FORMULAS),np.zeros(5))/daf
    ash_daf = composition['Ash']/daf
    pyro = molecular_pyrolysis_yields(ultimate,by_ID,config,ash_daf)
    char = tmo.Chemical.blank('Biochar',formula=formula(pyro['char_ultimate']),phase='s')
    carbon = tmo.Chemical('Carbon',phase='s')
    char.Cn.add_model(lambda T,ref=carbon.Cn,scale=char.MW/carbon.MW:ref(T)*scale,top_priority=True)
    char.V.add_model(lambda T,P=101325.,ref=carbon.V,scale=char.MW/carbon.MW:ref(T,P)*scale,top_priority=True)
    # PNNL-23053 Tables F-3/F-4: Schobert HHV in Btu/lb, percentages by mass.
    # https://www.pnnl.gov/main/publications/external/technical_reports/PNNL-23053.pdf
    whole = np.asarray(pyro['char_ultimate'])*pyro['char']/(pyro['char']+ash_daf)*100
    ash_percent = ash_daf/(pyro['char']+ash_daf)*100
    C,H,O,N,S = whole
    whole_hhv = max((146.58*C+568.78*H-51.53*(O+N)-6.58*ash_percent+29.45*S)*.002326,0.)
    hhv_daf = whole_hhv*(pyro['char']+ash_daf)/pyro['char']
    a = atom_vector(char)
    char.Hf = float(a[0]*-393522.+a[1]/2*-285830.+a[4]*-296842.+hhv_daf*1000*char.MW)
    char.HHV = hhv_daf*1000*char.MW
    char.LHV = max(char.HHV-a[1]/2*44010.,0.)
    char.default(properties=('mu','kappa','sigma'))
    chemicals.append(char); by_ID['Biochar'] = char
    hydro = molecular_hydrotreating_yields(pyro['oil_ultimate'],by_ID,config.hydrotreater_hydrogen_dry_oil)
    sulfide = tmo.Chemical('SulfidingAgent',search_ID='75-18-3',phase='l')
    chemicals.append(sulfide)
    for ID in ('StabilizerCatalyst','HydrotreaterCatalyst','HydrocrackerCatalyst','CoolingChemicals','BoilerChemicals'):
        c = tmo.Chemical.blank(ID,phase='s',MW=1.)
        c.default(); c.Hf=c.HHV=c.LHV=0.; chemicals.append(c)
    chemicals=tmo.Chemicals(chemicals); chemicals.compile()
    chemicals.set_alias('Water','7732-18-5')
    for name,ID in GENERIC_NAMES.items(): chemicals.set_alias(ID,name)
    pyro.update(chemical_property_audit=audit,table_resolutions=list(TABLE_RESOLUTIONS),
        char_whole_hhv_mj_kg=whole_hhv,char_whole_ultimate=dict(zip('CHONS',map(float,whole/100))),
        char_ash_fraction=ash_percent/100,char_property_basis='F-4 elemental targets; F-3 Schobert HHV; graphite Cp/density analogue')
    # Explicit ideal activity model: oligomer UNIFAC interaction data are absent.
    # Native VLE still uses each compound's Psat; no synthetic oil boiling point.
    thermo=tmo.Thermo(chemicals,Gamma=tmo.equilibrium.IdealActivityCoefficients)
    return thermo,composition,pyro,hydro
