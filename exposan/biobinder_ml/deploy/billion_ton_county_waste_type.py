# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''

"""Export BT23 county waste inventories with a CWNS-based sludge fate audit.

Requires pandas, numpy, openpyxl, geopandas and a spatial-index backend.
Use --json-output PATH --no-excel to prepare an external spreadsheet export.
"""

import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

DATA_DIR = Path(__file__).resolve().parent / 'Data' / 'Billion Ton'
CSV_PATH = DATA_DIR / 'billionton_23_wastes_download20251002-021830.csv'
OUTPUT_PATH = DATA_DIR / 'county_waste_scenarios_comparison_near_term_BT23_with_sludge.xlsx'
SOURCE_DIR = DATA_DIR / 'BT23_sludge_sources'
BT23_URL = 'https://www.energy.gov/documents/beto-2023-billion-ton-report'
METHODS_URL = ('https://static-content.springer.com/esm/art:10.1038%2Fs44221-025-00485-w/'
               'MediaObjects/44221_2025_485_MOESM1_ESM.pdf')
REPO_COMMIT = '7679ed497df02bfef3438706de0d1fac92d953bd'
REPO_URL = f'https://github.com/jiananf2/US_WWTP_GHG/tree/{REPO_COMMIT}'
RAW_URL = f'https://raw.githubusercontent.com/jiananf2/US_WWTP_GHG/{REPO_COMMIT}/'
CODE_URL = f'https://github.com/jiananf2/US_WWTP_GHG/blob/{REPO_COMMIT}/GHG_accounting/WWTP_GHG_accounting.py'
BOUNDARY_URL = 'https://www2.census.gov/geo/tiger/GENZ2018/shp/cb_2018_us_county_500k.zip'
SOURCE_FILES = {
    'wastewater_treatment_plants_additional_information.xlsx':
        'supplementary_databases/wastewater_treatment_plants_additional_information.xlsx',
    'all_wwtps_data_070124.csv': 'GHG_accounting/input_data/all_wwtps_data_070124.csv',
    'tt_assignments_2022.csv': 'GHG_accounting/input_data/tt_assignments_2022.csv',
}
# BT23 section 3.3, pp. 54-55: manure moisture is 87-91% of wet mass;
# 89% is the midpoint assumption, not a separately reported BT23 point value.
# https://www.energy.gov/documents/beto-2023-billion-ton-report
MANURE_MOISTURE = (0.87 + 0.91) / 2

# Supplementary Methods Table S23: unknown non-incinerating fate is LF/LA.
# Published code uses 24/(24+60); the table rounds this share to 28.6%.
# https://github.com/jiananf2/US_WWTP_GHG/blob/7679ed497df02bfef3438706de0d1fac92d953bd/GHG_accounting/WWTP_GHG_accounting.py#L60-L69
SLUDGE_FALLBACK_LANDFILL = 24 / (24 + 60)

# 1 US short ton = 2000 lb = 907.18474 kg (exact).
# https://www.nist.gov/pml/special-publication-811/nist-guide-si-appendix-b8
KG_PER_SHORT_TON = 907.18474
EPA_BASE = 'https://www.epa.gov/facts-and-figures-about-materials-waste-and-recycling/'


def resource_rules():
    """Return resource-level moisture and landfill assumptions."""
    rules = {}

    def add(names, group, moisture, landfill, basis, source):
        for name in names:
            rules[name] = dict(group=group, moisture=moisture, landfill=landfill,
                               landfill_basis=basis, landfill_source=source)

    # All moisture values below: BT23 section 3.3, wet-basis fractions.
    # Food=75%, paper=5.5%, plastics=2%, rubber/leather=6%, textiles=10%,
    # wood=15%, yard=60%, sludge=90%.
    # https://www.energy.gov/documents/beto-2023-billion-ton-report
    # EPA 2019: about 60% of residential/retail/food-service waste landfilled.
    # https://www.epa.gov/facts-and-figures-about-materials-waste-and-recycling/food-material-specific-data
    add(['Food waste, residential', 'Food waste, nonresidential'], 'Food Wastes',
        0.75, 0.60, 'EPA 2019 national proxy: approximately 60%',
        EPA_BASE + 'food-material-specific-data')
    # No manure landfill rate is reported by BT23. Zero is a scenario assumption.
    # BT23 available manure is not equivalent to landfilled manure.
    # https://www.energy.gov/documents/beto-2023-billion-ton-report
    add(['Manure, beef', 'Manure, dairy', 'Manure, swine'], 'Manure Wastes',
        MANURE_MOISTURE, 0.0, 'Scenario assumption: no manure landfill diversion', BT23_URL)
    # BT23 Table 3.5: county paper/plastics are already landfilled supply.
    # Factor 1 retains source supply; it is not their landfill/generation fraction.
    # https://www.energy.gov/documents/beto-2023-billion-ton-report
    add(['Plastics'], 'Plastics', 0.02, 1.0, 'Already-landfilled county supply; no second reduction', BT23_URL)
    add(['Paper and paperboard'], 'Paper, Cardboard & MSW Organics', 0.055, 1.0,
        'Already-landfilled county supply; no second reduction', BT23_URL)
    # EPA 2018: 4990/9160 thousand wet short tons landfilled/generated.
    # https://www.epa.gov/facts-and-figures-about-materials-waste-and-recycling/rubber-and-leather-material-specific-data
    add(['Rubber and leather'], 'MSW Organics other', 0.06, 4990 / 9160,
        'EPA 2018 national proxy: 4990/9160 thousand wet short tons',
        EPA_BASE + 'rubber-and-leather-material-specific-data')
    # EPA 2018: 11300/17030 thousand wet short tons landfilled/generated.
    # https://www.epa.gov/facts-and-figures-about-materials-waste-and-recycling/textiles-material-specific-data
    add(['Textiles'], 'MSW Organics other', 0.10, 11300 / 17030,
        'EPA 2018 national proxy: 11300/17030 thousand wet short tons',
        EPA_BASE + 'textiles-material-specific-data')
    # EPA 2018: 10530/35400 thousand wet short tons landfilled/generated.
    # https://www.epa.gov/facts-and-figures-about-materials-waste-and-recycling/yard-trimmings-material-specific-data
    add(['Yard waste'], 'Green, Yard, Wood & Agricultural Wastes', 0.60, 10530 / 35400,
        'EPA 2018 national proxy: 10530/35400 thousand wet short tons',
        EPA_BASE + 'yard-trimmings-material-specific-data')
    # BT23 Table 3.1: clean wood available/total=5.6/22.6 million wet tons.
    # Section 3.3.3 subtracts recycled/combusted clean wood. This rounded national
    # unutilized-supply ratio is a landfill proxy, not a measured county landfill rate.
    # https://www.energy.gov/documents/beto-2023-billion-ton-report
    add(['Urban wood, clean'], 'Green, Yard, Wood & Agricultural Wastes', 0.15, 5.6 / 22.6,
        'BT23 clean-wood available/total proxy: 5.6/22.6 million wet short tons', BT23_URL)
    add(['Sludge'], 'Wastewater Sludge', 0.90, None,
        'County paper residual-solids landfill share transferred to BT23 generation', METHODS_URL)
    return rules


def normalize_fips(values):
    """Normalize numeric/text county identifiers, preserving leading zeros."""
    result = values.astype('string').str.replace(r'\.0$', '', regex=True).str.zfill(5)
    if not result.str.fullmatch(r'\d{5}').fillna(False).all():
        raise ValueError('Invalid county FIPS code.')
    return result


def download_sources(source_dir):
    """Cache immutable inputs and record URLs and SHA256 hashes."""
    source_dir.mkdir(parents=True, exist_ok=True)
    urls = {name: RAW_URL + path for name, path in SOURCE_FILES.items()}
    urls['cb_2018_us_county_500k.zip'] = BOUNDARY_URL
    provenance = {'github_commit': REPO_COMMIT, 'files': {}}
    for name, url in urls.items():
        path = source_dir / name
        if not path.exists():
            with urlopen(url, timeout=120) as response:
                payload = response.read()
            temporary = path.with_suffix(path.suffix + '.part')
            temporary.write_bytes(payload)
            temporary.replace(path)
        provenance['files'][name] = dict(url=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    (source_dir / 'provenance.json').write_text(json.dumps(provenance, indent=2), encoding='utf-8')


def assign_facility_counties(facilities, counties, source_dir):
    """Map points to 2018 counties with bounded, same-state shoreline repair."""
    import geopandas as gpd

    # Census 2018 preserves BT23's eight CT counties and Valdez-Cordova geography.
    # https://www2.census.gov/geo/tiger/GENZ2018/shp/cb_2018_us_county_500k.zip
    polygons = gpd.read_file(source_dir / 'cb_2018_us_county_500k.zip').to_crs(4326)
    polygons['GEOID'] = normalize_fips(polygons.GEOID)
    state_prefix = counties.assign(prefix=counties.fips.str[:2]).groupby('state').prefix.first()
    facilities = facilities.copy()
    facilities['expected_state_fips'] = facilities.STATE_CODE.map(state_prefix)
    if facilities[['LATITUDE', 'LONGITUDE', 'expected_state_fips']].isna().any().any():
        raise ValueError('Missing facility coordinates or state.')
    points = gpd.GeoDataFrame(facilities, geometry=gpd.points_from_xy(
        facilities.LONGITUDE, facilities.LATITUDE), crs=4326)
    joined = gpd.sjoin(points, polygons[['GEOID', 'NAME', 'STATEFP', 'geometry']],
                       how='left', predicate='intersects')
    if joined.index.duplicated().any():
        raise ValueError('Facility intersects multiple counties.')
    joined['county_assignment_method'] = '2018 polygon intersection'
    joined['county_assignment_distance_m'] = 0.0
    repair = joined.GEOID.isna() | joined.STATEFP.ne(joined.expected_state_fips)
    projected = polygons.to_crs(5070)
    # Generalized cartographic boundaries can exclude shoreline infrastructure.
    # Explicit repair assumption: nearest county in reported state, maximum 2000 m.
    # https://www.census.gov/programs-surveys/geography/guidance/geo-areas/geographic-boundaries.html
    for state_fips in joined.loc[repair, 'expected_state_fips'].unique():
        idx = joined.index[repair & joined.expected_state_fips.eq(state_fips)]
        nearest = gpd.sjoin_nearest(points.loc[idx].to_crs(5070),
            projected.loc[projected.STATEFP.eq(state_fips), ['GEOID', 'NAME', 'STATEFP', 'geometry']],
            how='left', max_distance=2000, distance_col='distance_m')
        if nearest.index.duplicated().any() or nearest.GEOID.isna().any():
            raise ValueError('County assignment needs manual resolution within 2 km.')
        for col in ['GEOID', 'NAME', 'STATEFP']:
            joined.loc[idx, col] = nearest.loc[idx, col]
        joined.loc[idx, 'county_assignment_method'] = 'Same-state nearest polygon within 2 km'
        joined.loc[idx, 'county_assignment_distance_m'] = nearest.loc[idx, 'distance_m']
    if joined.GEOID.isna().any() or joined.STATEFP.ne(joined.expected_state_fips).any():
        raise ValueError('Unresolved county/state assignment.')
    output = pd.DataFrame(joined.drop(columns=['geometry', 'index_right']))
    output = output.rename(columns={'GEOID': 'fips', 'NAME': 'assigned_county_name'})
    if not output.fips.isin(counties.fips).all():
        raise ValueError('Facility lies outside BT23 county geography.')
    return output


def theoretical_solids(trains):
    """Reproduce the paper's flow/technology model before and after digestion."""
    d = trains.copy()
    d['LAGOON_UNCATEGORIZED'] = d[['LAGOON_OTHER', 'STBL_POND']].max(axis=1)
    categories = [
        ('B1 B1E B4 D1 D1E F1 F1E G1 G1E H1 H1E N1 N1E O1 O1E', 0.2636, 0.425),
        ('B2 D2 E2P G2 N2 O2', 0.2636, 0.475),
        ('B3 B5 B6 D3 D5 D6 G3 G5 G6 O3 O5 O6', 0.2636, 0.0),
        ('C1 C1E I1 I1E LAGOON_ANAER LAGOON_FAC', 0.131, 0.425),
        ('C2 E2 I2 LAGOON_AER', 0.131, 0.475),
        ('C3 C5 C6 I3 I5 I6', 0.131, 0.0),
    ]
    train_cols = [c for names, _, _ in categories for c in names.split()] + ['LAGOON_UNCATEGORIZED']
    count = d[train_cols].sum(axis=1)
    if count.lt(1).any():
        raise ValueError('Missing treatment-train assignment.')
    flow = d.FLOW_2022_MGD_FINAL / count
    ae = (d.LAGOON_AER * flow).sum()
    an = ((d.LAGOON_ANAER + d.LAGOON_FAC) * flow).sum()
    categories.append(('LAGOON_UNCATEGORIZED', 0.131, (ae * 0.475 + an * 0.425) / (ae + an)))
    raw = pd.Series(0.0, index=d.index)
    residual = raw.copy()
    # Supplementary Methods Eqs. S1-S3: primary=0.156 kg/m3; secondary with
    # primary=0.1076 kg/m3, without primary=0.131 kg/m3; VS/TS=0.6.
    # AD VS destruction=42.5%, aerobic=47.5%; TS reductions=25.5%,28.5%.
    # US million gallons=3785.411784 m3; 365 days/year.
    # https://static-content.springer.com/esm/art:10.1038%2Fs44221-025-00485-w/MediaObjects/44221_2025_485_MOESM1_ESM.pdf
    for names, yield_kg_m3, reduction in categories:
        mass = d[names.split()].sum(axis=1) * flow * yield_kg_m3 * 3785.411784 * 365
        raw += mass
        residual += mass * (1 - 0.6 * reduction)
    return pd.DataFrame({'CWNS_NUM': d.CWNS_NUM, 'model_raw_kg_yr': raw,
                         'model_post_digestion_kg_yr': residual})


def build_sludge_audit(master, counties, source_dir):
    """Transfer county residual-solids disposition shares to BT23 sludge mass."""
    geo = pd.read_csv(source_dir / 'all_wwtps_data_070124.csv')
    masses = pd.read_excel(source_dir / 'wastewater_treatment_plants_additional_information.xlsx')
    columns = ['wastewater solids landfill [kg/year]',
               'wastewater solids land application [kg/year]',
               'wastewater solids incineration [kg/year]']
    if len(masses) != 15863 or masses[columns].isna().any().any() or masses[columns].lt(0).any().any():
        raise ValueError('Invalid published sludge inventory.')
    facilities = masses.merge(geo, left_on='CWNS code', right_on='CWNS_ID',
                               how='left', validate='one_to_one', indicator=True)
    if not facilities._merge.eq('both').all():
        raise ValueError('Incomplete CWNS mass/location join.')
    facilities = assign_facility_counties(facilities.drop(columns='_merge'), counties, source_dir)
    model = theoretical_solids(pd.read_csv(source_dir / 'tt_assignments_2022.csv'))
    facilities = facilities.merge(model, left_on='CWNS code', right_on='CWNS_NUM', validate='one_to_one')
    facilities['paper_residual_dry_kg_yr'] = facilities[columns].sum(axis=1)
    grouped = facilities.groupby('fips')[columns + ['paper_residual_dry_kg_yr',
        'model_raw_kg_yr', 'model_post_digestion_kg_yr']].sum()
    grouped['CWNS_facilities'] = facilities.groupby('fips').size()
    grouped = grouped.rename(columns={columns[0]: 'paper_landfill_dry_kg_yr',
        columns[1]: 'paper_land_application_dry_kg_yr', columns[2]: 'paper_incineration_dry_kg_yr'})
    sludge = master.loc[master.resource.eq('Sludge')].groupby('fips').production_total.sum()
    audit = counties.merge(grouped.reset_index(), on='fips', how='left', validate='one_to_one')
    audit['BT23_sludge_record_present'] = audit.fips.isin(sludge.index)
    audit['BT23_sludge_dry_short_tons_yr'] = audit.fips.map(sludge).fillna(0.0)
    audit['CWNS_facilities'] = audit.CWNS_facilities.fillna(0).astype(int)
    known = audit.paper_residual_dry_kg_yr.gt(0)
    audit['Sludge_Landfill_Fraction'] = SLUDGE_FALLBACK_LANDFILL
    audit.loc[known, 'Sludge_Landfill_Fraction'] = (
        audit.loc[known, 'paper_landfill_dry_kg_yr'] / audit.loc[known, 'paper_residual_dry_kg_yr'])
    audit['Landfill_Share_Method'] = 'Paper Table S23 fallback: unknown fate, LF/LA=24/60'
    audit.loc[known, 'Landfill_Share_Method'] = 'County sum(paper LF dry kg)/sum(all paper residual dry kg)'
    audit['BT23_Sludge_Status'] = np.where(audit.BT23_sludge_record_present,
        'BT23 total generation record', 'No BT23 sludge record; export zero is not verified absence')
    audit['Estimated_BT23_landfilled_dry_short_tons_yr'] = (
        audit.BT23_sludge_dry_short_tons_yr * audit.Sludge_Landfill_Fraction)
    if not audit.Sludge_Landfill_Fraction.between(0, 1).all():
        raise ValueError('Sludge landfill fraction outside [0,1].')
    facilities.to_csv(source_dir / 'facility_county_sludge_audit.csv', index=False)
    audit.to_csv(source_dir / 'county_sludge_audit.csv', index=False)
    return audit, facilities


def build_workbook_data(master, counties, audit, facilities):
    """Build county outputs, assumptions and cross-source verification."""
    rules = resource_rules()
    d = master.loc[master.resource.isin(rules)].copy()
    if not d.production_unit.eq('dt').all():
        raise ValueError('Selected records must be dry-short-ton quantities.')
    if d.duplicated(['fips', 'resource']).any():
        raise ValueError('Duplicate county/resource records.')
    d['group'] = d.resource.map(lambda r: rules[r]['group'])
    d['moisture'] = d.resource.map(lambda r: rules[r]['moisture'])
    d['landfill'] = d.resource.map(lambda r: rules[r]['landfill'])
    is_sludge = d.resource.eq('Sludge')
    d.loc[is_sludge, 'landfill'] = d.loc[is_sludge, 'fips'].map(audit.set_index('fips').Sludge_Landfill_Fraction)
    # BT23 section 3.3 moisture is water/wet mass; wet=dry/(1-moisture).
    # https://www.energy.gov/documents/beto-2023-billion-ton-report
    d['dry'] = pd.to_numeric(d.production_total, errors='raise')
    d['wet'] = d.dry / (1 - d.moisture)
    d['lf_dry'] = d.dry * d.landfill
    d['lf_wet'] = d.wet * d.landfill
    if not np.isfinite(d[['dry', 'wet', 'lf_dry', 'lf_wet']]).all().all() or d.dry.lt(0).any():
        raise ValueError('Invalid output mass.')
    grouped = d.groupby(['fips', 'group'])[['dry', 'wet', 'lf_dry', 'lf_wet']].sum()
    groups = sorted({r['group'] for r in rules.values()})
    sheets = {}
    for name, dry, wet, suffix in [('All Waste Available', 'dry', 'wet', ''),
        ('Only Landfilled Portion', 'lf_dry', 'lf_wet', '_Landfilled')]:
        out = counties.copy()
        for metric, label in [(dry, 'Dry'), (wet, 'Wet')]:
            pivot = grouped[metric].unstack('group').reindex(counties.fips).fillna(0)
            for group in groups:
                out[f'{group}{suffix}_{label}_Tons_Year'] = pivot[group].to_numpy()
        for label in ['Dry', 'Wet']:
            cols = [f'{g}{suffix}_{label}_Tons_Year' for g in groups]
            out[f'Total{suffix}_{label}_Tons_Year'] = out[cols].sum(axis=1)
        sheets[name] = out
    assumptions = []
    for resource, r in rules.items():
        assumptions.append(dict(Resource=resource, Group=r['group'],
            Moisture_Wet_Basis=r['moisture'], Landfill_Fraction=r['landfill'],
            Moisture_Basis='BT23 section 3.3; manure uses midpoint of 87-91%',
            Moisture_Source=BT23_URL, Landfill_Basis=r['landfill_basis'],
            Landfill_Source=r['landfill_source']))
    sheets['Resource Assumptions'] = pd.DataFrame(assumptions)
    sheets['Sludge County Audit'] = audit
    mass = 'BT23_sludge_dry_short_tons_yr'
    bt_total = audit[mass].sum()
    bt_conus = audit.loc[~audit.state.isin(['AK', 'HI']), mass].sum()
    paper_total = facilities.paper_residual_dry_kg_yr.sum() / KG_PER_SHORT_TON
    paper_lf = facilities['wastewater solids landfill [kg/year]'].sum() / KG_PER_SHORT_TON
    raw = facilities.model_raw_kg_yr.sum() / KG_PER_SHORT_TON
    post = facilities.model_post_digestion_kg_yr.sum() / KG_PER_SHORT_TON
    fallback = audit.Landfill_Share_Method.str.contains('fallback')
    summary = [
        ('BT23 national sludge', bt_total, 'dry US short tons/year', '50 states + DC; total generation', BT23_URL),
        ('BT23 contiguous-US sludge', bt_conus, 'dry US short tons/year', 'Excludes AK and HI for geographic comparability', BT23_URL),
        ('BT23 national sludge wet', bt_total / 0.1, 'wet US short tons/year', '90% moisture; not measured facility wet mass', BT23_URL),
        ('Paper published residual sludge', paper_total, 'dry US short tons/year', '15863 facilities; mixed reported and modeled post-treatment solids', REPO_URL),
        ('Paper published landfilled residual sludge', paper_lf, 'dry US short tons/year', 'Published landfill route before share transfer to BT23', REPO_URL),
        ('CWNS model before solids digestion', raw, 'dry US short tons/year', 'Process model for all facilities; no reported-mass substitution', METHODS_URL),
        ('CWNS model after solids digestion', post, 'dry US short tons/year', 'Same model and flows; includes volatile-solids destruction', METHODS_URL),
        ('CWNS modeled digestion mass reduction', raw - post, 'dry US short tons/year', 'Difference isolates digestion within one model', METHODS_URL),
        ('BT23 contiguous-US / paper residual', bt_conus / paper_total, 'ratio', 'Comparison only; not a calibration multiplier', METHODS_URL),
        ('BT23 estimated landfilled sludge', audit.Estimated_BT23_landfilled_dry_short_tons_yr.sum(), 'dry US short tons/year', 'BT23 mass times county paper share; hybrid estimate, not observed disposal', METHODS_URL),
        ('CWNS facilities', len(facilities), 'facilities', 'Unique IDs with coordinates and published residual masses', REPO_URL),
        ('CWNS assigned counties', facilities.fips.nunique(), 'counties', 'Census 2018 boundaries', BOUNDARY_URL),
        ('BT23 counties without sludge records', int((~audit.BT23_sludge_record_present).sum()), 'counties', 'Export zero means absent record, not measured zero', BT23_URL),
        ('Counties using sludge fate fallback', int(fallback.sum()), 'counties', 'Includes counties without BT23 sludge records', METHODS_URL),
        ('Positive-BT23 counties using fate fallback', int((audit[mass].gt(0) & fallback).sum()), 'counties', 'Unknown fate uses Table S23 LF/LA default', METHODS_URL),
        ('Facility shoreline/state assignment repairs', int(facilities.county_assignment_method.str.contains('nearest').sum()), 'facilities', 'Nearest polygon in reported state; maximum 2000 m', BOUNDARY_URL),
        ('Output interpretation', None, '', 'Most resources are totals; paper/plastics are already-landfilled county supply. All Waste Available is not total generation for every resource.', BT23_URL),
        ('Sludge landfill interpretation', None, '', 'Treated-residual disposal shares are assumed transferable to BT23 generation. No second digestion reduction is applied to BT23 mass.', METHODS_URL),
        ('Comparison interpretation', None, '', 'BT23 near-term wet waste uses earlier 2017 generation work; CWNS uses 2022 flows/treatment. Years, flow, treatment coverage, reporting and digestion differ.', BT23_URL),
        ('BT23 underlying generation study', None, '', 'Milbrandt et al. (2018) modeled primary-plus-secondary solids from 14969 POTWs, about 12.5 Tg dry solids/year; BT23 export is 12.472 Tg/year. These are approximate source-level agreement, not identical inventories.', 'https://doi.org/10.1016/j.resconrec.2018.05.023'),
        ('Manure landfill interpretation', None, '', 'Zero is a scenario assumption, not evidence that no manure is ever landfilled.', BT23_URL),
        ('Paper methods', None, '', '2124 facilities have reported biosolids; other masses/fates are modeled. Unknown non-incinerating fate uses 24/(24+60), rounded to 28.6% in Table S23.', METHODS_URL),
    ]
    sheets['Sludge Verification'] = pd.DataFrame(summary, columns=['Metric', 'Value', 'Units', 'Interpretation', 'Source'])
    return sheets


def export_excel(sheets, output_path):
    """Write flat tables with explicit units, sources and audit methods."""
    from openpyxl.styles import Alignment, Font, PatternFill
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(output_path, engine='openpyxl') as writer:
        for name, frame in sheets.items():
            frame.to_excel(writer, sheet_name=name, index=False)
            sheet = writer.sheets[name]
            sheet.freeze_panes = 'D2' if 'fips' in frame else 'B2'
            sheet.auto_filter.ref = sheet.dimensions
            for cell in sheet[1]:
                cell.font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
                cell.fill = PatternFill('solid', fgColor='244D60')
                cell.alignment = Alignment(wrap_text=True, vertical='center')
            sheet.row_dimensions[1].height = 90
            for i, col in enumerate(frame.columns, 1):
                numeric = pd.api.types.is_numeric_dtype(frame[col])
                letter = sheet.cell(1, i).column_letter
                sheet.column_dimensions[letter].width = 25 if numeric else min(65, max(16, len(col) + 2))
                for row in sheet.iter_rows(min_row=2, min_col=i, max_col=i):
                    cell = row[0]
                    cell.font = Font(name='Arial', size=10)
                    if numeric:
                        cell.number_format = '0.0%' if 'Fraction' in col or col == 'Moisture_Wet_Basis' else '#,##0.00'
            if name == 'Sludge Verification':
                for row in sheet.iter_rows(min_row=2):
                    for cell in row:
                        cell.alignment = Alignment(wrap_text=True, vertical='top')
                    sheet.row_dimensions[row[0].row].height = 48
            if name == 'Sludge County Audit':
                sheet.column_dimensions['A'].width = 10
                sheet.column_dimensions['B'].width = 29
                sheet.column_dimensions['C'].width = 9
                for letter in ['N', 'O']:
                    sheet.column_dimensions[letter].width = 65
                for row in sheet.iter_rows(min_row=2):
                    for cell in row:
                        cell.alignment = Alignment(wrap_text=True, vertical='top')
                    sheet.row_dimensions[row[0].row].height = 45


def main():
    """Compile the reproducible county export and source audits."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=CSV_PATH)
    parser.add_argument('--output', type=Path, default=OUTPUT_PATH)
    parser.add_argument('--source-dir', type=Path, default=SOURCE_DIR)
    parser.add_argument('--json-output', type=Path)
    parser.add_argument('--no-excel', action='store_true')
    args = parser.parse_args()
    if args.no_excel and args.json_output is None:
        parser.error('--no-excel requires --json-output')
    master = pd.read_csv(args.input, dtype={'fips': str})
    master = master.loc[master.scenario_name.eq('near-term')].copy()
    master['fips'] = normalize_fips(master.fips)
    selected = master.loc[master.resource.isin(resource_rules())]
    counties = selected[['fips', 'county', 'state']].drop_duplicates().sort_values('fips').reset_index(drop=True)
    if counties.fips.duplicated().any():
        raise ValueError('Conflicting county names/states.')
    print('Caching published inputs...', flush=True)
    download_sources(args.source_dir)
    print('Assigning CWNS facilities to compatible county geography...', flush=True)
    audit, facilities = build_sludge_audit(master, counties, args.source_dir)
    sheets = build_workbook_data(master, counties, audit, facilities)
    if args.json_output:
        payload = {name: json.loads(frame.to_json(orient='split', index=False, double_precision=15))
                   for name, frame in sheets.items()}
        args.json_output.parent.mkdir(parents=True, exist_ok=True)
        args.json_output.write_text(json.dumps(payload, allow_nan=False), encoding='utf-8')
    if not args.no_excel:
        export_excel(sheets, args.output)
        print(f'Exported: {args.output}', flush=True)
    print(sheets['Sludge Verification'].iloc[:16, :3].to_string(index=False))


if __name__ == '__main__':
    main()
