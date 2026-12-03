# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Simulate paired systems and save physical reviews before financial analysis."""
import argparse
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
folder = Path(__file__).resolve().parent
# A directly executed package must not shadow the external chemicals library.
sys.path[:] = [p for p in sys.path if Path(p or '.').resolve() != folder]
repo = folder.parents[4]
for candidate in (folder.parents[1], repo, repo.parent/'biosteam',
                  repo.parent/'thermosteam', repo.parent/'QSDsan'):
    if candidate.is_dir(): sys.path.insert(0,str(candidate))
os.environ.setdefault('NUMBA_CACHE_DIR',str(folder/'tmp'/'numba'))
os.environ.setdefault('MPLCONFIGDIR',str(folder/'tmp'/'mpl'))

from technologies.pyrolysis import create_scenarios
from technologies.pyrolysis.validation import reference_review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--capacity-tpd',type=float,default=100.)
    parser.add_argument('--feedstock',default='food',choices=('food','fog','green','manure','sludge'))
    parser.add_argument('--output',type=Path,default=folder/'results'/'review.json')
    parser.add_argument('--reference-review',action='store_true')
    parser.add_argument('--review-matrix',action='store_true')
    args = parser.parse_args()
    if args.reference_review:
        data = reference_review()
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8')
        for name,row in data['metrics'].items():
            print(name,round(row['simulated'],5),'vs',row['report'],row['unit'],row['within_tolerance'])
        print('Saved',args.output)
        return
    if args.review_matrix:
        data = {}
        for feed in ('food','fog','green','manure','sludge'):
            for capacity in (1.,100.,2000.):
                for scenario,result in create_scenarios(capacity,feedstock=feed).items():
                    review = result.design['validation']
                    result.tea()
                    key = f'{feed}_{capacity:g}_{scenario}'
                    data[key] = dict(validation=review,inventory_annual=result.inventory_annual)
                    print(key,review['numerical_checks_passed'],flush=True)
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8')
        print('Saved',args.output)
        return
    cases = create_scenarios(args.capacity_tpd,feedstock=args.feedstock)
    data = {k:dict(validation=r.design['validation'],design=r.design,
        inventory_annual=r.inventory_annual,equipment=r.equipment,
        streams_kg_h=r.streams_kg_h,tea=r.tea()) for k,r in cases.items()}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8')
    for key,result in cases.items():
        review = result.design['validation']
        print(key, 'physical checks:',review['numerical_checks_passed'],
              'mass residual kg/h:',review['mass_residual_kg_h'],
              'HHV MJ/kg:',{k:round(v['hhv_mj_kg'],3) for k,v in review['product_quality'].items()})
    print('Saved',args.output)


if __name__ == '__main__': main()
