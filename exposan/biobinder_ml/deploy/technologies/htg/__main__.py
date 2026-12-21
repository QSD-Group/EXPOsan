# -*- coding: utf-8 -*-
'''
EXPOsan: Exposition of sanitation and resource recovery systems

This module is developed by:
    Ali Ahmad <aliahmad1331@gmail.com>

This module is under the University of Illinois/NCSA Open Source License.
Please refer to https://github.com/QSD-Group/EXPOsan/blob/main/LICENSE.txt
for license details.
'''
"""Run the common mixed-feed HTG baselines into an ignored tmp directory."""
from pathlib import Path
import os,sys

folder=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path[:]=[p for p in sys.path if Path(p or '.').resolve()!=folder]
repo=folder.parents[4]
for candidate in (folder.parents[1],repo,repo.parent/'biosteam',repo.parent/'thermosteam',repo.parent/'QSDsan'):
    if candidate.is_dir():sys.path.insert(0,str(candidate))
os.environ.setdefault('NUMBA_CACHE_DIR',str(folder/'tmp/numba'))
os.environ.setdefault('MPLCONFIGDIR',str(folder/'tmp/mpl'))


def main():
    import argparse
    from technologies.htg.reporting import run_baselines,run_perturbations
    from technologies._capacity import DEFAULT_UPTIME_RATIO
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--route',choices=('methane','hydrogen','both'),default='both')
    parser.add_argument('--output-directory',type=Path,default=folder/'tmp/baselines')
    parser.add_argument('--dry-short-tons-day',type=float,default=110.)
    parser.add_argument('--uptime-ratio','--capacity-uptime-ratio',dest='uptime_ratio',type=float,default=None,
        help='Annual online fraction; defaults to the comparison schedule (330/365), without resizing nameplate feed')
    parser.add_argument('--perturbations',action='store_true',help='Run lipid +10% and protein +10% after the common baselines')
    args=parser.parse_args()
    if args.perturbations and (args.route!='both' or args.dry_short_tons_day!=110. or
                              args.uptime_ratio not in (None,DEFAULT_UPTIME_RATIO)):
        parser.error('--perturbations uses both common 110 dry short ton/day nameplate baselines at 330/365 uptime')
    run_baselines(args.output_directory,routes=('methane','hydrogen') if args.route=='both' else (args.route,),
        dry_short_tons_day=args.dry_short_tons_day,uptime_ratio=args.uptime_ratio)
    if args.perturbations:
        run_perturbations(folder/'tmp/perturbations',baseline_directory=args.output_directory)


if __name__=='__main__':main()
