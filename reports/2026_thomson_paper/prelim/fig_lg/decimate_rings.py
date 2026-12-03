#!/usr/bin/env python3
"""
Ring-decimation check for the fig_lg maps (is 512 / 1024 rings enough at a larger screen distance?).

On an equal-area circular screen at fixed angular coverage, the wavefront-curvature phase between neighbouring rings is
k theta_max^2 Z / (2 N_R): keeping every f-th ring of a run at Z has the same phase step as an f Z screen with the
original N_R. This writes, for each map id and each f, a copy of the run with only rings i = 0, f, 2f, ... (up to the
last multiple of f, so the outermost < f rings are dropped: R_max shrinks by < 1% in r^2) and a config with the matching
N_R and R_max, to be fitted by analyse_lg.py:

  python3 decimate_rings.py [--factors 2 4] [--out ~/output_tests/fig_lg_decimation] [ids ...]
  python3 analyse_lg.py --root ~/output_tests/fig_lg_decimation --out-name decimation_f4 <id>_dec4 ...

Copies: <out>/<id>_dec<f>/<run timestamp>/{radiation_field.dat, config.cfg, run_log.txt}.
"""
import argparse
import glob
import math
import os
import re
import shutil
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyse_lg import DEFAULT_IDS, latest_run  # noqa: E402


def config_value(text, key):
    match = re.search(rf'^{key}\s+(\S+)\s*(\S*)', text, re.M)
    return float(match.group(1)), match.group(2)


def decimate(run, out_run, f):
    config = open(os.path.join(run, 'config.cfg')).read()
    N_R = int(config_value(config, 'circular_detector_N_R')[0])
    N_phi = int(config_value(config, 'circular_detector_N_phi')[0])
    R_min, unit_min = config_value(config, 'circular_detector_R_min')
    R_max, unit_max = config_value(config, 'circular_detector_R_max')
    if R_min != 0.0:
        raise ValueError(f'{run}: R_min = {R_min}, only R_min = 0 is handled')
    last = (N_R - 1) // f * f
    new_N_R = last // f + 1
    new_R_max = R_max * math.sqrt(last / (N_R - 1))       # equal-area: r_i^2 = i R_max^2 / (N_R - 1)

    os.makedirs(out_run, exist_ok=True)
    header = []
    with open(os.path.join(run, 'radiation_field.dat')) as src:
        for line in src:
            if not line.startswith('#'):
                break
            header.append(line)
    data = pd.read_csv(os.path.join(run, 'radiation_field.dat'), sep=' ', comment='#')
    ring = data['i_screen'] // N_phi
    keep = data[(ring % f == 0) & (ring <= last)].copy()
    keep['i_screen'] = (keep['i_screen'] // N_phi) // f * N_phi + keep['i_screen'] % N_phi
    with open(os.path.join(out_run, 'radiation_field.dat'), 'w') as dst:
        dst.writelines(header)
        keep.to_csv(dst, sep=' ', index=False, float_format='%.17g')

    config = re.sub(r'^circular_detector_N_R\s+\S+', f'circular_detector_N_R   {new_N_R}', config, flags=re.M)
    config = re.sub(r'^circular_detector_R_max\s+\S+(\s*\S*)', rf'circular_detector_R_max {new_R_max:.10g}\1', config,
                    flags=re.M)
    with open(os.path.join(out_run, 'config.cfg'), 'w') as dst:
        dst.write(config)
    shutil.copy(os.path.join(run, 'run_log.txt'), out_run)
    return new_N_R, new_R_max, unit_max


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('ids', nargs='*', default=DEFAULT_IDS)
    parser.add_argument('--root', default=os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg'))
    parser.add_argument('--out', default=os.path.expanduser('~/output_tests/fig_lg_decimation'))
    parser.add_argument('--factors', type=int, nargs='+', default=[2, 4])
    args = parser.parse_args(argv)
    for run_id in args.ids:
        run = latest_run(args.root, run_id)
        if run is None:
            print(f'{run_id}: no finished run, skipped')
            continue
        for f in args.factors:
            out_run = os.path.join(args.out, f'{run_id}_dec{f}', os.path.basename(run))
            N_R, R_max, unit = decimate(run, out_run, f)
            print(f'{run_id} f = {f}: N_R {N_R}, R_max {R_max:.6g} {unit} -> {out_run}', flush=True)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
