#!/usr/bin/env python3
"""
Fidelities of the coherent-source models (spec 17: u^N, u^N d_N, with the laser mode along the path) for the Fig. 3 maps
(prelim/fig_maps: LG (0, 2), a0 = 1, N_c = 8, 10 um, at the spectral peaks): the a0 = 1 rows of Table II.
Output: analysis/lens_a0_1.csv (columns as lens_table.csv).   Usage: python3 lens_a0_1.py
"""
import os
import sys

sys.argv = sys.argv[:1]
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_lg as an

ROOT = os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_maps')
rows = []
for N in (1, 2):
    run_id = f'10um_a0_1p0_Nc8_N{N}'
    run = an.latest_run(ROOT, run_id)
    _, summary, _ = an.decompose_run(os.path.join(run, 'radiation_field.dat'), ['minus'], prediction_only=True, path=True)
    (s,) = summary
    p = s['prediction']
    rows.append(dict(id=run_id, mode='LG02', a0=1.0, N_c=8, at='peak', omega=s['omega'], N=s['N'], fid_bare=p['fidelity'],
                     fid_dN=p['dressed']['fidelity'], fid_path=p['path']['fidelity'], run=os.path.basename(run.rstrip('/'))))
t = pd.DataFrame(rows)
t.to_csv(os.path.join(HERE, 'analysis', 'lens_a0_1.csv'), index=False, float_format='%.8g')
print(t.to_string())
