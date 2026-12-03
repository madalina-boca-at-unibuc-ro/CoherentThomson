#!/usr/bin/env python3
"""
Sec. IV.D/E table from the fig_lg map runs: per (mode, a0, N) the angular momentum per photon, helicity and l purity, and the LG content of E_- from a (w0, z0) scan with a wider p basis than run_all.sh's default
(lg_decomposition.decompose_run, called directly: the run folders and their run_log.txt are not touched).

  python3 analyse_lg.py [--p-max 8] [--n-w0 25] [--n-z0 61] [--z0-span 1.5] [--root ~/Dropbox/work/output/paper_2026/prelim/fig_lg] [ids ...]
  python3 analyse_lg.py --fixed-from analysis/lg_table.csv --out-name zscan_fixed <ids incl. _Z2, _Z4, _R2048>

  python3 analyse_lg.py --lens [--root ...] [ids ...]       # spec 17: lens fidelity table, analysis/lens_table.{csv,md}

Writes analysis/<out-name>.{csv,md} (default lg_table) next to this script (and prints the markdown table).
--lens skips the LG fits and tabulates the coherent-source prediction of E_- (spec 17): fidelity without dressing,
with d_N, its phase only and magnitude only, with the screen-angle term, with the laser mode along the path, and both;
all use each electron's own direction in the single-electron angular factor (the _centred columns: from the sheet
centre, the pre-2026-12-02 default).
Default ids: the 8 peak maps (stage 2) and the 2 a0 = 0.1 maps at omega_N,ref (stage 1, two harmonics each).
Lengths: w0 in units of the laser's w0 (10 lambda_L); z0 (waist position of the fitted basis, from the sheet, along the
propagation) in units of Z_* = k_1,ref w0^2/2 (scaled_parameters.py's value in run_log.txt).
"""
import argparse
import glob
import math
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'py_scripts'))
sys.path.insert(0, os.path.join(REPO, 'py_scripts', 'radiation'))
from radiation.lg_decomposition import decompose_run, series_waist  # noqa: E402

DEFAULT_IDS = ([f'10um_{m}_a0_{a}_N{N}_map' for a in ('0p1', '0p25') for m in ('LG02', 'LG22') for N in (1, 2)]
               + ['10um_LG02_a0_0p1_map', '10um_LG22_a0_0p1_map'])


def latest_run(root, run_id):
    runs = sorted(glob.glob(os.path.join(root, run_id, '*', 'radiation_field.dat')))
    return os.path.dirname(runs[-1]) if runs else None


def log_value(text, key):
    match = re.search(rf'^\s*{re.escape(key)}\s+(\S+)', text, re.M)
    return float(match.group(1)) if match else np.nan


def observables(text):
    """Lambda_zz/P_z and theory per i_omega from plot_observables' section."""
    out = {}
    block = text.split('OAM-to-energy ratios (plot_observables.py)')[-1]
    for line in block.splitlines():
        parts = line.split()
        if len(parts) == 4 and parts[0].isdigit():
            out[int(parts[0])] = (float(parts[2]), float(parts[3]))
        elif out and not parts:
            break
    return out


def base_id(run_id):
    """The stage-2 map an id derives from (`_Z2`, `_Z4`, `_R2048`, `_dec4` suffixes removed)."""
    return re.sub(r'_(Z\d+|R\d+|dec\d+)$', '', run_id)


def analyse(run, p_max, n_w0, n_z0, z0_span, fixed=None):
    """fixed: None (scan), or a dict N -> (w0 / laser w0, z0 / Z_*): fit only at that one (w0, z0) per harmonic."""
    text = open(os.path.join(run, 'run_log.txt')).read()
    Z_star = log_value(text, 'Z_star')                # lambda_L
    theta_star = log_value(text, 'theta_star')        # rad
    w0_laser = log_value(text, 'w0_over_lambda')      # lambda_L
    obs = observables(text)
    field = os.path.join(run, 'radiation_field.dat')
    if fixed is None:
        z0_values = np.linspace(-z0_span, z0_span, n_z0) * Z_star
        _, summary, context = decompose_run(field, ['minus'], p_max=p_max, n_w0=n_w0,
                                            z0_spec=','.join(f'{z:.6g}' for z in z0_values), z0_unit='lambda')
    else:
        summary = []
        for N, (w0_rel, z0_rel) in fixed.items():
            _, part, context = decompose_run(field, ['minus'], harmonic=N, p_max=p_max,
                                             w0_spec=f'{w0_rel * w0_laser:.10g}', w0_unit='lambda',
                                             z0_spec=f'{z0_rel * Z_star:.10g}', z0_unit='lambda')
            summary += part
    lam = context['lambda_L']
    rows = []
    for s in summary:
        fit = s['fit']
        if fit is None:
            continue
        l_target = s['modes'][0][1]
        l_fft, frac = s['azimuthal']
        purity = float(frac[l_fft == l_target].sum())
        shares = np.abs(fit['proj']) ** 2 / s['norm_sq']
        best = int(np.argmax(shares))
        p_shares = {f'share_p{p}': float(v) for (p, _), v in zip(s['modes'], shares)}
        # Best single mode at the laser's own waist plane (z0 = 0), for comparison with the z0 scan.
        row = {'omega': s['omega'], 'N': s['N'], 'J': s['J'], 'l': l_target,
               'Lambda_over_P': obs.get(s['i_omega'], (np.nan, np.nan))[0],
               'Lambda_over_P_theory': obs.get(s['i_omega'], (np.nan, np.nan))[1],
               'plus_fraction': 1.0 - s['helicity_fraction'], 'l_impurity': 1.0 - purity,
               'best_p': s['modes'][best][0], 'best_share': float(shares[best]),
               'sum_share': float(shares.sum()), 'eps': fit['eps'],
               'w0_fit_over_w0': s['w0_best'] / lam / w0_laser, 'z0_over_Zstar': s['z0_best'] / lam / Z_star,
               'z0_edge': bool(s['z0_edge_of_scan']), 'w0_edge': bool(s['edge_of_scan']),
               'edge_fraction': s['edge_fraction']}
        series = s.get('series')
        if series is not None and np.isfinite(series['w0']):
            row.update(series_w0_over_w0=series['w0'] / lam / w0_laser, series_z0_over_Zstar=series['z0'] / lam / Z_star,
                       series_abs_t=abs(series['t']))
        row.update(p_shares)
        rows.append(row)
    return rows


def lens_rows(run):
    """Spec 17 lens fidelities of E_- for every harmonic of one run (prediction only, all variants)."""
    field = os.path.join(run, 'radiation_field.dat')
    _, summary, context = decompose_run(field, ['minus'], prediction_only=True, angular=True, path=True)
    lam = context['lambda_L']
    w0_laser = log_value(open(os.path.join(run, 'run_log.txt')).read(), 'w0_over_lambda')
    rows = []
    for s in summary:
        p = s['prediction']
        if not isinstance(p, dict):
            print(f"  N = {s['N']}: no prediction ({p})")
            continue
        d, path = p['dressed'], p['path']
        rows.append({'omega': s['omega'], 'N': s['N'], 'D': p['D'], 'fid_bare': p['fidelity'],
                     'fid_dN': d['fidelity'], 'fid_phase': d['phase_only'], 'fid_abs': d['abs_only'],
                     'fid_angular': p['angular']['fidelity'],
                     'fid_path': path['fidelity'] if isinstance(path, dict) else np.nan,
                     'fid_path_angular': path.get('fidelity_with_angular', np.nan) if isinstance(path, dict) else np.nan,
                     'fid_bare_centred': p['fidelity_centred'], 'fid_dN_centred': d['fidelity_centred'],
                     'fid_path_centred': path['fidelity_centred'] if isinstance(path, dict) else np.nan,
                     'abs_d0': d['abs_d0'], 'r_pk_over_w0': d['r_pk'] / lam / w0_laser, 'abs_d_pk': d['abs_d_pk'],
                     'phase_pk': d['phase_pk'], 'outside': p['outside']})
    return rows


def to_markdown(frame):
    """Plain markdown table (no tabulate dependency); floats to 4 significant digits."""
    def fmt(v):
        return f'{v:.4g}' if isinstance(v, float) else str(v)
    lines = ['| ' + ' | '.join(frame.columns) + ' |', '|' + '---|' * len(frame.columns)]
    lines += ['| ' + ' | '.join(fmt(v) for v in row) + ' |' for row in frame.itertuples(index=False)]
    return '\n'.join(lines)


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('ids', nargs='*', default=DEFAULT_IDS)
    parser.add_argument('--root', default=os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg'))
    parser.add_argument('--out-name', default='lg_table', help='analysis/<name>.{csv,md} (default lg_table)')
    parser.add_argument('--p-max', type=int, default=8)
    parser.add_argument('--n-w0', type=int, default=25)
    parser.add_argument('--n-z0', type=int, default=61)
    parser.add_argument('--z0-span', type=float, default=1.5, help='z0 scan over +-span Z_* (default 1.5)')
    parser.add_argument('--fixed-from', metavar='CSV',
                        help="no scan: fit each id at the (w0, z0) of its stage-2 map's row (base id, same N) in this "
                             "table (e.g. analysis/lg_table.csv), so the Z test compares shares in one fixed basis")
    parser.add_argument('--lens', action='store_true',
                        help='spec 17: only the coherent-source prediction fidelities -> analysis/lens_table.{csv,md}')
    args = parser.parse_args(argv)

    if args.lens:
        return lens_main(args)
    rows = []
    for run_id in args.ids:
        run = latest_run(args.root, run_id)
        if run is None:
            print(f'{run_id}: no finished run, skipped')
            continue
        mode, a0 = re.match(r'10um_(LG\d\d)_a0_(\w+?)_', run_id).groups()
        fixed = None
        if args.fixed_from:
            ref = pd.read_csv(args.fixed_from)
            ref = ref[ref['id'] == base_id(run_id)]
            if ref.empty:
                print(f'{run_id}: no row for {base_id(run_id)} in {args.fixed_from}, skipped')
                continue
            fixed = {int(r.N): (r.w0_fit_over_w0, r.z0_over_Zstar) for r in ref.itertuples()}
        for row in analyse(run, args.p_max, args.n_w0, args.n_z0, args.z0_span, fixed):
            rows.append({'id': run_id, 'mode': mode, 'a0': float(a0.replace('p', '.')),
                         'at': 'peak' if re.search(r'_N\d_map', run_id) else 'ref',
                         'dec': int(re.search(r'_dec(\d+)$', run_id).group(1)) if '_dec' in run_id else 1,
                         'Z_factor': int(re.search(r'_Z(\d+)$', run_id).group(1)) if re.search(r'_Z\d+$', run_id) else 1,
                         'N_R': int(re.search(r'_R(\d+)$', run_id).group(1)) if re.search(r'_R\d+$', run_id) else 0,
                         **row,
                         'run': os.path.basename(run)})
        print(f'{run_id}: done', flush=True)

    table = pd.DataFrame(rows).sort_values(['at', 'mode', 'a0', 'N', 'dec', 'N_R', 'Z_factor'])
    out_dir = os.path.join(HERE, 'analysis')
    os.makedirs(out_dir, exist_ok=True)
    table.to_csv(os.path.join(out_dir, f'{args.out_name}.csv'), index=False, float_format='%.6g')
    cols = ['mode', 'a0', 'N', 'at', 'dec', 'Z_factor', 'N_R', 'omega', 'l', 'Lambda_over_P', 'Lambda_over_P_theory', 'plus_fraction',
            'l_impurity', 'best_p', 'best_share', 'sum_share', 'w0_fit_over_w0', 'z0_over_Zstar', 'z0_edge', 'w0_edge',
            'series_w0_over_w0', 'series_z0_over_Zstar', 'series_abs_t', 'edge_fraction']
    cols += sorted(c for c in table.columns if c.startswith('share_p'))
    md = to_markdown(table[[c for c in cols if c in table.columns]])
    with open(os.path.join(out_dir, f'{args.out_name}.md'), 'w') as f:
        basis = (f'fixed (w0, z0) from {os.path.basename(args.fixed_from)}' if args.fixed_from else
                 f'n_w0 {args.n_w0}, n_z0 {args.n_z0} z0 over +-{args.z0_span} Z_*')
        f.write(f'p_max {args.p_max}, {basis} (N_R 0: the stage-2 ring count)\n\n')
        f.write(md + '\n')
    print(md)


def lens_main(args):
    rows = []
    for run_id in args.ids:
        run = latest_run(args.root, run_id)
        if run is None:
            print(f'{run_id}: no finished run, skipped')
            continue
        mode, a0 = re.match(r'10um_(LG\d\d)_a0_(\w+?)_', run_id).groups()
        for row in lens_rows(run):
            rows.append({'id': run_id, 'mode': mode, 'a0': float(a0.replace('p', '.')),
                         'at': 'peak' if re.search(r'_N\d_map', run_id) else 'ref', **row, 'run': os.path.basename(run)})
        print(f'{run_id}: done', flush=True)
    table = pd.DataFrame(rows).sort_values(['at', 'mode', 'a0', 'N'])
    out_dir = os.path.join(HERE, 'analysis')
    os.makedirs(out_dir, exist_ok=True)
    name = args.out_name if args.out_name != 'lg_table' else 'lens_table'
    table.to_csv(os.path.join(out_dir, f'{name}.csv'), index=False, float_format='%.8g')
    cols = ['mode', 'a0', 'N', 'at', 'omega', 'D', 'fid_bare', 'fid_dN', 'fid_phase', 'fid_abs', 'fid_angular',
            'fid_path', 'fid_path_angular', 'fid_bare_centred', 'fid_dN_centred', 'fid_path_centred', 'abs_d0', 'r_pk_over_w0', 'abs_d_pk', 'phase_pk', 'outside']
    frame = table[cols].copy()
    md_lines = ['| ' + ' | '.join(cols) + ' |', '|' + '---|' * len(cols)]
    for r in frame.itertuples(index=False):
        md_lines.append('| ' + ' | '.join(
            (f'{v:.6f}' if c.startswith('fid') else f'{v:.4g}') if isinstance(v, float) else str(v)
            for c, v in zip(cols, r)) + ' |')
    md = '\n'.join(md_lines)
    with open(os.path.join(out_dir, f'{name}.md'), 'w') as f:
        f.write('Spec 17 lens fidelities of E_- (coherent-source prediction, 1 = the whole field explained up to one '
                'complex scale); fid_angular: screen-angle term (17 angles); fid_path: laser mode along the path; '
                'fid_path_angular: both. All use each electron\'s own direction in the single-electron angular factor; '
                '_centred: the earlier factor from the sheet centre.\n\n')
        f.write(md + '\n')
    print(md)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
