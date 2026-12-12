#!/usr/bin/env python3
"""
Omega scan across the line, simulation vs model (not in the paper; results kept outside the paper folders).

Reads the 12 cluster runs 10um_LG02_a0_{0p25,1p0}_N{1,2}_map_oscan{0,1,2} (LG (0, 2), 10 um; 4 frequencies each,
12 per line) from --root (default ~/Dropbox/work/output/omega_scan_2026-12), and at every frequency:
  - fits the LG basis to E_- of the simulated field as analyse_lg.py does for the peak maps (p <= 8, 25 waists,
    61 waist positions in [-1.5, 1.5] Z_*): best p, its share, w / w0, z0 / Z_*;
  - the model-3 fidelity of the coherent-source prediction (spec 17: u^N d_N with the laser mode along the path).
Then plots them over the model-3 scan of omega_scan.py (analysis/omega_scan.csv; refitted basis, coarser grid).

Output in --root: omega_scan_sim.{csv,md}, omega_scan_compare.{png,pdf}.
Usage: python3 compare_omega_scan.py [--root DIR] [--processes 3] [--replot]
"""
import argparse
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyse_lg as al  # noqa: E402

CASES = [('0p25', 0.25, 30), ('1p0', 1.0, 8)]


def one(job):
    run_dir, a0, nc = job
    rows = al.analyse(run_dir, p_max=8, n_w0=25, n_z0=61, z0_span=1.5)
    lens = {round(r['omega'], 6): r for r in al.lens_rows(run_dir)}
    out = []
    for r in rows:
        lr = lens.get(round(r['omega'], 6), {})
        out.append({'a0': a0, 'N_c': nc, 'N': r['N'], 'omega': r['omega'], 'best_p': r['best_p'],
                    'best_share': r['best_share'], 'w_over_w0': r['w0_fit_over_w0'], 'z0_over_Zstar': r['z0_over_Zstar'],
                    'w_edge': r['w0_edge'], 'z0_edge': r['z0_edge'], 'plus_fraction': r['plus_fraction'],
                    'l_impurity': r['l_impurity'], 'fid_dN': lr.get('fid_dN', np.nan),
                    'fid_path': lr.get('fid_path', np.nan), 'run': os.path.relpath(run_dir)})
    return out


def plot(sim, model, out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    col = {1: '#1f6fb4', 2: '#d1502a'}
    fig, axs = plt.subplots(4, 2, figsize=(10, 10.5), sharex='col', constrained_layout=True)
    for j, (_, a0, nc) in enumerate(CASES):
        for N in (1, 2):
            m = model[(model.a0 == a0) & (model.N == N)].sort_values('omega')
            s = sim[(sim.a0 == a0) & (sim.N == N)].sort_values('omega')
            if s.empty:
                continue
            om_pk = m.omega[m.spectrum.idxmax()]
            xm, xs = m.omega / om_pk - 1, s.omega / om_pk - 1
            c = col[N]
            panels = [('refit_w', 'w_over_w0', r'$w/w_0$'), ('refit_z0', 'z0_over_Zstar', r'$z_0/Z_*$'),
                      ('refit_share', 'best_share', 'share of best mode')]
            for i, (km, ks, lab) in enumerate(panels):
                ax = axs[i, j]
                ax.plot(xm, m[km], '-', color=c, lw=1, alpha=0.6, label=f'$N={N}$ model 3')
                ax.plot(xs, s[ks], 'o', color=c, ms=5, mfc='none', mew=1.3, label=f'$N={N}$ simulation')
                ax.set_ylabel(lab)
                if ks == 'best_share':
                    for xx, yy, p in zip(xs, s[ks], s.best_p):
                        ax.annotate(str(int(p)), (xx, yy), textcoords='offset points', xytext=(0, 6),
                                    ha='center', fontsize=7, color=c)
            ax = axs[3, j]
            ax.semilogy(xs, 1 - s.fid_path, 'o-', color=c, ms=4, label=f'$N={N}$, model 3')
            ax.semilogy(xs, 1 - s.fid_dN, 's:', color=c, ms=3, alpha=0.6, label=f'$N={N}$, model 2')
            ax.set_ylabel(r'$1-\mathcal{F}$')
            for i in range(4):                         # model spectrum as shading
                tw = axs[i, j].twinx()
                tw.fill_between(xm, 0, m.spectrum, color=c, alpha=0.07, lw=0)
                tw.set_ylim(0, 1.05)
                tw.set_yticks([])
                axs[i, j].set_zorder(tw.get_zorder() + 1)
                axs[i, j].patch.set_visible(False)
        axs[0, j].set_title(rf'$a_0={a0:g}$, $N_c={nc}$')
        axs[3, j].set_xlabel(r'$\omega/\omega_{\rm peak}-1$ (model peak)')
        axs[2, j].set_ylim(0, 1)
        axs[0, j].legend(fontsize=7)
        axs[3, j].legend(fontsize=7)
    fig.suptitle('LG$_0^2$, 10 µm: best LG mode across the line, simulation (circles, numbers: best $p$) '
                 'vs model 3 (lines); shading: model spectrum', fontsize=10)
    for ext in ('png', 'pdf'):
        fig.savefig(out + '.' + ext, dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', default=os.path.expanduser('~/Dropbox/work/output/omega_scan_2026-12'))
    ap.add_argument('--replot', action='store_true', help='table and plot from omega_scan_sim.csv, no fits')
    ap.add_argument('--processes', type=int, default=3)    # each fit uses ~10 threads
    a = ap.parse_args()
    if a.replot:
        sim = pd.read_csv(os.path.join(a.root, 'omega_scan_sim.csv'))
        return report(sim, a.root)
    jobs = []
    for tag, a0, nc in CASES:
        for N in (1, 2):
            for k in range(3):
                run = al.latest_run(a.root, f'10um_LG02_a0_{tag}_N{N}_map_oscan{k}')
                if run is None:
                    print(f'missing: a0 {tag} N {N} oscan{k}')
                else:
                    jobs.append((run, a0, nc))
    with Pool(min(a.processes, len(jobs))) as pool:
        rows = [r for part in pool.map(one, jobs) for r in part]
    sim = pd.DataFrame(rows).sort_values(['a0', 'N', 'omega'])
    sim.to_csv(os.path.join(a.root, 'omega_scan_sim.csv'), index=False)
    report(sim, a.root)


def report(sim, root):
    class A: pass
    a = A(); a.root = root
    cols = ['a0', 'N_c', 'N', 'omega', 'best_p', 'best_share', 'w_over_w0', 'z0_over_Zstar', 'fid_dN', 'fid_path']
    with open(os.path.join(a.root, 'omega_scan_sim.md'), 'w') as f:
        f.write('Simulated LG content across the line (compare_omega_scan.py); w in laser w0, z0 in Z_*\n\n')
        f.write(al.to_markdown(sim[cols]) + '\n')
    print(sim[cols].to_string(index=False))
    model = pd.read_csv(os.path.join(HERE, 'analysis', 'omega_scan.csv'))
    plot(sim, model, os.path.join(a.root, 'omega_scan_compare'))
    print(f'written {a.root}/omega_scan_sim.{{csv,md}}, omega_scan_compare.{{png,pdf}}')


if __name__ == '__main__':
    main()
