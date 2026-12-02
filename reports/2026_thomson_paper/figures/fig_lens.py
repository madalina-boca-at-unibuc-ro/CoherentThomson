#!/usr/bin/env python3
"""
Sec. IV.E figure (the ponderomotive lens), one PDF row of three panels:
  (a) the dressing factor d_N(r) of the fundamental (spec 17, on-axis, local plane wave: no path term) for LG_0^2 and
      LG_2^2 at a0 = 0.25, N_c = 30, 10 um, at the peak of each run's spectrum: arg[d_N(r)/d_N(0)] (solid) and
      |d_N(r)|/max|d_N| (dashed) against r/w0, with the laser profile |u|^2 (grey, normalized) for reference;
  (b) the waist position z0/Z_* of the fundamental's best LG mode against a0^2 N_c, from the d_N model (lines;
      N_c = 30 solid, N_c = 8 dashed), with the four simulated maps (open circles); drawn faint where the best
      single-mode share is below SHARE_MIN, where a single waist does not describe the beam;
  (c) that best single-mode share against a0^2 N_c, same lines and points.
Data: (b), (c) from prelim/fig_lg/analysis/lens_curve.csv (lens_curve.py) and lg_table.csv (simulated points); (a)
computed here (seconds).

Usage: python3 fig_lens.py [--preview PNG]
Output: ~/Dropbox/pub/ms/2026-Thomson/TeX/figures/fig_lens.pdf
"""
import math
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'py_scripts'))
sys.path.insert(0, os.path.join(REPO, 'py_scripts', 'radiation'))
sys.argv, _ARGS = sys.argv[:1], sys.argv[1:]   # the py_scripts modules read sys.argv at import
import lg_decomposition as lg  # noqa: E402

ANALYSIS = os.path.join(HERE, '..', 'prelim', 'fig_lg', 'analysis')
OUT = os.path.expanduser('~/Dropbox/pub/ms/2026-Thomson/TeX/figures')
C = 137.035999084
OMEGA_L = 0.004556
LAMBDA_L = 2.0 * math.pi * C / OMEGA_L
W0 = 10.0 * LAMBDA_L
D = math.sqrt(1.0 + 13.483 ** 2) + 13.483
MODES = {'LG02': ((0, 2), r'LG$_0^2$', 'tab:blue'), 'LG22': ((2, 2), r'LG$_2^2$', 'tab:red')}
A0_PANEL_A, NC_PANEL_A = 0.25, 30
SHARE_MIN = 0.6
FIG_SIZE = (7.0, 2.1)
plt.rcParams.update({'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6,
                     'legend.fontsize': 6, 'mathtext.fontset': 'cm', 'axes.linewidth': 0.6})


def dressing_profile(mode, omega_ratio):
    (p, l), _, _ = MODES[mode]
    A_ref = 0.5 * A0_PANEL_A ** 2
    k1 = OMEGA_L * D ** 2 / (1.0 + A_ref) / C
    k_ratio = omega_ratio * k1 * LAMBDA_L / (2.0 * math.pi)
    tau = 2.0 * math.pi * NC_PANEL_A
    xi = np.linspace(-6.0 * tau, 6.0 * tau, lg._DRESSING_XI_POINTS)
    r = np.linspace(0.0, 2.5 * W0, 501)
    profile = lg.laser_intensity_profile(r, p, l, W0)
    # The local plane-wave d_N (no path term): the path factor [f(r, z_L)/f(r, 0)]^N is singular at the radial nodes of
    # the laser mode, where the source u^N vanishes; it changes arg d_N by ~0.05 rad elsewhere (spec 17 test B).
    d = lg.dressing_factor(r, 1, k_ratio, A_ref * profile, (xi, np.exp(-xi ** 2 / tau ** 2)), D=D)
    return r / W0, d, profile


def main():
    preview = _ARGS[_ARGS.index('--preview') + 1] if '--preview' in _ARGS else None
    curve = pd.read_csv(os.path.join(ANALYSIS, 'lens_curve.csv'))
    sim = pd.read_csv(os.path.join(ANALYSIS, 'lg_table.csv'))
    sim = sim[(sim['at'] == 'peak') & (sim['N'] == 1)]
    fig = plt.figure(figsize=FIG_SIZE)
    W, H = FIG_SIZE
    b, h = 0.33, H - 0.33 - 0.12
    ax_d = fig.add_axes([0.5 / W, b / H, 1.68 / W, h / H])
    ax_z = fig.add_axes([2.75 / W, b / H, 1.75 / W, h / H])
    ax_s = fig.add_axes([5.1 / W, b / H, 1.75 / W, h / H])

    for mode, ((p, l), label, color) in MODES.items():
        omega = float(sim[(sim['mode'] == mode) & (sim['a0'] == A0_PANEL_A)]['omega'].iloc[0])
        x, d, profile = dressing_profile(mode, omega)
        phase = np.unwrap(np.angle(d / d[0]))
        ax_d.fill_between(x, 0, profile / profile.max(), color=color, alpha=0.08, lw=0)
        ax_d.plot(x, phase, color=color, lw=0.9, label=rf'{label}: arg $d_1$')
        ax_d.plot(x, np.abs(d) / np.abs(d).max(), color=color, lw=0.8, ls=(0, (3, 1.5)), label=r'$|d_1|$')
        for N_c, ls in ((30, '-'), (8, (0, (3, 1.5)))):
            c = curve[(curve['mode'] == mode) & (curve['N_c'] == N_c)].sort_values('a0sq_Nc')
            q, z0, sh = c['a0sq_Nc'].to_numpy(), c['z0_over_Zstar'].to_numpy(), c['best_share'].to_numpy()
            good = sh >= SHARE_MIN
            last = np.max(np.nonzero(good)[0]) if good.any() else -1
            ax_z.plot(q[:last + 1], z0[:last + 1], color=color, lw=0.9, ls=ls)
            ax_z.plot(q[last:], z0[last:], color=color, lw=0.6, ls=ls, alpha=0.3)
            ax_s.plot(q, sh, color=color, lw=0.9, ls=ls, label=rf'{label}, $N_c={N_c}$')
        s = sim[sim['mode'] == mode]
        q_sim = s['a0'] ** 2 * 30.0
        ax_z.plot(q_sim, s['z0_over_Zstar'], 'o', mfc='none', mec=color, ms=4.5, mew=0.8)
        ax_s.plot(q_sim, s['best_share'], 'o', mfc='none', mec=color, ms=4.5, mew=0.8)

    ax_d.axhline(0, color='0.8', lw=0.4)
    ax_d.set_xlim(0, 2.5)
    ax_d.set_xlabel(r'$r/w_0$', labelpad=1)
    ax_d.set_ylabel(r'arg $d_1$ (rad), $|d_1|$', labelpad=1)
    ax_d.legend(loc='lower left', frameon=False, ncol=2, handlelength=1.6, columnspacing=0.8, borderaxespad=0.2,
                labelspacing=0.2)
    lo, hi = ax_d.get_ylim()
    ax_d.set_ylim(lo - 0.45 * (hi - lo), hi)                 # room for the legend below the curves
    for ax in (ax_z, ax_s):
        ax.set_xscale('log')
        ax.set_xlim(0.05, 8)
        ax.set_xlabel(r'$a_0^2N_c$', labelpad=1)
    ax_z.axhline(0.5, color='0.8', lw=0.4)
    ax_z.set_ylabel(r'$z_0/Z_*$', labelpad=1)
    ax_s.set_ylabel('best single-mode share', labelpad=1)
    ax_s.axhline(SHARE_MIN, color='0.8', lw=0.4)
    ax_s.legend(loc='lower left', frameon=False, handlelength=2.0, borderaxespad=0.2, labelspacing=0.2)
    for ax, tag in zip((ax_d, ax_z, ax_s), 'abc'):
        ax.text(0.02, 0.98, f'({tag})', transform=ax.transAxes, va='top', ha='left')
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, 'fig_lens.pdf')
    fig.savefig(path, dpi=300)
    if preview:
        fig.savefig(preview, dpi=200)
    plt.close(fig)
    print(path)


if __name__ == '__main__':
    main()
