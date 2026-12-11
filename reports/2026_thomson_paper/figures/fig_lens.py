#!/usr/bin/env python3
"""
The ponderomotive lens, two PDFs:
  fig_lens.pdf (Sec. IV.E, one column): the dressing factor d_1(r) of the fundamental (spec 17, on-axis, local plane wave:
      no path term, i.e. model 2) of simulated 10 um runs, N_c = 30, at the peak of each run's spectrum: LG_0^0 at
      a0 = 0.1, LG_0^2 and LG_2^2 at a0 = 0.25. Top: arg d_1 relative to an undressed electron (A = 0), with the laser
      profile |u|^2 (shaded, normalized); bottom: |d_1|/max|d_1|, against r/w0.
  fig_lens_curve.pdf (Supplemental Sec. S4 E): (a) the waist position z0/Z_* of the fundamental's best LG mode against
      a0^2 N_c, from the model with d_N and the path (model 3; lines, N_c = 30 solid, 8 dashed), with the four simulated
      maps (circles); faint where the best single-mode share is below SHARE_MIN, where a single waist does not describe
      the beam; (b) that share, same lines and points. From prelim/fig_lg/analysis/lens_curve.csv (lens_curve.py) and
      lg_table.csv (simulated points).

Usage: python3 fig_lens.py [--preview DIR]
Output: ~/Dropbox/pub/ms/2026-Thomson/TeX/figures/{fig_lens,fig_lens_curve}.pdf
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
# (mode, a0, label, colour) of fig_lens.pdf; omega from prelim/fig_lg/analysis/lg_modes.csv
PROFILES = [((0, 0), 0.1, r'LG$_0^0$, $a_0=0.1$', 'k'), ((0, 2), 0.25, r'LG$_0^2$, $a_0=0.25$', 'tab:blue'),
            ((2, 2), 0.25, r'LG$_2^2$, $a_0=0.25$', 'tab:red')]
N_C = 30
SHARE_MIN = 0.6
LENS_SIZE, CURVE_SIZE = (3.4, 2.6), (5.0, 2.1)
plt.rcParams.update({'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6,
                     'legend.fontsize': 6, 'mathtext.fontset': 'cm', 'axes.linewidth': 0.6})


def dressing_profile(p, l, a0, omega_ratio):
    A_ref = 0.5 * a0 ** 2
    k1 = OMEGA_L * D ** 2 / (1.0 + A_ref) / C
    k_ratio = omega_ratio * k1 * LAMBDA_L / (2.0 * math.pi)
    tau = 2.0 * math.pi * N_C
    xi = np.linspace(-6.0 * tau, 6.0 * tau, lg._DRESSING_XI_POINTS)
    r = np.linspace(0.0, 2.5 * W0, 501)
    profile = lg.laser_intensity_profile(r, p, l, W0)
    # The local plane-wave d_N (no path term): the path factor [f(r, z_L)/f(r, 0)]^N is singular at the radial nodes of
    # the laser mode, where the source u^N vanishes; it changes arg d_N by ~0.05 rad elsewhere (spec 17 test B).
    # Last entry: an undressed electron (A = 0), the phase reference.
    d = lg.dressing_factor(np.append(r, 0.0), 1, k_ratio, np.append(A_ref * profile, 0.0),
                           (xi, np.exp(-xi ** 2 / tau ** 2)), D=D)
    return r / W0, d[:-1] / d[-1], profile


def lens_figure():
    modes = pd.read_csv(os.path.join(ANALYSIS, 'lg_modes.csv')).set_index('id')
    fig, (ax_p, ax_m) = plt.subplots(2, 1, figsize=LENS_SIZE, sharex=True, height_ratios=(2.2, 1))
    fig.subplots_adjust(left=0.12, right=0.985, bottom=0.12, top=0.985, hspace=0)
    for (p, l), a0, label, color in PROFILES:
        omega = float(modes.loc[f'10um_LG{p}{l}_a0_{a0:g}_N1_map'.replace('.', 'p'), 'omega'])
        x, d, profile = dressing_profile(p, l, a0, omega)
        phase = np.unwrap(np.angle(d))
        phase -= 2.0 * np.pi * np.round(phase[-1] / (2.0 * np.pi))
        ax_p.fill_between(x, 0, profile / profile.max(), color=color, alpha=0.08, lw=0)
        ax_p.plot(x, phase, color=color, lw=1.0, label=label)
        ax_m.plot(x, np.abs(d) / np.abs(d).max(), color=color, lw=1.0)
        i = int(np.argmax(phase))
        print(f'{label}: omega {omega}, max phase {phase[i]:.3f} rad at r/w0 = {x[i]:.3f}; axis {phase[0]:.3f}, '
              f'edge {phase[-1]:.3f}; |d|/max: axis {abs(d[0])/abs(d).max():.3f}, min {abs(d).min()/abs(d).max():.3f}')
    ax_p.set_xlim(0, 2.5)
    ax_p.set_ylim(-0.1, 2.3)
    ax_m.set_ylim(0.4, 1.08)
    ax_m.set_xlabel(r'$r/w_0$', labelpad=1)
    ax_p.set_ylabel(r'arg $d_1$ (rad)')
    ax_m.set_ylabel(r'$|d_1|$ (norm.)')
    fig.align_ylabels([ax_p, ax_m])
    ax_p.tick_params(direction='in', labelbottom=False)
    ax_m.tick_params(direction='in')
    ax_p.legend(loc='upper right', frameon=False, handlelength=1.6, borderaxespad=0.3, labelspacing=0.25)
    return fig


def curve_figure():
    curve = pd.read_csv(os.path.join(ANALYSIS, 'lens_curve.csv'))
    sim = pd.read_csv(os.path.join(ANALYSIS, 'lg_table.csv'))
    sim = sim[(sim['at'] == 'peak') & (sim['N'] == 1)]
    fig = plt.figure(figsize=CURVE_SIZE)
    W, H = CURVE_SIZE
    b, h = 0.33, H - 0.33 - 0.12
    ax_z = fig.add_axes([0.5 / W, b / H, 1.85 / W, h / H])
    ax_s = fig.add_axes([3.0 / W, b / H, 1.85 / W, h / H])
    for mode, (_, label, color) in MODES.items():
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
    for ax, tag in ((ax_z, 'a'), (ax_s, 'b')):
        ax.set_xscale('log')
        ax.set_xlim(0.05, 8)
        ax.set_xlabel(r'$a_0^2N_c$', labelpad=1)
        ax.text(0.02, 0.98, f'({tag})', transform=ax.transAxes, va='top', ha='left')
    ax_s.set_ylim(0.4, 1.06)
    ax_z.axhline(0.5, color='0.8', lw=0.4)
    ax_z.set_ylabel(r'$z_0/Z_*$', labelpad=1)
    ax_s.set_ylabel('best single-mode share', labelpad=1)
    ax_s.axhline(SHARE_MIN, color='0.8', lw=0.4)
    ax_s.legend(loc='lower left', frameon=False, handlelength=2.0, borderaxespad=0.2, labelspacing=0.2)
    return fig


def main():
    preview = _ARGS[_ARGS.index('--preview') + 1] if '--preview' in _ARGS else None
    os.makedirs(OUT, exist_ok=True)
    for name, make in (('fig_lens', lens_figure), ('fig_lens_curve', curve_figure)):
        fig = make()
        path = os.path.join(OUT, f'{name}.pdf')
        fig.savefig(path, dpi=300)
        if preview:
            fig.savefig(os.path.join(preview, f'{name}.png'), dpi=220)
        plt.close(fig)
        print(path)


if __name__ == '__main__':
    main()
