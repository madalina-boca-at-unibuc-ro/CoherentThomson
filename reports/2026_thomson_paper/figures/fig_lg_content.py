#!/usr/bin/env python3
"""
Sec. IV.D figure (Laguerre-Gaussian content of the emitted harmonics): one PDF, four cases (CASES), panels joined in a
row with common axes. For E_- of each case at its spectral peak:
  (top)    the largest single-mode share max_p |a_p|^2 / int |E_-|^2 (p = 0..P_MAX) against the basis waist w/w0 (log) and
           waist position z0/Z_*; cross: the maximum; dotted line: the sheet (z0 = 0);
  (bottom) the coefficients a_p at that maximum in the complex plane, |a_p|^2 = power share, dominant one real: filled,
           simulation; open, the spec 17 model (laser mode^N times d_N with the laser mode along the path, each
           electron's own direction), projected on the same basis after fitting its one complex scale.
The scan is radial: E_- is a pure e^{il phi} (l purity >= 1 - 2.3e-6), so it is first averaged over each ring.

Data: latest run of each id under ROOT. Cache: <ROOT>/_cache_fig_lg_content/<id>__radial__<run>.npz (--recompute).
The three-panel version (N = 2 only) is in the git history before 2026-12-11.

Usage: python3 fig_lg_content.py [--out PDF] [--png PNG] [--recompute]
Output: ~/Dropbox/pub/ms/2026-Thomson/TeX/figures/fig_lg_content.pdf
"""
import argparse
import glob
import math
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator, FormatStrFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'py_scripts'))
sys.path.insert(0, os.path.join(REPO, 'py_scripts', 'radiation'))
sys.argv, _ARGS = sys.argv[:1], sys.argv[1:]   # the py_scripts modules read sys.argv at import
import lg_decomposition as lg  # noqa: E402
from plot_field import read_config_value, read_length, get_screen_coordinates, DETECTOR_AXES_UNIT  # noqa: E402
from faraday_frame_utils import convert_unit_to_number, get_detector_local_rotation  # noqa: E402
from utils.scaled_parameters import scaled_parameters  # noqa: E402

OUT = os.path.expanduser('~/Dropbox/pub/ms/2026-Thomson/TeX/figures')

# panel -> (run id, title); four cases decided 2026-12-11
CASES = [
    ('10um_LG00_a0_0p1_N1_map', r'LG$_0^0$, $N=1$, $a_0=0.1$'),
    ('10um_LG02_a0_0p25_N1_map', r'LG$_0^2$, $N=1$, $a_0=0.25$'),
    ('10um_LG02_a0_0p25_N2_map', r'LG$_0^2$, $N=2$, $a_0=0.25$'),
    ('10um_LG22_a0_0p1_N2_map', r'LG$_2^2$, $N=2$, $a_0=0.1$'),
]
ROOT = os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg')
P_MAX, W_SCAN, Z_SCAN = 8, np.geomspace(0.2, 1.6, 101), np.linspace(-1.5, 1.5, 121)
P_COLORS = plt.get_cmap('tab10')                 # one colour per radial index p (same in every column)
LABEL_BOX = dict(boxstyle='round,pad=0.15', fc='w', ec='none', alpha=0.85)
plt.rcParams.update({'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6,
                     'legend.fontsize': 6, 'mathtext.fontset': 'cm', 'axes.linewidth': 0.6})


def latest_run(root, run_id):
    runs = sorted(glob.glob(os.path.join(root, run_id, '*', 'radiation_field.dat')))
    if not runs:
        raise FileNotFoundError(f'no run of {run_id} under {root}')
    return runs[-1]


def screen(field):
    run = os.path.dirname(field)
    cfg = os.path.join(run, 'config.cfg')
    x, y, _, _ = get_screen_coordinates(field, cfg)
    a = convert_unit_to_number(DETECTOR_AXES_UNIT, cfg)
    x, y = lg.screen_lab_xy(x * a, y * a, get_detector_local_rotation(cfg))
    return (np.hypot(x, y), np.arctan2(y, x), lg.get_screen_area_weights_au('circular', cfg),
            abs(read_length('circular_detector_distance', cfg, 'a.u.')), cfg)


def compute(run_id):
    field = latest_run(ROOT, run_id); run = os.path.dirname(field)
    sp = scaled_parameters(run)
    r, phi, w, s, cfg = screen(field)
    lam = convert_unit_to_number('lambda', cfg)
    Zs, w0 = sp.Z_star * lam, sp.w0_over_lambda * lam
    data = pd.read_csv(field, sep=' ', comment='#').sort_values('i_screen')
    k = float(data['omega'].iloc[0]) * lg._read_fundamental_frequency_au(run) / lg.C_LIGHT
    Ex, Ey, _ = lg._get_E_total(data)
    _, E = lg.helicity_components(Ex, Ey)
    sm = lg._source_model(run, cfg)
    N = int(run_id.split('_N')[1][0]); lt = N * (-sm['l'] - 1) + 1
    rings, idx = np.unique(np.round(r / r.max(), 9), return_inverse=True)
    W, rr = np.bincount(idx, w), rings * r.max()
    g = w * E * np.exp(-1j * lt * phi)
    f = (np.bincount(idx, g.real) + 1j * np.bincount(idx, g.imag)) / W
    tot = np.sum(w * abs(E) ** 2)
    kL = 2 * np.pi / lam
    path = dict(k_L=kL, mode_ratio=lambda q, z: lg.laser_mode_ratio(q, z, sm['p'], sm['l'], sm['w0'], kL))
    A = lambda q: 0.5 * sm['a0'] ** 2 * lg.laser_intensity_profile(q, sm['p'], sm['l'], sm['w0'])
    P, _ = lg.coherent_source_prediction(rr, 0 * rr, s, k, N, lt, -sm['l'], sm['p'], sm['w0'], sm['R_beam'], dressing=lambda q:
        lg.dressing_factor(q, N, k * lam / 2 / np.pi, A(q), sm['envelope'], D=sm['D'], path=path)[:, 0])
    P = P * np.sum(W * P.conj() * f) / np.sum(W * abs(P) ** 2)

    def proj(v, wb, z0):
        B = np.stack([lg.lg_mode(p, lt, rr, 0.0, s - z0 * Zs, wb * w0, k) for p in range(P_MAX + 1)], axis=1)
        return B.conj().T @ (W * v) / np.sqrt(tot)
    share = np.array([[np.max(abs(proj(f, wb, z)) ** 2) for z in Z_SCAN] for wb in W_SCAN])
    iw, iz = np.unravel_index(np.argmax(share), share.shape)
    a, b = proj(f, W_SCAN[iw], Z_SCAN[iz]), proj(P, W_SCAN[iw], Z_SCAN[iz])
    rot = np.exp(-1j * np.angle(a[np.argmax(abs(a))]))
    return dict(share=share, w=W_SCAN[iw], z0=Z_SCAN[iz], a=a * rot, b=b * rot)


def load(run_id, recompute):
    run = os.path.basename(os.path.dirname(latest_run(ROOT, run_id)))
    c = os.path.join(ROOT, '_cache_fig_lg_content', f'{run_id}__radial__{run}.npz')
    if recompute or not os.path.exists(c):
        np.savez(c, **compute(run_id))
    return dict(np.load(c))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(OUT, 'fig_lg_content.pdf'))
    ap.add_argument('--png', help='also write this preview')
    ap.add_argument('--recompute', action='store_true')
    args = ap.parse_args(_ARGS)
    S, L, R, HM = 1.50, 0.42, 0.56, 1.35                 # panel side, margins, map height (inches)
    FW = L + 4 * S + R; y_c, y_m = 0.32, 0.32 + S + 0.36; FH = y_m + HM + 0.2
    fig = plt.figure(figsize=(FW, FH))
    t = np.linspace(0, 2 * np.pi, 200)
    for i, (run_id, label) in enumerate(CASES):
        d = load(run_id, args.recompute)
        am = fig.add_axes([(L + i * S) / FW, y_m / FH, S / FW, HM / FH]); ac = fig.add_axes([(L + i * S) / FW, y_c / FH, S / FW, S / FH])
        mesh = am.pcolormesh(Z_SCAN, W_SCAN, d['share'], norm=Normalize(0, 1), cmap='viridis', shading='nearest', rasterized=True)
        am.set_yscale('log'); am.yaxis.set_major_locator(FixedLocator([0.2, 0.4, 0.7, 1.0, 1.4])); am.yaxis.set_minor_locator(NullLocator())
        am.yaxis.set_major_formatter(FormatStrFormatter('%g')); am.set_xticks([-1, 0, 1]); am.set_xlabel(r'$z_0/Z_*$', labelpad=1)
        am.axvline(0, color='w', lw=0.5, ls=':')
        am.plot(d['z0'], d['w'], 'x', color='w', ms=5, mew=1)
        am.set_title(f'({"abcd"[i]}) {label}', fontsize=6.5, pad=3)
        p = int(np.argmax(abs(d['a'])))
        am.text(0.97, 0.03, rf'$p={p}$: ${abs(d["a"][p])**2:.2f}$', transform=am.transAxes, va='bottom', ha='right', bbox=LABEL_BOX)
        ac.plot(np.cos(t), np.sin(t), color='0.8', lw=0.5); ac.axhline(0, color='0.85', lw=0.4); ac.axvline(0, color='0.85', lw=0.4)
        for q in range(P_MAX + 1):
            ac.plot(d['b'][q].real, d['b'][q].imag, 'o', mfc='none', mec=P_COLORS(q), ms=5.5, mew=0.9)
            ac.plot(d['a'][q].real, d['a'][q].imag, 'o', color=P_COLORS(q), ms=2.4)
        ac.set_xlim(-1.1, 1.1); ac.set_ylim(-1.1, 1.1); ac.set_xticks([-0.5, 0, 0.5]); ac.set_yticks([-1, -0.5, 0, 0.5, 1]); ac.set_xlabel(r'Re $a_p$', labelpad=1)
        if i:
            am.tick_params(labelleft=False); ac.tick_params(labelleft=False)
        else:
            am.set_ylabel(r'$w/w_0$', labelpad=1); ac.set_ylabel(r'Im $a_p$', labelpad=0)
        for ax in (am, ac):
            ax.tick_params(direction='in')
        print(run_id, f'p={p} share={abs(d["a"][p])**2:.4f} w={float(d["w"]):.3f} z0={float(d["z0"]):.3f} max|a_sim-a_mod|={abs(d["a"]-d["b"]).max():.1e}')
    xr = (L + 4 * S + 0.06) / FW
    cb = fig.colorbar(mesh, cax=fig.add_axes([xr, y_m / FH, 0.1 / FW, HM / FH]), ticks=[0, 0.5, 1]); cb.set_label('largest share', labelpad=1, fontsize=6)
    h = [Line2D([], [], ls='none', marker='o', color=P_COLORS(q), ms=3.2) for q in range(P_MAX + 1)]
    fig.legend(h, [rf'$p={q}$' for q in range(P_MAX + 1)], loc='upper left', bbox_to_anchor=(xr - 0.005, (y_c + S) / FH), frameon=False, handletextpad=0.1, borderaxespad=0, labelspacing=0.28)
    for o in (args.out, args.png):
        if o:
            fig.savefig(o, dpi=300); print(o)


if __name__ == '__main__':
    main()
