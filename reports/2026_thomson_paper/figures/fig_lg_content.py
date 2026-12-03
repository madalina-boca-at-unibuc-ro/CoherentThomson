#!/usr/bin/env python3
"""
Sec. IV.D figure (Laguerre-Gaussian content of the second harmonic): one PDF column per case, assembled into one
figure in the manuscript (TeX/sections/04-flat_sheet.tex). Each column, for E_- of N = 2 at the spectral peak:
  (top)    the largest single-mode share max_p |a_p|^2 / sum A|E|^2 of the LG_p^l basis (l = -5, p = 0..P_MAX) against
           the basis waist w0/w0_laser (log axis) and waist position z0/Z_*, with its maximum marked;
  (bottom) the coefficients a_p at that maximum in the complex plane, normalized by sqrt(sum A|E|^2) and rotated so
           that the dominant one is real and positive (|a_p|^2 is then the power share of LG_p^l): filled, the
           simulated field; open, the parameter-free coherent-source prediction of spec 17 (laser mode^N times the
           dressing factor d_N with the laser mode along the path, each electron's own direction), projected on the
           same basis after fitting its one complex scale to the field.
A separate PDF holds the shared colorbar of the share maps.

Cases (decided 2026-12-02): LG_0^2, a0 = 0.1 (nearly single mode); LG_2^2, a0 = 0.1 ((LG_2^2)^2 is not one mode:
spread over p without a lens); LG_0^2, a0 = 0.25 (the ponderomotive lens spreads a p = 0 mode). The rest is in the
LG-content table (prelim/fig_lg/analysis/lg_table.md).

Data: the stage-2 peak maps of reports/2026_thomson_paper/prelim/fig_lg/ (latest run of each id under --root,
default ~/Dropbox/work/output/paper_2026/prelim/fig_lg). The (w0, z0) scan takes a few minutes per case; it is cached in
<root>/_cache_fig_lg_content/ (--recompute to redo it). The run folders are not touched.

Usage: python3 fig_lg_content.py [case ...] [--root DIR] [--recompute] [--preview PNG]
Output: ~/Dropbox/pub/ms/2026-Thomson/TeX/figures/fig_lg_content_<case>.pdf and fig_lg_content_colorbar.pdf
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

# case -> (run id, label)
CASES = {
    'LG02_a0_0p1': ('10um_LG02_a0_0p1_N2_map', r'LG$_0^2$, $a_0=0.1$'),
    'LG22_a0_0p1': ('10um_LG22_a0_0p1_N2_map', r'LG$_2^2$, $a_0=0.1$'),
    'LG02_a0_0p25': ('10um_LG02_a0_0p25_N2_map', r'LG$_0^2$, $a_0=0.25$'),
}
N = 2
P_MAX, N_W0, N_Z0, Z0_SPAN = 8, 25, 61, 1.5     # as analyse_lg.py (lg_table.md)
COL_SIZE = (2.3, 4.15)                           # inches: three columns across a 7 in double column
MAP_FLOOR = 0.0                                  # share colour scale [MAP_FLOOR, 1]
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


def compute(field):
    """The (w0, z0) scan of E_- and, at its maximum, the field's and the prediction's coefficients."""
    run = os.path.dirname(field)
    sp = scaled_parameters(run)
    lam = convert_unit_to_number('lambda', os.path.join(run, 'config.cfg'))
    Z_star, w0_L = sp.Z_star * lam, sp.w0_over_lambda * lam          # a.u.
    z0_values = np.linspace(-Z0_SPAN, Z0_SPAN, N_Z0) * Z_star
    table, summary, context = lg.decompose_run(field, ['minus'], harmonic=N, p_max=P_MAX, n_w0=N_W0,
                                               z0_spec=','.join(f'{z:.10g}' for z in z0_values), z0_unit='a.u.')
    row = summary[0]
    w0_b, z0_b, fit = row['w0_best'], row['z0_best'], row['fit']
    modes = row['modes']
    norm = math.sqrt(row['norm_sq'])

    # The prediction at the same frequency, projected on the same basis.
    r, phi, w, s, cfg = screen(field)
    data = pd.read_csv(field, sep=' ', comment='#').sort_values('i_screen')
    sub = data[data['i_omega'] == row['i_omega']]
    k = row['omega'] * lg._read_fundamental_frequency_au(run) / lg.C_LIGHT
    Ex, Ey, _ = lg._get_E_total(sub)
    _, E = lg.helicity_components(Ex, Ey)
    sm = lg._source_model(run, cfg)
    k_ratio = k * lam / (2.0 * np.pi)
    k_L = 2.0 * np.pi / lam
    path = {'k_L': k_L, 'mode_ratio': lambda rr, z_L: lg.laser_mode_ratio(rr, z_L, sm['p'], sm['l'], sm['w0'], k_L)}
    A_of = lambda rr: 0.5 * sm['a0'] ** 2 * lg.laser_intensity_profile(rr, sm['p'], sm['l'], sm['w0'])
    dressing = lambda rr: lg.dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], D=sm['D'], path=path)[:, 0]
    pred, _ = lg.coherent_source_prediction(r, phi, s, k, N, modes[0][1], context['m'], sm['p'], sm['w0'],
                                            sm['R_beam'], dressing=dressing)
    scale = np.sum(w * np.conj(pred) * E) / np.sum(w * np.abs(pred) ** 2)     # the one free complex scale
    pred = scale * pred
    basis = lg.build_basis(modes, r, phi, s - z0_b, w0_b, k)
    a_pred = basis.conj().T @ (w * pred)                                       # as fit_modes' projections
    a_sim = np.asarray(fit['proj'])
    rot = np.exp(-1j * np.angle(a_sim[np.argmax(np.abs(a_sim))]))
    grid = table[['w0_au', 'z0_au', 'overlap']].to_numpy()
    return dict(w0=grid[:, 0] / w0_L, z0=grid[:, 1] / Z_star, overlap=grid[:, 2],
                w0_best=w0_b / w0_L, z0_best=z0_b / Z_star, p=np.array([p for p, _ in modes]),
                a_sim=a_sim * rot / norm, a_pred=a_pred * rot / norm, l=modes[0][1], omega=row['omega'],
                fidelity=lg.prediction_fidelity(pred, E, w), run=run)


def load(case, root, recompute=False):
    run_id = CASES[case][0]
    field = latest_run(root, run_id)
    cache_dir = os.path.join(root, '_cache_fig_lg_content')
    cache = os.path.join(cache_dir, f'{run_id}__{os.path.basename(os.path.dirname(field))}.npz')
    if os.path.exists(cache) and not recompute:
        return dict(np.load(cache, allow_pickle=True))
    d = compute(field)
    os.makedirs(cache_dir, exist_ok=True)
    np.savez(cache, **d)
    return d


def draw_column(fig, ax_map, ax_c, case, d):
    label = CASES[case][1]
    w0_vals, z0_vals = np.unique(d['w0']), np.unique(d['z0'])
    share = np.full((len(w0_vals), len(z0_vals)), np.nan)
    iw, iz = np.searchsorted(w0_vals, d['w0']), np.searchsorted(z0_vals, d['z0'])
    share[iw, iz] = d['overlap']
    mesh = ax_map.pcolormesh(z0_vals, w0_vals, share, cmap='viridis', norm=Normalize(MAP_FLOOR, 1.0),
                             shading='nearest', rasterized=True)
    ax_map.set_yscale('log')
    ticks = [t for t in (0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.4) if w0_vals[0] <= t <= w0_vals[-1]]
    ax_map.yaxis.set_major_locator(FixedLocator(ticks))
    ax_map.yaxis.set_minor_locator(NullLocator())
    ax_map.yaxis.set_major_formatter(FormatStrFormatter('%g'))
    ax_map.set_xticks([-1, 0, 1])
    ax_map.plot(d['z0_best'], d['w0_best'], marker='x', color='w', ms=5, mew=1.0)
    best = int(np.argmax(np.abs(d['a_sim'])))
    ax_map.text(0.03, 0.97, label, transform=ax_map.transAxes, va='top', ha='left', bbox=LABEL_BOX)
    ax_map.text(0.97, 0.03, rf'$p={d["p"][best]}$: ${np.abs(d["a_sim"][best]) ** 2:.2f}$',
                transform=ax_map.transAxes, va='bottom', ha='right', bbox=LABEL_BOX)
    ax_map.set_xlabel(r'$z_0/Z_*$', labelpad=1)
    ax_map.set_ylabel(r'$w/w_0$', labelpad=1)

    t = np.linspace(0, 2 * np.pi, 200)
    ax_c.plot(np.cos(t), np.sin(t), color='0.8', lw=0.5)
    ax_c.axhline(0, color='0.85', lw=0.4)
    ax_c.axvline(0, color='0.85', lw=0.4)
    for p, a_m, a_s in zip(d['p'], d['a_pred'], d['a_sim']):
        color = P_COLORS(int(p))
        ax_c.plot(a_m.real, a_m.imag, 'o', mfc='none', mec=color, ms=5.5, mew=0.9)
        ax_c.plot(a_s.real, a_s.imag, 'o', color=color, ms=2.4)
    lim = 1.08
    ax_c.set_xlim(-lim, lim)
    ax_c.set_ylim(-lim, lim)
    ax_c.set_aspect('equal')
    ax_c.set_xticks([-1, 0, 1])
    ax_c.set_yticks([-1, 0, 1])
    ax_c.set_xlabel(r'Re $a_p$', labelpad=1)
    ax_c.set_ylabel(r'Im $a_p$', labelpad=1)
    print(f'{case}: {d["run"]}  omega/omega_1 = {float(d["omega"]):.4f}  l = {int(d["l"])}  best p = {d["p"][best]} '
          f'share {np.abs(d["a_sim"][best]) ** 2:.4f} at w0/w0_L = {float(d["w0_best"]):.3f}, z0/Z_* = '
          f'{float(d["z0_best"]):.3f}; prediction fidelity {float(d["fidelity"]):.5f}; '
          f'max |a_sim - a_pred| = {np.abs(d["a_sim"] - d["a_pred"]).max():.2e}')
    return mesh


def add_legend(ax_c, index, d):
    """First column: the colour of each p; second column: filled = simulation, open = d_N model."""
    from matplotlib.lines import Line2D
    if index == 0:
        handles = [Line2D([], [], ls='none', marker='o', color=P_COLORS(int(p)), ms=3.2) for p in d['p']]
        ax_c.legend(handles, [rf'$p={int(p)}$' for p in d['p']], loc='lower center', ncol=3, frameon=False,
                    handletextpad=0.1, columnspacing=0.6, borderaxespad=0.15, labelspacing=0.2)
    elif index == 1:
        handles = [Line2D([], [], ls='none', marker='o', color='0.3', ms=2.4),
                   Line2D([], [], ls='none', marker='o', mfc='none', mec='0.3', ms=5.5, mew=0.9)]
        ax_c.legend(handles, ['simulation', r'$d_N$ model'], loc='lower left', frameon=False, handletextpad=0.3,
                    borderaxespad=0.2)


def column_figure(case, d):
    fig = plt.figure(figsize=COL_SIZE)
    W, H = COL_SIZE
    side = W - 0.55
    ax_map = fig.add_axes([0.45 / W, (H - 0.12 - 0.9 * side) / H, side / W, 0.9 * side / H])
    ax_c = fig.add_axes([0.45 / W, 0.30 / H, side / W, side / H])
    draw_column(fig, ax_map, ax_c, case, d)
    add_legend(ax_c, list(CASES).index(case), d)
    path = os.path.join(OUT, f'fig_lg_content_{case}.pdf')
    fig.savefig(path, dpi=300)
    plt.close(fig)
    print(path)


def colorbar_figure():
    fig = plt.figure(figsize=(0.45, COL_SIZE[1]))
    cax = fig.add_axes([0.04, (COL_SIZE[1] - 0.12 - 0.9 * (COL_SIZE[0] - 0.55)) / COL_SIZE[1], 0.2,
                        0.9 * (COL_SIZE[0] - 0.55) / COL_SIZE[1]])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=Normalize(MAP_FLOOR, 1.0), cmap='viridis'), cax=cax,
                      ticks=[0, 0.5, 1])
    cb.set_label('largest share', labelpad=1, fontsize=6)
    cb.ax.tick_params(labelsize=6, pad=1.5)
    path = os.path.join(OUT, 'fig_lg_content_colorbar.pdf')
    fig.savefig(path)
    plt.close(fig)
    print(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('cases', nargs='*', default=list(CASES))
    parser.add_argument('--root', default=os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg'))
    parser.add_argument('--recompute', action='store_true')
    parser.add_argument('--preview', metavar='PNG')
    args = parser.parse_args(_ARGS)
    os.makedirs(OUT, exist_ok=True)
    data = {case: load(case, args.root, args.recompute) for case in args.cases}
    for case in args.cases:
        column_figure(case, data[case])
    colorbar_figure()
    if args.preview:
        fig = plt.figure(figsize=(COL_SIZE[0] * len(args.cases) + 0.45, COL_SIZE[1]))
        W, H = fig.get_size_inches()
        side = COL_SIZE[0] - 0.55
        for i, case in enumerate(args.cases):
            x0 = i * COL_SIZE[0] + 0.45
            ax_map = fig.add_axes([x0 / W, (H - 0.12 - 0.9 * side) / H, side / W, 0.9 * side / H])
            ax_c = fig.add_axes([x0 / W, 0.30 / H, side / W, side / H])
            mesh = draw_column(fig, ax_map, ax_c, case, data[case])
            add_legend(ax_c, list(CASES).index(case), data[case])
        cax = fig.add_axes([(W - 0.35) / W, (H - 0.12 - 0.9 * side) / H, 0.1 / W, 0.9 * side / H])
        fig.colorbar(mesh, cax=cax, ticks=[0, 0.5, 1])
        fig.savefig(args.preview, dpi=200)
        plt.close(fig)
        print(args.preview)


if __name__ == '__main__':
    main()
