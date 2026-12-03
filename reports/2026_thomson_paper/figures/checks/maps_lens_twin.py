#!/usr/bin/env python3
"""Spec 17, test D: the coherent-source prediction on the strong-lens maps (prelim/fig_maps, a0 = 1, N_c = 8, LG (0, 2),
10 um and 800 nm twins, N = 1, 2) and the twin difference of the predictions against that of the maps.

For each run: E_- and the predictions (lg_decomposition.coherent_source_prediction, each electron's own direction):
bare, d_N, d_N + screen-angle term, d_N + path, d_N + path + angle. Fidelity of each against the map. Then, as
maps_twin_compare.py does for the maps: carrier e^{-ik(R - Z)} removed, normalized, global phase fitted, relative L2
difference 10 um vs 800 nm within 4 / 8 / all theta_*, for the maps and for each prediction.

Usage: python3 maps_lens_twin.py [--root ~/Dropbox/work/output/paper_2026/prelim/fig_maps]
"""
import argparse
import glob
import math
import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
sys.path[:0] = [os.path.join(REPO, 'py_scripts'), os.path.join(REPO, 'py_scripts', 'radiation')]
import radiation.lg_decomposition as lg  # noqa: E402
import plot_field  # noqa: E402
import faraday_frame_utils as ff  # noqa: E402

VARIANTS = ('bare', 'dN', 'dN_angular', 'dN_path', 'dN_path_angular')


def latest(root, run_id):
    return sorted(glob.glob(os.path.join(root, run_id, '*', 'radiation_field.dat')))[-1]


def fields(field_path):
    run = os.path.dirname(field_path)
    cfg = os.path.join(run, 'config.cfg')
    data = pd.read_csv(field_path, sep=' ', comment='#')
    x, y, _, _ = plot_field.get_screen_coordinates(field_path, cfg)
    a = ff.convert_unit_to_number(plot_field.DETECTOR_AXES_UNIT, cfg)
    x, y = lg.screen_lab_xy(x * a, y * a, ff.get_detector_local_rotation(cfg))
    r, phi = np.hypot(x, y), np.arctan2(y, x)
    w = lg.get_screen_area_weights_au('circular', cfg)
    s = abs(plot_field.read_length('circular_detector_distance', cfg, 'a.u.'))
    sm = lg._source_model(run, cfg)
    lam = ff.convert_unit_to_number('lambda', cfg)
    m = -int(plot_field.read_config_value('laser_lg_l', cfg)[0])          # lab m (laser along -z)
    sigma = -lg._read_laser_spin(cfg)
    f1 = lg._read_fundamental_frequency_au(run)
    harmonics = lg.read_harmonic_indices(run)
    sub = data[data['i_omega'] == data['i_omega'].iloc[0]].sort_values('i_screen')
    N, _ = lg.harmonic_index(int(sub['i_omega'].iloc[0]), sub['omega'].iloc[0], harmonics)
    k = sub['omega'].iloc[0] * f1 / lg.C_LIGHT
    Ex, Ey, _ = lg._get_E_total(sub)
    _, Em = lg.helicity_components(Ex, Ey)
    l_t = lg.component_l_values('minus', lg.total_angular_momentum(N, m, sigma))[0]
    k_ratio = k * lam / (2.0 * np.pi)
    A_of = lambda rr: 0.5 * sm['a0'] ** 2 * lg.laser_intensity_profile(rr, sm['p'], sm['l'], sm['w0'])
    theta_max = math.atan(r.max() / s)
    thetas = np.sqrt(np.linspace(0.0, theta_max ** 2, lg._ANGULAR_THETA_POINTS))
    k_L = 2.0 * np.pi / lam
    path = {'k_L': k_L, 'mode_ratio': lambda rr, z_L: lg.laser_mode_ratio(rr, z_L, sm['p'], sm['l'], sm['w0'], k_L)}
    d = {'bare': (None, None),
         'dN': (lambda rr: lg.dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], D=sm['D']), None),
         'dN_angular': (lambda rr: lg.dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], theta=thetas,
                                                      D=sm['D']), thetas),
         'dN_path': (lambda rr: lg.dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], D=sm['D'],
                                                   path=path)[:, 0], None),
         'dN_path_angular': (lambda rr: lg.dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], theta=thetas,
                                                           D=sm['D'], path=path), thetas)}
    carrier = np.exp(-1j * k * (np.sqrt(r ** 2 + s ** 2) - s))
    out = {'map': Em * carrier}
    for name, (dress, th) in d.items():
        pred, _ = lg.coherent_source_prediction(r, phi, s, k, N, l_t, m, sm['p'], sm['w0'], sm['R_beam'],
                                                dressing=dress, dressing_theta=th)
        out[name] = pred * carrier
    theta_star = 2.0 / (k / (sub['omega'].iloc[0]) * sm['w0'])    # k_1,ref = k / (omega/omega_1)
    return N, sub['omega'].iloc[0], out, np.arctan(r / s) / theta_star, w, sm['D']


def fidelity(a, b, w):
    return abs(np.sum(w * np.conj(a) * b)) ** 2 / (np.sum(w * abs(a) ** 2) * np.sum(w * abs(b) ** 2))


def rel_l2(a, b, w):
    ov = np.sum(w * np.conj(a) * b)
    na, nb = np.sqrt(np.sum(w * abs(a) ** 2)), np.sqrt(np.sum(w * abs(b) ** 2))
    return np.sqrt(np.sum(w * abs(a / na - np.exp(-1j * np.angle(ov)) * b / nb) ** 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--root', default=os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_maps'))
    args = parser.parse_args()
    lines = []
    for N in (1, 2):
        runs = {lam: fields(latest(args.root, f'{lam}_a0_1p0_Nc8_N{N}')) for lam in ('10um', '800nm')}
        for lam, (_, omega, out, t, w, D) in runs.items():
            fid = ', '.join(f'{v} {fidelity(out[v], out["map"], w):.5f}' for v in VARIANTS)
            lines.append(f'N = {N}, {lam} (D = {D:.4g}, omega/omega_1 = {omega:.4f}): fidelity to the map: {fid}')
        (_, _, a, ta, wa, _), (_, _, b, tb, wb, _) = runs['10um'], runs['800nm']
        assert np.allclose(ta, tb, rtol=1e-3), 'scaled grids differ'
        for v in ('map',) + VARIANTS:
            diffs = []
            for cut in (4, 8, 1e9):
                keep = ta <= cut
                diffs.append(f'{rel_l2(a[v][keep], b[v][keep], wa[keep]):.2e}')
            lines.append(f'N = {N}: twin rel. L2 (theta <= 4 / 8 / all theta_*) of {v:16s}: ' + ' / '.join(diffs))
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
