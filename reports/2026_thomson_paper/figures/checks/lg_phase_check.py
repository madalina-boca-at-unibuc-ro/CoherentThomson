# Wavefront phase in the fidelity of the fig_lg maps (paper IV.E): F_1 and F_3 of the raw simulated E_- against E_pred (which
# keeps e^{ik rho^2/(2Z)}, drops the constant e^{ikZ}); with the curvature removed from both (exact k(R-Z) from the
# simulation, k rho^2/(2Z) from the model); and from the simulation only (the mistake to rule out).
# Usage: .venv/bin/python lg_phase_check.py <map id> ...
import os
import sys
REPO = os.path.expanduser('~/Dropbox/work/bin/c++/codes/CoherentThomson')
sys.path.insert(0, REPO + '/reports/2026_thomson_paper/figures'); a = sys.argv[1:]; sys.argv = sys.argv[:1]
import numpy as np, pandas as pd, fig_lg_content as fc
lg = fc.lg; ROOT = os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg')
for rid in a:
    N = int(rid.split('_N')[1][0]); f = fc.latest_run(ROOT, rid); run = os.path.dirname(f)
    r, phi, w, s, cfg = fc.screen(f); d = pd.read_csv(f, sep=' ', comment='#').sort_values('i_screen')
    Ex, Ey, _ = lg._get_E_total(d); E = lg.helicity_components(Ex, Ey)[1]
    k = float(d.omega.iloc[0]) * lg._read_fundamental_frequency_au(run) / lg.C_LIGHT
    lam = fc.convert_unit_to_number('lambda', cfg); sm = lg._source_model(run, cfg); lt = N * (-sm['l'] - 1) + 1
    kL = 2 * np.pi / lam
    path = dict(k_L=kL, mode_ratio=lambda rr, z: lg.laser_mode_ratio(rr, z, sm['p'], sm['l'], sm['w0'], kL))
    A = lambda rr: .5 * sm['a0'] ** 2 * lg.laser_intensity_profile(rr, sm['p'], sm['l'], sm['w0'])
    dr = lambda rr: lg.dressing_factor(rr, N, k * lam / 2 / np.pi, A(rr), sm['envelope'], D=sm['D'], path=path)[:, 0]
    sph = np.exp(-1j * k * (np.sqrt(s ** 2 + r ** 2) - s)); par = np.exp(-.5j * k * r ** 2 / s)
    i = np.argsort(r); r99 = r[i][np.searchsorted(np.cumsum((w * abs(E) ** 2)[i]), .99 * np.sum(w * abs(E) ** 2))]
    print(f'{rid} [{os.path.basename(run)}]: curvature phase at 99% power {k * r99 ** 2 / 2 / s:.1f} rad, '
          f'spherical - Fresnel there {-k * r99 ** 4 / 8 / s ** 3:.1e} rad')
    for name, dressing in (('F1', None), ('F3', dr)):
        P, _ = lg.coherent_source_prediction(r, phi, s, k, N, lt, -sm['l'], sm['p'], sm['w0'], sm['R_beam'], dressing=dressing)
        F = lambda p, e: lg.prediction_fidelity(p, e, w)
        print(f'   {name}: as in the paper {F(P, E):.6f} | curvature removed from both {F(P * par, E * sph):.6f} | '
              f'removed from the simulation only {F(P, E * sph):.6f}')
