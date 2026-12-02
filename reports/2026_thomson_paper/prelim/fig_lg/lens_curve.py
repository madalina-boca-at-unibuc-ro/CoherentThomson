#!/usr/bin/env python3
"""
Sec. IV.E: waist position, waist and single-mode share of the fundamental against the lens strength a0^2 N_c, from
the parameter-free coherent-source model of spec 17 (no solver runs).

For each mode (LG (0, 2), LG (2, 2)), pulse length N_c (30, 8) and a0 on a grid:
  1. the model field of E_- (laser mode^N times the dressing factor d_N with the laser mode along the path; each
     electron's own direction, which does not matter for N = 1) on a radial screen line at the fig_lg distance
     (Z/Z_* = 2.81), 10 um laser, w0 = 10 lambda_L, D = 27 (gamma = 13.52), sheet radius from the LG table;
  2. its screen-integrated photon spectrum, int |E|^2 dS / omega, on a frequency grid across the line; the
     analysis frequency is its peak (parabolic refinement), as for the simulated maps;
  3. the LG scan of the model field at that frequency, as analyse_lg.py does for the maps (p <= P_MAX, basis waist w
     and position z0 scanned; the basis where one mode's share is largest), done radially: the field is
     f(r) e^{il phi}, so a_p = 2 pi int r dr u_p^* f.
Output: analysis/lens_curve.{csv,md}: a0, a0^2 N_c, omega_peak/omega_1, best p, share, sum share, w_fit/w0, z0/Z_*.
Check: the four simulated points (lg_table.md, N = 1, a0 = 0.1, 0.25) with --validate (model at exactly those a0).

Usage: python3 lens_curve.py [--validate] [--n-a0 16] [--processes 8]
"""
import argparse
import math
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path[:0] = [os.path.join(REPO, 'py_scripts'), os.path.join(REPO, 'py_scripts', 'radiation')]
sys.argv, _ARGS = sys.argv[:1], sys.argv[1:]
import lg_decomposition as lg  # noqa: E402

C = 137.035999084
OMEGA_L = 0.004556                          # a.u., 10 um (fig_lg configs)
LAMBDA_L = 2.0 * math.pi * C / OMEGA_L      # a.u.
W0 = 10.0 * LAMBDA_L
PZ = 13.483                                 # mc
D = math.sqrt(1.0 + PZ ** 2) + PZ
Z_OVER_ZSTAR = 2.81
R_BEAM_W0 = {(0, 2): 2.37, (2, 2): 3.22}    # LG-table sheet radii of the fig_lg runs (README there)
CUTOFF = 6.0
N = 1
P_MAX = 8
W_SCAN = np.geomspace(0.25, 2.5, 49)        # basis waist / w0
Z0_SCAN = np.linspace(-1.5, 1.5, 121)       # basis waist position / Z_*
THETA_MAX = 24.0                            # radial screen line, in theta_*
N_R = 3000
N_OMEGA = 41
MODES = {'LG02': (0, 2), 'LG22': (2, 2)}
SIM = {('LG02', 0.1): (0.05, 1.008, 0.9938, 1.0034), ('LG02', 0.25): (0.40, 0.919, 0.8501, 1.0234),
       ('LG22', 0.1): (0.00, 0.986, 0.9896, 1.0035), ('LG22', 0.25): (0.10, 0.994, 0.8966, 1.0269)}
#        (z0/Z_*, w_fit/w0, best share, omega peak / omega_1) of lg_table.md, N = 1 peak maps, N_c = 30


def model(mode, a0, N_c):
    p, l = MODES[mode]
    A_ref = 0.5 * a0 ** 2
    k1 = OMEGA_L * D ** 2 / (1.0 + A_ref) / C
    Z_star = 0.5 * k1 * W0 ** 2
    theta_star = 2.0 / (k1 * W0)
    s = Z_OVER_ZSTAR * Z_star
    r = np.linspace(0.0, s * math.tan(THETA_MAX * theta_star), N_R)
    phi = np.zeros_like(r)
    w = np.full(N_R, r[1] - r[0]) * 2.0 * math.pi * r
    w[[0, -1]] *= 0.5
    tau = 2.0 * math.pi * N_c
    xi = np.linspace(-CUTOFF * tau, CUTOFF * tau, lg._DRESSING_XI_POINTS)
    envelope = (xi, np.exp(-xi ** 2 / tau ** 2))
    k_L = 2.0 * math.pi / LAMBDA_L
    path = {'k_L': k_L, 'mode_ratio': lambda rr, z_L: lg.laser_mode_ratio(rr, z_L, p, l, W0, k_L)}
    m, sigma = -l, -1.0                                   # lab frame, helicity of the paper runs
    l_t = N * (m + sigma) - sigma
    kappa = float(np.max(lg.laser_intensity_profile(np.linspace(0, 4 * W0, 4001), p, l, W0)))

    def field(omega_ratio):
        k = omega_ratio * k1
        k_ratio = k * LAMBDA_L / (2.0 * math.pi)
        A_of = lambda rr: A_ref * lg.laser_intensity_profile(rr, p, l, W0)
        dressing = lambda rr: lg.dressing_factor(rr, N, k_ratio, A_of(rr), envelope, D=D, path=path)[:, 0]
        E, _ = lg.coherent_source_prediction(r, phi, s, k, N, l_t, m, p, W0, R_BEAM_W0[(p, l)] * W0,
                                             dressing=dressing)
        return E, k

    # Line: from the band of Eq. harmonic_band, widened by the pulse line width on both sides.
    lo, hi = N * (1 + A_ref) / (1 + kappa * A_ref), N * (1 + A_ref)
    width = 0.375 / (math.sqrt(N) * N_c) * hi
    omegas = np.linspace(lo - 1.5 * width, hi + 1.5 * width, N_OMEGA)
    spec = np.array([np.sum(w * np.abs(field(o)[0]) ** 2) / o for o in omegas])
    i = int(np.argmax(spec))
    if 0 < i < len(omegas) - 1:
        y0, y1, y2 = spec[i - 1:i + 2]
        omega_pk = omegas[i] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (omegas[1] - omegas[0])
    else:
        omega_pk = omegas[i]
    E, k = field(omega_pk)
    norm_sq = np.sum(w * np.abs(E) ** 2)
    best = (-1.0, None)
    for z0 in Z0_SCAN * Z_star:
        for wb in W_SCAN * W0:
            basis = np.stack([lg.lg_mode(pp, l_t, r, phi, s - z0, wb, k) for pp in range(P_MAX + 1)], axis=1)
            shares = np.abs(basis.conj().T @ (w * E)) ** 2 / norm_sq
            if shares.max() > best[0]:
                best = (shares.max(), (int(np.argmax(shares)), float(shares.sum()), wb / W0, z0 / Z_star))
    share, (p_best, total, w_fit, z0_fit) = best
    edge = (w_fit in (W_SCAN[0], W_SCAN[-1])) or (z0_fit in (Z0_SCAN[0], Z0_SCAN[-1]))
    flux_edge = float(np.sum((w * np.abs(E) ** 2)[r > 0.9 * r[-1]]) / norm_sq)
    return dict(mode=mode, N_c=N_c, a0=a0, a0sq_Nc=a0 ** 2 * N_c, omega_peak=omega_pk, best_p=p_best,
                best_share=share, sum_share=total, w_fit_over_w0=w_fit, z0_over_Zstar=z0_fit, scan_edge=edge,
                flux_beyond_0p9=flux_edge)


def run(args_tuple):
    row = model(*args_tuple)
    print(f"{row['mode']} N_c={row['N_c']} a0={row['a0']:.4g} (a0^2 N_c {row['a0sq_Nc']:.3g}): omega {row['omega_peak']:.4f} "
          f"p {row['best_p']} share {row['best_share']:.4f} w {row['w_fit_over_w0']:.3f} z0 {row['z0_over_Zstar']:.3f}"
          f"{' EDGE' if row['scan_edge'] else ''}", flush=True)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--validate', action='store_true', help='only the four simulated (mode, a0) at N_c = 30')
    parser.add_argument('--n-a0', type=int, default=16)
    parser.add_argument('--processes', type=int, default=8)
    args = parser.parse_args(_ARGS)
    if args.validate:
        jobs = [(mode, a0, 30) for mode, a0 in SIM]
    else:
        strengths = np.geomspace(0.05, 8.0, args.n_a0)            # a0^2 N_c
        jobs = [(mode, math.sqrt(q / N_c), N_c) for mode in MODES for N_c in (30, 8) for q in strengths]
    with Pool(args.processes) as pool:
        rows = pool.map(run, jobs)
    table = pd.DataFrame(rows)
    out = os.path.join(HERE, 'analysis', 'lens_curve_validate' if args.validate else 'lens_curve')
    table.to_csv(out + '.csv', index=False, float_format='%.6g')
    with open(out + '.md', 'w') as f:
        f.write('Model (spec 17: d_N + path) N = 1 LG content vs a0^2 N_c; lens_curve.py\n\n')
        f.write('| ' + ' | '.join(table.columns) + ' |\n|' + '---|' * len(table.columns) + '\n')
        for r in table.itertuples(index=False):
            f.write('| ' + ' | '.join(f'{v:.4g}' if isinstance(v, float) else str(v) for v in r) + ' |\n')
    if args.validate:
        for r in rows:
            z0, wf, sh, om = SIM[(r['mode'], r['a0'])]
            print(f"{r['mode']} a0={r['a0']}: z0/Z_* model {r['z0_over_Zstar']:.3f} sim {z0:.2f}; w/w0 model "
                  f"{r['w_fit_over_w0']:.3f} sim {wf:.3f}; share model {r['best_share']:.4f} sim {sh:.4f}; omega "
                  f"model {r['omega_peak']:.4f} sim {om:.4f}")
    print(out + '.csv')


if __name__ == '__main__':
    main()
