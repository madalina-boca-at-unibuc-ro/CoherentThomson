#!/usr/bin/env python3
"""
Sec. IV.D: model prediction of the LG content for single cases, N = 1 and 2 (no solver runs), to choose the
parameters of the LG (0, 0) run. The model is lens_curve.py's (spec 17: d_N + laser mode along the path, each
electron's own direction), here at N_c = 30 only; extra outputs:
  F_bare   fidelity of the undressed source u^N with the dressed field (stands in for the table's F_0);
  n90      number of modes, largest shares first, holding 90% of the power in the fitted basis (p <= 20; '>' if not);
  phase    arg d_N at the intensity maximum minus arg d_N far outside the beam (rad, unwrapped; the lens);
  theta99  angle / theta_* holding 99.99% of the flux (for the screen radius).
The fitted basis is chosen as in analyse_lg.py (largest single share over p <= 8, w and z0 scanned).
Check rows: LG (0, 2) at a0 = 0.1, 0.25, against lg_table.csv.
Output: analysis/lens_cases.{csv,md}.   Usage: python3 lens_cases.py [--processes 8]
"""
import argparse, math, os, sys
from multiprocessing import Pool

ARGS, sys.argv = sys.argv[1:], sys.argv[:1]
import numpy as np
import pandas as pd
import lens_curve as lc
lg = lc.lg

R_BEAM_W0 = {(0, 0): 1.86, (0, 2): 2.37}            # IoUtils::lg_beam_radius_in_w0
W_SCAN, Z0_SCAN = np.geomspace(0.2, 2.0, 70), np.linspace(-1.5, 1.5, 121)
P_FIT, P_COUNT, N_C = 8, 20, 30
CASES = [((0, 0), a0) for a0 in (0.05, 0.075, 0.1, 0.125, 0.15, 0.25)] + [((0, 2), 0.1), ((0, 2), 0.25)]


def case(job):
    (p, l), a0, N = job
    A_ref = 0.5 * a0 ** 2
    k1 = lc.OMEGA_L * lc.D ** 2 / (1 + A_ref) / lc.C
    Zs = 0.5 * k1 * lc.W0 ** 2
    ths = 2 / (k1 * lc.W0)
    s = lc.Z_OVER_ZSTAR * Zs
    r = np.linspace(0, s * math.tan(lc.THETA_MAX * ths), lc.N_R)
    phi = np.zeros_like(r)
    w = np.full(lc.N_R, r[1] - r[0]) * 2 * math.pi * r
    w[[0, -1]] *= 0.5
    tau = 2 * math.pi * N_C
    xi = np.linspace(-lc.CUTOFF * tau, lc.CUTOFF * tau, lg._DRESSING_XI_POINTS)
    env = (xi, np.exp(-xi ** 2 / tau ** 2))
    k_L = 2 * math.pi / lc.LAMBDA_L
    path = {'k_L': k_L, 'mode_ratio': lambda rr, z: lg.laser_mode_ratio(rr, z, p, l, lc.W0, k_L)}
    m, sigma = -l, -1
    lt = N * (m + sigma) - sigma
    A_of = lambda rr: A_ref * lg.laser_intensity_profile(rr, p, l, lc.W0)
    rg = np.linspace(0, 4 * lc.W0, 4001)
    prof = lg.laser_intensity_profile(rg, p, l, lc.W0)
    kappa = prof.max()

    def dN(rr, om):
        return lg.dressing_factor(rr, N, om * k1 * lc.LAMBDA_L / (2 * math.pi), A_of(rr), env, D=lc.D, path=path)[:, 0]

    def field(om, dressed=True):
        E, _ = lg.coherent_source_prediction(r, phi, s, om * k1, N, lt, m, p, lc.W0, R_BEAM_W0[(p, l)] * lc.W0,
                                             dressing=(lambda rr: dN(rr, om)) if dressed else None)
        return E

    lo, hi = N * (1 + A_ref) / (1 + kappa * A_ref), N * (1 + A_ref)
    width = 0.375 / (math.sqrt(N) * N_C) * hi
    oms = np.linspace(lo - 1.5 * width, hi + 1.5 * width, 61)
    spec = np.array([np.sum(w * abs(field(o)) ** 2) / o for o in oms])
    i = int(np.argmax(spec))
    y0, y1, y2 = spec[i - 1:i + 2]
    om = oms[i] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (oms[1] - oms[0])
    peaks = sum(spec[j] > max(spec[j - 1], spec[j + 1]) and spec[j] > 0.05 * spec.max() for j in range(1, 60))
    E, k = field(om), om * k1
    flux = w * abs(E) ** 2
    tot = flux.sum()

    def shares(wb, z0, pmax):
        B = np.stack([lg.lg_mode(q, lt, r, phi, s - z0 * Zs, wb * lc.W0, k) for q in range(pmax + 1)], axis=1)
        return abs(B.conj().T @ (w * E)) ** 2 / tot

    best = max(((shares(wb, z0, P_FIT).max(), wb, z0) for z0 in Z0_SCAN for wb in W_SCAN), key=lambda t: t[0])
    sh, wb, z0 = best
    full = shares(wb, z0, P_COUNT)
    cum = np.cumsum(np.sort(full)[::-1])
    n90 = int(np.argmax(cum >= 0.9)) + 1 if cum[-1] >= 0.9 else f'>{P_COUNT + 1}'
    ph = np.unwrap(np.angle(dN(rg, om)))
    cf = np.cumsum(flux) / tot
    return dict(mode=f'LG{p}{l}', a0=a0, kappa_a0sq_Nc=kappa * a0 ** 2 * N_C, N=N, omega_peak=om, n_peaks=int(peaks),
                p=int(np.argmax(full[:P_FIT + 1])), share=sh, n90=n90, w_fit=wb, z0=z0, F_bare=lg.prediction_fidelity(field(om, False), E, w),
                phase=ph[np.argmax(prof)] - ph[-1], theta99=float(np.arctan(r[np.searchsorted(cf, 0.9999)] / s) / ths),
                edge=bool(wb in W_SCAN[[0, -1]] or z0 in Z0_SCAN[[0, -1]]))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--processes', type=int, default=8)
    a = ap.parse_args(ARGS)
    with Pool(a.processes) as pool:
        t = pd.DataFrame(pool.map(case, [(md, a0, N) for md, a0 in CASES for N in (1, 2)], chunksize=1))
    out = os.path.join(lc.HERE, 'analysis', 'lens_cases')
    t.to_csv(out + '.csv', index=False, float_format='%.6g')
    with open(out + '.md', 'w') as f:
        f.write('Model (spec 17: d_N + path) LG content at N_c = 30, 10 um; lens_cases.py\n\n')
        f.write('| ' + ' | '.join(t.columns) + ' |\n|' + '---|' * len(t.columns) + '\n')
        for row in t.itertuples(index=False):
            f.write('| ' + ' | '.join(f'{v:.4g}' if isinstance(v, float) else str(v) for v in row) + ' |\n')
    print(open(out + '.md').read())
