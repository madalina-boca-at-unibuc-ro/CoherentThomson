#!/usr/bin/env python3
"""
Frequency dependence of the LG content across the spectral line, from the parameter-free coherent-source model
(model 3 of the paper: u^N d_N with the laser mode along the path, each electron's own direction; spec 17), for
LG (0, 2), 10 um, w0 = 10 lambda_L, gamma = 13.52 (as lens_cases.py), at the two lens strengths of the paper:
a0 = 0.25, N_c = 30 and a0 = 1, N_c = 8; harmonics N = 1, 2. No solver runs: it chooses the frequencies of the
omega-scan map runs and predicts what they should show.

For each (a0, N_c, N):
  1. model screen-integrated spectrum int |E|^2 dS on a fine frequency grid; the line is where it exceeds 5% of its
     maximum (the a0 = 1 fundamental has several fringes);
  2. at the peak: the fitted basis (largest single-mode share over p <= 8, waist w and position z0 scanned), as
     analyse_lg.py does for the maps;
  3. at N_SCAN frequencies across the line: shares |a_p|^2 / power in that fixed basis (p <= P_COUNT), the dominant
     mode, n90; and the basis refitted at that frequency (coarser w, z0 grid): best p, share, w_fit, z0;
  4. the line-integrated content: sum over the line of |a_p(omega)|^2 (fixed basis), divided by the line's power,
     i.e. the mode content of the whole pulse as a detector integrating over the line sees it.
Output: analysis/omega_scan.{csv,md} (one row per frequency) and analysis/omega_scan_line.md (line-integrated).

Usage: python3 omega_scan.py [--processes 8] [--n-scan 21]
"""
import argparse
import math
import os
import sys
from multiprocessing import Pool

ARGS, sys.argv = sys.argv[1:], sys.argv[:1]
import numpy as np
import pandas as pd
import lens_curve as lc
lg = lc.lg

P, L = 0, 2
R_BEAM_W0 = 2.37                                    # IoUtils::lg_beam_radius_in_w0 for LG (0, 2)
CASES = [(0.25, 30, 2.81), (1.0, 8, 2.85)]          # a0, N_c, Z/Z_* of the existing peak maps
W_FIT, Z0_FIT = np.geomspace(0.1, 2.0, 90), np.linspace(-1.5, 1.5, 121)
W_REFIT, Z0_REFIT = np.geomspace(0.1, 2.0, 46), np.linspace(-1.5, 1.5, 61)
P_FIT, P_COUNT = 8, 20
N_SPEC = 121
THETA_MAX = 30.0


class Case:
    def __init__(self, a0, N_c, z_ratio, N):
        self.a0, self.N_c, self.N = a0, N_c, N
        A_ref = 0.5 * a0 ** 2
        self.k1 = lc.OMEGA_L * lc.D ** 2 / (1 + A_ref) / lc.C
        self.Zs = 0.5 * self.k1 * lc.W0 ** 2
        self.ths = 2 / (self.k1 * lc.W0)
        self.s = z_ratio * self.Zs
        self.r = np.linspace(0, self.s * math.tan(THETA_MAX * self.ths), lc.N_R)
        self.phi = np.zeros_like(self.r)
        w = np.full(lc.N_R, self.r[1] - self.r[0]) * 2 * math.pi * self.r
        w[[0, -1]] *= 0.5
        self.w = w
        tau = 2 * math.pi * N_c
        xi = np.linspace(-lc.CUTOFF * tau, lc.CUTOFF * tau, lg._DRESSING_XI_POINTS)
        self.env = (xi, np.exp(-xi ** 2 / tau ** 2))
        k_L = 2 * math.pi / lc.LAMBDA_L
        self.path = {'k_L': k_L, 'mode_ratio': lambda rr, z: lg.laser_mode_ratio(rr, z, P, L, lc.W0, k_L)}
        self.m, sigma = -L, -1
        self.lt = N * (self.m + sigma) - sigma
        self.A_of = lambda rr: A_ref * lg.laser_intensity_profile(rr, P, L, lc.W0)
        rg = np.linspace(0, 4 * lc.W0, 4001)
        self.kappa = lg.laser_intensity_profile(rg, P, L, lc.W0).max()
        self.A_ref = A_ref

    def field(self, om):
        k_ratio = om * self.k1 * lc.LAMBDA_L / (2 * math.pi)
        dN = lambda rr: lg.dressing_factor(rr, self.N, k_ratio, self.A_of(rr), self.env, D=lc.D, path=self.path)[:, 0]
        E, _ = lg.coherent_source_prediction(self.r, self.phi, self.s, om * self.k1, self.N, self.lt, self.m, P, lc.W0,
                                             R_BEAM_W0 * lc.W0, dressing=dN)
        return E

    def shares(self, E, om, wb, z0, pmax):
        B = np.stack([lg.lg_mode(q, self.lt, self.r, self.phi, self.s - z0 * self.Zs, wb * lc.W0, om * self.k1)
                      for q in range(pmax + 1)], axis=1)
        return np.abs(B.conj().T @ (self.w * E)) ** 2 / np.sum(self.w * np.abs(E) ** 2)

    def fit(self, E, om, W, Z0):
        return max(((self.shares(E, om, wb, z0, P_FIT).max(), wb, z0) for z0 in Z0 for wb in W), key=lambda t: t[0])


def n90(sh):
    cum = np.cumsum(np.sort(sh)[::-1])
    return int(np.argmax(cum >= 0.9)) + 1 if cum[-1] >= 0.9 else P_COUNT + 2


def spectrum_grid(job):
    a0, N_c, zr, N = job
    c = Case(a0, N_c, zr, N)
    lo, hi = N * (1 + c.A_ref) / (1 + c.kappa * c.A_ref), N * (1 + c.A_ref)
    width = 0.375 / (math.sqrt(N) * N_c) * hi
    return np.linspace(lo - 2.5 * width, hi + 2.5 * width, N_SPEC)


def spectrum_point(job):
    case, om = job
    c = Case(*case)
    return float(np.sum(c.w * np.abs(c.field(om)) ** 2))


def point(job):
    (a0, N_c, zr, N), om, basis, weight = job
    c = Case(a0, N_c, zr, N)
    E = c.field(om)
    sh = c.shares(E, om, basis[0], basis[1], P_COUNT)
    re_sh, re_w, re_z0 = c.fit(E, om, W_REFIT, Z0_REFIT)
    re_all = c.shares(E, om, re_w, re_z0, P_FIT)
    flux = c.w * np.abs(E) ** 2
    cf = np.cumsum(flux) / flux.sum()
    return dict(a0=a0, N_c=N_c, N=N, omega=om, spectrum=weight, **{f's{q}': sh[q] for q in range(P_COUNT + 1)},
                fixed_p=int(np.argmax(sh)), fixed_share=float(sh.max()), fixed_n90=n90(sh),
                refit_p=int(np.argmax(re_all)), refit_share=re_sh, refit_w=re_w, refit_z0=re_z0,
                theta9999=float(np.arctan(c.r[np.searchsorted(cf, 0.9999)] / c.s) / c.ths))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--processes', type=int, default=8)
    ap.add_argument('--n-scan', type=int, default=21)
    a = ap.parse_args(ARGS)
    jobs = [(a0, N_c, zr, N) for a0, N_c, zr in CASES for N in (1, 2)]
    with Pool(a.processes) as pool:
        grids = [spectrum_grid(job) for job in jobs]
        cache = os.path.join(lc.HERE, 'analysis', 'omega_scan_spectra.npz')
        if os.path.exists(cache):
            spec_all = np.load(cache)['spec']
        else:
            flat = pool.map(spectrum_point, [(job, om) for job, g in zip(jobs, grids) for om in g], chunksize=1)
            spec_all = np.array(flat).reshape(len(jobs), N_SPEC)
            np.savez(cache, spec=spec_all, omegas=np.array(grids), cases=np.array(jobs))
        specs = list(zip(jobs, grids, spec_all))
        lines, points = [], []
        for job, oms, spec in specs:
            a0, N_c, zr, N = job
            inside = np.nonzero(spec > 0.05 * spec.max())[0]
            i = int(np.argmax(spec))
            y0, y1, y2 = spec[i - 1:i + 2]
            om_pk = oms[i] + 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2) * (oms[1] - oms[0])
            c = Case(*job)
            sh, wb, z0 = c.fit(c.field(om_pk), om_pk, W_FIT, Z0_FIT)
            om_lo, om_hi = oms[inside[0]], oms[inside[-1]]
            grid = np.linspace(om_lo, om_hi, a.n_scan)
            weights = np.interp(grid, oms, spec) / spec.max()
            lines.append(dict(a0=a0, N_c=N_c, N=N, omega_peak=om_pk, omega_lo=om_lo, omega_hi=om_hi,
                              rel_width_5pct=(om_hi - om_lo) / om_pk, peak_share=sh, peak_w=wb, peak_z0=z0,
                              n_peaks=int(sum(spec[j] > max(spec[j - 1], spec[j + 1]) and spec[j] > 0.05 * spec.max()
                                              for j in range(1, len(spec) - 1)))))
            print(f'a0 {a0} N_c {N_c} N {N}: peak {om_pk:.4f}, line {om_lo:.4f}-{om_hi:.4f}, basis w {wb:.3f} '
                  f'z0 {z0:.3f} share {sh:.4f}', flush=True)
            points += [(job, om, (wb, z0), wt) for om, wt in zip(grid, weights)]
        rows = pool.map(point, points, chunksize=1)
    t = pd.DataFrame(rows)
    out = os.path.join(lc.HERE, 'analysis', 'omega_scan')
    t.to_csv(out + '.csv', index=False, float_format='%.6g')
    cols = ['a0', 'N_c', 'N', 'omega', 'spectrum', 'fixed_p', 'fixed_share', 'fixed_n90', 'refit_p', 'refit_share',
            'refit_w', 'refit_z0', 'theta9999']
    with open(out + '.md', 'w') as f:
        f.write('Model 3 (spec 17) LG content across the line, LG (0, 2), 10 um; omega_scan.py. fixed = basis fitted '
                'at the peak; refit = basis refitted at each omega (coarser grid); spectrum = int |E|^2 dS / max\n\n')
        f.write('| ' + ' | '.join(cols) + ' |\n|' + '---|' * len(cols) + '\n')
        for r in t[cols].itertuples(index=False):
            f.write('| ' + ' | '.join(f'{v:.4g}' if isinstance(v, float) else str(v) for v in r) + ' |\n')
    with open(out + '_line.md', 'w') as f:
        f.write('Line-integrated LG content (fixed basis at the peak), weights int |E|^2 dS; omega_scan.py\n\n')
        f.write('| a0 | N_c | N | peak | line (5%) | rel. width | n_peaks | peak share | line share p=0..4 | '
                'line n90 |\n|---|---|---|---|---|---|---|---|---|---|\n')
        for ln in lines:
            g = t[(t.a0 == ln['a0']) & (t.N == ln['N'])]
            wts = g.spectrum.to_numpy()
            content = np.array([np.sum(wts * g[f's{q}']) for q in range(P_COUNT + 1)]) / wts.sum()
            f.write(f"| {ln['a0']} | {ln['N_c']} | {ln['N']} | {ln['omega_peak']:.4f} | {ln['omega_lo']:.4f}-"
                    f"{ln['omega_hi']:.4f} | {ln['rel_width_5pct']:.4f} | {ln['n_peaks']} | {ln['peak_share']:.3f} | "
                    + ', '.join(f'{v:.3f}' for v in content[:5]) + f" | {n90(content)} |\n")
    print(open(out + '_line.md').read())


if __name__ == '__main__':
    main()
