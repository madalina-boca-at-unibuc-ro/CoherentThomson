#!/usr/bin/env python3
"""
Sec. IV.D: number of LG modes that hold 90% of the power (n90) in the fig_lg peak maps, with a wider p range than
analyse_lg.py. E_- of each map is reduced to its radial profile f(r) e^{il phi} (mean over each ring; the l purity is
>= 1 - 2.3e-6), so the projections cost little. For each map:
  - scan of the basis (w, z0) for the largest single-mode share with p <= 8 (the paper's basis; checked against
    lg_table.csv where the map is there) and with p <= P_MAX (does a wider range change the basis?);
  - in the p <= 8 basis: shares for p <= P_MAX; n90 = number of modes, largest shares first, that reach 90%;
  - mode norms on the finite screen: a mode with norm < 0.99 is clipped, and the sum over p stops being reliable.
Output: analysis/lg_modes.{csv,md}.   Usage: python3 lg_modes.py [ids ...]
"""
import os, sys
IDS, sys.argv = sys.argv[1:], sys.argv[:1]
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'figures'))
import fig_lg_content as fc
lg = fc.lg
ROOT = os.path.expanduser('~/Dropbox/work/output/paper_2026/prelim/fig_lg')
DEFAULT = [f'10um_{m}_a0_{a}_N{N}_map' for m, a in (('LG00', '0p1'), ('LG02', '0p1'), ('LG02', '0p25'), ('LG22', '0p1'), ('LG22', '0p25'))
           for N in (1, 2)]
P_FIT, P_MAX, TARGET = 8, 40, 0.9
W_SCAN, Z_SCAN = np.geomspace(0.15, 2.0, 121), np.linspace(-1.5, 1.5, 121)


def analyse(run_id):
    field = fc.latest_run(ROOT, run_id)
    run = os.path.dirname(field)
    sp = fc.scaled_parameters(run)
    r, phi, w, s, cfg = fc.screen(field)
    lam = fc.convert_unit_to_number('lambda', cfg)
    Zs, w0 = sp.Z_star * lam, sp.w0_over_lambda * lam
    data = pd.read_csv(field, sep=' ', comment='#').sort_values('i_screen')
    assert data['i_omega'].nunique() == 1
    omega = float(data['omega'].iloc[0])
    k = omega * lg._read_fundamental_frequency_au(run) / lg.C_LIGHT
    Ex, Ey, _ = lg._get_E_total(data)
    _, E = lg.helicity_components(Ex, Ey)
    N = int(run_id.split('_N')[1][0])
    sm = lg._source_model(run, cfg)
    lt = N * (-sm['l'] - 1) + 1                              # lab m = -l_L, sigma = -1 (checked by the purity below)
    rings, idx = np.unique(np.round(r / r.max(), 9), return_inverse=True)
    W = np.bincount(idx, w)
    g = E * np.exp(-1j * lt * phi)
    f = (np.bincount(idx, w * g.real) + 1j * np.bincount(idx, w * g.imag)) / W
    rr = rings * r.max()
    tot = np.sum(w * abs(E) ** 2)
    purity = np.sum(W * abs(f) ** 2) / tot

    def shares(wb, z0, pmax, norms=False):
        B = np.stack([lg.lg_mode(p, lt, rr, 0.0, s - z0 * Zs, wb * w0, k) for p in range(pmax + 1)], axis=1)
        sh = abs(B.conj().T @ (W * f)) ** 2 / tot
        return (sh, (W[:, None] * abs(B) ** 2).sum(0)) if norms else sh

    def scan(pmax):
        return max(((shares(wb, z0, pmax).max(), wb, z0) for wb in W_SCAN for z0 in Z_SCAN), key=lambda t: t[0])
    b8, b20 = scan(P_FIT), scan(20)
    full, norms = shares(b8[1], b8[2], P_MAX, True)
    order = np.argsort(full)[::-1]
    cum = np.cumsum(full[order])
    n = lambda t: int(np.argmax(cum >= t)) + 1 if cum[-1] >= t else None
    n90 = n(TARGET)
    used = order[:n90] if n90 else order
    return dict(id=run_id, omega=omega, N=N, l=lt, purity=purity, rings=len(rr), p=int(np.argmax(full)), share=full.max(),
                w_fit=b8[1], z0=b8[2], sum8=full[:9].sum(), sum20=full[:21].sum(), sum40=full.sum(),
                n80=n(0.8), n90=n90, n95=n(0.95), p_used=' '.join(map(str, sorted(used))), min_norm_used=norms[used].min(),
                norm_p20=norms[20], best20_share=b20[0], best20_w=b20[1], best20_z0=b20[2],
                **{f'share_p{p}': full[p] for p in range(21)})


if __name__ == '__main__':
    rows = []
    for i in IDS or DEFAULT:
        rows.append(analyse(i)); print(i, 'done', flush=True)
    t = pd.DataFrame(rows)
    out = os.path.join(HERE, 'analysis', 'lg_modes')
    if os.path.exists(out + '.csv'):                      # keep the rows of maps not analysed now
        old = pd.read_csv(out + '.csv')
        t = pd.concat([old[~old['id'].isin(t['id'])], t]).sort_values('id', ignore_index=True)
    t.to_csv(out + '.csv', index=False, float_format='%.6g')
    c = [x for x in t.columns if not x.startswith('share_p')]
    with open(out + '.md', 'w') as fh:
        fh.write('n90 etc. of the fig_lg peak maps; lg_modes.py (basis: largest single share over p <= 8)\n\n')
        fh.write('| ' + ' | '.join(c) + ' |\n|' + '---|' * len(c) + '\n')
        for row in t[c].itertuples(index=False):
            fh.write('| ' + ' | '.join(f'{v:.4g}' if isinstance(v, float) else str(v) for v in row) + ' |\n')
    print(open(out + '.md').read())
