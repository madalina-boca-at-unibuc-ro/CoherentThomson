#!/usr/bin/env python3
"""
Plot of the omega scan (omega_scan.py, model 3, LG (0, 2), 10 um): the basis refitted at each frequency across the
line, waist w / w0 and waist position z0 / Z_*, with the share of the best mode and its p, against
omega / omega_peak - 1. The spectrum (int |E|^2 dS / max) is the grey background. Columns: a0 = 0.25 (N_c = 30),
a0 = 1 (N_c = 8); colours: N = 1, 2. The basis fitted at the peak (fine grid) is marked by a star.
Note: the refit grid is coarse (w: 46 log-spaced values in 0.1-2, z0: steps of 0.05 Z_*), so the curves are steps.

Output: analysis/omega_scan_wz0.{png,pdf}.  Usage: python3 plot_omega_scan.py
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
df = pd.read_csv(os.path.join(HERE, 'analysis', 'omega_scan.csv'))
# basis fitted at the peak (fine grid), from the omega_scan.py run log (analysis/omega_scan_line.md has the shares)
PEAK = {(0.25, 1): (1.0235, 0.892, 0.400), (0.25, 2): (2.0409, 0.425, 0.150),
        (1.0, 1): (1.2723, 0.372, 0.100), (1.0, 2): (2.5380, 0.150, 0.275)}
COL = {1: '#1f6fb4', 2: '#d1502a'}

fig, axs = plt.subplots(3, 2, figsize=(10, 8.4), sharex='col', constrained_layout=True)
for j, (a0, nc) in enumerate([(0.25, 30), (1.0, 8)]):
    for N in (1, 2):
        d = df[(df.a0 == a0) & (df.N == N)].sort_values('omega')
        om_pk, w_pk, z_pk = PEAK[(a0, N)]
        x = d.omega / om_pk - 1
        c = COL[N]
        for i, (key, lab) in enumerate([('refit_w', r'$w/w_0$'), ('refit_z0', r'$z_0/Z_*$'),
                                        ('refit_share', 'share of best mode')]):
            ax = axs[i, j]
            if N == 1:                                   # spectrum as background, scaled to the axis
                ax.set_ylabel(lab)
            ax.plot(x, d[key], '-o', color=c, ms=4, lw=1.2, label=f'$N={N}$')
            if key == 'refit_share':
                ax.plot(x, d.fixed_share, ':', color=c, lw=1.2,
                        label=f'$N={N}$, basis fixed at peak')
                for xx, yy, p in zip(x, d[key], d.refit_p):
                    ax.annotate(str(int(p)), (xx, yy), textcoords='offset points', xytext=(0, 5),
                                ha='center', fontsize=7, color=c)
            else:
                ax.plot([0], [w_pk if key == 'refit_w' else z_pk], '*', color=c, ms=12, mec='k', mew=0.5)
            # spectrum (grey) on a twin axis
            tw = ax.twinx()
            tw.fill_between(x, 0, d.spectrum, color=c, alpha=0.08, lw=0)
            tw.set_ylim(0, 1.05)
            tw.set_yticks([])
            ax.set_zorder(tw.get_zorder() + 1)
            ax.patch.set_visible(False)
    axs[0, j].set_title(rf'$a_0={a0:g}$, $N_c={nc}$')
    axs[2, j].set_xlabel(r'$\omega/\omega_{\rm peak}-1$')
    axs[2, j].set_ylim(0, 1)
    axs[0, j].legend(fontsize=8, loc='best')
    axs[2, j].legend(fontsize=7, loc='lower left')
fig.suptitle('LG$_0^2$, 10 µm, model 3: best LG mode refitted at each frequency (numbers: its $p$; '
             'shading: spectrum; star: fit at the peak)', fontsize=10)
for ext in ('png', 'pdf'):
    fig.savefig(os.path.join(HERE, 'analysis', f'omega_scan_wz0.{ext}'), dpi=150)
print('written analysis/omega_scan_wz0.{png,pdf}')
