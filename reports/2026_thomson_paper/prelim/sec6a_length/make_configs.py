#!/usr/bin/env python3
"""
Sec. VI.A (loss of coherence in a sheet of finite length): configs at the paper's reference, as copies of the fig_lg
peak maps (LG (0, 2), 10 um, gamma = 13.52, w0 = 10 lambda_L; prelim/fig_lg/configs/10um_LG02_a0_*_N*_map.cfg) with
only the electron beam, the output folder and (random runs) the frequencies changed.

Claim to test: a smooth longitudinal profile rho(z) multiplies the coherent field by its form factor,
F = rho~(q_N) F_sheet + R, and leaves the mode, waist, lens and winding unchanged (the dressing enters q_N only through
N k_L / (1 + A) << k_N, so rho~ does not reweight the radii); R, from random positions, is incoherent (power
~ N_e (1 - rho~^2)) and has no LG structure.

Sets (sigma in units of lambda_1 = 2 pi / q_1, the solver's unit; q_1 sigma is quoted, q_2 sigma ~ 2 q_1 sigma):
  A  Gaussian lattice stacks (deterministic: no incoherent part), a0 = 0.25, N_c = 30, N = 1 and 2 at the peak
     (one harmonic per run, as the peak maps), q_1 sigma = 0.5, 1.0, 1.5;  ids ..._N{1,2}_stack_qs{0p5,1p0,1p5}
  B  the same at the strong lens, a0 = 1, N_c = 8, q_1 sigma = 1.0;        ids 10um_LG02_a0_1p0_N{1,2}_stack_qs1p0
  C  random electrons (cylinder of the table radius, H = 0, Gaussian z), a0 = 0.25, N = 1 and 2 at the peak (one
     harmonic per run: a single frequency keeps the solver's fast phase recurrence), N_e = 16384 and 65536,
     sigma = 1e-9 lambda_1 (reference; not 0, so that the RNG stream, hence the transverse sample, is the same as at
     q_1 sigma = 1.5) and q_1 sigma = 1.5;                  ids 10um_LG02_a0_0p25_N{1,2}_random_Ne{16k,64k}_qs{0,1p5}
Stacks: M = 16 sheets, cut 5 (span 10 sigma): the solver's edge criterion (2 pi / d - q_N) sigma >= 6 needs M >= 15
at q_2 sigma = 3 (electron_factory.cpp). The flat-sheet references are the fig_lg peak maps themselves.

Cost (single-sheet peak maps on 256 CPUs: a0 = 0.25 N = 1 575 s, N = 2 2470 s; a0 = 1 N = 1 586 s, N = 2 1643 s;
random ~0.34 s per electron): A 2.6 h (N = 1) and 11 h (N = 2) per run, B 2.6 h and 7.3 h, C 1.5 h (16k) and 6 h
(64k); ~80 node-hours, every run < 24 h (cpu-wide).

Usage: python3 make_configs.py      (writes configs/*.cfg next to this script)
"""
import math
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, '..', 'fig_lg', 'configs')
OUT_ROOT = 'Dropbox/work/output/paper_2026/prelim/sec6a_length'
M_SHEETS, CUT = 16, 5.0


def sigma(qs):
    return qs / (2 * math.pi)                          # lambda_1 units


def set_key(lines, key, value, note=''):
    pat = re.compile(rf'^{re.escape(key)}\s')
    new = f'{key:<24}{value}' + (f'  # {note}' if note else '')
    for i, line in enumerate(lines):
        if pat.match(line):
            lines[i] = new
            return
    lines.append(new)


def write(run_id, base_id, changes, header):
    lines = open(os.path.join(BASE, base_id + '.cfg')).read().rstrip('\n').split('\n')
    lines = [l for l in lines if not l.startswith('# 10um_')]      # the base's own header line, if any
    set_key(lines, 'output_folder', f'{OUT_ROOT}/{run_id}', 'resolved relative to the home directory')
    for key, value, note in changes:
        set_key(lines, key, value, note)
    os.makedirs(os.path.join(HERE, 'configs'), exist_ok=True)
    with open(os.path.join(HERE, 'configs', run_id + '.cfg'), 'w') as f:
        f.write(f'# {run_id}: {header}\n' + '\n'.join(lines) + '\n')
    print(run_id)


def stack(a_tag, N, qs):
    tag = f'{qs:.1f}'.replace('.', 'p')
    write(f'10um_LG02_a0_{a_tag}_N{N}_stack_qs{tag}', f'10um_LG02_a0_{a_tag}_N{N}_map',
          [('beam_stack_sheets', M_SHEETS, 'Sec. VI.A: Gaussian lattice stack'),
           ('beam_stack_sigma_z', f'{sigma(qs):.6g} lambda_1', f'q_1 sigma = {qs}'),
           ('beam_stack_sigma_z_cut', CUT, 'span H + 2 cut sigma_z = 10 sigma_z')],
          f'Sec. VI.A set {"A" if a_tag == "0p25" else "B"}: copy of 10um_LG02_a0_{a_tag}_N{N}_map (fig_lg) with a '
          f'Gaussian stack of {M_SHEETS} sheets, q_1 sigma = {qs}.')


def random(N, ne, qs):
    s = sigma(qs) if qs > 0 else 1e-9
    write(f'10um_LG02_a0_0p25_N{N}_random_Ne{ne // 1024}k_qs{f"{qs:.1f}".replace(".", "p") if qs else "0"}',
          f'10um_LG02_a0_0p25_N{N}_map',
          [('beam_distribution', 'random', 'Sec. VI.A set C'),
           ('beam_particle_count', ne, ''),
           ('beam_cylinder_height', '0.0 lambda_1', 'H = 0: Gaussian z only'),
           ('beam_sigma_z', f'{s:.6g} lambda_1', f'q_1 sigma = {qs}' + ('' if qs else ' (1e-9: same RNG stream as qs > 0)'))],
          f'Sec. VI.A set C: copy of 10um_LG02_a0_0p25_N{N}_map (fig_lg), {ne} random electrons, q_1 sigma = {qs}.')


def main():
    for N in (1, 2):
        for qs in (0.5, 1.0, 1.5):
            stack('0p25', N, qs)
        stack('1p0', N, 1.0)
    for N in (1, 2):
        for ne in (16384, 65536):
            for qs in (0.0, 1.5):
                random(N, ne, qs)


if __name__ == '__main__':
    main()
