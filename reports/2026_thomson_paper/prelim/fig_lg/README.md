# Runs for Sec. IV.D (LG content) and IV.E (ponderomotive lens)

Decided 2026-11-27: the same four cases serve both sections; which go to the paper and which to the supplement is
chosen from the results.

- **LG (0, 2) and LG (2, 2)** (both l = 2: one ring against three), **a0 = 0.1 and 0.25**, circular polarization with
  the helicity of Figs. 2 and 3 (lab σ = −1, m = −2; selection rule l = −2, −5 for N = 1, 2), harmonics N = 1, 2.
- **10 µm, γ = 13.520 (route A), N_c = 30**, cutoff 6, `w0 = 10 λ_L`, polar-lattice sheet (radius from the LG table:
  2.37 w0 and 3.22 w0). Lens strength a0²N_c = 0.3 and 1.9, the range where the lens shows but the LG decomposition
  still works (the earlier a0²N_c = 2 runs: fidelity without d_N 0.92 / 0.56, with it 0.9999 / 0.9986). N_c = 8 would
  give 0.08 and 0.5. No 800 nm twin planned (optional, supplement).
- **Estimates** (Eqs. of manuscript III.A; κ = 0.541, 0.481): dressing span 0.27% / 0.24% (a0 = 0.1) and 1.7% / 1.5%
  (a0 = 0.25) against a line width of 1.25% (N = 1), 0.88% (N = 2); fringe number ≤ 1.3.
  ω_N,ref lies below the line by ~0.25% (a0 = 0.1, a fifth of the width) and ~1.5% (a0 = 0.25, more than the width).
- **Screen** L of `runs_sec4_plan.md`: Z/Z_* = 2.81. A weak-field Fresnel estimate (source u^N) puts 99.99% of the
  flux within 2.8–3.1 θ_* for (0, 2) and 3.7 / 4.8 θ_* (N = 1 / 2) for (2, 2). a0 = 0.1: lines and maps to 8 θ_*;
  a0 = 0.25: lines to 16 θ_* (the lens widens the emission), map radius set from them.

## Stages

1. `run_all.sh` (default ids): 8 line spectra (`*_line`, dense spectrum on a radial line, as `../fig_spectrum`) and
   the two a0 = 0.1 maps (`*_a0_0p1_map`, N = 1, 2 at ω_N,ref in one run). ~250 CPU h, ~2 h on 128 CPUs.
   Done: job 32588 (2026-11-27, 2 h 20 min); results in `theory/work/dev_notes.md` (2026-11-28).
2. `run_all.sh stage2`: 8 maps `*_a0_{0p1,0p25}_N{1,2}_map`, one harmonic per run at the peak of its line's
   screen-integrated spectrum (`PEAKS` in `make_configs.py`). The a0 = 0.1 peaks are ~0.3 FWHM above ω_N,ref, so these
   also image a0 = 0.1 at the peak, as IV.C does (decided 2026-11-28; the ω_N,ref maps are kept). a0 = 0.25: radius
   16 θ_* with 1024 rings (LG (2, 2) has 0.4% / 1.9% of the flux beyond 8 θ_*, ≤ 2e-4 beyond 12), 0.5 λ for N = 2.
   ~500 CPU h, ~2 h on 256 CPUs. Done: job 32594 (2026-11-28, 3 h 04 min).

3. Z test (decided 2026-11-30): `run_all.sh zscan2` and `run_all.sh zscan4`, one job each: the 8 peak maps again
   at 2 Z and 4 Z (`*_map_Z2`, `*_map_Z4`; screen radius scaled with Z, same angular coverage and rings), to check
   that the LG coefficients at a fixed (w0, z0) do not depend on the screen position. `zscan2` also runs
   `10um_LG22_a0_0p25_N1_map_R2048` (original Z, 2048 rings), since the ring-decimation check
   (`decimate_rings.py`, dev_notes 2026-11-30) put that share at 0.897 ± ~0.015. ~3 h per job on 256 CPUs.

4. LG (0, 0), a0 = 0.1 (decided 2026-12-10, for Fig. 4 and the IV.D table): `run_all.sh lg00`, the two lines and the two
   peak maps in one job. The maps use the model's peaks (`lens_cases.py`); check them against the lines, and change
   `PEAKS` and rerun the maps if they differ by a sizeable part of the line width.

5. a0 = 1, N_c = 8 (decided 2026-12-11, for Table II and the validity limit in IV.E): `run_all.sh a0_1`, 8 maps
   (`A0_1_MAPS` in `make_configs.py`): LG (0, 2) N = 1, 2 (the `../fig_maps` runs on a finer lattice, so that the grating
   replica stays off the screen); LG (0, 0) N = 1 at three fringes and N = 2; LG (2, 2) N = 1, 2. At the model's peaks:
   the fidelity compares model and simulation at the same frequency, so no lines are needed first.

Map screen: circular, 512 equal-area rings × 65 azimuths (64 distinct; `plot_observables` takes ∂_φ by FFT).
Lattice: 1 λ, and 0.5 λ for the a0 = 0.25 N = 2 lines (grating replica beyond 1.5 × the screen radius).

`make_configs.py` writes `configs/<id>.cfg` from `config/reference/spectrum_line_lattice_2d.cfg` (the IV.B base;
a line config differs from the matching `../fig_spectrum` one only in a0, p and the window). Don't edit the configs by
hand. `require_clean_build true`: commit before building. Outputs: `~/Dropbox/work/output/paper_2026/prelim/fig_lg/<id>/<timestamp>/`.

**Note:** the earlier test `../fig_maps/10um_a0_0p1_LG02` (LG (0, 2), a0 = 0.1, N_c = 30, same screen) has the
**opposite** laser helicity (`laser_zeta_2_im -1`): it is the anti-aligned case, not a repeat of
`10um_LG02_a0_0p1_map`.

## Analysis

`analyse_lg.py` → `analysis/lg_table.{csv,md}`: angular momentum per photon, helicity and l purity, and the LG content
of E_- (p = 0..8, waist and waist-position scan, z0 in Z_*) for the 8 peak maps and the 2 ω_ref maps (~30 min on a
laptop). Results: `theory/work/dev_notes.md` (2026-11-30).
Z test (2026-12-01): `analyse_lg.py --fixed-from analysis/lg_table.csv --out-name zscan_fixed <ids>` fits each run at its
stage-2 map's (w0, z0): `analysis/zscan_fixed.{csv,md}`. Shares agree to <= 1.4e-3 at 2 Z and 4 Z.
