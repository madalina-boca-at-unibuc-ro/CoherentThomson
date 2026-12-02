# Spec 17: dressing factor for a moving sheet — implementation notes

Status: implemented to the checkpoint (§8 of the spec) on 2026-12-02 (Legion laptop) and reviewed: the user made the
own-direction angular factor the default. Test D done the same day (it found and fixed a bug in `--angular`). Spec: `theory/specs/17_dressing_factor_moving_beam.md`.

## Where the code is

- `py_scripts/radiation/lg_decomposition.py`:
  - `dressing_factor(rr, N, k_ratio, A_r, envelope, theta=None, D=1.0, path=None)`: rate
    `k_ratio [(1 − cos θ)/2 + (1 + cos θ)(1 + A g²)/(2D²)] − N`. With `theta=None, path=None` the on-axis branch
    is the old code at `k_ratio/D²` (bit-identical at D = 1). Otherwise it returns `(len(rr), len(theta))`.
  - `laser_mode_ratio(r, z_L, p, l, w0, k_L)`: `f(r, z_L)/f(r, 0)` of the C++ mode (no azimuth), written as a ratio
    so that the `r^|l|` cancels; at a Laguerre node of `f(r, 0)` the Laguerre ratio is set to 1.
  - `coherent_source_prediction(..., dressing_theta=None, electron_angle=False)`; `fresnel_propagate_radial` takes
    several sources at once; `_interpolate_theta` (linear in θ²).
  - `_source_model`: moving electrons allowed in the head-on geometry of `scaled_parameters.py`, D taken from it;
    `path_ok` refuses the path option for a flat top or `laser_delay ≠ 0` with moving electrons.
  - `_predict`: all variants of one component; `_prediction_lines` writes them to the run log.
  - Options `--prediction-only`, `--angular`, `--path`. Self-test section 6 (D-scaling, θ = 0 column, mode ratio
    against `lg_mode`).
- `reports/2026_thomson_paper/prelim/fig_lg/analyse_lg.py --lens`: `analysis/lens_table.{csv,md}`.
- `checks/dressing_moving/dressing_moving.py`: test B (single electrons), indexed in `checks/README.md`.
- Docs: `theory/reference/lg_decomposition_reference.md` §4.7; `theory/work/future_dev/ponderomotive_lens.md`
  ("Not covered").

## Deviations and judgment calls

- **Path option:** z(ξ) from one predictor-corrector pass (A at the focus, then A along that z); z = 0 at the
  envelope peak (ξ = 0 of the envelope grid, interpolated). The second pass changes nothing visible.
- **`phase_pk` instead of `phase_w0`:** both are kept (`phase_w0` for the old runs' log lines); `r_pk` is the
  argmax of `|f|²` on a 4001-point grid to 4 w0.
- **Addition not in the spec: `electron_angle`.** Test C showed N = 2 limited by the single-electron angular factor
  taken from the sheet centre, `(r/s)^|Δl|`. Each electron sees the screen point in the direction `(ρ − r_e)/s`;
  at Z/Z_* = 2.81 the difference is O(r_e/ρ), not small. The exact factor `[(ρ e^{iσ'φ} − r_e e^{iσ'φ_e})/s]^n`
  (σ' = sign Δl, n = |Δl|) is expanded binomially: term j is the source × `r^j` propagated with `L = Nm + jσ'`. It
  is **the default since 2026-12-02** (decided by the user at the checkpoint); the centred factor is still reported
  (`fidelity_centred`, `dressed.fidelity_centred`, `path.fidelity_centred`; `_centred` columns of the lens table).
  N = 1 (Δl = 0) is unchanged. Checked against an independent script (scratch, same formula) on the LG (2, 2)
  a0 = 0.1 N = 2 map: 0.999007 both.

## Checks

### A. Regression at D = 1 (`~/output/progress_report_20261029/lens_gaussian_pulse/`, 4 runs)

Every printed number of the old run-log lines is reproduced (bare and d_N fidelities, `|d_N(0)|`,
`d_N(w0)/d_N(0)`), e.g. a0 = 0.1: 0.9222 → 0.9999 (N = 1), 0.5644 → 0.9986 (N = 2); a0 = 0.2: 0.3323 → 0.9996,
0.0160 → 0.9969. Phase-only / magnitude-only reproduce `ponderomotive_lens.md` (0.9986 / 0.9247, 0.9966 / 0.5833 at
a0 = 0.1; 0.8656 / 0.5110, 0.8353 / 0.2381 at a0 = 0.2). `--angular` changes the E_- fidelities by ≤ 3e-5, `--path`
by ≤ 1e-6 at rest. Since the own-direction default these are the `_centred` numbers (reproduced again after the
switch); with the default, E_- with d_N becomes 0.9999 / 0.9993 (a0 = 0.1) and 0.9996 / 0.9969 (a0 = 0.2), N = 1 / 2
(Z/Z_* = 10.2, so the change is small).

### B. Single electron at D = 27 (`checks/dressing_moving/`, 28 runs × 2 screen angles)

`d_N(r)` measured from the full code (E_-, geometric phase and single-electron angular factor removed, divided by
`f(r)^N`) against the formula, both normalized; `inf` = 1 − fidelity over r = 0…1.5 w0 (weight r):

| case | plain | path | path, sign flipped | no dressing |
|---|---|---|---|---|
| LG (0, 2), a0 = 0.01, N = 1, axis | 5.6e-4 | **4.6e-11** | 2.5e-3 | 5.6e-4 |
| LG (0, 2), a0 = 0.25, N = 1, axis | 6.5e-4 | **7.7e-6** | 2.3e-3 | 0.25 |
| LG (0, 0), a0 = 0.01, N = 1, axis | 1.2e-2 | **4.9e-6** | 3.7e-2 | 6.3e-2 |
| LG (0, 0), a0 = 0.25, N = 1, axis | 2.2e-4 | **1.9e-5** | 6.5e-4 | 0.99 |
| LG (0, 2), a0 = 0.01, N = 2, 20 / 60 θ_* | 5.0e-3 / 3.8e-3 | 4.0e-4 / **4.5e-5** | 1.9e-2 / 1.5e-2 | |
| LG (0, 2), a0 = 0.25, N = 2, 20 / 60 θ_* | 7.7e-3 / 3.2e-3 | 5.3e-3 / **6.9e-4** | 1.2e-2 / 8.7e-3 | 0.65 / 0.67 |

- The dressing formula holds for a moving electron, and the **path term is real, with the implemented sign** (the
  flipped sign is worse every time). Even at a0 = 0.01 the mode along the path changes `d_N(r)` at the 1e-3 level
  (curvature and Gouy phase at the detuned frequency).
- N = 2 off axis: the residual falls ~1/θ² from 20 to 60 θ_* (4e-4 → 4.5e-5 at a0 = 0.01). Single-electron N = 2
  near the axis has a part from the laser's longitudinal field, of relative order ε/(D_rθ) (5% at 20 θ_*), which the
  model leaves out.
- The remaining a0 = 0.25 residuals (≤ 2e-5 for N = 1) are of the order of the O(A) amplitude terms the model leaves
  out (spec §7).
- A bug in the first version of the comparison script (`'0p25' in cid` also matched `r0p25`) gave a spurious
  0.3 rad outlier at r = 0.25 w0; fixed before the numbers above.

### C. fig_lg maps (`analysis/lens_table.md`)

`analyse_lg.py --lens` on the 8 peak maps and 2 ω_ref maps (10 µm, D = 27, N_c = 30, Z/Z_* = 2.81; runs from
`~/Dropbox/tr/output/paper_2026/prelim/fig_lg/`, the temporary copy; ~7 min on the Legion). Fidelity of E_-, peak maps:

| mode, a0, N | bare | d_N | d_N phase only | d_N + path | d_N + path + angle | d_N, centred factor | d_N + path, centred |
|---|---|---|---|---|---|---|---|
| LG (0, 2), 0.1, 1 | 0.9918 | 0.99999 | 0.99998 | 0.999996 | 0.999996 | 0.99999 | 0.999996 |
| LG (0, 2), 0.1, 2 | 0.9637 | 0.99978 | 0.99979 | 0.99988 | 0.99988 | 0.9979 | 0.9973 |
| LG (0, 2), 0.25, 1 | 0.7419 | 0.99965 | 0.9929 | 0.99997 | 0.99997 | 0.99965 | 0.99997 |
| LG (0, 2), 0.25, 2 | 0.3413 | 0.9984 | 0.9714 | 0.99991 | 0.99991 | 0.9768 | 0.9724 |
| LG (2, 2), 0.1, 1 | 0.9951 | 0.99988 | 0.99992 | 0.999993 | 0.999993 | 0.99988 | 0.999993 |
| LG (2, 2), 0.1, 2 | 0.9593 | 0.9990 | 0.99967 | 0.99988 | 0.99988 | 0.9224 | 0.9221 |
| LG (2, 2), 0.25, 1 | 0.8469 | 0.99675 | 0.9881 | 0.99994 | 0.99994 | 0.99675 | 0.99994 |
| LG (2, 2), 0.25, 2 | 0.2311 | 0.9831 | 0.9604 | 0.99981 | 0.99983 | 0.9649 | 0.9673 |

(Default angular factor: each electron's own direction; "centred": from the sheet centre, the earlier default.)

- **With d_N and the path term, every map is explained to ≥ 0.9998 with no free parameter** (the ω_ref maps too:
  ≥ 0.99988). The lens is the dressing phase (phase only already 0.96–0.99998).
- **N = 1:** d_N alone ≥ 0.9968; the path term brings LG (2, 2) a0 = 0.25 from 0.9968 to 0.99994 (its Gouy shift,
  (2p+|l|+1)/(2k_Lz_R), is the largest).
- **N = 2:** limited by the angular factor from the sheet centre (0.92 for LG (2, 2) even at a0 = 0.1); each
  electron's own direction fixes it, and the path term is then visible (0.998 → 0.9999).
- **Angular term:** ≤ 1e-3 change at 10 µm (as expected: ≲ 1e-4 of the frequency). Its test is the 800 nm twin
  (test D, after review).
- The at-rest case is consistent: phase only carried the lens there too (test A).

### D. Strong lens and the 800 nm twins (`reports/2026_thomson_paper/figures/checks/maps_lens_twin.py`)

The four fig_maps runs (LG (0, 2), a0 = 1, N_c = 8, a0²N_c = 8, Z/Z_* = 2.85; 10 µm D = 27 and 800 nm D = 7.637;
each harmonic at its own spectral peak). Fidelity of E_- to the prediction:

| N, λ | bare | d_N | d_N + angle | d_N + path | d_N + path + angle |
|---|---|---|---|---|---|
| 1, 10 µm | 0.2472 | 0.99072 | 0.99072 | 0.99080 | 0.99080 |
| 1, 800 nm | 0.2472 | 0.99038 | 0.99045 | 0.99050 | 0.99056 |
| 2, 10 µm | 0.0021 | 0.99454 | 0.99457 | 0.99538 | 0.99540 |
| 2, 800 nm | 0.0023 | 0.99339 | 0.99394 | 0.99438 | 0.99486 |

Twin difference (relative L2 after carrier removal, normalization and a global phase, as `maps_twin_compare.py`),
θ ≤ 4 / 8 / all θ_*:

| | N = 1 | N = 2 |
|---|---|---|
| maps | 1.4e-3 / 5.3e-3 / 8.6e-3 | 1.65e-2 / 2.0e-2 / 2.6e-2 |
| prediction, bare | 1.4e-4 / 1.4e-4 / 1.9e-4 | 1.6e-3 / 1.6e-3 / 1.7e-3 |
| prediction, d_N | 6.9e-4 / 9.4e-4 / 1.2e-3 | 1.8e-2 / 2.1e-2 / 2.1e-2 |
| prediction, d_N + angle | 5.3e-4 / 1.5e-3 / 2.6e-3 | 1.7e-2 / 2.0e-2 / 2.1e-2 |

- **Even at a0²N_c = 8 the parameter-free model explains 99.0% (N = 1) and 99.5% (N = 2) of the field**, against
  25% and 0.2% without dressing, at both wavelengths. The evenly spaced rings and the θ-linear phase of these maps
  (dev_notes 2026-11-27) are the d_N lens.
- **N = 2 twins:** the maps differ by 1.7–2.6%, and d_N alone reproduces 1.8–2.1%: the difference comes from the
  two runs' imaging frequencies (2.5401 vs 2.5385, each at its own spectral peak) through d_N, not from the
  angular detuning.
- **N = 1 twins:** the angular term makes the predicted difference grow with θ as the maps' does, about a third of
  it (2.6e-3 against 8.6e-3 over the screen); the rest is of order ε = 2/(Dk_Lw0) (4.2e-3 at 800 nm) or other
  terms the model leaves out. The angular term also raises the 800 nm fidelities and leaves 10 µm unchanged, as it
  should (it scales as 1/D²).
- **Bug found and fixed by this test:** the first `--angular` version integrated the A-independent (free-flight)
  part of the rate from the start of the ξ grid. That part depends on θ for D ≠ 1, so each screen angle got a
  spurious constant phase (up to ~0.5 rad at 16 θ_* at 800 nm). It cancelled in test B (normalized per screen
  point) and is θ-independent at D = 1 (test A), so only the maps showed it (twin difference 4–5× the maps'). Now
  referenced to the collision, ξ = 0; the angular option requires `laser_delay = 0` for moving electrons, as the
  path option does. The lens table was regenerated with the fix.
