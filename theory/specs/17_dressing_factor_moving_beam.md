# Dressing factor for a moving sheet (D ≠ 1): spec

> **Status: APPROVED 2026-12-02.** Written 2026-12-02. Stop at the checkpoint (§8) for review.

## 1. Purpose

The paper's Sec. IV.E claims that the ponderomotive lens is described **without free parameters** by a per-electron
dressing factor $d_N(r)$, for any Doppler factor $D$. Today this is shown only for electrons at rest
(`theory/work/future_dev/ponderomotive_lens.md`, test 1: fidelity 0.9999 / 0.9986 for N = 1 / 2 at $a_0=0.1$ and 0.9996 / 0.997 at $a_0=0.2$). The
paper's runs are at $D=27$ (10 µm, γ = 13.52) and $D=7.637$ (800 nm, γ = 3.884). `lg_decomposition._source_model`
refuses them ("electrons not at rest: not implemented"), and `dressing_factor` uses `k_ratio = ω/ω_L`, which is
right only at $D=1$.

This spec extends the coherent-source prediction of `lg_decomposition.py` to a moving sheet in the head-on geometry.
It produces the lens fidelity table of IV.E from the existing runs, with no new solver runs except the cheap
single-electron calibration (§6, test B).

- **In scope:** `lg_decomposition.py` (`dressing_factor`, `_source_model`, the prediction block of `decompose_run`,
  the run-log section, the self-test); `reports/2026_thomson_paper/prelim/fig_lg/analyse_lg.py` (fidelity columns);
  the reference doc.
- **Out of scope:** any change to the solver or configs; amplitude corrections of order $A$ (§7); the transverse
  ponderomotive push; stacks and bunching factors.

## 2. Physics

Head-on geometry: the laser runs along $-z$, the sheet along $+z$ with zero transverse momentum, and the screen faces $+z$. The laser phase at the electron is
$\xi=\omega_L(t+z/c)$, the envelope amplitude is $g(\xi)$ and the local dressing is $A(r,\xi)=\tfrac12a_0^2|f(r)|^2g(\xi)^2$,
with $f$ the C++ mode amplitude (`laser_intensity_profile`, as now). Light-front momentum conservation, with the cycle average (manuscript
Appendix A, Eq. `light_front_time_derivatives`), gives $dt_+/d\xi=1/\omega_L$ and $dt_-/d\xi=(1+A)/(\omega_LD^2)$ with
$t_\pm=t\pm z/c$.

### 2.1 Phase rate toward a screen point at angle θ

The emitted wave at observation direction $\hat{\mathbf n}$ (angle θ to $+z$) has observer time
$t_{\rm obs}=t-\hat{\mathbf n}\cdot\mathbf r(t)/c+{\rm const}$. With the transverse position fixed (no transverse drift;
the quiver is averaged), $t-z\cos\theta/c=\tfrac12(1-\cos\theta)\,t_++\tfrac12(1+\cos\theta)\,t_-$. At a fixed
frequency ω the phase accumulated relative to N laser cycles is therefore

$$\Phi_N(r,\xi;\theta)=\int_{\xi_0}^{\xi}\Big\{\frac{\omega}{\omega_L}\Big[\frac{1-\cos\theta}{2}
+\frac{(1+\cos\theta)\,\big(1+A(r,\xi')\big)}{2D^2}\Big]-N\Big\}\,d\xi' .$$

- On axis (θ = 0) the rate is $\frac{\omega}{\omega_LD^2}(1+A)-N$: the present formula with **`k_ratio = ω/(ω_L D²)`**.
- At $D=1$ and θ = 0 the rate is the present formula unchanged.
- At fixed $\omega/\omega_{1,\rm ref}$, $\omega/(\omega_LD^2)=(\omega/\omega_{1,\rm ref})/(1+A_{\rm ref})$: **on axis,
  $d_N(r)$ does not depend on D.** Only the angular term (§2.3) and the mode along the path (§2.4) bring D in.
  This is the statement the paper needs: the same $d_N$ serves 10 µm, 800 nm and electrons at rest.
- The phase rate is exact for a plane wave with a cycle-averaged dressing and $\mathbf p_\perp=0$ at entry. The
  resonance condition (rate = 0 at constant A) reproduces Eq. `local_harmonic_frequency`, which checks the formula.

### 2.2 Dressing factor (default)

$$d_N(r)=\frac{\int d\xi\,g^N\,e^{i\Phi_N(r,\xi;0)}}{\int d\xi\,g^N},$$

which is `dressing_factor` with `k_ratio = ω/(ω_L D²)`. The prediction is unchanged otherwise: source
$u(r,0)^N d_N(r)$ over $r<R_{\rm beam}$, Fresnel-propagated from the plane $z=0$ to the screen distance $s$, times each
electron's near-axis angular factor $(r/s)^{|\Delta l|}e^{i\Delta l\phi}$ with $\Delta l=(N-1)\sigma$. For a moving electron the factor is
$\propto(D_r\theta)^{N-1}$, and its constant goes into the free complex scale.

**Source plane.** Spec 14 puts the collision at the focus: the sheet crosses $z=0$ at $t=0$, when the pulse peak is
there (`laser_delay 0` in every paper config). During the emission the electron moves by $\lesssim N_c\lambda_L/2$
along z, against $s\sim10^5$–$10^6\,\lambda_L$, so the Fresnel distance stays $s$. The longitudinal motion enters
only through $t_-$ in $\Phi_N$, as it should.

### 2.3 Option `angular`: the screen-angle dependence of the rate

With θ ≠ 0 the factor becomes $d_N(r;\theta)$. Relative to θ = 0, the resonance shifts by $D^2\theta^2/[4(1+A)]$
(Eq. `angular_detuning`): ≲ 1e-4 of the frequency at 10 µm within 16 θ_* and about 1e-3 at 800 nm (≈ 10% of the
a0 = 1, N_c = 8 line width). The source then depends on the screen radius, so the Fresnel transform no longer factorizes. Implementation:
- tabulate $d_N(r;\theta_j)$ on a coarse grid of $\theta_j$ that covers the screen. Use 17 values, and check 33;
- for each screen radius ρ, take the Fresnel integral with the source interpolated linearly in $\theta^2$ at
  θ = arctan(ρ/s). The Bessel matrix already has one row per screen radius. The source becomes one row per radius,
  so memory is chunked as `_FRESNEL_CHUNK` is now.

Use θ measured from the sheet centre, as the manuscript's θ is. The difference from the angle seen by each electron is $O(r/s)$.

**Why:** it tests the paper's explanation of the 10 µm / 800 nm twin differences (spectra 0.76% / 1.8%, maps
0.86% / 2.6% in L2 within 16 θ_*). The twin prediction with `angular` should differ by about as much as the twin maps do. Without it, the two predictions are the same.

### 2.4 Option `path`: the laser mode along the electron's path

The electron crosses the focus while the pulse passes. From $z=c(t_+-t_-)/2$,

$$\frac{dz}{d\xi}=\frac{1}{2k_L}\Big[1-\frac{1+A(r,\xi)}{D^2}\Big],\qquad z(\xi_c)=0 ,$$

with $\xi_c$ the envelope peak. At $D=1$ this is the drift $-A/(2k_L)$ of the at-rest dent. At $D\gg1$ it is $1/(2k_L)$.
The mode the electron sees changes with $z(\xi)$ through $w(z)$, the curvature and the Gouy phase. With this option the harmonic
source of one electron is the N-th power of the laser's complex mode at its position, relative to its value at the focus:

$$d_N^{\rm path}(r)=\frac{\int d\xi\,g^N\,\big[u_L(r,z_L(\xi))/u_L(r,0)\big]^N e^{i\Phi_N}}{\int d\xi\,g^N},\qquad
A(r,\xi)=\tfrac12a_0^2|f(r,z_L(\xi))|^2g^2 ,$$

with $u_L$ the code's own LG mode in the laser frame (`lg_mode`'s amplitude and phase, or the C++
`LaguerreGaussLaser::complex_amplitude`) and $z_L=-z$ the distance along the laser's propagation direction. Here $A$ is
integrated with $z(\xi)$, i.e. the ODE above is solved per radius, which is a cumulative sum on the ξ grid as Φ is.

**Size** for the fig_lg runs ($N_c=30$, $w_0=10\lambda_L$, $z_R=314\lambda_L$): $z$ spans about $\pm N_c\lambda_L/2=\pm0.048\,z_R$
over the emission. The Gouy phase therefore shifts the local frequency by $(2p+|l|+1)/(2k_Lz_R)$ relative: 7.6e-4 for LG₀²
and 1.8e-3 for LG₂², against a line width of 1.25e-2. The curvature adds $(r/w_0)^2/(2k_Lz_R)$. Expected effect on the fidelity:
1e-4 to 1e-3, largest for LG₂². It is not in the paper's "local plane-wave" statement, so it is reported as a
correction, not as the model.

**Sign:** the Gouy and curvature phases must enter with the sign of the C++ laser field. Verify it with test B (§6)
before quoting any `path` result. A wrong sign shows as an r-dependent phase error of $\sim2(r/w_0)^2\times0.05$ rad
at the ring.

## 3. Code changes

1. **`dressing_factor(rr, N, k_ratio, A_r, envelope, *, theta=None, D=1.0, path=None)`.**
   - `k_ratio` keeps its meaning ($\omega/\omega_L$).
   - The rate is `k_ratio * ((1 - cos θ)/2 + (1 + cos θ)(1 + A g²)/(2 D²)) - N`.
   - At `theta=None` (θ = 0) and `D=1.0` it is byte-identical to now.
   - `path`, if given, carries the mode callable and $k_L$ for §2.4.
2. **`_source_model`.**
   - Accept $p_x=p_y=0$ and any $p_z$ for which the head-on check of `scaled_parameters` passes. Laser along $-z$, screen normal $+z$: refuse otherwise, with the reason.
   - Take **D from `py_scripts/utils/scaled_parameters.py`** (`sp.D`), the single source of scaled quantities. Do not compute it a second time.
   - Add `'D'` to the returned dict, and the envelope peak $\xi_c$ for `path`.
3. **`decompose_run`, prediction block.** For each helicity component report:

   | Key | Prediction |
   |---|---|
   | `fidelity` (exists) | $u^N$, no dressing |
   | `dressed.fidelity` (exists) | $u^Nd_N$, §2.2 |
   | `dressed.phase_only` | $u^N\,d_N/\lvert d_N\rvert$ |
   | `dressed.abs_only` | $u^N\lvert d_N\rvert$ |
   | `dressed.abs_d0`, `phase_w0`, `abs_ratio_w0` (exist) | $d_N$ at r = 0 and at the mode's peak radius $r_{\rm pk}$ (not $w_0$: LG₀⁰ has $r_{\rm pk}=0$) |
   | `angular.fidelity` | §2.3, only with `--angular` |
   | `path.fidelity` | §2.4, only with `--path` |

   The phase-only and amplitude-only rows are what `ponderomotive_lens.md` reported by hand. The paper's table needs
   them.
4. **Options:** `--angular`, `--path` (both off by default, since they cost more), and `--prediction-only`, which skips the
   (w0, z0) scan when only the fidelities are wanted. It is useful for the a0 = 1 maps, where the scan fails anyway.
5. **Run-log section:** add D, `k_ratio/D²` and which options ran, and print the new keys in the existing
   "Coherent-source prediction" lines.
6. **`analyse_lg.py`:** add the columns `fid_bare`, `fid_dN`, `fid_phase`, `fid_abs`, `fid_angular`, `fid_path`, `abs_d0`,
   `phase_pk` to `lg_table`, or to a separate `lens_table.{csv,md}` if the table gets too wide (implementer's choice;
   say which).
7. **Docs:**
   - `theory/reference/lg_decomposition_reference.md` §4.7: the moving-sheet prediction and the options. Remove
     "a moving beam" from "Not modelled";
   - `ponderomotive_lens.md`, "Not covered": point to this spec.

## 4. Inputs

| Runs | Where (this laptop: Legion) | Role |
|---|---|---|
| At-rest lens runs `20261030_111837`, `_111559`, `_112109`, `_112351` | `~/output/progress_report_20261029/lens_gaussian_pulse/` | regression (§6 A) |
| fig_lg: 8 peak maps + 2 ω_ref maps (10 µm, N_c = 30) | `~/Dropbox/tr/output/paper_2026/prelim/fig_lg/` (temporary copy; `~/output/paper_2026/` on the Dell G15 and the cluster) | main test (§6 C) |
| fig_maps: a0 = 1, N_c = 8, 10 µm and 800 nm, N = 1, 2; `10um_a0_0p1_LG02` (opposite σ) | `~/output/paper_2026/prelim/fig_maps/` | strong lens, twins, `angular` (§6 D) |
| Single-electron runs (new) | `~/output_tests/dressing_moving/` | calibration (§6 B) |

## 5. Expected results (to be checked, not assumed)

- **a0 = 0.1, N_c = 30** ($a_0^2N_c=0.3$): the $d_N$ fidelity should be close to the at-rest $a_0=0.1$ numbers (0.9999 /
  0.9986), and the bare fidelity should be above them (weaker lens).
- **a0 = 0.25, N_c = 30** ($a_0^2N_c=1.9$, the at-rest $a_0=0.2$ had 1.0 with 25 cycles): $d_N$ should be ≳ 0.99 if the
  local plane-wave picture holds. Values below that point to `path`, to the amplitude corrections (§7) or to the
  transverse push.
- **a0 = 1, N_c = 8** ($a_0^2N_c=8$): a stress test with no pass criterion. Report the fidelity and say where the model
  fails. It is a candidate explanation for the evenly spaced rings and the θ-linear phase (code `dev_notes.md`, 2026-11-27).

## 6. Tests

**A. Regression at D = 1.**
- The four at-rest runs give the fidelities of `ponderomotive_lens.md` ("Results with the report's pure Gaussian
  pulse") to the last printed digit, with the options off.
- With `--angular`, the at-rest runs' θ_max is small enough that the change should be ≤ 1e-4. Report it.

**B. Single-electron calibration at D = 27** (test 2 of `ponderomotive_lens.md`, moved to a moving electron; seconds per run).
- Setup: one electron at $r/w_0=0, 0.25, \dots, 1.5$; LG₀² and LG₀⁰; $a_0=0.25$ and $a_0=0.01$; N_c = 30; `average_pz 13.483 mc`.
  Configs in `config/work/` or `checks/one_electron/`, generated from a fig_lg map config with the beam reduced to one electron
  (`beam_particle_count 1`, `beam_center_x`).
- Screen: one on-axis point for N = 1. For N = 2, one point at a fixed angle ≫ r/Z, e.g. 4 θ_*.
- Frequency: `omega_list` at the fig_lg peak.
- Measurement: $F(a_0=0.25)/F(a_0=0.01)$ at each r, with the geometric phase $k(|X-x_e|-|X|)$ removed and the
  $a_0^N$ scaling divided out. This gives $d_N(r)$ from the full code, up to one common complex constant.
- Compare with §2.2, and with §2.4 (`path`). This fixes the sign of §2.4.
- Pass: $|d|$ and phase differences relative to r = 0 below 1e-3 (default) or explained by `path`.

**C. Main test.**
- Run `analyse_lg.py` with the new columns on the 10 fig_lg maps, then once more with `--angular --path`.
- Output: the lens table for IV.E.

**D. Strong lens and twins.**
- Run the prediction (`--prediction-only`, with and without `--angular`) on the four a0 = 1 fig_maps runs.
- Report, for N = 1 and 2:
  - the twin difference of the predictions against the twin difference of the maps (`figures/checks/maps_twin_compare.py`'s metric);
  - the fidelity per run.

**E. Self-test** (`--self-test`): add two cases.
1. A → 0 with `k_ratio = N D²` gives $d_N=1$ for any D.
2. $d_N$ at (D, $k_{\rm ratio}$) equals $d_N$ at (1, $k_{\rm ratio}/D^2$) on axis.

## 7. Open points

- **Amplitude corrections of order A**, left out as at D = 1. They come from three places:
  - the Jacobian $dt_{\rm obs}/d\xi\propto1+A$;
  - the drift-frame boost $D_r=D/\sqrt{1+A}$ in the field amplitude;
  - $(D_r\theta)^{N-1}$ in the angular factor.

  Each is an r-dependent factor $(1+A)^{\nu}$ with ν of order 1, i.e. up to $\kappa a_0^2/2\approx1.7\%$ at a0 = 0.25 (LG₀²).
  Derive ν only if test C stays below 0.999 at a0 = 0.25 and `path` does not close the gap.
- **The angle in §2.3:** from the sheet centre (proposed) or per electron. The difference is $O(r/s)$, below 1e-5 here.
- **Whether `path` belongs in the paper** (as a quoted correction), or only in the supplement. Decide from test C.
- **IV.E plan bullet "the same test at D = 1, a0 = 0.26 and 0.52":** by §2.1 the on-axis $d_N$ is D-independent at
  fixed $\omega/\omega_{1,\rm ref}$, so a D = 1 rerun tests only `path` and the angular term (both vanish at D = 1 for
  θ → 0, but ξ = 0 there). Decide whether it is still needed.

## 8. Checkpoint

Implement §3, then stop and show:
- test A (the regression table);
- test B (the $d_N(r)$ comparison and the sign of `path`);
- the lens table from test C.

Test D and the doc updates follow after review.
