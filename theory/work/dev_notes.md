# Development notes

New entries, newest last. The record up to 2026-11-23 is frozen in `dev_notes_2026-07-28_to_2026-11-23.md` (paths
there predate the reorganization; `theory/archive/reorganization_plan.md` maps them).

## 2026-11-24: collision timing (spec 14)

- LG runs collided off the focus: the pulse peak met the beam at z = β/(1+β)·cutoff·σ·λ_L (49.9 λ_L for cutoff 4,
  74.9 for 6) while the focus is at the origin. With w0 = 10 λ_L that is 2.5–5.4% below the peak intensity, and N = 1
  at ω₁ (the red edge of the line at a0 = 1) changed 1.8× between cutoff 4 and 6. Found while chasing a fake N = 2
  signal; record: `~/Dropbox/work/AI-outputs/Claude/2026-11-24/screen_distance_and_harmonics_findings.md`.
- Spec 14 implemented to its checkpoint: `laser_delay` honoured, each electron starts at the pulse front, b(q) and
  the beam diagnostics use t = 0 positions. At the focus N = 1 no longer depends on the cutoff (ratio 1.000037).
  `theory/implemented/14_collision_timing.md`.
- Side result (n2_residue tests): the near-axis N = 2 of `simplified` at a0 = 1 was an O(dτ²) residue of the LR/BR
  cancellation (J_z = 0); use `long_distance_direct*` and cutoff 6 for weak harmonics. Record:
  `~/Dropbox/work/AI-outputs/Claude/2026-11-24/n2_residue/`.

## 2026-11-24: spectrum along a screen line (spec 15)

- `dense_frequency_spectrum` now runs on a line of screen points (rectangular `Nx` or `Ny` 1, circular `N_phi` 1),
  with a memory estimate and an 8 GB cap; `plot_spectrum_map.py` maps dP_z/dω, |E₊|, |E₋| over (θ, ω/ω₁) and gives
  the line-integrated spectrum. At a0 = 0.1 the integrated lines peak within their width of N ω₁ (offsets +0.0033,
  +0.0058). Next: the a0 = 1 scan the spec suggests, to see how far ω₁ is from the real spectrum.
  `theory/implemented/15_spectrum_map.md`.

## 2026-11-24: a0 scan and screen fields at arbitrary frequencies (spec 16)

- a0 scan on the line reference (0.1–1): harmonic N fills N × [(1 + a0²/2)/(1 + g a0²/2), 1 + a0²/2] ω₁ with g = 0.541
  for the code's LG (0, 2) (peak 0.736 a0), so ω₁ is below the line for a0 ≳ 0.3; at a0 = 1 the line breaks into
  islands in θ and fringes in ω (linear maps, `plot_spectrum_map.py --harmonic 1 --linear`).
- Spec 16: `omega_list` (`N:value`), N logged per frequency and read by the scripts, peaks and a ready `omega_list`
  line from `plot_spectrum_map.py`. `theory/implemented/16_omega_list.md`.

## 2026-11-24: N = 2 screen at a0 = 1 (end of session)

- `config/work/screen_N2_a0_1p0.cfg` (lattice 0.625 λ, 80 w0 screen at 160000 w0, 64 × 32, the five N = 2 peaks
  2.511–2.893 ω₁ of `~/output/20261124_184819`), run `~/output/20261124_191533` (65 min): Λ_zz/P_z = theory to 6
  digits at all five, pure E₋, J = −6. Main ring ~110–130 µrad and slowly decaying outer rings: 4–11% of the flux beyond
  0.9 R_max (30% at 2.893). Next: containment (R_max ~150 w0, N_R 128, below the lattice order at ~1.1 mrad; one
  frequency per run keeps the fast path), or dressing ω_N with the laser's real peak a² (a spec).
- Distance test (a0 = 1 line spectrum at 640000 w0 = 64 m, line to 160 w0 so 0–250 µrad as at 16 m; run
  `~/output/20261124_202914`): the (θ, ω) maps are the same as at 16 m (N = 1 indistinguishable, N = 2 marginally
  crisper), |E| ∝ 1/D and dP_z/dω ∝ 1/D² exactly, integrated peaks within 0.001 ω₁ and 3% in height. The island
  structure is the far-field pattern of the source, not a Fresnel effect: 16 m is already far field for it.

## 2026-11-26: agent instructions in one file

- `AGENTS.md` is now the single copy of the agent instructions; `CLAUDE.md` only imports it (`@AGENTS.md`), so edit
  `AGENTS.md`. Per-run findings (a0 = 1 N = 2 containment, the n2_residue record path) moved out of it to this log.
  `theory/README.md` + this file stand in for the Dropbox-wide `AI_NOTES.md`.

## 2026-11-26: trajectory_NT at a0 = 1 (fig_spectrum runs)

- Reduced copies of `reports/2026_thomson_paper/prelim/fig_spectrum/configs/10um_a0_1p0_N{1,2}.cfg` (lattice 2 λ,
  24 line points; `config/work/fig_spectrum_nt/`, runs `~/output_tests/fig_spectrum_nt/`) at NT 100, 200, 400: NT 100
  differs from NT 400 by ≤ 8e-6 (relative L2 of the dP_z/dω and |E₋| maps and the integrated spectrum), NT 200 by
  ≤ 4e-7; ratio ~20-25, i.e. close to 4th order (RK4), not the trapezoid's 2nd. NT 100 is converged at a0 = 1 for
  N ≤ 2 in `long_distance_direct_approx` (closes the a0 = 1, N ≤ 2 part of run-plan check C3). Script:
  `~/Dropbox/work/AI-outputs/Claude/2026-11-26/nt_convergence_a0_1.py`.

## 2026-11-26: fig_spectrum line runs (10 um and 800 nm twins, a0 = 0.1 and 1, N_c = 30, LG (0, 2))

- Cluster job 32515 (hpc-node13, 96 CPUs, commit 45a0e4f), 8 runs, ~1.6 h; copied to
  `~/output/paper_2026/prelim/fig_spectrum/`. Comparison script: `~/Dropbox/work/AI-outputs/Claude/2026-11-26/fig_spectrum_scaling.py`.
- a0 = 0.1: the scaled twins agree. Normalized integrated photon spectra differ by 9e-5 (N = 1) and 2e-4 (N = 2);
  radial flux profiles identical to 3 digits; edge flux 2e-5. Integrated peak +0.0035 (N = 1, FWHM 0.012) and +0.0055
  (N = 2) from N omega_1. Absolute photon numbers (same 1736 electrons) scale as (D_10um/D_800nm)^(2N) to 0.3-0.5%:
  12.02 and 144.8, against 12.06 and 145.5 (consistent with on-axis single-electron density ~ D^2 per harmonic order
  times a coherent solid angle ~ theta_*^2 ~ D^-4; to be checked).
- a0 = 1 (a0^2 N_c = 30): the emission fills the whole 16 theta_* line (flux per tenth of the radius roughly flat,
  rising at the edge for N = 2), so the integrated spectra are incomplete; normalized shapes differ between the twins by
  5% (N = 1) and 12% (N = 2). Estimate: the dressing phase across the sheet (~2 pi N sqrt(pi/2) N_c kappa a0^2/2 ~ 64 rad
  for N = 1) deflects light out to ~60 theta_*; at N_c = 8 it would be ~4x less.
- Correction: in those a0 = 1 runs the lattice replica sat at ~19.6 theta_*, just beyond the line, so part of the
  edge flux was probably its skirt. Probe runs (10 um, line to 80 theta_*, replica just beyond it; job 32528,
  `config/work/fig_spectrum_probe/`, `~/output_tests/fig_spectrum_probe/`, script `probe_extent.py` in the same
  AI-outputs folder): below 60 theta_*, a0 = 1 N_c = 8 and a0 = 0.5 N_c = 30 keep all but ~1e-3 of the flux within
  16 theta_* (N = 2 the widest: 0.17 and 0.36 in 8-16 theta_*). The probes' own edge pile-up (75-80 theta_*) is the
  replica: keep it beyond ~1.5x the line. Decided: a0 = 1 at N_c = 8 for the main text, a0 = 0.5 at N_c = 30 for the
  supplement; lines to 24 theta_*.

## 2026-11-26: second fig_spectrum batch (a0 = 1, N_c = 8; a0 = 0.5, N_c = 30)

- Job 32529 (hpc-node04, 128 CPUs, a622484), 8 runs, 2.8 h; copied to `~/output/paper_2026/prelim/fig_spectrum/`.
  All contained (edge flux 1e-6 to 1e-3), aliasing margins 1.57-1.64, no `scaled_parameters.py` warnings.
- Band (Eq. harmonic_band): 93-98% of the energy inside; 5-95% spans match the edges (a0 = 1, N = 1: 1.188-1.490
  against 1.181-1.500).
- 10 um vs 800 nm: normalized integrated spectra differ by 0.5% (a0 = 1, N = 1), 1.5% (N = 2), 1.7% and 4.7% (a0 = 0.5,
  N = 1, 2), against 1e-4 at a0 = 0.1; photon ratios (D_10/D_800)^(2N) to 0.5-3%. The lines reach 24 theta_*, where
  the D^2 theta^2 term of omega_N(theta) is ~3e-3 at 800 nm (`angular_detuning`), a fraction of a fringe: the likely
  cause (not yet separated from epsilon = 2/(D k_L w0) = 4e-3 at 800 nm).
- Fringes: integrated spectra show 3 (a0 = 1, N = 1; N_f 2.7) and 2 (a0 = 0.5, N = 1; N_f 2.5) peaks above 10%, but
  one smooth peak at N = 2 (N_f 5.4, 5.1): the N = 2 fringes tilt with theta and most N = 2 flux is at 4-8 theta_*,
  so the angular integral washes them out. Local spectra at theta = theta_* show 3 (N = 1) and 4 (N = 2) peaks.

## 2026-11-26: teorie.ro as a stand-in server

- The cluster's NetBird SSO `sso.acc.unibuc.ro` refuses TCP 443 (ping works; `vpn.acc.unibuc.ro` answers): server side.
- Key login to teorie.ro set up from the Dell G15 (SELinux label fix on the CephFS `~/.ssh`); details in
  `theory/cluster.md` §3. Its checkout was clean at dde5ad6.
- Cluster reachable from the Dell G15 without NetBird: `ssh hpc` (ProxyJump teorie.ro, user `madalinaboca`);
  the cluster checkout was clean at a622484 (one commit behind).

## 2026-11-26: twin agreement of the fig_spectrum runs, quantified

- Normalized integrated spectra, 800 nm vs 10 um (max |diff| of peak; centroid shift; width change):
  a0 = 0.1 N_c = 30: 9e-5 / 2.5e-4 (N = 1 / 2), shifts ~1e-6; a0 = 1 N_c = 8: 7.3e-3, -4.1e-4, -0.2% (N = 1),
  1.7e-2, -1.1e-3, -1.0% (N = 2); a0 = 0.5 N_c = 30: 3.0e-2 (N = 1), 5.9e-2, -2.7% width (N = 2).
  800 nm is always red-shifted and narrower. (Supersedes the 0.5-5% of the earlier entry, which was a looser metric.)
- The mismatch grows with the angular cut of the integral (a0 = 1, N = 2: 2.7e-3 to 3 theta_*, 7.3e-3 to 6, 1.7e-2 to
  12): consistent with the (D theta)^2 term of omega_N(theta), ~1/D^2 at fixed theta/theta_*, i.e. 4x larger at
  800 nm. D theta_* ~ epsilon, so the "D^2 theta^2 vs epsilon" question of the earlier entry may be one parameter
  (not checked). Scaling in theta/theta_* holds up to O((D theta)^2), not exactly.
- Fig. 2 caption: note that the twins differ by <= 0.7% / 1.7% in (b), (c) (user: caption only, no figure change).
- The 12 fig_spectrum runs were copied to the Dell G15 (`~/output/paper_2026/prelim/fig_spectrum/`, 1.8 GB).
- Scripts (run from anywhere, read `~/output/paper_2026/prelim/fig_spectrum/`):
  `reports/2026_thomson_paper/figures/checks/spectrum_{twin_diff,twin_cut,fringes,photon_ratio}.py`.

## 2026-11-26: fringes in Fig. 2 (b), (c): local vs integrated (a0 = 1, N_c = 8, LG (0, 2), 10 um)

- Fewer fringes than at N_c = 30 is expected: Eq. fringe_number gives N_f = 2.7 (N = 1), 5.4 (N = 2) at N_c = 8,
  against ~10 and ~20 at N_c = 30 (N_f proportional to N_c; same a0^2 N_c ~ 8 as a0 = 0.5, N_c = 30).
- Local spectra (prominence > 0.05) have the fringes at every angle. N = 1: 2-3 peaks, spacing ~0.13-0.14 in
  omega/omega_1 (theta = 3: 1.224, 1.426; 6: 1.316, 1.448; 8: 1.220, 1.366, 1.494). N = 2: 3-4 peaks, spacing
  ~0.13-0.18 (theta = 4: 2.418, 2.594, 2.832; 6: 2.394, 2.576, 2.728, 2.860; 8: 2.540, 2.688, 2.838; 10: 2.648,
  2.770, 2.890).
- Flux in theta (10%-50%-90% of the screen-integrated dP_z): N = 1 at 0.8-2.5-6.7 theta_*, N = 2 at 2.7-5.5-8.7.
- Integrated: N = 1 keeps the fringes partly (peaks 1.268, 1.392, second prominence 0.17, plus a shoulder ~1.5,
  i.e. ~3 bumps = N_f); N = 2 is one smooth peak at 2.540.
- Reading: the fringes move with theta. Over the flux-carrying range a fringe moves by ~0.1-0.15 at N = 2 (about one
  spacing), so the angular integral fills the minima; at N = 1 the flux sits at smaller theta and the shift is about
  half a spacing, so they survive. Why they move (not checked): different theta collect mainly from different sheet
  radii with a different peak dressing, plus the angular term of omega_N(theta).
- For IV.B: local spectra keep N_f fringes (Eq. fringe_number); the integrated spectrum keeps them only where the
  fringe shift across the flux-carrying angles is below the spacing. Possible supplement panel: local spectra at
  theta = 2, 6, 10 theta_* for N = 2 (not made).

## 2026-11-26: absolute photon-number ratio of the twins (10 um / 800 nm)

- Same N_e within each twin pair (polar lattice, weight 1; 1736 at a0 = 0.1, 3526 / 14314 at a0 = 0.5 N = 1 / 2,
  7088 / 28056 at a0 = 1 N = 1 / 2: the lattice spacing follows the aliasing condition). D from omega_1/omega_L = D^2/(1 + a0^2/2):
  D = 27.0 (10 um), 7.775 (800 nm), D_10/D_800 = 3.473.
- Normalization: `dN` of `fig_spectrum.load` is flux per unit *screen area*; photons per solid angle need x Z^2,
  and the twins' screens differ (Z = 43524 w0 vs 3608 w0). Total = integral over omega and solid angle (omega_1
  cancels); peak = max of dN/d(omega/omega_1).
- N_ph(10 um)/N_ph(800 nm) against (D_800/D_10)^(2N) = 0.08290 (N = 1), 0.006872 (N = 2) [total; deviation of
  total; deviation of peak]:
  a0 = 0.1 N_c = 30: 0.08318, +0.35%, +0.35% (N = 1); 0.006907, +0.52%, +0.53% (N = 2).
  a0 = 1 N_c = 8: 0.08331, +0.49%, +0.08% (N = 1); 0.006965, +1.4%, +0.08% (N = 2).
  a0 = 0.5 N_c = 30: 0.08400, +1.3%, -0.01% (N = 1); 0.007101, +3.3%, -0.54% (N = 2).
- So 800 nm gives 12.0x (N = 1) and 144x (N = 2) more photons at fixed N_e. The peaks follow D^(-2N) to <= 0.5%
  (0.1% at a0 = 1); the totals carry the 800 nm redshift/narrowing (entry above) and deviate by up to 3%.
- Only at equal N_e: with w0 = 10 lambda the 800 nm sheet is 12.5x smaller in radius, so at equal areal density it
  holds 12.5^2 fewer electrons (coherent yield ~ N_e^2). The D^(-2N) explanation in the paper's AI_NOTES is still
  "to check".


## 2026-11-26: manuscript III.B against spec 11; `linewidth` fix

- III.B used $k_{N,\rm ref}$ for $Z_*,\theta_*$ and $\omega/\omega_{N,\rm ref}$ for spectra; the code (spec 11) uses $k_{1,\rm ref}$
  for every N and $\omega/\omega_{1,\rm ref}$. Green corrections proposed in the TeX (see the paper's AI_NOTES), including
  the angular-detuning equation, which is the module's `angular_detuning` ($(\theta/\theta_*)^2/[(k_1/k_L)(k_Lw_0)^2]$).
- `scaled_parameters.py`: `linewidth` = $0.375/(\sqrt N N_c)$ (Eq. `pulse_linewidth`) instead of $1/(NN_c)$; recorded in
  `theory/implemented/11_scaled_parameters.md`. Checked: 0.0468 (N = 1) and 0.0331 (N = 2) at $N_c = 8$.

## 2026-11-26: Sec. IV.C field-map runs prepared (not run)

- `reports/2026_thomson_paper/prelim/fig_maps/` (README there): a0 = 1, N_c = 8, LG (0, 2), N = 1, 2, 10 um and 800 nm;
  configs = the fig_spectrum ones with a circular screen (Z/Z_* = 2.85, R = 16 theta_*, 1024 x 65), one `omega_list`
  frequency at the spectrum's largest maximum (`peak_frequencies.py`: 1.2683 / 1.2682, 2.5401 / 2.5385), lattice 1 and
  0.5 lambda (replica margin 1.55). Flux beyond 16 theta_* at the peak: 4e-6.
- Smoke test (shrunk copy, laptop): config parses, frequency mode `omega_list` (N logged), 1.9 us per electron, point
  and cycle; `scaled_parameters --write-log`, `plot_observables`, `plot_field_carrier_removed`, `lg_decomposition` all
  run on it. Estimate ~95 CPU h in all (~45 min on 128 CPUs).

## 2026-11-27: Sec. IV.C field-map runs done (job 32536)

- Job 32536 (hpc-node04, 128 CPUs, 522d106 clean), 54 min with post-processing; runs copied to the Dell G15
  (`~/output/paper_2026/prelim/fig_maps/`, 780 MB). Solver 2.97-3.14 us per electron, point and cycle (wall 280 s per
  N = 1 run, 1145 s per N = 2 run).
- Selection rule, from `plot_observables` (Lambda_zz/P_z against (N(m + s) - s)/omega_N, m = -2, s = -1):
  10 um: exact to 7 digits at N = 1 (L = -2) and N = 2 (L = -5); 800 nm: 2.8e-6 (N = 1), 2.3e-6 (N = 2).
  Sigma_zz/Lambda_zz = 1/2 (N = 1), 1/5 (N = 2). Flux/density ratios = c to 1e-7 (10 um), 5e-6 to 1e-5 (800 nm).
- Helicity: E_- holds the power; E_+ fraction 2.6e-9 / 6.7e-9 (10 um, N = 1 / 2), 3.9e-7 / 9.8e-7 (800 nm; ~100x larger,
  as epsilon^2 and the angular spread grow at smaller D). Azimuthal purity of E_-: l = -2 (N = 1), -5 (N = 2), other l
  below 1e-10 (N = 1), 1e-15 (N = 2); E_+ (tiny) at l = J - 1 = -4, -7 as required.
- Containment: 0.3-0.6% of the E_- power beyond 0.9 R (R = 16 theta_*).
- Photon ratio from the screen-integrated P_z (10 um / 800 nm): 0.08296 (N = 1), 0.006882 (N = 2), against
  (D_800/D_10)^(2N) = 0.08290, 0.006872: +0.07%, +0.14% (cf. the spectral peaks, entry of 2026-11-26).
- Twin maps (`figures/checks/maps_twin_compare.py`: E_- with each run's carrier removed, global phase fitted, same
  scaled grid): N = 1: 1 - overlap 8e-7 / 1.3e-5 / 3.4e-5 within 4 / 8 / 16 theta_*, relative L2 0.13% / 0.5% / 0.8%;
  N = 2 (frequencies 6e-4 apart): 1.4e-4 / 2.1e-4 / 3.3e-4, L2 1.7% / 2.1% / 2.6%. Grows with theta, as the spectra.
- Maps: E_- is a vortex on axis (charge -2, -5) inside many concentric rings with a strong spiral (radial) phase: the
  ponderomotive lens at a0 = 1. N = 1: bright first ring at ~0.8 theta_*, rings fading outwards; N = 2: ~10 rings out to
  ~6 theta_*.
- `lg_decomposition.py` with its defaults (p <= 3, automatic w0 scan, z0 = 0) fails here: E_- captured power 57% (N = 1,
  best-eps waist at the scan edge) and 0.7% (N = 2, overlap maximum at the scan edge), series waist NaN.
- Why (2026-11-27, Legion, scratch script on the azimuthal projection f_l(theta) of E_-, origin carrier removed): the
  radial phase is **not** a curvature (no z0 fixes it; quadratic fit leaves 1.9 / 3.6 rad rms). It is tent-shaped and
  piecewise **linear in theta** (N = 1: ~ +2 rad per theta_* out to the peak region, then falling; N = 2: ~ +5 rad per
  theta_* up to 6 theta_*, then -4), with steps at the near-nodes, and the rings are **equally spaced in theta**
  (N = 2: ~0.55 theta_*), not in theta^2. So the lens is strongly aberrated (not parabolic), consistent with the
  paper's IV.E d_N(r) picture; the evenly spaced rings suggest two interfering contributions (hypothesis, untested:
  e.g. rising and falling a^2). No single-w0 LG set with small p represents it. The 10 um and 800 nm profiles coincide in theta/theta_*. Runs copied to the Legion as well.

## 2026-11-27: 800 nm twins moved to gamma = 3.884 (all 800 nm runs redone)

- The twins ran at gamma = 3.952 (`average_pz 3.823 mc`, D = 7.775): undressed lambda_L/D^2 = 13.24 nm, not the 10 um
  13.71 nm (3.823 had been chosen to hit 13.5 nm with the a0 = 0.2 dressing). Decided: gamma = 3.884 (`3.753 mc`,
  D = 7.637), 13.72 nm at both in the zero-intensity limit. Everything above that compares twins (spectra, peak
  frequencies, maps, photon ratios (D_800/D_10)^(2N)) used the old gamma; the 800 nm results are to be replaced.
- Commit d510cf2 (fig_spectrum configs regenerated; only `average_pz` and the scaled screen distance change), brought
  to the cluster as a git bundle (not yet pushed to GitHub). Job 32562 (hpc-node14, 128 CPUs): the six 800 nm spectrum
  runs (a0 = 0.1 N = 1, 2; a0 = 1 N_c = 8; a0 = 0.5 N_c = 30); the superseded a0 = 1 N_c = 30 pair is not redone. Then:
  peak frequencies, fig_maps configs, the two 800 nm map runs.
- Done (job 32562, spectra, d510cf2; then fig_maps 800 nm, e64ad70; both clean, hpc-node14, 128 CPUs; runs copied to
  the Legion). New 800 nm peaks = old ones to 4 digits (1.2682, 2.5385).
- Photon ratio 10 um / 800 nm against (D_800/D_10)^(2N) = 0.07999, 0.006398 (`figures/checks/spectrum_photon_ratio.py`):
  a0 = 0.1: +0.36%, +0.54% (line-integrated); a0 = 1 N_c = 8: +0.09% at the peak (N = 1, 2), +0.5%, +1.4% over the
  band; a0 = 0.5 N_c = 30: -0.01%, -0.6% at the peak, +1.4%, +3.5% over the band. Maps (screen-integrated P_z per unit
  omega/omega_1 at the peak): +0.073%, +0.085%. All of order epsilon (4.2e-3 at 800 nm) or of the angular detuning.
- Normalized twin spectra (`spectrum_twin_diff.py`, max |difference|): a0 = 0.1: 1e-4, 2.6e-4; a0 = 1 N_c = 8: 0.76%,
  1.8% (were 0.7%, 1.7%); a0 = 0.5: 3.1%, 6.2%.
- Twin maps (`maps_twin_compare.py`, relative L2 within 4 / 8 / 16 theta_*): N = 1: 0.14% / 0.54% / 0.86%; N = 2:
  1.6% / 2.0% / 2.6% (unchanged from the old gamma). 800 nm AM per photon: spin -0.999994, orbital -2.000006 (N = 1);
  -0.999988, -5.000012 (N = 2); E_+ power fraction 4.2e-7, 1.1e-6.
- Fig. 2 regenerated from the new runs (labels now N_gamma); manuscript IV.B numbers updated.

## 2026-11-27: paper runs copied to the Dell G15 laptop

- `~/output/paper_2026/prelim/` (fig_spectrum: 16 ids, fig_maps: 4 ids + `10um_a0_0p1_LG02`) now on the Dell G15 for the
  next days' work. Checked against `hpc:~/output/paper_2026/prelim/`: same files and sizes (sizes only, no checksums),
  every run `STATUS: finished` with `radiation_field.dat`. Two run logs (800 nm `a0_1p0_Nc8_N1/N2`, 20261127 runs)
  lacked the later "Spectrum map" section: re-copied from the cluster. `fig_maps/10um_a0_0p1_LG02/` and
  `fig_maps_preview.png` exist only on the laptop copy, not on the cluster.

## 2026-11-27: Sec. IV.D/E runs prepared (not run)

- `reports/2026_thomson_paper/prelim/fig_lg/` (README there): LG (0, 2), (2, 2); a0 = 0.1, 0.25; 10 um, N_c = 30,
  cutoff 6, Z/Z_* = 2.81. Stage 1: 8 line spectra + 2 a0 = 0.1 maps (~250 CPU h). Smoke runs of shrunk LG (2, 2) copies
  on the laptop: configs parse, table radius 3.22 w0, frequencies as intended.
- Weak-field Fresnel estimate (u^N): 99.99% of the flux within 2.8-3.1 theta_* (LG (0, 2)), 3.7 / 4.8 theta_*
  (LG (2, 2), N = 1 / 2).
- The old `fig_maps/10um_a0_0p1_LG02` test has `laser_zeta_2_im -1`, the opposite helicity of Figs. 2-3.

## 2026-11-28: Sec. IV.D/E stage 1 done (job 32588)

- 8 lines + 2 a0 = 0.1 maps, hpc-node15, 128 CPUs, 2 h 20 min, commit 12eb590, no failures; copied to the Dell G15
  (`~/output/paper_2026/prelim/fig_lg/`, 167 files, sizes match the cluster).
- Peaks of the screen-integrated spectra (omega/omega_1, parabolic refinement): LG (0, 2): a0 = 0.1: 1.0034, 2.0055;
  a0 = 0.25: 1.0234, 2.0408. LG (2, 2): a0 = 0.1: 1.0035, 2.0042; a0 = 0.25: 1.0269, 2.0429. One peak each (no fringes).
  FWHM 0.012 / 0.0175 (a0 = 0.1, = Eq. pulse_linewidth), 0.015 / 0.025 (LG (0, 2)) and 0.014 / 0.026 (LG (2, 2)) at
  a0 = 0.25. So the a0 = 0.1 maps (at omega_N,ref) sit ~0.3 FWHM below the peak.
- Flux at the peak beyond 8 / 12 theta_*: a0 = 0.1: <= 3e-6 / -; LG (0, 2) a0 = 0.25: 1.5e-4 / 3e-5 (N = 1),
  5e-5 / 2e-5 (N = 2); LG (2, 2) a0 = 0.25: 3.8e-3 / 1.9e-4 (N = 1), 1.9e-2 / 1.5e-4 (N = 2). 50% radius of LG (2, 2)
  N = 2 grows from 2.3 (a0 = 0.1) to 3.8 theta_* (a0 = 0.25): the lens spreads it.

## 2026-11-29: Sec. IV.D/E stage 2 done (job 32594)

- 8 peak maps `*_a0_{0p1,0p25}_N{1,2}_map`, hpc-node04, 256 CPUs, 3 h 04 min (runs 2 h 54 min; LG (2, 2) a0 = 0.25
  N = 2 alone 1 h 15 min), commit 151dda1, no failures, all post-processing done. Copied to the Dell G15
  (`~/output/paper_2026/prelim/fig_lg/`, 3.2 GB in all; rsync checksum dry run: identical to the cluster).
  fresnel_phase_error <= 2.5e-4 rad. Analysis not yet done.

## 2026-11-30: Sec. IV.D/E analysis of the fig_lg maps

`reports/2026_thomson_paper/prelim/fig_lg/analyse_lg.py` (calls `lg_decomposition.decompose_run` directly; run folders
untouched): E_- on p = 0..8 at l = -2 (N = 1) / -5 (N = 2), (w0, z0) scan 25 x 61, z0 over +-1.5 Z_* (step 0.05 Z_*),
reported at the largest single-mode share. Table: `fig_lg/analysis/lg_table.{csv,md}` (10 peak rows, 4 omega_ref rows).
- Selection rule: Lambda_zz/P_z = (N(m+s)-s)/omega_N to <= 5e-6 relative in every map; opposite helicity <= 1e-9;
  l impurity <= 2.3e-6.
- a0 = 0.1 (a0^2 N_c = 0.3), peak: LG (0, 2): N = 1 LG_0^-2 0.994, w0_fit/w0 1.01, z0/Z_* 0.05 (series 0.07);
  N = 2 LG_0^-5 0.960, w0_fit/w0 0.69 (u^2: 1/sqrt2), z0 ~ 0. LG (2, 2): N = 1 LG_2^-2 0.990, 0.99, z0 0;
  N = 2 spread over p: p0 0.67, p2 0.05, p4 0.05, p5 0.07, w0_fit/w0 0.39 (sum p <= 8 only 0.89). These match the
  earlier w0 = 25 lambda, 200-cycle LG (2, 2) a0 = 0.1 numbers (0.991 / 1.00; 0.692 / 0.39).
- omega_ref vs peak at a0 = 0.1: shares within 0.03, w0_fit within 0.03 (LG content barely depends on the choice).
- a0 = 0.25 (a0^2 N_c = 1.9), the lens: LG (0, 2): N = 1 LG_0^-2 0.850, w0_fit/w0 0.92, z0/Z_* 0.40 (series 0.39);
  N = 2 no longer single-mode: best p = 2 at 0.59 (p1 0.15, p3 0.08, p4 0.08), w0_fit/w0 0.42, z0 0.15.
  LG (2, 2): N = 1 LG_2^-2 0.897, w0_fit/w0 0.99, z0 0.10; N = 2 best p = 2 at 0.48 (p1 0.11, p4 0.11), w0_fit/w0 0.24,
  z0 0.05, sum p <= 8 0.82. The LG (0, 2) N = 1 z0 scales roughly with a0^2 N_c (0.07 -> 0.40 for 0.3 -> 1.9).
- RMS width w_eff/(Z theta_*) (plot_observables), a0 = 0.1 -> 0.25: LG (0, 2) 1.82 -> 2.42 (N = 1), 1.87 -> 3.27 (N = 2);
  LG (2, 2) 2.81 -> 3.30, 3.15 -> 6.00.
- Not done: the d_N lens-fidelity test at D = 27 needs `lg_decomposition._source_model` for p_z != 0 and the D != 1
  dressing factor (runs_sec4_plan.md, "Code and post-processing"); not implemented.

## 2026-11-30: fig_lg ring-decimation check (before the 2Z / 4Z screen runs)

`fig_lg/decimate_rings.py`: copies of the 10 maps keeping every 2nd / 4th ring (`~/output_tests/fig_lg_decimation/`),
refitted with `analyse_lg.py --out-name decimation` (`fig_lg/analysis/decimation.{csv,md}`). Keeping every f-th ring has
the ring-to-ring wavefront-curvature phase of an f Z screen (k theta_max^2 Z / 2 N_R), but also an f times coarser r^2
step against the beam width, which a larger Z at fixed angular coverage does not change (the width in theta is already
within 6% of the far field at Z/Z_* = 2.81). Lambda_zz/P_z is copied from the run log, not re-tested.
- N = 2 maps (curvature step up to 2.8 rad at a0 = 0.1, 5.6 rad at a0 = 0.25 for f = 4): shares change <= 0.017,
  w0_fit <= 0.003 w0, z0 unchanged. So the curvature phase is not the limit: the 2Z / 4Z runs can keep N_R 512 / 1024.
- N = 1 maps are the sensitive ones (beam-width sampling): f = 2 changes <= 0.009 except LG (2, 2) a0 = 0.25 (0.897 ->
  0.854); f = 4: LG (0, 2) a0 = 0.25 0.85 -> 0.80, LG (2, 2) a0 = 0.1 0.99 -> 0.95, LG (2, 2) a0 = 0.25 0.90 -> 0.56.
  If the error goes as the step squared, the full-grid LG (2, 2) a0 = 0.25 N = 1 share (0.897) is uncertain by ~0.015.
- LG (2, 2) a0 = 0.25 N = 2: the best single mode is degenerate (p = 2 at w0 0.244 w0 and p = 3 at 0.206 w0, both 0.479):
  compare shares at a fixed (w0, z0), not the "best mode", in the Z test.
- Z-test configs generated (fig_lg `make_configs.py` stage 3): 8 peak maps at 2 Z and 4 Z (Z/Z_* 5.62, 11.24; R_max
  x2, x4; same rings and lattice), plus `10um_LG22_a0_0p25_N1_map_R2048`. `run_all.sh zscan2` / `zscan4`. Old configs
  unchanged (diff).
- Z test launched: job 32638 (hpc-node04, 256 CPUs, 12 h limit), tmux `zscan`, `run_all.sh zscan2` then `zscan4` in one job (two jobs would race on the shared build/), commit 5c98390, log `~/output/paper_2026/prelim/fig_lg/zscan_20261130_154006.log`.

## 2026-12-01: fig_lg Z test done (job 32638): LG content independent of the screen distance

- Job 32638 (hpc-node04, 256 CPUs, 6 h 52 min, commit 5c98390, no failures): 8 peak maps at 2 Z and 4 Z
  (Z/Z_* 5.62, 11.24) and `10um_LG22_a0_0p25_N1_map_R2048`. Copied to the Dell G15 (fig_lg 6.6 GB; rsync checksum dry
  run identical).
- `analyse_lg.py --fixed-from analysis/lg_table.csv` (new option): every run fitted at its stage-2 map's (w0, z0)
  (`analysis/zscan_fixed.{csv,md}`). Shares per p change by <= 1.4e-3 at 2 Z / 4 Z (LG (2, 2) a0 = 0.25 N = 1), <= 9e-4
  for LG (0, 2) a0 = 0.25 N = 1, <= 1e-4 for the other six (<= 1e-5 for every N = 2). Lambda_zz/P_z of each run (its own
  plot_observables) equals the selection rule to <= 5.3e-6; opposite helicity and l impurity unchanged. So the
  Z/Z_* = 2.81 coefficients, w0_fit and z0 stand.
- Ring check: LG (2, 2) a0 = 0.25 N = 1 with 2048 rings: share 0.8966 -> 0.8996 (max change per p 2.9e-3). The 1024-ring
  value is good to ~0.003, better than the decimation estimate (+-0.015): the decimation check is pessimistic.

## 2026-12-02: moving to the school laptop

- `~/output/paper_2026/` (fig_spectrum, fig_maps, fig_lg; 12 GB) copied to `~/Dropbox/tr/output/paper_2026/` for the
  other laptop (temporary; move it to `~/output/paper_2026/` there, the scripts expect that path). The cluster has the
  same runs except the laptop-only `fig_maps/10um_a0_0p1_LG02/` and `fig_maps_preview.png`. The ring-decimation copies
  (`~/output_tests/fig_lg_decimation/`, 263 MB) are not copied: `decimate_rings.py` regenerates them in a minute.

## 2026-12-02: spec 17 drafted (dressing factor for D ≠ 1)

- `theory/specs/17_dressing_factor_moving_beam.md` (DRAFT): extends the coherent-source prediction of
  `lg_decomposition.py` to the moving sheet (paper IV.E lens table). On axis the rate becomes
  ω/(ω_L D²)(1 + A) − N, so d_N is D-independent at fixed ω/ω_1,ref; options for the screen-angle term (twin
  differences) and the laser mode along the electron's path (Gouy/curvature, ~1e-3 of the frequency for LG (2, 2)).
  Tests: D = 1 regression, single-electron calibration at D = 27, fig_lg lens table, a0 = 1 twins.

## 2026-12-02: spec 17 implemented to the checkpoint (Legion)

- `lg_decomposition.py`: d_N for D ≠ 1 (on axis: k_ratio/D²), `--angular`, `--path`, `--prediction-only`, plus an
  `electron_angle` variant (each electron's own direction in the angular factor; not in the spec). Details and
  tables: `theory/implemented/17_dressing_factor_moving_beam.md`.
- Test A (at rest): old fidelities reproduced to every printed digit. Test B (`checks/dressing_moving/`, single
  electrons at D = 27): N = 1 d_N(r) to 1 − fidelity 5e-11 (a0 = 0.01) and 8e-6 (a0 = 0.25) with the path term,
  whose sign is confirmed; N = 2 off axis limited by the longitudinal-field term (~1/θ²).
- Test C (fig_lg, `analysis/lens_table.md`): with d_N + path + own direction, all 12 maps ≥ 0.9998 (N = 1 with d_N
  alone ≥ 0.9968; N = 2 needed the own-direction factor: LG (2, 2) a0 = 0.1 0.92 → 0.9999).
- Committed as 65b40ed. Open: test D (a0 = 1, 800 nm twins, angular term); whether electron_angle becomes the default.
- Later the same day: own-direction angular factor made the default (user's decision); `_centred` variants keep the
  old factor. Test A rerun: centred = old numbers; default at rest E_- N = 2 0.9986 → 0.9993 (a0 = 0.1). Lens table
  regenerated (d_N + path: all 12 maps ≥ 0.9998).
- Test D (`reports/2026_thomson_paper/figures/checks/maps_lens_twin.py`, a0 = 1 fig_maps, both twins): d_N explains
  99.0% (N = 1) and 99.5% (N = 2) of the strong-lens maps (bare 25%, 0.2%); the N = 2 twin difference is the
  imaging-frequency difference through d_N. Found and fixed: `--angular` referenced the θ-dependent free-flight
  phase to the start of the ξ grid instead of the collision (spurious phase per screen angle at D ≠ 1); lens table
  regenerated (angular columns change ≤ 2e-4).

## 2026-12-02: IV.D figure script

- `reports/2026_thomson_paper/figures/fig_lg_content.py`: Fig. `fig:lg_content` (three N = 2 cases, (w0, z0)
  share map + a_p in the complex plane with the spec 17 model overlaid). Model coefficients match to
  |Δa_p| ≤ 4.6e-3 (LG (0, 2) a0 = 0.1: 1.5e-3; LG (2, 2) a0 = 0.1: 4.6e-3; LG (0, 2) a0 = 0.25: 3.2e-3).

## 2026-12-02: IV.E lens curve from the d_N model (`prelim/fig_lg/lens_curve.py`)

- N = 1 LG content of the model field (spec 17, d_N + path) vs a0^2 N_c = 0.05–8, LG (0, 2) and (2, 2), N_c = 30
  and 8, at the model's spectral peak, radial LG scan (p <= 8). Table `analysis/lens_curve.{csv,md}`, preview
  `analysis/lens_curve_preview.png`. No solver runs.
- Validation on the 4 simulated N = 1 points: peak frequency to 1e-4, z0/Z_* to <= 0.025 (sim grid 0.05), w to
  <= 0.02 w0, share to <= 0.006.
- LG (0, 2): z0/Z_* grows ~linearly (0.1 at a0^2 N_c = 0.4, 0.25 at 1, 0.5 at 2.9), then drops when the best mode
  switches p = 0 -> 1 -> 2 -> 3 (a0^2 N_c >= 4); the maximum ~0.5–0.55 is the thin-lens z_R/2. Share falls 0.99 ->
  0.85 (1.9) -> 0.70 (2.9) -> 0.44 (8). LG (2, 2): z0 <= 0.25, share falls more slowly to 0.53. N_c = 30 and 8 agree
  at fixed a0^2 N_c to <= 0.05 in z0 and ~0.01 in share: the lens scales with a0^2 N_c.

## 2026-12-03: AGENTS.md / README.md refresh

- AGENTS.md: `checks/dressing_moving` added to the checks list; `lg_decomposition.py --prediction-only [--angular]
  [--path]` (spec 17, reference §4.7) in the plotting commands; the paper figure scripts named.
- README.md: `plot_spectrum_map.py`, the helicity form of `plot_field.py`, the `<plus|minus>`/`--local-basis` options
  of `plot_field_carrier_removed.py`, and the line-spectrum reference config added.

## 2026-12-03: paper runs archived in Dropbox

- The paper runs (12 GB) now live only in `~/Dropbox/work/output/paper_2026/` (moved from the transfer copy
  `~/Dropbox/tr/output/`), kept until the paper is accepted; `~/output` stays outside Dropbox for other codes.
- `output/paper_2026` → `Dropbox/work/output/paper_2026` in every `reports/2026_thomson_paper/` script, `run_all.sh`,
  `make_configs.py`, README and config (73 files); re-running the three `make_configs.py` reproduces the configs
  exactly. Specs and older log entries keep the old path as history.
- Before the move, `~/output/paper_2026` (Legion) was checked file by file against the Dropbox copy: identical except
  two `fig_spectrum` 800 nm `run_log.txt`, where Dropbox has the later "Spectrum map" section.

## 2026-12-10: LG (0, 0) model check for paper IV.D (`prelim/fig_lg/lens_cases.py`, no solver runs)

- d_N + path model, N = 1, 2, N_c = 30: LG (0, 0) at a0 = 0.1 is a clean lens: one mode (p = 0, share 0.974 / 0.953),
  z0/Z_* = 0.43 / 0.33, w = 0.84 / 0.40 w0; peaks predicted at omega/omega_1 = 1.002 / 1.999. At 0.15 the N = 1 share is
  0.88, at 0.25 0.61. Undressed source fidelity 0.89 / 0.47 at a0 = 0.1. Table `analysis/lens_cases.md`.
- Check on LG (0, 2), both a0 and N: shares within 6e-3 of the simulated maps, z0 within 0.025, w within 0.03 w0.
- Configs for LG (0, 0), a0 = 0.1 generated (`make_configs.py`: `laser_lg_l` now per mode); `run_all.sh lg00` runs the two
  lines and the two maps at the model's peaks (1.0019, 1.9988), ~25 CPU h. Not launched. Z2/Z4 configs exist, not in `lg00`.

## 2026-12-10: n90, the number of LG modes holding 90% of the power (`prelim/fig_lg/lg_modes.py`)

- Radial reduction of the 8 peak maps, finer (w, z0) grid than lg_table, p <= 40 in the p <= 8 basis; a scan with p <= 20
  gives the same basis. n90 (N = 1 / 2): LG (0, 2) a0 = 0.1: 1 / 1, 0.25: 3 / 4; LG (2, 2) 0.1: 1 / 7, 0.25: 2 / 15.
- Unreliable: LG (2, 2) a0 = 0.25 N = 2 (the modes needed are clipped, screen norm down to 0.75; p = 3 at 0.487 now just
  above p = 2); N = 1 of the same (90% passed only by p = 17). Table `analysis/lg_modes.md`. Not committed.

## 2026-12-10: LG (0, 0) a0 = 0.1 runs (job 33438, commit 903454f)

- Peaks on the lines: 1.002 (N = 1), 1.9985 (N = 2); the maps were at the model's 1.0019, 1.9988 (differences <= 3e-4, line
  widths 0.0125, 0.0205): no rerun needed for the frequency.
- N = 1 map agrees with the model to 1 - F = 1.3e-4. **N = 2 map contaminated by the 1 lambda lattice:** 1.7% of the power
  is a spurious field at 5-8 theta_* that grows outwards (model: 1e-6 there), with l = -1 +- 6 components (6.3e-4; the
  polar lattice's 6-electron first ring). LG (0, 2) has ~1e-4 of it: LG (0, 0) is bright at the lattice centre. Inside
  4 theta_* the map and the model agree to 5e-4 of the total power. Rerun N = 2 with d = 0.5 lambda.
- N = 1: the equal-area screen's r = 0 point carries ~11% of the flux (l = 0 is bright on axis), so the LG norms are off
  by up to ~1%; more rings (2048) would cure it.
- Confirmed: cutting the N = 2 map at 4.5 theta_* gives share 0.954 (model 0.953), same z0, w, n90. Maps rerun with
  0.5 lambda and 2048 rings (`run_all.sh lg00maps`); they replace the 1 lambda runs (same ids, later timestamp).

## 2026-12-11: LG (0, 0) a0 = 0.1 maps rerun (job 33439, 0.5 lambda, 2048 rings)

- The lattice artefact is gone: l = -1 +- 6 at 7e-9 (was 3e-4); power beyond 5 theta_* in N = 2 1.6% -> 2e-4. N = 1 / 2: share
  0.974 / 0.953 (model 0.974 / 0.953), w 0.84 / 0.40 w0, z0 0.425 / 0.325 Z_*, n90 = 1 / 1.
- Fidelity: bare 0.892 / 0.469, d_N 0.99996 / 0.9992, d_N + path 0.99998 / 0.9994. The N = 2 remainder (5.7e-4, l = -1, mostly
  3-6 theta_*) is above the other cases' <= 2e-4; cause not investigated. `lg_modes.py` now merges into its table.
- Paper: `figures/fig_lg_content.py` now makes the four-panel Fig. 4 (one PDF, joined panels, radial scan);
  `figures/table_lg_content.py` writes `tab_lg_content.tex` (IV.D, from `lg_modes.csv`) and `tab_lg_fidelity.tex` (IV.E).

## 2026-12-11: models at a0 = 1 (paper Table II): the Fig. 3 maps have a lattice replica at the screen edge; stage 5 configs

- Fig. 3 maps (LG (0, 2), a0 = 1, N_c = 8) against the models: 1 - F_2 / 1 - F_3 = 9.3e-3 / 9.2e-3 (N = 1), 5.5e-3 / 4.6e-3
  (N = 2) (`prelim/fig_lg/lens_a0_1.py`). **Mostly numerical:** the residual by angle (as `checks/lg_map_residual.py`) is
  8.8e-3 of the power beyond 12 theta_* (N = 1), 2.9e-3 beyond 13 (N = 2), where the model has 5e-4 or less; inside
  10 theta_* it is 1.3e-4 (N = 1) and 1.7e-3 (N = 2).
- Cause: the grating replica of the polar lattice, centred at pi w0/(omega d) = 24.8 / 24.7 theta_*, is as wide as the
  beam (~12 theta_*), so its inner edge enters the 16 theta_* screen. The old rule (centre beyond 1.5 theta_max) ignores the
  width. Rule for stage 5: pi w0/(omega d) >= theta_max + theta_beam (checked in `make_configs.py`). To be confirmed by the
  LG (0, 2) reruns. The a0 <= 0.25 maps (narrower beams) are not affected by this estimate.
- Stage 5 configs (`A0_1_MAPS`, `run_all.sh a0_1`; 8 maps, ~600 CPU h): LG (0, 2) N = 1, 2 on a finer lattice; LG (0, 0)
  N = 1 at 0.861, 1.053, 1.413 omega_1 (no single peak: ~8 fringes of nearly equal height) and N = 2; LG (2, 2) N = 1, 2.
  Smoke-tested (shrunken copies, all finish). Launched: job 33476 (01c75a9).

## 2026-12-11: a0 = 1 maps done (job 33476): models at a0 = 1, replica confirmed and removed

- All 8 maps finished (3 h 10 min on hpc-node08), copied to `~/Dropbox/work/output/paper_2026/prelim/fig_lg/`. 1 - F_2 / 1 - F_3:
  LG (0, 2) N = 1 2.2e-4 / 1.3e-4, N = 2 2.6e-3 / 1.8e-3; LG (2, 2) 1.8e-3 / 5.0e-4, 8.0e-3 / 3.1e-3; LG (0, 0) N = 1 at 0.861, 1.053,
  1.413: 4.2e-4 / 3.4e-4, 1.7e-3 / 1.4e-3, 4.2e-3 / 3.8e-3, N = 2 4.7e-3 / 4.1e-3. (`figures/checks/lg_a0_1_models.py`)
- The replica explanation holds: on the finer lattice the LG (0, 2) residual beyond 12 theta_* falls from 8.9e-3 to 1.7e-6 (N = 1)
  and from 2.9e-3 to 4e-6 (N = 2).
- Paper: Table II and Fig. 3 use these runs. `fig_maps.py --twin` and `--table` still use the old `fig_maps` runs, on the
  800 nm runs' lattice.
