"""
Laguerre-Gauss decomposition of one run's emitted field on its own detector screen (Stage 2 of
theory/work/lg_mode_decomposition_plan.md; spec theory/specs/07_lg_screen_decomposition.md; implementation notes and
conventions theory/implemented/07_lg_screen_decomposition.md; parameters, defaults and outputs
theory/reference/lg_decomposition_reference.md).

For every frequency, each selected field component E (default: both lab-frame helicity components
E_+ = (Ex - i Ey)/sqrt(2), E_- = (Ex + i Ey)/sqrt(2)) is fitted, for each trial waist w0, by weighted complex
least squares

    min_c  sum_i A_i |E_i - sum_{p,l} c_{p,l} u_{p,l}(r_i, phi_i, s; w0)|^2

with the unit-norm LG modes u_{p,l} (waist at the origin, s = the screen distance along its normal) and the
screen's trapezoidal area weights A_i. Reported per (frequency, component, w0): the complex coefficients,
eps = sqrt(sum A|E - E_rec|^2 / sum A|E|^2), captured = sum|c|^2 / sum A|E|^2 (= 1 - eps^2 when the modes are
orthonormal on the screen) and the condition number of the weighted design matrix.

Also reported: the projections a_{p,l} = sum_i A_i u_{p,l}^* E_i. The modes are orthonormal on the infinite plane, so
when E vanishes outside the screen these are its exact expansion coefficients however much of each mode the screen
clips, and |a|^2/sum A|E|^2 is that mode's share of the field's power (least-squares c = G^-1 a differs from a when
the screen's Gram matrix G != 1). The reported (w0, z0) is where one mode's |a|^2/sum A|E|^2 (the mode overlap) is
largest; the power near the screen edge is printed as the containment check this relies on.

The azimuthal index is fixed from angular-momentum conservation about lab +z: J = N(m + sigma) with m, sigma the
laser's l and spin about lab +z (both times sign(n_laser,z)), and the helicity-s component (s = +-1 about lab +z)
carries l = J - s. Everything (grid azimuth, field components, l) is in the lab frame, so a screen facing -Oz needs
no special case beyond mapping its local grid to lab coordinates.

For an LG laser and electrons at rest or a head-on moving sheet (spec 17), each helicity component is also compared
with a parameter-free coherent-source prediction (coherent_source_prediction: the laser mode to the N-th power, with
and without the ponderomotive dressing factor d_N(r), Fresnel-propagated, times the single-electron angular factor
theta^|dl|), reported as a fidelity (--prediction-only skips the LG fits; --angular, --path add the spec 17
variants). Harmonics N >= 2 of a structured laser are
not single LG modes, so this, not the dominant-mode w0, is their test.

    python3 py_scripts/radiation/lg_decomposition.py [--incident] [--harmonic N] [--component plus minus Ex Ey]
        [--l L] [--p-min P] [--p-max P] [--w0 V1,V2,... [--w0-unit U]] [--n-w0 K] [run_folder]
    python3 py_scripts/radiation/lg_decomposition.py --self-test

--incident fits incident_field.dat (the laser's own mode in its own frame, on the plane s = the detector distance
downstream of the waist, incident_config.cfg; s = 0, the waist, for runs before 2026-10-27): a pure LG_p^l laser
must come out as the single coefficient (p, l = laser_lg_l) in E_sigma with eps ~ 0, and its series waist must be
the laser's w0 at z0 = 0.
"""
import argparse
import math
import os
import sys

import numpy as np
import pandas as pd
import scipy.special
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from utils.run_output_utils import find_latest_output_file, field_config_path, is_incident_screen_config
from plot_field import read_config_value, read_length, get_screen_coordinates, DETECTOR_AXES_UNIT
from faraday_frame_utils import BOHR_RADIUS_M, C_LIGHT, convert_unit_to_number, get_detector_local_rotation
from field_components import helicity_components  # moved there (spec 13); still importable from here
from utils.scaled_parameters import scaled_parameters
from plot_observables import (
    _get_E_total,
    _read_fundamental_frequency_au,
    _read_laser_direction,
    _read_laser_spin,
    _write_run_log_section,
    get_screen_area_weights_au,
    harmonic_index,
    read_harmonic_indices,
)

MODULE_NAME = os.path.basename(os.path.dirname(os.path.abspath(__file__)))

_RUN_LOG_HEADER = "LG decomposition (lg_decomposition.py)"
_COMPONENTS = ('plus', 'minus', 'Ex', 'Ey')
# Default trial-waist scan: _N_W0_DEFAULT points log-spaced over [1/_W0_SCAN_FACTOR, _W0_SCAN_FACTOR] x the
# second-moment estimate (_estimate_w0).
_W0_SCAN_FACTOR = 2.0
_N_W0_DEFAULT = 41
# Optional waist-position scan (--scan-z0): _N_Z0_DEFAULT points over +-_Z0_SCAN_ZR Rayleigh ranges of the w0
# scan's central waist.
_N_Z0_DEFAULT = 41
_Z0_SCAN_ZR = 3.0
# Weighted design matrix condition number above which the coefficients are flagged as not interpretable.
_COND_WARN = 1e8
# Components with a smaller share of the transverse power (E_+ vs E_-) get no coefficient figure: their fit is noise.
_MIN_HELICITY_FRACTION_PLOT = 1e-4
# Tolerance for treating the laser spin as exactly 0 or +-1 (otherwise J is not an integer).
_SPIN_TOL = 1e-9
_TRANSVERSE_TOL = 1e-9
# Grid step relative to the beam width w(s) at the reported w0 above which the fit is flagged as under-resolved:
# circular grids compare the r^2 step with w^2 (the trapezoid's error is ~(2h/w^2)^2/12), rectangular ones the
# larger of dx, dy with w.
_MAX_STEP_OVER_WIDTH = {'circular': 0.25, 'rectangular': 0.5}
# Containment check for the projections: share of sum A|E|^2 beyond _EDGE_BAND x the screen's inscribed radius,
# flagged above _MAX_EDGE_FRACTION (the projections then miss the field outside the screen). The ~1% incoherent
# speckle covers the whole screen and alone puts ~2e-3 of the power in the outer band (19% of a disk's area).
_EDGE_BAND = 0.9
_MAX_EDGE_FRACTION = 1e-2
# Below this |t| (= |c_1/c_0|/sqrt(1+|l|)) the summary doesn't compare t with c_2/c_1: both are residual-sized.
_MIN_T_FOR_CHECK = 0.05
# Coherent-source prediction: source radius cap (laser waists) without a beam radius, radial grid (at least
# _SOURCE_MIN_POINTS, else _SOURCE_POINTS_PER_CYCLE per cycle of the Bessel/Fresnel phase), screen radii per
# Bessel chunk, and the prediction's power fraction whose radius bounds the "outside" share.
_SOURCE_RMAX_W0 = 8.0
_SOURCE_MIN_POINTS = 4000
_SOURCE_POINTS_PER_CYCLE = 40
_FRESNEL_CHUNK = 256
_PREDICTION_CONTAINED = 0.999
# Ponderomotive dressing factor (dressing_factor): laser-phase points across the pulse, source radii per chunk.
_DRESSING_XI_POINTS = 4000
_DRESSING_CHUNK = 512
# Screen angles (linear in theta^2 up to the screen edge) for the angular dressing option (spec 17 §2.3).
_ANGULAR_THETA_POINTS = 17


# --------------------------------------------------------------------------------------------------------------
# LG basis
# --------------------------------------------------------------------------------------------------------------

def generalized_laguerre(p, alpha, x):
    """L_p^alpha(x) by the three-term recurrence (exact for integer p >= 0)."""
    L_prev = np.ones_like(x)
    if p == 0:
        return L_prev
    L = 1.0 + alpha - x
    for k in range(1, p):
        L_prev, L = L, ((2 * k + 1 + alpha - x) * L - (k + alpha) * L_prev) / (k + 1)
    return L


def lg_mode(p, l, r, phi, s, w0, k):
    """
    Unit-norm LG mode (theory/specs/07_lg_screen_decomposition.md), exp(-i omega t) convention, waist at s = 0:

        u = sqrt(2 p!/(pi (p+|l|)!)) / w (sqrt2 r/w)^|l| L_p^|l|(2r^2/w^2) e^{-r^2/w^2}
            e^{i l phi} e^{i k r^2/(2 R_c)} e^{-i (2p+|l|+1) psi}

    so that int |u|^2 dA = 1 on the infinite plane at any s. The carrier e^{iks} is left out: it is the same at
    every screen point (s is the screen distance), so it only shifts the phase of every coefficient by k s.
    """
    a = abs(l)
    z_R = 0.5 * k * w0 ** 2
    w = w0 * math.sqrt(1.0 + (s / z_R) ** 2)
    inv_Rc = s / (s ** 2 + z_R ** 2)
    gouy = math.atan2(s, z_R)
    norm = math.exp(0.5 * (math.log(2.0) + math.lgamma(p + 1) - math.log(math.pi) - math.lgamma(p + a + 1)))
    rho_sq = (r / w) ** 2
    amplitude = (norm / w) * (2.0 * rho_sq) ** (0.5 * a) * generalized_laguerre(p, a, 2.0 * rho_sq) * np.exp(-rho_sq)
    phase = l * phi + 0.5 * k * r ** 2 * inv_Rc - (2 * p + a + 1) * gouy
    return amplitude * np.exp(1j * phase)


def build_basis(modes, r, phi, s, w0, k):
    """Design matrix B (n_points, n_modes): one lg_mode column per (p, l) in `modes`."""
    return np.stack([lg_mode(p, l, r, phi, s, w0, k) for p, l in modes], axis=1)


def fit_modes(target, basis, weights):
    """
    Weighted complex least squares (sqrt(A_i)-scaled rows, numpy's SVD-based lstsq; the Gram matrix is never
    formed). Returns a dict with the coefficients, eps, captured, cond, rank and a status string, and the
    projections `proj` (a = sum A u^* E), `proj_captured` = sum|a|^2/sum A|E|^2 and `overlap` = max|a|^2/sum A|E|^2.
    """
    norm_sq = np.sum(weights * np.abs(target) ** 2)
    result = {'coeffs': np.full(basis.shape[1], np.nan + 0j), 'eps': np.nan, 'captured': np.nan,
              'cond': np.nan, 'rank': 0, 'status': 'ok', 'proj': np.full(basis.shape[1], np.nan + 0j),
              'proj_captured': np.nan, 'overlap': np.nan}
    if not (np.isfinite(norm_sq) and norm_sq > 0.0):
        result['status'] = 'zero-norm component: eps undefined'
        return result

    sqrt_w = np.sqrt(weights)
    coeffs, _, rank, singular_values = np.linalg.lstsq(sqrt_w[:, None] * basis, sqrt_w * target, rcond=None)
    residual = target - basis @ coeffs
    proj = basis.conj().T @ (weights * target)
    proj_sq = np.abs(proj) ** 2 / norm_sq
    result.update(coeffs=coeffs, rank=int(rank), proj=proj, proj_captured=float(proj_sq.sum()),
                  overlap=float(proj_sq.max()),
                  eps=math.sqrt(np.sum(weights * np.abs(residual) ** 2) / norm_sq),
                  captured=float(np.sum(np.abs(coeffs) ** 2) / norm_sq),
                  cond=float(singular_values[0] / singular_values[-1]) if singular_values[-1] > 0 else np.inf)
    if rank < basis.shape[1]:
        result['status'] = f'rank deficient ({rank}/{basis.shape[1]})'
    elif result['cond'] > _COND_WARN:
        result['status'] = f'ill-conditioned (cond > {_COND_WARN:.0e})'
    return result


def series_waist(coeffs, modes, w_b, k):
    """
    Waist and waist position implied by the first coefficient ratio, assuming the target is one LG_0^l beam with
    its own complex beam parameter (theory/implemented/07_lg_screen_decomposition.md, "Series waist"). On the basis waist
    plane (s = 0) such a beam is r^|l| e^{-alpha r^2} e^{il phi}; the Laguerre generating function gives
    c_{p+1}/c_p = t sqrt((p+1+|l|)/(p+1)) with t = (alpha w_b^2 - 1)/(alpha w_b^2 + 1). Inverting t from c_1/c_0,
    q = -i z_Rb (1 - t)/(1 + t) (z_Rb = k w_b^2/2) is the beam parameter at s = 0, so the waist sits at
    z0 = -Re q along the propagation direction and w0 = sqrt(2 (-Im q)/k).

    Returns None unless `modes` has a single l and contains p = 0 and 1; otherwise a dict with t (from c_1/c_0),
    t2 (the same quantity from c_2/c_1, NaN without p = 2: equal to t for a pure LG_0^l beam), w0 and z0.
    """
    if len({l for _, l in modes}) != 1:
        return None
    a = abs(modes[0][1])
    c = {p: coeff for (p, _), coeff in zip(modes, coeffs)}
    if 0 not in c or 1 not in c or not (abs(c[0]) > 0.0 and np.isfinite(c[0])):
        return None
    t = c[1] / c[0] / math.sqrt(1 + a)
    t2 = c[2] / c[1] / math.sqrt((2 + a) / 2.0) if 2 in c and abs(c[1]) > 0.0 else np.nan
    u = (1.0 - t) / (1.0 + t)
    if not u.real > 0.0:                 # |t| >= 1: not a convergent single-beam series
        return {'t': t, 't2': t2, 'w0': np.nan, 'z0': np.nan}
    z_Rb = 0.5 * k * w_b ** 2
    return {'t': t, 't2': t2, 'w0': w_b * math.sqrt(u.real), 'z0': -z_Rb * u.imag}


# --------------------------------------------------------------------------------------------------------------
# Coherent-source prediction (electrons at rest at the waist)
# --------------------------------------------------------------------------------------------------------------

def fresnel_propagate_radial(source, rr, L, rho, s, k):
    """
    Fresnel field at distance s of the source S(r) e^{iL phi} on the plane s = 0, sampled on the radial grid `rr`
    (trapezoid), on the radii `rho`:

        E(rho) = (k/(i s)) (-i)^L e^{ik rho^2/(2s)} int S(r) e^{ik r^2/(2s)} J_L(k rho r/s) r dr,

    times e^{iL phi}, with the carrier e^{iks} left out as in lg_mode (the self-test checks the two agree).
    `source` is (len(rr),) or (len(rr), n) for n sources at once (one Bessel matrix); E has shape (len(rho),) or
    (len(rho), n).
    """
    w_r = np.full(len(rr), rr[1] - rr[0]); w_r[[0, -1]] *= 0.5
    factor = np.exp(0.5j * k * rr ** 2 / s) * rr * w_r
    integrand = source * (factor if np.ndim(source) == 1 else factor[:, None])
    E = np.empty((len(rho),) + np.shape(source)[1:], dtype=complex)
    for start in range(0, len(rho), _FRESNEL_CHUNK):        # bounded memory: chunk x len(rr) Bessel values
        chunk = rho[start:start + _FRESNEL_CHUNK]
        E[start:start + _FRESNEL_CHUNK] = scipy.special.jv(L, np.outer(chunk, k * rr / s)) @ integrand
    outer = (k / (1j * s)) * (-1j) ** L * np.exp(0.5j * k * rho ** 2 / s)
    return outer * E if E.ndim == 1 else outer[:, None] * E


def laser_intensity_profile(r, p, l, w0):
    """
    |f(r)|^2 at the waist, f = the LG laser's transverse amplitude relative to a plane wave of the same a0, with the
    C++'s own normalization (LaguerreGaussLaser::complex_amplitude): f = Npn (2r^2/w0^2)^{|l|/2}
    1F1(-p, |l|+1, 2r^2/w0^2) e^{-r^2/w0^2}, Npn = sqrt2 sqrt((p+|l|)!/p!)/|l|!. f(0) = sqrt2 for p = l = 0
    (theory/work/future_dev/pulse_envelope_and_lg_normalization.md, section 2).
    """
    a = abs(l)
    npn = math.sqrt(2.0) * math.sqrt(math.factorial(p + a) / math.factorial(p)) / math.factorial(a)
    u = 2.0 * (r / w0) ** 2
    return (npn * u ** (0.5 * a) * scipy.special.hyp1f1(-p, a + 1, u) * np.exp(-0.5 * u)) ** 2


def laser_mode_ratio(r, z_L, p, l, w0, k_L):
    """
    f(r, z_L)/f(r, 0) of the C++ LG mode (LaguerreGaussLaser::complex_amplitude, the manuscript's Eq. lg_mode) without
    its azimuthal factor, z_L along the laser's own propagation from the focus. exp(-i omega t) convention as lg_mode:
    + curvature k r^2/(2 R_c), - Gouy (2p+|l|+1) psi. Written as a ratio so that the |l| power of r cancels exactly on
    axis; at a radial node of f(r, 0) the Laguerre ratio is set to 1 (the source u^N vanishes there anyway).
    `r` broadcasts against `z_L`.
    """
    a = abs(l)
    z_R = 0.5 * k_L * w0 ** 2
    w_sq = w0 ** 2 * (1.0 + (z_L / z_R) ** 2)
    ratio = (w0 ** 2 / w_sq) ** (0.5 * (a + 1)) * np.exp(-r ** 2 / w_sq + r ** 2 / w0 ** 2)
    if p > 0:
        L0 = generalized_laguerre(p, a, 2.0 * r ** 2 / w0 ** 2)
        L0 = np.where(np.abs(L0) < 1e-12, np.nan, L0)
        laguerre = generalized_laguerre(p, a, 2.0 * r ** 2 / w_sq) / L0
        ratio = ratio * np.where(np.isnan(laguerre), 1.0, laguerre)
    phase = 0.5 * k_L * r ** 2 * z_L / (z_L ** 2 + z_R ** 2) - (2 * p + a + 1) * np.arctan2(z_L, z_R)
    return ratio * np.exp(1j * phase)


def dressing_factor(rr, N, k_ratio, A_r, envelope, theta=None, D=1.0, path=None):
    """
    Ponderomotive dressing factor d_N(r) (theory/work/future_dev/ponderomotive_lens.md; spec 17 for D != 1), head-on
    geometry, weak field, cycle-averaged <a^2>:

        d_N(r) = int dxi g^N exp{i Phi_N} / int dxi g^N,
        Phi_N(xi) = int^xi { k_ratio [(1 - cos theta)/2 + (1 + cos theta)(1 + A(r) g^2)/(2 D^2)] - N } dxi',

    xi the laser phase at the electron, g(xi) the envelope amplitude, A(r) = <a^2> at the envelope's peak,
    k_ratio = omega/omega_L the evaluated frequency and D the Doppler factor (light-front momentum conserved:
    dt_-/dxi = (1 + A)/(omega_L D^2), dt_+/dxi = 1/omega_L). The phase-locked N-th harmonic is delayed by an amount
    that follows A(r): a radial phase (the dent) and, away from resonance, an amplitude loss. On axis this is the
    D = 1 factor at k_ratio/D^2, so at fixed omega/omega_1,ref it does not depend on D. O(A) corrections to the
    amplitude are left out. d_N -> 1 as A -> 0 at k_ratio = N D^2 (theta = 0).

    theta None and path None: on axis, shape (len(rr),); bit-identical to the pre-spec-17 factor at D = 1 (its phase
    origin is xi[0], a global constant). With theta, the A-independent (free-flight) part of Phi is referenced to the
    collision, xi = 0, the envelope peak: that needs laser_delay = 0 for moving electrons (_source_model 'path_ok').
    Otherwise shape (len(rr), len(theta)) (theta None -> [0]). path: None or a dict with 'k_L' and 'mode_ratio'
    (callable (r, z_L) -> f(r, z_L)/f(r, 0)): the laser mode along the electron's path through the focus (spec 17
    §2.4), dz/dxi = [1 - (1 + A)/D^2]/(2 k_L), z = 0 at the envelope peak xi = 0; the integrand then carries
    [f(r, z_L)/f(r, 0)]^N with z_L = -z, and A follows |f(r, z_L)|^2 (one predictor-corrector pass for z).
    """
    xi, g = envelope
    w_xi = np.full(len(xi), xi[1] - xi[0]); w_xi[[0, -1]] *= 0.5
    g_N = g ** N

    def cumulative(rate):
        return np.concatenate([np.zeros((len(rate), 1)),
                               np.cumsum(0.5 * (rate[:, 1:] + rate[:, :-1]) * np.diff(xi), axis=1)], axis=1)

    if theta is None and path is None:
        k_eff = k_ratio / D ** 2
        d = np.empty(len(rr), dtype=complex)
        for start in range(0, len(rr), _DRESSING_CHUNK):
            rate = k_eff * (1.0 + np.outer(A_r[start:start + _DRESSING_CHUNK], g ** 2)) - N
            d[start:start + _DRESSING_CHUNK] = np.exp(1j * cumulative(rate)) @ (w_xi * g_N)
        return d / np.sum(w_xi * g_N)

    thetas = np.atleast_1d(0.0 if theta is None else theta).astype(float)
    d = np.empty((len(rr), len(thetas)), dtype=complex)
    if path is not None:
        i_c = int(np.searchsorted(xi, 0.0))                  # xi[i_c - 1] < 0 <= xi[i_c]: interpolate z(0) = 0
        frac = (0.0 - xi[i_c - 1]) / (xi[i_c] - xi[i_c - 1])
    for start in range(0, len(rr), _DRESSING_CHUNK):
        sl = slice(start, start + _DRESSING_CHUNK)
        A0 = np.outer(A_r[sl], g ** 2)
        A = A0
        weight = np.broadcast_to(w_xi * g_N, A0.shape).astype(complex)
        if path is not None:
            for _ in range(2):                               # z from A at the focus, then from A along that z
                z = cumulative((1.0 - (1.0 + A) / D ** 2) / (2.0 * path['k_L']))
                z = z - ((1.0 - frac) * z[:, [i_c - 1]] + frac * z[:, [i_c]])
                ratio = path['mode_ratio'](rr[sl][:, None], -z)
                A = A0 * np.abs(ratio) ** 2
            weight = weight * ratio ** N
        for j, th in enumerate(thetas):
            c1, c2 = 0.5 * (1.0 - math.cos(th)), 0.5 * (1.0 + math.cos(th)) / D ** 2
            rate = k_ratio * (c1 + c2 * (1.0 + A)) - N
            # The A-independent part of the rate is the free-flight phase, zero at the collision (xi = 0: the
            # sheet crosses the origin, the reference of the Fresnel propagation); cumulative() starts at xi[0].
            # It depends on theta unless D = 1, so its origin matters here, not in the on-axis branch.
            free = (k_ratio * (c1 + c2) - N) * xi[0]
            d[sl, j] = np.sum(np.exp(1j * (cumulative(rate) + free)) * weight, axis=1)
    return d / np.sum(w_xi * g_N)


def _interpolate_theta(fields, rho, s, thetas):
    """fields (len(rho), len(thetas)) -> (len(rho),): linear in theta^2 at theta = arctan(rho/s)."""
    t2, t2_j = np.arctan(rho / s) ** 2, np.asarray(thetas) ** 2
    j = np.clip(np.searchsorted(t2_j, t2) - 1, 0, len(t2_j) - 2)
    frac = np.clip((t2 - t2_j[j]) / (t2_j[j + 1] - t2_j[j]), 0.0, 1.0)
    rows = np.arange(len(rho))
    return (1.0 - frac) * fields[rows, j] + frac * fields[rows, j + 1]


def coherent_source_prediction(r, phi, s, k, N, l_target, m, laser_p, laser_w0, R_beam, dressing=None,
                               dressing_theta=None, electron_angle=True):
    """
    Screen field of harmonic N from a flat sheet crossing the waist of an LG_p^m laser (m about lab +z), in the
    weak-field limit (theory/implemented/07_lg_screen_decomposition.md, "Coherent-source prediction"; spec 17): the
    coherent source is the laser mode to the N-th power over the beam cylinder, u_{p,m}(r, 0)^N e^{iNm phi} for
    r < R_beam, Fresnel-propagated to s, times each electron's own near-axis angular factor (r/s)^|dl| e^{i dl phi}
    that takes the source's N m to the fitted component's l_target (dl = l_target - N m). No free parameter; only the
    overall complex scale is undetermined. `dressing`, if given, maps source radii to a complex factor on the
    source (dressing_factor). With `dressing_theta` (screen angles theta_j from the sheet centre, increasing from 0),
    dressing(rr) returns (len(rr), len(theta_j)): one source per angle, each Fresnel-propagated, and the field at
    each screen radius interpolated linearly in theta^2 at theta = arctan(rho/s) (spec 17 §2.3; by linearity the
    same as propagating the interpolated source). electron_angle (default, since 2026-12-02): the angular factor
    with each electron's own direction to the screen point, [(rho e^{i sg phi} - r_e e^{i sg phi_e})/s]^|dl|
    (sg = sign dl); False gives the earlier factor from the sheet centre, (r/s)^|dl| e^{i dl phi}. The two differ by
    O(r_e/rho), which matters for N >= 2 at a few Z_* (spec 17, test C). Returns (field on the screen points, dl).
    """
    dl = l_target - N * m
    r_max = min(R_beam, _SOURCE_RMAX_W0 * laser_w0) if R_beam else _SOURCE_RMAX_W0 * laser_w0
    # Enough points for the Bessel argument k rho r/s and the Fresnel phase k r^2/(2s) across the source.
    cycles = (k * r_max * r.max() / s + 0.5 * k * r_max ** 2 / s) / (2.0 * np.pi)
    rr = np.linspace(0.0, r_max, max(_SOURCE_MIN_POINTS, int(_SOURCE_POINTS_PER_CYCLE * cycles)))
    source = lg_mode(laser_p, m, rr, 0.0, 0.0, laser_w0, k).real ** N       # phi = 0, s = 0: real
    rho, index = np.unique(r, return_inverse=True)
    if electron_angle and dl != 0:
        # Each electron's own direction: [(rho e^{i sg phi} - r_e e^{i sg phi_e})/s]^n, n = |dl|, sg = sign(dl),
        # expanded binomially; term j is the source times r^j e^{i j sg phi_e}, propagated with L = N m + j sg.
        n, sg = abs(dl), int(np.sign(dl))
        if dressing is not None:
            source = source[:, None] * dressing(rr) if dressing_theta is not None else source * dressing(rr)
        total = 0.0
        for j in range(n + 1):
            L = N * m + j * sg
            src_j = source * (rr ** j if source.ndim == 1 else (rr ** j)[:, None])
            fields = fresnel_propagate_radial(src_j, rr, L, rho, s, k)
            if fields.ndim == 2:
                fields = _interpolate_theta(fields, rho, s, dressing_theta)
            total = total + (math.comb(n, j) * (-1) ** j * fields[index] * np.exp(1j * L * phi)
                             * (r * np.exp(1j * sg * phi)) ** (n - j))
        return total / s ** n, dl
    if dressing is not None and dressing_theta is not None:
        fields = fresnel_propagate_radial(source[:, None] * dressing(rr), rr, N * m, rho, s, k)
        radial = _interpolate_theta(fields, rho, s, dressing_theta)[index]
    else:
        if dressing is not None:
            source = source * dressing(rr)
        radial = fresnel_propagate_radial(source, rr, N * m, rho, s, k)[index]
    return radial * np.exp(1j * N * m * phi) * (r / s) ** abs(dl) * np.exp(1j * dl * phi), dl


def prediction_fidelity(pred, target, weights):
    """|<pred|E>|^2/(||pred||^2 ||E||^2): the share of the field's power that the prediction explains after the best
    complex scale (1 - fidelity is the residual eps^2 of that one-parameter fit)."""
    overlap = np.sum(weights * np.conj(pred) * target)
    return abs(overlap) ** 2 / (np.sum(weights * np.abs(pred) ** 2) * np.sum(weights * np.abs(target) ** 2))


# --------------------------------------------------------------------------------------------------------------
# Field components and angular-momentum bookkeeping
# --------------------------------------------------------------------------------------------------------------

def component_field(name, Ex, Ey):
    E_plus, E_minus = helicity_components(Ex, Ey)
    return {'plus': E_plus, 'minus': E_minus, 'Ex': Ex, 'Ey': Ey}[name]


def component_l_values(name, J, l_override=None):
    """Azimuthal indices fitted for a component: J - s for helicity s; Ex/Ey mix both helicities, so both."""
    if l_override is not None:
        return [l_override]
    return {'plus': [J - 1], 'minus': [J + 1], 'Ex': [J - 1, J + 1], 'Ey': [J - 1, J + 1]}[name]


def total_angular_momentum(N, m, sigma):
    """J = N(m + sigma) per emitted photon (m, sigma about lab +z); None if sigma is not 0 or +-1."""
    for s in (-1, 0, 1):
        if abs(sigma - s) < _SPIN_TOL:
            return N * (m + s)
    return None


def azimuthal_spectrum(E_grid, radial_weights):
    """
    Circular grid only: power fraction per azimuthal index l, from an FFT over the N_phi - 1 unique phi columns
    (phi = 2pi duplicates phi = 0) of each ring, rings weighted by their trapezoidal r^2 weights. Returns
    (l_values, fractions).
    """
    unique = E_grid[:, :-1]
    M = unique.shape[1]
    a_l = np.fft.fft(unique, axis=1) / M          # a_l(r) of E(r, phi) = sum_l a_l(r) e^{i l phi}
    power = np.sum(radial_weights[:, None] * np.abs(a_l) ** 2, axis=0)
    l_values = np.round(np.fft.fftfreq(M, 1.0 / M)).astype(int)
    total = power.sum()
    return l_values, (power / total if total > 0 else power * np.nan)


def _estimate_w0(target, weights, r, l, s, k):
    """
    Starting waist for the default scan: the screen width of a p = 0 LG mode with the same second moment,
    w(s)^2 = 2<r^2>/(|l|+1), inverted for w0 on the far branch (s > z_R) as in plot_observables'
    estimate_gaussian_waist; s = 0 (incident field) gives w0 = w(s) directly.
    """
    power = weights * np.abs(target) ** 2
    w_s_sq = 2.0 * np.sum(power * r ** 2) / np.sum(power) / (abs(l) + 1)
    if s == 0.0:
        return math.sqrt(w_s_sq)
    B = 2.0 * s / k                    # = lambda s / pi
    disc = w_s_sq ** 2 - 4.0 * B ** 2
    if disc < 0.0:                     # narrower than any Gaussian can be at s: take the minimum-width waist
        return math.sqrt(B)
    return math.sqrt(2.0 * B ** 2 / (w_s_sq + math.sqrt(disc)))


def _choose_w0(fits):
    """
    The reported (w0, z0, fit) of a scan (items of `fits`; z0 = 0 unless the waist position is scanned): the
    trial with the largest mode overlap max|a|^2/sum A|E|^2, the share of the whole field's power in one mode
    (projections, valid at every trial while the field is contained on the screen; no other p in the basis enters).
    It reaches 1 only at a single LG_p^l beam's own waist and waist position; for a field that isn't one mode it is
    the best single-mode approximation. The smallest-eps w0 is not used: with several p free and a w0-independent
    residual, eps(w0) is flat and its minimum is set by noise.
    """
    return max(fits, key=lambda item: item[-1]['overlap'] if np.isfinite(item[-1]['overlap']) else -np.inf)


def _edge_fraction(power, x, y, detector_type):
    """Share of the power beyond _EDGE_BAND x the screen's inscribed radius (circle, or the rectangle's shorter half)."""
    r = np.hypot(x, y)
    inscribed = r.max() if detector_type == 'circular' else min(np.abs(x).max(), np.abs(y).max())
    return float(power[r > _EDGE_BAND * inscribed].sum() / power.sum())


def _radius_containing(fraction, power, r):
    """Smallest screen radius containing `fraction` of the (area-weighted) power."""
    order = np.argsort(r)
    cumulative = np.cumsum(power[order])
    return r[order][min(np.searchsorted(cumulative, fraction * cumulative[-1]), len(r) - 1)]


# --------------------------------------------------------------------------------------------------------------
# Geometry
# --------------------------------------------------------------------------------------------------------------

def screen_lab_xy(x_local, y_local, local_rotation):
    """Lab-frame transverse coordinates of local screen points (z_local = 0 plane; the screen faces +-Oz)."""
    lab = local_rotation @ np.vstack([x_local, y_local, np.zeros_like(x_local)])
    return lab[0], lab[1]


def _grid_step_au(detector_type, config_path):
    """The screen grid's resolution in atomic units: the r^2 step (equal-area rings) of a circular grid, the larger
    of dx, dy of a rectangular one. Compared with w^2 and w respectively (_MAX_STEP_OVER_WIDTH)."""
    if detector_type == 'circular':
        R_min, R_max = (read_length(f'circular_detector_{key}', config_path, 'a.u.') for key in ('R_min', 'R_max'))
        N_R = int(read_config_value('circular_detector_N_R', config_path)[0])
        return (R_max ** 2 - R_min ** 2) / max(N_R - 1, 1)
    steps = []
    for axis in ('x', 'y'):
        lo, hi = (read_length(f'rectangular_detector_{axis}_{end}', config_path, 'a.u.') for end in ('min', 'max'))
        steps.append(abs(hi - lo) / max(int(read_config_value(f'rectangular_detector_N{axis}', config_path)[0]) - 1, 1))
    return max(steps)


def _check_screen_along_z(local_rotation, config_path):
    normal = local_rotation[:, 2]
    if abs(normal[0]) > _TRANSVERSE_TOL or abs(normal[1]) > _TRANSVERSE_TOL:
        theta = read_config_value('detector_direction_theta', config_path)
        raise ValueError(f"detector_direction_theta = {' '.join(theta)}: the screen does not face +-Oz. The LG "
                         "decomposition needs a screen transverse to lab z (same restriction as plot_observables).")


def _predict(sm, target, weights, power, r, phi, s, k, N, l_target, m, lambda_L, angular=False, path=False):
    """
    Coherent-source prediction of one helicity component (spec 17): bare (laser mode^N), with the dressing factor
    d_N (on axis, D from the run), with its phase only and its magnitude only, and optionally with the screen-angle
    term (angular, §2.3) and the laser mode along the path (path, §2.4). Fidelities against `target`; d_N at r = 0,
    at w0 and at the mode's peak radius r_pk.
    """
    pred, dl = coherent_source_prediction(r, phi, s, k, N, l_target, m, sm['p'], sm['w0'], sm['R_beam'])
    r_contained = _radius_containing(_PREDICTION_CONTAINED, weights * np.abs(pred) ** 2, r)
    out = {'fidelity': prediction_fidelity(pred, target, weights), 'dl': dl, 'r_contained': r_contained,
           'outside': power[r > r_contained].sum() / power.sum(), 'D': sm['D']}
    # A(r) = <a^2> = a0^2 |f(r)|^2/2 from the C++'s own LG normalization.
    k_ratio = k * lambda_L / (2.0 * np.pi)

    def A_of(rr):
        return 0.5 * sm['a0'] ** 2 * laser_intensity_profile(rr, sm['p'], sm['l'], sm['w0'])

    def dressing(rr):
        return dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], D=sm['D'])

    def fid(**kwargs):
        p_, _ = coherent_source_prediction(r, phi, s, k, N, l_target, m, sm['p'], sm['w0'], sm['R_beam'], **kwargs)
        return prediction_fidelity(p_, target, weights)

    def unit(z):
        return np.where(np.abs(z) > 0.0, z / np.where(np.abs(z) > 0.0, np.abs(z), 1.0), 1.0)

    grid = np.linspace(0.0, 4.0 * sm['w0'], 4001)
    r_pk = grid[np.argmax(laser_intensity_profile(grid, sm['p'], sm['l'], sm['w0']))]
    d_check = dressing(np.array([0.0, sm['w0'], r_pk]))
    out['dressed'] = {
        'fidelity': fid(dressing=dressing), 'phase_only': fid(dressing=lambda rr: unit(dressing(rr))),
        'abs_only': fid(dressing=lambda rr: np.abs(dressing(rr))), 'k_eff': k_ratio / sm['D'] ** 2,
        'abs_d0': abs(d_check[0]), 'phase_w0': np.angle(d_check[1] / d_check[0]),
        'abs_ratio_w0': abs(d_check[1] / d_check[0]), 'r_pk': r_pk, 'abs_d_pk': abs(d_check[2]),
        'phase_pk': np.angle(d_check[2] / d_check[0]) if r_pk > 0.0 else 0.0}
    # The earlier angular factor from the sheet centre, for comparison (pre-2026-12-02 default).
    out['fidelity_centred'] = fid(electron_angle=False)
    out['dressed']['fidelity_centred'] = fid(dressing=dressing, electron_angle=False)
    thetas = None
    if angular and sm['path_ok'] is not True and sm['D'] != 1.0:
        out['angular'] = sm['path_ok']
    elif angular:
        theta_max = math.atan(r.max() / s)
        thetas = np.sqrt(np.linspace(0.0, theta_max ** 2, _ANGULAR_THETA_POINTS))
        out['angular'] = {'fidelity': fid(dressing=lambda rr: dressing_factor(
            rr, N, k_ratio, A_of(rr), sm['envelope'], theta=thetas, D=sm['D']), dressing_theta=thetas),
            'n_theta': len(thetas), 'theta_max': theta_max}
    if path:
        if sm['path_ok'] is not True:
            out['path'] = sm['path_ok']
        else:
            k_L = 2.0 * np.pi / lambda_L
            spec = {'k_L': k_L, 'mode_ratio': lambda rr, z_L: laser_mode_ratio(rr, z_L, sm['p'], sm['l'], sm['w0'], k_L)}
            path_dressing = lambda rr: dressing_factor(rr, N, k_ratio, A_of(rr), sm['envelope'], D=sm['D'],
                                                       path=spec)[:, 0]
            out['path'] = {'fidelity': fid(dressing=path_dressing),
                           'fidelity_centred': fid(dressing=path_dressing, electron_angle=False)}
            d_p = dressing_factor(np.array([0.0, r_pk]), N, k_ratio, A_of(np.array([0.0, r_pk])), sm['envelope'],
                                  D=sm['D'], path=spec)[:, 0]
            out['path'].update(abs_d0=abs(d_p[0]), abs_d_pk=abs(d_p[1]),
                               phase_pk=np.angle(d_p[1] / d_p[0]) if r_pk > 0.0 else 0.0)
            if isinstance(out.get('angular'), dict):
                out['path']['fidelity_with_angular'] = fid(dressing=lambda rr: dressing_factor(
                    rr, N, k_ratio, A_of(rr), sm['envelope'], theta=thetas, D=sm['D'], path=spec),
                    dressing_theta=thetas)
    return out


def _source_model(run_dir, config_path):
    """
    Laser and beam parameters for coherent_source_prediction, or a string saying why it doesn't apply: it needs an
    LG laser and either electrons at rest (average_px/py/pz = 0) or the head-on geometry of scaled_parameters.py
    (laser along -z, beam along +z, screen normal +z; spec 17), whose D it uses. The beam radius is the one
    run_log.txt records (it may come from the LG table, beam_cylinder_radius < 0); None if absent, and the source is
    then capped at _SOURCE_RMAX_W0 laser waists. 'path_ok' is True or the reason why the mode-along-path option
    (spec 17 §2.4) does not apply.
    """
    if read_config_value('laser_type', config_path)[0] != 'laguerre_gauss':
        return "needs laser_type laguerre_gauss"
    at_rest = all(float(read_config_value(f'average_p{axis}', config_path)[0]) == 0.0 for axis in 'xyz')
    D = 1.0
    if not at_rest:
        sp = scaled_parameters(run_dir)
        if not sp.head_on or sp.D is None:
            return "moving electrons outside the head-on geometry (laser -z, beam +z, screen +z): not implemented"
        D = sp.D
    try:
        laser_delay = float(read_config_value('laser_delay', config_path)[0])
    except ValueError:                                       # runs before spec 14
        laser_delay = None
    path_ok = (True if at_rest or laser_delay == 0.0 else
               f"laser_delay = {laser_delay}: the collision is not at the focus (spec 14), path and angular options not derived")
    R_beam = None
    with open(os.path.join(run_dir, 'run_log.txt')) as run_log:
        for line in run_log:
            if line.strip().startswith('cylinder radius'):
                R_beam = float(line.split()[2])
                break
    # Envelope amplitude g(xi) over the whole pulse (LaserField::envelope: flat top plus wings exp(-dxi^2/sigma^2),
    # cut at wing_sigma_cutoff sigma), for dressing_factor.
    flat, wing = (float(read_config_value(key, config_path)[0])
                  * convert_unit_to_number(read_config_value(key, config_path)[1], config_path)
                  for key in ('laser_flat_duration', 'laser_wing_sigma'))
    edge = float(read_config_value('laser_wing_sigma_cutoff', config_path)[0]) * wing
    xi = np.linspace(-edge, flat + edge, _DRESSING_XI_POINTS)
    g = np.exp(-(np.clip(xi, None, 0.0) ** 2 + np.clip(xi - flat, 0.0, None) ** 2) / wing ** 2)
    return {'p': int(read_config_value('laser_lg_p', config_path)[0]),
            'l': int(read_config_value('laser_lg_l', config_path)[0]),
            'w0': read_length('laser_lg_w0', config_path, 'a.u.'), 'R_beam': R_beam,
            'a0': float(read_config_value('laser_a0', config_path)[0]), 'envelope': (xi, g), 'D': D,
            'path_ok': path_ok if flat == 0.0 else "flat-top envelope: path option needs a pure Gaussian"}


def _parse_w0_values(w0_spec, unit, config_path):
    """'10,20,30' in `unit` (any convert_unit_to_number unit: lambda, w0, a.u.) -> atomic units."""
    values = [float(t) * convert_unit_to_number(unit, config_path) for t in w0_spec.split(',') if t.strip()]
    if not values or any(v <= 0 for v in values):
        raise ValueError(f"--w0 needs one or more positive comma-separated values, got '{w0_spec}'")
    return values


def _parse_z0_values(z0_spec, unit, config_path):
    """'-1000,0,1000' in `unit` -> atomic units (any sign: the basis waist's position along the propagation)."""
    values = [float(t) * convert_unit_to_number(unit, config_path) for t in z0_spec.split(',') if t.strip()]
    if not values:
        raise ValueError(f"--z0 needs one or more comma-separated values, got '{z0_spec}'")
    return values


# --------------------------------------------------------------------------------------------------------------
# Run analysis
# --------------------------------------------------------------------------------------------------------------

def decompose_run(field_filepath, components, harmonic=None, l_override=None, p_min=0, p_max=3, w0_spec=None,
                  w0_unit='lambda', n_w0=_N_W0_DEFAULT, scan_z0=False, z0_spec=None, z0_unit='lambda',
                  n_z0=_N_Z0_DEFAULT, prediction_only=False, angular=False, path=False):
    """
    Fits every selected component at every (selected) frequency for every trial w0 and, with scan_z0 (or an
    explicit z0_spec), every trial waist position z0 of the basis (s -> s - z0; default z0 = 0, the origin).
    Returns (table, summary, context): `table` one row per (i_omega, component, w0, z0); `summary` one row per
    (i_omega, component) with the reported (w0, z0) (_choose_w0), the smallest-eps one, and the helicity/azimuthal
    diagnostics; `context` the run-level parameters. The coherent-source prediction (_predict, spec 17) runs for
    plus/minus when it applies; prediction_only skips the LG fits (summary 'fit' None, table empty); angular and
    path add the spec 17 §2.3 / §2.4 variants.
    """
    run_dir = os.path.dirname(field_filepath)
    is_incident = os.path.basename(field_filepath) == "incident_field.dat"
    config_path = field_config_path(field_filepath)    # incident_config.cfg for a recent incident_field.dat
    data = pd.read_csv(field_filepath, sep=' ', comment='#')

    detector_type, _ = read_config_value('detector_type', config_path)
    if detector_type not in ('rectangular', 'circular'):
        raise ValueError(f"detector_type '{detector_type}': only flat rectangular/circular screens are supported.")

    # Screen points in atomic units, in the frame whose +z the angular momentum refers to: the lab frame for the
    # emitted field, the laser's own frame (grid and components) for incident_field.dat.
    x_local, y_local, _, _ = get_screen_coordinates(field_filepath, config_path)
    axes_to_au = convert_unit_to_number(DETECTOR_AXES_UNIT, config_path)
    x_local, y_local = x_local * axes_to_au, y_local * axes_to_au
    m = int(read_config_value('laser_lg_l', config_path)[0])
    sigma = _read_laser_spin(config_path)
    if is_incident:
        x, y = x_local, y_local
        # The incident plane: the detector distance downstream of the waist (incident_config.cfg), or the waist
        # itself for runs before 2026-10-27.
        s = (abs(read_length(f'{detector_type}_detector_distance', config_path, 'a.u.'))
             if is_incident_screen_config(config_path) else 0.0)
    else:
        local_rotation = get_detector_local_rotation(config_path)
        _check_screen_along_z(local_rotation, config_path)
        x, y = screen_lab_xy(x_local, y_local, local_rotation)
        s = abs(read_length(f'{detector_type}_detector_distance', config_path, 'a.u.'))
        laser_dir, laser_label = _read_laser_direction(config_path)
        if abs(laser_dir[0]) > _TRANSVERSE_TOL or abs(laser_dir[1]) > _TRANSVERSE_TOL:
            print(f"WARNING: {laser_label} is not along +-Oz: J = N(m + sigma) about lab z does not apply.")
        n_sign = int(np.sign(laser_dir[2]))
        m *= n_sign
        sigma *= n_sign
    r = np.hypot(x, y)
    phi = np.arctan2(y, x)
    weights = get_screen_area_weights_au(detector_type, config_path)

    radial_weights = None
    if detector_type == 'circular':
        N_R = int(read_config_value('circular_detector_N_R', config_path)[0])
        N_phi = int(read_config_value('circular_detector_N_phi', config_path)[0])
        grid_shape = (N_R, N_phi)
        radial_weights = weights.reshape(grid_shape).sum(axis=1)     # ring areas, (1/2) w_{r^2} 2 pi
        # Lab azimuth increases with the local grid's phi index on a +Oz screen and decreases on a -Oz one
        # (local y = -lab y), so the FFT index is l_lab * det(R_perp).
        phi_orientation = 1 if is_incident else int(np.sign(np.linalg.det(local_rotation[:2, :2])))

    grid_step = _grid_step_au(detector_type, config_path)
    source_model = None if is_incident else _source_model(run_dir, config_path)
    fundamental_frequency_au = _read_fundamental_frequency_au(run_dir)
    harmonics = None if is_incident else read_harmonic_indices(run_dir)
    lambda_L = convert_unit_to_number('lambda', config_path)
    p_values = list(range(p_min, p_max + 1))

    table_rows, summary_rows = [], []
    for i_omega, subset in data.groupby('i_omega'):
        subset = subset.sort_values('i_screen')
        omega_ratio = subset['omega'].iloc[0]
        if len(subset) != len(weights):
            raise ValueError(f"i_omega={i_omega}: {len(subset)} screen points, {len(weights)} expected from the config.")
        N, guessed = (1, False) if is_incident else harmonic_index(int(i_omega), omega_ratio, harmonics)
        if harmonic is not None and N != harmonic:
            continue
        if guessed and abs(omega_ratio - N) > 1e-6:
            print(f"WARNING: i_omega={i_omega}: omega/omega_1 = {omega_ratio:.6g} is not a harmonic and the run log "
                  f"gives no N; using N = round(omega/omega_1) = {N}.")
        k = omega_ratio * fundamental_frequency_au / C_LIGHT
        J = total_angular_momentum(N, m, sigma)
        if J is None and l_override is None:
            raise ValueError(f"laser spin sigma = {sigma:+.6g} is neither 0 nor +-1, so J = N(m + sigma) is not an "
                             "integer; pass --l explicitly.")

        Ex, Ey, _ = _get_E_total(subset)
        E_plus, E_minus = helicity_components(Ex, Ey)
        P_plus, P_minus = (np.sum(weights * np.abs(E) ** 2) for E in (E_plus, E_minus))
        helicity_fraction = {'plus': P_plus / (P_plus + P_minus), 'minus': P_minus / (P_plus + P_minus)}

        for name in components:
            target = component_field(name, Ex, Ey)
            l_values = component_l_values(name, J, l_override)
            modes = [(p, l) for l in l_values for p in p_values]
            power = weights * np.abs(target) ** 2
            summary = {'i_omega': i_omega, 'omega': omega_ratio, 'N': N, 'component': name, 'J': J,
                       'modes': modes, 'helicity_fraction': helicity_fraction.get(name, np.nan), 'fit': None,
                       'sph_phase': np.nan, 'azimuthal': None, 'prediction': None}
            summary_rows.append(summary)
            if not np.sum(power) > 0.0:
                continue                   # e.g. the opposite helicity of the incident beam: nothing to fit
            if isinstance(source_model, str):
                summary['prediction'] = source_model                 # why it doesn't apply
            elif source_model is not None and name in ('plus', 'minus') and len(l_values) == 1 and s > 0.0:
                summary['prediction'] = _predict(source_model, target, weights, power, r, phi, s, k, N, l_values[0],
                                                 m, lambda_L, angular=angular, path=path)
            if prediction_only:
                continue

            if w0_spec:
                w0_list = _parse_w0_values(w0_spec, w0_unit, config_path)
            else:
                w0_est = _estimate_w0(target, weights, r, l_values[0], s, k)
                w0_list = list(w0_est * np.geomspace(1.0 / _W0_SCAN_FACTOR, _W0_SCAN_FACTOR, n_w0))
            if z0_spec:
                z0_list = _parse_z0_values(z0_spec, z0_unit, config_path)
            elif scan_z0:
                # +-_Z0_SCAN_ZR Rayleigh ranges of the scan's central waist, odd count so that z0 = 0 is included.
                z_R_centre = 0.5 * k * math.sqrt(w0_list[0] * w0_list[-1]) ** 2
                z0_list = list(np.linspace(-_Z0_SCAN_ZR * z_R_centre, _Z0_SCAN_ZR * z_R_centre, 2 * (n_z0 // 2) + 1))
            else:
                z0_list = [0.0]

            fits = []
            for z0 in z0_list:
                for w0 in w0_list:
                    fit = fit_modes(target, build_basis(modes, r, phi, s - z0, w0, k), weights)
                    fits.append((w0, z0, fit))
                    row = {'i_omega': i_omega, 'omega': omega_ratio, 'N': N, 'component': name,
                           'l': '/'.join(str(l) for l in l_values), 'w0_au': w0, 'w0_lambdaL': w0 / lambda_L,
                           'z0_au': z0, 'z0_lambdaL': z0 / lambda_L, 'eps': fit['eps'], 'captured': fit['captured'],
                           'cond': fit['cond'], 'rank': fit['rank'], 'norm_sq': np.sum(power),
                           'proj_captured': fit['proj_captured'], 'overlap': fit['overlap']}
                    for (p, l), c, a in zip(modes, fit['coeffs'], fit['proj']):
                        row[f'c_p{p}_l{l}_re'], row[f'c_p{p}_l{l}_im'] = c.real, c.imag
                        row[f'a_p{p}_l{l}_re'], row[f'a_p{p}_l{l}_im'] = a.real, a.imag
                    series = series_waist(fit['proj'], modes, w0, k)
                    if series is not None:
                        row['w0_series_lambdaL'] = series['w0'] / lambda_L
                        row['z0_series_lambdaL'] = (z0 + series['z0']) / lambda_L
                    table_rows.append(row)

            w0_min_eps, z0_min_eps, fit_min_eps = min(fits, key=lambda item: item[-1]['eps'])
            best_w0, best_z0, best = _choose_w0(fits)
            series = series_waist(best['proj'], modes, best_w0, k)
            if series is not None:
                series['z0'] += best_z0          # relative to the basis waist plane -> from the origin
            summary.update(w0_best=best_w0, z0_best=best_z0, w0_list=w0_list, z0_list=z0_list, fit=best,
                           norm_sq=np.sum(power), edge_fraction=_edge_fraction(power, x, y, detector_type),
                           w0_min_eps=w0_min_eps, z0_min_eps=z0_min_eps, fit_min_eps=fit_min_eps,
                           edge_of_scan=len(w0_list) > 1 and best_w0 in (w0_list[0], w0_list[-1]),
                           z0_edge_of_scan=len(z0_list) > 1 and best_z0 in (z0_list[0], z0_list[-1]),
                           series=series)
            s_waist = s - best_z0
            w_s = best_w0 * math.sqrt(1.0 + (s_waist / (0.5 * k * best_w0 ** 2)) ** 2)
            summary['step_over_width'] = grid_step / (w_s ** 2 if detector_type == 'circular' else w_s)
            if s > 0.0:
                # Exact spherical phase k(sqrt(s^2+r^2) - s) minus the paraxial k r^2/(2s) the LG modes assume.
                r99 = _radius_containing(0.99, power, r)
                summary['sph_phase'] = k * r99 ** 4 / (8.0 * s ** 3)
            if radial_weights is not None and name in ('plus', 'minus'):
                l_fft, fractions = azimuthal_spectrum(target.reshape(grid_shape), radial_weights)
                summary['azimuthal'] = (phi_orientation * l_fft, fractions)

    context = {'run_dir': run_dir, 'config_path': config_path, 'is_incident': is_incident, 'm': m,
               'sigma': sigma, 's': s, 'lambda_L': lambda_L, 'detector_type': detector_type}
    return pd.DataFrame(table_rows), summary_rows, context


def _prediction_lines(prediction, lambda_L):
    """Run-log lines of one component's coherent-source prediction (_predict)."""
    if prediction is None:
        return []
    if isinstance(prediction, str):
        return [f"    coherent-source prediction: {prediction}"]
    lines = [f"    coherent-source prediction (weak field; laser mode^N, each electron's angular factor "
             f"[(rho - r_e)/s]^{abs(prediction['dl'])}, "
             f"D = {prediction['D']:.6g}): fidelity = {prediction['fidelity']:.4f}, measured power outside its "
             f"{100 * _PREDICTION_CONTAINED:g}% radius ({prediction['r_contained'] / lambda_L:.4g} lambda_L) = "
             f"{prediction['outside']:.4g}"]
    dressed = prediction.get('dressed')
    if dressed is not None:
        lines.append(f"    with the dressing factor d_N(r) (spec 17; k_ratio/D^2 = {dressed['k_eff']:.6g}): fidelity = "
                     f"{dressed['fidelity']:.4f}, phase only {dressed['phase_only']:.4f}, magnitude only "
                     f"{dressed['abs_only']:.4f}; |d_N(0)| = {dressed['abs_d0']:.4f}, d_N(w0)/d_N(0) = "
                     f"{dressed['abs_ratio_w0']:.4f} e^{{{dressed['phase_w0']:+.4f}i}}, |d_N(r_pk)| = "
                     f"{dressed['abs_d_pk']:.4f}, arg d_N(r_pk)/d_N(0) = {dressed['phase_pk']:+.4f} "
                     f"(r_pk = {dressed['r_pk'] / lambda_L:.4g} lambda_L); with the angular factor from the sheet "
                     f"centre instead (pre-2026-12-02): bare {prediction['fidelity_centred']:.4f}, with d_N "
                     f"{dressed['fidelity_centred']:.4f}")
    angular = prediction.get('angular')
    if isinstance(angular, str):
        lines.append(f"    screen-angle term (spec 17 §2.3): {angular}")
    elif angular is not None:
        lines.append(f"    with the screen-angle term (spec 17 §2.3, {angular['n_theta']} angles to "
                     f"{angular['theta_max']:.4g} rad): fidelity = {angular['fidelity']:.6f}")
    path = prediction.get('path')
    if isinstance(path, str):
        lines.append(f"    mode along the path (spec 17 §2.4): {path}")
    elif path is not None:
        extra = f", angular factor from the sheet centre {path['fidelity_centred']:.6f}"
        if 'fidelity_with_angular' in path:
            extra += f", with the screen-angle term too {path['fidelity_with_angular']:.6f}"
        lines.append(f"    with the laser mode along the path (spec 17 §2.4): fidelity = {path['fidelity']:.6f}{extra}; "
                     f"|d_N(0)| = {path['abs_d0']:.4f}, |d_N(r_pk)| = {path['abs_d_pk']:.4f}, arg d_N(r_pk)/d_N(0) = "
                     f"{path['phase_pk']:+.4f}")
    return lines


def _summary_lines(summary_rows, context, table_name):
    lambda_L = context['lambda_L']
    lines = [
        "  theory/implemented/07_lg_screen_decomposition.md: weighted complex least squares of one field component on "
        "unit-norm LG modes",
        "  u_{p,l}(r, phi, s; w0) (waist at the origin, s = screen distance; incident: laser frame), one w0 "
        "for all modes, and projections",
        "  a = sum A u^* E (the exact expansion coefficients if E vanishes outside the screen, however the screen "
        "clips the modes).",
        "  Reported at the trial (w0, z0) with the largest mode overlap max|a|^2/sum A|E|^2, the share of the field's "
        "power in one mode",
        "  (1 at a single LG_p^l's own waist; the smallest-eps w0 is a basis label only). plus/minus = (Ex -+ i Ey)"
        "/sqrt2, spin +-1",
        f"  about lab +z; fitted l = J - spin, J = N(m + sigma), m = {context['m']}, sigma = {context['sigma']:+.6g} "
        "(about lab +z).",
        "  eps = relative area-weighted least-squares residual; captured = sum|c|^2/sum A|E|^2 (= 1 - eps^2 if the "
        "modes are",
        "  orthonormal on the screen); sum|a|^2/sum A|E|^2 = the field's power in the fitted modes (<= 1). "
        "Coefficients carry e^{iks}.",
        f"  Lengths in lambda_L = {lambda_L * BOHR_RADIUS_M * 1e9:.6g} nm; s = {context['s'] / lambda_L:.6g} lambda_L. "
        f"Full w0 scan: {table_name}.",
    ]
    for row in summary_rows:
        fit = row['fit']
        lines.append("")
        lines.append(f"  i_omega {row['i_omega']} (omega/omega_1 = {row['omega']:.6f}, N = {row['N']}), component "
                     f"{row['component']}, J = {row['J']}, helicity power fraction = {row['helicity_fraction']:.4g}")
        if fit is None:
            if row.get('prediction') is not None:
                lines += _prediction_lines(row['prediction'], lambda_L)
                lines.append("    LG fit skipped (--prediction-only)")
            else:
                lines.append("    zero power in this component: not fitted")
            continue
        dominant = int(np.argmax(np.abs(fit['proj'])))
        p_dom, l_dom = row['modes'][dominant]
        if len(row['z0_list']) > 1:
            lines.append(f"    basis waist position z0 = {row['z0_best'] / lambda_L:.6g} lambda_L along propagation "
                         f"(scan {row['z0_list'][0] / lambda_L:.4g}..{row['z0_list'][-1] / lambda_L:.4g}, "
                         f"{len(row['z0_list'])} values{'; AT SCAN EDGE' if row['z0_edge_of_scan'] else ''}), with")
        lines.append(f"    w0 = {row['w0_best'] / lambda_L:.6g} lambda_L, where (p,l) = ({p_dom},{l_dom}) holds "
                     f"{fit['overlap']:.4g} of the field's power (scan {row['w0_list'][0] / lambda_L:.4g}"
                     f"..{row['w0_list'][-1] / lambda_L:.4g}, {len(row['w0_list'])} values"
                     f"{'; AT SCAN EDGE' if row['edge_of_scan'] else ''}): sum|a|^2/sum A|E|^2 = "
                     f"{fit['proj_captured']:.6f}; least squares: eps = {fit['eps']:.4e}, captured = "
                     f"{fit['captured']:.6f}, cond = {fit['cond']:.3e}, status: {fit['status']}")
        edge_label = f"power beyond {_EDGE_BAND:g} x the screen's inscribed radius = {row['edge_fraction']:.3g}"
        if row['edge_fraction'] > _MAX_EDGE_FRACTION:
            lines.append(f"    WARNING: NOT CONTAINED, {edge_label} > {_MAX_EDGE_FRACTION:g}: the field likely extends "
                         "past the screen, so the projections (and the reported w0) miss that part")
        else:
            lines.append(f"    containment: {edge_label} (flagged above {_MAX_EDGE_FRACTION:g})")
        lines.append(f"    smallest eps = {row['fit_min_eps']['eps']:.4e} at w0 = {row['w0_min_eps'] / lambda_L:.6g} "
                     f"lambda_L" + (f", z0 = {row['z0_min_eps'] / lambda_L:.6g} lambda_L" if len(row['z0_list']) > 1
                                    else "") + " (a basis label, not the beam's waist)")
        step_ratio, step_max = row['step_over_width'], _MAX_STEP_OVER_WIDTH[context['detector_type']]
        step_label = 'r^2 step / w(s)^2' if context['detector_type'] == 'circular' else 'grid step / w(s)'
        if step_ratio > step_max:
            lines.append(f"    WARNING: UNDER-RESOLVED, {step_label} = {step_ratio:.3g} > {step_max:g} at the reported "
                         "w0: "
                         "the grid doesn't sample the beam, nothing below is meaningful (a finer or smaller screen "
                         "is needed)")
        else:
            lines.append(f"    resolution: {step_label} = {step_ratio:.3g} (flagged above {step_max:g})")
        series = row.get('series')
        if series is not None:
            t, t2 = series['t'], series['t2']
            # Near the beam's own waist c_1, c_2 -> 0 and c_2/c_1 is a ratio of residuals; the w0_series columns
            # across the scan are then the single-beam check.
            check = (f"t from c_2/c_1 = {abs(t2):.4f} e^{{i {np.angle(t2) / np.pi:+.3f} pi}} (equal for a single beam)"
                     if abs(t) >= _MIN_T_FOR_CHECK else
                     f"|t| < {_MIN_T_FOR_CHECK:g}: basis ~ beam, c_2/c_1 not meaningful (single-beam check: "
                     "w0_series_lambdaL across the scan)")
            lines.append(f"    series waist (single LG_0^l beam, from c_1/c_0): w0 = {series['w0'] / lambda_L:.6g} "
                         f"lambda_L, waist at z0 = {series['z0'] / lambda_L:.6g} lambda_L along propagation; "
                         f"t = {abs(t):.4f} e^{{i {np.angle(t) / np.pi:+.3f} pi}}, {check}")
        if np.isfinite(row['sph_phase']):
            lines.append(f"    spherical - paraxial phase at the 99% power radius: {row['sph_phase']:.3e} rad")
        if row['azimuthal'] is not None:
            l_fft, fractions = row['azimuthal']
            top = np.argsort(fractions)[::-1][:3]
            expected = component_l_values(row['component'], row['J'])[0] if row['J'] is not None else None
            at_expected = fractions[l_fft == expected].sum() if expected is not None else np.nan
            lines.append(f"    azimuthal power: l = {expected}: {at_expected:.4g}; largest: "
                         + ', '.join(f"l={l_fft[i]}: {fractions[i]:.4g}" for i in top))
        lines += _prediction_lines(row.get('prediction'), lambda_L)
        norm_sq = np.sum(np.abs(fit['coeffs']) ** 2)
        for (p, l), c, a in zip(row['modes'], fit['coeffs'], fit['proj']):
            lines.append(f"    p={p:2d} l={l:+3d}  a = {a.real:+.6e} {a.imag:+.6e}i  |a|^2/sum A|E|^2 = "
                         f"{abs(a) ** 2 / row['norm_sq']:.4g};  least squares |c|^2/sum|c|^2 = "
                         f"{abs(c) ** 2 / norm_sq if norm_sq > 0 else np.nan:.4g}")
    return lines


def _plot(table, summary_rows, context):
    png_dir = os.path.join(context['run_dir'], "png_folder", MODULE_NAME, "lg_decomposition",
                           "incident" if context['is_incident'] else "emitted")
    os.makedirs(png_dir, exist_ok=True)
    for row in summary_rows:
        if row['fit'] is None:
            continue
        if row['helicity_fraction'] < _MIN_HELICITY_FRACTION_PLOT:     # NaN for Ex/Ey: always plotted
            print(f"Skipping the coefficient plot of i_omega={row['i_omega']} {row['component']}: helicity power "
                  f"fraction {row['helicity_fraction']:.3g} < {_MIN_HELICITY_FRACTION_PLOT:g}.")
            continue
        _plot_coefficients(table, row, context, png_dir)
        if len(row['z0_list']) > 1:
            _plot_w0_z0_map(table, row, context, png_dir)


def _plot_w0_z0_map(table, row, context, png_dir):
    """
    z0 scan only: the mode overlap max|a|^2/sum A|E|^2 (projections) and the least-squares eps over the (w0, z0)
    grid of one component at one frequency, the reported point marked. Both are meaningful at every cell while the
    field is contained on the screen, so nothing is masked.
    """
    scan = table[(table['i_omega'] == row['i_omega']) & (table['component'] == row['component'])]
    w0 = np.sort(scan['w0_lambdaL'].unique())
    z0 = np.sort(scan['z0_lambdaL'].unique())

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), layout='constrained')
    for ax, name, label in ((axes[0], 'overlap', r'mode overlap: $\max|a|^2/\|E\|^2$'),
                            (axes[1], 'eps', r'least-squares $\epsilon$')):
        values = scan.pivot_table(index='z0_lambdaL', columns='w0_lambdaL', values=name).loc[z0, w0].to_numpy()
        mesh = ax.pcolormesh(w0, z0, values, shading='nearest', cmap='viridis' if name == 'overlap' else 'magma_r')
        fig.colorbar(mesh, ax=ax, label=label)
        ax.plot(row['w0_best'] / context['lambda_L'], row['z0_best'] / context['lambda_L'], 'r+', ms=12, mew=2)
        ax.set_xscale('log')
        ax.set_xlabel(r'basis $w_0$ [$\lambda_L$]')
        ax.set_ylabel(r'basis waist position $z_0$ [$\lambda_L$]')
    fig.suptitle(f"LG basis scan, {row['component']}, $\\omega$ index {row['i_omega']} ($\\omega/\\omega_1$ = "
                 f"{row['omega']:.4g}); red +: reported, $w_0$ = {row['w0_best'] / context['lambda_L']:.4g} "
                 f"$\\lambda_L$, $z_0$ = {row['z0_best'] / context['lambda_L']:.4g} $\\lambda_L$"
                 + (" (incident beam)" if context['is_incident'] else ""))
    output = os.path.join(png_dir, f"lg_w0_z0_map_omega{row['i_omega']}_{row['component']}.png")
    fig.savefig(output, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f"Successfully saved plot to {output}")


def _plot_coefficients(table, row, context, png_dir):
    """
    One component at one frequency, the whole set of projections: |a|^2/||E||^2 vs w0 per mode (with
    sum|a|^2/||E||^2 and the least-squares eps^2 and captured), the Argand diagram of a/||E|| at the reported w0
    (_choose_w0) and arg(a/a_dominant) vs w0. ||E||^2 = sum A|E|^2, so |a|^2/||E||^2 is the mode's share of the
    field's power while the field is contained on the screen. Phases are relative to the mode that dominates at
    the reported w0, which removes the arbitrary common e^{iks}. With a z0 scan, the w0 curves are at the reported z0.
    """
    curve = table[(table['i_omega'] == row['i_omega']) & (table['component'] == row['component'])
                  & (table['z0_au'] == row['z0_best'])]
    curve = curve.sort_values('w0_au')
    w0 = curve['w0_lambdaL'].to_numpy()
    norm = np.sqrt(curve['norm_sq'].to_numpy())
    coeffs = np.stack([(curve[f'a_p{p}_l{l}_re'] + 1j * curve[f'a_p{p}_l{l}_im']).to_numpy() / norm
                       for p, l in row['modes']], axis=1)                  # (n_w0, n_modes), a/||E||
    best_index = int(np.argmin(np.abs(w0 - row['w0_best'] / context['lambda_L'])))
    dominant = int(np.argmax(np.abs(coeffs[best_index])))
    rotated_best = coeffs[best_index] * np.exp(-1j * np.angle(coeffs[best_index, dominant]))
    single_l = len({l for _, l in row['modes']}) == 1
    labels = [f"p={p}" if single_l else f"p={p}, l={l}" for p, l in row['modes']]
    colors = plt.rcParams['axes.prop_cycle'].by_key()['color']

    fig, (ax_pow, ax_arg, ax_phase) = plt.subplots(1, 3, figsize=(16, 4.8), layout='constrained')
    for j, label in enumerate(labels):
        color = colors[j % len(colors)]
        ax_pow.semilogx(w0, np.abs(coeffs[:, j]) ** 2, 'o-', ms=2.5, color=color, label=label)
        # Phases are noise where the mode carries almost nothing; mask below 1e-6 of the power.
        phase = np.angle(coeffs[:, j] / coeffs[:, dominant])
        phase[np.abs(coeffs[:, j]) ** 2 < 1e-6] = np.nan
        ax_phase.semilogx(w0, phase / np.pi, 'o', ms=2.5, color=color, label=label)
        z = rotated_best[j]
        ax_arg.plot([0, z.real], [0, z.imag], '-', color=color, lw=1.5)
        ax_arg.plot(z.real, z.imag, 'o', color=color, label=label)
        ax_arg.annotate(label, (z.real, z.imag), textcoords='offset points', xytext=(5, 5), fontsize=8)
    ax_pow.semilogx(w0, curve['proj_captured'], 'k-', lw=1.2, label=r'$\sum|a|^2/\|E\|^2$')
    ax_pow.semilogx(w0, curve['eps'] ** 2, 'k--', lw=1.2, label=r'least squares $\epsilon^2$')
    # Least-squares sum|c|^2 grows far above 1 at small trial w0 (modes clipped by the screen, Gram matrix != 1), so
    # it gets its own right-hand axis instead of setting the left axis's range and flattening the curves above.
    ls_color = 'tab:brown'
    ax_ls = ax_pow.twinx()
    ax_ls.semilogx(w0, curve['captured'], ':', color=ls_color, lw=1.5, label=r'least squares $\sum|c|^2/\|E\|^2$ (right)')
    ax_ls.set_yscale('log')
    ax_ls.set_ylabel(r'least squares $\sum|c|^2/\|E\|^2$', color=ls_color)
    ax_ls.tick_params(axis='y', which='both', colors=ls_color)
    for ax in (ax_pow, ax_phase):
        ax.axvline(w0[best_index], color='gray', lw=0.8, alpha=0.7)
        ax.set_xlabel(r'trial $w_0$ [$\lambda_L$]')
        ax.grid(True, which='both', alpha=0.3)
    ax_pow.set_ylabel(r'$|a_{p,l}|^2/\|E\|^2$')
    ax_pow.set_yscale('log')
    ax_pow.set_ylim(bottom=max(1e-8, ax_pow.get_ylim()[0]))
    handles, legend_labels = ax_pow.get_legend_handles_labels()
    ls_handles, ls_labels = ax_ls.get_legend_handles_labels()
    ax_pow.legend(handles + ls_handles, legend_labels + ls_labels, fontsize=8)
    ax_pow.set_title('power fraction per mode')

    limit = 1.1 * max(np.abs(rotated_best).max(), 1e-30)
    circle = np.exp(1j * np.linspace(0, 2 * np.pi, 200))
    ax_arg.plot(circle.real, circle.imag, color='gray', lw=0.6, alpha=0.5)         # |a| = ||E||: the whole field
    ax_arg.axhline(0, color='gray', lw=0.6)
    ax_arg.axvline(0, color='gray', lw=0.6)
    ax_arg.set_xlim(-limit, limit)
    ax_arg.set_ylim(-limit, limit)
    ax_arg.set_aspect('equal')
    ax_arg.set_xlabel(r'Re $a/\|E\|$')
    ax_arg.set_ylabel(r'Im $a/\|E\|$')
    ax_arg.grid(True, alpha=0.3)
    ax_arg.set_title(f"at reported $w_0$ = {w0[best_index]:.4g} $\\lambda_L$, $z_0$ = "
                     f"{row['z0_best'] / context['lambda_L']:.4g} $\\lambda_L$, rotated: {labels[dominant]} real")

    ax_phase.set_ylabel(rf'arg$(a/a_{{\rm {labels[dominant].replace(" ", "")}}})/\pi$')
    ax_phase.set_ylim(-1.05, 1.05)
    ax_phase.set_title('relative phase')

    fig.suptitle(f"LG projections, {row['component']} (l = {curve['l'].iloc[0]}), $\\omega$ index {row['i_omega']} "
                 f"($\\omega/\\omega_1$ = {row['omega']:.4g})" + (" (incident beam)" if context['is_incident'] else ""))
    output = os.path.join(png_dir, f"lg_coefficients_omega{row['i_omega']}_{row['component']}.png")
    fig.savefig(output, dpi=200, bbox_inches='tight')
    plt.close(fig)
    print(f"Successfully saved plot to {output}")


def run(field_filepath, args):
    table, summary_rows, context = decompose_run(
        field_filepath, args.component, harmonic=args.harmonic, l_override=args.l, p_min=args.p_min,
        p_max=args.p_max, w0_spec=args.w0, w0_unit=args.w0_unit, n_w0=args.n_w0, scan_z0=args.scan_z0,
        z0_spec=args.z0, z0_unit=args.z0_unit, n_z0=args.n_z0, prediction_only=args.prediction_only,
        angular=args.angular, path=args.path)
    if not summary_rows:
        print("Nothing to fit (no frequency matched --harmonic?).")
        return

    suffix = "_incident" if context['is_incident'] else ""
    table_path = os.path.join(context['run_dir'], f"lg_decomposition{suffix}.dat")
    if not table.empty:
        table.to_csv(table_path, sep=' ', index=False, float_format='%.10e')
        print(f"Wrote the full scan to {table_path}")

    lines = _summary_lines(summary_rows, context, os.path.basename(table_path))
    print(_RUN_LOG_HEADER + ":")
    print('\n'.join(lines))
    header = _RUN_LOG_HEADER + (" -- incident beam" if context['is_incident'] else "")
    _write_run_log_section(context['run_dir'], header, lines)
    if not table.empty:
        _plot(table, summary_rows, context)


# --------------------------------------------------------------------------------------------------------------
# Self-test (no run needed)
# --------------------------------------------------------------------------------------------------------------

def self_test():
    """
    1. Normalization/orthogonality of lg_mode on a fine synthetic circular grid, at the waist and at s = 3 z_R.
    2. Recovery of known coefficients (l != 0, both helicities populated) on a +Oz and a -Oz screen, with the field
       synthesized directly in lab coordinates (x_lab, y_lab) = (x_loc, +-y_loc), through the same
       screen_lab_xy/helicity_components/fit path the run analysis uses.
    Returns True if every check passes.
    """
    ok = True

    def check(label, value, tol):
        nonlocal ok
        passed = abs(value) <= tol
        ok &= passed
        print(f"  [{'PASS' if passed else 'FAIL'}] {label}: {value:.3e} (tol {tol:.0e})")

    k, w0 = 2.0 * np.pi, 3.0          # wavelength 1, w0 = 3 wavelengths
    z_R = 0.5 * k * w0 ** 2

    def circular_grid(R_max, N_R, N_phi):
        r_vals = np.sqrt(np.linspace(0.0, R_max ** 2, N_R))
        phi_vals = np.linspace(0.0, 2.0 * np.pi, N_phi)
        r_g, phi_g = np.meshgrid(r_vals, phi_vals, indexing='ij')
        w_r = np.full(N_R, R_max ** 2 / (N_R - 1)); w_r[[0, -1]] *= 0.5
        w_p = np.full(N_phi, 2.0 * np.pi / (N_phi - 1)); w_p[[0, -1]] *= 0.5
        return r_g.ravel(), phi_g.ravel(), (0.5 * w_r[:, None] * w_p[None, :]).ravel()

    # The trapezoid in u = r^2 is O(h^2) for l = 0, 1 (|u|^2 has a nonzero u-slope at u = 0; ~ (2h/w^2)^2/12),
    # spectrally accurate for |l| >= 2, so this grid is much finer in r than a typical run's.
    print("1. Normalization and orthogonality (int over a screen of radius 6 w(s), 6000 rings):")
    for s in (0.0, 3.0 * z_R):
        w_s = w0 * math.sqrt(1.0 + (s / z_R) ** 2)
        r, phi, A = circular_grid(6.0 * w_s, N_R=6000, N_phi=129)
        for p, l in ((0, 0), (1, 0), (2, 3), (0, -2), (4, 1)):
            u = lg_mode(p, l, r, phi, s, w0, k)
            check(f"s = {s / z_R:g} z_R, (p,l) = ({p},{l}): int|u|^2 - 1", np.sum(A * np.abs(u) ** 2) - 1.0, 1e-4)
        for (p1, l1), (p2, l2) in (((0, 2), (1, 2)), ((0, 2), (0, -2)), ((1, 1), (3, 1))):
            overlap = np.sum(A * np.conj(lg_mode(p1, l1, r, phi, s, w0, k)) * lg_mode(p2, l2, r, phi, s, w0, k))
            check(f"s = {s / z_R:g} z_R, <{p1},{l1}|{p2},{l2}>", abs(overlap), 1e-4)

    print("2. Coefficient recovery on +Oz and -Oz screens (J = 3: E_+ has l = 2, E_- has l = 4):")
    s = 3.0 * z_R
    w_s = w0 * math.sqrt(1.0 + (s / z_R) ** 2)
    r_loc, phi_loc, A = circular_grid(6.0 * w_s, N_R=256, N_phi=65)
    x_loc, y_loc = r_loc * np.cos(phi_loc), r_loc * np.sin(phi_loc)
    c_plus = {(0, 2): 0.8 - 0.1j, (1, 2): 0.3j, (2, 2): -0.05}
    c_minus = {(0, 4): 0.2 + 0.1j}
    for label, rotation, y_sign in (("+Oz", np.eye(3), 1.0), ("-Oz", np.diag([1.0, -1.0, -1.0]), -1.0)):
        x_lab, y_lab = x_loc, y_sign * y_loc              # independent of screen_lab_xy
        r_lab, phi_lab = np.hypot(x_lab, y_lab), np.arctan2(y_lab, x_lab)
        E_p = sum(c * lg_mode(p, l, r_lab, phi_lab, s, w0, k) for (p, l), c in c_plus.items())
        E_m = sum(c * lg_mode(p, l, r_lab, phi_lab, s, w0, k) for (p, l), c in c_minus.items())
        Ex, Ey = (E_p + E_m) / math.sqrt(2.0), 1j * (E_p - E_m) / math.sqrt(2.0)

        x, y = screen_lab_xy(x_loc, y_loc, rotation)
        r, phi = np.hypot(x, y), np.arctan2(y, x)
        E_plus, E_minus = helicity_components(Ex, Ey)
        J = total_angular_momentum(1, 2, 1.0)
        for name, target, truth in (('plus', E_plus, c_plus), ('minus', E_minus, c_minus)):
            modes = [(p, l) for l in component_l_values(name, J) for p in range(4)]
            fit = fit_modes(target, build_basis(modes, r, phi, s, w0, k), A)
            error = max(abs(c - truth.get(mode, 0.0)) for mode, c in zip(modes, fit['coeffs']))
            check(f"{label} screen, {name}: max |c - c_true|", error, 1e-4)
            check(f"{label} screen, {name}: eps", fit['eps'], 1e-4)
        modes = [(p, l) for l in component_l_values('Ex', J) for p in range(3)]
        fit = fit_modes(Ex, build_basis(modes, r, phi, s, w0, k), A)
        check(f"{label} screen, Ex with l = J-1, J+1: eps", fit['eps'], 1e-4)
        modes = [(p, 2) for p in range(3)]
        fit = fit_modes(E_plus, build_basis(modes, r, phi, s, 1.5 * w0, k), A)
        print(f"  (info) {label} screen, plus at a wrong w0 = 1.5 w0_true, p <= 2: eps = {fit['eps']:.3e}")

    # A beam not in the basis (other waist, waist displaced by z0) on a wide, fine screen, where the modes are
    # orthonormal and the fitted c_0, c_1 are its projections.
    print("3. Series waist: one LG_0^l beam (w0 = 1.3 or 0.8 x the basis waist, waist at z0) fitted with p = 0..8:")
    s = 3.0 * z_R
    for l, w_ratio, z0_ratio in ((0, 1.3, 0.0), (0, 0.8, 0.3), (2, 1.3, -0.4)):
        w_true, z0 = w_ratio * w0, z0_ratio * z_R
        z_R_true = 0.5 * k * w_true ** 2
        w_s = max(w_true * math.sqrt(1.0 + ((s - z0) / z_R_true) ** 2), w0 * math.sqrt(1.0 + (s / z_R) ** 2))
        # Projections carry the l = 0, 1 quadrature error that least squares cancels: 12000 rings for 1e-4.
        r, phi, A = circular_grid(8.0 * w_s, N_R=12000, N_phi=17)
        target = lg_mode(0, l, r, phi, s - z0, w_true, k)
        modes = [(p, l) for p in range(9)]
        fit = fit_modes(target, build_basis(modes, r, phi, s, w0, k), A)
        series = series_waist(fit['proj'], modes, w0, k)
        tag = f"l = {l}, w0 = {w_ratio:g} w_b, z0 = {z0_ratio:g} z_R"
        check(f"{tag}: w0_series/w0_true - 1", series['w0'] / w_true - 1.0, 1e-3)
        check(f"{tag}: (z0_series - z0)/z_R", (series['z0'] - z0) / z_R, 1e-3)
        check(f"{tag}: |t2 - t|", abs(series['t2'] - series['t']), 1e-3)

    # The (w0, z0) scan and _choose_w0 on a displaced beam: the true pair is on the grid and must be picked, with
    # all of the field's power in its own mode; at z0 = 0 no basis waist does that.
    print("4. Waist-position scan: LG_1^2 with w0 = 1.3 w_b at z0 = 0.5 z_R, grid containing the true (w0, z0):")
    l, w_true, z0_true = 2, 1.3 * w0, 0.5 * z_R
    r, phi, A = circular_grid(8.0 * w_true * math.sqrt(1.0 + ((s - z0_true) / (0.5 * k * w_true ** 2)) ** 2),
                              N_R=3000, N_phi=17)
    target = lg_mode(1, l, r, phi, s - z0_true, w_true, k)
    modes = [(p, l) for p in range(4)]
    w0_grid, z0_grid = w_true * np.array([0.8, 0.9, 1.0, 1.1, 1.25]), z0_true * np.array([-1.0, 0.0, 0.5, 1.0, 1.5])
    fits = [(wb, zb, fit_modes(target, build_basis(modes, r, phi, s - zb, wb, k), A)) for zb in z0_grid
            for wb in w0_grid]
    w_pick, z_pick, fit = _choose_w0(fits)
    check("picked w0/w0_true - 1", w_pick / w_true - 1.0, 1e-12)
    check("picked (z0 - z0_true)/z_R", (z_pick - z0_true) / z_R, 1e-12)
    check("mode overlap - 1 at the picked point", fit['overlap'] - 1.0, 1e-6)
    best_at_origin = max(f['overlap'] for _, zb, f in fits if zb == 0.0)
    print(f"  (info) best mode overlap with the basis waist at the origin: {best_at_origin:.4f}")

    # A field contained on a screen that clips the basis: the projections equal those on a screen holding the
    # whole basis (same r^2 step, so the quadrature error is common), while least squares (G != 1) does not.
    w_b = 0.5 * w0
    w_b_s = w_b * math.sqrt(1.0 + (s / (0.5 * k * w_b ** 2)) ** 2)
    l, w_true = 1, 1.5 * w0
    R_clip = 5.0 * w_true * math.sqrt(1.0 + (s / (0.5 * k * w_true ** 2)) ** 2)
    print(f"4b. Projections on a clipping screen: LG_0^1 (w0 = {w_true / w_b:g} w_b) on radius 5 w(s) "
          f"(= {R_clip / w_b_s:.2f} w_b(s)), basis w_b with p = 0..5:")
    modes = [(p, l) for p in range(6)]
    fits = {}
    for label, R, N_R in (("clipping", R_clip, 2001), ("wide", 6.0 * R_clip, 36 * 2000 + 1)):
        r, phi, A = circular_grid(R, N_R=N_R, N_phi=5)
        fits[label] = fit_modes(lg_mode(0, l, r, phi, s, w_true, k), build_basis(modes, r, phi, s, w_b, k), A)
    check("max |a_clipping - a_wide|", np.abs(fits['clipping']['proj'] - fits['wide']['proj']).max(), 1e-9)
    print(f"  (info) clipping screen: cond = {fits['clipping']['cond']:.3g}, max |c - a| = "
          f"{np.abs(fits['clipping']['coeffs'] - fits['clipping']['proj']).max():.3g}")

    # The Fresnel propagation behind coherent_source_prediction against the analytic modes (amplitude and phase,
    # Gouy and curvature included), and the N = 1, dl = 0 prediction, which is the laser mode itself.
    print("5. Coherent-source prediction: Fresnel-propagated LG modes vs lg_mode at s = 3 z_R:")
    s = 3.0 * z_R
    w_s = w0 * math.sqrt(1.0 + (s / z_R) ** 2)
    r, phi, A = circular_grid(5.0 * w_s, N_R=400, N_phi=33)
    rr = np.linspace(0.0, 8.0 * w0, 6000)
    for p, l in ((0, 0), (1, -2), (2, 3)):
        exact = lg_mode(p, l, r, phi, s, w0, k)
        rho, index = np.unique(r, return_inverse=True)
        fresnel = (fresnel_propagate_radial(lg_mode(p, l, rr, 0.0, 0.0, w0, k).real, rr, l, rho, s, k)[index]
                   * np.exp(1j * l * phi))
        check(f"(p,l) = ({p},{l}): max |E_Fresnel - u| / max |u|", np.abs(fresnel - exact).max() / np.abs(exact).max(),
              1e-6)
    pred, dl = coherent_source_prediction(r, phi, s, k, 1, -2, -2, 1, w0, None)
    check("N = 1 prediction of LG_1^-2: 1 - fidelity", 1.0 - prediction_fidelity(pred, lg_mode(1, -2, r, phi, s, w0, k),
                                                                                A), 1e-9)
    # Spec 17: the dressing factor for D != 1 and its options.
    print("6. Dressing factor for a moving sheet (spec 17):")
    xi = np.linspace(-6.0 * 2 * np.pi * 8, 6.0 * 2 * np.pi * 8, 4000)
    envelope = (xi, np.exp(-xi ** 2 / (2 * np.pi * 8) ** 2))
    rr = np.linspace(0.0, 2.0, 7)
    A_r = 0.02 * np.exp(-2.0 * rr ** 2)
    for D in (1.0, 7.6, 27.0):
        d0 = dressing_factor(rr, 2, 2 * D ** 2, np.zeros_like(rr), envelope, D=D)
        check(f"D = {D:g}: A = 0, k_ratio = N D^2 -> |d_N - 1|", np.abs(d0 - 1.0).max(), 1e-12)
        d_D = dressing_factor(rr, 2, 2.01 * D ** 2, A_r, envelope, D=D)
        d_1 = dressing_factor(rr, 2, 2.01, A_r, envelope)
        check(f"D = {D:g}: d_N(D, k) - d_N(1, k/D^2)", np.abs(d_D - d_1).max(), 1e-12)
        d_th = dressing_factor(rr, 2, 2.01 * D ** 2, A_r, envelope, theta=[0.0, 1e-3], D=D)
        # Same up to the free-flight phase, which the angular form references to xi = 0 instead of xi[0].
        free0 = np.exp(1j * (2.01 * D ** 2 / D ** 2 - 2) * xi[0])
        check(f"D = {D:g}: theta = 0 column of the angular form - on-axis form x e^(i free0)",
              np.abs(d_th[:, 0] - d_D * free0).max(), 1e-11)
    k_L, w0_L = 2.0 * np.pi, 10.0
    for p_, l_ in ((0, 2), (2, 2), (0, 0)):
        r_t = np.linspace(0.0, 3.0 * w0_L, 31)
        ratio0 = laser_mode_ratio(r_t, 0.0, p_, l_, w0_L, k_L)
        check(f"LG({p_},{l_}): mode ratio at z_L = 0 - 1", np.abs(ratio0 - 1.0).max(), 1e-12)
        z_t = 0.3 * 0.5 * k_L * w0_L ** 2
        r_t = np.array([0.37, 1.3]) * w0_L
        direct = lg_mode(p_, l_, r_t, 0.0, z_t, w0_L, k_L) / lg_mode(p_, l_, r_t, 0.0, 0.0, w0_L, k_L)
        check(f"LG({p_},{l_}): mode ratio at z_L = 0.3 z_R vs lg_mode ratio", np.abs(
            laser_mode_ratio(r_t, z_t, p_, l_, w0_L, k_L) - direct).max(), 1e-12)
    print("SELF-TEST " + ("PASSED" if ok else "FAILED"))
    return ok


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('run_folder', nargs='?', help="run folder (default: the latest run)")
    parser.add_argument('--incident', action='store_true', help="fit incident_field.dat instead")
    parser.add_argument('--harmonic', type=int, help="only this harmonic N (default: every frequency)")
    parser.add_argument('--component', nargs='+', choices=_COMPONENTS, default=['plus', 'minus'])
    parser.add_argument('--l', type=int, help="override the azimuthal index (default: J - spin from the config)")
    parser.add_argument('--p-min', type=int, default=0)
    parser.add_argument('--p-max', type=int, default=3)
    parser.add_argument('--w0', help="comma-separated trial waists, e.g. 20,25,30 (default: a log scan around a "
                                     "second-moment estimate)")
    parser.add_argument('--w0-unit', default='lambda', help="unit of --w0: lambda (laser), w0 (laser waist), a.u.")
    parser.add_argument('--n-w0', type=int, default=_N_W0_DEFAULT, help="points in the default w0 scan")
    parser.add_argument('--scan-z0', action='store_true', help="also scan the basis waist position z0 (default: "
                        f"{_N_Z0_DEFAULT} values over +-{_Z0_SCAN_ZR:g} Rayleigh ranges; default off: z0 = 0)")
    parser.add_argument('--z0', help="comma-separated basis waist positions along propagation (implies a z0 scan)")
    parser.add_argument('--z0-unit', default='lambda', help="unit of --z0: lambda (laser), w0 (laser waist), a.u.")
    parser.add_argument('--n-z0', type=int, default=_N_Z0_DEFAULT, help="points in the default z0 scan (odd)")
    parser.add_argument('--prediction-only', action='store_true',
                        help="only the coherent-source prediction (spec 17): skip the LG fits and plots")
    parser.add_argument('--angular', action='store_true',
                        help="also the prediction with the screen-angle term of the dressing (spec 17 §2.3)")
    parser.add_argument('--path', action='store_true',
                        help="also the prediction with the laser mode along the electron's path (spec 17 §2.4)")
    parser.add_argument('--self-test', action='store_true', help="run the synthetic checks and exit")
    args = parser.parse_args()

    if args.self_test:
        sys.exit(0 if self_test() else 1)
    if not 0 <= args.p_min <= args.p_max:
        parser.error("need 0 <= --p-min <= --p-max")

    field_filename = "incident_field.dat" if args.incident else "radiation_field.dat"
    if args.run_folder:
        field_filepath = os.path.join(args.run_folder, field_filename)
        if not os.path.exists(field_filepath):
            print(f"Error: '{field_filepath}' not found")
            sys.exit(1)
    else:
        field_filepath = find_latest_output_file(field_filename)
        print(f"No folder given; using latest run: {field_filepath}")
    run(field_filepath, args)


if __name__ == "__main__":
    main()
