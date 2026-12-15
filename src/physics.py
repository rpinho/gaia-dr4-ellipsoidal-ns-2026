"""Physical calculations for tidally distorted ellipsoidal binaries with compact companions.

Implements:
- Spectroscopic mass function f(M) from orbital period P and RV semi-amplitude K1
- Companion mass M2(M1, f_M, i) via Newton/Brent root-finding
- Eggleton (1983) effective Roche-lobe radius R_L / a
- Kepler's third law semi-major axis a(M1, M2, P)
- Morris & Naftilan (1993) / Gomel et al. (2021) ellipsoidal modulation amplitude prediction
- Harmonic decomposition of phase-folded light curves (f_orb, 2*f_orb, 3*f_orb) and eclipse diagnostics
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Tuple

import numpy as np
from scipy.optimize import brentq

# Physical constants (IAU / CODATA)
G_SI = 6.67430e-11          # m^3 kg^-1 s^-2
M_SUN_KG = 1.98847e30       # kg
R_SUN_M = 6.957e8           # m
DAY_S = 86400.0             # s
KM_S_TO_M_S = 1000.0


def mass_function_msun(period_days: float, k1_km_s: float, ecc: float = 0.0) -> float:
    """Compute binary spectroscopic mass function f(M) in solar masses.

    f(M) = (P * K1^3) / (2 * pi * G) * (1 - e^2)^(3/2)
    """
    if period_days <= 0 or k1_km_s < 0 or not (0.0 <= ecc < 1.0):
        raise ValueError(f"Invalid orbital parameters: P={period_days}, K1={k1_km_s}, e={ecc}")
    p_s = period_days * DAY_S
    k1_ms = k1_km_s * KM_S_TO_M_S
    f_kg = (p_s * (k1_ms ** 3) / (2.0 * math.pi * G_SI)) * ((1.0 - ecc ** 2) ** 1.5)
    return f_kg / M_SUN_KG


def solve_companion_mass(m1_msun: float, f_m_msun: float, inc_deg: float = 90.0) -> float:
    """Solve for companion mass M2 (in M_sun) given M1, f(M), and inclination i (deg).

    Solves: M2^3 * sin^3(i) / (M1 + M2)^2 = f_M
    """
    if m1_msun <= 0 or f_m_msun <= 0:
        raise ValueError(f"Invalid masses: M1={m1_msun}, f_M={f_m_msun}")
    sin_i = math.sin(math.radians(inc_deg))
    if sin_i <= 0:
        raise ValueError(f"Inclination must be in (0, 180) deg, got {inc_deg}")

    def residual(m2: float) -> float:
        return (m2 ** 3) * (sin_i ** 3) / ((m1_msun + m2) ** 2) - f_m_msun

    # Bracket root
    lo = 1e-6
    hi = max(10.0, f_m_msun / (sin_i ** 3) * 4.0 + 2.0 * m1_msun)
    while residual(hi) < 0:
        hi *= 2.0
    return float(brentq(residual, lo, hi, xtol=1e-9))


def semi_major_axis_rsun(m1_msun: float, m2_msun: float, period_days: float) -> float:
    """Kepler's third law orbital separation a in solar radii."""
    if m1_msun <= 0 or m2_msun <= 0 or period_days <= 0:
        raise ValueError("Masses and period must be positive.")
    p_s = period_days * DAY_S
    m_tot_kg = (m1_msun + m2_msun) * M_SUN_KG
    a_m = (G_SI * m_tot_kg * (p_s ** 2) / (4.0 * math.pi ** 2)) ** (1.0 / 3.0)
    return a_m / R_SUN_M


def eggleton_roche_lobe_fraction(q_inv: float) -> float:
    """Eggleton (1983) effective Roche lobe radius R_L1 / a for star 1.

    Parameters
    ----------
    q_inv : float
        Mass ratio M1 / M2 (donor mass / companion mass).
    """
    if q_inv <= 0:
        raise ValueError(f"q_inv = M1/M2 must be > 0, got {q_inv}")
    c = q_inv ** (1.0 / 3.0)
    c2 = c * c
    return 0.49 * c2 / (0.6 * c2 + math.log(1.0 + c))


def roche_filling_factor(
    r1_rsun: float, m1_msun: float, m2_msun: float, period_days: float
) -> Tuple[float, float, float]:
    """Compute Roche-lobe filling factor f_fill = R1 / R_L1.

    Returns (f_fill, r_l1_rsun, a_rsun).
    """
    a_rsun = semi_major_axis_rsun(m1_msun, m2_msun, period_days)
    r_l1_rsun = a_rsun * eggleton_roche_lobe_fraction(m1_msun / m2_msun)
    return r1_rsun / r_l1_rsun, r_l1_rsun, a_rsun


def morris_naftilan_a2(
    m1_msun: float,
    m2_msun: float,
    r1_rsun: float,
    period_days: float,
    inc_deg: float,
    u_ld: float = 0.45,
    tau_gd: float = 0.35,
) -> float:
    """Leading-order Morris & Naftilan (1993) ellipsoidal semi-amplitude A2 (fractional flux).

    A2 = 0.15 * (15 + u) * (1 + tau) / (3 - u) * (M2 / M1) * (R1 / a)^3 * sin^2(i)
    """
    a_rsun = semi_major_axis_rsun(m1_msun, m2_msun, period_days)
    alpha_2 = 0.15 * (15.0 + u_ld) * (1.0 + tau_gd) / (3.0 - u_ld)
    q = m2_msun / m1_msun
    sin_i = math.sin(math.radians(inc_deg))
    return alpha_2 * q * ((r1_rsun / a_rsun) ** 3) * (sin_i ** 2)


@dataclass
class HarmonicFitResult:
    """Summary of multi-harmonic Fourier fit to a phase-folded light curve."""
    c0: float
    a1: float
    phi1: float
    a2: float
    phi2: float
    a3: float
    phi3: float
    a4: float
    rms_raw: float
    rms_resid: float
    r2_model: float
    a2_to_a1_ratio: float
    a2_snr: float
    minima_asymmetry: float
    peak_to_peak_pct: float
    has_sharp_eclipse: bool
    max_neg_resid_sigma: float


def fit_ellipsoidal_harmonics(
    phase: np.ndarray, flux_norm: np.ndarray, flux_err: np.ndarray | None = None
) -> HarmonicFitResult:
    """Fit 4-harmonic Fourier series at orbital phase phi in [0, 1):

    F(phi) = c0 + sum_{k=1..4} [c_k cos(2*pi*k*phi) + s_k sin(2*pi*k*phi)]

    For a classic ellipsoidal variable:
    - Dominant term is k=2 (P_orb / 2 double-peaked modulation), so A2 >> A1 and A2 >> A4.
    - Gravity darkening / Doppler beaming introduces small k=1 (A1) and k=3 (A3) terms,
      causing unequal minima (phi=0 vs phi=0.5) and slightly asymmetric maxima.
    - Deep eclipses produce strong high-order harmonics (A4/A2 large) and large negative residuals.
    """
    phase = np.asarray(phase, dtype=float)
    y = np.asarray(flux_norm, dtype=float)
    mask = np.isfinite(phase) & np.isfinite(y)
    phase = phase[mask]
    y = y[mask]

    if len(y) < 30:
        raise ValueError(f"Insufficient points for harmonic fit: {len(y)}")

    w = np.ones_like(y)
    if flux_err is not None:
        fe = np.asarray(flux_err, dtype=float)[mask]
        good_e = np.isfinite(fe) & (fe > 0)
        if np.all(good_e):
            w = 1.0 / fe

    # Design matrix: [1, cos(2pi*1*p), sin(2pi*1*p), ..., cos(2pi*4*p), sin(2pi*4*p)]
    cols = [np.ones_like(phase)]
    for k in (1, 2, 3, 4):
        ang = 2.0 * np.pi * k * phase
        cols.append(np.cos(ang))
        cols.append(np.sin(ang))
    X = np.column_stack(cols)

    # Weighted least squares
    Xw = X * w[:, None]
    yw = y * w
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    y_pred = X @ beta
    resid = y - y_pred

    c0 = float(beta[0])
    amps = {}
    phis = {}
    for k in (1, 2, 3, 4):
        ck = float(beta[2 * k - 1])
        sk = float(beta[2 * k])
        amps[k] = math.hypot(ck, sk)
        phis[k] = math.atan2(sk, ck)

    rms_raw = float(np.std(y))
    rms_resid = float(np.std(resid))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    ss_res = float(np.sum(resid ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0

    # Approximate SNR of A2 using residual scatter
    sigma_a2 = rms_resid * math.sqrt(2.0 / len(y))
    a2_snr = amps[2] / sigma_a2 if sigma_a2 > 0 else 0.0

    # Evaluate model on dense phase grid to inspect minima asymmetry & peak-to-peak
    grid = np.linspace(0.0, 1.0, 1000, endpoint=False)
    Xg = [np.ones_like(grid)]
    for k in (1, 2, 3, 4):
        ang = 2.0 * np.pi * k * grid
        Xg.append(np.cos(ang))
        Xg.append(np.sin(ang))
    yg = np.column_stack(Xg) @ beta
    p2p_pct = float((np.max(yg) - np.min(yg)) * 100.0)

    # Find two minima in [0, 0.5) and [0.5, 1.0) shifted relative to deepest minimum
    idx_min1 = int(np.argmin(yg))
    phi_min1 = grid[idx_min1]
    # Opposite half-orbit window around phi_min1 + 0.5
    dphi = np.abs(((grid - (phi_min1 + 0.5) + 0.5) % 1.0) - 0.5)
    opp_mask = dphi < 0.15
    min1_val = float(yg[idx_min1])
    min2_val = float(np.min(yg[opp_mask]))
    max_val = float(np.max(yg))
    depth1 = max_val - min1_val
    depth2 = max_val - min2_val
    minima_asym = abs(depth1 - depth2) / max(depth1, 1e-9)

    # Eclipse test: check binned residuals (50 phase bins) for sharp negative dips
    bins = np.linspace(0.0, 1.0, 51)
    bin_idx = np.digitize(phase, bins) - 1
    bin_resids = []
    for b in range(50):
        m = bin_idx == b
        if np.sum(m) >= 3:
            bin_resids.append(float(np.median(resid[m])))
    bin_resids_arr = np.array(bin_resids) if bin_resids else np.array([0.0])
    mad_bin = float(np.median(np.abs(bin_resids_arr - np.median(bin_resids_arr)))) * 1.4826
    max_neg_sigma = float(-np.min(bin_resids_arr) / max(mad_bin, 1e-6))
    # Sharp eclipse if A4/A2 > 0.35 or extreme narrow negative binned residual (> 6 sigma & > 0.5% dip)
    has_sharp_eclipse = bool((amps[4] / max(amps[2], 1e-9) > 0.35) or (max_neg_sigma > 8.0 and -np.min(bin_resids_arr) > 0.005))

    return HarmonicFitResult(
        c0=c0,
        a1=amps[1],
        phi1=phis[1],
        a2=amps[2],
        phi2=phis[2],
        a3=amps[3],
        phi3=phis[3],
        a4=amps[4],
        rms_raw=rms_raw,
        rms_resid=rms_resid,
        r2_model=r2,
        a2_to_a1_ratio=amps[2] / max(amps[1], 1e-9),
        a2_snr=a2_snr,
        minima_asymmetry=minima_asym,
        peak_to_peak_pct=p2p_pct,
        has_sharp_eclipse=has_sharp_eclipse,
        max_neg_resid_sigma=max_neg_sigma,
    )
