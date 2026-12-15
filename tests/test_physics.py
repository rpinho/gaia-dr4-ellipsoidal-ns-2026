"""Unit tests for ellipsoidal binary physics and harmonic decomposition."""

import math
import numpy as np
import pytest

from src.physics import (
    eggleton_roche_lobe_fraction,
    fit_ellipsoidal_harmonics,
    mass_function_msun,
    morris_naftilan_a2,
    roche_filling_factor,
    semi_major_axis_rsun,
    solve_companion_mass,
)


def test_mass_function_known_binary():
    # P = 1.0 d, K1 = 100 km/s, e = 0 -> f(M) = 0.1036149 Msun
    fm = mass_function_msun(1.0, 100.0, 0.0)
    assert math.isclose(fm, 0.1036149, rel_tol=1e-4)

    # Eccentricity reduces f(M) by (1 - e^2)^(3/2)
    fm_ecc = mass_function_msun(1.0, 100.0, 0.5)
    assert math.isclose(fm_ecc, fm * (0.75 ** 1.5), rel_tol=1e-6)


def test_solve_companion_mass_roundtrip():
    m1 = 1.2
    m2_true = 2.5
    inc = 60.0
    sin_i = math.sin(math.radians(inc))
    fm = (m2_true ** 3) * (sin_i ** 3) / ((m1 + m2_true) ** 2)
    m2_est = solve_companion_mass(m1, fm, inc)
    assert math.isclose(m2_est, m2_true, rel_tol=1e-6)


def test_eggleton_equal_mass():
    # At q = M1/M2 = 1, Eggleton gives R_L / a = 0.49 / (0.6 + ln(2)) ~ 0.3789
    rl_a = eggleton_roche_lobe_fraction(1.0)
    assert math.isclose(rl_a, 0.49 / (0.6 + math.log(2.0)), rel_tol=1e-6)


def test_kepler_earth_sun():
    # 1 Msun + ~0, P = 365.256 d -> a ~ 215.03 R_sun (1 AU)
    a = semi_major_axis_rsun(1.0, 3e-6, 365.256)
    assert math.isclose(a, 215.03, rel_tol=1e-3)


def test_roche_filling_and_morris_naftilan():
    f_fill, r_l1, a_rsun = roche_filling_factor(1.5, 1.0, 1.5, 1.0)
    assert a_rsun > 4.0
    assert 0.5 < f_fill < 1.0
    a2 = morris_naftilan_a2(1.0, 1.5, 1.5, 1.0, inc_deg=65.0)
    assert 0.01 < a2 < 0.20


def test_harmonic_fit_pure_ellipsoidal():
    rng = np.random.default_rng(42)
    phase = np.linspace(0.0, 1.0, 500, endpoint=False)
    # Classic ellipsoidal: dominant -A2*cos(4*pi*phi) plus small gravity darkening A1, A3
    flux = (
        1.0
        - 0.04 * np.cos(4.0 * np.pi * phase)
        - 0.004 * np.cos(2.0 * np.pi * phase)
        - 0.003 * np.cos(6.0 * np.pi * phase)
        + rng.normal(0.0, 0.001, size=phase.shape)
    )
    res = fit_ellipsoidal_harmonics(phase, flux)
    assert math.isclose(res.a2, 0.04, abs_tol=0.002)
    assert res.a2_to_a1_ratio > 5.0
    assert res.a2_snr > 50.0
    assert not res.has_sharp_eclipse
    assert res.minima_asymmetry > 0.05


def test_harmonic_fit_detects_sharp_eclipse():
    phase = np.linspace(0.0, 1.0, 1000, endpoint=False)
    flux = 1.0 - 0.01 * np.cos(4.0 * np.pi * phase)
    # Inject a sharp 15% primary eclipse around phase 0.0
    eclipse = np.abs(((phase + 0.5) % 1.0) - 0.5) < 0.025
    flux[eclipse] -= 0.15
    res = fit_ellipsoidal_harmonics(phase, flux)
    assert res.has_sharp_eclipse
