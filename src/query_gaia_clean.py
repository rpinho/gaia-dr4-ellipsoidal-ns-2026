"""Targeted clean Gaia DR4 TAP queries for ellipsoidal dark-companion candidates:
- Query 2A: Direct NSS (SB1/SB1C/AstroSpectroSB1) x vari_compact_companion intersection
- Query 2B: Clean, high-significance, near-circular short-period SB1/SB1C (P=0.2-5.5 d, f_M >= 0.25, N_rv >= 20, G <= 14.5, BP-RP >= 0.5)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.query_gaia_dr4 import DATA_DIR, run_tap_query


def main() -> None:
    excl_path = DATA_DIR / "skydex_excluded_source_ids.json"
    excl = set(json.loads(excl_path.read_text())) if excl_path.exists() else set()

    # Query 2A: NSS x vari_compact_companion (all periods 0.2 - 10 d, f_M >= 0.15)
    adql_2a = """
    SELECT TOP 500
        n.source_id,
        n.solution_type,
        n.period,
        n.period_error,
        n.semi_amplitude_primary,
        n.semi_amplitude_primary_error,
        n.eccentricity,
        n.eccentricity_error,
        n.t_periastron,
        n.arg_periastron,
        n.center_of_mass_velocity,
        n.significance,
        n.gof,
        n.rv_n_good_obs_primary,
        n.conf_spectro_period,
        (1.036149e-7 * n.period * n.semi_amplitude_primary * n.semi_amplitude_primary * n.semi_amplitude_primary) AS f_m_circ_msun,
        g.ra,
        g.dec,
        g.parallax,
        g.parallax_error,
        g.ruwe,
        g.phot_g_mean_mag,
        g.bp_rp,
        vcc.period AS vcc_period,
        vcc.period_error AS vcc_period_error,
        vcc.mod_min_mass_ratio AS vcc_qmin,
        vcc.mod_min_mass_ratio_one_sigma AS vcc_qmin_1sig,
        vcc.alpha AS vcc_alpha,
        veb.frequency AS veb_freq
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.vari_compact_companion AS vcc ON n.source_id = vcc.source_id
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS veb ON n.source_id = veb.source_id
    WHERE n.solution_type IN ('SB1', 'SB1C', 'AstroSpectroSB1', 'Orbital')
      AND n.period BETWEEN 0.2 AND 10.0
      AND n.semi_amplitude_primary IS NOT NULL
      AND (n.period * n.semi_amplitude_primary * n.semi_amplitude_primary * n.semi_amplitude_primary) >= 1447668.0
    ORDER BY f_m_circ_msun DESC
    """
    print("=== Query 2A: NSS x vari_compact_companion (P=0.2-10 d, f_M_circ >= 0.15) ===")
    df_2a = run_tap_query(adql_2a, timeout=180)
    ecc_2a = df_2a["eccentricity"].fillna(0.0).clip(0.0, 0.999)
    df_2a["f_m_msun"] = df_2a["f_m_circ_msun"] * np.power(1.0 - ecc_2a ** 2, 1.5)
    df_2a["in_skydex_excl"] = df_2a["source_id"].isin(excl)
    df_2a["p_ratio_vcc"] = df_2a["period"] / df_2a["vcc_period"]
    df_2a.to_csv(DATA_DIR / "gaia_dr4_nss_x_vcc.csv", index=False)
    print(f"Retrieved {len(df_2a)} rows ({int(df_2a['in_skydex_excl'].sum())} in Skydex excl)")
    cols_2a = [
        "source_id", "solution_type", "period", "vcc_period", "p_ratio_vcc",
        "semi_amplitude_primary", "eccentricity", "f_m_msun", "phot_g_mean_mag",
        "bp_rp", "parallax", "ruwe", "rv_n_good_obs_primary", "significance",
        "vcc_qmin", "veb_freq", "in_skydex_excl"
    ]
    if len(df_2a) > 0:
        print(df_2a[cols_2a].to_string(index=False))

    # Query 2B: Clean high-significance near-circular SB1/SB1C (G <= 14.5, N_rv >= 20, sig >= 20, BP-RP >= 0.5, f_M >= 0.25)
    adql_2b = """
    SELECT TOP 500
        n.source_id,
        n.solution_type,
        n.period,
        n.period_error,
        n.semi_amplitude_primary,
        n.semi_amplitude_primary_error,
        n.eccentricity,
        n.eccentricity_error,
        n.t_periastron,
        n.arg_periastron,
        n.center_of_mass_velocity,
        n.significance,
        n.gof,
        n.rv_n_good_obs_primary,
        n.conf_spectro_period,
        (1.036149e-7 * n.period * n.semi_amplitude_primary * n.semi_amplitude_primary * n.semi_amplitude_primary) AS f_m_circ_msun,
        g.ra,
        g.dec,
        g.parallax,
        g.parallax_error,
        g.ruwe,
        g.phot_g_mean_mag,
        g.bp_rp,
        vcc.period AS vcc_period,
        vcc.mod_min_mass_ratio AS vcc_qmin,
        veb.frequency AS veb_freq
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    LEFT OUTER JOIN gaiadr4.vari_compact_companion AS vcc ON n.source_id = vcc.source_id
    LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS veb ON n.source_id = veb.source_id
    WHERE n.solution_type IN ('SB1', 'SB1C', 'AstroSpectroSB1')
      AND n.period BETWEEN 0.2 AND 5.5
      AND n.semi_amplitude_primary IS NOT NULL
      AND (n.eccentricity IS NULL OR n.eccentricity < 0.15)
      AND n.rv_n_good_obs_primary >= 20
      AND n.significance >= 20.0
      AND g.phot_g_mean_mag <= 14.5
      AND g.bp_rp >= 0.5
      AND (n.period * n.semi_amplitude_primary * n.semi_amplitude_primary * n.semi_amplitude_primary) >= 2412780.0
    ORDER BY f_m_circ_msun DESC
    """
    print("\n=== Query 2B: Clean high-S/N near-circular SB1/SB1C (P=0.2-5.5 d, f_M >= 0.25, N_rv >= 20, G <= 14.5, BP-RP >= 0.5) ===")
    df_2b = run_tap_query(adql_2b, timeout=180)
    ecc_2b = df_2b["eccentricity"].fillna(0.0).clip(0.0, 0.999)
    df_2b["f_m_msun"] = df_2b["f_m_circ_msun"] * np.power(1.0 - ecc_2b ** 2, 1.5)
    df_2b["in_skydex_excl"] = df_2b["source_id"].isin(excl)
    df_2b = df_2b.sort_values("f_m_msun", ascending=False).reset_index(drop=True)
    df_2b.to_csv(DATA_DIR / "gaia_dr4_clean_sb1_short_period.csv", index=False)
    print(f"Retrieved {len(df_2b)} rows ({int(df_2b['in_skydex_excl'].sum())} in Skydex excl)")
    print("Solution types:", df_2b["solution_type"].value_counts().to_dict())
    novel_2b = df_2b[~df_2b["in_skydex_excl"]].copy()
    print(f"Novel (not in Skydex excl): {len(novel_2b)}")
    cols_2b = [
        "source_id", "solution_type", "period", "semi_amplitude_primary",
        "eccentricity", "f_m_msun", "phot_g_mean_mag", "bp_rp", "parallax",
        "ruwe", "rv_n_good_obs_primary", "significance", "gof", "vcc_period", "veb_freq"
    ]
    print(novel_2b[cols_2b].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
