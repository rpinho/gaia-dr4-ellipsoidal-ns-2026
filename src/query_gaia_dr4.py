"""Query live ESA Gaia DR4 TAP for short-period high-mass-function SB1/SB1C binaries
and cross-check with vari_compact_companion and vari_eclipsing_binary.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests

TAP_SYNC_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
DATA_DIR = Path(__file__).resolve().parent.parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def run_tap_query(adql: str, timeout: int = 180) -> pd.DataFrame:
    resp = requests.post(
        TAP_SYNC_URL,
        data={
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": adql,
        },
        timeout=timeout,
    )
    if resp.status_code != 200:
        raise RuntimeError(f"TAP HTTP {resp.status_code}:\n{resp.text[-1500:]}")
    text = resp.text
    if text.lstrip().startswith("<"):
        raise RuntimeError(f"TAP query returned XML/error:\n{text[-1500:]}")
    return pd.read_csv(io.StringIO(text))


def main() -> None:
    # Query 1: Short-period (0.2 - 10 d) SB1/SB1C/AstroSpectroSB1 orbits with high P*K1^3 or K1 >= 100 km/s
    # Note: 1.036149e-7 * P * K1^3 >= 0.25  <=>  P * K1^3 >= 2.4128e6
    adql_sb1 = """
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
        g.radial_velocity,
        g.radial_velocity_error,
        vcc.period AS vcc_period,
        vcc.mod_min_mass_ratio AS vcc_qmin,
        vcc.alpha AS vcc_alpha,
        veb.frequency AS veb_freq
    FROM gaiadr4.nss_two_body_orbit AS n
    JOIN gaiadr4.gaia_source AS g ON n.source_id = g.source_id
    LEFT OUTER JOIN gaiadr4.vari_compact_companion AS vcc ON n.source_id = vcc.source_id
    LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS veb ON n.source_id = veb.source_id
    WHERE n.solution_type IN ('SB1', 'SB1C', 'AstroSpectroSB1', 'Orbital')
      AND n.period BETWEEN 0.2 AND 10.0
      AND n.semi_amplitude_primary IS NOT NULL
      AND (
          (n.period * n.semi_amplitude_primary * n.semi_amplitude_primary * n.semi_amplitude_primary) >= 2412780.0
          OR n.semi_amplitude_primary >= 100.0
      )
    ORDER BY f_m_circ_msun DESC
    """
    print("Running Gaia DR4 TAP Query 1 (short-period high-f_M SB1/SB1C/AstroSpectroSB1)...")
    df = run_tap_query(adql_sb1, timeout=180)
    ecc = df["eccentricity"].fillna(0.0).clip(0.0, 0.999)
    df["f_m_msun"] = df["f_m_circ_msun"] * np.power(1.0 - ecc ** 2, 1.5)
    df = df.sort_values("f_m_msun", ascending=False).reset_index(drop=True)

    out_csv = DATA_DIR / "gaia_dr4_short_period_high_fm.csv"
    df.to_csv(out_csv, index=False)
    print(f"Retrieved {len(df)} rows -> {out_csv}")
    if len(df) > 0:
        print("\nSolution type breakdown:")
        print(df["solution_type"].value_counts().to_string())
        print("\nOverlap with vari_compact_companion:", int(df["vcc_period"].notna().sum()))
        print("Overlap with vari_eclipsing_binary:", int(df["veb_freq"].notna().sum()))

        excl_path = DATA_DIR / "skydex_excluded_source_ids.json"
        excl = set(json.loads(excl_path.read_text())) if excl_path.exists() else set()
        df["in_skydex_excl"] = df["source_id"].isin(excl)
        print("Already in Skydex exclusion list:", int(df["in_skydex_excl"].sum()))

        # Novel candidates with P <= 5.5 d, f_M >= 0.25 Msun, good RV count >= 10
        novel = df[
            (~df["in_skydex_excl"])
            & (df["period"] <= 5.5)
            & (df["f_m_msun"] >= 0.25)
            & (df["rv_n_good_obs_primary"].fillna(0) >= 10)
        ].copy()
        print(f"\nNovel candidates (P <= 5.5d, f_M >= 0.25, N_rv >= 10): {len(novel)}")
        cols = [
            "source_id", "solution_type", "period", "semi_amplitude_primary",
            "eccentricity", "f_m_msun", "phot_g_mean_mag", "bp_rp",
            "parallax", "ruwe", "rv_n_good_obs_primary", "vcc_period", "veb_freq"
        ]
        print(novel[cols].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
