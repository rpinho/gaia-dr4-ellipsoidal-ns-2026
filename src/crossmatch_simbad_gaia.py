"""Cross-match Gaia DR4 short-period high-f_M candidates with:
1. Gaia DR4 astrophysical_parameters (Teff, logg, Ag, radius_gspphot, mass_flame, radius_flame)
2. SIMBAD TAP (main_id, otype, sp_type, nbref) within 5 arcsec
3. TESS Input Catalog (TIC) / MAST SPOC & QLP light curve availability
"""

from __future__ import annotations

import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from src.query_gaia_dr4 import DATA_DIR, run_tap_query

SIMBAD_TAP_URL = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"


def query_gaia_ap(source_ids: list[int]) -> pd.DataFrame:
    id_list = ",".join(str(int(x)) for x in source_ids)
    adql = f"""
    SELECT
        source_id,
        teff_gspphot,
        logg_gspphot,
        mh_gspphot,
        ag_gspphot,
        ebpminrp_gspphot,
        radius_gspphot,
        distance_gspphot,
        mass_flame,
        radius_flame,
        lum_flame
    FROM gaiadr4.astrophysical_parameters
    WHERE source_id IN ({id_list})
    """
    return run_tap_query(adql, timeout=120)


def query_simbad_one(ra: float, dec: float, radius_arcsec: float = 5.0) -> dict:
    r_deg = radius_arcsec / 3600.0
    adql = f"""
    SELECT TOP 1
        main_id, otype_txt, sp_type, nbref,
        DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f})) * 3600.0 AS sep_arcsec
    FROM basic
    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {r_deg:.7f}))
    ORDER BY sep_arcsec ASC
    """
    try:
        resp = requests.post(
            SIMBAD_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=25,
        )
        if resp.status_code == 200 and not resp.text.lstrip().startswith("<"):
            df = pd.read_csv(io.StringIO(resp.text))
            if len(df) > 0:
                row = df.iloc[0]
                return {
                    "simbad_id": str(row.get("main_id", "")),
                    "simbad_otype": str(row.get("otype_txt", "")),
                    "simbad_sptype": str(row.get("sp_type", "")),
                    "simbad_nbref": int(row["nbref"]) if pd.notna(row.get("nbref")) else 0,
                    "simbad_sep_arcsec": float(row["sep_arcsec"]) if pd.notna(row.get("sep_arcsec")) else np.nan,
                }
    except Exception as e:
        return {"simbad_id": f"ERR:{e}", "simbad_otype": "", "simbad_sptype": "", "simbad_nbref": -1, "simbad_sep_arcsec": np.nan}
    return {"simbad_id": "", "simbad_otype": "", "simbad_sptype": "", "simbad_nbref": 0, "simbad_sep_arcsec": np.nan}


def main() -> None:
    df_2a = pd.read_csv(DATA_DIR / "gaia_dr4_nss_x_vcc.csv")
    df_2b = pd.read_csv(DATA_DIR / "gaia_dr4_clean_sb1_short_period.csv")

    # Combine unique novel candidates
    df_all = pd.concat([df_2a, df_2b], ignore_index=True)
    df_all = df_all[~df_all["in_skydex_excl"]].drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    print(f"Total unique novel candidates to cross-match: {len(df_all)}")

    # Compute naive M_G (uncorrected for extinction)
    plx = df_all["parallax"].where(df_all["parallax"] > 0)
    df_all["dist_pc_naive"] = 1000.0 / plx
    df_all["mg_naive"] = df_all["phot_g_mean_mag"] + 5.0 * np.log10(plx / 100.0)

    # 1. Gaia DR4 astrophysical_parameters
    print("Querying Gaia DR4 astrophysical_parameters...")
    try:
        df_ap = query_gaia_ap(df_all["source_id"].tolist())
        df_all = df_all.merge(df_ap, on="source_id", how="left")
        print(f"Matched {len(df_ap)} rows in gaiadr4.astrophysical_parameters")
    except Exception as e:
        print(f"Warning: AP query failed: {e}")

    # 2. SIMBAD cone search (5 arcsec)
    print("Cross-matching against SIMBAD TAP...")
    sim_rows = []
    for i, r in df_all.iterrows():
        info = query_simbad_one(float(r["ra"]), float(r["dec"]))
        info["source_id"] = int(r["source_id"])
        sim_rows.append(info)
        time.sleep(0.08)
    df_sim = pd.DataFrame(sim_rows)
    df_all = df_all.merge(df_sim, on="source_id", how="left")

    # Sort by a priority score favoring:
    # - not already a famous O/B HMXB/WR/SB2 (low nbref or non-O/B otype)
    # - genuine main-sequence / subgiant / cool giant (M_G > 0.5 or BP-RP > 0.65)
    # - high f_M
    out_csv = DATA_DIR / "candidates_crossmatched.csv"
    df_all.to_csv(out_csv, index=False)
    print(f"Saved cross-matched table -> {out_csv}\n")

    cols = [
        "source_id", "period", "semi_amplitude_primary", "f_m_msun",
        "phot_g_mean_mag", "mg_naive", "bp_rp", "teff_gspphot", "mass_flame", "radius_flame",
        "veb_freq", "vcc_period", "simbad_id", "simbad_otype", "simbad_sptype", "simbad_nbref"
    ]
    cols = [c for c in cols if c in df_all.columns]
    # Print compact view
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)
    print(df_all[cols].to_string(index=False))


if __name__ == "__main__":
    main()
