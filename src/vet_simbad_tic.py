"""Cross-match cool/subgiant/giant Gaia DR4 high-f_M candidates (M_G >= 1.5 or in VCC)
with Gaia DR3 astrophysical_parameters, SIMBAD TAP, and MAST TIC v8.2.
"""

from __future__ import annotations

import io
import time
import warnings

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs

from src.query_gaia_dr4 import DATA_DIR, run_tap_query

warnings.filterwarnings("ignore")

SIMBAD_TAP_URL = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"


def query_gaiadr3_ap(source_ids: list[int]) -> pd.DataFrame:
    id_list = ",".join(str(int(x)) for x in source_ids)
    adql = f"""
    SELECT
        source_id,
        teff_gspphot,
        logg_gspphot,
        ag_gspphot,
        radius_gspphot,
        mass_flame,
        radius_flame,
        lum_flame
    FROM gaiadr3.astrophysical_parameters
    WHERE source_id IN ({id_list})
    """
    return run_tap_query(adql, timeout=120)


def query_simbad_tap(ra: float, dec: float, radius_arcsec: float = 5.0) -> dict:
    r_deg = radius_arcsec / 3600.0
    adql = f"""
    SELECT TOP 1
        main_id, otype, sp_type, nbref,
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
                    "simbad_otype": str(row.get("otype", "")),
                    "simbad_sptype": "" if pd.isna(row.get("sp_type")) else str(row.get("sp_type")),
                    "simbad_nbref": int(row["nbref"]) if pd.notna(row.get("nbref")) else 0,
                    "simbad_sep_arcsec": float(row["sep_arcsec"]) if pd.notna(row.get("sep_arcsec")) else np.nan,
                }
    except Exception as e:
        return {"simbad_id": f"ERR:{type(e).__name__}", "simbad_otype": "", "simbad_sptype": "", "simbad_nbref": -1, "simbad_sep_arcsec": np.nan}
    return {"simbad_id": "", "simbad_otype": "", "simbad_sptype": "", "simbad_nbref": 0, "simbad_sep_arcsec": np.nan}


def main() -> None:
    df = pd.read_csv(DATA_DIR / "candidates_crossmatched.csv")
    sub = df[(df["mg_naive"] >= 1.5) | (df["vcc_period"].notna())].copy()
    sub = sub.drop_duplicates(subset=["source_id"]).sort_values("f_m_msun", ascending=False).reset_index(drop=True)
    print(f"Selected {len(sub)} candidates (M_G >= 1.5 or in vari_compact_companion)")

    # 1. Gaia DR3 AP
    df_ap = query_gaiadr3_ap(sub["source_id"].tolist())
    sub = sub.merge(df_ap, on="source_id", how="left")
    print(f"Matched {len(df_ap)}/{len(sub)} in gaiadr3.astrophysical_parameters")

    # 2. SIMBAD TAP
    sim_rows = []
    for _, r in sub.iterrows():
        rec = query_simbad_tap(float(r["ra"]), float(r["dec"]))
        rec["source_id"] = int(r["source_id"])
        sim_rows.append(rec)
        time.sleep(0.05)
    sub = sub.drop(columns=[c for c in ["simbad_id", "simbad_otype", "simbad_sptype", "simbad_nbref", "simbad_sep_arcsec"] if c in sub.columns])
    sub = sub.merge(pd.DataFrame(sim_rows), on="source_id", how="left")

    # 3. MAST TIC v8.2
    tic_rows = []
    for _, r in sub.iterrows():
        coord = SkyCoord(ra=float(r["ra"]) * u.deg, dec=float(r["dec"]) * u.deg, frame="icrs")
        rec = {"source_id": int(r["source_id"]), "tic_id": "", "tic_tmag": np.nan, "tic_teff": np.nan, "tic_rad": np.nan, "tic_mass": np.nan, "tic_contratio": np.nan}
        try:
            cat = Catalogs.query_region(coord, radius=5.0 * u.arcsec, catalog="TIC")
            if cat is not None and len(cat) > 0:
                cat_df = cat.to_pandas()
                g_match = cat_df[cat_df["GAIA"].astype(str) == str(int(r["source_id"]))]
                best = g_match.iloc[0] if len(g_match) > 0 else cat_df.iloc[0]
                rec["tic_id"] = str(best["ID"])
                rec["tic_tmag"] = float(best["Tmag"]) if pd.notna(best["Tmag"]) else np.nan
                rec["tic_teff"] = float(best["Teff"]) if pd.notna(best["Teff"]) else np.nan
                rec["tic_rad"] = float(best["rad"]) if pd.notna(best["rad"]) else np.nan
                rec["tic_mass"] = float(best["mass"]) if pd.notna(best["mass"]) else np.nan
                rec["tic_contratio"] = float(best["contratio"]) if pd.notna(best["contratio"]) else np.nan
        except Exception:
            pass
        tic_rows.append(rec)
    sub = sub.merge(pd.DataFrame(tic_rows), on="source_id", how="left")

    out_csv = DATA_DIR / "candidates_vetted_catalogs.csv"
    sub.to_csv(out_csv, index=False)
    print(f"Saved -> {out_csv}\n")

    cols = [
        "source_id", "tic_id", "period", "semi_amplitude_primary", "f_m_msun",
        "phot_g_mean_mag", "mg_naive", "teff_gspphot", "mass_flame", "radius_flame",
        "tic_mass", "tic_rad", "veb_freq", "simbad_id", "simbad_otype", "simbad_sptype", "simbad_nbref"
    ]
    cols = [c for c in cols if c in sub.columns]
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 260)
    print(sub[cols].to_string(index=False))


if __name__ == "__main__":
    main()
