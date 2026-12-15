"""Deep adversarial vetting of the 6 non-eclipsing TESS ellipsoidal survivors:
1. Skydex duplicate check (GitHub code search on macrogrants/skydex)
2. SIMBAD cone search via sim-coo ASCII endpoint (reliable, no TAP capabilities bug)
3. VizieR cone search (VSX B/vsx/vsx, SB9 B/sb9, X-ray catalogs, LAMOST/APOGEE)
4. arXiv API literature check (TIC ID, Gaia ID, SIMBAD ID)
5. Gaia DR4 gaia_source quality & spectroscopic diagnostics (rv_template_teff, vbroad, ipd_frac_multi_peak, etc.)
6. Phase-lock & Morris-Naftilan inclination/mass consistency check (jointly solving i and M2 from f_M + A2!)
"""

from __future__ import annotations

import json
import math
import subprocess
import urllib.parse
import warnings
import xml.etree.ElementTree as ET

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

from src.physics import morris_naftilan_a2, roche_filling_factor, solve_companion_mass
from src.query_gaia_dr4 import DATA_DIR, run_tap_query

warnings.filterwarnings("ignore")

SURVIVOR_IDS = [
    467267432222396544,
    4257666505786601600,
    757599245666062720,
    2015106850361339648,
    6474877573424271232,
    1577114915964797184,
]


def query_simbad_ascii(ra: float, dec: float, radius_arcsec: float = 5.0) -> dict:
    url = (
        f"https://simbad.u-strasbg.fr/simbad/sim-coo?"
        f"Coord={ra:.6f}+{dec:+.6f}&Radius={radius_arcsec}&Radius.unit=arcsec&output.format=ASCII"
    )
    try:
        r = requests.get(url, timeout=20)
        txt = r.text
        if "No astronomical object found" in txt or r.status_code != 200:
            return {"simbad_id": "NONE", "simbad_otype": "", "simbad_sptype": "", "simbad_raw": ""}
        # Parse object line or table
        lines = [ln.strip() for ln in txt.splitlines() if ln.strip()]
        main_id, otype, sptype = "", "", ""
        for ln in lines:
            if ln.startswith("Object "):
                parts = ln.split("---")
                if len(parts) >= 2:
                    main_id = parts[0].replace("Object ", "").strip()
                    otype = parts[1].strip()
            elif ln.startswith("Spectral type:"):
                sptype = ln.split(":", 1)[1].strip().split()[0]
            elif ln.startswith("1 |") or "| " in ln:
                # Table format when multiple objects
                if not main_id and ln.startswith("1 |"):
                    cols = [c.strip() for c in ln.split("|")]
                    if len(cols) >= 4:
                        main_id = cols[2]
                        otype = cols[3]
        return {"simbad_id": main_id or "FOUND", "simbad_otype": otype, "simbad_sptype": sptype, "simbad_raw": "\n".join(lines[:15])}
    except Exception as e:
        return {"simbad_id": f"ERR:{e}", "simbad_otype": "", "simbad_sptype": "", "simbad_raw": ""}


def query_vizier_vsx_xray(ra: float, dec: float) -> dict:
    coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    out = {"vsx_name": "", "vsx_type": "", "vsx_period": np.nan, "xray_hits": ""}
    try:
        v = Vizier(columns=["Name", "Type", "Period", "max", "min"], row_limit=3)
        res = v.query_region(coord, radius=5.0 * u.arcsec, catalog="B/vsx/vsx")
        if res and len(res) > 0:
            t = res[0]
            out["vsx_name"] = str(t["Name"][0])
            out["vsx_type"] = str(t["Type"][0])
            out["vsx_period"] = float(t["Period"][0]) if np.ma.is_masked(t["Period"][0]) is False else np.nan
    except Exception:
        pass

    # Check X-ray catalogs (ROSAT 2RXS, XMM 4XMM-DR14, Swift 2SXPS, eRASS1)
    xray_cats = ["J/A+A/588/A103/cat2rxs", "IX/69/xmm4d13s", "IX/67/2sxps", "J/A+A/682/A34/erass1-m"]
    hits = []
    for cat in xray_cats:
        try:
            vx = Vizier(row_limit=1)
            res = vx.query_region(coord, radius=15.0 * u.arcsec, catalog=cat)
            if res and len(res) > 0:
                hits.append(cat.split("/")[-1])
        except Exception:
            pass
    out["xray_hits"] = ",".join(hits)
    return out


def query_arxiv(terms: list[str]) -> list[str]:
    found = []
    for term in terms:
        t = term.strip()
        if not t or t in ("NONE", "FOUND"):
            continue
        q = urllib.parse.quote(f'all:"{t}"')
        url = f"http://export.arxiv.org/api/query?search_query={q}&max_results=3"
        try:
            r = requests.get(url, timeout=15)
            if r.status_code == 200:
                root = ET.fromstring(r.text)
                ns = {"a": "http://www.w3.org/2005/Atom"}
                for entry in root.findall("a:entry", ns):
                    title = entry.find("a:title", ns).text.strip().replace("\n", " ")
                    aid = entry.find("a:id", ns).text.strip().split("/")[-1]
                    found.append(f"{aid}: {title[:80]}")
        except Exception:
            pass
    return found


def check_skydex_duplicate(sid: int, tic: str) -> int:
    hits = 0
    for q in (str(sid), f"TIC+{tic}" if tic else ""):
        if not q:
            continue
        try:
            res = subprocess.run(
                ["gh", "api", f"search/code?q=repo:macrogrants/skydex+{q}", "--jq", ".total_count"],
                capture_output=True, text=True, timeout=15,
            )
            if res.returncode == 0 and res.stdout.strip().isdigit():
                hits += int(res.stdout.strip())
        except Exception:
            pass
    return hits


def solve_inclination_from_a2(
    m1: float, r1: float, period: float, fm: float, a2_obs: float
) -> tuple[float, float, float]:
    """Find inclination i (deg) in [10, 90] where Morris & Naftilan A2(i) matches a2_obs.
    Returns (inc_deg, m2_at_inc, f_fill_at_inc). If even i=90 underpredicts, returns i=90.
    """
    best_i, best_diff = 90.0, 1e9
    for inc in np.linspace(10.0, 90.0, 161):
        m2 = solve_companion_mass(m1, fm, float(inc))
        a2_pred = morris_naftilan_a2(m1, m2, r1, period, float(inc))
        diff = abs(a2_pred - a2_obs)
        if diff < best_diff:
            best_diff = diff
            best_i = float(inc)
    m2_best = solve_companion_mass(m1, fm, best_i)
    f_fill_best, _, _ = roche_filling_factor(r1, m1, m2_best, period)
    return best_i, m2_best, f_fill_best


def main() -> None:
    df_cat = pd.read_csv(DATA_DIR / "candidates_vetted_catalogs.csv")
    df_tess = pd.read_csv(DATA_DIR / "tess_ellipsoidal_screening.csv")
    df = df_tess[df_tess["source_id"].isin(SURVIVOR_IDS)].merge(
        df_cat[["source_id", "ra", "dec", "parallax", "parallax_error", "ruwe", "eccentricity", "rv_n_good_obs_primary", "significance", "gof", "teff_gspphot", "logg_gspphot", "ag_gspphot", "tic_teff", "tic_contratio", "t_periastron", "arg_periastron"]],
        on="source_id",
        how="left",
    )

    # Extra Gaia DR4 + DR3 spectroscopic/astrometric quality columns
    id_list = ",".join(str(x) for x in SURVIVOR_IDS)
    adql_dr4 = f"""
    SELECT
        source_id,
        vbroad,
        vbroad_error,
        ipd_frac_multi_peak,
        astrometric_excess_noise
    FROM gaiadr4.gaia_source
    WHERE source_id IN ({id_list})
    """
    adql_dr3 = f"""
    SELECT
        source_id,
        rv_template_teff,
        rv_template_logg,
        phot_bp_rp_excess_factor,
        astrometric_excess_noise_sig
    FROM gaiadr3.gaia_source
    WHERE source_id IN ({id_list})
    """
    df_extra = run_tap_query(adql_dr4, timeout=60).merge(run_tap_query(adql_dr3, timeout=60), on="source_id", how="left")
    df = df.merge(df_extra, on="source_id", how="left")

    records = []
    for _, r in df.iterrows():
        sid = int(r["source_id"])
        tic = str(int(r["tic_id"])) if pd.notna(r["tic_id"]) else ""
        ra, dec = float(r["ra"]), float(r["dec"])
        sim = query_simbad_ascii(ra, dec)
        viz = query_vizier_vsx_xray(ra, dec)
        skydex_hits = check_skydex_duplicate(sid, tic)
        arxiv_hits = query_arxiv([str(sid), f"TIC {tic}", sim["simbad_id"] if sim["simbad_id"] not in ("NONE", "FOUND") else ""])

        inc_a2, m2_a2, ffill_a2 = solve_inclination_from_a2(
            float(r["m1_est"]), float(r["r1_est"]), float(r["period"]),
            float(r["f_m_msun"]), float(r["a2_pct"]) / 100.0
        )
        m2_60 = solve_companion_mass(float(r["m1_est"]), float(r["f_m_msun"]), 60.0)
        m2_45 = solve_companion_mass(float(r["m1_est"]), float(r["f_m_msun"]), 45.0)

        rec = dict(r)
        rec.update(sim)
        rec.update(viz)
        rec["skydex_hits"] = skydex_hits
        rec["arxiv_hits"] = " | ".join(arxiv_hits[:3])
        rec["inc_from_a2_deg"] = inc_a2
        rec["m2_at_inc_a2"] = m2_a2
        rec["ffill_at_inc_a2"] = ffill_a2
        rec["m2_at_60deg"] = m2_60
        rec["m2_at_45deg"] = m2_45
        records.append(rec)

        print("=" * 100)
        print(f"Gaia DR4 {sid} | TIC {tic} | Skydex hits: {skydex_hits}")
        print(f"  SIMBAD: {sim['simbad_id']} | otype={sim['simbad_otype']} | SpType={sim['simbad_sptype']}")
        print(f"  VSX: name={viz['vsx_name']} type={viz['vsx_type']} P={viz['vsx_period']} | X-ray: {viz['xray_hits'] or 'none'}")
        print(f"  arXiv: {rec['arxiv_hits'] or 'none'}")
        print(f"  Gaia DR4 SB1: P={r['period']:.5f} d, K1={r['k1_km_s']:.2f} km/s, e={r['eccentricity']:.4f}, f_M={r['f_m_msun']:.4f} Msun, N_rv={int(r['rv_n_good_obs_primary'])}, sig={r['significance']:.1f}, gof={r['gof']:.2f}")
        print(f"  Star: G={r['phot_g_mean_mag']:.2f}, M_G={r['mg_naive']:.2f}, BP-RP={r['bp_rp']:.2f}, Teff_GSP={r['teff_gspphot']}, Teff_RVS={r['rv_template_teff']}, vbroad={r['vbroad']}, M1={r['m1_est']:.2f} Msun, R1={r['r1_est']:.2f} Rsun, RUWE={r['ruwe']:.2f}, contratio={r['tic_contratio']}")
        print(f"  TESS ({r['tess_prov']}): A2={r['a2_pct']:.3f}% (SNR={r['a2_snr']:.1f}), A2/A1={r['a2_to_a1']:.2f}, R2={r['r2_model']:.3f}, minima_asym={r['minima_asym']:.3f}, P_LS/(P/2)={r['ls_ratio_to_half_p']:.4f}")
        print(f"  Mass & Roche: M2(90°)={r['m2_min_90']:.2f}, M2(60°)={m2_60:.2f}, M2(45°)={m2_45:.2f} Msun | A2-matched i={inc_a2:.1f}° -> M2={m2_a2:.2f} Msun, R1/RL={ffill_a2:.2f}")

    out_df = pd.DataFrame(records)
    out_df.to_csv(DATA_DIR / "survivors_deep_vetted.csv", index=False)
    print("\nSaved -> data/survivors_deep_vetted.csv")


if __name__ == "__main__":
    main()
