"""Pull full MAST TIC v8.2 SED/extinction parameters for all 6 survivors,
and run a multi-sector TESS amplitude & phase-stability test (ruling out starspot drift)
for the top novel ellipsoidal candidates.
"""

from __future__ import annotations

import math
import warnings
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astroquery.mast import Catalogs, Observations

from src.fetch_tess_and_fit import LC_DIR, load_tess_fits
from src.physics import fit_ellipsoidal_harmonics
from src.query_gaia_dr4 import DATA_DIR

warnings.filterwarnings("ignore")
GAIA_TO_BTJD_OFFSET = 2455197.5 - 2457000.0


def fetch_tic_sed(ra: float, dec: float, sid: int) -> dict:
    coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    cat = Catalogs.query_region(coord, radius=5.0 * u.arcsec, catalog="TIC")
    cat_df = cat.to_pandas()
    g_match = cat_df[cat_df["GAIA"].astype(str) == str(sid)]
    best = g_match.iloc[0] if len(g_match) > 0 else cat_df.iloc[0]
    keys = ["ID", "TYC", "TWOMASS", "Bmag", "Vmag", "Tmag", "Jmag", "Hmag", "Kmag", "W1mag", "W2mag", "ebv", "lumclass", "Teff", "logg", "rad", "mass", "d", "contratio"]
    out = {"source_id": sid}
    for k in keys:
        out[f"tic_{k}"] = best[k] if k in best.index else np.nan
    return out


def multisector_stability(row: pd.Series, max_sectors: int = 3) -> list[dict]:
    sid = int(row["source_id"])
    tic = str(int(row["tic_id"]))
    ra, dec = float(row["ra"]), float(row["dec"])
    period = float(row["period"])
    t_p_btjd = float(row["t_periastron"]) + GAIA_TO_BTJD_OFFSET

    coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    obs = Observations.query_region(coord, radius=5.0 * u.arcsec)
    obs_df = obs.to_pandas()
    mask = (
        obs_df["provenance_name"].isin(["SPOC", "TESS-SPOC", "QLP"])
        & (obs_df["dataproduct_type"] == "timeseries")
        & obs_df["target_name"].astype(str).str.contains(tic, regex=False)
    )
    obs_df = obs_df[mask].copy()
    if len(obs_df) == 0:
        return []

    # Deduplicate by sequence_number (sector), preferring SPOC > TESS-SPOC > QLP
    prov_rank = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}
    obs_df["pr"] = obs_df["provenance_name"].map(lambda x: prov_rank.get(str(x), 9))
    obs_df = obs_df.sort_values(["sequence_number", "pr"]).drop_duplicates(subset=["sequence_number"])
    obs_df = obs_df.sort_values("t_min").reset_index(drop=True)

    # Pick earliest, middle, latest sectors
    if len(obs_df) > max_sectors:
        idxs = np.linspace(0, len(obs_df) - 1, max_sectors, dtype=int)
        obs_sel = obs_df.iloc[idxs]
    else:
        obs_sel = obs_df

    sector_stats = []
    for _, orow in obs_sel.iterrows():
        sec = int(orow["sequence_number"]) if pd.notna(orow["sequence_number"]) else -1
        prov = str(orow["provenance_name"])
        try:
            prods = Observations.get_product_list(obs[obs["obsid"] == orow["obsid"]])
            lc_mask = [
                (str(fn).endswith("_lc.fits") or str(fn).endswith("_llc.fits") or "lc.fits" in str(fn))
                and not str(fn).endswith("_dvt.fits")
                for fn in prods["productFilename"]
            ]
            lc_prods = prods[lc_mask]
            if len(lc_prods) == 0:
                continue
            manifest = Observations.download_products(lc_prods[:1], download_dir=str(LC_DIR), cache=True, mrp_only=False)
            lpath = str(manifest["Local Path"][0])
            time, flux_norm, flux_err = load_tess_fits(lpath)
            phase = ((time - t_p_btjd) / period) % 1.0
            hfit = fit_ellipsoidal_harmonics(phase, flux_norm, flux_err)
            phi_min = ((hfit.phi2 + math.pi) / (4.0 * math.pi)) % 0.5
            sector_stats.append({
                "source_id": sid,
                "tic_id": tic,
                "sector": sec,
                "prov": prov,
                "t_med_btjd": float(np.median(time)),
                "n_pts": len(time),
                "a2_pct": hfit.a2 * 100.0,
                "a1_pct": hfit.a1 * 100.0,
                "a2_snr": hfit.a2_snr,
                "phi_min": phi_min,
                "minima_asym": hfit.minima_asymmetry,
                "r2": hfit.r2_model,
                "has_sharp_eclipse": hfit.has_sharp_eclipse,
                "lc_path": lpath,
            })
        except Exception as e:
            print(f"  Sector {sec} err: {e}")
    return sector_stats


def main() -> None:
    df = pd.read_csv(DATA_DIR / "survivors_full_vetted.csv")

    print("=== TIC v8.2 SED & EXTINCTION ===")
    sed_rows = []
    for _, r in df.iterrows():
        s = fetch_tic_sed(float(r["ra"]), float(r["dec"]), int(r["source_id"]))
        sed_rows.append(s)
        print(
            f"Gaia {s['source_id']} | TIC {s['tic_ID']} | TYC={s['tic_TYC']} | 2MASS={s['tic_TWOMASS']} | "
            f"V={s['tic_Vmag']}, J={s['tic_Jmag']}, K={s['tic_Kmag']}, W1={s['tic_W1mag']}, W2={s['tic_W2mag']} | "
            f"E(B-V)={s['tic_ebv']} | lum={s['tic_lumclass']} | Teff={s['tic_Teff']} | R={s['tic_rad']} | M={s['tic_mass']}"
        )
    sed_df = pd.DataFrame(sed_rows)
    sed_df.to_csv(DATA_DIR / "survivors_tic_sed.csv", index=False)

    print("\n=== MULTI-SECTOR TESS STABILITY (TOP 4 NOVEL CANDIDATES) ===")
    novel_ids = [6474877573424271232, 2015106850361339648, 4257666505786601600, 757599245666062720]
    all_sec = []
    for _, r in df[df["source_id"].isin(novel_ids)].iterrows():
        sid = int(r["source_id"])
        print(f"\nGaia DR4 {sid} (TIC {int(r['tic_id'])}) P={r['period']:.5f} d:")
        stats = multisector_stability(r, max_sectors=3)
        for st in stats:
            print(f"  Sector {st['sector']:3d} ({st['prov']:9s}, BTJD={st['t_med_btjd']:.1f}, N={st['n_pts']:5d}): A2={st['a2_pct']:.3f}% (SNR={st['a2_snr']:.1f}), A1={st['a1_pct']:.3f}%, phi_min={st['phi_min']:.4f}, asym={st['minima_asym']:.3f}, R2={st['r2']:.3f}, ECL={st['has_sharp_eclipse']}")
        all_sec.extend(stats)
    pd.DataFrame(all_sec).to_csv(DATA_DIR / "multisector_stability.csv", index=False)
    print("\nSaved -> data/multisector_stability.csv")


if __name__ == "__main__":
    main()
