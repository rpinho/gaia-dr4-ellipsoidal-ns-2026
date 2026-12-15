"""Download live NASA TESS SPOC/TESS-SPOC/QLP light curves from MAST for all 27
Gaia DR4 short-period high-f_M candidates, phase-fold at the Gaia DR4 orbital period,
run Lomb-Scargle period verification, and fit 4-harmonic ellipsoidal models.
"""

from __future__ import annotations

import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.timeseries import LombScargle
from astroquery.mast import Observations

from src.physics import (
    fit_ellipsoidal_harmonics,
    morris_naftilan_a2,
    roche_filling_factor,
    solve_companion_mass,
)
from src.query_gaia_dr4 import DATA_DIR

warnings.filterwarnings("ignore")

LC_DIR = DATA_DIR / "tess_lc"
LC_DIR.mkdir(parents=True, exist_ok=True)


def fetch_best_tess_lc(tic_id: str, ra: float, dec: float) -> tuple[str | None, str, int]:
    """Download one best TESS light curve FITS (SPOC, TESS-SPOC, or QLP) via MAST region query.
    Returns (local_fits_path, provenance, n_sectors_avail).
    """
    try:
        coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
        obs = Observations.query_region(coord, radius=5.0 * u.arcsec)
    except Exception:
        return None, "", 0

    if obs is None or len(obs) == 0:
        return None, "", 0

    obs_df = obs.to_pandas()
    # Filter to TESS timeseries (SPOC in TESS, TESS-SPOC & QLP in HLSP)
    mask = (
        obs_df["provenance_name"].isin(["SPOC", "TESS-SPOC", "QLP"])
        & (obs_df["dataproduct_type"] == "timeseries")
    )
    obs_df = obs_df[mask].copy()
    if len(obs_df) == 0:
        return None, "", 0

    n_avail = len(obs_df)
    # Priority order: SPOC -> TESS-SPOC -> QLP
    prov_order = {"SPOC": 0, "TESS-SPOC": 1, "QLP": 2}
    obs_df["prov_rank"] = obs_df["provenance_name"].map(lambda x: prov_order.get(str(x), 9))
    # Prefer matching TIC ID in target_name if present
    if tic_id and tic_id != "nan":
        obs_df["tic_match"] = obs_df["target_name"].astype(str).str.contains(str(tic_id), regex=False).astype(int)
    else:
        obs_df["tic_match"] = 0
    obs_df = obs_df.sort_values(["tic_match", "prov_rank", "t_max"], ascending=[False, True, False])

    for _, row in obs_df.head(4).iterrows():
        prov = str(row["provenance_name"])
        try:
            prods = Observations.get_product_list(obs[obs["obsid"] == row["obsid"]])
            lc_mask = [
                (str(fn).endswith("_lc.fits") or str(fn).endswith("_llc.fits") or "lc.fits" in str(fn))
                and not str(fn).endswith("_dvt.fits")
                for fn in prods["productFilename"]
            ]
            lc_prods = prods[lc_mask]
            if len(lc_prods) == 0:
                continue
            manifest = Observations.download_products(
                lc_prods[:1],
                download_dir=str(LC_DIR),
                cache=True,
                mrp_only=False,
            )
            if manifest is not None and len(manifest) > 0:
                local_path = str(manifest["Local Path"][0])
                if Path(local_path).exists():
                    return local_path, prov, n_avail
        except Exception:
            continue
    return None, "", n_avail


def load_tess_fits(path: str) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Load (time_btjd, flux_norm, flux_err_norm) from a TESS SPOC/TESS-SPOC/QLP FITS file."""
    with fits.open(path) as hdul:
        data = hdul[1].data
        cols = [c.name.upper() for c in hdul[1].columns]
        time = np.asarray(data["TIME"], dtype=float)

        # Flux column preference
        flux = None
        flux_err = None
        for cname in ("PDCSAP_FLUX", "SAP_FLUX", "DET_FLUX", "KSPSAP_FLUX"):
            if cname in cols:
                flux = np.asarray(data[cname], dtype=float)
                err_name = cname + "_ERR"
                if err_name in cols:
                    flux_err = np.asarray(data[err_name], dtype=float)
                break
        if flux is None:
            raise ValueError(f"No flux column found in {path}: {cols}")

        mask = np.isfinite(time) & np.isfinite(flux) & (flux > 0)
        if "QUALITY" in cols:
            qual = np.asarray(data["QUALITY"], dtype=int)
            # Allow standard good quality (0)
            qmask = mask & (qual == 0)
            if np.sum(qmask) > 50:
                mask = qmask

        time = time[mask]
        flux = flux[mask]
        if flux_err is not None:
            flux_err = flux_err[mask]

        med = float(np.nanmedian(flux))
        flux_norm = flux / med
        if flux_err is not None:
            flux_err_norm = flux_err / med
        else:
            flux_err_norm = None

        # Clip extreme 6-sigma positive outliers (flares/cosmic rays), keep negative dips for eclipse detection!
        mad = float(np.median(np.abs(flux_norm - 1.0))) * 1.4826
        if mad > 0:
            keep = flux_norm < (1.0 + 6.0 * mad)
            time = time[keep]
            flux_norm = flux_norm[keep]
            if flux_err_norm is not None:
                flux_err_norm = flux_err_norm[keep]

        return time, flux_norm, flux_err_norm


def process_one(idx: int, total: int, r: pd.Series) -> dict:
    sid = int(r["source_id"])
    tic = str(r["tic_id"]) if pd.notna(r["tic_id"]) else ""
    if tic.endswith(".0"):
        tic = tic[:-2]
    period = float(r["period"])
    k1 = float(r["semi_amplitude_primary"])
    fm = float(r["f_m_msun"])
    m1 = float(r["mass_flame"]) if pd.notna(r.get("mass_flame")) else (
        float(r["tic_mass"]) if pd.notna(r.get("tic_mass")) else 1.0
    )
    r1 = float(r["radius_flame"]) if pd.notna(r.get("radius_flame")) else (
        float(r["tic_rad"]) if pd.notna(r.get("tic_rad")) else 1.0
    )
    m2_min = solve_companion_mass(m1, fm, 90.0)
    f_fill_90, r_l1_90, a_90 = roche_filling_factor(r1, m1, m2_min, period)
    a2_pred_60 = morris_naftilan_a2(m1, solve_companion_mass(m1, fm, 60.0), r1, period, 60.0)

    lc_path, prov, n_avail = fetch_best_tess_lc(tic, float(r["ra"]), float(r["dec"]))
    rec = {
        "source_id": sid,
        "tic_id": tic,
        "period": period,
        "k1_km_s": k1,
        "f_m_msun": fm,
        "phot_g_mean_mag": float(r["phot_g_mean_mag"]),
        "mg_naive": float(r["mg_naive"]) if pd.notna(r["mg_naive"]) else np.nan,
        "bp_rp": float(r["bp_rp"]) if pd.notna(r["bp_rp"]) else np.nan,
        "m1_est": m1,
        "r1_est": r1,
        "m2_min_90": m2_min,
        "f_fill_90": f_fill_90,
        "a2_pred_60_pct": a2_pred_60 * 100.0,
        "veb_freq": r.get("veb_freq", np.nan),
        "vcc_period": r.get("vcc_period", np.nan),
        "tess_prov": prov,
        "tess_n_obs": n_avail,
        "tess_lc_path": lc_path or "",
        "n_pts": 0,
        "ls_best_period": np.nan,
        "ls_ratio_to_half_p": np.nan,
        "a1_pct": np.nan,
        "a2_pct": np.nan,
        "a3_pct": np.nan,
        "a4_pct": np.nan,
        "a2_to_a1": np.nan,
        "a2_snr": np.nan,
        "r2_model": np.nan,
        "p2p_pct": np.nan,
        "minima_asym": np.nan,
        "has_sharp_eclipse": np.nan,
        "max_neg_sigma": np.nan,
    }
    if lc_path is None:
        print(f"[{idx+1:2d}/{total}] Gaia {sid} (TIC {tic}) P={period:.4f}d fM={fm:.3f} -> NO TESS LC", flush=True)
        return rec

    try:
        time, flux_norm, flux_err = load_tess_fits(lc_path)
        rec["n_pts"] = len(time)
        phase = ((time - time[0]) / period) % 1.0
        hfit = fit_ellipsoidal_harmonics(phase, flux_norm, flux_err)

        baseline = float(time[-1] - time[0])
        fmin = max(1.0 / min(15.0, max(baseline, 2.0)), 0.05)
        fmax = 10.0
        ls = LombScargle(time, flux_norm)
        freqs, power = ls.autopower(minimum_frequency=fmin, maximum_frequency=fmax, samples_per_peak=8)
        p_best = float(1.0 / freqs[int(np.argmax(power))])

        rec.update({
            "ls_best_period": p_best,
            "ls_ratio_to_half_p": p_best / (period / 2.0),
            "a1_pct": hfit.a1 * 100.0,
            "a2_pct": hfit.a2 * 100.0,
            "a3_pct": hfit.a3 * 100.0,
            "a4_pct": hfit.a4 * 100.0,
            "a2_to_a1": hfit.a2_to_a1_ratio,
            "a2_snr": hfit.a2_snr,
            "r2_model": hfit.r2_model,
            "p2p_pct": hfit.peak_to_peak_pct,
            "minima_asym": hfit.minima_asymmetry,
            "has_sharp_eclipse": hfit.has_sharp_eclipse,
            "max_neg_sigma": hfit.max_neg_resid_sigma,
        })
        flag = "ECL" if hfit.has_sharp_eclipse else ("ELL-CAND!" if (hfit.a2_snr > 10 and hfit.a2_to_a1_ratio > 1.2 and hfit.r2_model > 0.2) else "weak/rot")
        print(f"[{idx+1:2d}/{total}] Gaia {sid} (TIC {tic}) P={period:.4f}d fM={fm:.3f} | {prov} N={len(time)} A2={hfit.a2*100:.2f}% SNR={hfit.a2_snr:.1f} A2/A1={hfit.a2_to_a1_ratio:.2f} R2={hfit.r2_model:.2f} P_LS/(P/2)={p_best/(period/2):.3f} [{flag}]", flush=True)
    except Exception as e:
        print(f"[{idx+1:2d}/{total}] Gaia {sid} (TIC {tic}) ERR: {e}", flush=True)
    return rec


def main() -> None:
    df = pd.read_csv(DATA_DIR / "candidates_vetted_catalogs.csv")
    results = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(process_one, idx, len(df), r) for idx, r in df.iterrows()]
        for fut in as_completed(futs):
            results.append(fut.result())

    res_df = pd.DataFrame(results).sort_values("f_m_msun", ascending=False).reset_index(drop=True)
    out_csv = DATA_DIR / "tess_ellipsoidal_screening.csv"
    res_df.to_csv(out_csv, index=False)
    print(f"\nSaved TESS screening results -> {out_csv}")

    # Print ranked ellipsoidal candidates (non-eclipsing, A2_snr > 8, A2/A1 > 1.2)
    ell = res_df[
        (res_df["has_sharp_eclipse"] == False)
        & (res_df["a2_snr"] > 8.0)
        & (res_df["a2_to_a1"] > 1.2)
        & (res_df["r2_model"] > 0.15)
    ].sort_values("f_m_msun", ascending=False)
    print(f"\n=== NON-ECLIPSING ELLIPSOIDAL SURVIVORS ({len(ell)}) ===")
    if len(ell) > 0:
        cols = [
            "source_id", "tic_id", "period", "f_m_msun", "m1_est", "m2_min_90",
            "f_fill_90", "a2_pct", "a2_to_a1", "a2_snr", "r2_model",
            "minima_asym", "ls_ratio_to_half_p", "tess_prov"
        ]
        pd.set_option("display.max_columns", 20)
        pd.set_option("display.width", 240)
        print(ell[cols].to_string(index=False))


if __name__ == "__main__":
    main()
