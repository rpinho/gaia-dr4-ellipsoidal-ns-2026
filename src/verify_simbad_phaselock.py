"""Verify SIMBAD (correct CDS URL), VizieR (ASAS-SN, VSX, GALEX, 2MASS, LAMOST, SB9),
and Gaia DR4 RV-to-TESS ellipsoidal phase lock for the 6 non-eclipsing TESS survivors.
"""

from __future__ import annotations

import math
import warnings

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

from src.fetch_tess_and_fit import load_tess_fits
from src.physics import fit_ellipsoidal_harmonics
from src.query_gaia_dr4 import DATA_DIR

warnings.filterwarnings("ignore")

# Gaia DR4 t_periastron is in BJD - 2455197.5 (TCB/TDB, Gaia epoch J2010.0)
# TESS TIME is in BTJD = BJD - 2457000.0
# Conversion: BTJD = t_gaia + 2455197.5 - 2457000.0 = t_gaia - 1802.5
GAIA_TO_BTJD_OFFSET = 2455197.5 - 2457000.0  # -1802.5 d


def query_simbad_cds(ra: float, dec: float, radius_arcsec: float = 10.0) -> str:
    url = (
        f"https://simbad.cds.unistra.fr/simbad/sim-coo?"
        f"Coord={ra:.6f}+{dec:+.6f}&Radius={radius_arcsec}&Radius.unit=arcsec&output.format=ASCII"
    )
    try:
        r = requests.get(url, timeout=20)
        lines = [ln.strip() for ln in r.text.splitlines() if ln.strip()]
        # Filter useful lines
        useful = [ln for ln in lines if not ln.startswith("C.D.S.") and not ln.startswith("---")]
        return " | ".join(useful[:6]) if useful else f"HTTP {r.status_code}"
    except Exception as e:
        return f"ERR:{e}"


def query_vizier_details(ra: float, dec: float) -> dict:
    coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    out = {}
    cats = {
        "VSX": ("B/vsx/vsx", ["Name", "Type", "Period"]),
        "ASAS_SN": ("II/366/catalog", ["Name", "Type", "Per", "Amp"]),
        "GALEX": ("II/335/galex_ais", ["FUVmag", "NUVmag"]),
        "2MASS": ("II/246/out", ["Jmag", "Hmag", "Kmag"]),
        "SB9": ("B/sb9/main", ["Seq", "Sp1", "Sp2"]),
        "LAMOST": ("V/156/dr7lrs", ["Class", "SubClass", "Teff", "logg"]),
    }
    for label, (cat, cols) in cats.items():
        try:
            v = Vizier(columns=cols, row_limit=1)
            res = v.query_region(coord, radius=5.0 * u.arcsec, catalog=cat)
            if res and len(res) > 0:
                row = res[0][0]
                out[label] = ", ".join(f"{c}={row[c]}" for c in res[0].colnames)
            else:
                out[label] = "none"
        except Exception as e:
            out[label] = f"err"
    return out


def compute_rv_phase_lock(row: pd.Series) -> dict:
    """Compare TESS ellipsoidal minimum phase against Gaia DR4 spectroscopic quadrature/conjunction.

    For a circular/near-circular orbit (e < 0.15):
    - T_periastron (Gaia) + omega -> superior/inferior conjunction occurs when true anomaly nu + omega = pi/2 or 3*pi/2.
    - Mean anomaly M(t) = 2*pi*(t - t_p) / P; for small e, nu ~ M.
    - Conjunction (star 1 directly in front of or behind star 2, producing ellipsoidal MINIMA) occurs at:
      phi_conj = ((pi/2 - omega) / (2*pi)) mod 0.5  (twice per orbit, separated by 0.5!).
    - Therefore, the phase offset delta_phi between TESS minimum and predicted conjunction lies in [0, 0.25],
      where 0.00 = perfect ellipsoidal phase lock, 0.25 = maximum anti-phase (90 deg off)!
    """
    period = float(row["period"])
    t_p_gaia = float(row["t_periastron"])
    omega_deg = float(row["arg_periastron"]) if pd.notna(row["arg_periastron"]) else 0.0
    t_p_btjd = t_p_gaia + GAIA_TO_BTJD_OFFSET

    time, flux_norm, flux_err = load_tess_fits(str(row["tess_lc_path"]))
    # Fold directly on Gaia DR4 t_periastron!
    phase = ((time - t_p_btjd) / period) % 1.0
    hfit = fit_ellipsoidal_harmonics(phase, flux_norm, flux_err)

    # Evaluate 2*f_orb component: c2*cos(4*pi*phi) + s2*sin(4*pi*phi) = A2 * cos(4*pi*phi - phi2)
    # Minimum of cos(4*pi*phi - phi2) occurs when 4*pi*phi - phi2 = pi -> phi_min = (phi2 + pi) / (4*pi) mod 0.5
    phi_min_tess = ((hfit.phi2 + math.pi) / (4.0 * math.pi)) % 0.5

    # Predicted conjunction phase from Gaia DR4 arg_periastron (in degrees)
    omega_rad = math.radians(omega_deg)
    phi_conj_gaia = ((0.5 * math.pi - omega_rad) / (2.0 * math.pi)) % 0.5

    # Circular distance mod 0.5 (ranges in [0, 0.25])
    diff = abs(phi_min_tess - phi_conj_gaia)
    delta_phi = min(diff, 0.5 - diff)

    # Uncertainty propagated from period_error over delta_t between Gaia epoch (~J2017.5) and TESS epoch
    t_tess_med = float(np.median(time))
    n_cycles = abs(t_tess_med - t_p_btjd) / period
    return {
        "phi_min_tess": phi_min_tess,
        "phi_conj_gaia": phi_conj_gaia,
        "delta_phi_mod05": delta_phi,
        "n_cycles_from_tp": n_cycles,
    }


def main() -> None:
    df = pd.read_csv(DATA_DIR / "survivors_deep_vetted.csv")
    extra_rows = []
    for _, r in df.iterrows():
        sid = int(r["source_id"])
        tic = str(int(r["tic_id"]))
        ra, dec = float(r["ra"]), float(r["dec"])
        sim = query_simbad_cds(ra, dec)
        viz = query_vizier_details(ra, dec)
        plock = compute_rv_phase_lock(r)
        rec = {"source_id": sid, "simbad_cds": sim, **viz, **plock}
        extra_rows.append(rec)

        print("=" * 100)
        print(f"Gaia DR4 {sid} (TIC {tic}) | RA={ra:.5f}, Dec={dec:.5f}")
        print(f"  SIMBAD (CDS): {sim}")
        for k, v in viz.items():
            if v != "none":
                print(f"  VizieR {k}: {v}")
        print(f"  Phase-lock: phi_min_TESS={plock['phi_min_tess']:.3f}, phi_conj_Gaia={plock['phi_conj_gaia']:.3f}, |dphi|={plock['delta_phi_mod05']:.3f} (over {plock['n_cycles_from_tp']:.0f} cycles)")

    out = df.merge(pd.DataFrame(extra_rows), on="source_id", how="left")
    out.to_csv(DATA_DIR / "survivors_full_vetted.csv", index=False)
    print("\nSaved -> data/survivors_full_vetted.csv")


if __name__ == "__main__":
    main()
