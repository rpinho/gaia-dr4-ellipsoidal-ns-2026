"""Generate publication-quality diagnostic plots for the Gaia DR4 x TESS
ellipsoidal dark-companion hunt:
1. plots/ellipsoidal_lightcurves_top4.png  (2x2 phase-folded TESS-SPOC light curves)
2. plots/mass_function_roche_diagnostic.png (M2 vs inclination + A2 vs f_M screening map)
3. plots/multisector_stability.png          (Multi-sector TESS phase & amplitude stability)
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.fetch_tess_and_fit import load_tess_fits
from src.physics import fit_ellipsoidal_harmonics, solve_companion_mass
from src.query_gaia_dr4 import DATA_DIR

PLOTS_DIR = Path(__file__).resolve().parent.parent / "plots"
PLOTS_DIR.mkdir(parents=True, exist_ok=True)
GAIA_TO_BTJD_OFFSET = 2455197.5 - 2457000.0

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
})


def _harmonic_curve(phase_grid: np.ndarray, phase_data: np.ndarray, flux_data: np.ndarray) -> np.ndarray:
    cols = [np.ones_like(phase_data)]
    gcols = [np.ones_like(phase_grid)]
    for k in (1, 2, 3, 4):
        cols.extend([np.cos(2 * np.pi * k * phase_data), np.sin(2 * np.pi * k * phase_data)])
        gcols.extend([np.cos(2 * np.pi * k * phase_grid), np.sin(2 * np.pi * k * phase_grid)])
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, flux_data, rcond=None)
    return np.column_stack(gcols) @ beta


def plot_top4_lightcurves(df: pd.DataFrame, sed_df: pd.DataFrame) -> None:
    top4_ids = [
        6474877573424271232,
        2015106850361339648,
        757599245666062720,
        4257666505786601600,
    ]
    labels = {
        6474877573424271232: "Gaia DR4 6474877573424271232 (TIC 100518083 / TYC 8418-826-1)",
        2015106850361339648: "Gaia DR4 2015106850361339648 (TIC 435074133 / TYC 4278-433-1)",
        757599245666062720: "Gaia DR4 757599245666062720 (TIC 144310337 / TYC 2520-1719-1)",
        4257666505786601600: "Gaia DR4 4257666505786601600 (TIC 43390840)",
    }

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.8), constrained_layout=True)
    for ax, sid in zip(axes.flat, top4_ids):
        r = df[df["source_id"] == sid].iloc[0]
        period = float(r["period"])
        t_p_btjd = float(r["t_periastron"]) + GAIA_TO_BTJD_OFFSET
        omega_deg = float(r["arg_periastron"]) if pd.notna(r["arg_periastron"]) else 0.0
        phi_conj = ((0.5 * math.pi - math.radians(omega_deg)) / (2.0 * math.pi)) % 0.5

        time, flux_norm, flux_err = load_tess_fits(str(r["tess_lc_path"]))
        phase = ((time - t_p_btjd) / period) % 1.0
        flux_pct = (flux_norm - 1.0) * 100.0

        # Raw points (2 cycles)
        p2 = np.concatenate([phase, phase + 1.0])
        f2 = np.concatenate([flux_pct, flux_pct])
        ax.scatter(p2, f2, s=2.5, alpha=0.18, color="#64748b", rasterized=True, label="TESS-SPOC points")

        # Phase-binned medians (40 bins per cycle)
        edges = np.linspace(0.0, 1.0, 41)
        ctrs = 0.5 * (edges[:-1] + edges[1:])
        meds, errs = [], []
        for i in range(40):
            m = (phase >= edges[i]) & (phase < edges[i + 1])
            if np.sum(m) >= 3:
                meds.append(float(np.median(flux_pct[m])))
                errs.append(float(np.std(flux_pct[m]) / math.sqrt(np.sum(m))))
            else:
                meds.append(np.nan)
                errs.append(np.nan)
        meds = np.array(meds)
        errs = np.array(errs)
        ax.errorbar(
            np.concatenate([ctrs, ctrs + 1.0]),
            np.concatenate([meds, meds]),
            yerr=np.concatenate([errs, errs]),
            fmt="o", ms=3.5, color="#0f172a", ecolor="#334155", elinewidth=0.9, capsize=1.5,
            zorder=4, label="Phase-binned median",
        )

        # 4-harmonic Fourier fit
        grid = np.linspace(0.0, 1.0, 400)
        y_fit = (_harmonic_curve(grid, phase, flux_norm) - 1.0) * 100.0
        ax.plot(np.concatenate([grid, grid + 1.0]), np.concatenate([y_fit, y_fit]),
                color="#dc2626", lw=2.0, zorder=5, label=f"4-harmonic fit ($A_2={r['a2_pct']:.2f}\\%$)")

        # Gaia DR4 spectroscopic conjunction phases
        for cphi in (phi_conj, phi_conj + 0.5, phi_conj + 1.0, phi_conj + 1.5):
            ax.axvline(cphi, color="#2563eb", ls="--", lw=1.1, alpha=0.7)
        ax.axvline(phi_conj, color="#2563eb", ls="--", lw=1.1, alpha=0.7, label="Gaia DR4 conjunction")

        ax.set_title(labels[sid], fontweight="bold", fontsize=10)
        ax.set_xlabel(r"Orbital Phase $\phi$ (Gaia DR4 $T_p$, two cycles)")
        ax.set_ylabel(r"Relative Flux $\Delta F / F$ (%)")
        ax.set_xlim(0.0, 2.0)
        ax.grid(alpha=0.25)

        info = (
            f"P = {period:.5f} d | K1 = {r['k1_km_s']:.1f} km/s | f(M) = {r['f_m_msun']:.3f} Msun\n"
            f"A2 = {r['a2_pct']:.3f}% (SNR={r['a2_snr']:.0f}) | R² = {r['r2_model']:.2f} | |Δφ| = {r['delta_phi_mod05']:.3f}"
        )
        ax.text(0.02, 0.04, info, transform=ax.transAxes, fontsize=8.2,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.88, edgecolor="#cbd5e1"))
        ax.legend(loc="upper right", framealpha=0.9, fontsize=7.8)

    fig.suptitle("Phase-Folded NASA TESS-SPOC Ellipsoidal Light Curves of Novel Gaia DR4 SB1 Candidates",
                 fontsize=13, fontweight="bold")
    out_path = PLOTS_DIR / "ellipsoidal_lightcurves_top4.png"
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved -> {out_path}")


def plot_mass_and_screening(df_all: pd.DataFrame, df_surv: pd.DataFrame, sed_df: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.6), constrained_layout=True)

    # Panel 1: M2 vs inclination
    incs = np.linspace(20.0, 90.0, 141)
    # Use TIC mass for 757599245666062720 (1.27 Msun, F5/F6 subgiant; GSP-Phot 12220 K was mis-classified)
    curve_specs = [
        (6474877573424271232, "TIC 100518083 (F8V, M1=1.16)", "#2563eb", "-", 1.16),
        (2015106850361339648, "TIC 435074133 (A/F SG, M1=1.71)", "#dc2626", "-", 1.71),
        (757599245666062720,  "TIC 144310337 (F6 SG, M1=1.27)", "#059669", "-", 1.27),
        (4257666505786601600, "TIC 43390840 (G/K Giant, M1=1.50*)", "#d97706", "--", 1.50),
        (1577114915964797184, "2XMM J1255 (known NS cand, M1=1.35)", "#64748b", ":", 1.35),
    ]
    ax1.axhspan(1.4, 2.2, color="#dbeafe", alpha=0.55, label="Neutron star regime (1.4–2.2 Msun)")
    ax1.axhline(1.4, color="#1d4ed8", ls="--", lw=1.0, alpha=0.7)
    ax1.axhline(3.0, color="#111827", ls="-.", lw=1.0, alpha=0.7, label="BH / TOV boundary (~3.0 Msun)")

    for sid, lbl, col, ls, m1_use in curve_specs:
        r = df_surv[df_surv["source_id"] == sid].iloc[0]
        fm = float(r["f_m_msun"])
        m2s = [solve_companion_mass(m1_use, fm, float(i)) for i in incs]
        ax1.plot(incs, m2s, color=col, ls=ls, lw=2.2, label=lbl)
        # Mark edge-on minimum at 90 deg
        ax1.scatter([90.0], [m2s[-1]], color=col, s=40, zorder=5)

    ax1.set_xlim(25, 93)
    ax1.set_ylim(0.8, 7.5)
    ax1.set_xlabel("Orbital Inclination $i$ (deg)")
    ax1.set_ylabel(r"Implied Companion Mass $M_2$ ($M_\odot$)")
    ax1.set_title("Implied Companion Mass vs. Inclination (Gaia DR4 $f(M)$)", fontweight="bold")
    ax1.grid(alpha=0.25)
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.92)

    # Panel 2: A2 vs f(M) screening space of all 27 Gaia DR4 x TESS targets
    valid = df_all[df_all["a2_pct"].notna() & (df_all["a2_pct"] > 0)].copy()
    ecl = valid[valid["has_sharp_eclipse"] == True]
    weak = valid[(valid["has_sharp_eclipse"] == False) & (~valid["source_id"].isin(df_surv["source_id"]))]
    known = valid[valid["source_id"].isin([467267432222396544, 1577114915964797184])]
    novel = valid[valid["source_id"].isin([6474877573424271232, 2015106850361339648, 757599245666062720, 4257666505786601600])]

    ax2.scatter(ecl["f_m_msun"], ecl["a2_pct"], marker="x", s=45, color="#94a3b8", label=f"Eclipsing / sharp-dip ({len(ecl)})")
    ax2.scatter(weak["f_m_msun"], weak["a2_pct"], marker="o", s=35, color="#cbd5e1", edgecolor="#475569", label=f"Weak / rotational ({len(weak)})")
    ax2.scatter(known["f_m_msun"], known["a2_pct"], marker="s", s=65, color="#64748b", edgecolor="black", label="Known (2XMM J1255, BD+61 487)")
    ax2.scatter(novel["f_m_msun"], novel["a2_pct"], marker="*", s=180, color="#dc2626", edgecolor="black", zorder=6, label="Novel ellipsoidal survivors (4)")

    short_names = {
        6474877573424271232: "TIC 100518083",
        2015106850361339648: "TIC 435074133",
        757599245666062720: "TIC 144310337",
        4257666505786601600: "TIC 43390840",
        1577114915964797184: "2XMM J1255",
        467267432222396544: "BD+61 487",
    }
    offsets = {
        6474877573424271232: (6, -12),
        2015106850361339648: (6, 4),
        757599245666062720: (6, -4),
        4257666505786601600: (-60, -14),
        1577114915964797184: (-68, 6),
        467267432222396544: (-62, -14),
    }
    for _, r in pd.concat([novel, known]).iterrows():
        sid = int(r["source_id"])
        dx, dy = offsets.get(sid, (5, 5))
        ax2.annotate(short_names[sid], (r["f_m_msun"], r["a2_pct"]),
                     xytext=(dx, dy), textcoords="offset points", fontsize=8.0, fontweight="bold")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel(r"Gaia DR4 Spectroscopic Mass Function $f(M)$ ($M_\odot$)")
    ax2.set_ylabel(r"TESS Ellipsoidal Semi-Amplitude $A_2$ (%)")
    ax2.set_title("Gaia DR4 × TESS Ellipsoidal Screening Space (27 Targets)", fontweight="bold")
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="lower right", fontsize=8.0, framealpha=0.92)

    out_path = PLOTS_DIR / "mass_function_roche_diagnostic.png"
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved -> {out_path}")


def plot_multisector_stability(df_surv: pd.DataFrame, df_ms: pd.DataFrame) -> None:
    if len(df_ms) == 0:
        return
    # Pick candidates with >= 2 sectors
    counts = df_ms.groupby("source_id")["sector"].nunique()
    multi_ids = [sid for sid in [6474877573424271232, 2015106850361339648, 4257666505786601600, 757599245666062720] if counts.get(sid, 0) >= 2]
    if not multi_ids:
        return

    fig, axes = plt.subplots(1, len(multi_ids), figsize=(6.5 * len(multi_ids), 4.6), constrained_layout=True)
    if len(multi_ids) == 1:
        axes = [axes]
    colors = ["#2563eb", "#059669", "#dc2626"]

    for ax, sid in zip(axes, multi_ids):
        r = df_surv[df_surv["source_id"] == sid].iloc[0]
        period = float(r["period"])
        t_p_btjd = float(r["t_periastron"]) + GAIA_TO_BTJD_OFFSET
        sub = df_ms[df_ms["source_id"] == sid].sort_values("sector")

        for ci, (_, sr) in enumerate(sub.iterrows()):
            time, flux_norm, _ = load_tess_fits(str(sr["lc_path"]))
            phase = ((time - t_p_btjd) / period) % 1.0
            flux_pct = (flux_norm - 1.0) * 100.0
            edges = np.linspace(0.0, 1.0, 31)
            ctrs = 0.5 * (edges[:-1] + edges[1:])
            meds = [float(np.median(flux_pct[(phase >= edges[i]) & (phase < edges[i + 1])])) if np.sum((phase >= edges[i]) & (phase < edges[i + 1])) >= 3 else np.nan for i in range(30)]
            col = colors[ci % len(colors)]
            ax.plot(ctrs, meds, "o-", ms=3.5, lw=1.6, color=col, alpha=0.88,
                    label=f"Sector {int(sr['sector'])} ({sr['prov']}, $A_2={sr['a2_pct']:.2f}\\%$, $\\phi_{{\\min}}={sr['phi_min']:.3f}$)")

        ax.set_title(f"Gaia DR4 {sid} (TIC {int(r['tic_id'])}) — Multi-Sector Stability", fontweight="bold", fontsize=10)
        ax.set_xlabel(r"Orbital Phase $\phi$ (Gaia DR4 $T_p$)")
        ax.set_ylabel(r"Phase-Binned $\Delta F / F$ (%)")
        ax.set_xlim(0.0, 1.0)
        ax.grid(alpha=0.25)
        ax.legend(loc="best", fontsize=8.0)

    out_path = PLOTS_DIR / "multisector_stability.png"
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    print(f"Saved -> {out_path}")


def main() -> None:
    df_all = pd.read_csv(DATA_DIR / "tess_ellipsoidal_screening.csv")
    df_surv = pd.read_csv(DATA_DIR / "survivors_full_vetted.csv")
    sed_df = pd.read_csv(DATA_DIR / "survivors_tic_sed.csv")
    ms_path = DATA_DIR / "multisector_stability.csv"
    df_ms = pd.read_csv(ms_path) if ms_path.exists() else pd.DataFrame()

    plot_top4_lightcurves(df_surv, sed_df)
    plot_mass_and_screening(df_all, df_surv, sed_df)
    plot_multisector_stability(df_surv, df_ms)


if __name__ == "__main__":
    main()
