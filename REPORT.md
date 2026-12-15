# Gaia DR4 × TESS Search for Short-Period Ellipsoidal Variables with Dark Compact Companions

## 1. Objective & Scope

This study conducts an end-to-end search for short-period ($P = 0.2\text{--}5.5\,\mathrm{d}$) tidally distorted ellipsoidal variable stars orbiting dark compact companions (massive white dwarfs, neutron stars, or black holes), targeting the Skydex White Whale hunt ("Ellipsoidal variable stars with dark compact companions", `< 10` confirmed systems).

All catalog queries, light-curve retrievals, harmonic fits, and physical derivations were executed directly against live ESA Gaia DR4 TAP (`https://gea.esac.esa.int/tap-server/tap/sync`), ESA Gaia DR3 TAP (`gaiadr3.astrophysical_parameters`, `gaiadr3.nss_two_body_orbit`), NASA MAST (TIC v8.2 and TESS SPOC / TESS-SPOC / QLP light curves), GitHub (`macrogrants/skydex`), and arXiv.

---

## 2. De-Duplication Against Existing Skydex Submissions

Before screening, all existing `macrogrants/skydex` pull requests and finding files mentioning ellipsoidal variables or dark compact companions (including `ELG-58`, `TIC 9961832`, `TIC 99363286`, `TYC 4048-1664-1`, `Gaia DR4 4059525989337726976`, `Gaia DR4 5589555964705650048`, `Gaia DR4 5931796001411431808`, `gaia-dr4-five-ellipsoidal-dark-companions`, `gaia-dr4-vcc-tess-ellipsoidal-confirmations`, and `ztf-three-ellipsoidal-compact-binaries`) were parsed to construct an exclusion list of 47 Gaia DR4 `source_id`s (`data/skydex_excluded_source_ids.json`). Each surviving candidate was additionally verified via `gh api search/code` against `macrogrants/skydex` using both its Gaia `source_id` and `TIC` identifier (0 hits for all survivors).

---

## 3. Selection Funnel & Methodology

1. **Gaia DR4 TAP Spectroscopic Orbit Selection (`src/query_gaia_clean.py`)**:
   - **Channel A (`nss_two_body_orbit` ∩ `vari_compact_companion`)**: `solution_type IN ('SB1', 'SB1C', 'AstroSpectroSB1', 'Orbital')`, $P \in [0.2, 10.0]\,\mathrm{d}$, $f(M)_{\mathrm{circ}} \ge 0.15\,M_\odot$. Returned **3** novel systems (`data/gaia_dr4_nss_x_vcc.csv`).
   - **Channel B (Clean high-S/N near-circular SB1/SB1C)**: `solution_type IN ('SB1', 'SB1C', 'AstroSpectroSB1')`, $P \in [0.2, 5.5]\,\mathrm{d}$, $e < 0.15$, $N_{\mathrm{RV,good}} \ge 20$, `significance >= 20`, $G \le 14.5$, $G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.5$, $f(M)_{\mathrm{circ}} \ge 0.25\,M_\odot$. Returned **51** systems (**46** novel after Skydex exclusion; `data/gaia_dr4_clean_sb1_short_period.csv`).
2. **Luminosity & Stellar Parameter Cut (`src/vet_simbad_tic.py`)**:
   - Retaining non-OB primaries ($M_G \ge 1.5$ naive, or present in `vari_compact_companion`) yielded **27** candidates (`data/candidates_vetted_catalogs.csv`), matched to Gaia DR3 `astrophysical_parameters` (26/27) and MAST TIC v8.2 (27/27).
3. **NASA TESS Light-Curve Screening (`src/fetch_tess_and_fit.py`)**:
   - Live TESS-SPOC, SPOC, or QLP light curves were downloaded from MAST for all 27 candidates and folded at the Gaia DR4 orbital period $P$.
   - Each light curve was fit with a 4-harmonic Fourier series ($k = 1\dots 4$ at $k\,f_{\mathrm{orb}}$) plus an independent Lomb-Scargle periodogram (`src/physics.py`).
   - Requiring non-eclipsing morphology, $A_2\,\mathrm{SNR} > 8$, $A_2/A_1 > 1.2$, and $R^2 > 0.15$ yielded **6** automated survivors (`data/tess_ellipsoidal_screening.csv`), all independently period-locked to $P_{\mathrm{LS}} / (P_{\mathrm{Gaia}}/2) \in [0.990, 1.002]$.
4. **Literature, Phase-Lock, Multi-Sector Stability & Visual Vetting (`src/deep_vet_survivors.py`, `src/verify_simbad_phaselock.py`, `src/multisector_and_sed.py`)**:
   - **Benchmark Recovery (Pipeline Validation)**: `Gaia DR4 1577114915964797184` (`TIC 150388416`) was blindly recovered; it is the published dormant neutron-star ellipsoidal candidate `2XMM J125556.57+565846.4` (also the only survivor present in Gaia DR3 NSS).
   - **Known Impostor Excluded**: `Gaia DR4 467267432222396544` (`TIC 423996113`, $M_G = -3.24$) is `BD+61 487`, a previously identified luminous massive-star compact-companion impostor.
   - **Visual Inspection Rejection**: `Gaia DR4 757599245666062720` (`TIC 144310337` / `TYC 2520-1719-1`, $P = 4.48923\,\mathrm{d}$, $f(M) = 0.439\,M_\odot$) shows a sharp $-23\%$ primary eclipse at $\phi = 0.0$ in `plots/ellipsoidal_lightcurves_top4.png` (and a $2.8\sigma$ phase offset $|\Delta\phi| = 0.210 \pm 0.074$), identifying it as a semi-detached Beta Lyrae eclipsing binary rather than a dark-companion ellipsoidal variable.
   - **Surviving Novel Candidates**: **3** vetted non-eclipsing ellipsoidal dark-companion candidates (all new Gaia DR4 orbits absent from Gaia DR3 NSS, arXiv, and Skydex).

---

## 4. Top Vetted Ellipsoidal Dark-Companion Candidates

### Summary Table

| Tier | Gaia DR4 `source_id` | TIC / Tycho-2 | $P_{\mathrm{orb}}$ (d) | $K_1$ (km/s) | $e$ | $f(M)$ ($M_\odot$) | $G$ (mag) | $M_1$ ($M_\odot$) | $R_1$ ($R_\odot$) | $M_{2,\min}$ ($90^\circ$) | $M_2$ ($60^\circ$) | $R_1/R_{L1}$ ($90^\circ$) | TESS $A_2$ (%) | $A_2$ SNR | $|\Delta\phi|$ (mod 0.5) |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Tier 1** | `2015106850361339648` | TIC 435074133 / TYC 4278-433-1 | 4.34824 | 89.95 | 0.022 | 0.328 | 11.56 | 1.71 | 3.73 | **1.50** | **1.86** | 0.58 | 0.347 | 109.0 | **0.006 ± 0.020** (0.3σ) |
| **Tier 1** | `6474877573424271232` | TIC 100518083 / TYC 8418-826-1 | 2.09590 | 110.84 | 0.015 | 0.296 | 11.54 | 1.16 | 1.30 | **1.17** | **1.46** | 0.38 | 0.256 | 72.2 | **0.009 ± 0.015** (0.6σ) |
| **Tier 2** | `4257666505786601600` | TIC 43390840 | 5.44269 | 124.82 | 0.031 | 1.095 | 11.12 | 1.50* / 5.37 | 9.54 / 5.32 | **2.67* / 4.86** | **3.38* / 6.03** | 0.49–0.98 | 2.754 | 325.6 | **0.079 ± 0.134** (0.6σ) |

*\*For `TIC 43390840`, TIC v8.2 classifies the primary as a cool giant ($T_{\mathrm{eff}} = 5480\,\mathrm{K}$, $R = 9.54\,R_\odot$, $E(B-V)=0.80$; adopting $M_1 = 1.50\,M_\odot$ gives $M_{2,\min} = 2.67\,M_\odot$), whereas Gaia DR3 GSP-Phot/FLAME fits a reddened B star ($T_{\mathrm{eff}} = 15{,}010\,\mathrm{K}$, $M_1 = 5.37\,M_\odot$, $R_1 = 5.32\,R_\odot$, giving $M_{2,\min} = 4.86\,M_\odot$).*

---

### 4.1 Tier 1: Gaia DR4 2015106850361339648 (TIC 435074133 / TYC 4278-433-1)

- **Coordinates & Astrometry**: $\alpha = 346.53655^\circ$, $\delta = +61.62101^\circ$, $\varpi = 1.208\,\mathrm{mas}$ ($d \approx 828\,\mathrm{pc}$), $\mathrm{RUWE} = 1.03$, `contratio = 0.116`.
- **Gaia DR4 SB1 Orbit**: $P = 4.34824\,\mathrm{d}$, $K_1 = 89.95\,\mathrm{km\,s^{-1}}$, $e = 0.0216$, $f(M) = 0.3277\,M_\odot$, $N_{\mathrm{RV,good}} = 35$, `significance = 52.1`, `gof = 2.83`. Absent from Gaia DR3 NSS.
- **Primary Star**: $G = 11.56$, $V = 11.60$, $J = 10.13$, $K = 9.72$, $E(B-V) = 0.50$, TIC $T_{\mathrm{eff}} = 7466\,\mathrm{K}$, $M_1 = 1.71\,M_\odot$, $R_1 = 3.73\,R_\odot$. Gaia DR4 `vbroad` $= 56.4\,\mathrm{km\,s^{-1}}$, consistent with near-synchronous rotation ($v_{\mathrm{rot}} = 2\pi R_1 / P = 43.4\,\mathrm{km\,s^{-1}}$).
- **TESS Ellipsoidal Photometry & 5-Year Multi-Sector Stability**:
  - Sector 17 (TESS-SPOC, BTJD 1777.8, 2019): $A_2 = 0.347\%$ ($\mathrm{SNR} = 109.0$), $A_2/A_1 = 16.7$, $R^2 = 0.927$, $\phi_{\min} = 0.2929$, $P_{\mathrm{LS}}/(P/2) = 0.9993$, zero eclipses.
  - Sector 77 (QLP `SAP_FLUX`, BTJD 3404.7, 2024): $A_2 = 0.347\%$ ($\mathrm{SNR} = 89.1$), $\phi_{\min} = 0.2906$.
  - Sector 85 (QLP `SAP_FLUX`, BTJD 3623.2, 2024): $A_2 = 0.393\%$ ($\mathrm{SNR} = 68.6$), $\phi_{\min} = 0.2899$.
  - Predicted Gaia DR4 spectroscopic conjunction phase: $\phi_{\mathrm{conj}} = 0.299$, yielding $|\Delta\phi| = 0.006 \pm 0.020$ ($0.3\sigma$) across 823 orbital cycles. The 5-year invariance of both $A_2$ and $\phi_{\min}$ rules out drifting starspots.
- **Implied Companion Mass & Interpretation**: Even at edge-on inclination ($i = 90^\circ$), $M_{2,\min} = 1.50\,M_\odot$ exceeds the Chandrasekhar limit ($1.4\,M_\odot$); at $i = 60^\circ$, $M_2 = 1.86\,M_\odot$ (neutron star). Moreover, the observed $A_2 = 0.347\%$ is smaller than the Morris & Naftilan edge-on prediction for $R_1 = 3.73\,R_\odot$ ($R_1/R_{L1} = 0.58$), implying either a lower inclination ($i \approx 23.5^\circ \Rightarrow M_2 \approx 7.7\,M_\odot$ black hole, though `vbroad` favors moderate inclination) or a smaller true primary radius / third-light dilution (`contratio = 0.116`). High-resolution optical spectroscopy is needed to confirm the absence of secondary absorption lines from a rapidly rotating A/F companion.

### 4.2 Tier 1: Gaia DR4 6474877573424271232 (TIC 100518083 / TYC 8418-826-1)

- **Coordinates & Astrometry**: $\alpha = 309.10474^\circ$, $\delta = -51.05145^\circ$, $\varpi = 2.888\,\mathrm{mas}$ ($d = 346\,\mathrm{pc}$), $\mathrm{RUWE} = 1.03$, `contratio = 0.013` (cleanly isolated).
- **Gaia DR4 SB1 Orbit**: $P = 2.09590\,\mathrm{d}$, $K_1 = 110.84\,\mathrm{km\,s^{-1}}$, $e = 0.0152$, $f(M) = 0.2956\,M_\odot$, $N_{\mathrm{RV,good}} = 33$, `significance = 88.2`, `gof = 4.52`. Absent from Gaia DR3 NSS.
- **Primary Star**: Bright ($G = 11.54$, $M_G = 3.85$), virtually unreddened ($E(B-V) = 0.021$), consistent F8V parameters across all three independent estimators: $T_{\mathrm{eff,GSP}} = 6167\,\mathrm{K}$, $T_{\mathrm{eff,RVS}} = 6250\,\mathrm{K}$, $T_{\mathrm{eff,TIC}} = 6330\,\mathrm{K}$; $M_1 = 1.16\,M_\odot$ (FLAME) / $1.25\,M_\odot$ (TIC), $R_1 = 1.30\,R_\odot$ (FLAME) / $1.26\,R_\odot$ (TIC).
- **Synchronous Rotation Lock**: Gaia DR4 `vbroad` $= 29.8\,\mathrm{km\,s^{-1}}$ matches the synchronous equatorial rotation speed $v_{\mathrm{rot}} = 2\pi R_1 / P = 31.4\,\mathrm{km\,s^{-1}}$ (implying $\sin i \approx 0.8\text{--}0.95$, $i \approx 53^\circ\text{--}72^\circ$).
- **TESS Ellipsoidal Photometry & 6-Year Multi-Sector Stability**:
  - Sector 27 (TESS-SPOC, BTJD 2047.9, 2020): $A_2 = 0.338\%$ ($\mathrm{SNR} = 67.9$), $\phi_{\min} = 0.4174$, zero eclipses.
  - Sector 67 (TESS-SPOC, BTJD 3140.6, 2023): $A_2 = 0.256\%$ ($\mathrm{SNR} = 72.2$), $A_2/A_1 = 3.02$, $\phi_{\min} = 0.4342$, $P_{\mathrm{LS}}/(P/2) = 0.9904$, zero eclipses.
  - Sector 104 (QLP `SAP_FLUX`, BTJD 4189.6, 2026): $A_2 = 0.180\%$ ($\mathrm{SNR} = 45.1$), $\phi_{\min} = 0.4494$, zero eclipses.
  - Predicted Gaia DR4 spectroscopic conjunction phase: $\phi_{\mathrm{conj}} = 0.425$, giving $|\Delta\phi| = 0.009 \pm 0.015$ ($0.6\sigma$) over 2,359 orbital cycles. While the $1\,f_{\mathrm{orb}}$ ($A_1$) component evolves between sectors due to magnetic starspots on the rapidly rotating F8V primary, the $2\,f_{\mathrm{orb}}$ ellipsoidal signal remains phase-locked to spectroscopic conjunction across 6 years.
- **Implied Companion Mass & Dark-Companion Test**: Using $M_1 = 1.16\,M_\odot$, the edge-on floor is $M_{2,\min} = 1.17\,M_\odot$; at $i = 60^\circ$, $M_2 = 1.46\,M_\odot$ (neutron star); matching Morris & Naftilan $A_2 = 0.256\%$ gives $i \approx 50^\circ \Rightarrow M_2 \approx 1.79\,M_\odot$ ($R_1/R_{L1} = 0.39$). A normal main-sequence companion with $M_2 \ge 1.17\text{--}1.79\,M_\odot$ would be equally bright or brighter than the $1.16\,M_\odot$ F8V primary ($L_2/L_1 \ge 1\text{--}6$), contradicting the high-significance single-lined `SB1` solution (`sig = 88.2`) and exact $T_{\mathrm{eff}}$ agreement between GSP-Phot and RVS. This is a prime massive-WD / dormant neutron-star candidate.

### 4.3 Tier 2: Gaia DR4 4257666505786601600 (TIC 43390840)

- **Coordinates & Astrometry**: $\alpha = 277.97508^\circ$, $\delta = -4.34568^\circ$, $\varpi = 0.527\,\mathrm{mas}$ ($d \approx 1.9\,\mathrm{kpc}$), $\mathrm{RUWE} = 1.03$, $G = 11.12$, $G_{\mathrm{BP}} - G_{\mathrm{RP}} = 1.96$, $E(B-V) = 0.80$.
- **Gaia DR4 SB1 Orbit**: $P = 5.44269\,\mathrm{d}$, $K_1 = 124.82\,\mathrm{km\,s^{-1}}$, $e = 0.0312$, $f(M) = 1.0951\,M_\odot$, $N_{\mathrm{RV,good}} = 35$, `significance = 24.8`, `gof = 6.27`. Absent from Gaia DR3 NSS.
- **TESS-SPOC Photometry (Sector 80)**: $A_2 = 2.754\%$ ($\mathrm{SNR} = 325.6$), $R^2 = 0.955$, $P_{\mathrm{LS}}/(P/2) = 0.9953$, strongly unequal minima (`minima_asym = 0.437`, depths $-4.2\%$ vs $-1.1\%$, classic gravity darkening / irradiation), zero sharp eclipses, and phase-locked within $0.6\sigma$ ($|\Delta\phi| = 0.079 \pm 0.134$ over 973 cycles).
- **Caveat & Follow-up**: High Galactic-plane reddening ($E(B-V) = 0.80$) produces a large discrepancy between TIC v8.2 ($T_{\mathrm{eff}} = 5480\,\mathrm{K}$ giant, $R = 9.54\,R_\odot$) and Gaia DR3 GSP-Phot ($T_{\mathrm{eff}} = 15{,}010\,\mathrm{K}$, $M_1 = 5.37\,M_\odot$, `vbroad` $= 126.9\,\mathrm{km\,s^{-1}}$). If the primary is a $5.4\,M_\odot$ B-star, a $4.9\,M_\odot$ B-star companion in a non-eclipsing semi-detached binary could mimic the light curve unless ruled out by optical spectroscopy (checking for He I / Balmer double lines).

---

## 5. Diagnostic Figures

- `plots/ellipsoidal_lightcurves_top4.png`: Phase-folded TESS-SPOC light curves (two orbital cycles, phased to Gaia DR4 $T_p$) with 4-harmonic fits and Gaia DR4 predicted spectroscopic conjunctions, illustrating the clean ellipsoidal waveforms of `TIC 100518083`, `TIC 435074133`, and `TIC 43390840` alongside the visually rejected Beta Lyrae eclipsing binary `TIC 144310337`.
- `plots/mass_function_roche_diagnostic.png`: Implied companion mass $M_2(i)$ vs. inclination (left) and the 27-target Gaia DR4 × TESS screening space in $A_2$ vs. $f(M)$ (right).
- `plots/multisector_stability.png`: Multi-year TESS phase-folded overlays for `TIC 100518083` (Sectors 27, 67, 104; 2020–2026) and `TIC 435074133` (Sectors 17, 77, 85; 2019–2024).

---

## 6. Caveats & Required Follow-Up

1. **CDS Strasbourg Outage**: During execution (2026-12-15), CDS Strasbourg SIMBAD/VizieR endpoints returned HTML maintenance/block pages; catalog and literature vetting therefore relied on live MAST TIC v8.2, Gaia DR3/DR4 TAP, arXiv API, GitHub `macrogrants/skydex` search, and web literature queries. A routine SIMBAD/VSX/eROSITA/XMM re-check once CDS recovers is recommended prior to formal submission.
2. **Spectroscopic SB2 & Stripped-Star Vetting**: Gaia RVS covers only the narrow Ca II triplet ($845\text{--}872\,\mathrm{nm}$), where a hot or rapidly rotating luminous companion (e.g., B/A/F star or stripped-giant Algol impostor) can have broad, shallow lines missed by the `SB1` pipeline. High-resolution optical spectroscopy covering $400\text{--}700\,\mathrm{nm}$ at quadrature is the decisive next step for `TIC 100518083`, `TIC 435074133`, and `TIC 43390840`.
3. **Code & Tests**: All analysis scripts live in `src/`, cached live data tables in `data/`, figures in `plots/`, and unit tests in `tests/test_physics.py` (`pytest` passing).
