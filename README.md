# Gaia DR4 × TESS Bright Non-Eclipsing Ellipsoidal Neutron-Star Candidates (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25243224.svg)](https://doi.org/10.5281/zenodo.25243224)

**Status:** Independently checked candidates (`CLEAN_ROOM` referee verdict: `VERDICT: ACCEPT`; spectroscopic SB2 follow-up required for confirmation).

This repository contains the reproducible code, vetted data tables, diagnostic figures, full technical report ([REPORT.md](REPORT.md)), and independent blind referee audit ([REFEREE.md](REFEREE.md)) for two bright ($G \approx 11.5\,\mathrm{mag}$) non-eclipsing ellipsoidal variable stars with newly released Gaia DR4 single-lined spectroscopic (`SB1`) orbits and dark compact-companion mass functions ($f(M) = 0.296\text{--}0.328\,M_\odot$), both independently phase-locked to NASA TESS multi-sector photometry across 5–6 years.

## Tier-1 Candidates

| Gaia DR4 `source_id` | TIC / Tycho-2 | $G$ (mag) | $P_{\mathrm{orb}}$ (d) | $K_1$ (km/s) | $f(M)$ ($M_\odot$) | $M_1$ ($M_\odot$) | $M_{2,\min}$ ($90^\circ$) | $M_2$ ($60^\circ$) | $R_1/R_{L1}$ ($90^\circ$) | TESS $A_2$ (%) | $|\Delta\phi|$ (mod 0.5) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`2015106850361339648`** | TIC 435074133 / TYC 4278-433-1 | 11.56 | 4.34824 | 89.95 | 0.328 | 1.71 | **1.50 $M_\odot$** | **1.86 $M_\odot$** | 0.58 | 0.347 (SNR 109) | **0.006 ± 0.020 (0.3σ)** across S17/S77/S85 |
| **`6474877573424271232`** | TIC 100518083 / TYC 8418-826-1 | 11.54 | 2.09590 | 110.84 | 0.296 | 1.16 | **1.17 $M_\odot$** | **1.46 $M_\odot$** | 0.38 | 0.256 (SNR 72) | **0.009 ± 0.015 (0.6σ)** across S27/S67/S104 |

- **Novelty & Vetting:** Both orbits are absent from Gaia DR3 NSS, arXiv, `macrogrants/skydex`, VSX, SB9, 4XMM-DR14, and eRASS1. SIMBAD (Harvard CfA mirror) lists both as unstudied plain stars (`TYC 4278-433-1`: `otype = *`, 0 references; `TYC 8418-826-1`: `otype = *`, 3 RAVE survey catalog references only).
- **Pipeline Benchmark:** The same selection funnel blindly recovered the published dormant neutron-star ellipsoidal candidate `2XMM J125556.57+565846.4` (`Gaia DR4 1577114915964797184` / `TIC 150388416`).
- **Claim Limits:** Both targets are **independently checked candidates**. Because Gaia RVS covers only the Ca II triplet ($845\text{--}872\,\mathrm{nm}$), high-resolution optical spectroscopy ($400\text{--}700\,\mathrm{nm}$) at quadrature is required to exclude a rapidly rotating A/F or stripped-star luminous companion before claiming definitive neutron-star confirmation.

## Diagnostic Figures

![Phase-folded TESS-SPOC ellipsoidal light curves](plots/ellipsoidal_lightcurves_top4.png)

![Multi-sector TESS stability (2019–2026)](plots/multisector_stability.png)

## Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas astropy astroquery lightkurve matplotlib requests pytest
pytest -v
```

To re-run the full live query and vetting pipeline against ESA Gaia DR4 TAP and NASA MAST:

```bash
python -m src.query_gaia_clean
python -m src.vet_simbad_tic
python -m src.fetch_tess_and_fit
python -m src.deep_vet_survivors
python -m src.verify_simbad_phaselock
python -m src.multisector_and_sed
python -m src.plot_diagnostics
```

## Citation

> Pinho, R. (2026). *Two Bright (G = 11.5) Gaia DR4 × TESS Non-Eclipsing Ellipsoidal Dark Compact-Companion Candidates (TIC 435074133 and TIC 100518083)* (v1.0.0) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25243224 (Concept DOI: https://doi.org/10.5281/zenodo.25243223)

## AI-Assistance Disclosure

Ricardo Pinho directed the research design, target selection criteria, verification gates, and release scope. AI coding and analysis agents executed the live TAP/MAST queries, harmonic light-curve fitting, plotting, and independent `CLEAN_ROOM` referee cross-checks; all numerical results are reproducible via the bundled scripts and unit tests (`pytest`).

## License

Code is released under the [MIT License](LICENSE). Data tables, documentation, and figures are released under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/).
