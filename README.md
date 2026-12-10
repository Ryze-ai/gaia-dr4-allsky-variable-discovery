# Gaia DR4 All-Sky Variable Star & Dust Dipper Discovery Pipeline

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25037381.svg)](https://doi.org/10.5281/zenodo.25037381)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B-3776ab.svg)](requirements.txt)
[![Data: ESA Gaia DR4](https://img.shields.io/badge/Data-ESA%20Gaia%20DR4%20(1%2C788%20Regions)-0f766e.svg)](results/allsky_dr4/allsky_gold_uncataloged_discoveries.csv)

**Author / Discoverer:** Ruizhe Xu

An end-to-end, streaming multi-survey astronomical discovery and forensic vetting pipeline built on **ESA Gaia DR4** (`VariSummary`, `VariClassifierResult`, `SpuriousSignal`, `GaiaSource`, `EpochPhotometry`, `EpochXp`), cross-validated against **ZTF** (`catflags=0`, single-field homogeneous light curves), **NEOWISE-R** (10-yr mid-IR), **AllWISE / 2MASS**, **Pan-STARRS1**, **TESS**, **NOIRLab Legacy Surveys DR10 / DESI DR1 / SDSS DR17**, **AAVSO VSX**, **GCVS**, **SIMBAD**, **ASAS-SN**, **ALeRCE**, and **NASA NED**.

Designed specifically to recover rare, coherent, large-amplitude **out-of-distribution (OOD)** variable stars — such as **Boyajian-like high-Galactic-latitude dust dippers**, **non-periodic giant occultations**, and **multi-year secular faders/brighteners** — that fall through the cracks of ESA's supervised 48-class `VariClassifierResult` XGBoost pipeline.

---

## Executive Highlights

### 1. Complete All-Sky Gaia DR4 Survey (1,788 / 1,788 Regions)

Streaming directly from ESA Gaia DR4 CDN Parquet partitions via DuckDB HTTP range requests (zero full-archive downloads; Stage 1 completed all 1,788 regions in **6.91 min**):

| Pipeline Stage | Count | Key Criteria & Verification |
| :--- | ---: | :--- |
| **Gaia DR4 `VariSummary` Census** | **403,061,676** | 1,788 / 1,788 partitions (`277,756,221` GVD `VariClassifierResult`; exact match to ESA official `4,437,454` LPV SOS count) |
| **Coherent, Bright, Large-Amplitude** | **166,208** | $N_G \ge 35$, $\mathrm{Abbe}_G < 0.35$, trimmed $\Delta G \ge 0.45\,$mag, median $G < 17.5$ |
| **Non-SOS Candidates (Pass 1A)** | **41,829** | Outside all 7 Gaia SOS modules (`EB`, `RRL`, `CEP`, `LPV`, `YSO`, `AGN`, `ROT`) |
| **Clean ESA-Unclassified (Stage 1)** | **1,824** | Passed `SpuriousSignal`, `corr_exf`, `ipd_frac_multi_peak`, and `VariClassifierResult` OOD cuts (`362` high-lat $\|b\| \ge 20^\circ$, `1,462` low-lat); **100% blind recovery of Target A & Target B** |
| **VSX / GCVS / SIMBAD Uncataloged (Stage 2)** | **600** | Bulk cross-match via Harvard CfA VizieR (`5″`), IDIA SIMBAD TAP (`5″`), and ESA TAP DR3/AllWISE/2MASS (`85` high-lat, `515` low-lat; `16` Gaia DR3→DR4 ID splits detected) |
| **Deep Forensic Vetting Cohort (Stage 3 + 3B)** | **216** | All `85` high-lat + `131` priority low-lat sources vetted with Gaia DR4 `EpochPhotometry`, Siegel/prism-clean ODR, ESA TAP `4″`/`10″` crowding, single-field ZTF, NEOWISE-R, ASAS-SN, Chen+2020, ALeRCE & NED |
| **Verified Galactic Discoveries** | **57** | **`39` Galactic Gold** (`12` high-lat, `27` low-lat) + **`18` Galactic Silver** — cleanly separating `8` LMC/SMC extragalactic variables, `1` QSO (`2610293144675796096`, `p_qso=1.000`, $W1-W2=+1.02$), `2` ASAS-SN external matches, and `147` `4″`-crowded/glitch artifacts |
| **Independent Multi-Survey Confirmation** | **24 / 24 (100.0%)** | **Every single Galactic Gold discovery inside the ZTF northern sky is independently confirmed by ZTF (`catflags=0`)**, and **`27 / 39` (`69.2%`)** show $\ge 3\sigma$ non-grey chromatic dust reddening |

![All-Sky Gaia DR4 1,788-Region Discovery Overview](results/allsky_dr4/figures/allsky_1788_discovery_overview.png)

#### Selected High-Latitude Galactic Gold Discoveries (VSX = 0, SIMBAD = 0, `4″`-Isolated)

| Gaia DR4 `source_id` | $(l, b)$ / $b$ | $G$ Range (mag) | $d$ (pc) | $W1-W2$ | ODR $\Delta\mathrm{BP}/\Delta\mathrm{RP}$ ($Z_{\neq 1}$) | Clean ZTF | Track & Highlights |
| :--- | ---: | :---: | ---: | ---: | :---: | ---: | :--- |
| **`104561395433708544`** *(Flagship Target B)* | $-34.7^\circ$ | `16.40–17.09` | `1,380` | `-0.079` | **`1.622 ± 0.054` (`11.4σ`)** | `1,401` | **Boyajian-like K-type dust dipper** ($z=-786\,$pc, $R_G=1.97\pm0.15$, ~2.0% secular veil, 0 IR excess; submitted to AAVSO VSX) |
| **`6847340813826419200`** | $-29.9^\circ$ | `16.32–19.69` | `4,300` | `-0.045` | `1.38 ± 0.16` (`2.5σ`) | `7` | **Giant 3.37-mag (95.5%) dust eclipse** at high latitude with zero mid-IR excess |
| **`6425134048180444672`** | $-37.2^\circ$ | `17.09–19.81` | — | — | `1.16 ± 0.06` (`2.7σ`) | Southern | **2.72-mag deep V-shaped occultation** at high southern latitude |
| **`6440610262752704896`** | $-29.4^\circ$ | `16.38–18.61` | `312` | `+0.273` | **`1.31 ± 0.04` (`7.0σ`)** | Southern | **Nearby (`312 pc`) M-dwarf 2.23-mag dust dipper** |
| **`578303602511139968`** | $+30.6^\circ$ | `16.05–17.08` | — | `+0.166` | **`1.25 ± 0.03` (`9.6σ`)** | `1,091` | **11-yr continuous +1.0 mag secular brightening** across Gaia + ZTF |

![Top 6 Brand-New All-Sky Gold Uncataloged Discoveries](results/allsky_dr4/figures/allsky_top_gold_dossiers.png)

---

### 2. Flagship Deep-Dive Discovery: `Gaia DR4 104561395433708544` (`ZTF18acakklx`)

One of only **3** verified high-latitude, no-mid-IR-excess Galactic Gold dust dippers across all **403 million** Gaia DR4 `VariSummary` sources:

- **Zero prior cataloging:** `0` SIMBAD entries within `167″`, `0` NED matches, `0` DESI DR1 or SDSS DR17 spectra, `0` AAVSO VSX / TNS / ADS hits prior to submission, Legacy Surveys DR10 `type = PSF`, unclassified in Gaia DR3 and DR4 (all 48 classes `< 1.1%`).
- **Multi-day dust storm + 2022 recurrence:** $\ge 9$ verified dimming episodes during 2016–2018 (peaking on 2017 Dec 14–22 at $\Delta G = +0.687\,$mag, $47\%$ depth, lasting $\ge 9\,$days; 2018 Oct 6 simultaneous 3-band ZTF dip; 2018 Oct 31–Nov 10 resolved 10-day dip confirmed independently on ZTF `field=604` and overlap `field=1600`) plus a 2022 Mar 2 two-band recurrence ($\Delta g = +0.213, \Delta r = +0.195\,$mag). Exposure-matched control star `Comp1` (`Gaia DR4 104561429793447424`, $104''$ away) remained flat within $|\Delta m| \le 0.016\,$mag on every dipping frame and `< 0.001 mag` annually in Gaia DR4.
- **ISM-like sub-micron dust reddening (Error-Weighted ODR):**
  - **Gaia DR4 (`N = 69` clean transits):** $\Delta\mathrm{BP}/\Delta\mathrm{RP} = 1.622 \pm 0.054$ ($11.4\sigma$ steeper than grey eclipses at $1.00$), $R_G = 1.97 \pm 0.15$ (exact match to Wang & Chen 2019 standard ISM $R_G = 1.97$).
  - **ZTF `field=604` (`N = 393` simultaneous pairs):** $\Delta g/\Delta r = 1.35 \pm 0.08$ ($4.2\sigma$ non-grey; ISM $A_g/A_r = 1.44$).
- **Boyajian-like ~2.0% secular dust veil & zero mid-IR excess:** Gaia quiescent baseline dimmed smoothly to $+0.0208\,$mag in 2018 before recovering, while a 5-star color-matched ZTF `field=604` differential ensemble confirms monotonic $+0.019\text{--}0.023\,$mag ($12\text{--}22\sigma$) clearing to 2023–2024. Five predicted 2019–2024 cycles of the 2016–2018 $P = 326.86\,$d track ($N = 120$ clean ZTF epochs) are 100% flat; 10-band SED is purely photospheric ($W1-W2 = -0.079 \pm 0.049$, AllWISE $W3$ $L_{\mathrm{IR}}/L_{\mathrm{bol}} < 1.7\%$, forced unWISE $\mathrm{SNR}_{W3,W4} < 0.8$); 5 clean TESS sectors ($\sim 125\,$d) are flat.
- **Blind Benchmark Validation (Target A):** `Gaia DR4 22272502102194432` was blindly recovered and immediately identified via coordinate cross-match as known SW Sex / VY Scl CV **`V* WX Ari`** (`Gaia DR3 22272497806324480`, 66 SIMBAD papers; revealed Gaia DR3→DR4 `source_id` splitting on large-amplitude variables, permanently mitigated via `gaiadr4.dr3_neighbourhood` across the entire all-sky pipeline).

![RNAAS Figure 1 — Gaia DR4 104561395433708544 Verification](rnaas_package/rnaas_fig1_target_b.png)

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `allsky_pipeline/` | **All-Sky 1,788-Region Pipeline (Stages 1–4):** [`stage1_allsky_scan.py`](allsky_pipeline/stage1_allsky_scan.py), [`stage2_bulk_crossmatch.py`](allsky_pipeline/stage2_bulk_crossmatch.py), [`stage3_epoch_and_forensic_vetting.py`](allsky_pipeline/stage3_epoch_and_forensic_vetting.py), [`stage3b_odr_and_catalog_vetting.py`](allsky_pipeline/stage3b_odr_and_catalog_vetting.py), [`stage4_figures_and_audit.py`](allsky_pipeline/stage4_figures_and_audit.py) |
| `results/allsky_dr4/` | **All-Sky Catalogs, Light Curves & Figures:** [`allsky_gold_uncataloged_discoveries.csv`](results/allsky_dr4/allsky_gold_uncataloged_discoveries.csv) (`39` Galactic Gold), [`allsky_gold_and_silver_discoveries.csv`](results/allsky_dr4/allsky_gold_and_silver_discoveries.csv) (`57` Gold+Silver), [`allsky_stage3_forensic_verified.csv`](results/allsky_dr4/allsky_stage3_forensic_verified.csv) (`216` vetted), [`allsky_uncataloged_candidates.csv`](results/allsky_dr4/allsky_uncataloged_candidates.csv) (`600` uncataloged), [`allsky_1788_region_stats.csv`](results/allsky_dr4/allsky_1788_region_stats.csv), per-star `lightcurves/`, and summary JSONs |
| `rnaas_package/` | **Publication & AAVSO VSX Package for Target B:** [`rnaas_target_b.tex`](rnaas_package/rnaas_target_b.tex), [`refs.bib`](rnaas_package/refs.bib), [`rnaas_fig1_target_b.pdf`](rnaas_package/rnaas_fig1_target_b.pdf), [`companion_tables.tex`](rnaas_package/companion_tables.tex), [`table_dip_events.csv`](rnaas_package/table_dip_events.csv), [`vsx_lightcurve_jd.png`](rnaas_package/vsx_lightcurve_jd.png) |
| `docs/` | **Technical Research Reports:** [`AllSky_GaiaDR4_1788_Regions_Report.md`](docs/AllSky_GaiaDR4_1788_Regions_Report.md) (1,788-region census & Gold catalog), [`Target_B_Verification_Report.md`](docs/Target_B_Verification_Report.md) (flagship Target B & benchmark `V* WX Ari` deep dive) |
| Root `*.py` scripts | Phase-1 discovery, deep multi-survey verification, TESS/XP analysis, ensemble/ODR calibration, and figure generation (`scan_plan_c.py`, `hunt_anticorr.py`, `build_dossier.py`, `verify_target_b*.py`, `verify_tess_target_b.py`, `verify_target_a.py`, `make_verification_figures.py`, `make_rnaas_vsx_figures.py`) |
| `results/verify_b/`, `results/verify_a/`, `results/dossiers/` | Archival multi-survey datasets (Gaia DR4, ZTF, PS1, 2MASS, AllWISE, NEOWISE-R, TESS, 10-band SED, sightline extinction benchmark, and Phase-1 dossiers) |

---

## Quick Reproduction

All figures and statistical checks can be reproduced cleanly from the tracked catalogs and archival light curves in `results/`:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 1. Regenerate all-sky 1,788-region overview & top-6 Gold discovery dossiers (offline)
python allsky_pipeline/stage4_figures_and_audit.py

# 2. Regenerate Target B / Target A deep-dive, RNAAS Figure 1 (PDF+PNG), & VSX JD light curve (offline)
python make_verification_figures.py
python make_rnaas_vsx_figures.py

# 3. Re-run Gaia CCD-flag, 5-star ZTF ensemble, and ODR calibration checks for Target B (live ESA/IRSA + local CSVs)
python verify_target_b_calibration_odr.py
```

To re-run the live all-sky streaming pipeline from scratch against ESA Gaia DR4 CDN, Harvard CfA VizieR, IDIA SIMBAD TAP, ESA Gaia TAP, and IRSA ZTF/NEOWISE:

```bash
python allsky_pipeline/stage1_allsky_scan.py            # Streams all 1,788 Gaia DR4 partitions
python allsky_pipeline/stage2_bulk_crossmatch.py        # VSX + GCVS + SIMBAD + AllWISE/2MASS/DR3
python allsky_pipeline/stage3_epoch_and_forensic_vetting.py
python allsky_pipeline/stage3b_odr_and_catalog_vetting.py  # Siegel ODR + IRSA ZTF/NEOWISE + LMC/SMC/QSO/ASAS-SN
python allsky_pipeline/stage4_figures_and_audit.py
```

---

## Citation

If you use this pipeline, the 57-star all-sky discovery catalog, or the archival datasets in your research, please cite the Zenodo release (**DOI: [`10.5281/zenodo.25037381`](https://doi.org/10.5281/zenodo.25037381)**; Concept DOI for all versions: [`10.5281/zenodo.25037380`](https://doi.org/10.5281/zenodo.25037380)):

```bibtex
@software{xu_2026_gaia_dr4_allsky,
  author       = {Xu, Ruizhe},
  title        = {{Gaia DR4 All-Sky Variable Star \& Dust Dipper Discovery Pipeline}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25037381},
  url          = {https://doi.org/10.5281/zenodo.25037381}
}
```

## Acknowledgments & Data Citations

This work makes use of public archival data from the **European Space Agency (ESA) Gaia Data Release 4 (DR4)**, **Zwicky Transient Facility (ZTF / IRSA)**, **NEOWISE-R**, **AllWISE**, **2MASS**, **Pan-STARRS1 DR2**, **TESS (MAST TESScut)**, **NOIRLab Astro Data Lab (Legacy Surveys DR10, DESI DR1, SDSS DR17)**, **ALeRCE**, **AAVSO VSX**, **GCVS**, **ASAS-SN**, **NASA/IPAC Extragalactic Database (NED)**, and **SIMBAD (IDIA mirror)**.

## License

Released under the [MIT License](LICENSE) — Copyright (c) 2026 Ruizhe Xu.
