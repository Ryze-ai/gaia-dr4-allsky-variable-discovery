# Deep Astrophysical Verification Report: `Gaia DR4 104561395433708544` & Benchmark `V* WX Ari`

> [!IMPORTANT]
> **Summary**:
> 1. **Flagship Discovery (`Gaia DR4 104561395433708544` / `ZTF18acakklx`)** is a previously uncataloged high-Galactic-latitude ($z = -786\ \mathrm{pc}$) **Boyajian-like K-type dust dipper**, exhibiting consistent space- and ground-based sub-micron dust reddening (Gaia error-weighted ODR $\Delta\mathrm{BP}/\Delta\mathrm{RP} = 1.622 \pm 0.054$, $R_G = 1.97 \pm 0.15$, $11.4\sigma$ steeper than grey eclipses; ZTF `field=604` unbiased ODR $\Delta g/\Delta r = 1.35 \pm 0.08$), a 2.8-yr multi-day dimming storm (peaking at $\Delta G = +0.687\ \mathrm{mag}$, ~47% flux drop), and a $\sim 2.0\%$ multi-year secular dust-veil recovery independently confirmed by Gaia DR4 (`Comp1` stability $<0.001\ \mathrm{mag}$) and a five-star color-matched ZTF ensemble.
> 2. **Blind Validation Benchmark (`Gaia DR4 22272502102194432`)** is the known SW Sex / VY Scl cataclysmic variable **`V* WX Ari`** (`Gaia DR3 22272497806324480`, 66 SIMBAD papers), blindly recovered by the discovery pipeline and identified via coordinate cross-matching. It demonstrates pipeline sensitivity while documenting a Gaia DR3 $\to$ DR4 `source_id` split driven by large-amplitude ($\Delta G = -2.67\ \mathrm{mag}$) state changes, together with Gaia DR4 72-epoch XP spectral state decomposition and a 2025 deep low state ($r = 18.55\ \mathrm{mag}$).
> 3. For the full all-sky 1,788-region Gaia DR4 expansion (`403,061,676` sources $\to$ `39` Galactic Gold + `18` Silver discoveries), see [AllSky_GaiaDR4_1788_Regions_Report.md](AllSky_GaiaDR4_1788_Regions_Report.md).

---

## 1. Flagship Discovery: `Gaia DR4 104561395433708544` (`ZTF18acakklx`)

### 1.1 Fundamental Parameters & Multi-Archive Cross-Match

| Property | Measured Value | Source / Notes |
| :--- | :--- | :--- |
| **Equatorial Coordinates (ICRS)** | `RA = 31.7413877°`, `Dec = +25.0522187°` (`02h06m57.93s +25d03m07.99s`) | Aries; high Galactic latitude $l = 143.83^\circ, b = -34.74^\circ$ |
| **Parallax / Distance / Height** | $\varpi = 0.7248 \pm 0.0397\ \mathrm{mas}$ ($\mathrm{SNR} = 18.3$) $\Rightarrow d = 1380 \pm 76\ \mathrm{pc}$ | **$z = -786\ \mathrm{pc}$ below the Galactic plane** (isolated from star-forming regions) |
| **Proper Motion / $v_{\mathrm{tan}}$** | $\mu = 8.02\ \mathrm{mas\ yr^{-1}}$ ($\mu_\alpha^* = +6.835, \mu_\delta = +4.204$) | $v_{\mathrm{tan}} = 52.5\ \mathrm{km\ s^{-1}}$ (old/thick-disk kinematics) |
| **Astrometric & Morphological Purity** | `RUWE = 0.977`, `astrometric_excess_noise = 0.000`, `ipd_frac_multi_peak = 0` | Isolated single point source; NOIRLab Legacy DR10 `type = PSF`; 0 molecular clouds within $2^\circ$ |
| **Multi-Survey Cross-IDs** | `Gaia DR3 104561395433708544`, `ZTF18acakklx`, `2MASS J02065792+2503079`, `AllWISE J020657.92+250307.9`, `PS1 138060317413613221` | Identical DR3 and DR4 `source_id` ($\Delta\theta = 0.06''$, $\Delta G = -0.002$) |
| **SIMBAD / NED / Spectroscopy** | SIMBAD (IDIA): **0 within $167''$**; NED: 0; **DESI DR1: 0; SDSS DR17: 0** | Nearest cataloged object is high-PM star `LP 353-5` at $167''$ |
| **Official Gaia Variability** | DR3 `vari_summary`: **0**; DR4 `vari_classifier_result`: **`NaN` (unclassified)** | All 48 DR4 class probabilities $< 1.1\%$ (`other = 0.011`, `yso = 0.010`, `ecl = 0.007`); no NSS orbit |
| **Literature & Catalog Status** | Checked all 5 aliases (Gaia ID, `ZTF18acakklx`, `ZTF20aaiveqi`, 2MASS, AllWISE) + AAVSO VSX & TNS | **0 papers, 0 prior variable-star entries** |

![Target B 6-Panel Forensic Verification](../results/verify_b/target_b_forensic_deepdive.png)

---

### 1.2 Instrumental Artifact Vetting

Every epoch across 15 years of archival surveys was vetted using exposure-matched control stars, raw CCD quality flags, and field-homogeneity filters:

| Signal / Potential Systematic | Vetting Evidence | Disposition |
| :--- | :--- | :--- |
| **3 Apparent Pan-STARRS1 (2010–2014) Dips** (`MJD 55530, 55805, 56934`) | Same-exposure control stars `Comp1` (`104″`) and `Comp2` (`112″`) dimmed simultaneously on `55530` (`+0.21 mag`) and `56934` (`+2.7–4.1 mag`, thick clouds); `55805` had target `psfQf = 0.193` (chip gap / bad column). | **Rejected** (non-astrophysical) |
| **4 Positive-Difference ZTF ALeRCE Alerts** (`MJD 59384, 60534, 60841`) | All flagged `catflags = 32768` (clouds / calibration failure); `Comp1` shifted `-0.39 mag` on `60841`. Nearby `ZTF20aaiveqi` ($2.5''$ E) is a subtraction dipole artifact (`bogus = 0.68`). | **Rejected** (clouds & dipole) |
| **ZTF Multi-Field Zero-Point Offset** (`field=604` vs. `field=1600`) | 89 overlap `field=1600` frames carry `+0.025 / -0.018 mag` offsets relative to primary `field=604`. Baseline and reddening analyses are restricted to homogeneous **`field=604` (`N = 1,401`)**, while `field=1600` provides independent dual-chip confirmation of the 2018-11 dip (`MJD 58426.34`, $\Delta g = +0.222$). | **Calibrated** |
| **TESS Sector 42 & 43 Flux Drops** (`MJD 59458.6, 59485.6`) | Coincided with mid-sector Earthshine (`11.7×` and `32.2×` median background). Filtering `bg < 1.5 bg_med` yields **5 completely flat usable TESS sectors (`S17, S42, S43, S58, S85`, ~125 d, 2019–2024)**, matching concurrent ZTF observations. | **Rejected** (Earthshine) |
| **Gaia Raw CCD Flags & `scan_sig24 = 5.76`** | All 78 raw `EpochPhotometry` transits share clean CCD flags (`g_n_obs ∈ {8, 9}`, `transit_proc_flags = 564`, `xp_ccd_info_flags = [0 0]`); one prism-corrupted BP/RP epoch (`58186.05`) was excluded; Gaia control star `Comp1` stays stable to `< 0.001 mag` over 7 yr. | **Instrumental drift ruled out** |
| **6 Multi-Transit Gaia DR4 Dips (2016–2018) + 4 Clean ZTF Dips (2018–2022)** | All ZTF dipping frames have `catflags = 0`, low airmass (`1.01–1.08`), clean PSF (`chi ~ 0.55–1.17`), and **exposure-matched control star `Comp1` (`104″` away) remains flat within $|\Delta m| \le 0.016\ \mathrm{mag}$**. | **Verified astrophysical dimming ($>10\text{–}300\sigma$)** |

---

### 1.3 Astrophysical Results

#### 1. 2016–2018 Active Dust-Dimming Storm & 2022 Recurrence
Across 2014–2025 (11 yr), at least **9 independent multi-day dimming events** are verified during a **2.8-yr active storm (2016 February – 2018 November)** plus a **2022 March 2 recurrence**:
* **Peak Event (2017 Dec 14–22, Gaia DR4)**: Four consecutive transits on `MJD 58101.53–58101.85` deepened across 8 hours to **$\Delta G = +0.687\ \mathrm{mag}$ (47% drop)** relative to the 2014–2015 baseline ($\Delta\mathrm{BP} = +0.892, \Delta\mathrm{RP} = +0.554\ \mathrm{mag}$); 8 days later (`MJD 58109.61–58109.86`), three consecutive transits remained $+0.270 \to +0.208\ \mathrm{mag}$ faint — establishing a duration of **$\ge 9$ days**.
* **Multi-Day Resolved Dips (2018 March & Oct–Nov)**:
  * Gaia DR4 captured a **$\ge 7$-day** dip on `MJD 58185.7–58192.5` ($+0.168 \to +0.061\ \mathrm{mag}$).
  * Single-field ZTF `field=604` (referenced to the 2023–2024 baseline) captured a simultaneous three-band dip on 2018 Oct 6 (`MJD 58397.32–58397.41`: $\Delta g = +0.324, \Delta r = +0.202, \Delta i = +0.206\ \mathrm{mag}$; same-frame `Comp1` $+0.016, -0.014, +0.016$; $>12\sigma$), followed 29 days later (`MJD 58422.3–58431.2`) by a **10-day resolved dip** across 9 nights ($\Delta g = +0.157, \Delta r = +0.104, \Delta i = +0.141\ \mathrm{mag}$, independently confirmed on overlap `field=1600` at `MJD 58426.34`, $\Delta g = +0.222\ \mathrm{mag}$; Panel 2b).
* **2022 Recurrence (`MJD 59640.15`)**: After ~3 quiet years, ZTF `field=604` detected a two-band dip ($\Delta g = +0.213, \Delta r = +0.195\ \mathrm{mag}$; `Comp1` $-0.013, -0.003$; $8\text{–}13\sigma$) shortly before solar conjunction.
* **Dipper Asymmetry Metric (Cody et al. 2014)**: $M_{10\%} = +1.376$ (skewness $+2.93$) in Gaia $G$ and $M_{10\%} = +0.439$ (skewness $+3.35$) in ZTF $zi$, far exceeding the classic dipper threshold ($M > +0.25$).

#### 2. Independent Space + Ground Dust Reddening Law via Error-Weighted ODR ($11.4\sigma$ Non-Grey)
Measurement-error-weighted Orthogonal Distance Regression (`scipy.odr`) across unbiased full samples yields:
* **Gaia DR4 (all 69 clean transits)**:
  $$\frac{\Delta\mathrm{BP}}{\Delta\mathrm{RP}} = 1.622 \pm 0.054 \quad (11.4\sigma\text{ above grey eclipses at } 1.00), \qquad R_G \equiv \frac{\Delta G}{\Delta(\mathrm{BP}-\mathrm{RP})} = 1.97 \pm 0.15$$
  **$R_G = 1.97 \pm 0.15$ matches the standard $R_V = 3.1$ ISM value ($R_G = 1.97$; Wang & Chen 2019).**
* **Palomar ZTF `field=604` (all $N = 393$ same-night $\Delta t < 0.25\,$d pairs, zero threshold cut)**:
  $$\frac{\Delta g}{\Delta r} = 1.35 \pm 0.08 \quad (4.2\sigma\text{ above grey } 1.00;\ 1.1\sigma\text{ from standard ISM } A_g/A_r = 1.44)$$
  (Origin-constrained ODR on the 5 simultaneous deep-dip pairs yields $1.39 \pm 0.12$.)
* **Physical implication**: Obscuration is produced by **sub-micron to micron silicate/carbon dust grains ($R_V \approx 3.1\text{–}3.5$)**, ruling out opaque grey eclipses.

#### 3. Boyajian-Like ~2.0% Multi-Year Secular Dust Veil (Gaia + 5-Star ZTF Ensemble)
Masking all discrete dips ($|\Delta m| > 0.07\ \mathrm{mag}$):
* **Gaia DR4 (2014–2020)**: Control star `Comp1` (`N = 77`) stays flat within **`< 0.001 mag`** across all 7 years, while Target B's quiescent baseline dimmed smoothly from `0.000` (2014–15) $\to$ `+0.0051` (2016) $\to$ `+0.0125` (2017) $\to$ **`+0.0208 mag` (2018, $N = 26$)** $\to$ `+0.0194` (2019) $\to$ `+0.0093` (2020).
* **ZTF `field=604` Five-Star Color-Matched Ensemble (2018–2024)**: Removing the `~0.007 mag` red-star instrumental drift using five quiescent field stars (including exact color match `BP-RP = 1.51` control star `Gaia DR4 104562116988210688` plus four stars spanning `BP-RP = 1.04–1.36`) leaves a highly significant **`+0.019–0.023 mag` ($\sim 2.0\%$, $12\text{–}22\sigma$)** monotonic clearing from 2018 to 2023–2024 (`+0.0187 ± 0.0014 mag`, $13.4\sigma$ against the identical-color control star) — matching Gaia DR4's 2018 `+0.0208 mag` depression to **`0.001–0.002 mag`**.
* **Astrophysical parallel**: Combining sharp multi-day sub-micron dust dips with a slow ~2.0% multi-year secular veil directly parallels **Boyajian's Star (`KIC 8462852`)**, with more than twice the maximum single-event depth (47% vs. 22%).

#### 4. Periodicity Exclusion & Host Star Nature
* **Rigid Eclipsing Binary Ruled Out**: Four major 2016–2018 dips aligned closely with $P = 326.86\ \mathrm{d}$ ($\mathrm{O}-\mathrm{C}\ \mathrm{rms} = 1.24\ \mathrm{d}$, $a \approx 0.88\ \mathrm{AU}$), yet all five subsequent predicted cycles in 2019–2024 ($k = +2, +3, +4, +5, +7$) were covered by **`N = 120` clean `field=604` ZTF epochs (126 total) and remained 100% flat ($|\Delta m| < 0.03\ \mathrm{mag}$)**, ruling out rigid periodicity over $1\text{–}1500\ \mathrm{d}$ and favoring a shearing transient debris cloud or exocomet swarm.
* **10-Band Photospheric SED (`0.48–12 μm`) & Forced unWISE**: `PS1 grizy` + `2MASS JHKs` + `AllWISE W1/W2` match a pure K-star photosphere (`W1 - W2 = -0.079 ± 0.049`; 10-yr NEOWISE $\Delta W1 = 0.08\ \mathrm{mag}$ with no thermal echo `+26.8 days` after the 2017 Dec peak; AllWISE `W3` limit $L_{\mathrm{IR}}/L_{\mathrm{bol}} < 1.7\%$; Legacy DR10 forced unWISE `snr_w3 = 0.57, snr_w4 = 0.78`).
* **Host-Star Locus**: Dereddened by Galactic foreground extinction ($A_V = 0.366\ \mathrm{mag}$), Target B lies at $(\mathrm{BP}-\mathrm{RP})_0 = 1.36$, $M_{G,0} = +5.44 \pm 0.12$ ($T_{\mathrm{eff}} \approx 4420\text{–}4520\ \mathrm{K}$, $R_{\mathrm{eff}} \approx 1.31\text{–}1.33\ R_\odot$) — **`+1.1 mag` brighter than the single K4V main sequence**. Medium-resolution optical spectroscopy (15–20 min on a 2–4 m telescope targeting Li I $\lambda 6708$, H$\alpha$, Ca II H&K, $T_{\mathrm{eff}}$, $\log g$, and radial velocity) is required to distinguish an evolving K subgiant, a near-equal-mass K+K binary, or a G9/K1 dwarf with persistent $\Delta A_V \approx 0.88\ \mathrm{mag}$ circumstellar reddening.

---

## 2. Blind Benchmark Validation: `Gaia DR4 22272502102194432` = `V* WX Ari`

![Target A WX Ari Benchmark Validation](../results/verify_a/target_a_wx_ari_benchmark.png)

1. **Identity & Gaia DR3 $\to$ DR4 `source_id` Split**:
   * Cross-matching via `gaiadr4.dr3_neighbourhood` and IDIA SIMBAD identified this source as the known SW Sex / VY Scl cataclysmic variable **`V* WX Ari`** (`Gaia DR3 22272497806324480`, `TIC 387442918`, $\Delta\theta = 0.32''$, 66 papers).
   * Because `WX Ari` brightened by $\Delta G = -2.67\ \mathrm{mag}$ from its 2014–2015 deep low state ($G \approx 18.1$) to its high state ($G \approx 14.9$), **Gaia DR4 assigned it a new `source_id`**. Coordinate-based SIMBAD + `gaiadr4.dr3_neighbourhood` mapping is therefore integrated across [build_dossier.py](../build_dossier.py) and `allsky_pipeline/`.
2. **Independent Physical Recovery & New Archival Measurements**:
   * **TESS Orbital Period Recovery**: Independently recovered the V-shaped grazing-eclipse modulation from TESS Sector 70 ($N = 9,906$ cadences) at $P_{\mathrm{orb}} = 0.139356\ \mathrm{d}\ (3.3445\ \mathrm{h})$, $\mathrm{FAP} = 6.2 \times 10^{-298}$ (literature: $3.3444\ \mathrm{h}$).
   * **Gaia DR4 72-Epoch XP Spectral State Decomposition**: Under uniform gate `gate=[4]`, directly resolves the collapse of the hot blue accretion-disk continuum between high state ($G \approx 14.9, \mathrm{BP}-\mathrm{RP} = 0.53$) and low state ($G \approx 18.1, \mathrm{BP}-\mathrm{RP} = 0.90$; Panel 2).
   * **2025 Deep Low State**: Archival ZTF captures a deep low state in **2025 July–October (`MJD 60856–60951`)**, fading to $r = 18.55, g = 18.50\ \mathrm{mag}$.

---

## 3. Reproducible Scripts & Publication Package

* Target verification & calibration scripts: [verify_target_b.py](../verify_target_b.py), [verify_target_b_part2.py](../verify_target_b_part2.py), [verify_target_b_part3.py](../verify_target_b_part3.py), [verify_tess_target_b.py](../verify_tess_target_b.py), [verify_target_a.py](../verify_target_a.py), [verify_target_b_calibration_odr.py](../verify_target_b_calibration_odr.py)
* Figure generation & discovery scripts: [make_verification_figures.py](../make_verification_figures.py), [make_rnaas_vsx_figures.py](../make_rnaas_vsx_figures.py), [scan_plan_c.py](../scan_plan_c.py), [hunt_anticorr.py](../hunt_anticorr.py), [build_dossier.py](../build_dossier.py)
* RNAAS manuscript, BibTeX, figures & companion tables: `rnaas_package/`
