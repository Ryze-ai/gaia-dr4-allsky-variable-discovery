#!/usr/bin/env python3
"""
Rigorous astrophysical & skeptic verification for Target B:
  Gaia DR4 104561395433708544 (ZTF18acakklx)
  RA = 31.7413877426, Dec = +25.0522186920
"""
import io
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import duckdb
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.timeseries import LombScargle, BoxLeastSquares

BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "results" / "verify_b"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SID = 104561395433708544
RA = 31.741387742599397
DEC = 25.05221869198142
REGION = "002"

GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
NOIRLAB_TAP = "https://datalab.noirlab.edu/tap/sync"
SIMBAD_TAP = "https://simbad.idia.ac.za/simbad/sim-tap/sync"
HEASARC_TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4"


def tap_csv(url, query, timeout=60):
    r = requests.post(
        url,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        timeout=timeout,
    )
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def get_ztf_lc(ra, dec, radius_arcsec=2.0):
    url = (
        f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
        f"POS=CIRCLE+{ra:.6f}+{dec:.6f}+{radius_arcsec/3600.0:.6f}&FORMAT=CSV"
    )
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text))
    return df


def fetch_gaia_epoch_phot(sid, region):
    """Fetch Gaia DR4 EpochPhotometry via audited build_dossier helper (exact MJD = obs_time + 55197.0)."""
    from build_dossier import fetch_gaia_epoch_phot_and_xp
    ep_df, _ = fetch_gaia_epoch_phot_and_xp(sid, region)
    return ep_df


print("=" * 72)
print("1. GAIA DR4 FULL ASTROMETRY, KINEMATICS, PHOTOMETRY & SPURIOUS SIGNAL")
print("=" * 72)
try:
    q = f"""
    SELECT gs.source_id, gs.ra, gs.dec, gs.parallax, gs.parallax_error, gs.parallax_over_error,
           gs.pm, gs.pmra, gs.pmra_error, gs.pmdec, gs.pmdec_error, gs.ruwe,
           gs.astrometric_excess_noise, gs.astrometric_excess_noise_sig,
           gs.ipd_gof_harmonic_amplitude, gs.ipd_frac_multi_peak, gs.ipd_frac_odd_win,
           gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.bp_rp,
           gs.phot_g_n_obs, gs.phot_bp_n_obs, gs.phot_rp_n_obs,
           gs.phot_bp_rp_excess_factor, gs.visibility_periods_used,
           gs.non_single_star, gs.has_xp_continuous, gs.has_xp_sampled, gs.has_rvs,
           gs.has_epoch_photometry, gs.has_epoch_rv, gs.has_mcmc_gspphot,
           ss.phot_g_corr_exf, ss.phot_g_scan_sig_24, ss.phot_bp_scan_sig_24, ss.phot_rp_scan_sig_24,
           ss.astro_circ_freq_fap, ss.phot_g_scan_freq_fap
    FROM gaiadr4.gaia_source AS gs
    LEFT JOIN gaiadr4.spurious_signal AS ss ON gs.source_id = ss.source_id
    WHERE gs.source_id = {SID}
    """
    gdf = tap_csv(GAIA_TAP, q)
    print(gdf.T.to_string())
    gdf.to_csv(OUT_DIR / "gaia_dr4_source_full.csv", index=False)

    plx = float(gdf["parallax"].iloc[0])
    pm = float(gdf["pm"].iloc[0])
    d_pc = 1000.0 / plx
    v_tan = 4.74047 * pm / plx
    mu = 5.0 * math.log10(d_pc) - 5.0
    m_g = float(gdf["phot_g_mean_mag"].iloc[0]) - mu
    print(f"\nDerived: d = {d_pc:.1f} pc, mu = {mu:.3f}, M_G (uncorr) = {m_g:.3f}, v_tan = {v_tan:.2f} km/s")
except Exception as e:
    print("Gaia DR4 full query error:", e)
    # Fallback without spurious_signal column mismatch
    try:
        q2 = f"SELECT * FROM gaiadr4.gaia_source WHERE source_id = {SID}"
        gdf = tap_csv(GAIA_TAP, q2)
        for col in ["source_id", "ra", "dec", "parallax", "parallax_error", "pm", "pmra", "pmdec", "ruwe",
                    "astrometric_excess_noise", "astrometric_excess_noise_sig",
                    "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak",
                    "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
                    "phot_bp_rp_excess_factor", "non_single_star", "visibility_periods_used"]:
            if col in gdf.columns:
                print(f"  {col}: {gdf[col].iloc[0]}")
        gdf.to_csv(OUT_DIR / "gaia_dr4_source_full.csv", index=False)
        plx = float(gdf["parallax"].iloc[0])
        pm = float(gdf["pm"].iloc[0])
        d_pc = 1000.0 / plx
        v_tan = 4.74047 * pm / plx
        mu = 5.0 * math.log10(d_pc) - 5.0
        m_g = float(gdf["phot_g_mean_mag"].iloc[0]) - mu
        print(f"Derived: d = {d_pc:.1f} pc, mu = {mu:.3f}, M_G (uncorr) = {m_g:.3f}, v_tan = {v_tan:.2f} km/s")
    except Exception as e2:
        print("Gaia fallback error:", e2)

try:
    q_ss = f"SELECT * FROM gaiadr4.spurious_signal WHERE source_id = {SID}"
    ssdf = tap_csv(GAIA_TAP, q_ss)
    print("\nSpuriousSignal full row:")
    print(ssdf.T.to_string())
except Exception as e:
    print("SpuriousSignal query error:", e)

try:
    q_ap = f"SELECT * FROM gaiadr4.ap_xp WHERE source_id = {SID}"
    apdf = tap_csv(GAIA_TAP, q_ap)
    print("\nGaia DR4 ap_xp:")
    print(apdf.T.dropna().to_string())
    apdf.to_csv(OUT_DIR / "gaia_dr4_ap_xp.csv", index=False)
except Exception as e:
    print("ap_xp error:", e)

try:
    q_ap3 = f"SELECT teff_gspphot, logg_gspphot, mh_gspphot, distance_gspphot, ag_gspphot, ebpminrp_gspphot, azero_gspphot, libname_gspphot FROM gaiadr3.astrophysical_parameters WHERE source_id = {SID}"
    ap3 = tap_csv(GAIA_TAP, q_ap3)
    print("\nGaia DR3 astrophysical_parameters:")
    print(ap3.T.to_string())
except Exception as e:
    print("DR3 ap error:", e)

print("\n" + "=" * 72)
print("2. MULTI-SURVEY SED, EXTINCTION, TIC v8.2, LS DR10, 2MASS, ALLWISE, PS1, GALEX, X-RAY")
print("=" * 72)

# NOIRLab Legacy Surveys DR10 tractor (gives SFD ebv, morphological type, grizy + forced W1-W4)
try:
    q_ls = f"""
    SELECT ls_id, type, ra, dec, ebv,
           mag_g, mag_r, mag_i, mag_z, mag_w1, mag_w2, mag_w3, mag_w4,
           snr_g, snr_r, snr_i, snr_z, snr_w1, snr_w2, snr_w3, snr_w4,
           dchisq_psf, dchisq_rex, dchisq_dev, dchisq_exp,
           gaia_phot_g_mean_mag, parallax, pmra, pmdec
    FROM ls_dr10.tractor
    WHERE ra BETWEEN {RA - 0.001:.6f} AND {RA + 0.001:.6f}
      AND dec BETWEEN {DEC - 0.001:.6f} AND {DEC + 0.001:.6f}
    """
    lsdf = tap_csv(NOIRLAB_TAP, q_ls)
    print("\nLegacy Surveys DR10 Tractor:")
    print(lsdf.T.to_string())
    lsdf.to_csv(OUT_DIR / "ls_dr10_tractor.csv", index=False)
except Exception as e:
    print("LS DR10 error:", e)

# 2MASS PSC via IRSA Gator
try:
    r = requests.get(
        f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?"
        f"catalog=fp_psc&spatial=cone&objstr={RA}+{DEC}&radius=5&radunits=arcsec&outfmt=1",
        timeout=30,
    )
    lines = [ln for ln in r.text.splitlines() if not ln.startswith("\\") and ln.strip()]
    print("\n2MASS PSC:")
    for ln in lines[:6]:
        print(" ", ln[:180])
except Exception as e:
    print("2MASS error:", e)

# AllWISE full W1-W4 via NOIRLab allwise.source
try:
    q_aw = f"""
    SELECT designation, ra, dec, w1mpro, w1sigmpro, w1snr,
           w2mpro, w2sigmpro, w2snr, w3mpro, w3sigmpro, w3snr,
           w4mpro, w4sigmpro, w4snr, cc_flags, ext_flg, var_flg, ph_qual,
           j_m_2mass, j_msig_2mass, h_m_2mass, h_msig_2mass, k_m_2mass, k_msig_2mass
    FROM allwise.source
    WHERE ra BETWEEN {RA - 0.002:.6f} AND {RA + 0.002:.6f}
      AND dec BETWEEN {DEC - 0.002:.6f} AND {DEC + 0.002:.6f}
    """
    awdf = tap_csv(NOIRLAB_TAP, q_aw)
    print("\nAllWISE + 2MASS (NOIRLab):")
    print(awdf.T.to_string())
    awdf.to_csv(OUT_DIR / "allwise_full.csv", index=False)
except Exception as e:
    print("AllWISE error:", e)

# MAST TIC v8.2
try:
    r = requests.get(
        f"https://catalogs.mast.stsci.edu/api/v0.1/tic/cone.json?ra={RA}&dec={DEC}&radius=0.003",
        timeout=30,
    )
    js = r.json()
    cols = [c["name"] for c in js.get("info", [])] if isinstance(js, dict) else []
    rows = js.get("data", []) if isinstance(js, dict) else []
    if rows:
        tdf = pd.DataFrame(rows, columns=cols) if isinstance(rows[0], list) else pd.DataFrame(rows)
        keep = [c for c in ["ID", "GAIA", "Tmag", "Vmag", "Bmag", "Jmag", "Hmag", "Kmag",
                            "Teff", "logg", "rad", "mass", "lum", "ebv", "contratio", "dstArcSec"]
                if c in tdf.columns]
        print("\nMAST TIC v8.2:")
        print(tdf[keep].to_string(index=False))
        tdf.to_csv(OUT_DIR / "tic_v82.csv", index=False)
    else:
        print("\nMAST TIC v8.2: no rows")
except Exception as e:
    print("TIC error:", e)

# MAST Pan-STARRS1 DR2 Mean & Detections
try:
    r_m = requests.get(
        f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json?ra={RA}&dec={DEC}&radius=0.001",
        timeout=30,
    ).json()
    m_cols = [c["name"] for c in r_m.get("info", [])]
    m_rows = r_m.get("data", [])
    ps_mean = pd.DataFrame(m_rows, columns=m_cols) if (m_rows and isinstance(m_rows[0], list)) else pd.DataFrame(m_rows)
    keep_m = [c for c in ["objID", "nDetections", "gMeanPSFMag", "gMeanPSFMagErr", "gMeanPSFMagStd",
                          "rMeanPSFMag", "rMeanPSFMagErr", "rMeanPSFMagStd",
                          "iMeanPSFMag", "iMeanPSFMagErr", "iMeanPSFMagStd",
                          "zMeanPSFMag", "zMeanPSFMagErr", "zMeanPSFMagStd",
                          "yMeanPSFMag", "yMeanPSFMagErr", "yMeanPSFMagStd"] if c in ps_mean.columns]
    print("\nPan-STARRS1 DR2 Mean:")
    print(ps_mean[keep_m].T.to_string())
    ps_mean.to_csv(OUT_DIR / "ps1_mean.csv", index=False)

    r_d = requests.get(
        f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.json?ra={RA}&dec={DEC}&radius=0.001&pagesize=500",
        timeout=30,
    ).json()
    d_cols = [c["name"] for c in r_d.get("info", [])]
    d_rows = r_d.get("data", [])
    ps_det = pd.DataFrame(d_rows, columns=d_cols) if (d_rows and isinstance(d_rows[0], list)) else pd.DataFrame(d_rows)
    fmap = {1: "g", 2: "r", 3: "i", 4: "z", 5: "y"}
    if "filterID" in ps_det.columns and "psfFlux" in ps_det.columns:
        ps_det["band"] = ps_det["filterID"].map(fmap)
        ps_det = ps_det[ps_det["psfFlux"] > 0].copy()
        ps_det["psfMag"] = -2.5 * np.log10(ps_det["psfFlux"] / 3631.0)
        ps_det["psfMagErr"] = 1.0857 * ps_det["psfFluxErr"] / ps_det["psfFlux"]
        ps_det.to_csv(OUT_DIR / "ps1_detections.csv", index=False)
        print(f"\nPan-STARRS1 DR2 Detections (N={len(ps_det)}, MJD {ps_det['obsTime'].min():.1f} - {ps_det['obsTime'].max():.1f}):")
        for b, sub in ps_det.groupby("band"):
            med = sub["psfMag"].median()
            sub = sub.copy()
            sub["dmag"] = sub["psfMag"] - med
            faint = sub[sub["dmag"] > 0.08]
            print(f"  PS1-{b}: N={len(sub)}, med={med:.3f}, std={sub['psfMag'].std():.3f}, max_fade={sub['dmag'].max():+.3f} (N_fade>0.08={len(faint)})")
            for _, rw in faint.iterrows():
                print(f"    MJD={rw['obsTime']:.4f} PS1-{b} mag={rw['psfMag']:.3f}+/-{rw['psfMagErr']:.3f} dmag={rw['dmag']:+.3f} infoFlag={rw.get('infoFlag')}")
except Exception as e:
    print("PS1 error:", e)

# GALEX via MAST
try:
    r_g = requests.get(
        f"https://catalogs.mast.stsci.edu/api/v0.1/galex/cone.json?ra={RA}&dec={DEC}&radius=0.005",
        timeout=30,
    ).json()
    print(f"\nGALEX within 18 arcsec: {len(r_g.get('data', []))} rows")
except Exception as e:
    print("GALEX error:", e)

# HEASARC X-ray master check
try:
    q_x = f"""
    SELECT name, ra, dec, exposure, instrument, table_name
    FROM heasarc_master
    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.05))
    """
    # Check ROSAT/Swift/XMM/Chandra catalogs via xray table if heasarc_master differs
    r_x = requests.post(HEASARC_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
        "QUERY": f"SELECT ra, dec, flux, name FROM xray WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.02))"}, timeout=25)
    print(f"\nHEASARC X-ray (status {r_x.status_code}): {r_x.text.strip()[:300]}")
except Exception as e:
    print("HEASARC error:", e)

# SIMBAD 60 arcsec check + nearby clouds/objects within 1 deg
try:
    q_sim = f"""
    SELECT main_id, otype, ra, dec, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC}))*3600 AS dist_arcsec
    FROM basic
    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.05))
    ORDER BY dist_arcsec ASC
    """
    sdf = tap_csv(SIMBAD_TAP, q_sim)
    print(f"\nSIMBAD within 3 arcmin (N={len(sdf)}):")
    print(sdf.head(10).to_string(index=False))
except Exception as e:
    print("SIMBAD error:", e)

# Check known clouds / YSOs within 2 deg in SIMBAD!
try:
    q_cld = f"""
    SELECT main_id, otype, ra, dec, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC})) AS dist_deg
    FROM basic
    WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 2.0))
      AND (otype IN ('MolCld', 'Cld', 'DNe', 'Y*O', 'Y*?', 'TT*', 'Or*', 'Ae*'))
    ORDER BY dist_deg ASC
    """
    cdf = tap_csv(SIMBAD_TAP, q_cld)
    print(f"\nSIMBAD Clouds / YSOs within 2 deg (N={len(cdf)}):")
    print(cdf.head(15).to_string(index=False))
except Exception as e:
    print("SIMBAD cloud/YSO check error:", e)

print("\n" + "=" * 72)
print("3. ZTF COMPARISON STAR CONTROL TEST (EXPOSURE-BY-EXPOSURE)")
print("=" * 72)

# Find 5 nearby Gaia stars of similar brightness (G=15.5-17.0) within 2 arcmin
q_nb = f"""
SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe,
       DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC}))*3600 AS dist_arcsec
FROM gaiadr4.gaia_source
WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.04))
  AND source_id != {SID}
  AND phot_g_mean_mag BETWEEN 15.0 AND 17.2
ORDER BY dist_arcsec ASC
"""
nb_df = tap_csv(GAIA_TAP, q_nb)
print("Nearby Gaia DR4 comparison candidates (within 2.4 arcmin):")
print(nb_df.head(6).to_string(index=False))

ztf_target = get_ztf_lc(RA, DEC, 2.0)
ztf_target.to_csv(OUT_DIR / "ztf_target_full.csv", index=False)
ztf_clean = ztf_target[ztf_target["catflags"] == 0].copy()
print(f"\nTarget ZTF total rows: {len(ztf_target)}, catflags==0: {len(ztf_clean)}")

# Compute baseline median per band & filtercode
med_map = ztf_clean.groupby("filtercode")["mag"].median().to_dict()
mad_map = ztf_clean.groupby("filtercode")["mag"].apply(lambda s: np.median(np.abs(s - np.median(s)))).to_dict()
print("Target ZTF band medians:", {k: round(v, 4) for k, v in med_map.items()})
print("Target ZTF band MADs:   ", {k: round(v, 4) for k, v in mad_map.items()})
ztf_clean["dmag"] = ztf_clean["mag"] - ztf_clean["filtercode"].map(med_map)

# Fetch ZTF light curves for top 3 comparison stars
comp_lcs = {}
for idx, row in nb_df.head(3).iterrows():
    cid = int(row["source_id"])
    cdf = get_ztf_lc(row["ra"], row["dec"], 2.0)
    cdf = cdf[cdf["catflags"] == 0].copy()
    cmed = cdf.groupby("filtercode")["mag"].median().to_dict()
    cdf["dmag"] = cdf["mag"] - cdf["filtercode"].map(cmed)
    comp_lcs[cid] = cdf
    cdf.to_csv(OUT_DIR / f"ztf_comp_{idx+1}_{cid}.csv", index=False)
    print(f"  Comp {idx+1} (sid={cid}, dist={row['dist_arcsec']:.1f}\", G={row['phot_g_mean_mag']:.2f}): N_clean={len(cdf)}, std_g={cdf[cdf['filtercode']=='zg']['dmag'].std():.4f}, std_r={cdf[cdf['filtercode']=='zr']['dmag'].std():.4f}")

# Match on exact expid (or mjd within 0.0005 d) for all Target B dipping points (dmag > 0.08)
dips = ztf_clean[ztf_clean["dmag"] > 0.08].sort_values("mjd")
print(f"\nTarget B ZTF fading points (dmag > 0.08, N={len(dips)}) vs 3 comparison stars on SAME exposure:")
header = f"{'MJD':>11} {'Band':>4} {'Target_dM':>9} {'Err':>6} {'chi':>5} {'airm':>5} {'zpRMS':>6} | {'Comp1_dM':>9} {'Comp2_dM':>9} {'Comp3_dM':>9}"
print(header)
print("-" * len(header))
for _, row in dips.iterrows():
    mjd = row["mjd"]
    fc = row["filtercode"]
    comp_vals = []
    for cid, cdf in comp_lcs.items():
        m = cdf[(cdf["filtercode"] == fc) & (np.abs(cdf["mjd"] - mjd) < 0.0005)]
        if len(m) > 0:
            comp_vals.append(f"{m['dmag'].iloc[0]:+9.4f}")
        else:
            comp_vals.append(f"{'---':>9}")
    print(f"{mjd:11.5f} {fc:>4} {row['dmag']:+9.4f} {row['magerr']:6.4f} {row['chi']:5.2f} {row['airmass']:5.2f} {row['magzprms']:6.4f} | {' '.join(comp_vals)}")

# Also check Target B ZTF BRIGHTENING points (dmag < -0.06) and ALeRCE positive-alert MJDs!
print("\nTarget B ZTF brightest points (dmag < -0.06) vs comparison stars:")
brights = ztf_clean[ztf_clean["dmag"] < -0.06].sort_values("mjd")
print(f"Total clean points with dmag < -0.06: {len(brights)}")
for _, row in brights.head(20).iterrows():
    mjd = row["mjd"]
    fc = row["filtercode"]
    comp_vals = []
    for cid, cdf in comp_lcs.items():
        m = cdf[(cdf["filtercode"] == fc) & (np.abs(cdf["mjd"] - mjd) < 0.0005)]
        comp_vals.append(f"{m['dmag'].iloc[0]:+8.4f}" if len(m) > 0 else f"{'---':>8}")
    print(f"  {mjd:11.5f} {fc:>4} {row['dmag']:+8.4f} err={row['magerr']:.4f} chi={row['chi']:.2f} | {' '.join(comp_vals)}")

# Check windows around the 4 ALeRCE positive-alert MJDs (58727, 59384, 60534, 60842)
print("\nZTF points around ALeRCE positive-alert MJDs (58727, 59384, 60534, 60842):")
for t0 in [58727.48, 59384.46, 60534.41, 60842.47]:
    w = ztf_target[np.abs(ztf_target["mjd"] - t0) < 3.0].sort_values("mjd")
    print(f"  Window around MJD {t0:.2f} (N={len(w)}):")
    for _, rw in w.iterrows():
        dm = rw["mag"] - med_map.get(rw["filtercode"], np.nan)
        print(f"    MJD={rw['mjd']:.5f} {rw['filtercode']} mag={rw['mag']:.4f} (dmag={dm:+.4f}) err={rw['magerr']:.4f} catflags={rw['catflags']} chi={rw['chi']:.2f}")

# Check ALL ZTF points during the 3 main dipping windows (58390-58435 and 59630-59655)
print("\nDetailed ZTF timeline during Oct-Nov 2018 dip episode (MJD 58385 - 58440):")
w1 = ztf_clean[(ztf_clean["mjd"] >= 58385) & (ztf_clean["mjd"] <= 58440)].sort_values("mjd")
for _, rw in w1.iterrows():
    if abs(rw["dmag"]) > 0.04 or (58394 <= rw["mjd"] <= 58402) or (58420 <= rw["mjd"] <= 58433):
        print(f"  MJD={rw['mjd']:.4f} {rw['filtercode']} mag={rw['mag']:.4f} dmag={rw['dmag']:+.4f} +/-{rw['magerr']:.4f}")

print("\nDetailed ZTF timeline during Feb-Mar 2022 dip episode (MJD 59625 - 59660):")
w2 = ztf_clean[(ztf_clean["mjd"] >= 59625) & (ztf_clean["mjd"] <= 59660)].sort_values("mjd")
for _, rw in w2.iterrows():
    print(f"  MJD={rw['mjd']:.4f} {rw['filtercode']} mag={rw['mag']:.4f} dmag={rw['dmag']:+.4f} +/-{rw['magerr']:.4f}")

print("\n" + "=" * 72)
print("4. GAIA DR4 EPOCH PHOTOMETRY FULL DETAIL & EXTINCTION VECTOR FIT")
print("=" * 72)
ep_df = fetch_gaia_epoch_phot(SID, REGION)
if ep_df is not None and len(ep_df) > 0:
    ep_df = ep_df.sort_values("mjd_g").copy()
    ep_df["mjd"] = ep_df["mjd_g"]
    ep_df["g_err"] = 1.085736 * ep_df["g_flux_error"] / np.where(ep_df["g_flux"] > 0, ep_df["g_flux"], np.nan)
    ep_df["bp_err"] = 1.085736 * ep_df["bp_flux_error"] / np.where(ep_df["bp_flux"] > 0, ep_df["bp_flux"], np.nan)
    ep_df["rp_err"] = 1.085736 * ep_df["rp_flux_error"] / np.where(ep_df["rp_flux"] > 0, ep_df["rp_flux"], np.nan)
    med_g = float(np.nanmedian(ep_df["g_mag"]))
    med_bp = float(np.nanmedian(ep_df.loc[ep_df["bp_mag"] > 15.0, "bp_mag"]))
    med_rp = float(np.nanmedian(ep_df.loc[ep_df["rp_mag"] > 14.0, "rp_mag"]))
    ep_df["dg"] = ep_df["g_mag"] - med_g
    ep_df["dbp"] = ep_df["bp_mag"] - med_bp
    ep_df["drp"] = ep_df["rp_mag"] - med_rp
    print(f"Gaia DR4 N_G={len(ep_df)}")
    print(f"Baseline medians: G={med_g:.4f}, BP={med_bp:.4f}, RP={med_rp:.4f}, BP-RP={med_bp-med_rp:.4f}")
    ep_df.to_csv(OUT_DIR / "gaia_dr4_epoch_phot.csv", index=False)

    # Fit reddening vector on clean Gaia epochs (exclude the single corrupted BP/RP spike at 58186.05 where dbp < -1)
    good = ep_df[(ep_df["dbp"] > -0.5) & (ep_df["drp"] > -0.5) & ep_df["dbp"].notna() & ep_df["drp"].notna()].copy()
    dip_g = good[good["dg"] > 0.08]
    # Weighted linear fit forced through 0 and free intercept
    x = good["dg"].values
    y_col = (good["dbp"] - good["drp"]).values
    slope_col_g, intercept_col_g = np.polyfit(x, y_col, 1)
    slope_bp_rp, int_bp_rp = np.polyfit(good["drp"].values, good["dbp"].values, 1)
    slope_bp_g, _ = np.polyfit(good["dg"].values, good["dbp"].values, 1)
    slope_rp_g, _ = np.polyfit(good["dg"].values, good["drp"].values, 1)

    # Also compute uncertainty via bootstrap
    rng = np.random.default_rng(42)
    b_bprp, b_colg = [], []
    for _ in range(2000):
        idx = rng.integers(0, len(good), len(good))
        s1, _ = np.polyfit(good["drp"].values[idx], good["dbp"].values[idx], 1)
        s2, _ = np.polyfit(good["dg"].values[idx], y_col[idx], 1)
        b_bprp.append(s1)
        b_colg.append(s2)

    print(f"\nGaia Reddening Vector (all {len(good)} clean epochs; {len(dip_g)} dip epochs):")
    print(f"  dBP / dRP        = {slope_bp_rp:.3f} +/- {np.std(b_bprp):.3f}  (ISM R_V=3.1 Wang&Chen19 ~ 1.72; R_V=5 ~ 1.45; grey=1.00)")
    print(f"  d(BP-RP) / dG    = {slope_col_g:.3f} +/- {np.std(b_colg):.3f}  (ISM R_V=3.1 ~ 0.50-0.55; R_V=5 ~ 0.35; grey=0.00)")
    print(f"  dBP / dG         = {slope_bp_g:.3f}")
    print(f"  dRP / dG         = {slope_rp_g:.3f}")
    print(f"  Implied R_G = A_G / E(BP-RP) = {1.0/slope_col_g:.2f} +/- {np.std(b_colg)/(slope_col_g**2):.2f} (Standard ISM R_G ~ 1.9-2.0)")

# ZTF reddening vector (pair zg and zr observations within 0.25 day)
zg = ztf_clean[ztf_clean["filtercode"] == "zg"].sort_values("mjd")
zr = ztf_clean[ztf_clean["filtercode"] == "zr"].sort_values("mjd")
zi = ztf_clean[ztf_clean["filtercode"] == "zi"].sort_values("mjd")

pairs_gr = []
for _, rw in zg.iterrows():
    dt = np.abs(zr["mjd"].values - rw["mjd"])
    j = np.argmin(dt)
    if dt[j] < 0.25:
        pairs_gr.append((rw["mjd"], rw["dmag"], zr["dmag"].iloc[j], rw["magerr"], zr["magerr"].iloc[j]))
pgr = pd.DataFrame(pairs_gr, columns=["mjd", "dg", "dr", "eg", "er"])
pgr_dip = pgr[(pgr["dg"] > 0.08) | (pgr["dr"] > 0.08)]
if len(pgr_dip) >= 3:
    s_gr, _ = np.polyfit(pgr["dr"], pgr["dg"], 1)
    s_gr_dip = np.sum(pgr_dip["dg"] * pgr_dip["dr"]) / np.sum(pgr_dip["dr"]**2)
    print(f"\nZTF Reddening Vector (paired within 0.25d: N_all={len(pgr)}, N_dip={len(pgr_dip)}):")
    print(f"  All pairs slope d(zg)/d(zr) = {s_gr:.3f}")
    print(f"  Dip pairs (zero-int) d(zg)/d(zr) = {s_gr_dip:.3f} (ISM R_V=3.1 A_g/A_r ~ 1.44; R_V=5 ~ 1.28; grey=1.00)")
    print(pgr_dip.to_string(index=False))

print("\n" + "=" * 72)
print("5. PERIODICITY AUDIT: BASELINE ROTATION (LS) + DIP PERIOD EXCLUSION TEST")
print("=" * 72)

# A. Lomb-Scargle on ZTF OUTSIDE dips (|dmag| < 0.07) to check rotational spot modulation!
for fc in ["zr", "zg"]:
    sub = ztf_clean[(ztf_clean["filtercode"] == fc) & (ztf_clean["dmag"].abs() < 0.07)]
    ls = LombScargle(sub["mjd"].values, sub["dmag"].values, sub["magerr"].values)
    freq, power = ls.autopower(minimum_frequency=1/200.0, maximum_frequency=5.0, samples_per_peak=10)
    # Exclude exact 1d / 0.5d / 0.33d sidereal aliases when listing top peaks
    order = np.argsort(power)[::-1]
    top_peaks = []
    for k in order:
        p = 1.0 / freq[k]
        if any(abs(p - a) < 0.015 for a in [1.0, 0.5, 0.333, 0.25, 0.997, 0.499]):
            continue
        if all(abs(p - tp[0]) / max(p, tp[0]) > 0.02 for tp in top_peaks):
            fap = ls.false_alarm_probability(power[k])
            top_peaks.append((p, power[k], fap))
        if len(top_peaks) >= 5:
            break
    print(f"\nLomb-Scargle on ZTF-{fc} baseline (|dmag|<0.07, N={len(sub)}):")
    for p, pw, fap in top_peaks:
        print(f"  P = {p:9.4f} d | power = {pw:.4f} | FAP = {fap:.3e}")

# Also Lomb-Scargle on FULL ZTF (including dips)
for fc in ["zr", "zg"]:
    sub = ztf_clean[ztf_clean["filtercode"] == fc]
    ls = LombScargle(sub["mjd"].values, sub["dmag"].values, sub["magerr"].values)
    freq, power = ls.autopower(minimum_frequency=1/1000.0, maximum_frequency=5.0, samples_per_peak=10)
    order = np.argsort(power)[::-1]
    top_peaks = []
    for k in order:
        p = 1.0 / freq[k]
        if any(abs(p - a) < 0.015 for a in [1.0, 0.5, 0.333, 0.25, 0.997, 0.499]):
            continue
        if all(abs(p - tp[0]) / max(p, tp[0]) > 0.02 for tp in top_peaks):
            fap = ls.false_alarm_probability(power[k])
            top_peaks.append((p, power[k], fap))
        if len(top_peaks) >= 5:
            break
    print(f"\nLomb-Scargle on FULL ZTF-{fc} (N={len(sub)}):")
    for p, pw, fap in top_peaks:
        print(f"  P = {p:9.4f} d | power = {pw:.4f} | FAP = {fap:.3e}")

# B. Test candidate dip periods against NON-DIPPING observations!
# Build combined Gaia G + ZTF g/r/i normalized dmag timeline
comb_t = np.concatenate([ep_df["mjd"].values, ztf_clean["mjd"].values])
comb_dm = np.concatenate([ep_df["dg"].values, ztf_clean["dmag"].values])
comb_src = np.array(["Gaia"] * len(ep_df) + list(ztf_clean["filtercode"].values))

# Distinct dip episodes (group dips > 0.12 mag within 15 days)
big_dips = pd.DataFrame({"mjd": comb_t, "dm": comb_dm, "src": comb_src})
big_dips = big_dips[big_dips["dm"] > 0.12].sort_values("mjd")
episodes = []
for _, rw in big_dips.iterrows():
    if not episodes or rw["mjd"] - episodes[-1]["t_end"] > 12.0:
        episodes.append({"t_start": rw["mjd"], "t_end": rw["mjd"], "t_peak": rw["mjd"], "max_dm": rw["dm"], "n": 1, "srcs": {rw["src"]}})
    else:
        episodes[-1]["t_end"] = rw["mjd"]
        episodes[-1]["n"] += 1
        episodes[-1]["srcs"].add(rw["src"])
        if rw["dm"] > episodes[-1]["max_dm"]:
            episodes[-1]["max_dm"] = rw["dm"]
            episodes[-1]["t_peak"] = rw["mjd"]

print("\nDistinct Major Fading Episodes (dmag > 0.12 mag, grouped within 12d):")
for i, e in enumerate(episodes):
    dur = e["t_end"] - e["t_start"]
    dt_prev = e["t_peak"] - episodes[i-1]["t_peak"] if i > 0 else 0.0
    print(f"  Ep {i+1}: MJD {e['t_start']:.2f} - {e['t_end']:.2f} (span={dur:4.2f}d) | peak={e['t_peak']:.2f} | max_dmag={e['max_dm']:+.3f} | N={e['n']} {sorted(e['srcs'])} | dT_prev={dt_prev:6.2f}d")

# Test candidate periods around the major peaks (anchored at deepest dip MJD 58101.85)
print("\nPeriodicity Rejection Test (anchored at deepest dip T0 = 58101.85, checking +/-2d window at every cycle):")
T0 = 58101.85
for P in [17.9515, 29.0, 30.5, 162.5, 307.525, 324.6, 326.0, 330.0, 384.6]:
    # Check how many distinct episodes fall within +/-0.05 phase of T0
    ep_phases = [((e["t_peak"] - T0) / P) % 1.0 for e in episodes]
    ep_dist = [min(ph, 1.0 - ph) for ph in ep_phases]
    n_ep_hit = sum(d < 0.05 for d in ep_dist)
    # Check how many observations fall within +/-1.5 days of predicted eclipse center and are FLAT (|dm|<0.05) vs DIP (dm>0.10)
    phase_d = ((comb_t - T0 + P/2.0) % P) - P/2.0
    in_win = np.abs(phase_d) < 1.5
    n_in = int(np.sum(in_win))
    n_dip = int(np.sum(in_win & (comb_dm > 0.10)))
    n_flat = int(np.sum(in_win & (np.abs(comb_dm) < 0.05)))
    # Count distinct cycles observed as FLAT near predicted phase 0
    cyc_all = np.round((comb_t[in_win] - T0) / P).astype(int)
    cyc_dip = set(np.round((comb_t[in_win & (comb_dm > 0.10)] - T0) / P).astype(int))
    cyc_flat_only = set(cyc_all) - cyc_dip
    print(f"  P={P:8.4f}d | Ep hits (|dph|<0.05): {n_ep_hit}/{len(episodes)} | In +/-1.5d: {n_dip} dip pts vs {n_flat} flat pts | Cycles: {len(cyc_dip)} dip vs {len(cyc_flat_only)} FLAT-ONLY")

print("\nDONE verify_target_b.py!")
