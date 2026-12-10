#!/usr/bin/env python3
"""
Calibration, Multi-Star Ensemble Zero-Point & Error-Weighted ODR Verification
for Gaia DR4 104561395433708544 (ZTF18acakklx):
  1. Exact Gaia TCB -> MJD -> JD reference epoch verification (2455197.5 vs 55197.0)
  2. Raw Gaia DR4 EpochPhotometry CCD quality/rejection flags for Target B
  3. Gaia DR4 EpochPhotometry of control star Comp1 (104561429793447424) baseline stability
  4. ZTF single-field (field=604 vs field=1600) zero-point homogeneity check
  5. Five-star color-matched ZTF differential ensemble secular baseline calibration
  6. Measurement-error-weighted Orthogonal Distance Regression (scipy.odr) for Gaia & ZTF
  7. NEOWISE-R visit cadence check around the Dec 2017 peak dip (MJD 58101.85)
  8. Empirical Pecaut & Mamajek K-star color-magnitude locus comparison
"""
import io
import math
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import duckdb
from scipy import odr
from astropy.time import Time

from build_dossier import list_cdn_parquets, _find_parquet_for_source

BASE_DIR = Path(__file__).resolve().parent
OUT_B = BASE_DIR / "results" / "verify_b"
SID_B = 104561395433708544
COMP1_SID = 104561429793447424
RA_B, DEC_B = 31.741387742599397, 25.05221869198142
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"

print("=" * 76)
print("AUDIT 1: TIME SYSTEM & REFERENCE EPOCH CHECK")
print("=" * 76)
t0 = Time("2010-01-01T00:00:00", scale="tcb")
print(f"2010-01-01T00:00:00 TCB: JD = {t0.jd:.6f}, MJD = {t0.mjd:.6f} (JD - 2400000.5 = {t0.jd - 2400000.5:.6f})")
print("=> Gaia g_obs_time + 55197.0 = exact MJD(TCB); + 2455197.5 = exact JD(TCB).")

print("\n" + "=" * 76)
print("AUDIT 2: RAW GAIA DR4 EPOCHPHOTOMETRY SCHEMA, ALL FLAGS & BP/RP ERRORS")
print("=" * 76)
con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")
ep_files = sorted(list_cdn_parquets("Photometry/EpochPhotometry/data/region=002/"))
f_ep = _find_parquet_for_source(con, ep_files, SID_B)
print(f"Target B EpochPhotometry parquet: {f_ep}")
schema = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{f_ep}')").df()
print("All EpochPhotometry columns:", list(schema["column_name"]))

raw_b = con.execute(f"SELECT * FROM read_parquet('{f_ep}') WHERE source_id = {SID_B} ORDER BY g_obs_time").df()
raw_b.to_csv(OUT_B / "gaia_dr4_epoch_phot_FULL_RAW.csv", index=False)
print(f"Target B rows: {len(raw_b)}")
# Print summary of every flag/boolean/quality column
for col in raw_b.columns:
    if any(k in col.lower() for k in ["flag", "reject", "var", "n_obs", "gate", "window", "status"]):
        vals = raw_b[col].astype(str).value_counts(dropna=False).head(6).to_dict()
        print(f"  {col}: {vals}")

# Check dipping rows specifically for ANY unusual flags or errors!
raw_b["mjd_g"] = raw_b["g_obs_time"] + 55197.0
g_pre = raw_b[raw_b["mjd_g"] < 57300]["g_mag"].median()
raw_b["dg_pre"] = raw_b["g_mag"] - g_pre
raw_b["g_err"] = 1.085736 * raw_b["g_flux_error"] / raw_b["g_flux"]
raw_b["bp_err"] = 1.085736 * raw_b["bp_flux_error"] / raw_b["bp_flux"]
raw_b["rp_err"] = 1.085736 * raw_b["rp_flux_error"] / raw_b["rp_flux"]

print("\nCheck rejected/flagged counts on dipping rows (dg_pre > 0.08):")
dips_raw = raw_b[raw_b["dg_pre"] > 0.08]
print(f"  Total dipping rows: {len(dips_raw)}")
for col in [c for c in raw_b.columns if "flag" in c.lower() or "reject" in c.lower() or "var" in c.lower()]:
    print(f"    {col}: {dips_raw[col].astype(str).value_counts(dropna=False).head(6).to_dict()}")
print("  Dipping rows g_err median/max:", f"{dips_raw['g_err'].median():.4f} / {dips_raw['g_err'].max():.4f}")
print("  Dipping rows bp_err median/max:", f"{dips_raw['bp_err'].median():.4f} / {dips_raw['bp_err'].max():.4f}")
print("  Dipping rows rp_err median/max:", f"{dips_raw['rp_err'].median():.4f} / {dips_raw['rp_err'].max():.4f}")

print("\n" + "=" * 76)
print("AUDIT 3: GAIA DR4 EPOCHPHOTOMETRY OF CONTROL STAR COMP1 (CHECK GAIA ZERO-POINT DRIFT!)")
print("=" * 76)
f_c1 = _find_parquet_for_source(con, ep_files, COMP1_SID)
if f_c1:
    raw_c1 = con.execute(f"SELECT g_obs_time, g_mag, g_flux, g_flux_error FROM read_parquet('{f_c1}') WHERE source_id = {COMP1_SID} ORDER BY g_obs_time").df()
    raw_c1["mjd_g"] = raw_c1["g_obs_time"] + 55197.0
    raw_c1["year"] = (2000.0 + (raw_c1["mjd_g"] - 51544.5) / 365.25).astype(int)
    c1_pre = raw_c1[raw_c1["mjd_g"] < 57300]["g_mag"].median()
    print(f"Comp1 Gaia DR4 N={len(raw_c1)}, pre-2016 med G={c1_pre:.4f}, overall std={raw_c1['g_mag'].std():.4f}")
    for yr, grp in raw_c1.groupby("year"):
        print(f"  Comp1 Gaia {yr}: N={len(grp):2d}, med_dG={grp['g_mag'].median() - c1_pre:+.4f}, std={grp['g_mag'].std():.4f}")
    # Also compare Target B quiet (dg_pre < 0.04) per year
    raw_b["year"] = (2000.0 + (raw_b["mjd_g"] - 51544.5) / 365.25).astype(int)
    print("Target B Gaia DR4 QUIET epochs (dg_pre < 0.045) per year:")
    for yr, grp in raw_b[raw_b["dg_pre"] < 0.045].groupby("year"):
        print(f"  Target Gaia {yr}: N={len(grp):2d}, med_dG={grp['dg_pre'].median():+.4f}, std={grp['dg_pre'].std():.4f}")
else:
    print("Comp1 not found in region 002 parquet!")

print("\n" + "=" * 76)
print("AUDIT 4: ZTF SINGLE-OID / FIELDID / CCDID / QID CHECK (DID A FIELD SWITCH FAKE THE 0.022 MAG VEIL?!)")
print("=" * 76)
ztf_t = pd.read_csv(OUT_B / "ztf_target_full.csv")
ztf_c = ztf_t[ztf_t["catflags"] == 0].copy()
ztf_c["year"] = (2000.0 + (ztf_c["mjd"] - 51544.5) / 365.25).astype(int)
print("ZTF Target B columns:", list(ztf_c.columns))
print("\nBreakdown by (filtercode, oid, field, ccdid, qid):")
print(ztf_c.groupby(["filtercode", "oid", "field", "ccdid", "qid"]).agg(
    n=("mag", "count"),
    mjd_min=("mjd", "min"),
    mjd_max=("mjd", "max"),
    mag_med=("mag", "median"),
    mag_std=("mag", "std"),
).to_string())

# Check yearly baseline INSIDE THE SINGLE DOMINANT OID for zr and zg!
for fc in ["zr", "zg"]:
    dom_oid = ztf_c[ztf_c["filtercode"] == fc]["oid"].value_counts().idxmax()
    sub = ztf_c[(ztf_c["filtercode"] == fc) & (ztf_c["oid"] == dom_oid)].copy()
    base2324 = sub[sub["year"].isin([2023, 2024])]["mag"].median()
    sub["dmag"] = sub["mag"] - base2324
    print(f"\nSINGLE-OID ZTF-{fc} (oid={dom_oid}, N={len(sub)}, quiet |dmag|<0.07) yearly medians:")
    for yr, grp in sub[sub["dmag"].abs() < 0.07].groupby("year"):
        md = grp["dmag"].median()
        err = 1.4826 * np.median(np.abs(grp["dmag"] - md)) / np.sqrt(len(grp))
        print(f"  {yr}: dmag = {md:+.4f} +/- {err:.4f} (N={len(grp):3d})")

print("\n" + "=" * 76)
print("AUDIT 5: 6-STAR ENSEMBLE DIFFERENTIAL AUDIT (INCLUDING COLOR-MATCHED RED K-STARS BP-RP ~ 1.4-1.8!)")
print("=" * 76)
q_ens = f"""
SELECT TOP 25 source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe,
       DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA_B}, {DEC_B}))*3600 AS dist_arcsec
FROM gaiadr4.gaia_source
WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_B}, {DEC_B}, 0.08))
  AND source_id != {SID_B}
  AND phot_g_mean_mag BETWEEN 14.5 AND 17.3
  AND ruwe < 1.2
"""
ens_df = pd.read_csv(io.StringIO(requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_ens}, timeout=30).text))
ens_df["col_diff"] = (ens_df["bp_rp"] - 1.54).abs()
ens_df = ens_df.sort_values("col_diff").head(6)
print("Color-matched nearby Gaia DR4 comparison stars (sorted by |BP-RP - 1.54|):")
print(ens_df.to_string(index=False))

# Fetch ZTF light curves for top 5 color-matched stars + Comp1, and test differential zr & zg (Target - Comp_i) on SAME exposures AND SAME field!
dom_oid_r = ztf_c[ztf_c["filtercode"] == "zr"]["oid"].value_counts().idxmax()
dom_fid_r = int(ztf_c[ztf_c["oid"] == dom_oid_r]["field"].iloc[0])
t_r_dom = ztf_c[(ztf_c["filtercode"] == "zr") & (ztf_c["oid"] == dom_oid_r)].sort_values("mjd")
dom_oid_g = ztf_c[ztf_c["filtercode"] == "zg"]["oid"].value_counts().idxmax()
t_g_dom = ztf_c[(ztf_c["filtercode"] == "zg") & (ztf_c["oid"] == dom_oid_g)].sort_values("mjd")

ens_results = []
for idx, rw in ens_df.head(5).iterrows():
    cid = int(rw["source_id"])
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{rw['ra']:.6f}+{rw['dec']:.6f}+0.0006&FORMAT=CSV"
    cdf = pd.read_csv(io.StringIO(requests.get(url, timeout=45).text))
    cdf = cdf[(cdf["catflags"] == 0) & (cdf["field"] == dom_fid_r)].copy()
    if len(cdf) < 100:
        continue
    # Match zr on exact same exposure (|dt| < 0.0005 d)
    cr = cdf[cdf["filtercode"] == "zr"].sort_values("mjd")
    m = pd.merge_asof(t_r_dom[["mjd", "mag"]], cr[["mjd", "mag"]], on="mjd", tolerance=0.0005, suffixes=("_t", "_c")).dropna()
    m["diff"] = m["mag_t"] - m["mag_c"]
    m["year"] = (2000.0 + (m["mjd"] - 51544.5) / 365.25).astype(int)
    b2324 = m[m["year"].isin([2023, 2024])]["diff"].median()
    m["dd"] = m["diff"] - b2324
    # Quiet points
    mq = m[m["dd"].abs() < 0.07]
    d18 = mq[mq["year"] == 2018]["dd"].median()
    e18 = 1.4826 * np.median(np.abs(mq[mq["year"] == 2018]["dd"] - d18)) / np.sqrt(max(1, len(mq[mq["year"] == 2018])))
    d19 = mq[mq["year"] == 2019]["dd"].median()
    d21 = mq[mq["year"] == 2021]["dd"].median()
    d22 = mq[mq["year"] == 2022]["dd"].median()
    d24 = mq[mq["year"] == 2024]["dd"].median()
    # Also check comp star's own 2018 vs 2024 shift
    cr["year"] = (2000.0 + (cr["mjd"] - 51544.5) / 365.25).astype(int)
    c_shift = cr[cr["year"] == 2018]["mag"].median() - cr[cr["year"].isin([2023, 2024])]["mag"].median()
    print(f"  Comp sid={cid} (G={rw['phot_g_mean_mag']:.2f}, BP-RP={rw['bp_rp']:.2f}, d={rw['dist_arcsec']:.0f}\"): "
          f"d(T-C) 2018={d18:+.4f}+/-{e18:.4f}, 2019={d19:+.4f}, 2021={d21:+.4f}, 2022={d22:+.4f}, 2024={d24:+.4f} | Comp_own(18-24)={c_shift:+.4f}")
    ens_results.append((cid, rw["bp_rp"], d18, e18, c_shift))

print("\n" + "=" * 76)
print("AUDIT 6: WEIGHTED ORTHOGONAL DISTANCE REGRESSION (ODR) FOR DUST REDDENING VECTOR!")
print("=" * 76)
# Gaia DR4 clean transits with EXACT bp_err, rp_err, g_err
med_bp = raw_b[raw_b["bp_mag"] > 15]["bp_mag"].median()
med_rp = raw_b[raw_b["rp_mag"] > 14]["rp_mag"].median()
med_g = raw_b["g_mag"].median()
clean = raw_b[(raw_b["bp_mag"] > 15) & (raw_b["rp_mag"] > 14) & raw_b["bp_err"].notna() & raw_b["rp_err"].notna() & (raw_b["bp_err"] > 0) & (raw_b["rp_err"] > 0)].copy()
clean["dg"] = clean["g_mag"] - med_g
clean["dbp"] = clean["bp_mag"] - med_bp
clean["drp"] = clean["rp_mag"] - med_rp
clean["dcol"] = clean["dbp"] - clean["drp"]
clean["col_err"] = np.sqrt(clean["bp_err"]**2 + clean["rp_err"]**2)

def lin_func(B, x):
    return B[0] * x + B[1]

# 6a. ODR for dBP vs dRP (using actual measurement errors sx=rp_err, sy=bp_err)
data_bprp = odr.RealData(clean["drp"].values, clean["dbp"].values, sx=clean["rp_err"].values, sy=clean["bp_err"].values)
out_bprp = odr.ODR(data_bprp, odr.Model(lin_func), beta0=[1.6, 0.0]).run()
print(f"Gaia DR4 ODR (N={len(clean)}, error-weighted): dBP/dRP = {out_bprp.beta[0]:.4f} +/- {out_bprp.sd_beta[0]:.4f} (int={out_bprp.beta[1]:+.4f}, red_chi2={out_bprp.res_var:.2f})")

# Compare with ODR on DIP epochs only (dg > 0.06)
cdip = clean[clean["dg"] > 0.06]
data_bprp_d = odr.RealData(cdip["drp"].values, cdip["dbp"].values, sx=cdip["rp_err"].values, sy=cdip["bp_err"].values)
out_bprp_d = odr.ODR(data_bprp_d, odr.Model(lin_func), beta0=[1.6, 0.0]).run()
print(f"Gaia DR4 ODR (DIP-ONLY N={len(cdip)}):         dBP/dRP = {out_bprp_d.beta[0]:.4f} +/- {out_bprp_d.sd_beta[0]:.4f}")

# 6b. ODR for d(BP-RP) vs dG -> R_G = dG / d(BP-RP)
data_colg = odr.RealData(clean["dg"].values, clean["dcol"].values, sx=clean["g_err"].values, sy=clean["col_err"].values)
out_colg = odr.ODR(data_colg, odr.Model(lin_func), beta0=[0.5, 0.0]).run()
rg_odr = 1.0 / out_colg.beta[0]
rg_err = out_colg.sd_beta[0] / (out_colg.beta[0] ** 2)
print(f"Gaia DR4 ODR: d(BP-RP)/dG = {out_colg.beta[0]:.4f} +/- {out_colg.sd_beta[0]:.4f}  =>  R_G = {rg_odr:.2f} +/- {rg_err:.2f}")

# 6c. ZTF ODR for paired dg vs dr AND dg vs di (single dominant OID / clean catflags=0)
z_med = ztf_c.groupby("filtercode")["mag"].median().to_dict()
ztf_c["dmag"] = ztf_c["mag"] - ztf_c["filtercode"].map(z_med)
zg = ztf_c[ztf_c["filtercode"] == "zg"].sort_values("mjd")
zr = ztf_c[ztf_c["filtercode"] == "zr"].sort_values("mjd")
zi = ztf_c[ztf_c["filtercode"] == "zi"].sort_values("mjd")

pairs_gr = []
for _, rw in zg.iterrows():
    dt = np.abs(zr["mjd"].values - rw["mjd"])
    j = int(np.argmin(dt))
    if dt[j] < 0.25:
        pairs_gr.append((zr["dmag"].iloc[j], rw["dmag"], zr["magerr"].iloc[j], rw["magerr"]))
pgr = pd.DataFrame(pairs_gr, columns=["dr", "dg", "er", "eg"])
pgr_dip = pgr[(pgr["dg"] > 0.07) | (pgr["dr"] > 0.07)]
# ODR forced through 0 (beta0=[1.44]) on dip pairs
def lin0(B, x):
    return B[0] * x
out_zgr = odr.ODR(odr.RealData(pgr_dip["dr"].values, pgr_dip["dg"].values, sx=pgr_dip["er"].values, sy=pgr_dip["eg"].values), odr.Model(lin0), beta0=[1.44]).run()
print(f"ZTF ODR (dip pairs N={len(pgr_dip)}, zero-int): d(zg)/d(zr) = {out_zgr.beta[0]:.3f} +/- {out_zgr.sd_beta[0]:.3f} (ISM R_V=3.1: 1.44)")

# Check zg vs zi pairs
pairs_gi = []
for _, rw in zg.iterrows():
    dt = np.abs(zi["mjd"].values - rw["mjd"])
    j = int(np.argmin(dt))
    if dt[j] < 0.25:
        pairs_gi.append((zi["dmag"].iloc[j], rw["dmag"], zi["magerr"].iloc[j], rw["magerr"]))
pgi = pd.DataFrame(pairs_gi, columns=["di", "dg", "ei", "eg"])
pgi_dip = pgi[(pgi["dg"] > 0.07) | (pgi["di"] > 0.07)]
if len(pgi_dip) >= 2:
    out_zgi = odr.ODR(odr.RealData(pgi_dip["di"].values, pgi_dip["dg"].values, sx=pgi_dip["ei"].values, sy=pgi_dip["eg"].values), odr.Model(lin0), beta0=[1.85]).run()
    print(f"ZTF ODR (dip pairs N={len(pgi_dip)}, zero-int): d(zg)/d(zi) = {out_zgi.beta[0]:.3f} +/- {out_zgi.sd_beta[0]:.3f} (ISM R_V=3.1 A_g/A_i ~ 1.84)")
    print(pgi_dip.to_string(index=False))

print("\n" + "=" * 76)
print("AUDIT 7: NEOWISE-R EXACT VISIT DATES VS DEC 2017 DEEP DIP (MJD 58101.85)")
print("=" * 76)
from scan_plan_c import fetch_neowise, bin_neowise_visits
nw_raw = fetch_neowise(RA_B, DEC_B)
nw_bin = bin_neowise_visits(nw_raw)
print("NEOWISE-R visits near 2016-2019 (MJD 57300 - 58600):")
nw_sub = nw_bin[(nw_bin["mjd"] >= 57300) & (nw_bin["mjd"] <= 58600)]
print(nw_sub.to_string(index=False))
closest_i = int(np.argmin(np.abs(nw_bin["mjd"].values - 58101.85)))
print(f"Closest NEOWISE visit to Dec 2017 peak (MJD 58101.85): MJD {nw_bin['mjd'].iloc[closest_i]:.2f} (dt = {nw_bin['mjd'].iloc[closest_i]-58101.85:+.1f} d), W1={nw_bin['w1'].iloc[closest_i]:.3f}, W2={nw_bin['w2'].iloc[closest_i]:.3f}")
print(f"Overall NEOWISE W1 median={nw_bin['w1'].median():.3f} (std={nw_bin['w1'].std():.3f}), W2 median={nw_bin['w2'].median():.3f} (std={nw_bin['w2'].std():.3f})")

print("\nDONE verify_target_b_calibration_odr.py!")
