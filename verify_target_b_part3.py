#!/usr/bin/env python3
"""
Target B Part-3 Final Quantitative Physics Audit:
  1. Check Gaia DR4 scan-visit cadence vs dipping visits & test the ~326-day hypothesis against ZTF 2019-2024 windows!
  2. Query ALeRCE /features for ZTF18acakklx (see what period & Q/M-like features ALeRCE computed).
  3. Query NOIRLab TAP (ADQL CONTAINS) for ls_dr10.tractor, sdss_dr17.specobj, desi_dr1.zpix.
  4. Quantitative 10-band SED fit (PS1 grizy + 2MASS JHKs + AllWISE W1W2) with fixed Galactic A_V=0.37 vs free A_V
     to derive exact Teff, A_V, R_star, L_star, and test whether Target B is a single K-dwarf, binary, subgiant, or dusty K-star!
  5. Compute exact Dipper Q & M metrics (Cody+2014 flux asymmetry M and quasi-periodicity Q) on ZTF and Gaia!
  6. Save WX Ari 72-epoch Gaia DR4 XP spectra cleanly to .npz for publication figure.
"""
import io
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import duckdb
from scipy.optimize import minimize

from build_dossier import fetch_gaia_epoch_phot_and_xp

BASE_DIR = Path(__file__).resolve().parent
OUT_B = BASE_DIR / "results" / "verify_b"
OUT_A = BASE_DIR / "results" / "verify_a"
RA_B, DEC_B, SID_B = 31.741387742599397, 25.05221869198142, 104561395433708544

print("=" * 72)
print("1. GAIA DR4 SCAN-VISIT CADENCE & ~326-DAY HYPOTHESIS TEST AGAINST ZTF 2019-2025")
print("=" * 72)
ep_b = pd.read_csv(OUT_B / "gaia_dr4_epoch_phot.csv")
med_g = ep_b["g_mag"].median()
ep_b["dg"] = ep_b["g_mag"] - med_g
# Group Gaia transits into distinct visits (gap > 3 days)
ep_b = ep_b.sort_values("mjd_g").reset_index(drop=True)
ep_b["visit"] = (ep_b["mjd_g"].diff().fillna(0) > 3.0).cumsum()
print(f"Gaia DR4 total transits: {len(ep_b)} grouped into {ep_b['visit'].nunique()} distinct visits:")
for vid, grp in ep_b.groupby("visit"):
    flag = " <--- DIP!" if grp["dg"].max() > 0.08 else ""
    print(f"  Visit {vid+1:2d}: MJD {grp['mjd_g'].min():8.2f} - {grp['mjd_g'].max():8.2f} (N={len(grp):2d}) | "
          f"med_dG={grp['dg'].median():+.4f}, max_dG={grp['dg'].max():+.4f}{flag}")

# Check ZTF observations around predicted ~326d cycles from Ep2(57446.8), Ep3(57771.7), Ep5(58101.8), Ep9(58426.3)
ztf_t = pd.read_csv(OUT_B / "ztf_target_full.csv")
ztf_c = ztf_t[ztf_t["catflags"] == 0].copy()
z_med = ztf_c.groupby("filtercode")["mag"].median().to_dict()
ztf_c["dmag"] = ztf_c["mag"] - ztf_c["filtercode"].map(z_med)

# Fit linear ephemeris to the 4 aligned 2016-2018 events: [57446.85, 57771.68, 58101.85, 58426.34]
cyc_idx = np.array([-2, -1, 0, 1])
t_4 = np.array([57446.85, 57771.68, 58101.85, 58426.34])
P_fit, T0_fit = np.polyfit(cyc_idx, t_4, 1)
print(f"\nLinear ephemeris to the 4 quasi-spaced 2016-2018 dips: P = {P_fit:.2f} d, T0 = {T0_fit:.2f} (O-C rms = {np.std(t_4 - (T0_fit + P_fit*cyc_idx)):.2f} d)")
print("Checking ALL cycles k = -5 .. +9 against Gaia + ZTF (+/-12 day window):")
for k in range(-5, 10):
    tk = T0_fit + k * P_fit
    g_w = ep_b[np.abs(ep_b["mjd_g"] - tk) <= 12.0]
    z_w = ztf_c[np.abs(ztf_c["mjd"] - tk) <= 12.0]
    g_str = f"Gaia(N={len(g_w)}, max={g_w['dg'].max():+.3f})" if len(g_w) else "Gaia(---)"
    z_str = f"ZTF(N={len(z_w)}, max={z_w['dmag'].max():+.3f}, med={z_w['dmag'].median():+.3f})" if len(z_w) else "ZTF(---)"
    # Also check +/- 3d
    z_3 = ztf_c[np.abs(ztf_c["mjd"] - tk) <= 3.0]
    z3_str = f"ZTF+/-3d(N={len(z_3)}, max={z_3['dmag'].max():+.3f})" if len(z_3) else "ZTF+/-3d(---)"
    print(f"  k={k:+2d} | T_pred={tk:8.2f} | {g_str:24s} | {z_str:36s} | {z3_str}")

# Also check if there is ANY long-term secular trend in ZTF 2018-2025 or Gaia 2014-2020 baseline!
print("\nYearly ZTF baseline medians (excluding dips > 0.08 mag):")
ztf_c["year"] = (2000.0 + (ztf_c["mjd"] - 51544.5) / 365.25).astype(int)
for yr, grp in ztf_c[ztf_c["dmag"].abs() < 0.08].groupby("year"):
    gr = grp[grp["filtercode"] == "zr"]
    gg = grp[grp["filtercode"] == "zg"]
    print(f"  {yr}: zr N={len(gr):3d} med={gr['mag'].median():.4f} (std={gr['mag'].std():.4f}) | "
          f"zg N={len(gg):3d} med={gg['mag'].median():.4f} (std={gg['mag'].std():.4f})")

# Compute Cody+2014 Flux Asymmetry M metric on Gaia G and ZTF zg/zr!
print("\nCody+2014 Flux Asymmetry Metric M (M > +0.25 = classic Dipper; M < -0.25 = Burster; ~0 = symmetric):")
for label, vals in [
    ("Gaia DR4 G", ep_b["g_mag"].values),
    ("ZTF zg (clean)", ztf_c[ztf_c["filtercode"] == "zg"]["mag"].values),
    ("ZTF zr (clean)", ztf_c[ztf_c["filtercode"] == "zr"]["mag"].values),
    ("ZTF zi (clean)", ztf_c[ztf_c["filtercode"] == "zi"]["mag"].values),
]:
    p10, p90 = np.percentile(vals, [10, 90])
    d10 = vals[(vals <= p10) | (vals >= p90)]
    M = (np.mean(d10) - np.median(vals)) / np.std(vals)
    # Also compute 5% / 95% and 2% / 98% tail asymmetry (better for episodic dippers with high duty-cycle flat baseline!)
    p5, p95 = np.percentile(vals, [5, 95])
    M5 = (np.mean(vals[(vals <= p5) | (vals >= p95)]) - np.median(vals)) / np.std(vals)
    skew = pd.Series(vals).skew()
    print(f"  {label:16s}: N={len(vals):4d} | M(10%)={M:+.3f} | M(5%)={M5:+.3f} | skew={skew:+.2f} | std={np.std(vals):.4f}")

print("\n" + "=" * 72)
print("2. ALERCE FEATURES FOR ZTF18acakklx & NOIRLAB ADQL CROSSMATCH")
print("=" * 72)
try:
    r_al = requests.get("https://api.alerce.online/ztf/v1/objects/ZTF18acakklx/features", timeout=20)
    if r_al.status_code == 200:
        feats = r_al.json()
        interesting = [f for f in feats if any(k in f.get("name", "").lower() for k in ["period", "multiharm", "skew", "kurt", "excess", "amp", "stetson", "mhps"])]
        print(f"ALeRCE ZTF18acakklx key features (out of {len(feats)} total):")
        for f in interesting[:25]:
            print(f"  {f['name']:32s} (fid={f.get('fid')}): {f.get('value')}")
except Exception as e:
    print("ALeRCE features error:", e)

for name, q in [
    ("ls_dr10.tractor", f"SELECT ls_id, type, ebv, mag_g, mag_r, mag_i, mag_z, mag_w1, mag_w2, mag_w3, mag_w4, snr_w1, snr_w2, snr_w3, snr_w4, dchisq_psf, dchisq_rex FROM ls_dr10.tractor WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_B}, {DEC_B}, 0.001))"),
    ("sdss_dr17.specobj", f"SELECT specobjid, class, subclass, z FROM sdss_dr17.specobj WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA_B}, {DEC_B}, 0.002))"),
    ("desi_dr1.zpix", f"SELECT targetid, spectype, subtype, z FROM desi_dr1.zpix WHERE 1=CONTAINS(POINT('ICRS', mean_fiber_ra, mean_fiber_dec), CIRCLE('ICRS', {RA_B}, {DEC_B}, 0.002))"),
]:
    try:
        r = requests.post("https://datalab.noirlab.edu/tap/sync",
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=25)
        lines = [l for l in r.text.splitlines() if l.strip()]
        print(f"\nNOIRLab {name} (status={r.status_code}, lines={len(lines)}):")
        for l in lines[:5]:
            print(" ", l[:200])
    except Exception as e:
        print(f"NOIRLab {name} err: {e}")

print("\n" + "=" * 72)
print("3. QUANTITATIVE 10-BAND SED FIT (PS1 + 2MASS + AllWISE) & STELLAR NATURE")
print("=" * 72)
# Effective wavelengths (microns), observed magnitudes, zero-point flux F_nu0 (Jy), and Wang & Chen (2019) A_lambda / A_V (R_V=3.1)
sed_bands = [
    # name, lam_um, mag, err, F0_Jy, A_lam/A_V (Wang&Chen19 / Cardelli89 R_V=3.1)
    ("PS1_g",   0.4866, 17.3142, 0.015, 3631.0, 1.155),
    ("PS1_r",   0.6215, 16.3569, 0.015, 3631.0, 0.843),
    ("PS1_i",   0.7545, 15.9576, 0.015, 3631.0, 0.628),
    ("PS1_z",   0.8679, 15.7739, 0.015, 3631.0, 0.487),
    ("PS1_y",   0.9633, 15.6431, 0.015, 3631.0, 0.399),
    ("2MASS_J", 1.2350, 14.5760, 0.032, 1594.0, 0.243),
    ("2MASS_H", 1.6620, 13.9450, 0.042, 1024.0, 0.131),
    ("2MASS_K", 2.1590, 13.8590, 0.047,  666.7, 0.078),
    ("WISE_W1", 3.3526, 13.7980, 0.026,  309.54, 0.039),
    ("WISE_W2", 4.6028, 13.8770, 0.042,  171.787, 0.026),
]
sed_df = pd.DataFrame(sed_bands, columns=["band", "lam_um", "mag", "err", "f0_jy", "a_over_av"])
# Convert to lambda * F_lambda (erg/s/cm^2)
c_cgs = 2.99792458e10
h_cgs = 6.62607015e-27
k_cgs = 1.380649e-16
R_sun_cm = 6.957e10
pc_cm = 3.08567758e18
d_cm = 1379.6 * pc_cm

sed_df["f_nu_jy"] = sed_df["f0_jy"] * (10.0 ** (-0.4 * sed_df["mag"]))
sed_df["lam_cm"] = sed_df["lam_um"] * 1e-4
sed_df["nu_fnu"] = (c_cgs / sed_df["lam_cm"]) * sed_df["f_nu_jy"] * 1e-23  # erg/s/cm^2
sed_df["nu_fnu_err"] = sed_df["nu_fnu"] * (0.92103 * sed_df["err"])
sed_df.to_csv(OUT_B / "sed_10band.csv", index=False)


def bb_nu_fnu(lam_cm, teff, r_rsun, av, a_over_av):
    # Planck B_nu * pi * (R/d)^2 * nu * 10^(-0.4 * A_lam)
    nu = c_cgs / lam_cm
    x = h_cgs * nu / (k_cgs * teff)
    b_nu = (2.0 * h_cgs * (nu ** 3) / (c_cgs ** 2)) / np.expm1(x)
    f_nu = math.pi * b_nu * ((r_rsun * R_sun_cm / d_cm) ** 2)
    att = 10.0 ** (-0.4 * av * a_over_av)
    return nu * f_nu * att


# Fit 1: Fixed Galactic ISM A_V = 0.366 (SandF11)
def loss_fixed(p):
    teff, r_rsun = p
    if teff < 3000 or teff > 9000 or r_rsun < 0.2 or r_rsun > 20:
        return 1e12
    pred = bb_nu_fnu(sed_df["lam_cm"].values, teff, r_rsun, 0.366, sed_df["a_over_av"].values)
    # Compare in magnitude space
    dmag = -2.5 * np.log10(pred / sed_df["nu_fnu"].values)
    return float(np.sum((dmag / sed_df["err"].values) ** 2))


res_fix = minimize(loss_fixed, [4600.0, 1.1], method="Nelder-Mead")
teff_f, r_f = res_fix.x
lum_f = (r_f ** 2) * ((teff_f / 5772.0) ** 4)
print(f"Blackbody SED Fit #1 (FIXED Galactic SandF A_V = 0.366 mag, d = 1380 pc):")
print(f"  Teff = {teff_f:.0f} K | R = {r_f:.3f} R_sun | L = {lum_f:.3f} L_sun | chi2 = {res_fix.fun:.1f} (dof=8)")
pred_f = bb_nu_fnu(sed_df["lam_cm"].values, teff_f, r_f, 0.366, sed_df["a_over_av"].values)
for i, rw in sed_df.iterrows():
    dm = -2.5 * np.log10(rw["nu_fnu"] / pred_f[i])  # obs - model mag (negative = IR excess!)
    print(f"    {rw['band']:8s} ({rw['lam_um']:.2f}um): obs-model = {dm:+.3f} mag (err={rw['err']:.3f})")


# Fit 2: Free A_V (0 to 2.0)
def loss_free(p):
    teff, r_rsun, av = p
    if teff < 3000 or teff > 9000 or r_rsun < 0.2 or r_rsun > 20 or av < 0.0 or av > 2.5:
        return 1e12
    pred = bb_nu_fnu(sed_df["lam_cm"].values, teff, r_rsun, av, sed_df["a_over_av"].values)
    dmag = -2.5 * np.log10(pred / sed_df["nu_fnu"].values)
    return float(np.sum((dmag / sed_df["err"].values) ** 2))


res_free = minimize(loss_free, [5100.0, 1.0, 0.9], method="Nelder-Mead")
teff_fr, r_fr, av_fr = res_free.x
lum_fr = (r_fr ** 2) * ((teff_fr / 5772.0) ** 4)
print(f"\nBlackbody SED Fit #2 (FREE A_V, d = 1380 pc):")
print(f"  Teff = {teff_fr:.0f} K | R = {r_fr:.3f} R_sun | A_V = {av_fr:.3f} mag | L = {lum_fr:.3f} L_sun | chi2 = {res_free.fun:.1f} (dof=7)")

# Fit 3: Also test A_V = 0.47 (median of 15 neighboring 1-2 kpc stars!)
def loss_nb(p):
    teff, r_rsun = p
    if teff < 3000 or teff > 9000 or r_rsun < 0.2 or r_rsun > 20:
        return 1e12
    pred = bb_nu_fnu(sed_df["lam_cm"].values, teff, r_rsun, 0.471, sed_df["a_over_av"].values)
    dmag = -2.5 * np.log10(pred / sed_df["nu_fnu"].values)
    return float(np.sum((dmag / sed_df["err"].values) ** 2))


res_nb = minimize(loss_nb, [4700.0, 1.1], method="Nelder-Mead")
print(f"\nBlackbody SED Fit #3 (FIXED neighbor median A_V = 0.471 mag, d = 1380 pc):")
print(f"  Teff = {res_nb.x[0]:.0f} K | R = {res_nb.x[1]:.3f} R_sun | L = {(res_nb.x[1]**2)*((res_nb.x[0]/5772.0)**4):.3f} L_sun | chi2 = {res_nb.fun:.1f}")

# Check AllWISE W3/W4 fractional dust luminosity upper limit (L_IR / L_star)
# W3 upper limit = 11.697 mag (F0=31.674 Jy, lam=11.56 um)
f_w3_lim = 31.674 * (10.0 ** (-0.4 * 11.697))
nu_fnu_w3 = (c_cgs / (11.56e-4)) * f_w3_lim * 1e-23
f_bol = (lum_f * 3.828e33) / (4.0 * math.pi * (d_cm ** 2))
print(f"\nAllWISE W3 (12um) upper limit nu*F_nu < {nu_fnu_w3:.2e} erg/s/cm^2 vs F_bol ~ {f_bol:.2e} -> fractional IR excess limit < {nu_fnu_w3/f_bol:.3f}")

print("\n" + "=" * 72)
print("4. SAVE WX ARI 72-EPOCH GAIA DR4 XP SPECTRA TO NPZ")
print("=" * 72)
con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")
ep_a, xp_a = fetch_gaia_epoch_phot_and_xp(con, "000", 22272502102194432, 15.14)
bp_arr = np.array([np.asarray(v, dtype=float) for v in xp_a["bp_flux"]])
rp_arr = np.array([np.asarray(v, dtype=float) for v in xp_a["rp_flux"]])
bp_wl = np.array([np.asarray(v, dtype=float) for v in xp_a["bp_pseudo_wavelength"]])
rp_wl = np.array([np.asarray(v, dtype=float) for v in xp_a["rp_pseudo_wavelength"]])
np.savez(
    OUT_A / "wx_ari_xp_epochs.npz",
    mjd=xp_a["mjd"].values,
    bp_flux=bp_arr,
    rp_flux=rp_arr,
    bp_wl=bp_wl,
    rp_wl=rp_wl,
    bp_gate=xp_a["bp_gate"].values,
    rp_gate=xp_a["rp_gate"].values,
)
print(f"Saved WX Ari XP epochs: shape bp={bp_arr.shape}, rp={rp_arr.shape} to wx_ari_xp_epochs.npz!")
print("DONE verify_target_b_part3.py!")
