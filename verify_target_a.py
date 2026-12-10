#!/usr/bin/env python3
"""
Concise benchmark verification for Target A:
  Gaia DR4 22272502102194432 = V* WX Ari (Gaia DR3 22272497806324480, TIC 387442918)
  RA = 41.90096743, Dec = +10.59373266
Documents:
  1. Gaia DR3 -> DR4 source_id change (Delta G = -2.67 mag!)
  2. TESS Sector 42 & 70 recovery of the known 3.344 h orbital period
  3. Gaia DR4 72-epoch BP/RP spectral transition (High State vs Low State)
  4. Complete 2010-2025 (PS1 + Gaia + ZTF + NEOWISE) VY Scl low-state timeline
"""
import io
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import duckdb
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.timeseries import LombScargle

BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "results" / "verify_a"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SID = 22272502102194432
RA = 41.90096742699777
DEC = 10.593732660067065
REGION = "000"

print("=== 1. GAIA DR4 EPOCH PHOTOMETRY + 72-EPOCH XP SPECTRA FOR WX ARI ===")
from build_dossier import fetch_gaia_epoch_phot_and_xp
ep_df, xp = fetch_gaia_epoch_phot_and_xp(SID, REGION)

if ep_df is not None and len(ep_df) > 0:
    ep_df = ep_df.sort_values("mjd_g").copy()
    ep_df["bp_rp"] = ep_df["bp_mag"] - ep_df["rp_mag"]
    ep_df.to_csv(OUT_DIR / "wx_ari_gaia_phot.csv", index=False)
    gm = ep_df["g_mag"]
    print(f"Gaia DR4 N_epochs={len(ep_df)}, G range: {gm.min():.3f} - {gm.max():.3f} (Delta={gm.max()-gm.min():.3f})")
    hi_s = ep_df[ep_df["g_mag"] < 15.2]
    lo_s = ep_df[ep_df["g_mag"] > 17.5]
    print(f"  High state (G<15.2, N={len(hi_s)}): med G={hi_s['g_mag'].median():.3f}, med BP-RP={hi_s['bp_rp'].median():.3f}")
    print(f"  Low state  (G>17.5, N={len(lo_s)}): med G={lo_s['g_mag'].median():.3f}, med BP-RP={lo_s['bp_rp'].median():.3f}")

if xp is not None and len(xp) > 0:
    print(f"XP epoch spectra rows: {len(xp)}")
    np.savez(
        OUT_DIR / "wx_ari_xp_epochs.npz",
        mjd=xp["mjd_xp"].values if "mjd_xp" in xp.columns else np.array([]),
        bp_flux=np.vstack(xp["bp_flux"].values) if "bp_flux" in xp.columns else np.array([]),
        rp_flux=np.vstack(xp["rp_flux"].values) if "rp_flux" in xp.columns else np.array([]),
    )
    print("Saved wx_ari_xp_epochs.npz successfully!")

print("\n=== 2. ZTF + NEOWISE + PS1 FULL TIMELINE FOR WX ARI ===")
r_ztf = requests.get(
    f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{RA:.6f}+{DEC:.6f}+0.0006&FORMAT=CSV",
    timeout=45,
)
ztf = pd.read_csv(io.StringIO(r_ztf.text))
ztf = ztf[ztf["catflags"] == 0].copy()
ztf.to_csv(OUT_DIR / "wx_ari_ztf.csv", index=False)
print(f"ZTF clean N={len(ztf)}, MJD {ztf['mjd'].min():.1f} - {ztf['mjd'].max():.1f}")
for fc, sub in ztf.groupby("filtercode"):
    print(f"  {fc}: N={len(sub)}, min={sub['mag'].min():.3f}, med={sub['mag'].median():.3f}, max={sub['mag'].max():.3f}")
# Identify deep low states (zr > 16.5)
low_z = ztf[(ztf["filtercode"] == "zr") & (ztf["mag"] > 16.5)].sort_values("mjd")
print(f"ZTF-r deep low-state epochs (r > 16.5, N={len(low_z)}):")
if len(low_z) > 0:
    # group by >60 day gaps
    gaps = low_z["mjd"].diff().fillna(0) > 60
    low_z["ep"] = gaps.cumsum()
    for _, grp in low_z.groupby("ep"):
        print(f"  MJD {grp['mjd'].min():.1f} - {grp['mjd'].max():.1f}: N={len(grp)}, max_r={grp['mag'].max():.3f}")

# NEOWISE-R
r_nw = requests.get(
    f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=neowiser_p1bs_psd&spatial=cone&objstr={RA}+{DEC}&radius=3&radunits=arcsec&outfmt=1",
    timeout=45,
)
# Parse IPAC table cleanly
nw_lines = [l for l in r_nw.text.splitlines() if not l.startswith("\\") and l.strip()]
hdr_cols = [c.strip() for c in nw_lines[0].strip("|").split("|")]
nw_rows = []
for l in nw_lines[4:]:
    parts = l.split()
    if len(parts) >= len(hdr_cols):
        nw_rows.append(parts[:len(hdr_cols)])
nw_df = pd.DataFrame(nw_rows, columns=hdr_cols)
for c in ["mjd", "w1mpro", "w2mpro", "w1sigmpro", "w2sigmpro", "qi_fact", "saa_sep"]:
    if c in nw_df.columns:
        nw_df[c] = pd.to_numeric(nw_df[c], errors="coerce")
nw_df.to_csv(OUT_DIR / "wx_ari_neowise.csv", index=False)
print(f"NEOWISE-R single exposures N={len(nw_df)}, W1 range {nw_df['w1mpro'].min():.2f} - {nw_df['w1mpro'].max():.2f}")

print("\n=== 3. TESS SECTORS 42 & 70 ORBITAL PERIOD RECOVERY (P_lit = 0.139351 d = 3.3444 h) ===")
for sec in [42, 70]:
    try:
        url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={RA}&dec={DEC}&y=9&x=9&sector={sec}"
        resp = requests.get(url, timeout=90)
        resp.raise_for_status()
        zf = zipfile.ZipFile(io.BytesIO(resp.content))
        fn = [n for n in zf.namelist() if n.endswith(".fits")][0]
        with fits.open(io.BytesIO(zf.read(fn))) as hdul:
            data = hdul[1].data
            wcs = WCS(hdul[2].header)
            t = np.array(data["TIME"], dtype=float)
            flux = np.array(data["FLUX"], dtype=float)
            qual = np.array(data["QUALITY"], dtype=int)
        tx, ty = wcs.world_to_pixel(SkyCoord(RA * u.deg, DEC * u.deg))
        ix, iy = int(round(float(tx))), int(round(float(ty)))
        good = np.isfinite(t) & (qual == 0) & np.isfinite(flux[:, iy, ix])
        t = t[good]
        mjd = t + 2457000.0 - 2400000.5
        cube = flux[good]
        med_img = np.nanmedian(cube, axis=0)
        mask_t = np.zeros_like(med_img, dtype=bool)
        mask_t[max(0, iy-1):min(9, iy+2), max(0, ix-1):min(9, ix+2)] = True
        bg_mask = (~mask_t) & (med_img <= np.nanpercentile(med_img[~mask_t], 35))
        bg = np.nanmedian(cube[:, bg_mask], axis=1)
        lc = np.nansum(cube[:, max(0, iy-1):min(9, iy+2), max(0, ix-1):min(9, ix+2)], axis=(1, 2)) - 9.0 * bg
        pd.DataFrame({"mjd": mjd, "flux": lc}).to_csv(OUT_DIR / f"wx_ari_tess_s{sec}.csv", index=False)

        # Lomb-Scargle around 2h - 10h (2.4 - 12 cycles/day)
        ls = LombScargle(mjd, lc)
        freq, power = ls.autopower(minimum_frequency=2.0, maximum_frequency=15.0, samples_per_peak=10)
        best_i = int(np.argmax(power))
        p_d = 1.0 / freq[best_i]
        fap = ls.false_alarm_probability(power[best_i])
        print(f"  TESS Sector {sec} (MJD {mjd.min():.1f}-{mjd.max():.1f}, N={len(mjd)}, med_flux={np.nanmedian(lc):.1f}):")
        print(f"    LS best P = {p_d:.6f} d ({p_d*24:.4f} h) | power = {power[best_i]:.4f} | FAP = {fap:.2e}")
    except Exception as e:
        print(f"  TESS Sector {sec} error: {e}")

print("DONE verify_target_a.py!")
