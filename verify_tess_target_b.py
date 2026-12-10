#!/usr/bin/env python3
"""
Fetch and analyze ALL 7 TESS FFI sectors via MAST TESScut for Target B:
  Gaia DR4 104561395433708544 (RA=31.7413877, Dec=+25.0522187)
Checks Gaia neighbors within 2 arcmin for TESS pixel crowding (21"/pix),
extracts optimal background-subtracted light curves per sector,
and searches for dips and rotational/orbital periodicity.
"""
import io
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy.timeseries import LombScargle

BASE_DIR = Path(__file__).resolve().parent
OUT_DIR = BASE_DIR / "results" / "verify_b" / "tess"
OUT_DIR.mkdir(parents=True, exist_ok=True)

RA = 31.741387742599397
DEC = 25.05221869198142
SID = 104561395433708544
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"

# 1. Check Gaia neighbors within 2.5 arcmin (TESS pixels are 21" wide!)
q = f"""
SELECT source_id, ra, dec, phot_g_mean_mag, phot_rp_mean_mag, bp_rp,
       DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {RA}, {DEC}))*3600 AS dist_arcsec
FROM gaiadr4.gaia_source
WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {RA}, {DEC}, 0.042))
  AND phot_g_mean_mag < 18.0
ORDER BY dist_arcsec ASC
"""
r = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=45)
nb = pd.read_csv(io.StringIO(r.text))
print("Gaia DR4 stars (G<18) within 2.5 arcmin of Target B (TESS pixel = 21\"):")
print(nb.to_string(index=False))
nb.to_csv(OUT_DIR / "gaia_neighbors_tess.csv", index=False)

# Compute approximate TESS contamination ratio in 1-pixel (21") and 3x3-pixel (31") radius
# TESS flux ~ 10^(-0.4 * RP)
rp_target = float(nb[nb["source_id"] == SID]["phot_rp_mean_mag"].iloc[0])
f_target = 10 ** (-0.4 * rp_target)
nb["rel_flux"] = 10 ** (-0.4 * nb["phot_rp_mean_mag"]) / f_target
contam_25 = nb[(nb["source_id"] != SID) & (nb["dist_arcsec"] < 25.0)]["rel_flux"].sum()
contam_45 = nb[(nb["source_id"] != SID) & (nb["dist_arcsec"] < 45.0)]["rel_flux"].sum()
print(f"\nTarget B RP={rp_target:.3f}. Contamination flux ratio (<25\"): {contam_25:.3f}, (<45\"): {contam_45:.3f}")

# 2. Query available TESS sectors
sec_r = requests.get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={RA}&dec={DEC}", timeout=30).json()
sectors = [int(s["sector"]) for s in sec_r.get("results", [])]
print(f"\nAvailable TESS sectors ({len(sectors)}): {sectors}")

all_summary = []
for sec in sectors:
    print(f"\n--- Fetching TESS Sector {sec} (11x11 FFI cutout) ---")
    try:
        url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={RA}&dec={DEC}&y=11&x=11&sector={sec}"
        resp = requests.get(url, timeout=90)
        resp.raise_for_status()
        zf = zipfile.ZipFile(io.BytesIO(resp.content))
        fits_names = [n for n in zf.namelist() if n.endswith(".fits")]
        if not fits_names:
            print(f"  No FITS in zip for sector {sec}")
            continue
        raw = zf.read(fits_names[0])
        with fits.open(io.BytesIO(raw)) as hdul:
            data = hdul[1].data
            hdr = hdul[2].header
            wcs = WCS(hdr)
            time_btjd = np.array(data["TIME"], dtype=float)
            flux_cube = np.array(data["FLUX"], dtype=float)  # (N, 11, 11)
            qual = np.array(data["QUALITY"], dtype=int)

        # Target pixel coordinates
        sc = SkyCoord(RA * u.deg, DEC * u.deg)
        tx, ty = wcs.world_to_pixel(sc)
        ix, iy = int(round(float(tx))), int(round(float(ty)))
        print(f"  N_cadences={len(time_btjd)}, target pixel=({tx:.2f}, {ty:.2f}) -> ({ix}, {iy})")

        # Filter good quality cadences
        good = np.isfinite(time_btjd) & (qual == 0) & np.isfinite(flux_cube[:, iy, ix])
        t = time_btjd[good]
        mjd = t + 2457000.0 - 2400000.5  # BTJD -> MJD
        cube = flux_cube[good]
        if len(t) < 20:
            print(f"  Too few valid cadences: {len(t)}")
            continue

        # Median image to identify clean background pixels (lowest 30% of pixels excluding 3x3 around target)
        med_img = np.nanmedian(cube, axis=0)
        mask_tgt = np.zeros_like(med_img, dtype=bool)
        mask_tgt[max(0, iy-1):min(11, iy+2), max(0, ix-1):min(11, ix+2)] = True
        bg_vals = med_img[~mask_tgt]
        thresh = np.nanpercentile(bg_vals, 30)
        bg_mask = (~mask_tgt) & (med_img <= thresh)
        bg_per_frame = np.nanmedian(cube[:, bg_mask], axis=1)

        # Single-pixel (1x1) and 2x2 aperture around target (less contamination for faint G=16.45 star!)
        ap_1x1 = cube[:, iy, ix] - bg_per_frame
        # 2x2 closest pixels to (tx, ty)
        x0 = int(np.floor(float(tx)))
        y0 = int(np.floor(float(ty)))
        x0 = max(0, min(9, x0))
        y0 = max(0, min(9, y0))
        ap_2x2 = np.nansum(cube[:, y0:y0+2, x0:x0+2], axis=(1, 2)) - 4.0 * bg_per_frame

        # Also check 3x3
        ap_3x3 = np.nansum(cube[:, max(0, iy-1):min(11, iy+2), max(0, ix-1):min(11, ix+2)], axis=(1, 2)) - 9.0 * bg_per_frame

        med_1 = np.nanmedian(ap_1x1)
        med_2 = np.nanmedian(ap_2x2)
        med_3 = np.nanmedian(ap_3x3)
        mad_2 = np.nanmedian(np.abs(ap_2x2 - med_2))
        print(f"  MJD range: {mjd.min():.2f} - {mjd.max():.2f} ({mjd.max()-mjd.min():.1f} d), N_good={len(mjd)}")
        print(f"  Median net flux: 1x1={med_1:.2f}, 2x2={med_2:.2f} (MAD={mad_2:.2f}), 3x3={med_3:.2f}, bg_med={np.nanmedian(bg_per_frame):.2f}")

        # Bin to 4-hour bins for clean dip detection on faint T~15.5 star
        bin_edges = np.arange(mjd.min(), mjd.max() + 0.1667, 0.1667)
        bt, bf, be = [], [], []
        for b0, b1 in zip(bin_edges[:-1], bin_edges[1:]):
            m = (mjd >= b0) & (mjd < b1)
            if np.sum(m) >= 3:
                bt.append(np.median(mjd[m]))
                bf.append(np.nanmedian(ap_2x2[m]))
                be.append(1.4826 * np.nanmedian(np.abs(ap_2x2[m] - np.nanmedian(ap_2x2[m]))) / np.sqrt(np.sum(m)))
        bt, bf, be = np.array(bt), np.array(bf), np.array(be)
        bf_med = np.nanmedian(bf)
        bf_mad = 1.4826 * np.nanmedian(np.abs(bf - bf_med))
        # Relative flux drop
        rel_f = bf / bf_med if bf_med > 5.0 else np.full_like(bf, np.nan)
        min_idx = int(np.nanargmin(bf))
        z_min = (bf[min_idx] - bf_med) / bf_mad if bf_mad > 0 else 0.0
        print(f"  4-hr binned (N={len(bt)}): med={bf_med:.2f}, sigma={bf_mad:.2f} ({100*bf_mad/max(bf_med,1):.1f}%), min_bin MJD={bt[min_idx]:.2f} flux={bf[min_idx]:.2f} ({z_min:+.1f} sigma)")

        # Save binned and raw LC
        pd.DataFrame({"mjd": mjd, "flux_1x1": ap_1x1, "flux_2x2": ap_2x2, "flux_3x3": ap_3x3, "bg": bg_per_frame}).to_csv(
            OUT_DIR / f"tess_sec{sec:04d}_raw.csv", index=False
        )
        pd.DataFrame({"mjd": bt, "flux_2x2": bf, "err_2x2": be, "rel_flux": rel_f}).to_csv(
            OUT_DIR / f"tess_sec{sec:04d}_bin4h.csv", index=False
        )

        # Lomb-Scargle on 4-hr binned light curve (0.5d to 15d)
        if len(bt) > 30 and bf_med > 5.0:
            ls = LombScargle(bt, bf)
            freq, power = ls.autopower(minimum_frequency=1/15.0, maximum_frequency=2.0)
            best_i = int(np.argmax(power))
            best_p = 1.0 / freq[best_i]
            fap = ls.false_alarm_probability(power[best_i])
            print(f"  LS peak (0.5-15d): P={best_p:.3f}d, power={power[best_i]:.3f}, FAP={fap:.2e}")
        else:
            best_p, fap = np.nan, np.nan

        all_summary.append({
            "sector": sec, "mjd_min": mjd.min(), "mjd_max": mjd.max(), "n_good": len(mjd),
            "med_1x1": med_1, "med_2x2": med_2, "sigma_4h": bf_mad,
            "frac_err_4h": bf_mad / bf_med if bf_med > 0 else np.nan,
            "min_mjd": bt[min_idx], "min_z": z_min, "ls_p": best_p, "ls_fap": fap
        })
    except Exception as e:
        print(f"  Sector {sec} error: {e}")

sdf = pd.DataFrame(all_summary)
sdf.to_csv(OUT_DIR / "tess_summary.csv", index=False)
print("\n=== TESS 7-SECTOR SUMMARY ===")
print(sdf.to_string(index=False))
