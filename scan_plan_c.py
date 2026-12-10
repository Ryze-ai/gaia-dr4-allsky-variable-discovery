"""
AstroForensic Plan C — Phase-1 Live Scanner
Cross-Survey Optical-vs-Infrared Contradiction & Gaia DR4 Spectral Shape-Shifter Hunter.

Data sources (all live public APIs, zero model training):
  1. ESA Gaia DR4 VOParquet CDN (VariSummary, GaiaSource, SpuriousSignal, VariClassifierResult,
     EpochPhotometry, XpEpochSpectrumGoldenSample) via DuckDB HTTP range requests.
  2. NASA/IPAC IRSA NEOWISE-R 10-year mid-IR single-exposure photometry (W1 3.4um, W2 4.6um).
  3. NASA/IPAC IRSA ZTF optical light curves (zg, zr, zi).
  4. NOIRLab Astro Data Lab DESI DR1 spectroscopic catalog (desi_dr1.zpix).
  5. DESI Legacy Surveys DR10 deep RGB cutouts.
  6. NASA NED & Gaia DR4 external/variability tables for cross-identification.
"""

import io
import json
import os
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import requests

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4"
S3_LIST_URL = "https://gaia-dr4.eu-1.cdn77-storage.com/"


def list_cdn_parquets(subpath: str) -> list[str]:
    """List all Parquet files under a Gaia DR4 CDN77 prefix with full S3 v2 pagination."""
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    keys: list[str] = []
    token: str | None = None
    while True:
        params = {"list-type": "2", "prefix": f"Gaia/gdr4/{subpath}"}
        if token:
            params["continuation-token"] = token
        r = requests.get(S3_LIST_URL, params=params, timeout=20)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        for c in root.findall(".//s3:Contents", ns):
            k = c.find("s3:Key", ns).text
            if k and k.endswith(".parquet"):
                keys.append(f"{CDN_BASE}/{k.replace('Gaia/gdr4/', '')}")
        trunc = root.findtext(".//s3:IsTruncated", default="false", namespaces=ns)
        if trunc.lower() == "true":
            token = root.findtext(".//s3:NextContinuationToken", default=None, namespaces=ns)
            if not token:
                break
        else:
            break
    return sorted(keys)


def scan_gaia_dr4_regions(regions=("000", "0010", "0011", "0012")) -> pd.DataFrame:
    """Scan Gaia DR4 Parquet partitions directly over HTTP for non-trivial optical/color anomalies."""
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    all_dfs = []

    for reg in regions:
        t0 = time.time()
        vs_files = list_cdn_parquets(f"Variability/VariSummary/data/region={reg}/")
        gs_files = list_cdn_parquets(f"GaiaSource/data/region={reg}/")
        sp_files = list_cdn_parquets(f"SpuriousSignal/data/region={reg}/")
        vc_files = list_cdn_parquets(f"Variability/VariClassifierResult/data/region={reg}/")
        if not (vs_files and gs_files):
            continue

        def sqllist(xs):
            return "[" + ",".join(f"'{x}'" for x in xs) + "]"

        q = f"""
        WITH vc_dedup AS (
            SELECT
                source_id,
                FIRST(classifier_best_class_name) AS vari_class,
                MAX(classifier_best_class_prob) AS vari_prob
            FROM read_parquet({sqllist(vc_files)})
            GROUP BY source_id
        ),
        cand AS (
            SELECT
                v.source_id,
                v.num_selected_g_fov AS n_g,
                v.trimmed_range_mag_g_fov AS range_g,
                v.trimmed_range_mag_bp AS range_bp,
                v.trimmed_range_mag_rp AS range_rp,
                v.skewness_mag_g_fov AS skew_g,
                v.abbe_mag_g_fov AS abbe_g,
                v.pearson_mag_bp_rp AS r_bp_rp,
                v.spearman_bp_rp AS rho_bp_rp,
                v.in_vari_agn, v.in_vari_yso, v.in_vari_long_period_variable AS in_lpv,
                v.in_vari_microlensing AS in_ulens,
                CASE
                    WHEN v.pearson_mag_bp_rp < -0.20 AND v.trimmed_range_mag_bp > 0.20 AND v.trimmed_range_mag_rp > 0.20 THEN 'BP_RP_ANTICORR'
                    WHEN v.abbe_mag_g_fov < 0.30 AND v.trimmed_range_mag_g_fov > 0.80 AND v.skewness_mag_g_fov > 1.0 THEN 'DEEP_DIPPER'
                    WHEN v.abbe_mag_g_fov < 0.30 AND v.trimmed_range_mag_g_fov > 0.80 AND v.skewness_mag_g_fov < -1.0 THEN 'OUTBURSTER'
                    WHEN v.abbe_mag_g_fov < 0.35 AND abs(v.trimmed_range_mag_bp - v.trimmed_range_mag_rp) > 0.55 AND v.trimmed_range_mag_g_fov > 0.35 THEN 'COLOR_ASYM'
                    ELSE 'SMOOTH_OTHER'
                END AS track
            FROM read_parquet({sqllist(vs_files)}) v
            WHERE v.num_selected_g_fov >= 35
              AND v.abbe_mag_g_fov < 0.45
              AND v.in_vari_eclipsing_binary = false
              AND v.in_vari_rrlyrae = false
              AND v.in_vari_cepheid = false
              AND v.in_vari_long_period_variable = false
              AND (
                  (v.pearson_mag_bp_rp < -0.20 AND v.trimmed_range_mag_bp > 0.20 AND v.trimmed_range_mag_rp > 0.20)
                  OR (v.abbe_mag_g_fov < 0.30 AND v.trimmed_range_mag_g_fov > 0.80 AND abs(v.skewness_mag_g_fov) > 1.0)
                  OR (v.abbe_mag_g_fov < 0.35 AND abs(v.trimmed_range_mag_bp - v.trimmed_range_mag_rp) > 0.55 AND v.trimmed_range_mag_g_fov > 0.35)
              )
        )
        SELECT
            '{reg}' AS region,
            c.*,
            g.ra, g.dec, g.phot_g_mean_mag AS g_mag, g.bp_rp,
            g.parallax, g.parallax_over_error AS plx_snr,
            g.pmra, g.pmdec, g.ruwe, g.ipd_frac_multi_peak,
            sp.phot_g_scanangle_sig24 AS scan_sig,
            sp.phot_g_corr_exf AS corr_exf,
            vc.vari_class, vc.vari_prob
        FROM cand c
        JOIN read_parquet({sqllist(gs_files)}) g ON c.source_id = g.source_id
        LEFT JOIN read_parquet({sqllist(sp_files)}) sp ON c.source_id = sp.source_id
        LEFT JOIN vc_dedup vc ON c.source_id = vc.source_id
        WHERE g.phot_g_mean_mag < 18.2
          AND g.dec > -10.0
          AND (g.bp_rp IS NULL OR g.bp_rp < 3.5)
          AND (g.ipd_frac_multi_peak IS NULL OR g.ipd_frac_multi_peak < 10)
          AND (sp.phot_g_corr_exf IS NULL OR abs(sp.phot_g_corr_exf) < 0.45)
          AND (sp.phot_g_scanangle_sig24 IS NULL OR sp.phot_g_scanangle_sig24 < 6.0 OR c.skew_g > 1.5)
          AND (vc.vari_class IS NULL OR vc.vari_class NOT IN ('LPV', 'M', 'ECL', 'RR', 'CEP', 'EA_EB', 'EW', 'RRAB', 'RRC'))
        """
        df_reg = con.execute(q).df()
        print(f"[region={reg}] {time.time()-t0:.1f}s -> {len(df_reg)} clean candidates")
        all_dfs.append(df_reg)

    df = pd.concat(all_dfs, ignore_index=True) if all_dfs else pd.DataFrame()
    return df


def fetch_neowise(ra: float, dec: float, radius_arcsec: float = 3.0) -> pd.DataFrame:
    r = requests.get(
        "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query",
        params={
            "catalog": "neowiser_p1bs_psd",
            "spatial": "cone",
            "objstr": f"{ra:.6f} {dec:.6f}",
            "radius": str(radius_arcsec),
            "radunits": "arcsec",
            "outfmt": "1",
            "selcols": "mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked",
        },
        timeout=25,
    )
    if r.status_code != 200:
        return pd.DataFrame()
    lines = [l for l in r.text.splitlines() if l.strip() and not l.startswith("\\")]
    if len(lines) < 5:
        return pd.DataFrame()
    header = [h.strip() for h in lines[0].strip("|").split("|")]
    rows = []
    for line in lines[4:]:
        parts = line.split()
        if len(parts) == len(header):
            rows.append(parts)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=header)
    for col in ["mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    # Standard NEOWISE quality cuts
    mask = (
        df["qual_frame"].fillna(0) >= 5
    ) & (df["qi_fact"].fillna(0) >= 0.5) & (df["saa_sep"].fillna(0) >= 5)
    if "moon_masked" in df.columns:
        mask &= df["moon_masked"].astype(str).str.startswith("00")
    df = df[mask].dropna(subset=["mjd", "w1mpro"]).sort_values("mjd")
    return df


def bin_neowise_visits(df: pd.DataFrame, gap_days: float = 40.0) -> pd.DataFrame:
    """Group NEOWISE single exposures into 6-monthly sky-scan visits (median MJD/W1/W2)."""
    if df.empty:
        return pd.DataFrame()
    df = df.sort_values("mjd").copy()
    visit_id = (df["mjd"].diff().fillna(0) > gap_days).cumsum()
    agg = df.groupby(visit_id).agg(
        mjd=("mjd", "median"),
        w1=("w1mpro", "median"),
        w1_err=("w1mpro", lambda s: np.std(s) / max(1, np.sqrt(len(s)))),
        w2=("w2mpro", "median"),
        w2_err=("w2mpro", lambda s: np.std(s) / max(1, np.sqrt(len(s)))),
        n_exp=("mjd", "count"),
    )
    agg = agg[agg["n_exp"] >= 3].reset_index(drop=True)
    agg["w1_w2"] = agg["w1"] - agg["w2"]
    return agg


def fetch_ztf(ra: float, dec: float, radius_deg: float = 0.00083) -> pd.DataFrame:
    r = requests.get(
        "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves",
        params={"POS": f"CIRCLE {ra:.6f} {dec:.6f} {radius_deg}", "FORMAT": "CSV"},
        timeout=20,
    )
    if r.status_code != 200 or not r.text.strip():
        return pd.DataFrame()
    df = pd.read_csv(io.StringIO(r.text))
    if df.empty or "catflags" not in df.columns:
        return pd.DataFrame()
    df = df[df["catflags"] == 0].copy()
    return df


def fetch_gaia_epoch_phot(con, region: str, source_id: int) -> pd.DataFrame:
    """Fetch Gaia DR4 EpochPhotometry via O(log N) Parquet footer metadata binary search."""
    ep_files = list_cdn_parquets(f"Photometry/EpochPhotometry/data/region={region}/")
    lo, hi = 0, len(ep_files) - 1
    found = None
    while lo <= hi:
        mid = (lo + hi) // 2
        f = ep_files[mid]
        row = con.execute(
            f"SELECT MIN(CAST(stats_min_value AS BIGINT)), MAX(CAST(stats_max_value AS BIGINT)) "
            f"FROM parquet_metadata('{f}') WHERE path_in_schema = 'source_id'"
        ).fetchone()
        if not row or row[0] is None:
            break
        if source_id < row[0]:
            hi = mid - 1
        elif source_id > row[1]:
            lo = mid + 1
        else:
            found = f
            break
    if found:
        df = con.execute(f"""
            SELECT g_obs_time, g_mag, g_flux, g_flux_error,
                   bp_obs_time, bp_mag, bp_flux, bp_flux_error,
                   rp_obs_time, rp_mag, rp_flux, rp_flux_error, transit_acq_flags
            FROM read_parquet('{found}')
            WHERE source_id = {source_id}
            ORDER BY g_obs_time
        """).df()
        # Gaia DR4 obs_time is days since JD 2455197.5 (TCB) -> MJD = obs_time + 55197.0
        df["mjd_g"] = df["g_obs_time"] + 55197.0
        df["mjd_bp"] = df["bp_obs_time"] + 55197.0
        df["mjd_rp"] = df["rp_obs_time"] + 55197.0
        return df
    return pd.DataFrame()


def fetch_desi_dr1(ra: float, dec: float) -> dict:
    """Query NOIRLab Data Lab DESI DR1 using indexed RA/Dec bounding box (avoids ADQL point() error)."""
    try:
        tol = 0.0015
        q = (
            f"SELECT TOP 1 targetid, spectype, subtype, z, zerr, zwarn "
            f"FROM desi_dr1.zpix "
            f"WHERE mean_fiber_ra BETWEEN {ra - tol:.6f} AND {ra + tol:.6f} "
            f"AND mean_fiber_dec BETWEEN {dec - tol:.6f} AND {dec + tol:.6f}"
        )
        r = requests.post(
            "https://datalab.noirlab.edu/tap/sync",
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
            timeout=15,
        )
        if r.status_code == 200 and "targetid" in r.text:
            df = pd.read_csv(io.StringIO(r.text))
            if len(df) > 0:
                return df.to_dict(orient="records")[0]
    except Exception:
        pass
    return {}


def main():
    print("=== STEP 1: Scanning Gaia DR4 Parquet partitions (4 regions, ~3M sources) ===")
    df = scan_gaia_dr4_regions(("000", "0010", "0011", "0012"))
    print(f"\nTotal clean Plan-C candidates across 4 regions: {len(df)}")
    if df.empty:
        return
    print(df["track"].value_counts().to_string())
    df.to_csv(OUT_DIR / "gaia_dr4_4regions_candidates.csv", index=False)

    # Pick diverse high-signal top candidates (mix of tracks + bright G<16 with epoch XP spectra)
    df["priority_score"] = (
        df["range_g"].fillna(0)
        + np.abs(df["range_bp"].fillna(0) - df["range_rp"].fillna(0))
        + np.where(df["r_bp_rp"].fillna(1) < 0, 2.0 * (-df["r_bp_rp"].fillna(0)), 0.0)
        + np.where(df["g_mag"] < 16.0, 0.8, 0.0)
    )
    top = df.sort_values("priority_score", ascending=False).head(18).reset_index(drop=True)
    print("\n=== STEP 2: Live Cross-Matching Top 18 with NEOWISE-R (10yr Mid-IR) + ZTF + DESI DR1 ===")

    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    # Cache epoch_photometry file bounds per region to avoid repeated metadata scans
    ep_index = {}
    for reg in top["region"].unique():
        files = list_cdn_parquets(f"Photometry/EpochPhotometry/data/region={reg}/")
        bounds = []
        for f in files:
            mn, mx = con.execute(f"SELECT MIN(source_id), MAX(source_id) FROM read_parquet('{f}')").fetchone()
            bounds.append((mn, mx, f))
        ep_index[reg] = bounds

    enriched = []
    for idx, row in top.iterrows():
        sid = int(row["source_id"])
        ra, dec = float(row["ra"]), float(row["dec"])
        reg = row["region"]

        # 1. Gaia DR4 Epoch Photometry
        ep_df = pd.DataFrame()
        for mn, mx, f in ep_index[reg]:
            if mn <= sid <= mx:
                ep_df = con.execute(f"""
                    SELECT g_obs_time, g_mag, bp_obs_time, bp_mag, rp_obs_time, rp_mag
                    FROM read_parquet('{f}') WHERE source_id = {sid} ORDER BY g_obs_time
                """).df()
                ep_df["mjd_g"] = ep_df["g_obs_time"] + 55197.0
                break

        # 2. NEOWISE-R 10yr Mid-IR
        nw_raw = fetch_neowise(ra, dec)
        nw = bin_neowise_visits(nw_raw)

        # 3. ZTF Optical
        ztf = fetch_ztf(ra, dec)

        # 4. DESI DR1
        desi = fetch_desi_dr1(ra, dec)

        # Compute Optical-vs-IR Contradiction metrics on overlapping 2014-2020 baseline!
        nw_n = len(nw)
        dw1 = float(nw["w1"].max() - nw["w1"].min()) if nw_n >= 4 else np.nan
        dw2 = float(nw["w2"].max() - nw["w2"].min()) if nw_n >= 4 else np.nan
        mean_w1w2 = float(nw["w1_w2"].median()) if nw_n >= 4 else np.nan
        dw1w2 = float(nw["w1_w2"].max() - nw["w1_w2"].min()) if nw_n >= 4 else np.nan

        r_opt_ir = np.nan
        n_overlap = 0
        if nw_n >= 4 and not ep_df.empty:
            # Interpolate Gaia G onto NEOWISE visits within Gaia baseline (56860..58870)
            ep_clean = ep_df.dropna(subset=["mjd_g", "g_mag"]).sort_values("mjd_g")
            nw_ov = nw[(nw["mjd"] >= ep_clean["mjd_g"].min() - 30) & (nw["mjd"] <= ep_clean["mjd_g"].max() + 30)]
            if len(nw_ov) >= 4 and len(ep_clean) >= 10:
                g_interp = np.interp(nw_ov["mjd"].values, ep_clean["mjd_g"].values, ep_clean["g_mag"].values)
                if np.std(g_interp) > 0.02 and np.std(nw_ov["w1"].values) > 0.02:
                    r_opt_ir = float(np.corrcoef(g_interp, nw_ov["w1"].values)[0, 1])
                    n_overlap = len(nw_ov)

        rec = row.to_dict()
        rec.update({
            "n_gaia_ep": len(ep_df),
            "n_nw_visits": nw_n,
            "nw_dw1": dw1,
            "nw_dw2": dw2,
            "nw_w1w2_med": mean_w1w2,
            "nw_dw1w2": dw1w2,
            "r_opt_ir": r_opt_ir,
            "n_ov": n_overlap,
            "n_ztf": len(ztf),
            "desi_type": desi.get("spectype", ""),
            "desi_z": desi.get("z", np.nan),
        })
        enriched.append(rec)
        print(
            f"[{idx+1:2d}/{len(top)}] {row['track']:14s} DR4 {sid} G={row['g_mag']:.2f} "
            f"dG={row['range_g']:.2f} r_BPRP={row['r_bp_rp']:+.2f} | "
            f"NW({nw_n:2d}v) dW1={dw1 if not np.isnan(dw1) else -1:.2f} W1-W2={mean_w1w2 if not np.isnan(mean_w1w2) else -9:.2f} "
            f"r(G,W1)={r_opt_ir if not np.isnan(r_opt_ir) else 0:+.2f} | ZTF={len(ztf)} DESI={desi.get('spectype','-')}"
        )

    res_df = pd.DataFrame(enriched)
    res_df.to_csv(OUT_DIR / "planC_crossmatched_top18.csv", index=False)
    print(f"\nSaved enriched cross-match catalog to {OUT_DIR / 'planC_crossmatched_top18.csv'}")


if __name__ == "__main__":
    main()
