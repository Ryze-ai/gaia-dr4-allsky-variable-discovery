"""
AstroForensic All-Sky Gaia DR4 Pipeline — Stage 3:
Deep Multi-Epoch Gaia DR4 ODR Physics, ESA TAP 10" Crowding Audit,
ZTF (catflags=0, single-field) & NEOWISE-R (10-yr) Forensic Cross-Validation.

Operates on the full uncataloged high-latitude cohort + top low-latitude anomalies
from Stage 2 (plus benchmarks Target A & Target B), with per-source JSON checkpointing.
"""

import argparse
import io
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import requests
from scipy import odr

ROOT_DIR = Path(__file__).resolve().parent.parent
if str(ROOT_DIR) not in sys.path:
    sys.path.insert(0, str(ROOT_DIR))
from scan_plan_c import fetch_neowise, bin_neowise_visits, fetch_ztf
from build_dossier import _find_parquet_for_source

BASE_DIR = ROOT_DIR / "results" / "allsky_dr4"
CKPT_DIR = BASE_DIR / "ckpt_stage3"
LC_DIR = BASE_DIR / "lightcurves"
CKPT_DIR.mkdir(exist_ok=True)
LC_DIR.mkdir(exist_ok=True)

EPOCH_MANIFEST_PATH = BASE_DIR / "epoch_manifest.json"
MAX_WORKERS = 10


def _linear_model(B, x):
    return B[0] * x + B[1]


def fit_odr_slope(x, y, sx, sy):
    """Measurement-error-weighted Orthogonal Distance Regression with MAD outlier rejection."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sx = np.asarray(sx, dtype=float)
    sy = np.asarray(sy, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(sx) & np.isfinite(sy) & (sx > 0) & (sy > 0)
    x, y, sx, sy = x[ok], y[ok], sx[ok], sy[ok]
    if len(x) < 6 or (np.nanmax(x) - np.nanmin(x)) < 0.08:
        return np.nan, np.nan, 0

    # Mild floor on errors to avoid zero-variance collapse
    sx = np.maximum(sx, 0.003)
    sy = np.maximum(sy, 0.003)

    # First pass ODR
    try:
        data = odr.RealData(x, y, sx=sx, sy=sy)
        out1 = odr.ODR(data, odr.Model(_linear_model), beta0=[1.4, 0.0]).run()
        resid = y - (out1.beta[0] * x + out1.beta[1])
        mad = np.median(np.abs(resid - np.median(resid))) * 1.4826
        if mad > 0:
            keep = np.abs(resid - np.median(resid)) <= max(5.0 * mad, 0.15)
            if keep.sum() >= 6:
                x, y, sx, sy = x[keep], y[keep], sx[keep], sy[keep]
        data2 = odr.RealData(x, y, sx=sx, sy=sy)
        out2 = odr.ODR(data2, odr.Model(_linear_model), beta0=out1.beta).run()
        slope = float(out2.beta[0])
        err = float(out2.sd_beta[0])
        if not np.isfinite(slope) or not np.isfinite(err) or err <= 0:
            return np.nan, np.nan, len(x)
        return slope, err, int(len(x))
    except Exception:
        return np.nan, np.nan, 0


def compute_cody_m10(mag: np.ndarray) -> float:
    """Cody et al. (2014) asymmetry metric M (positive = dipper, negative = burster)."""
    mag = np.asarray(mag, dtype=float)
    mag = mag[np.isfinite(mag)]
    if len(mag) < 10:
        return np.nan
    s = np.sort(mag)
    k = max(1, int(round(0.10 * len(s))))
    m10 = np.mean(np.concatenate([s[:k], s[-k:]]))
    med = np.median(s)
    sd = np.std(s, ddof=1)
    if sd <= 1e-6:
        return np.nan
    return float((m10 - med) / sd)


def longest_episode_span(mjds: np.ndarray, gap_days: float = 15.0) -> float:
    if len(mjds) < 2:
        return 0.0
    s = np.sort(mjds)
    best = 0.0
    start = s[0]
    for i in range(1, len(s)):
        if s[i] - s[i - 1] > gap_days:
            best = max(best, s[i - 1] - start)
            start = s[i]
    best = max(best, s[-1] - start)
    return float(best)


def fetch_gaia_epoch_metrics(source_id: int, region: str, ep_files: list[str]) -> tuple[dict, pd.DataFrame]:
    out = {
        "ep_n_clean": 0,
        "ep_g_med": np.nan,
        "ep_g_min": np.nan,
        "ep_g_max": np.nan,
        "ep_max_dip": np.nan,
        "ep_max_bright": np.nan,
        "ep_n_faint_015": 0,
        "ep_n_faint_030": 0,
        "ep_n_faint_days": 0,
        "ep_longest_dip_span_d": 0.0,
        "ep_n_bright_015": 0,
        "ep_n_bright_030": 0,
        "ep_n_bright_days": 0,
        "ep_cody_M10": np.nan,
        "ep_secular_half_drift": np.nan,
        "odr_bp_rp_slope": np.nan,
        "odr_bp_rp_err": np.nan,
        "odr_bp_rp_n": 0,
        "odr_z_nongrey": np.nan,
        "odr_R_G": np.nan,
        "odr_R_G_err": np.nan,
    }
    if not ep_files:
        return out, pd.DataFrame()

    con = duckdb.connect()
    con.execute("LOAD httpfs; SET threads=1; SET enable_object_cache=true; SET http_retries=4;")
    try:
        f_ep = _find_parquet_for_source(con, ep_files, source_id)
        if not f_ep:
            return out, pd.DataFrame()
        df = con.execute(f"""
            SELECT g_n_obs, g_obs_time, g_mag, g_flux_over_error,
                   bp_mag, bp_flux_over_error,
                   rp_mag, rp_flux_over_error
            FROM read_parquet('{f_ep}')
            WHERE source_id = {source_id}
            ORDER BY g_obs_time
        """).df()
    finally:
        con.close()

    if len(df) == 0:
        return out, pd.DataFrame()

    df["mjd_g"] = df["g_obs_time"] + 55197.0
    df["g_err"] = np.where(df["g_flux_over_error"] > 0, 1.0857362 / df["g_flux_over_error"], np.nan)
    df["bp_err"] = np.where(df["bp_flux_over_error"] > 0, 1.0857362 / df["bp_flux_over_error"], np.nan)
    df["rp_err"] = np.where(df["rp_flux_over_error"] > 0, 1.0857362 / df["rp_flux_over_error"], np.nan)

    clean = df[
        df["g_mag"].notna()
        & (df["g_n_obs"] >= 5)
        & (df["g_flux_over_error"] > 5.0)
    ].copy()
    if len(clean) < 10:
        return out, clean

    g = clean["g_mag"].to_numpy(dtype=float)
    mjd = clean["mjd_g"].to_numpy(dtype=float)
    g_med = float(np.median(g))

    faint_015 = g > (g_med + 0.15)
    faint_030 = g > (g_med + 0.30)
    bright_015 = g < (g_med - 0.15)
    bright_030 = g < (g_med - 0.30)

    faint_days = len(set(np.floor(mjd[faint_015]).astype(int)))
    bright_days = len(set(np.floor(mjd[bright_015]).astype(int)))

    # Quiescent half-mission secular drift
    mid_t = 0.5 * (mjd.min() + mjd.max())
    q_mask = np.abs(g - g_med) < 0.12
    h1 = g[q_mask & (mjd <= mid_t)]
    h2 = g[q_mask & (mjd > mid_t)]
    sec_drift = float(np.median(h2) - np.median(h1)) if (len(h1) >= 5 and len(h2) >= 5) else np.nan

    # ODR reddening slope across clean simultaneous BP/RP/G transits
    sim = clean[
        clean["bp_mag"].notna()
        & clean["rp_mag"].notna()
        & (clean["bp_flux_over_error"] > 5.0)
        & (clean["rp_flux_over_error"] > 5.0)
    ]
    slope_br, err_br, n_br = np.nan, np.nan, 0
    z_nongrey = np.nan
    rg_slope, rg_err = np.nan, np.nan
    if len(sim) >= 8:
        bp0 = float(np.median(sim["bp_mag"]))
        rp0 = float(np.median(sim["rp_mag"]))
        dbp = sim["bp_mag"].to_numpy(dtype=float) - bp0
        drp = sim["rp_mag"].to_numpy(dtype=float) - rp0
        dg = sim["g_mag"].to_numpy(dtype=float) - g_med
        sbp = sim["bp_err"].to_numpy(dtype=float)
        srp = sim["rp_err"].to_numpy(dtype=float)
        sg = sim["g_err"].to_numpy(dtype=float)

        slope_br, err_br, n_br = fit_odr_slope(drp, dbp, srp, sbp)
        if np.isfinite(slope_br) and np.isfinite(err_br) and err_br > 0:
            z_nongrey = float((slope_br - 1.0) / err_br)

        dcol = dbp - drp
        scol = np.hypot(sbp, srp)
        if np.nanmax(dcol) - np.nanmin(dcol) >= 0.06:
            rg_slope, rg_err, _ = fit_odr_slope(dcol, dg, scol, sg)

    out.update({
        "ep_n_clean": int(len(clean)),
        "ep_g_med": round(g_med, 4),
        "ep_g_min": round(float(np.min(g)), 4),
        "ep_g_max": round(float(np.max(g)), 4),
        "ep_max_dip": round(float(np.max(g) - g_med), 4),
        "ep_max_bright": round(float(g_med - np.min(g)), 4),
        "ep_n_faint_015": int(faint_015.sum()),
        "ep_n_faint_030": int(faint_030.sum()),
        "ep_n_faint_days": int(faint_days),
        "ep_longest_dip_span_d": round(longest_episode_span(mjd[faint_015]), 2),
        "ep_n_bright_015": int(bright_015.sum()),
        "ep_n_bright_030": int(bright_030.sum()),
        "ep_n_bright_days": int(bright_days),
        "ep_cody_M10": round(compute_cody_m10(g), 3) if np.isfinite(compute_cody_m10(g)) else np.nan,
        "ep_secular_half_drift": round(sec_drift, 4) if np.isfinite(sec_drift) else np.nan,
        "odr_bp_rp_slope": round(slope_br, 4) if np.isfinite(slope_br) else np.nan,
        "odr_bp_rp_err": round(err_br, 4) if np.isfinite(err_br) else np.nan,
        "odr_bp_rp_n": int(n_br),
        "odr_z_nongrey": round(z_nongrey, 2) if np.isfinite(z_nongrey) else np.nan,
        "odr_R_G": round(rg_slope, 3) if np.isfinite(rg_slope) else np.nan,
        "odr_R_G_err": round(rg_err, 3) if np.isfinite(rg_err) else np.nan,
    })
    return out, clean


def fetch_gaia_tap_crowding_and_dr3(source_id: int, ra: float, dec: float, g_mag: float) -> dict:
    out = {
        "n_nb_4arcsec": -1,
        "n_nb_10arcsec": -1,
        "min_nb_sep_arcsec": np.nan,
        "has_brighter_4arcsec": False,
        "has_brighter_10arcsec": False,
        "dr3_source_id": "",
        "dr3_id_split": False,
        "in_gaia_science_alerts": False,
    }
    tap = "https://gea.esac.esa.int/tap-server/tap/sync"
    # 1. 10" neighbors
    for attempt in range(3):
        try:
            q_nb = (
                f"SELECT source_id, phot_g_mean_mag, "
                f"DISTANCE({ra:.6f}, {dec:.6f}, ra, dec)*3600.0 AS sep_arcsec "
                f"FROM gaiadr4.gaia_source "
                f"WHERE 1=CONTAINS(POINT(ra, dec), CIRCLE({ra:.6f}, {dec:.6f}, {10.0/3600.0:.6f}))"
            )
            r = requests.get(tap, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_nb}, timeout=20)
            if r.status_code == 200 and "source_id" in r.text:
                df = pd.read_csv(io.StringIO(r.text))
                oth = df[df["source_id"].astype(int) != int(source_id)]
                nb4 = oth[oth["sep_arcsec"] < 4.0]
                out["n_nb_4arcsec"] = int(len(nb4))
                out["n_nb_10arcsec"] = int(len(oth))
                if len(oth) > 0:
                    out["min_nb_sep_arcsec"] = round(float(oth["sep_arcsec"].min()), 3)
                    out["has_brighter_4arcsec"] = bool((nb4["phot_g_mean_mag"] < g_mag + 0.5).any())
                    out["has_brighter_10arcsec"] = bool((oth["phot_g_mean_mag"] < g_mag).any())
                break
        except Exception:
            time.sleep(1.5 * (attempt + 1))

    # 2. DR3 neighbourhood ID check
    try:
        q_dr3 = (
            f"SELECT TOP 1 dr3_source_id, angular_distance "
            f"FROM gaiadr4.dr3_neighbourhood WHERE source_id = {source_id} "
            f"ORDER BY angular_distance ASC"
        )
        r = requests.get(tap, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_dr3}, timeout=15)
        if r.status_code == 200 and "dr3_source_id" in r.text:
            df3 = pd.read_csv(io.StringIO(r.text))
            if len(df3) > 0:
                dr3_id = int(df3.iloc[0]["dr3_source_id"])
                out["dr3_source_id"] = str(dr3_id)
                out["dr3_id_split"] = (dr3_id != int(source_id))
    except Exception:
        pass

    # 3. Gaia Science Alerts membership
    try:
        r = requests.get(
            tap,
            params={
                "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                "QUERY": f"SELECT TOP 1 source_id FROM gaiadr4.science_alerts WHERE source_id = {source_id}",
            },
            timeout=15,
        )
        if r.status_code == 200 and str(source_id) in r.text:
            out["in_gaia_science_alerts"] = True
    except Exception:
        pass
    return out


def fetch_ztf_forensics(ra: float, dec: float) -> tuple[dict, pd.DataFrame]:
    out = {
        "ztf_n_clean": 0,
        "ztf_dom_field": -1,
        "ztf_n_g": 0,
        "ztf_n_r": 0,
        "ztf_n_i": 0,
        "ztf_med_g": np.nan,
        "ztf_med_r": np.nan,
        "ztf_max_dip_g": np.nan,
        "ztf_max_dip_r": np.nan,
        "ztf_max_bright_g": np.nan,
        "ztf_max_bright_r": np.nan,
        "ztf_n_faint_nights": 0,
        "ztf_n_bright_nights": 0,
        "ztf_odr_gr_slope": np.nan,
        "ztf_odr_gr_err": np.nan,
        "ztf_odr_n_pairs": 0,
        "ztf_confirmed": False,
    }
    if dec < -28.0:
        return out, pd.DataFrame()

    try:
        z = fetch_ztf(ra, dec)
    except Exception:
        return out, pd.DataFrame()

    if len(z) == 0 or "catflags" not in z.columns:
        return out, pd.DataFrame()

    z = z[z["catflags"] == 0].copy()
    if len(z) < 5:
        return out, pd.DataFrame()

    # Single-field isolation to eliminate inter-field zero-point jumps
    if "field" in z.columns:
        dom_field = int(z["field"].value_counts().idxmax())
        z = z[z["field"] == dom_field].copy()
        out["ztf_dom_field"] = dom_field

    out["ztf_n_clean"] = int(len(z))
    faint_nights = set()
    bright_nights = set()

    for band, key in [("zg", "g"), ("zr", "r"), ("zi", "i")]:
        sub = z[z["filtercode"] == band]
        out[f"ztf_n_{key}"] = int(len(sub))
        if len(sub) >= 5:
            m = sub["mag"].to_numpy(dtype=float)
            t = sub["mjd"].to_numpy(dtype=float)
            med = float(np.median(m))
            if key in ("g", "r"):
                out[f"ztf_med_{key}"] = round(med, 4)
                out[f"ztf_max_dip_{key}"] = round(float(np.max(m) - med), 4)
                out[f"ztf_max_bright_{key}"] = round(float(med - np.min(m)), 4)
                for ti in t[m > med + 0.15]:
                    faint_nights.add(int(np.floor(ti)))
                for ti in t[m < med - 0.15]:
                    bright_nights.add(int(np.floor(ti)))

    out["ztf_n_faint_nights"] = int(len(faint_nights))
    out["ztf_n_bright_nights"] = int(len(bright_nights))
    out["ztf_confirmed"] = bool(len(faint_nights) >= 2 or len(bright_nights) >= 2)

    # Simultaneous (<0.25 d) g vs r ODR reddening check
    zg = z[z["filtercode"] == "zg"].sort_values("mjd")
    zr = z[z["filtercode"] == "zr"].sort_values("mjd")
    if len(zg) >= 10 and len(zr) >= 10:
        tg = zg["mjd"].to_numpy(dtype=float)
        mg = zg["mag"].to_numpy(dtype=float)
        eg = zg["magerr"].to_numpy(dtype=float)
        tr = zr["mjd"].to_numpy(dtype=float)
        mr = zr["mag"].to_numpy(dtype=float)
        er = zr["magerr"].to_numpy(dtype=float)
        g0, r0 = float(np.median(mg)), float(np.median(mr))
        idx = np.searchsorted(tr, tg)
        dg_p, dr_p, eg_p, er_p = [], [], [], []
        for i in range(len(tg)):
            best_j, best_dt = -1, 0.25
            for j in (idx[i] - 1, idx[i]):
                if 0 <= j < len(tr):
                    dt = abs(tr[j] - tg[i])
                    if dt < best_dt:
                        best_dt = dt
                        best_j = j
            if best_j >= 0:
                dg_p.append(mg[i] - g0)
                dr_p.append(mr[best_j] - r0)
                eg_p.append(eg[i])
                er_p.append(er[best_j])
        if len(dg_p) >= 8:
            sl, se, npairs = fit_odr_slope(dr_p, dg_p, er_p, eg_p)
            out["ztf_odr_n_pairs"] = int(npairs)
            if np.isfinite(sl):
                out["ztf_odr_gr_slope"] = round(sl, 4)
                out["ztf_odr_gr_err"] = round(se, 4)

    return out, z


def fetch_neowise_forensics(ra: float, dec: float, ep_clean: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    out = {
        "nw_n_visits": 0,
        "nw_w1_med": np.nan,
        "nw_w2_med": np.nan,
        "nw_w1_w2_med": np.nan,
        "nw_dw1": np.nan,
        "nw_dw2": np.nan,
        "nw_r_g_w1": np.nan,
    }
    try:
        nw_raw = fetch_neowise(ra, dec)
        nw = bin_neowise_visits(nw_raw)
    except Exception:
        return out, pd.DataFrame()
    if len(nw) == 0:
        return out, nw

    out["nw_n_visits"] = int(len(nw))
    out["nw_w1_med"] = round(float(nw["w1"].median()), 4)
    out["nw_w2_med"] = round(float(nw["w2"].median()), 4)
    out["nw_w1_w2_med"] = round(float((nw["w1"] - nw["w2"]).median()), 4)
    out["nw_dw1"] = round(float(nw["w1"].max() - nw["w1"].min()), 4)
    out["nw_dw2"] = round(float(nw["w2"].max() - nw["w2"].min()), 4)

    if len(ep_clean) >= 10 and len(nw) >= 5:
        tg = ep_clean["mjd_g"].to_numpy(dtype=float)
        mg = ep_clean["g_mag"].to_numpy(dtype=float)
        gs, ws = [], []
        for _, row in nw.iterrows():
            near = mg[np.abs(tg - float(row["mjd"])) <= 100.0]
            if len(near) > 0:
                gs.append(float(np.median(near)))
                ws.append(float(row["w1"]))
        if len(gs) >= 5 and np.std(gs) > 1e-4 and np.std(ws) > 1e-4:
            out["nw_r_g_w1"] = round(float(np.corrcoef(gs, ws)[0, 1]), 3)
    return out, nw


def classify_tier_and_vsx(rec: dict) -> tuple[str, str]:
    is_uncat = bool(rec["is_uncataloged_vsx_simbad"])
    if not is_uncat:
        return "KNOWN_BENCHMARK", str(rec.get("vsx_type") or rec.get("simbad_otype") or "KNOWN")

    nb4 = int(rec.get("n_nb_4arcsec", -1))
    bright10 = bool(rec.get("has_brighter_10arcsec", False))
    ep_n = int(rec.get("ep_n_clean", 0))
    f_days = int(rec.get("ep_n_faint_days", 0))
    b_days = int(rec.get("ep_n_bright_days", 0))
    f_pts = int(rec.get("ep_n_faint_015", 0))
    b_pts = int(rec.get("ep_n_bright_015", 0))

    max_days = max(f_days, b_days)
    max_pts = max(f_pts, b_pts)

    # Reject single-day glitches, insufficient clean epochs, or 4" Gaia BP/RP window crowding
    if ep_n < 15 or max_days < 2 or max_pts < 2 or nb4 >= 1:
        return "REJECTED_ARTIFACT_OR_CROWDED", "REJECTED"

    ztf_ok = bool(rec.get("ztf_confirmed", False))
    z_ng = rec.get("odr_z_nongrey", np.nan)
    sl_br = rec.get("odr_bp_rp_slope", np.nan)
    ism_red = bool(pd.notna(z_ng) and pd.notna(sl_br) and z_ng >= 3.0 and 1.15 <= sl_br <= 2.50)
    nw_var = bool(pd.notna(rec.get("nw_dw1")) and rec["nw_dw1"] >= 0.25)
    extreme_coh = bool(
        float(rec.get("range_g", 0.0)) >= 0.80
        and float(rec.get("abbe_g", 1.0)) < 0.20
        and max_days >= 4
        and max_pts >= 6
    )

    # Proposed VSX class
    skew = float(rec.get("skew_g", 0.0))
    m10 = rec.get("ep_cody_M10", np.nan)
    abs_b = abs(float(rec.get("b", 0.0)))
    w12 = rec.get("W1_W2", np.nan)
    ir_exc = bool(pd.notna(w12) and w12 > 0.25)
    bp_rp = rec.get("bp_rp", np.nan)

    if skew >= 1.2 or (pd.notna(m10) and m10 >= 0.30):
        if abs_b >= 20.0 and not ir_exc:
            vsx_prop = "DIP" if ism_red else "DIP:"
        elif ir_exc:
            vsx_prop = "UXOR:/DIP:" if abs_b < 20.0 else "DIP:/YSO:"
        else:
            vsx_prop = "DIP:"
    elif skew <= -1.0 or (pd.notna(m10) and m10 <= -0.30):
        vsx_prop = "UG:/CV:" if (pd.notna(bp_rp) and bp_rp < 1.2) else "YSO:/ERUPT:"
    elif float(rec.get("range_g", 0.0)) >= 1.0 and float(rec.get("abbe_g", 1.0)) < 0.15:
        vsx_prop = "NL:/VY:" if (pd.notna(bp_rp) and bp_rp < 1.2) else "L:/RCB:" if ir_exc else "VAR"
    else:
        vsx_prop = "VAR"

    if (not bright10) and (max_pts >= 3) and (ztf_ok or ism_red or nw_var or extreme_coh):
        return "GOLD_DISCOVERY", vsx_prop
    return "SILVER_CANDIDATE", vsx_prop


def process_one_target(row_dict: dict, ep_manifest: dict) -> dict:
    sid = int(row_dict["source_id"])
    ckpt_file = CKPT_DIR / f"{sid}.json"
    if ckpt_file.exists():
        return json.loads(ckpt_file.read_text())

    reg = str(row_dict["region"])
    ra, dec = float(row_dict["ra"]), float(row_dict["dec"])
    g_mag = float(row_dict["g_mag"])

    ep_metrics, ep_clean = fetch_gaia_epoch_metrics(sid, reg, ep_manifest.get(reg, []))
    tap_metrics = fetch_gaia_tap_crowding_and_dr3(sid, ra, dec, g_mag)
    ztf_metrics, ztf_df = fetch_ztf_forensics(ra, dec)
    nw_metrics, nw_df = fetch_neowise_forensics(ra, dec, ep_clean)

    rec = dict(row_dict)
    rec.update(ep_metrics)
    rec.update(tap_metrics)
    rec.update(ztf_metrics)
    rec.update(nw_metrics)

    tier, vsx_prop = classify_tier_and_vsx(rec)
    rec["forensic_tier"] = tier
    rec["proposed_vsx_type"] = vsx_prop

    # Save light curves for Gold/Silver/Benchmark targets for downstream visual dossiers
    if tier in ("GOLD_DISCOVERY", "SILVER_CANDIDATE", "KNOWN_BENCHMARK"):
        if len(ep_clean) > 0:
            ep_clean.to_csv(LC_DIR / f"{sid}_gaia.csv", index=False)
        if len(ztf_df) >= 5:
            ztf_df.to_csv(LC_DIR / f"{sid}_ztf.csv", index=False)
        if len(nw_df) >= 3:
            nw_df.to_csv(LC_DIR / f"{sid}_nw.csv", index=False)

    # Convert numpy scalars for clean JSON serialization
    clean_rec = {}
    for k, v in rec.items():
        if isinstance(v, (np.integer,)):
            clean_rec[k] = int(v)
        elif isinstance(v, (np.floating,)):
            clean_rec[k] = None if np.isnan(v) else float(v)
        elif isinstance(v, (np.bool_,)):
            clean_rec[k] = bool(v)
        elif pd.isna(v) if not isinstance(v, (list, dict, str)) else False:
            clean_rec[k] = None
        else:
            clean_rec[k] = v

    ckpt_file.write_text(json.dumps(clean_rec))
    return clean_rec


def select_stage3_cohort(df: pd.DataFrame) -> pd.DataFrame:
    """
    Select comprehensive forensic cohort:
      1. 100% of ALL uncataloged high-Galactic-latitude (|b| >= 20 deg) candidates (all tracks).
      2. 100% of ALL uncataloged DEEP_STATE_SWITCH candidates across the entire sky.
      3. Top 120 uncataloged low-latitude (|b| < 20 deg) dippers (prioritizing no-IR-excess), erupters & color mutators.
      4. Benchmarks Target B (104561395433708544) & Target A (22272502102194432) for end-to-end QA.
    """
    uncat = df[df["is_uncataloged_vsx_simbad"] == True].copy()

    track_prio = {
        "HIGH_LAT_DIPPER": 0,
        "DEEP_STATE_SWITCH": 1,
        "OUTBURSTER_ERUPTIVE": 2,
        "COLOR_ASYM_MUTATOR": 3,
        "LOW_LAT_DIPPER": 4,
        "SMOOTH_SECULAR_OTHER": 5,
    }
    uncat["_prio"] = uncat["discovery_track"].map(track_prio).fillna(9)

    hi_lat = uncat[uncat["is_high_lat"] == True].sort_values(
        by=["_prio", "in_ztf_sky", "range_g"], ascending=[True, False, False]
    )

    state_sw = uncat[uncat["discovery_track"] == "DEEP_STATE_SWITCH"]

    low_lat_clean = uncat[
        (uncat["is_high_lat"] == False)
        & (
            ((uncat["skew_g"] >= 1.2) & (uncat["range_g"] >= 0.55))
            | ((uncat["skew_g"] <= -1.0) & (uncat["range_g"] >= 0.65))
            | (uncat["discovery_track"] == "COLOR_ASYM_MUTATOR")
        )
    ].sort_values(
        by=["has_ir_excess", "_prio", "in_ztf_sky", "range_g"],
        ascending=[True, True, False, False],
    ).head(120)

    bench = df[df["source_id"].isin([104561395433708544, 22272502102194432])].copy()

    cohort = pd.concat([hi_lat, state_sw, low_lat_clean, bench], ignore_index=True)
    cohort = cohort.drop_duplicates(subset=["source_id"]).drop(columns=["_prio"], errors="ignore")
    return cohort.reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", type=int, default=0, help="Max pending targets to vet this run (0 = all)")
    args = ap.parse_args()

    t0 = time.time()
    df = pd.read_csv(BASE_DIR / "allsky_crossmatched_catalog.csv", dtype={"region": str})
    ep_manifest = json.loads(EPOCH_MANIFEST_PATH.read_text())

    cohort = select_stage3_cohort(df)
    all_records = cohort.to_dict(orient="records")
    pending = [rec for rec in all_records if not (CKPT_DIR / f"{int(rec['source_id'])}.json").exists()]
    already = len(all_records) - len(pending)
    to_run = pending[:args.batch] if args.batch > 0 else pending

    print(
        f"=== Stage 3: Deep Forensic Verification ({len(cohort)} Priority Targets) | "
        f"High-Lat Uncat={(cohort['is_high_lat'] & cohort['is_uncataloged_vsx_simbad']).sum()}, "
        f"Low-Lat Uncat={((~cohort['is_high_lat']) & cohort['is_uncataloged_vsx_simbad']).sum()} | "
        f"Already done={already}, Remaining={len(pending)}, Running batch={len(to_run)} ===",
        flush=True,
    )

    if to_run:
        done = already
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            fut_map = {ex.submit(process_one_target, rec, ep_manifest): int(rec["source_id"]) for rec in to_run}
            for fut in as_completed(fut_map):
                sid = fut_map[fut]
                try:
                    fut.result()
                except Exception as e:
                    print(f"  [Stage 3 WARN] sid={sid}: {e}", flush=True)
                done += 1
                if done % 20 == 0 or done == already + len(to_run):
                    el = time.time() - t0
                    print(f"  [Stage 3] {done:3d}/{len(all_records)} ({100*done/len(all_records):5.1f}%) | elapsed={el/60:4.1f}m", flush=True)

    still_left = [rec for rec in all_records if not (CKPT_DIR / f"{int(rec['source_id'])}.json").exists()]
    if still_left:
        print(f"[Stage 3 BATCH DONE] {len(all_records) - len(still_left)}/{len(all_records)} complete ({len(still_left)} left). Re-run to continue.", flush=True)
        return

    results = [json.loads((CKPT_DIR / f"{int(rec['source_id'])}.json").read_text()) for rec in all_records]
    res_df = pd.DataFrame(results)
    tier_ord = {"GOLD_DISCOVERY": 0, "SILVER_CANDIDATE": 1, "KNOWN_BENCHMARK": 2, "REJECTED_ARTIFACT_OR_CROWDED": 3}
    res_df["_tord"] = res_df["forensic_tier"].map(tier_ord).fillna(9)
    res_df = res_df.sort_values(
        by=["_tord", "is_high_lat", "ztf_confirmed", "odr_z_nongrey", "range_g"],
        ascending=[True, False, False, False, False],
    ).drop(columns=["_tord"]).reset_index(drop=True)

    res_df.to_csv(BASE_DIR / "allsky_stage3_forensic_verified.csv", index=False)

    gold_df = res_df[res_df["forensic_tier"] == "GOLD_DISCOVERY"].copy()
    gold_df.to_csv(BASE_DIR / "allsky_gold_uncataloged_discoveries.csv", index=False)

    gold_silver_df = res_df[res_df["forensic_tier"].isin(["GOLD_DISCOVERY", "SILVER_CANDIDATE"])].copy()
    gold_silver_df.to_csv(BASE_DIR / "allsky_gold_and_silver_discoveries.csv", index=False)

    summary = {
        "n_cohort_vetted": int(len(res_df)),
        "tier_counts": res_df["forensic_tier"].value_counts().to_dict(),
        "gold_total": int(len(gold_df)),
        "gold_high_lat": int(gold_df["is_high_lat"].sum()) if len(gold_df) else 0,
        "gold_low_lat": int((~gold_df["is_high_lat"]).sum()) if len(gold_df) else 0,
        "gold_ztf_confirmed": int(gold_df["ztf_confirmed"].sum()) if len(gold_df) else 0,
        "gold_ism_dust_reddened": int(
            ((gold_df["odr_z_nongrey"] >= 3.0) & (gold_df["odr_bp_rp_slope"].between(1.15, 2.50))).sum()
        ) if len(gold_df) else 0,
        "gold_by_track": gold_df["discovery_track"].value_counts().to_dict() if len(gold_df) else {},
        "gold_by_proposed_vsx": gold_df["proposed_vsx_type"].value_counts().to_dict() if len(gold_df) else {},
        "gold_no_ir_excess_high_lat_dippers": int(
            ((gold_df["is_high_lat"]) & (gold_df["discovery_track"] == "HIGH_LAT_DIPPER") & (~gold_df["has_ir_excess"])).sum()
        ) if len(gold_df) else 0,
        "silver_total": int((res_df["forensic_tier"] == "SILVER_CANDIDATE").sum()),
        "rejected_total": int((res_df["forensic_tier"] == "REJECTED_ARTIFACT_OR_CROWDED").sum()),
        "dr3_id_splits_detected": int(res_df["dr3_id_split"].sum()) if "dr3_id_split" in res_df else 0,
        "elapsed_min": round((time.time() - t0) / 60.0, 2),
    }
    (BASE_DIR / "stage3_forensic_summary.json").write_text(json.dumps(summary, indent=2))
    print("\n=== STAGE 3 FORENSIC VERIFICATION SUMMARY ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
