"""
AstroForensic All-Sky Gaia DR4 Pipeline — Stage 1:
Complete 1,788-Region Streaming Census & Clean Unclassified Variable Extraction.

Architecture:
  - Pass 1A: Streams ALL 1,788 Gaia DR4 Variability/VariSummary Parquet partitions
    directly from ESA CDN77 via DuckDB HTTP range requests (10 concurrent workers,
    per-region checkpointing, automatic retry until 1,788/1,788 = 100% completeness).
    Records complete per-region Gaia DR4 variability census statistics AND extracts
    all coherent, large-amplitude non-SOS candidates (n_g >= 35, abbe_g < 0.35,
    trimmed_range_g >= 0.45, median_g < 17.5).
  - Pass 1B: Enriches every Pass-1A candidate via row-group-pruned literal-ID queries
    against GaiaSource, SpuriousSignal, and VariClassifierResult, preserving full
    cut-by-cut funnel diagnostics and producing the clean ESA-unclassified all-sky catalog.

Zero local full-archive downloads; fully resumable from disk checkpoints.
"""

import argparse
import gc
import json
import math
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd
import requests

BASE_DIR = Path(__file__).resolve().parent.parent / "results" / "allsky_dr4"
BASE_DIR.mkdir(parents=True, exist_ok=True)
P1A_DIR = BASE_DIR / "ckpt_pass1a"
P1B_DIR = BASE_DIR / "ckpt_pass1b"
P1A_DIR.mkdir(exist_ok=True)
P1B_DIR.mkdir(exist_ok=True)

MANIFEST_PATH = BASE_DIR / "cdn_manifest.json"
S3_LIST_URL = "https://gaia-dr4.eu-1.cdn77-storage.com/"
CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4"

MAX_WORKERS_1A = 8
MAX_WORKERS_1B = 12


def build_or_load_manifest() -> dict:
    if MANIFEST_PATH.exists():
        return json.loads(MANIFEST_PATH.read_text())

    def list_all(subpath: str) -> dict[str, list[str]]:
        ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
        by_reg: dict[str, list[str]] = {}
        token = None
        while True:
            params = {"list-type": "2", "prefix": f"Gaia/gdr4/{subpath}"}
            if token:
                params["continuation-token"] = token
            r = requests.get(S3_LIST_URL, params=params, timeout=30)
            r.raise_for_status()
            root = ET.fromstring(r.text)
            for c in root.findall(".//s3:Contents", ns):
                k = c.find("s3:Key", ns).text
                if k and k.endswith(".parquet") and "region=" in k:
                    reg = k.split("region=")[1].split("/")[0]
                    rel = k.replace("Gaia/gdr4/", "", 1)
                    by_reg.setdefault(reg, []).append(f"{CDN_BASE}/{rel}")
            if root.findtext(".//s3:IsTruncated", "false", ns).lower() == "true":
                token = root.findtext(".//s3:NextContinuationToken", None, ns)
            else:
                break
        for reg in by_reg:
            by_reg[reg].sort()
        return by_reg

    manifest = {
        "VariSummary": list_all("Variability/VariSummary/data/"),
        "GaiaSource": list_all("GaiaSource/data/"),
        "SpuriousSignal": list_all("SpuriousSignal/data/"),
        "VariClassifierResult": list_all("Variability/VariClassifierResult/data/"),
    }
    MANIFEST_PATH.write_text(json.dumps(manifest))
    return manifest


def _sqllist(xs: list[str]) -> str:
    return "[" + ",".join(f"'{x}'" for x in xs) + "]"


def _make_duck() -> duckdb.DuckDBPyConnection:
    con = duckdb.connect()
    con.execute("LOAD httpfs;")
    con.execute("SET threads=1;")
    con.execute("SET memory_limit='450MB';")
    con.execute("SET enable_object_cache=false;")
    con.execute("SET http_retries=4;")
    con.execute("SET http_retry_wait_ms=1000;")
    return con


def process_region_1a(reg: str, vs_files: list[str]) -> dict:
    stat_file = P1A_DIR / f"{reg}_stat.json"
    cand_file = P1A_DIR / f"{reg}_cand.csv"
    if stat_file.exists():
        return json.loads(stat_file.read_text())

    vs_l = _sqllist(vs_files)
    last_err = None
    for attempt in range(4):
        try:
            t0 = time.time()
            con = _make_duck()
            df_c = con.execute(f"""
                SELECT
                    '{reg}' AS region,
                    source_id,
                    num_selected_g_fov AS n_g,
                    num_selected_bp AS n_bp,
                    num_selected_rp AS n_rp,
                    median_mag_g_fov AS med_g,
                    min_mag_g_fov AS min_g,
                    max_mag_g_fov AS max_g,
                    range_mag_g_fov AS raw_range_g,
                    trimmed_range_mag_g_fov AS range_g,
                    trimmed_range_mag_bp AS range_bp,
                    trimmed_range_mag_rp AS range_rp,
                    std_dev_mag_g_fov AS std_g,
                    mad_mag_g_fov AS mad_g,
                    iqr_mag_g_fov AS iqr_g,
                    skewness_mag_g_fov AS skew_g,
                    kurtosis_mag_g_fov AS kurt_g,
                    abbe_mag_g_fov AS abbe_g,
                    stetson_mag_g_fov AS stetson_g,
                    pearson_mag_g_bp AS r_g_bp,
                    pearson_mag_g_rp AS r_g_rp,
                    pearson_mag_bp_rp AS r_bp_rp,
                    spearman_bp_rp AS rho_bp_rp,
                    in_vari_classifier_result,
                    in_vari_short_timescale,
                    in_vari_rotation_modulation,
                    in_vari_flaring_star,
                    in_vari_microlensing,
                    in_vari_compact_companion
                FROM read_parquet({vs_l})
                WHERE num_selected_g_fov >= 35
                  AND abbe_mag_g_fov < 0.35
                  AND trimmed_range_mag_g_fov >= 0.45
                  AND median_mag_g_fov < 17.5
                  AND in_vari_eclipsing_binary = false
                  AND in_vari_rrlyrae = false
                  AND in_vari_cepheid = false
                  AND in_vari_long_period_variable = false
                  AND in_vari_pms_oscillator = false
                  AND in_vari_planetary_transit = false
                  AND in_vari_yso = false
                  AND in_vari_agn = false
            """).df()

            st = con.execute(f"""
                SELECT
                    COUNT(*) AS n_vs_total,
                    SUM(in_vari_classifier_result::INT) AS n_vcr,
                    SUM(in_vari_eclipsing_binary::INT) AS n_eb,
                    SUM(in_vari_rrlyrae::INT) AS n_rrl,
                    SUM(in_vari_cepheid::INT) AS n_cep,
                    SUM(in_vari_long_period_variable::INT) AS n_lpv,
                    SUM(in_vari_yso::INT) AS n_yso,
                    SUM(in_vari_agn::INT) AS n_agn,
                    SUM(in_vari_rotation_modulation::INT) AS n_rot,
                    SUM(in_vari_short_timescale::INT) AS n_short,
                    SUM(in_vari_flaring_star::INT) AS n_flare,
                    SUM(in_vari_microlensing::INT) AS n_ml,
                    SUM(in_vari_compact_companion::INT) AS n_cc,
                    SUM(CASE WHEN num_selected_g_fov >= 35 AND abbe_mag_g_fov < 0.35
                                  AND trimmed_range_mag_g_fov >= 0.45 AND median_mag_g_fov < 17.5
                             THEN 1 ELSE 0 END) AS n_coherent_bright
                FROM read_parquet({vs_l})
            """).fetchone()
            con.close()

            if len(df_c) > 0:
                df_c.to_csv(cand_file, index=False)

            rec = {
                "region": reg,
                "n_vs_total": int(st[0] or 0),
                "n_vcr": int(st[1] or 0),
                "n_eb": int(st[2] or 0),
                "n_rrl": int(st[3] or 0),
                "n_cep": int(st[4] or 0),
                "n_lpv": int(st[5] or 0),
                "n_yso": int(st[6] or 0),
                "n_agn": int(st[7] or 0),
                "n_rot": int(st[8] or 0),
                "n_short": int(st[9] or 0),
                "n_flare": int(st[10] or 0),
                "n_ml": int(st[11] or 0),
                "n_cc": int(st[12] or 0),
                "n_coherent_bright": int(st[13] or 0),
                "n_pass1a": int(len(df_c)),
                "elapsed_s": round(time.time() - t0, 2),
            }
            stat_file.write_text(json.dumps(rec))
            return rec
        except Exception as e:
            last_err = str(e)
            time.sleep(2.0 * (2 ** attempt))
    raise RuntimeError(f"Pass 1A failed on region={reg} after 4 attempts: {last_err}")


def process_region_1b(reg: str, sid_skew_pairs: list[tuple[int, float]], manifest: dict) -> tuple[str, int]:
    out_file = P1B_DIR / f"{reg}_enriched.csv"
    if out_file.exists():
        try:
            return reg, len(pd.read_csv(out_file, usecols=["source_id"]))
        except Exception:
            return reg, 0

    gs_l = _sqllist(manifest["GaiaSource"][reg])
    sp_l = _sqllist(manifest["SpuriousSignal"][reg])
    vc_l = _sqllist(manifest["VariClassifierResult"][reg])

    skew_map = {int(s): float(sk) if pd.notna(sk) else 0.0 for s, sk in sid_skew_pairs}
    sids_sorted = sorted(skew_map.keys())
    chunks = [sids_sorted[i:i + 250] for i in range(0, len(sids_sorted), 250)]

    last_err = None
    for attempt in range(4):
        try:
            con = _make_duck()
            # Step 1: Fast scan of SpuriousSignal ONLY (drops ~88% of artifacts immediately!)
            sp_rows = []
            for ch in chunks:
                lo, hi = ch[0], ch[-1]
                id_str = ",".join(str(x) for x in ch)
                sp_df = con.execute(f"""
                    SELECT
                        source_id,
                        phot_g_corr_exf AS corr_exf,
                        phot_g_corr_ipd AS corr_ipd,
                        phot_g_scanangle_sig24 AS scan_sig
                    FROM read_parquet({sp_l})
                    WHERE source_id BETWEEN {lo} AND {hi}
                      AND source_id IN ({id_str})
                """).df()
                if len(sp_df):
                    sp_rows.append(sp_df)
            sp_all = pd.concat(sp_rows, ignore_index=True) if sp_rows else pd.DataFrame(
                columns=["source_id", "corr_exf", "corr_ipd", "scan_sig"]
            )
            sp_map = {int(r["source_id"]): r for _, r in sp_all.iterrows()}

            # Keep IDs that pass SpuriousSignal (including NULL / missing rows, exact LEFT JOIN semantics!)
            keep_sids = []
            for s in sids_sorted:
                if s not in sp_map:
                    keep_sids.append(s)
                else:
                    r = sp_map[s]
                    exf = r["corr_exf"]
                    sig = r["scan_sig"]
                    ok_exf = pd.isna(exf) or (abs(float(exf)) < 0.45)
                    ok_sig = pd.isna(sig) or (float(sig) < 6.0) or (skew_map[s] > 1.5)
                    if ok_exf and ok_sig:
                        keep_sids.append(s)

            if not keep_sids:
                con.close()
                pd.DataFrame(columns=["source_id"]).to_csv(out_file, index=False)
                return reg, 0

            # Step 2: Fast filter on VariClassifierResult (1 small file!) before touching multi-file GaiaSource!
            vc_rows = []
            keep_chunks = [keep_sids[i:i + 200] for i in range(0, len(keep_sids), 200)]
            for ch in keep_chunks:
                lo, hi = ch[0], ch[-1]
                id_str = ",".join(str(x) for x in ch)
                vc_df = con.execute(f"""
                    SELECT
                        source_id,
                        FIRST(classifier_best_class_name) AS vari_class,
                        MAX(classifier_best_class_prob) AS vari_prob,
                        BOOL_OR(used_in_training) AS used_in_training,
                        MAX(prob_other) AS prob_other,
                        MAX(prob_yso) AS prob_yso,
                        MAX(prob_rcb) AS prob_rcb,
                        MAX(prob_cv) AS prob_cv,
                        MAX(prob_ecl) AS prob_ecl,
                        MAX(prob_lpv) AS prob_lpv,
                        MAX(prob_agn) AS prob_agn,
                        MAX(prob_s) AS prob_s,
                        MAX(prob_l) AS prob_l,
                        MAX(prob_microlensing) AS prob_ml
                    FROM read_parquet({vc_l})
                    WHERE source_id BETWEEN {lo} AND {hi}
                      AND source_id IN ({id_str})
                    GROUP BY source_id
                """).df()
                if len(vc_df):
                    vc_rows.append(vc_df)
            vc_all = pd.concat(vc_rows, ignore_index=True) if vc_rows else pd.DataFrame(columns=["source_id"])
            vc_map = {int(r["source_id"]): r for _, r in vc_all.iterrows()}

            keep_final = []
            for s in keep_sids:
                if s not in vc_map:
                    keep_final.append(s)
                else:
                    r = vc_map[s]
                    cls = r["vari_class"]
                    prob = r["vari_prob"]
                    if pd.isna(cls) or str(cls) in ("OTHER", "L", "S") or (pd.notna(prob) and float(prob) < 0.50):
                        keep_final.append(s)

            if not keep_final:
                con.close()
                pd.DataFrame(columns=["source_id"]).to_csv(out_file, index=False)
                return reg, 0

            # Step 3: Query GaiaSource ONLY for SpuriousSignal + ESA-unclassified survivors!
            parts = []
            final_chunks = [keep_final[i:i + 200] for i in range(0, len(keep_final), 200)]
            for ch in final_chunks:
                lo, hi = ch[0], ch[-1]
                id_str = ",".join(str(x) for x in ch)
                q = f"""
                SELECT
                    source_id, ra, dec, l, b,
                    phot_g_mean_mag AS g_mag,
                    phot_bp_mean_mag AS bp_mag_mean,
                    phot_rp_mean_mag AS rp_mag_mean,
                    bp_rp,
                    parallax, parallax_error, parallax_over_error AS plx_snr,
                    pmra, pmdec, ruwe, ipd_frac_multi_peak,
                    blended, unreliable_g_photometry, unreliable_astrometry,
                    classprob_dsc_combmod_star AS p_star,
                    classprob_dsc_combmod_quasar AS p_qso,
                    classprob_dsc_combmod_galaxy AS p_gal
                FROM read_parquet({gs_l})
                WHERE source_id BETWEEN {lo} AND {hi}
                  AND source_id IN ({id_str})
                """
                parts.append(con.execute(q).df())
            con.close()

            df_out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
            if len(df_out) > 0:
                df_out = df_out.merge(sp_all, on="source_id", how="left")
                if len(vc_all) > 0:
                    df_out = df_out.merge(vc_all, on="source_id", how="left")
                else:
                    for c_vc in ("vari_class", "vari_prob", "used_in_training", "prob_other", "prob_yso", "prob_rcb", "prob_cv", "prob_ecl", "prob_lpv", "prob_agn", "prob_s", "prob_l", "prob_ml"):
                        df_out[c_vc] = np.nan
            else:
                df_out = pd.DataFrame(columns=["source_id"])
            df_out.to_csv(out_file, index=False)
            return reg, len(df_out)
        except Exception as e:
            last_err = str(e)
            time.sleep(2.0 * (2 ** attempt))
    raise RuntimeError(f"Pass 1B failed on region={reg} after 4 attempts: {last_err}")


def assign_track(row) -> str:
    abs_b = abs(float(row["b"])) if pd.notna(row["b"]) else 0.0
    skew = float(row["skew_g"]) if pd.notna(row["skew_g"]) else 0.0
    rng = float(row["range_g"]) if pd.notna(row["range_g"]) else 0.0
    abbe = float(row["abbe_g"]) if pd.notna(row["abbe_g"]) else 1.0
    rbp = float(row["range_bp"]) if pd.notna(row["range_bp"]) else np.nan
    rrp = float(row["range_rp"]) if pd.notna(row["range_rp"]) else np.nan
    corr_br = float(row["r_bp_rp"]) if pd.notna(row["r_bp_rp"]) else np.nan

    if skew >= 1.2 and rng >= 0.45:
        return "HIGH_LAT_DIPPER" if abs_b >= 20.0 else "LOW_LAT_DIPPER"
    if skew <= -1.0 and rng >= 0.55:
        return "OUTBURSTER_ERUPTIVE"
    if rng >= 1.0 and abbe < 0.15:
        return "DEEP_STATE_SWITCH"
    if (pd.notna(rbp) and pd.notna(rrp) and abs(rbp - rrp) >= 0.50) or (pd.notna(corr_br) and corr_br < 0.30):
        return "COLOR_ASYM_MUTATOR"
    return "SMOOTH_SECULAR_OTHER"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch-1a", type=int, default=0, help="Max Pass-1A regions to process this invocation (0 = all)")
    ap.add_argument("--batch-1b", type=int, default=0, help="Max Pass-1B regions to process this invocation (0 = all)")
    args = ap.parse_args()

    t_start = time.time()
    manifest = build_or_load_manifest()
    all_regions = sorted(manifest["VariSummary"].keys())
    print(f"=== Stage 1: All-Sky Gaia DR4 Scan ({len(all_regions)} regions) ===", flush=True)

    # ---------------- PASS 1A ----------------
    t1a = time.time()
    done_stats = []
    failed_1a = []
    pending_1a_all = [r for r in all_regions if not (P1A_DIR / f"{r}_stat.json").exists()]
    already_1a = len(all_regions) - len(pending_1a_all)
    pending_1a = pending_1a_all[:args.batch_1a] if args.batch_1a > 0 else pending_1a_all
    print(
        f"[Pass 1A] Already checkpointed: {already_1a}/{len(all_regions)} | "
        f"Total remaining: {len(pending_1a_all)} | Running this batch: {len(pending_1a)}",
        flush=True,
    )

    if pending_1a:
        completed = already_1a
        with ThreadPoolExecutor(max_workers=MAX_WORKERS_1A) as ex:
            fut_map = {ex.submit(process_region_1a, r, manifest["VariSummary"][r]): r for r in pending_1a}
            for fut in as_completed(fut_map):
                reg = fut_map[fut]
                try:
                    fut.result()
                    completed += 1
                    if completed % 50 == 0 or completed == already_1a + len(pending_1a):
                        gc.collect()
                        el = time.time() - t1a
                        rate = (completed - already_1a) / max(el, 0.1)
                        eta = (len(all_regions) - completed) / max(rate, 1e-6) / 60.0
                        print(f"  [Pass 1A] {completed:4d}/{len(all_regions)} ({100*completed/len(all_regions):5.1f}%) | elapsed={el/60:5.1f}m | rate={rate:4.2f} reg/s | ETA_all={eta:4.1f}m", flush=True)
                except Exception as e:
                    print(f"  [Pass 1A WARN] {reg}: {e}", flush=True)
                    failed_1a.append(reg)

    if failed_1a:
        print(f"[Pass 1A] Retrying {len(failed_1a)} straggler regions sequentially...", flush=True)
        still_bad = []
        for reg in failed_1a:
            try:
                process_region_1a(reg, manifest["VariSummary"][reg])
            except Exception as e:
                print(f"  [Pass 1A ERROR] {reg}: {e}", flush=True)
                still_bad.append(reg)
        if still_bad:
            raise RuntimeError(f"Pass 1A batch had {len(still_bad)} failed regions: {still_bad[:10]}")

    remaining_after_1a = [r for r in all_regions if not (P1A_DIR / f"{r}_stat.json").exists()]
    if remaining_after_1a:
        print(f"[Pass 1A BATCH DONE] {len(all_regions) - len(remaining_after_1a)}/{len(all_regions)} complete ({len(remaining_after_1a)} left). Re-run to continue.", flush=True)
        return

    # Aggregate all 1,788 region stats & Pass-1A candidates
    for r in all_regions:
        done_stats.append(json.loads((P1A_DIR / f"{r}_stat.json").read_text()))
    stats_df = pd.DataFrame(done_stats)
    stats_df.to_csv(BASE_DIR / "allsky_1788_region_stats.csv", index=False)

    cand_files = sorted(P1A_DIR.glob("*_cand.csv"))
    pass1a_df = pd.concat([pd.read_csv(p, dtype={"region": str}) for p in cand_files], ignore_index=True)
    pass1a_df.to_csv(BASE_DIR / "allsky_pass1a_raw.csv", index=False)

    print(
        f"[Pass 1A COMPLETE] {len(stats_df)}/1788 regions | "
        f"Total VariSummary sources = {stats_df['n_vs_total'].sum():,} | "
        f"VariClassifierResult = {stats_df['n_vcr'].sum():,} | "
        f"Pass-1A candidates = {len(pass1a_df):,} across {len(cand_files)} regions",
        flush=True,
    )

    # ---------------- PASS 1B ----------------
    t1b = time.time()
    by_reg = {
        reg: list(zip(grp["source_id"].astype(int), grp["skew_g"]))
        for reg, grp in pass1a_df.groupby("region")
    }
    pending_1b_all = [r for r in sorted(by_reg.keys()) if not (P1B_DIR / f"{r}_enriched.csv").exists()]
    already_1b = len(by_reg) - len(pending_1b_all)
    pending_1b = pending_1b_all[:args.batch_1b] if args.batch_1b > 0 else pending_1b_all
    print(
        f"\n[Pass 1B] Enriching {len(by_reg)} non-empty regions ({len(pass1a_df):,} IDs) | "
        f"Already done: {already_1b} | Total remaining: {len(pending_1b_all)} | Running this batch: {len(pending_1b)}",
        flush=True,
    )

    failed_1b = []
    if pending_1b:
        completed = already_1b
        with ThreadPoolExecutor(max_workers=MAX_WORKERS_1B) as ex:
            fut_map = {ex.submit(process_region_1b, r, by_reg[r], manifest): r for r in pending_1b}
            for fut in as_completed(fut_map):
                reg = fut_map[fut]
                try:
                    fut.result()
                    completed += 1
                    if completed % 50 == 0 or completed == already_1b + len(pending_1b):
                        gc.collect()
                        el = time.time() - t1b
                        rate = (completed - already_1b) / max(el, 0.1)
                        eta = (len(by_reg) - completed) / max(rate, 1e-6) / 60.0
                        print(f"  [Pass 1B] {completed:4d}/{len(by_reg)} ({100*completed/len(by_reg):5.1f}%) | elapsed={el/60:5.1f}m | rate={rate:4.2f} reg/s | ETA_all={eta:4.1f}m", flush=True)
                except Exception as e:
                    print(f"  [Pass 1B WARN] {reg}: {e}", flush=True)
                    failed_1b.append(reg)

    if failed_1b:
        print(f"[Pass 1B] Retrying {len(failed_1b)} straggler regions...", flush=True)
        for reg in failed_1b:
            process_region_1b(reg, by_reg[reg], manifest)

    remaining_after_1b = [r for r in sorted(by_reg.keys()) if not (P1B_DIR / f"{r}_enriched.csv").exists()]
    if remaining_after_1b:
        print(f"[Pass 1B BATCH DONE] {len(by_reg) - len(remaining_after_1b)}/{len(by_reg)} complete ({len(remaining_after_1b)} left). Re-run to continue.", flush=True)
        return

    # Merge Pass 1A + Pass 1B (skip 0-row enriched CSVs cleanly)
    enr_parts = []
    for p in sorted(P1B_DIR.glob("*_enriched.csv")):
        d = pd.read_csv(p)
        if len(d) > 0 and "ra" in d.columns:
            enr_parts.append(d)
    enr_df = pd.concat(enr_parts, ignore_index=True)
    merged = pass1a_df.merge(enr_df, on="source_id", how="inner")

    # Apply exact uniform funnel cuts (note: first 155 regions stored pre-spurious rows too, so apply all cuts uniformly!)
    n0 = len(pass1a_df)
    m_sp = merged[
        ((merged["corr_exf"].isna()) | (merged["corr_exf"].abs() < 0.45))
        & ((merged["scan_sig"].isna()) | (merged["scan_sig"] < 6.0) | (merged["skew_g"] > 1.5))
    ].copy()
    m_sp.to_csv(BASE_DIR / "allsky_pass1b_spurious_clean.csv", index=False)

    m1 = m_sp[(m_sp["unreliable_g_photometry"] == False) & (m_sp["blended"] == 0)]
    m2 = m1[(m1["ipd_frac_multi_peak"].isna()) | (m1["ipd_frac_multi_peak"] < 10)]
    # ESA-unclassified or low-confidence/generic (NULL, OTHER, L, S, or best_prob < 0.50)
    m5 = m2[
        m2["vari_class"].isna()
        | m2["vari_class"].isin(["OTHER", "L", "S"])
        | (m2["vari_prob"] < 0.50)
    ].copy()

    # Derived astrophysics columns
    m5["abs_b"] = m5["b"].abs()
    m5["is_high_lat"] = m5["abs_b"] >= 20.0
    m5["in_ztf_sky"] = m5["dec"] >= -28.0
    valid_plx = (m5["parallax"] > 0) & (m5["plx_snr"] >= 5.0)
    m5["d_pc"] = np.where(valid_plx, 1000.0 / m5["parallax"], np.nan)
    m5["z_pc"] = np.where(valid_plx, m5["d_pc"] * np.sin(np.deg2rad(m5["b"])), np.nan)
    m5["M_G"] = np.where(valid_plx, m5["g_mag"] - 5.0 * np.log10(m5["d_pc"]) + 5.0, np.nan)
    m5["v_tan_kms"] = np.where(
        valid_plx & m5["pmra"].notna() & m5["pmdec"].notna(),
        4.74047 * np.hypot(m5["pmra"], m5["pmdec"]) / m5["parallax"],
        np.nan,
    )
    m5["bp_rp_amp_ratio"] = np.where(
        (m5["range_rp"] > 0.05) & m5["range_bp"].notna(),
        m5["range_bp"] / m5["range_rp"],
        np.nan,
    )
    m5["discovery_track"] = m5.apply(assign_track, axis=1)

    # Sort cleanly: high-lat first, then amplitude & skewness
    m5 = m5.sort_values(
        by=["is_high_lat", "discovery_track", "range_g", "skew_g"],
        ascending=[False, True, False, False],
    ).reset_index(drop=True)

    m5.to_csv(BASE_DIR / "allsky_clean_unclassified_catalog.csv", index=False)

    # Verify benchmarks
    sids_clean = set(m5["source_id"].astype(int))
    has_a = 22272502102194432 in sids_clean
    has_b = 104561395433708544 in sids_clean

    funnel = {
        "regions_total": len(all_regions),
        "regions_completed": len(stats_df),
        "n_vs_total_allsky": int(stats_df["n_vs_total"].sum()),
        "n_vcr_allsky": int(stats_df["n_vcr"].sum()),
        "n_sos_eb": int(stats_df["n_eb"].sum()),
        "n_sos_rrl": int(stats_df["n_rrl"].sum()),
        "n_sos_cep": int(stats_df["n_cep"].sum()),
        "n_sos_lpv": int(stats_df["n_lpv"].sum()),
        "n_sos_yso": int(stats_df["n_yso"].sum()),
        "n_sos_agn": int(stats_df["n_agn"].sum()),
        "n_sos_rot": int(stats_df["n_rot"].sum()),
        "n_coherent_bright_all": int(stats_df["n_coherent_bright"].sum()),
        "pass1a_non_sos": int(n0),
        "after_spurious_exf_scan": int(len(m_sp)),
        "after_unreliable_blended": int(len(m1)),
        "after_ipd_multi_peak": int(len(m2)),
        "final_clean_unclassified": int(len(m5)),
        "final_high_lat_ge20": int(m5["is_high_lat"].sum()),
        "final_low_lat_lt20": int((~m5["is_high_lat"]).sum()),
        "track_counts": m5["discovery_track"].value_counts().to_dict(),
        "vari_class_before_unclass_top12": m2["vari_class"].fillna("NULL").value_counts().head(12).to_dict(),
        "benchmark_target_a_recovered": bool(has_a),
        "benchmark_target_b_recovered": bool(has_b),
        "total_stage1_minutes": round((time.time() - t_start) / 60.0, 2),
    }
    (BASE_DIR / "stage1_funnel_summary.json").write_text(json.dumps(funnel, indent=2))
    print("\n=== STAGE 1 FUNNEL SUMMARY ===", flush=True)
    print(json.dumps(funnel, indent=2), flush=True)


if __name__ == "__main__":
    main()
