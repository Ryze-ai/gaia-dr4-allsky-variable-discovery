"""
AstroForensic Plan C — Targeted Optical-vs-Mid-IR Anti-Correlation & Spectral Shape-Shifter Hunter.
Scans 12 Gaia DR4 Parquet regions (~10M stars) for clean smooth non-periodic optical faders/mutators,
then concurrently cross-matches against NASA NEOWISE-R (10yr W1/W2) + Gaia DR4 EpochPhotometry
to rank candidates by TRUE Optical-vs-Infrared anti-correlation r(Gaia_G, NEOWISE_W1) < 0!
"""

import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import duckdb
import numpy as np
import pandas as pd

from scan_plan_c import list_cdn_parquets, fetch_neowise, bin_neowise_visits
from build_dossier import _find_parquet_for_source, build_single_dossier

OUT_DIR = Path(__file__).resolve().parent / "results"
REGIONS = ("000", "0010", "0011", "0012", "0013", "002", "0030", "0031", "0032", "0033", "0100", "0101")


def scan_regions_for_faders_and_mutators(regions=REGIONS) -> pd.DataFrame:
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    dfs = []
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
                CASE
                    WHEN v.skewness_mag_g_fov > 0.8 AND v.trimmed_range_mag_g_fov > 0.55 THEN 'DEEP_DIPPER'
                    WHEN v.skewness_mag_g_fov < -0.8 AND v.trimmed_range_mag_g_fov > 0.65 THEN 'OUTBURSTER'
                    WHEN abs(v.trimmed_range_mag_bp - v.trimmed_range_mag_rp) > 0.55 THEN 'COLOR_ASYM'
                    ELSE 'SMOOTH_SECULAR'
                END AS track
            FROM read_parquet({sqllist(vs_files)}) v
            WHERE v.num_selected_g_fov >= 35
              AND v.abbe_mag_g_fov < 0.30
              AND v.trimmed_range_mag_g_fov > 0.55
              AND v.in_vari_eclipsing_binary = false
              AND v.in_vari_rrlyrae = false
              AND v.in_vari_cepheid = false
              AND v.in_vari_long_period_variable = false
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
        WHERE g.phot_g_mean_mag < 16.5
          AND g.dec > -15.0
          AND (g.bp_rp IS NULL OR g.bp_rp < 3.8)
          AND (g.ipd_frac_multi_peak IS NULL OR g.ipd_frac_multi_peak < 10)
          AND (sp.phot_g_corr_exf IS NULL OR abs(sp.phot_g_corr_exf) < 0.45)
          AND (sp.phot_g_scanangle_sig24 IS NULL OR sp.phot_g_scanangle_sig24 < 6.0 OR c.skew_g > 1.5)
          AND (vc.vari_class IS NULL OR vc.vari_class NOT IN ('LPV', 'M', 'ECL', 'RR', 'CEP', 'EA_EB', 'EW', 'RRAB', 'RRC'))
        """
        df_r = con.execute(q).df()
        print(f"  [region={reg}] {time.time()-t0:.1f}s -> {len(df_r)} smooth bright non-LPV candidates", flush=True)
        dfs.append(df_r)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def eval_opt_ir_contradiction(row_dict: dict, ep_files_by_reg: dict) -> dict:
    sid = int(row_dict["source_id"])
    reg = str(row_dict["region"])
    ra, dec = float(row_dict["ra"]), float(row_dict["dec"])

    # 1. NEOWISE-R 10yr Mid-IR
    nw = bin_neowise_visits(fetch_neowise(ra, dec))
    if len(nw) < 5:
        row_dict.update({"n_nw": len(nw), "r_g_w1": np.nan, "r_g_w2": np.nan, "dw1": np.nan, "dw2": np.nan, "w1w2_med": np.nan, "dw1w2": np.nan})
        return row_dict

    # 2. Gaia DR4 EpochPhotometry via fast binary search
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    f_ep = _find_parquet_for_source(con, ep_files_by_reg[reg], sid)
    r_g_w1, r_g_w2 = np.nan, np.nan
    if f_ep:
        ep = con.execute(
            f"SELECT g_obs_time + 55197.0 AS mjd_g, g_mag FROM read_parquet('{f_ep}') WHERE source_id = {sid} ORDER BY g_obs_time"
        ).df().dropna()
        if len(ep) >= 12:
            nw_ov = nw[(nw["mjd"] >= ep["mjd_g"].min() - 40) & (nw["mjd"] <= ep["mjd_g"].max() + 40)]
            if len(nw_ov) >= 5:
                gi = np.interp(nw_ov["mjd"].values, ep["mjd_g"].values, ep["g_mag"].values)
                if np.std(gi) > 0.03 and np.std(nw_ov["w1"].values) > 0.03:
                    r_g_w1 = float(np.corrcoef(gi, nw_ov["w1"].values)[0, 1])
                if np.std(gi) > 0.03 and np.std(nw_ov["w2"].values) > 0.03:
                    r_g_w2 = float(np.corrcoef(gi, nw_ov["w2"].values)[0, 1])

    row_dict.update({
        "n_nw": len(nw),
        "r_g_w1": r_g_w1,
        "r_g_w2": r_g_w2,
        "dw1": float(nw["w1"].max() - nw["w1"].min()),
        "dw2": float(nw["w2"].max() - nw["w2"].min()),
        "w1w2_med": float(nw["w1_w2"].median()),
        "dw1w2": float(nw["w1_w2"].max() - nw["w1_w2"].min()),
    })
    return row_dict


def main():
    print("=== Hunting Optical-vs-Mid-IR Anti-Correlated Anomalies across 12 Gaia DR4 Regions (~10M stars) ===", flush=True)
    df = scan_regions_for_faders_and_mutators()
    print(f"\nFound {len(df)} smooth bright (G<16.5) non-LPV candidates across 12 regions!", flush=True)
    if df.empty:
        return
    df.to_csv(OUT_DIR / "gaia_dr4_12regions_smooth.csv", index=False)

    # Pre-list EpochPhotometry files per region
    ep_files_by_reg = {
        reg: sorted(list_cdn_parquets(f"Photometry/EpochPhotometry/data/region={reg}/"))
        for reg in df["region"].unique()
    }

    # Evaluate Top 30 by optical range + dipper skewness concurrently
    df["rank_score"] = df["range_g"] + 0.5 * df["skew_g"].clip(lower=0)
    top = df.sort_values("rank_score", ascending=False).head(30)
    print(f"\nEvaluating Top {len(top)} against NEOWISE-R 10yr Mid-IR...", flush=True)

    results = []
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(eval_opt_ir_contradiction, r.to_dict(), ep_files_by_reg) for _, r in top.iterrows()]
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            r1 = res["r_g_w1"]
            r1s = f"{r1:+.2f}" if pd.notna(r1) else " N/A"
            dw1s = f"{res['dw1']:.2f}" if pd.notna(res["dw1"]) else " N/A"
            w12s = f"{res['w1w2_med']:.2f}" if pd.notna(res["w1w2_med"]) else " N/A"
            print(
                f"  DR4 {res['source_id']:19d} [{res['track']:14s}] G={res['g_mag']:.2f} dG={res['range_g']:.2f} "
                f"skew={res['skew_g']:+.2f} | NW({res['n_nw']:2d}v) dW1={dw1s} W1-W2={w12s} r(G,W1)={r1s} cls={res.get('vari_class')}",
                flush=True,
            )

    res_df = pd.DataFrame(results).sort_values("r_g_w1", ascending=True, na_position="last")
    res_df.to_csv(OUT_DIR / "planC_12regions_anticorr_ranked.csv", index=False)
    print("\n=== TOP MOST ANTI-CORRELATED (OPTICAL vs MID-IR) CANDIDATES ===", flush=True)
    cols = ["region", "source_id", "track", "g_mag", "bp_rp", "range_g", "skew_g", "dw1", "dw2", "w1w2_med", "dw1w2", "r_g_w1", "r_g_w2", "vari_class"]
    pd.set_option("display.width", 220)
    print(res_df[cols].head(10).to_string(index=False), flush=True)

    # Automatically build full 6-panel dossier for the #1 most anti-correlated candidate (if r_g_w1 < 0)
    anti = res_df[res_df["r_g_w1"] < -0.25]
    if len(anti) > 0:
        d_dir = OUT_DIR / "dossiers"
        d_dir.mkdir(parents=True, exist_ok=True)
        for _, arow in anti.head(2).iterrows():
            build_single_dossier(arow, d_dir)


if __name__ == "__main__":
    main()
