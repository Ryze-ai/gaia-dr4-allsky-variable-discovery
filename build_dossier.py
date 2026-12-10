"""
AstroForensic Dossier Builder (Plan C: Gaia DR4 Epoch BP/RP × NEOWISE × ZTF × Legacy Surveys × DESI)

Given a Gaia DR4 candidate (source_id, region, ra, dec), builds:
  1. Structured JSON forensic dossier with quantitative cross-survey metrics & artifact flags.
  2. Publication-grade 6-panel multi-modal diagnostic PNG for VLM Proposer vs. Skeptic vetting:
     - Panel 1: Legacy Surveys DR10 RGB cutout (45" x 45") with Gaia DR4 neighbors & BP/RP 3.5" window overlay
     - Panel 2: Optical Long-Baseline Light Curve (Gaia DR4 G/BP/RP 2014-2020 + ZTF g/r/i 2018-2024)
     - Panel 3: Mid-Infrared 10-Year Light Curve (NEOWISE-R W1 3.4um & W2 4.6um, 2014-2024)
     - Panel 4: Color-Evolution & Optical-vs-IR Contradiction Track (Gaia BP-RP & NEOWISE W1-W2 vs MJD + scatter)
     - Panel 5: Gaia DR4 Epoch BP/RP Spectral Evolution (2D normalized heatmap OR brightest vs faintest epoch spectra + gate check!)
     - Panel 6: Forensic Metadata, Cross-IDs (NED / DESI / Gaia DR4 tables) & Automated Skeptic Checklist
"""

import io
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import duckdb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np
import pandas as pd
import requests

from scan_plan_c import (
    CDN_BASE,
    list_cdn_parquets,
    fetch_neowise,
    bin_neowise_visits,
    fetch_ztf,
    fetch_desi_dr1,
)


def fetch_legacy_cutout(ra: float, dec: float, size_px: int = 180, pixscale: float = 0.262) -> bytes | None:
    url = (
        f"https://www.legacysurvey.org/viewer/cutout.jpg"
        f"?ra={ra:.6f}&dec={dec:.6f}&layer=ls-dr10&pixscale={pixscale}&size={size_px}"
    )
    try:
        r = requests.get(url, timeout=15)
        if r.status_code == 200 and len(r.content) > 500:
            return r.content
    except Exception:
        pass
    return None


def fetch_ned_cone(ra: float, dec: float, radius_arcsec: float = 5.0) -> list[dict]:
    """Query NASA NED TAP or classic cone search within radius_arcsec."""
    try:
        r = requests.get(
            "https://ned.ipac.caltech.edu/tap/sync",
            params={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": (
                    f"SELECT TOP 5 prefname, pretype, z, ra, dec "
                    f"FROM objdir WHERE CONTAINS(POINT('J2000', ra, dec), "
                    f"CIRCLE('J2000', {ra:.6f}, {dec:.6f}, {radius_arcsec/3600.0:.6f}))=1"
                ),
            },
            timeout=15,
        )
        if r.status_code == 200 and "prefname" in r.text:
            df = pd.read_csv(io.StringIO(r.text))
            return df.to_dict(orient="records")
    except Exception:
        pass
    return []


def fetch_simbad_idia(ra: float, dec: float, radius_arcsec: float = 10.0) -> list[dict]:
    """Query SIMBAD IDIA mirror by sky coordinates (catches objects even if Gaia DR4 changed source_id)."""
    try:
        q = (
            f"SELECT TOP 5 main_id, otype, ra, dec, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f}))*3600.0 AS sep_arcsec "
            f"FROM basic WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_arcsec/3600.0:.6f})) "
            f"ORDER BY sep_arcsec ASC"
        )
        r = requests.post(
            "https://simbad.idia.ac.za/simbad/sim-tap/sync",
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
            timeout=20,
        )
        if r.status_code == 200 and "main_id" in r.text:
            df = pd.read_csv(io.StringIO(r.text))
            return df.to_dict(orient="records")
    except Exception:
        pass
    return []


def fetch_alerce_cone(ra: float, dec: float, radius_arcsec: float = 3.0) -> list[dict]:
    """Query ALeRCE ZTF broker for known ZTF alert OIDs within radius_arcsec."""
    try:
        r = requests.get(
            "https://api.alerce.online/ztf/v1/objects/",
            params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": radius_arcsec, "page_size": 5},
            timeout=15,
        )
        if r.status_code == 200:
            items = r.json().get("items", [])
            return [
                {"oid": it.get("oid"), "ndet": it.get("ndet"), "ndethist": it.get("ndethist")}
                for it in items
            ]
    except Exception:
        pass
    return []


def fetch_gaia_context(source_id: int, ra: float, dec: float) -> dict:
    """Query ESA Gaia DR4 TAP for full source details, DR3 neighbourhood ID check, neighbors within 10 arcsec, flags, QSO/alert membership."""
    out = {"neighbors_10arcsec": [], "flags": {}, "ap_class_ir": {}, "in_science_alerts": False, "dr3_match": {}}
    try:
        q_dr3 = (
            f"SELECT TOP 1 dr3_source_id, angular_distance, magnitude_difference "
            f"FROM gaiadr4.dr3_neighbourhood WHERE source_id = {source_id} "
            f"ORDER BY angular_distance ASC"
        )
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_dr3},
            timeout=15,
        )
        if r.status_code == 200 and "dr3_source_id" in r.text:
            df_dr3 = pd.read_csv(io.StringIO(r.text))
            if len(df_dr3) > 0:
                rec = df_dr3.to_dict(orient="records")[0]
                rec["dr3_source_id"] = int(rec["dr3_source_id"])
                rec["id_changed_from_dr3"] = (rec["dr3_source_id"] != int(source_id))
                out["dr3_match"] = rec
    except Exception:
        pass

    try:
        # Neighbors within 10 arcsec (critical to detect Gaia BP/RP 3.5"x2.1" window blending!)
        q_nb = (
            f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, "
            f"DISTANCE({ra:.6f}, {dec:.6f}, ra, dec)*3600.0 AS sep_arcsec "
            f"FROM gaiadr4.gaia_source "
            f"WHERE 1=CONTAINS(POINT(ra, dec), CIRCLE({ra:.6f}, {dec:.6f}, {10.0/3600.0:.6f})) "
            f"ORDER BY sep_arcsec ASC"
        )
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_nb},
            timeout=20,
        )
        if r.status_code == 200:
            df_nb = pd.read_csv(io.StringIO(r.text))
            out["neighbors_10arcsec"] = df_nb.to_dict(orient="records")
    except Exception:
        pass

    try:
        q_fl = f"SELECT * FROM gaiadr4.all_source_flags WHERE source_id = {source_id}"
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_fl},
            timeout=15,
        )
        if r.status_code == 200:
            df_fl = pd.read_csv(io.StringIO(r.text))
            if len(df_fl) > 0:
                out["flags"] = df_fl.iloc[0].to_dict()
    except Exception:
        pass

    try:
        q_ir = (
            f"SELECT classlabel_dsc_joint, classprob_dsc_combmod_quasar, "
            f"classprob_dsc_combmod_galaxy, classprob_dsc_combmod_star "
            f"FROM gaiadr4.ap_class_ir WHERE source_id = {source_id}"
        )
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_ir},
            timeout=15,
        )
        if r.status_code == 200:
            df_ir = pd.read_csv(io.StringIO(r.text))
            if len(df_ir) > 0:
                out["ap_class_ir"] = df_ir.iloc[0].to_dict()
    except Exception:
        pass

    try:
        q_al = f"SELECT TOP 1 * FROM gaiadr4.science_alerts WHERE source_id = {source_id}"
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_al},
            timeout=15,
        )
        if r.status_code == 200:
            df_al = pd.read_csv(io.StringIO(r.text))
            if len(df_al) > 0:
                out["in_science_alerts"] = True
                out["science_alert"] = df_al.iloc[0].to_dict()
    except Exception:
        pass

    return out


def _find_parquet_for_source(con, files: list[str], source_id: int) -> str | None:
    """O(log N) binary search using tiny Parquet footer metadata (~0.5s total)."""
    lo, hi = 0, len(files) - 1
    while lo <= hi:
        mid = (lo + hi) // 2
        f = files[mid]
        row = con.execute(
            f"SELECT MIN(CAST(stats_min_value AS BIGINT)), MAX(CAST(stats_max_value AS BIGINT)) "
            f"FROM parquet_metadata('{f}') WHERE path_in_schema = 'source_id'"
        ).fetchone()
        if not row or row[0] is None:
            return None
        mn, mx = row
        if source_id < mn:
            hi = mid - 1
        elif source_id > mx:
            lo = mid + 1
        else:
            return f
    return None


def fetch_gaia_epoch_phot_and_xp(con, region: str, source_id: int, g_mag: float):
    """Fetch Gaia DR4 EpochPhotometry and (if G<16) XpEpochSpectrumGoldenSample via CDN Parquet."""
    ep_df = pd.DataFrame()
    ep_files = sorted(list_cdn_parquets(f"Photometry/EpochPhotometry/data/region={region}/"))
    f_ep = _find_parquet_for_source(con, ep_files, source_id)
    if f_ep:
        ep_df = con.execute(f"""
            SELECT g_obs_time, g_mag, g_flux, g_flux_error,
                   bp_obs_time, bp_mag, bp_flux, bp_flux_error,
                   rp_obs_time, rp_mag, rp_flux, rp_flux_error, transit_acq_flags
            FROM read_parquet('{f_ep}')
            WHERE source_id = {source_id}
            ORDER BY g_obs_time
        """).df()
        ep_df["mjd_g"] = ep_df["g_obs_time"] + 55197.0
        ep_df["mjd_bp"] = ep_df["bp_obs_time"] + 55197.0
        ep_df["mjd_rp"] = ep_df["rp_obs_time"] + 55197.0

    xp_df = pd.DataFrame()
    if g_mag < 16.2:
        xp_files = sorted(list_cdn_parquets(f"Golden_sample/XpEpochSpectrumGoldenSample/data/region={region}/"))
        f_xp = _find_parquet_for_source(con, xp_files, source_id)
        if f_xp:
            xp_df = con.execute(f"""
                SELECT transit_id, bp_obs_time, bp_pseudo_wavelength, bp_flux, bp_gate,
                       rp_obs_time, rp_pseudo_wavelength, rp_flux, rp_gate
                FROM read_parquet('{f_xp}')
                WHERE source_id = {source_id}
                ORDER BY bp_obs_time
            """).df()
            if not xp_df.empty:
                xp_df["mjd"] = xp_df["bp_obs_time"] + 55197.0
    return ep_df, xp_df


def build_single_dossier(row: pd.Series, out_dir: Path, con=None) -> tuple[Path, Path]:
    if con is None:
        con = duckdb.connect()
        con.execute("INSTALL httpfs; LOAD httpfs;")

    sid = int(row["source_id"])
    reg = str(row["region"])
    ra, dec = float(row["ra"]), float(row["dec"])
    g_mag = float(row["g_mag"])
    track = str(row["track"])

    print(f"Building AstroForensic Dossier for Gaia DR4 {sid} ({track}, G={g_mag:.2f})...")
    ep_df, xp_df = fetch_gaia_epoch_phot_and_xp(con, reg, sid, g_mag)
    nw_raw = fetch_neowise(ra, dec)
    nw = bin_neowise_visits(nw_raw)
    ztf = fetch_ztf(ra, dec)
    desi = fetch_desi_dr1(ra, dec)
    ned = fetch_ned_cone(ra, dec)
    simbad = fetch_simbad_idia(ra, dec)
    alerce = fetch_alerce_cone(ra, dec)
    gctx = fetch_gaia_context(sid, ra, dec)
    cutout_bytes = fetch_legacy_cutout(ra, dec)

    # Skeptic checks
    other_neighbors = [n for n in gctx["neighbors_10arcsec"] if int(n["source_id"]) != sid]
    close_4arcsec = [n for n in other_neighbors if float(n["sep_arcsec"]) < 4.0]
    brighter_close = [
        n for n in close_4arcsec
        if pd.notna(n.get("phot_g_mean_mag")) and float(n["phot_g_mean_mag"]) < g_mag + 2.0
    ]

    # Gate uniformity check on XP epoch spectra
    xp_gates_bp = sorted(set(int(x) for x in xp_df["bp_gate"].dropna())) if not xp_df.empty else []
    xp_gates_rp = sorted(set(int(x) for x in xp_df["rp_gate"].dropna())) if not xp_df.empty else []

    # Compute detailed optical-vs-IR overlap correlation
    r_g_w1, r_g_w2 = np.nan, np.nan
    if len(nw) >= 4 and not ep_df.empty:
        ep_c = ep_df.dropna(subset=["mjd_g", "g_mag"]).sort_values("mjd_g")
        nw_ov = nw[(nw["mjd"] >= ep_c["mjd_g"].min() - 40) & (nw["mjd"] <= ep_c["mjd_g"].max() + 40)]
        if len(nw_ov) >= 4 and len(ep_c) >= 10:
            gi = np.interp(nw_ov["mjd"].values, ep_c["mjd_g"].values, ep_c["g_mag"].values)
            if np.std(gi) > 0.02 and np.std(nw_ov["w1"].values) > 0.02:
                r_g_w1 = float(np.corrcoef(gi, nw_ov["w1"].values)[0, 1])
            if np.std(gi) > 0.02 and np.std(nw_ov["w2"].values) > 0.02:
                r_g_w2 = float(np.corrcoef(gi, nw_ov["w2"].values)[0, 1])

    # Assemble JSON dossier
    dossier = {
        "source_id": sid,
        "region": reg,
        "track": track,
        "ra": ra,
        "dec": dec,
        "gaia_dr4_summary": {
            "g_mag": g_mag,
            "bp_rp": float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else None,
            "parallax": float(row["parallax"]) if pd.notna(row["parallax"]) else None,
            "plx_snr": float(row["plx_snr"]) if pd.notna(row["plx_snr"]) else None,
            "ruwe": float(row["ruwe"]) if pd.notna(row["ruwe"]) else None,
            "range_g": float(row["range_g"]),
            "range_bp": float(row["range_bp"]) if pd.notna(row["range_bp"]) else None,
            "range_rp": float(row["range_rp"]) if pd.notna(row["range_rp"]) else None,
            "skew_g": float(row["skew_g"]) if pd.notna(row["skew_g"]) else None,
            "abbe_g": float(row["abbe_g"]),
            "r_bp_rp": float(row["r_bp_rp"]) if pd.notna(row["r_bp_rp"]) else None,
            "scan_sig24": float(row["scan_sig"]) if pd.notna(row["scan_sig"]) else None,
            "corr_exf": float(row["corr_exf"]) if pd.notna(row["corr_exf"]) else None,
            "vari_class": None if pd.isna(row.get("vari_class")) else str(row["vari_class"]),
            "in_vari_agn": bool(row.get("in_vari_agn", False)),
            "in_vari_yso": bool(row.get("in_vari_yso", False)),
            "in_science_alerts": gctx["in_science_alerts"],
            "ap_class_ir": gctx["ap_class_ir"],
            "n_epoch_phot": len(ep_df),
            "n_epoch_xp": len(xp_df),
            "xp_gates_bp": xp_gates_bp,
            "xp_gates_rp": xp_gates_rp,
        },
        "neowise_10yr": {
            "n_visits": len(nw),
            "w1_med": float(nw["w1"].median()) if len(nw) else None,
            "w2_med": float(nw["w2"].median()) if len(nw) else None,
            "w1_w2_med": float(nw["w1_w2"].median()) if len(nw) else None,
            "dw1": float(nw["w1"].max() - nw["w1"].min()) if len(nw) else None,
            "dw2": float(nw["w2"].max() - nw["w2"].min()) if len(nw) else None,
            "dw1_w2": float(nw["w1_w2"].max() - nw["w1_w2"].min()) if len(nw) else None,
            "corr_gaiaG_neowiseW1": None if np.isnan(r_g_w1) else r_g_w1,
            "corr_gaiaG_neowiseW2": None if np.isnan(r_g_w2) else r_g_w2,
        },
        "ztf_optical": {
            "n_points": len(ztf),
            "bands": ztf["filtercode"].value_counts().to_dict() if not ztf.empty else {},
        },
        "external_crossmatch": {
            "desi_dr1": desi,
            "ned_matches": ned,
            "simbad_matches": simbad,
            "alerce_matches": alerce,
            "dr3_match": gctx.get("dr3_match", {}),
        },
        "skeptic_artifact_flags": {
            "n_neighbors_within_10arcsec": len(other_neighbors),
            "n_neighbors_within_4arcsec": len(close_4arcsec),
            "has_brighter_neighbor_within_4arcsec": len(brighter_close) > 0,
            "mixed_xp_gates": (len(xp_gates_bp) > 1 or len(xp_gates_rp) > 1),
            "high_ruwe": (pd.notna(row["ruwe"]) and float(row["ruwe"]) > 1.4),
        },
    }

    json_path = out_dir / f"dossier_{sid}.json"
    with open(json_path, "w") as fp:
        json.dump(dossier, fp, indent=2, default=str)

    # ===== PLOT 6-PANEL ASTROFORENSIC DIAGNOSTIC FIGURE =====
    plt.style.use("dark_background")
    fig, axes = plt.subplots(2, 3, figsize=(18, 10.5), dpi=130)
    fig.patch.set_facecolor("#0b0f17")
    for ax in axes.flat:
        ax.set_facecolor("#111827")

    title_str = (
        f"AstroForensic Dossier | Gaia DR4 {sid} [{track}]  "
        f"(RA={ra:.5f}, Dec={dec:.5f} | G={g_mag:.2f}, BP-RP={row['bp_rp']:.2f})"
    )
    fig.suptitle(title_str, fontsize=14, fontweight="bold", color="#f8fafc", y=0.98)

    # --- Panel 1: Legacy Surveys DR10 RGB Cutout + Gaia neighbors ---
    ax1 = axes[0, 0]
    if cutout_bytes:
        img = mpimg.imread(io.BytesIO(cutout_bytes), format="jpg")
        ax1.imshow(img, origin="upper")
        cx, cy = img.shape[1] / 2.0, img.shape[0] / 2.0
        # 3.5" Gaia BP/RP window radius (~13.4 px at 0.262"/px) & 10" circle
        circ_bprp = plt.Circle((cx, cy), 3.5 / 0.262, fill=False, edgecolor="#38bdf8", lw=1.4, ls="--", label='3.5" BP/RP win')
        circ_10 = plt.Circle((cx, cy), 10.0 / 0.262, fill=False, edgecolor="#94a3b8", lw=0.9, ls=":", label='10" radius')
        ax1.add_patch(circ_bprp)
        ax1.add_patch(circ_10)
        ax1.plot(cx, cy, "+", color="#f43f5e", ms=10, mew=1.5)
        ax1.legend(loc="lower left", fontsize=8, framealpha=0.6)
        ax1.set_title("1. Legacy Surveys DR10 RGB (47\"x47\")", fontsize=11, color="#e2e8f0")
    else:
        ax1.text(0.5, 0.5, "No Legacy DR10 Cutout", ha="center", va="center", color="#94a3b8")
        ax1.set_title("1. Optical Cutout (Unavailable)", fontsize=11)
    ax1.set_xticks([])
    ax1.set_yticks([])

    # --- Panel 2: Optical Light Curve (Gaia DR4 G/BP/RP + ZTF g/r/i) ---
    ax2 = axes[0, 1]
    if not ep_df.empty:
        ax2.plot(ep_df["mjd_g"], ep_df["g_mag"], "o-", ms=3.5, lw=0.9, color="#facc15", alpha=0.9, label="Gaia DR4 G")
        if ep_df["bp_mag"].notna().sum() > 5:
            ax2.plot(ep_df["mjd_bp"], ep_df["bp_mag"], ".-", ms=3, lw=0.7, color="#38bdf8", alpha=0.8, label="Gaia DR4 BP")
        if ep_df["rp_mag"].notna().sum() > 5:
            ax2.plot(ep_df["mjd_rp"], ep_df["rp_mag"], ".-", ms=3, lw=0.7, color="#fb7185", alpha=0.8, label="Gaia DR4 RP")
    if not ztf.empty:
        ztf_colors = {"zg": "#22d3ee", "zr": "#f97316", "zi": "#c084fc"}
        for fc, col in ztf_colors.items():
            sub = ztf[ztf["filtercode"] == fc].sort_values("mjd")
            if len(sub) > 0:
                ax2.scatter(sub["mjd"], sub["mag"], s=8, color=col, alpha=0.55, label=f"ZTF {fc} ({len(sub)})")
    ax2.invert_yaxis()
    ax2.set_xlabel("MJD (2014 -> 2024)", fontsize=9)
    ax2.set_ylabel("Optical Mag (fainter ↓)", fontsize=9)
    ax2.set_title(f"2. Optical 10-Yr LC: Gaia DR4 + ZTF (dG={row['range_g']:.2f})", fontsize=11, color="#e2e8f0")
    ax2.grid(alpha=0.2)
    ax2.legend(fontsize=7.5, ncol=2, framealpha=0.5)

    # --- Panel 3: Mid-IR 10-Year NEOWISE-R Light Curve ---
    ax3 = axes[0, 2]
    if len(nw) > 0:
        ax3.errorbar(nw["mjd"], nw["w1"], yerr=nw["w1_err"], fmt="o-", color="#fb923c", ms=4.5, lw=1.3, label="NEOWISE W1 (3.4µm)")
        ax3.errorbar(nw["mjd"], nw["w2"], yerr=nw["w2_err"], fmt="s-", color="#ef4444", ms=4.5, lw=1.3, label="NEOWISE W2 (4.6µm)")
        ax3.axvspan(56863, 58868, color="#38bdf8", alpha=0.08, label="Gaia DR4 epoch span")
        ax3.invert_yaxis()
        ax3.legend(fontsize=8, framealpha=0.5)
        dw1_s = f"{nw['w1'].max()-nw['w1'].min():.2f}"
        dw2_s = f"{nw['w2'].max()-nw['w2'].min():.2f}"
        ax3.set_title(f"3. NEOWISE-R 10-Yr Mid-IR (dW1={dw1_s}, dW2={dw2_s})", fontsize=11, color="#e2e8f0")
    else:
        ax3.text(0.5, 0.5, "No NEOWISE-R Detections", ha="center", va="center", color="#94a3b8")
        ax3.set_title("3. NEOWISE-R Mid-IR", fontsize=11)
    ax3.set_xlabel("MJD (2014 -> 2024)", fontsize=9)
    ax3.set_ylabel("Mid-IR Mag (fainter ↓)", fontsize=9)
    ax3.grid(alpha=0.2)

    # --- Panel 4: Color Evolution (Gaia BP-RP & NEOWISE W1-W2 vs MJD) ---
    ax4 = axes[1, 0]
    has_p4 = False
    if not ep_df.empty and ep_df["bp_mag"].notna().sum() > 5 and ep_df["rp_mag"].notna().sum() > 5:
        bprp_ep = ep_df["bp_mag"] - ep_df["rp_mag"]
        ax4.plot(ep_df["mjd_g"], bprp_ep, "o-", ms=3.5, lw=1.0, color="#60a5fa", label="Gaia BP - RP (left)")
        ax4.set_ylabel("Gaia BP - RP (redder ↑)", color="#60a5fa", fontsize=9)
        has_p4 = True
    if len(nw) > 0:
        ax4_r = ax4.twinx()
        ax4_r.plot(nw["mjd"], nw["w1_w2"], "s--", ms=4.5, lw=1.2, color="#f472b6", label="NEOWISE W1 - W2 (right)")
        ax4_r.set_ylabel("NEOWISE W1 - W2 (redder/dustier ↑)", color="#f472b6", fontsize=9)
        ax4_r.tick_params(axis="y", colors="#f472b6")
        has_p4 = True
    if not has_p4:
        ax4.text(0.5, 0.5, "Insufficient Color Data", ha="center", va="center", color="#94a3b8")
    r_str = f"{r_g_w1:+.2f}" if not np.isnan(r_g_w1) else "N/A"
    ax4.set_title(f"4. Color Evolution | r(G,W1)={r_str}, r(BP,RP)={row['r_bp_rp']:+.2f}", fontsize=11, color="#e2e8f0")
    ax4.set_xlabel("MJD", fontsize=9)
    ax4.grid(alpha=0.2)

    # --- Panel 5: Gaia DR4 Epoch BP/RP Spectral Evolution (or Optical-IR Phase Scatter) ---
    ax5 = axes[1, 1]
    if not xp_df.empty and len(xp_df) >= 6:
        # Compare brightest 20% epochs vs faintest 20% epochs in normalized BP + RP spectra!
        valid_rows = []
        for _, xrow in xp_df.iterrows():
            bp_f = np.asarray(xrow["bp_flux"], dtype=float)
            rp_f = np.asarray(xrow["rp_flux"], dtype=float)
            if len(bp_f) >= 50 and len(rp_f) >= 50 and np.all(np.isfinite(bp_f[5:55])) and np.all(np.isfinite(rp_f[5:55])):
                tot = np.nanmedian(bp_f[10:50]) + np.nanmedian(rp_f[10:50])
                valid_rows.append((float(xrow["mjd"]), tot, bp_f[5:55], rp_f[5:55]))
        if len(valid_rows) >= 6:
            valid_rows.sort(key=lambda t: t[1])
            k = max(2, len(valid_rows) // 5)
            faint_bp = np.median([t[2] for t in valid_rows[:k]], axis=0)
            faint_rp = np.median([t[3] for t in valid_rows[:k]], axis=0)
            bright_bp = np.median([t[2] for t in valid_rows[-k:]], axis=0)
            bright_rp = np.median([t[3] for t in valid_rows[-k:]], axis=0)
            # Normalize each state by its combined 95th percentile to show PURE SPECTRAL SHAPE CHANGE!
            faint_cat = np.concatenate([faint_bp, faint_rp])
            bright_cat = np.concatenate([bright_bp, bright_rp])
            faint_n = faint_cat / max(1e-9, np.percentile(faint_cat, 95))
            bright_n = bright_cat / max(1e-9, np.percentile(bright_cat, 95))
            x_idx = np.arange(len(faint_n))
            ax5.plot(x_idx[:50], bright_n[:50], color="#38bdf8", lw=1.8, label=f"Brightest {k} epochs (BP)")
            ax5.plot(x_idx[50:], bright_n[50:], color="#fb7185", lw=1.8, label=f"Brightest {k} epochs (RP)")
            ax5.plot(x_idx[:50], faint_n[:50], color="#38bdf8", lw=1.5, ls="--", alpha=0.85, label=f"Faintest {k} epochs (BP)")
            ax5.plot(x_idx[50:], faint_n[50:], color="#fb7185", lw=1.5, ls="--", alpha=0.85, label=f"Faintest {k} epochs (RP)")
            ax5.axvline(50, color="#94a3b8", ls=":", lw=1)
            ax5.set_xlabel("Pseudo-wavelength sample [0-49: BP (blue->red) | 50-99: RP]", fontsize=8.5)
            ax5.set_ylabel("Shape-Normalized Flux (95th pct = 1)", fontsize=9)
            ax5.set_title(f"5. Gaia DR4 Epoch BP/RP Spectral Shape ({len(valid_rows)} ep, gates={xp_gates_bp})", fontsize=10.5, color="#e2e8f0")
            ax5.legend(fontsize=7.5, framealpha=0.5)
            ax5.grid(alpha=0.2)
        else:
            ax5.text(0.5, 0.5, "Epoch XP rows invalid/sparse", ha="center", va="center", color="#94a3b8")
    else:
        # Fallback: Optical G vs Mid-IR W1 scatter colored by MJD
        if len(nw) >= 4 and not ep_df.empty:
            ep_c = ep_df.dropna(subset=["mjd_g", "g_mag"]).sort_values("mjd_g")
            nw_ov = nw[(nw["mjd"] >= ep_c["mjd_g"].min() - 40) & (nw["mjd"] <= ep_c["mjd_g"].max() + 40)]
            if len(nw_ov) >= 3:
                gi = np.interp(nw_ov["mjd"].values, ep_c["mjd_g"].values, ep_c["g_mag"].values)
                sc = ax5.scatter(gi, nw_ov["w1"].values, c=nw_ov["mjd"].values, cmap="viridis", s=55, edgecolor="white", lw=0.5)
                plt.colorbar(sc, ax=ax5, label="MJD")
                ax5.invert_xaxis()
                ax5.invert_yaxis()
                ax5.set_xlabel("Gaia DR4 G Mag (brighter →)")
                ax5.set_ylabel("NEOWISE W1 Mag (brighter ↑)")
                ax5.set_title(f"5. Optical vs Mid-IR Track (G>16, r={r_str})", fontsize=11, color="#e2e8f0")
                ax5.grid(alpha=0.2)
            else:
                ax5.text(0.5, 0.5, "G>16 (no Golden XP) & no overlap", ha="center", va="center", color="#94a3b8")
        else:
            ax5.text(0.5, 0.5, "No Golden Epoch XP (G>=16)", ha="center", va="center", color="#94a3b8")

    # --- Panel 6: Forensic Summary & Skeptic Checklist ---
    ax6 = axes[1, 2]
    ax6.axis("off")
    ned_str = ", ".join(f"{m['prefname']} ({m['pretype']}, z={m.get('z','?')})" for m in ned[:2]) if ned else "None within 5\""
    sim_str = ", ".join(f"{m['main_id']} ({m['otype']}, {m['sep_arcsec']:.1f}\")" for m in simbad[:2]) if simbad else "NONE (<10\")"
    al_str = ", ".join(f"{m['oid']} (n={m['ndet']})" for m in alerce[:2]) if alerce else "None (<3\")"
    dr3m = gctx.get("dr3_match", {})
    dr3_str = (
        f"ID CHANGED! DR3={dr3m.get('dr3_source_id')}"
        if dr3m.get("id_changed_from_dr3")
        else (f"Same ({dr3m.get('dr3_source_id')})" if dr3m else "N/A")
    )
    desi_str = f"{desi.get('spectype','-')} {desi.get('subtype','')} z={desi.get('z', np.nan):.4f}" if desi else "Not in DESI DR1"
    ap_ir = gctx["ap_class_ir"]
    ap_str = (
        f"{ap_ir.get('classlabel_dsc_joint','-')} "
        f"(QSO={ap_ir.get('classprob_dsc_combmod_quasar',0):.2f}, "
        f"Gal={ap_ir.get('classprob_dsc_combmod_galaxy',0):.2f}, "
        f"Star={ap_ir.get('classprob_dsc_combmod_star',0):.2f})"
        if ap_ir else "N/A"
    )
    plx_str = f"{row['parallax']:.3f} mas (SNR={row['plx_snr']:.1f})" if pd.notna(row["parallax"]) else "N/A"
    lines = [
        "6. ASTROFORENSIC DOSSIER & SKEPTIC AUDIT",
        "─" * 44,
        f"Track / Gaia Class : {track} / {row.get('vari_class') or 'UNCLASSIFIED'}",
        f"SIMBAD IDIA (<10\") : {sim_str[:46]}",
        f"ALeRCE ZTF / DR3   : {al_str[:22]} | {dr3_str[:22]}",
        f"Gaia+IR (DSC)      : {ap_str}",
        f"Parallax / RUWE    : {plx_str} | RUWE={row['ruwe']:.2f}",
        f"Opt Range (G/BP/RP): {row['range_g']:.2f} / {row['range_bp']:.2f} / {row['range_rp']:.2f} mag",
        f"Abbe / Skew / rBPRP: {row['abbe_g']:.3f} / {row['skew_g']:+.2f} / {row['r_bp_rp']:+.2f}",
        f"NEOWISE (W1-W2)    : {dossier['neowise_10yr']['w1_w2_med'] if dossier['neowise_10yr']['w1_w2_med'] is not None else -9:.2f} (dW1={dossier['neowise_10yr']['dw1'] if dossier['neowise_10yr']['dw1'] is not None else -1:.2f}, dW2={dossier['neowise_10yr']['dw2'] if dossier['neowise_10yr']['dw2'] is not None else -1:.2f})",
        f"Corr(Gaia G, W1/W2): {r_str} / {f'{r_g_w2:+.2f}' if not np.isnan(r_g_w2) else 'N/A'}",
        f"DESI / NED (<5\")   : {desi_str[:22]} | {ned_str[:20]}",
        "─" * 44,
        "SKEPTIC ARTIFACT CHECKS:",
        f"  • Neighbors <4\" / <10\" : {len(close_4arcsec)} / {len(other_neighbors)} (brighter<4\": {len(brighter_close)>0})",
        f"  • Scan-angle sig24     : {row['scan_sig']:.2f}" if pd.notna(row["scan_sig"]) else "  • Scan-angle sig24     : NaN",
        f"  • Corr with ExcessFact : {row['corr_exf']:+.2f}" if pd.notna(row["corr_exf"]) else "  • Corr with ExcessFact : NaN",
        f"  • Mixed XP Gates       : {dossier['skeptic_artifact_flags']['mixed_xp_gates']} (BP={xp_gates_bp})",
    ]
    ax6.text(
        0.02, 0.96, "\n".join(lines),
        transform=ax6.transAxes, va="top", ha="left",
        fontsize=8.6, family="monospace", color="#e2e8f0", linespacing=1.45,
    )

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    png_path = out_dir / f"dossier_{sid}.png"
    fig.savefig(png_path, dpi=130, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"  -> Saved {png_path} & {json_path}")
    return png_path, json_path


if __name__ == "__main__":
    base_dir = Path(__file__).resolve().parent
    csv_path = base_dir / "results" / "planC_crossmatched_top18.csv"
    if not csv_path.exists():
        print("Run scan_plan_c.py first.")
        sys.exit(1)
    df = pd.read_csv(csv_path, dtype={"region": str})
    out_dir = base_dir / "results" / "dossiers"
    out_dir.mkdir(parents=True, exist_ok=True)
    # Pick top 4 most interesting targets by cross-survey contradiction or huge smooth anomalies
    sids = [int(x) for x in sys.argv[1:]] if len(sys.argv) > 1 else df["source_id"].head(4).tolist()
    con = duckdb.connect()
    con.execute("INSTALL httpfs; LOAD httpfs;")
    for sid in sids:
        sub = df[df["source_id"] == sid]
        if len(sub) > 0:
            build_single_dossier(sub.iloc[0], out_dir, con=con)
