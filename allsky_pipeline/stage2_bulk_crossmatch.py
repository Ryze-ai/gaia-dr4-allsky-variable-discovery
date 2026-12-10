"""
AstroForensic All-Sky Gaia DR4 Pipeline — Stage 2:
Bulk All-Sky Cross-Match against AAVSO VSX, GCVS, SIMBAD (IDIA TAP), AllWISE, and 2MASS.

Uses the fastest, highest-reliability endpoint for each catalog:
  - AAVSO VSX (B/vsx/vsx, 5") & GCVS (B/gcvs/gcvs_cat, 5"): Harvard CfA VizieR bulk asu-tsv
  - SIMBAD (5"): IDIA SIMBAD TAP VOTable UPLOAD
  - AllWISE (W1/W2/W3/W4) & 2MASS (J/H/Ks) + DR3 ID mapping: ESA Gaia TAP native
    pre-matched joins via gaiadr4.dr3_neighbourhood -> gaiadr3.*_best_neighbour
    (immune to DR4/DR3 source_id splits!).
"""

import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

BASE_DIR = Path(__file__).resolve().parent.parent / "results" / "allsky_dr4"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SIMBAD_TAP = "https://simbad.idia.ac.za/simbad/sim-tap/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"

BATCH_SIZE = 200


def query_vizier_bulk(df_sub: pd.DataFrame, cat: str, cols: str, radius_arcsec: float = 5.0) -> dict[int, dict]:
    lines_in = [f"{float(r['ra']):.6f} {float(r['dec']):+.6f}" for _, r in df_sub.iterrows()]
    coords_txt = "\n".join(lines_in) + "\n"
    col_names = [c.strip() for c in cols.split(",")]

    last_err = None
    for attempt in range(4):
        try:
            r = requests.post(
                VIZIER_URL,
                data={
                    "-source": cat,
                    "-c.rs": str(radius_arcsec),
                    "-out": cols,
                    "-out.max": "unlimited",
                },
                files={"-c": ("coords.txt", coords_txt.encode("utf-8"))},
                timeout=45,
            )
            r.raise_for_status()
            best: dict[int, dict] = {}
            for raw in r.text.splitlines():
                if not raw or raw.startswith("#"):
                    continue
                parts = raw.split("\t")
                if len(parts) < 2:
                    continue
                q_s = parts[0].strip()
                if not q_s.isdigit():
                    continue
                q_idx = int(q_s) - 1
                try:
                    sep = float(parts[1].strip())
                except ValueError:
                    continue
                if q_idx < 0 or q_idx >= len(df_sub):
                    continue
                if q_idx not in best or sep < best[q_idx]["_r"]:
                    rec = {"_r": sep}
                    for ci, cname in enumerate(col_names):
                        val = parts[ci].strip() if ci < len(parts) else ""
                        rec[cname] = val
                    rec["_r"] = sep
                    best[q_idx] = rec
            return best
        except Exception as e:
            last_err = str(e)
            time.sleep(2.0 * (2 ** attempt))
    raise RuntimeError(f"VizieR bulk failed for {cat}: {last_err}")


def query_simbad_bulk(df_sub: pd.DataFrame, radius_arcsec: float = 5.0) -> dict[int, dict]:
    rows_xml = [
        f"<TR><TD>{int(r['source_id'])}</TD><TD>{float(r['ra']):.7f}</TD><TD>{float(r['dec']):.7f}</TD></TR>"
        for _, r in df_sub.iterrows()
    ]
    vot = (
        '<?xml version="1.0"?>'
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
        "<RESOURCE><TABLE>"
        '<FIELD name="sid" datatype="long"/>'
        '<FIELD name="ra" datatype="double"/>'
        '<FIELD name="dec" datatype="double"/>'
        "<DATA><TABLEDATA>"
        + "".join(rows_xml)
        + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
    )
    adql = f"""
    SELECT u.sid, b.main_id, b.otype, b.nbref,
           DISTANCE(POINT('ICRS', u.ra, u.dec), POINT('ICRS', b.ra, b.dec))*3600.0 AS sep_arcsec
    FROM TAP_UPLOAD.t1 AS u
    JOIN basic AS b
      ON 1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', u.ra, u.dec, {radius_arcsec}/3600.0))
    """
    last_err = None
    for attempt in range(4):
        try:
            r = requests.post(
                SIMBAD_TAP,
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "QUERY": adql,
                    "UPLOAD": "t1,param:t1",
                },
                files={"t1": ("t1.xml", vot.encode("utf-8"))},
                timeout=60,
            )
            r.raise_for_status()
            if not r.text.strip() or r.text.lstrip().startswith("<"):
                raise RuntimeError(f"Unexpected SIMBAD response: {r.text[:200]}")
            sdf = pd.read_csv(io.StringIO(r.text))
            best: dict[int, dict] = {}
            for _, row in sdf.iterrows():
                sid = int(row["sid"])
                sep = float(row["sep_arcsec"])
                if sid not in best or sep < best[sid]["simbad_sep_arcsec"]:
                    best[sid] = {
                        "simbad_main_id": str(row["main_id"]),
                        "simbad_otype": str(row["otype"]),
                        "simbad_nbref": int(row["nbref"]) if pd.notna(row["nbref"]) else 0,
                        "simbad_sep_arcsec": round(sep, 3),
                    }
            return best
        except Exception as e:
            last_err = str(e)
            time.sleep(2.5 * (2 ** attempt))
    raise RuntimeError(f"IDIA SIMBAD bulk failed: {last_err}")


def query_gaia_tap_ir_bulk(sids: list[int]) -> tuple[dict[int, dict], dict[int, dict], dict[int, dict]]:
    """
    Query ESA Gaia TAP for DR3 mapping + AllWISE + 2MASS via native pre-matched joins.
    Uses gaiadr4.dr3_neighbourhood so DR4/DR3 source_id splits are seamlessly bridged!
    """
    id_str = ",".join(str(int(s)) for s in sids)

    def _run(q: str) -> pd.DataFrame:
        last_err = None
        for attempt in range(4):
            try:
                r = requests.post(
                    GAIA_TAP,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                    timeout=60,
                )
                r.raise_for_status()
                if not r.text.strip() or r.text.lstrip().startswith("<"):
                    raise RuntimeError(f"TAP error: {r.text[:250]}")
                return pd.read_csv(io.StringIO(r.text))
            except Exception as e:
                last_err = str(e)
                time.sleep(2.0 * (2 ** attempt))
        raise RuntimeError(f"ESA Gaia TAP query failed: {last_err}")

    # 1. DR4 -> closest DR3 mapping
    q_dr3 = f"""
    SELECT source_id, dr3_source_id, angular_distance
    FROM gaiadr4.dr3_neighbourhood
    WHERE source_id IN ({id_str})
    """
    df_dr3 = _run(q_dr3)
    dr3_map: dict[int, dict] = {}
    for _, r in df_dr3.iterrows():
        s4 = int(r["source_id"])
        dist = float(r["angular_distance"]) if pd.notna(r["angular_distance"]) else 99.0
        if s4 not in dr3_map or dist < dr3_map[s4]["dr3_dist_arcsec"]:
            s3 = int(r["dr3_source_id"])
            dr3_map[s4] = {
                "dr3_source_id": s3,
                "dr3_dist_arcsec": round(dist, 3),
                "dr3_id_split": (s3 != s4),
            }

    # Build lookup list of DR3 IDs (fallback to DR4 ID if no neighbourhood row)
    s4_to_s3 = {int(s): dr3_map[int(s)]["dr3_source_id"] if int(s) in dr3_map else int(s) for s in sids}
    s3_to_s4s: dict[int, list[int]] = {}
    for s4, s3 in s4_to_s3.items():
        s3_to_s4s.setdefault(s3, []).append(s4)
    dr3_str = ",".join(str(x) for x in sorted(s3_to_s4s.keys()))

    # 2. AllWISE via gaiadr3.allwise_best_neighbour
    q_aw = f"""
    SELECT bn.source_id AS dr3_id, aw.designation, aw.w1mpro, aw.w1mpro_error,
           aw.w2mpro, aw.w2mpro_error, aw.w3mpro, aw.w3mpro_error, aw.w4mpro,
           aw.cc_flags, aw.ext_flag, bn.angular_distance
    FROM gaiadr3.allwise_best_neighbour bn
    JOIN gaiadr1.allwise_original_valid aw ON bn.original_ext_source_id = aw.designation
    WHERE bn.source_id IN ({dr3_str})
    """
    df_aw = _run(q_aw)
    aw_map: dict[int, dict] = {}
    for _, r in df_aw.iterrows():
        s3 = int(r["dr3_id"])
        for s4 in s3_to_s4s.get(s3, []):
            aw_map[s4] = r.to_dict()

    # 3. 2MASS via gaiadr3.tmass_psc_xsc_best_neighbour
    q_tm = f"""
    SELECT bn.source_id AS dr3_id, tm.designation, tm.j_m, tm.h_m, tm.ks_m, tm.ph_qual
    FROM gaiadr3.tmass_psc_xsc_best_neighbour bn
    JOIN gaiadr1.tmass_original_valid tm ON bn.original_ext_source_id = tm.designation
    WHERE bn.source_id IN ({dr3_str})
    """
    df_tm = _run(q_tm)
    tm_map: dict[int, dict] = {}
    for _, r in df_tm.iterrows():
        s3 = int(r["dr3_id"])
        for s4 in s3_to_s4s.get(s3, []):
            tm_map[s4] = r.to_dict()

    return dr3_map, aw_map, tm_map


def _to_float(val):
    if val is None or val == "":
        return np.nan
    try:
        return float(val)
    except (ValueError, TypeError):
        return np.nan


def main():
    t0 = time.time()
    in_path = BASE_DIR / "allsky_clean_unclassified_catalog.csv"
    df = pd.read_csv(in_path, dtype={"region": str})
    n_tot = len(df)
    print(f"=== Stage 2: Bulk Cross-Match for {n_tot:,} Clean All-Sky Candidates ===", flush=True)

    df["in_vsx"] = False
    df["vsx_oid"] = ""
    df["vsx_name"] = ""
    df["vsx_type"] = ""
    df["vsx_period"] = np.nan
    df["vsx_sep_arcsec"] = np.nan

    df["in_gcvs"] = False
    df["gcvs_name"] = ""
    df["gcvs_type"] = ""

    df["in_simbad"] = False
    df["simbad_main_id"] = ""
    df["simbad_otype"] = ""
    df["simbad_nbref"] = 0
    df["simbad_sep_arcsec"] = np.nan

    df["dr3_source_id_s2"] = ""
    df["dr3_id_split_s2"] = False

    df["allwise_id"] = ""
    df["W1mag"] = np.nan
    df["e_W1mag"] = np.nan
    df["W2mag"] = np.nan
    df["e_W2mag"] = np.nan
    df["W3mag"] = np.nan
    df["e_W3mag"] = np.nan
    df["W4mag"] = np.nan
    df["allwise_ccf"] = ""
    df["allwise_ex"] = np.nan
    df["allwise_sep_arcsec"] = np.nan

    df["twomass_id"] = ""
    df["Jmag"] = np.nan
    df["Hmag"] = np.nan
    df["Kmag"] = np.nan
    df["twomass_qflg"] = ""

    n_batches = (n_tot + BATCH_SIZE - 1) // BATCH_SIZE
    for bi in range(n_batches):
        lo = bi * BATCH_SIZE
        hi = min(n_tot, lo + BATCH_SIZE)
        sub = df.iloc[lo:hi].reset_index(drop=True)
        tb = time.time()

        # 1. AAVSO VSX (5")
        vsx = query_vizier_bulk(sub, "B/vsx/vsx", "_q,_r,OID,Name,Type,max,min,Period", radius_arcsec=5.0)
        for j, m in vsx.items():
            idx = lo + j
            df.at[idx, "in_vsx"] = True
            df.at[idx, "vsx_oid"] = m.get("OID", "")
            df.at[idx, "vsx_name"] = m.get("Name", "")
            df.at[idx, "vsx_type"] = m.get("Type", "")
            df.at[idx, "vsx_period"] = _to_float(m.get("Period", ""))
            df.at[idx, "vsx_sep_arcsec"] = round(m["_r"], 3)

        # 2. GCVS (5")
        gcvs = query_vizier_bulk(sub, "B/gcvs/gcvs_cat", "_q,_r,GCVS,VarType", radius_arcsec=5.0)
        for j, m in gcvs.items():
            idx = lo + j
            df.at[idx, "in_gcvs"] = True
            df.at[idx, "gcvs_name"] = m.get("GCVS", "")
            df.at[idx, "gcvs_type"] = m.get("VarType", "")

        # 3. IDIA SIMBAD TAP (5")
        sim = query_simbad_bulk(sub, radius_arcsec=5.0)
        for j in range(len(sub)):
            sid = int(sub.at[j, "source_id"])
            if sid in sim:
                idx = lo + j
                df.at[idx, "in_simbad"] = True
                df.at[idx, "simbad_main_id"] = sim[sid]["simbad_main_id"]
                df.at[idx, "simbad_otype"] = sim[sid]["simbad_otype"]
                df.at[idx, "simbad_nbref"] = sim[sid]["simbad_nbref"]
                df.at[idx, "simbad_sep_arcsec"] = sim[sid]["simbad_sep_arcsec"]

        # 4. ESA Gaia TAP native DR3 + AllWISE + 2MASS
        sids_batch = [int(x) for x in sub["source_id"]]
        dr3_map, aw_map, tm_map = query_gaia_tap_ir_bulk(sids_batch)
        for j, sid in enumerate(sids_batch):
            idx = lo + j
            if sid in dr3_map:
                df.at[idx, "dr3_source_id_s2"] = str(dr3_map[sid]["dr3_source_id"])
                df.at[idx, "dr3_id_split_s2"] = bool(dr3_map[sid]["dr3_id_split"])
            if sid in aw_map:
                m = aw_map[sid]
                df.at[idx, "allwise_id"] = str(m.get("designation", ""))
                df.at[idx, "W1mag"] = _to_float(m.get("w1mpro"))
                df.at[idx, "e_W1mag"] = _to_float(m.get("w1mpro_error"))
                df.at[idx, "W2mag"] = _to_float(m.get("w2mpro"))
                df.at[idx, "e_W2mag"] = _to_float(m.get("w2mpro_error"))
                df.at[idx, "W3mag"] = _to_float(m.get("w3mpro"))
                df.at[idx, "e_W3mag"] = _to_float(m.get("w3mpro_error"))
                df.at[idx, "W4mag"] = _to_float(m.get("w4mpro"))
                df.at[idx, "allwise_ccf"] = str(m.get("cc_flags", ""))
                df.at[idx, "allwise_ex"] = _to_float(m.get("ext_flag"))
                df.at[idx, "allwise_sep_arcsec"] = round(_to_float(m.get("angular_distance")), 3) if pd.notna(_to_float(m.get("angular_distance"))) else np.nan
            if sid in tm_map:
                m = tm_map[sid]
                df.at[idx, "twomass_id"] = str(m.get("designation", ""))
                df.at[idx, "Jmag"] = _to_float(m.get("j_m"))
                df.at[idx, "Hmag"] = _to_float(m.get("h_m"))
                df.at[idx, "Kmag"] = _to_float(m.get("ks_m"))
                df.at[idx, "twomass_qflg"] = str(m.get("ph_qual", ""))

        print(
            f"  Batch {bi+1:2d}/{n_batches} [{lo:4d}:{hi:4d}] ({time.time()-tb:4.1f}s) | "
            f"VSX={len(vsx):3d}, GCVS={len(gcvs):2d}, SIMBAD={len(sim):3d}, AllWISE={len(aw_map):3d}, 2MASS={len(tm_map):3d}",
            flush=True,
        )

    # Derived IR & novelty flags
    df["W1_W2"] = df["W1mag"] - df["W2mag"]
    df["J_K"] = df["Jmag"] - df["Kmag"]
    df["has_ir_excess"] = df["W1_W2"] > 0.25
    df["is_known_any"] = df["in_vsx"] | df["in_gcvs"] | df["in_simbad"]
    df["is_uncataloged_vsx_simbad"] = (~df["in_vsx"]) & (~df["in_gcvs"]) & (~df["in_simbad"])

    out_full = BASE_DIR / "allsky_crossmatched_catalog.csv"
    df.to_csv(out_full, index=False)

    uncat = df[df["is_uncataloged_vsx_simbad"]].copy()
    uncat.to_csv(BASE_DIR / "allsky_uncataloged_candidates.csv", index=False)

    summary = {
        "n_clean_allsky": int(len(df)),
        "n_in_vsx": int(df["in_vsx"].sum()),
        "n_in_simbad": int(df["in_simbad"].sum()),
        "n_in_gcvs": int(df["in_gcvs"].sum()),
        "n_known_any": int(df["is_known_any"].sum()),
        "n_dr3_id_splits_allsky": int(df["dr3_id_split_s2"].sum()),
        "n_allwise_matched": int((df["allwise_id"] != "").sum()),
        "n_2mass_matched": int((df["twomass_id"] != "").sum()),
        "n_uncataloged_total": int(len(uncat)),
        "n_uncataloged_high_lat": int(uncat["is_high_lat"].sum()),
        "n_uncataloged_low_lat": int((~uncat["is_high_lat"]).sum()),
        "uncataloged_by_track": uncat["discovery_track"].value_counts().to_dict(),
        "uncataloged_high_lat_by_track": uncat[uncat["is_high_lat"]]["discovery_track"].value_counts().to_dict(),
        "uncataloged_no_ir_excess_high_lat_dippers": int(
            ((uncat["is_high_lat"]) & (uncat["discovery_track"] == "HIGH_LAT_DIPPER") & (~uncat["has_ir_excess"])).sum()
        ),
        "known_vsx_top_types": df[df["in_vsx"]]["vsx_type"].value_counts().head(15).to_dict(),
        "known_simbad_top_otypes": df[df["in_simbad"]]["simbad_otype"].value_counts().head(15).to_dict(),
        "elapsed_s": round(time.time() - t0, 1),
    }
    (BASE_DIR / "stage2_crossmatch_summary.json").write_text(json.dumps(summary, indent=2))
    print("\n=== STAGE 2 BULK CROSS-MATCH SUMMARY ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
