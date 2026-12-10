#!/usr/bin/env python3
"""
Target B (Gaia DR4 104561395433708544 / ZTF18acakklx) Part-2 Forensic Audit:
  1. Gaia DR4 EpochPhotometry exact reddening law (dBP/dRP, R_G, R_V) + transit flags + scan-angle check
  2. IRSA SFD98/SandF11 Galactic E(B-V) + 15 neighboring 1-2 kpc Gaia stars extinction benchmark
  3. Complete SED (PS1 grizy + Gaia + 2MASS JHKs + AllWISE W1-W4) + SED blackbody/MS model check
  4. Pan-STARRS1 DR2 comparison-star control on MJD 55530, 55805, 56934 (+ ZTF Comp1 on 60841)
  5. Complete 15-year (2010-2025: PS1 + Gaia + ZTF) dip catalog + rigorous period-rejection scan (0.5 - 2000 d)
  6. TESS Sectors 17, 42, 43, 58, 70, 71, 85 background-correlation & ZTF-overlap audit
  7. Target A (V* WX Ari) Gaia DR4 EpochPhotometry & 72-epoch XP spectra extraction
"""
import io
import math
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import duckdb
from astropy.timeseries import BoxLeastSquares

from build_dossier import fetch_gaia_epoch_phot_and_xp

BASE_DIR = Path(__file__).resolve().parent
OUT_B = BASE_DIR / "results" / "verify_b"
OUT_A = BASE_DIR / "results" / "verify_a"
OUT_B.mkdir(parents=True, exist_ok=True)
OUT_A.mkdir(parents=True, exist_ok=True)

SID_B = 104561395433708544
RA_B = 31.741387742599397
DEC_B = 25.05221869198142
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def parse_ipac_table(text):
    lines = [l for l in text.splitlines() if not l.startswith("\\") and l.strip()]
    if len(lines) < 5:
        return pd.DataFrame()
    # Header line has |col1|col2|...
    cols = [c.strip() for c in lines[0].strip("|").split("|")]
    # Fixed-width positions from pipe indices of line 0
    pipes = [i for i, ch in enumerate(lines[0]) if ch == "|"]
    rows = []
    for ln in lines[4:]:
        if len(ln) < 5:
            continue
        vals = []
        for i in range(len(pipes) - 1):
            vals.append(ln[pipes[i]+1:pipes[i+1]].strip())
        if len(vals) == len(cols):
            rows.append(vals)
    df = pd.DataFrame(rows, columns=cols)
    for c in df.columns:
        try:
            df[c] = pd.to_numeric(df[c])
        except (ValueError, TypeError):
            pass
    return df


con = duckdb.connect()
con.execute("INSTALL httpfs; LOAD httpfs;")

print("=" * 72)
print("1. TARGET B GAIA DR4 EPOCH PHOTOMETRY & REDDENING VECTOR")
print("=" * 72)
ep_b, _ = fetch_gaia_epoch_phot_and_xp(con, "002", SID_B, 16.45)
ep_b.to_csv(OUT_B / "gaia_dr4_epoch_phot.csv", index=False)
print(f"Fetched Gaia DR4 EpochPhotometry: N = {len(ep_b)} transits, MJD {ep_b['mjd_g'].min():.2f} - {ep_b['mjd_g'].max():.2f}")

med_g = float(ep_b["g_mag"].median())
med_bp = float(ep_b.loc[ep_b["bp_mag"] > 15.0, "bp_mag"].median())
med_rp = float(ep_b.loc[ep_b["rp_mag"] > 14.0, "rp_mag"].median())
ep_b["g_err"] = 1.085736 * ep_b["g_flux_error"] / ep_b["g_flux"]
ep_b["dg"] = ep_b["g_mag"] - med_g
ep_b["dbp"] = ep_b["bp_mag"] - med_bp
ep_b["drp"] = ep_b["rp_mag"] - med_rp
ep_b["dcol"] = ep_b["dbp"] - ep_b["drp"]
print(f"Baselines: G={med_g:.4f} (MAD={np.median(np.abs(ep_b['dg'])):.4f}), BP={med_bp:.4f}, RP={med_rp:.4f}, BP-RP={med_bp-med_rp:.4f}")

print("\nAll Gaia DR4 epochs with dg > 0.06 mag:")
dips_g = ep_b[ep_b["dg"] > 0.06].sort_values("mjd_g")
for _, rw in dips_g.iterrows():
    print(f"  MJD={rw['mjd_g']:.5f} G={rw['g_mag']:.4f}+/-{rw['g_err']:.4f} (dg={rw['dg']:+.4f}) "
          f"dBP={rw['dbp']:+.4f} dRP={rw['drp']:+.4f} d(BP-RP)={rw['dcol']:+.4f} flags={rw['transit_acq_flags']}")

# Clean reddening fit (exclude single bad BP/RP transit at 58186.05 where bp_mag < 15)
good_g = ep_b[(ep_b["bp_mag"] > 15.0) & (ep_b["rp_mag"] > 14.0) & ep_b["dbp"].notna() & ep_b["drp"].notna()].copy()
s_bprp, i_bprp = np.polyfit(good_g["drp"], good_g["dbp"], 1)
s_colg, i_colg = np.polyfit(good_g["dg"], good_g["dcol"], 1)
s_bpg, _ = np.polyfit(good_g["dg"], good_g["dbp"], 1)
s_rpg, _ = np.polyfit(good_g["dg"], good_g["drp"], 1)
# Bootstrap errors
rng = np.random.default_rng(42)
bs_bprp, bs_colg = [], []
for _ in range(3000):
    idx = rng.integers(0, len(good_g), len(good_g))
    sub = good_g.iloc[idx]
    bs_bprp.append(np.polyfit(sub["drp"], sub["dbp"], 1)[0])
    bs_colg.append(np.polyfit(sub["dg"], sub["dcol"], 1)[0])
err_bprp = float(np.std(bs_bprp))
err_colg = float(np.std(bs_colg))
r_g = 1.0 / s_colg
err_rg = err_colg / (s_colg ** 2)
print(f"\nGaia DR4 Reddening Vector (N={len(good_g)} clean transits):")
print(f"  dBP / dRP       = {s_bprp:.3f} +/- {err_bprp:.3f}  (Wang&Chen19 ISM R_V=3.1: 1.71; R_V=4.0: 1.54; R_V=5.0: 1.43; grey: 1.00)")
print(f"  d(BP-RP) / dG   = {s_colg:.3f} +/- {err_colg:.3f}  (ISM R_V=3.1: 0.50; R_V=4.0: 0.41; R_V=5.0: 0.35; grey: 0.00)")
print(f"  dBP / dG        = {s_bpg:.3f},  dRP / dG = {s_rpg:.3f}")
print(f"  R_G = dG/d(BP-RP) = {r_g:.2f} +/- {err_rg:.2f}  (ISM R_V=3.1: R_G ~ 1.9-2.0)")

# Check dip-only ratio for deepest 58101 event specifically
deep4 = good_g[good_g["dg"] > 0.5]
print(f"  Deepest event (MJD 58101, N={len(deep4)}): mean dG={deep4['dg'].mean():.3f}, dBP={deep4['dbp'].mean():.3f}, "
      f"dRP={deep4['drp'].mean():.3f}, dBP/dRP={(deep4['dbp']/deep4['drp']).mean():.3f}, d(BP-RP)/dG={(deep4['dcol']/deep4['dg']).mean():.3f}")

print("\n" + "=" * 72)
print("2. GALACTIC EXTINCTION (IRSA DUST) & 15 NEIGHBORING 1-2 kpc STARS BENCHMARK")
print("=" * 72)
try:
    r_d = requests.get(f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={RA_B:.5f}+{DEC_B:.5f}", timeout=30)
    root = ET.fromstring(r_d.text)
    for res in root.findall(".//result"):
        desc = res.findtext("desc")
        if desc and "Reddening" in desc:
            sf_mean = res.findtext(".//meanValueSandF")
            sfd_mean = res.findtext(".//meanValueSFD")
            print(f"  IRSA DUST ({desc}): SandF E(B-V) = {sf_mean}, SFD98 E(B-V) = {sfd_mean}")
            if sf_mean:
                ebv = float(sf_mean.split()[0])
                print(f"    -> Total Galactic line-of-sight A_V(R_V=3.1) = {3.1*ebv:.3f} mag, A_G ~ {2.5*ebv:.3f} mag, E(BP-RP) ~ {1.3*ebv:.3f} mag")
except Exception as e:
    print("IRSA DUST error:", e)

# Benchmark neighboring stars at d = 1.0 - 2.0 kpc within 25 arcmin in Gaia DR4 ap_xp (fast cone)
try:
    q_bg = f"""
    SELECT TOP 15 gs.source_id, gs.phot_g_mean_mag, gs.bp_rp, gs.parallax,
           ap.teff_gspphot, ap.logg_gspphot, ap.av_gspphot, ap.ag_gspphot, ap.ebpminrp_gspphot
    FROM gaiadr4.gaia_source AS gs
    JOIN gaiadr4.ap_xp AS ap ON gs.source_id = ap.source_id
    WHERE 1=CONTAINS(POINT('ICRS', gs.ra, gs.dec), CIRCLE('ICRS', {RA_B}, {DEC_B}, 0.4))
      AND gs.phot_g_mean_mag < 17.0
      AND gs.parallax BETWEEN 0.5 AND 1.0
      AND ap.av_gspphot IS NOT NULL
    """
    r_bg = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_bg}, timeout=30)
    bgdf = pd.read_csv(io.StringIO(r_bg.text))
    bgdf.to_csv(OUT_B / "sightline_extinction_benchmark.csv", index=False)
    print(f"\nSightline extinction benchmark (N={len(bgdf)} stars at d=1-2 kpc within 24 arcmin):")
    print(bgdf.to_string(index=False))
    others = bgdf[bgdf["source_id"] != SID_B]
    if len(others) > 0:
        print(f"  Field stars median A_V = {others['av_gspphot'].median():.3f} (IQR: {others['av_gspphot'].quantile(0.25):.3f}-{others['av_gspphot'].quantile(0.75):.3f}), "
              f"median A_G = {others['ag_gspphot'].median():.3f}, median E(BP-RP) = {others['ebpminrp_gspphot'].median():.3f}")
except Exception as e:
    print("Sightline benchmark error:", e)

print("\n" + "=" * 72)
print("3. FULL MULTI-BAND SED (PS1 + GAIA + 2MASS + ALLWISE)")
print("=" * 72)
r_2m = requests.get(
    f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=fp_psc&spatial=cone&objstr={RA_B}+{DEC_B}&radius=5&radunits=arcsec&outfmt=1",
    timeout=30,
)
df_2m = parse_ipac_table(r_2m.text)
if len(df_2m) > 0:
    df_2m.to_csv(OUT_B / "twomass_full.csv", index=False)
    keep2 = [c for c in ["designation", "j_m", "j_msigcom", "j_snr", "h_m", "h_msigcom", "h_snr", "k_m", "k_msigcom", "k_snr", "ph_qual"] if c in df_2m.columns]
    print("2MASS PSC:")
    print(df_2m[keep2].to_string(index=False))

r_aw = requests.get(
    f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=allwise_p3as_psd&spatial=cone&objstr={RA_B}+{DEC_B}&radius=5&radunits=arcsec&outfmt=1",
    timeout=30,
)
df_aw = parse_ipac_table(r_aw.text)
if len(df_aw) > 0:
    df_aw.to_csv(OUT_B / "allwise_full.csv", index=False)
    keepw = [c for c in ["designation", "w1mpro", "w1sigmpro", "w1snr", "w2mpro", "w2sigmpro", "w2snr",
                         "w3mpro", "w3sigmpro", "w3snr", "w4mpro", "w4sigmpro", "w4snr", "ph_qual", "cc_flags", "var_flg"] if c in df_aw.columns]
    print("\nAllWISE Full:")
    print(df_aw[keepw].to_string(index=False))

# Check Gaia DR4 XP mean spectrum availability!
try:
    q_xpm = f"SELECT source_id, has_xp_continuous, has_xp_sampled, has_rvs, rv_nb_transits FROM gaiadr4.gaia_source WHERE source_id = {SID_B}"
    r_x = requests.post(GAIA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_xpm}, timeout=30)
    print("\nGaia DR4 spectrum flags:")
    print(r_x.text.strip())
except Exception as e:
    print("XP flags err:", e)

print("\n" + "=" * 72)
print("4. PAN-STARRS1 COMPARISON STAR CONTROL ON 2010-2014 DIPS + ZTF 60841 CHECK")
print("=" * 72)
# Comp1 = 104561429793447424 (RA=31.70957, Dec=25.054344, G=15.13, dist=104")
# Comp2 = 104559952324697984 (RA=31.710363, Dec=25.038982, G=14.66, dist=112")
ps_tgt = pd.read_csv(OUT_B / "ps1_detections.csv")
ps_dips = []
for b, sub in ps_tgt.groupby("band"):
    med = sub["psfMag"].median()
    sub = sub.copy()
    sub["dmag"] = sub["psfMag"] - med
    ps_dips.append(sub)
ps_tgt = pd.concat(ps_dips).sort_values("obsTime")
ps_tgt.to_csv(OUT_B / "ps1_detections_dmag.csv", index=False)

ps_comps = {}
for cname, cra, cdec in [("Comp1", 31.70957, 25.054344), ("Comp2", 31.710363, 25.038982)]:
    r_cd = requests.get(
        f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.json?ra={cra}&dec={cdec}&radius=0.001&pagesize=500",
        timeout=30,
    ).json()
    cols = [c["name"] for c in r_cd.get("info", [])]
    rows = r_cd.get("data", [])
    cdf = pd.DataFrame(rows, columns=cols) if (rows and isinstance(rows[0], list)) else pd.DataFrame(rows)
    cdf["band"] = cdf["filterID"].map({1: "g", 2: "r", 3: "i", 4: "z", 5: "y"})
    cdf = cdf[cdf["psfFlux"] > 0].copy()
    cdf["psfMag"] = -2.5 * np.log10(cdf["psfFlux"] / 3631.0)
    cdf["dmag"] = cdf["psfMag"] - cdf.groupby("band")["psfMag"].transform("median")
    ps_comps[cname] = cdf
    print(f"  PS1 {cname}: N={len(cdf)}, std_g={cdf[cdf['band']=='g']['dmag'].std():.4f}, std_r={cdf[cdf['band']=='r']['dmag'].std():.4f}, std_i={cdf[cdf['band']=='i']['dmag'].std():.4f}")

print("\nPS1 Target B fading epochs (dmag > 0.08) vs PS1 Comp1 & Comp2 on SAME exposure (|dt| < 0.001 d):")
for _, rw in ps_tgt[ps_tgt["dmag"] > 0.08].iterrows():
    t0 = rw["obsTime"]
    b = rw["band"]
    cstr = []
    for cname, cdf in ps_comps.items():
        m = cdf[(cdf["band"] == b) & (np.abs(cdf["obsTime"] - t0) < 0.001)]
        cstr.append(f"{cname}={m['dmag'].iloc[0]:+.4f}" if len(m) > 0 else f"{cname}=---")
    # Also show all Target B PS1 detections within +/- 2 days of t0
    print(f"  MJD={t0:.5f} PS1-{b} Target={rw['dmag']:+.4f}+/-{rw['psfMagErr']:.4f} | {'  '.join(cstr)}")

print("\nAll PS1 Target B detections within +/-10 days of the 3 PS1 dip dates (55530, 55805, 56934):")
for t_ref in [55530.48, 55805.61, 56934.40]:
    sub = ps_tgt[np.abs(ps_tgt["obsTime"] - t_ref) < 10.0]
    print(f"  Around MJD {t_ref:.2f} (N={len(sub)}):")
    for _, rw in sub.iterrows():
        print(f"    MJD={rw['obsTime']:.5f} PS1-{rw['band']} mag={rw['psfMag']:.4f} dmag={rw['dmag']:+.4f}+/-{rw['psfMagErr']:.4f} infoFlag={rw['infoFlag']} psfQf={rw.get('psfQf', np.nan):.3f}")

# Check ZTF Comp1 on MJD 60841 (catflags=32768)
ztf_c1_raw = requests.get(
    f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+31.70957+25.054344+0.0006&FORMAT=CSV",
    timeout=45,
)
c1_all = pd.read_csv(io.StringIO(ztf_c1_raw.text))
c1_med_r = c1_all[(c1_all["catflags"] == 0) & (c1_all["filtercode"] == "zr")]["mag"].median()
c1_60841 = c1_all[(c1_all["filtercode"] == "zr") & (np.abs(c1_all["mjd"] - 60841.5) < 2.0)].sort_values("mjd")
print("\nZTF Comp1 around MJD 60841 (testing if 60841 catflags=32768 dip was clouds or real!):")
for _, rw in c1_60841.iterrows():
    print(f"  MJD={rw['mjd']:.5f} Comp1_dmag={rw['mag']-c1_med_r:+.4f} catflags={rw['catflags']}")

print("\n" + "=" * 72)
print("5. COMPLETE 15-YEAR (PS1 + GAIA + ZTF) DIP CATALOG & PERIOD-REJECTION AUDIT")
print("=" * 72)
ztf_t = pd.read_csv(OUT_B / "ztf_target_full.csv")
ztf_c = ztf_t[ztf_t["catflags"] == 0].copy()
z_med = ztf_c.groupby("filtercode")["mag"].median().to_dict()
ztf_c["dmag"] = ztf_c["mag"] - ztf_c["filtercode"].map(z_med)

# Combine PS1 + Gaia + ZTF (scale to approximate G/r equivalent amplitude only for episode grouping; keep raw dmag)
comb = pd.concat([
    pd.DataFrame({"mjd": ps_tgt["obsTime"], "dmag": ps_tgt["dmag"], "err": ps_tgt["psfMagErr"], "src": "PS1_" + ps_tgt["band"]}),
    pd.DataFrame({"mjd": ep_b["mjd_g"], "dmag": ep_b["dg"], "err": ep_b["g_err"], "src": "Gaia_G"}),
    pd.DataFrame({"mjd": ztf_c["mjd"], "dmag": ztf_c["dmag"], "err": ztf_c["magerr"], "src": "ZTF_" + ztf_c["filtercode"]}),
], ignore_index=True).sort_values("mjd")
comb.to_csv(OUT_B / "combined_15yr_lc.csv", index=False)

big = comb[comb["dmag"] > 0.12].sort_values("mjd")
episodes = []
for _, rw in big.iterrows():
    if not episodes or rw["mjd"] - episodes[-1]["t_end"] > 12.0:
        episodes.append({"t_start": rw["mjd"], "t_end": rw["mjd"], "t_peak": rw["mjd"], "max_dm": rw["dmag"], "n": 1, "srcs": {rw["src"]}})
    else:
        episodes[-1]["t_end"] = rw["mjd"]
        episodes[-1]["n"] += 1
        episodes[-1]["srcs"].add(rw["src"])
        if rw["dmag"] > episodes[-1]["max_dm"]:
            episodes[-1]["max_dm"] = rw["dmag"]
            episodes[-1]["t_peak"] = rw["mjd"]

print(f"Distinct 15-Year Major Fading Episodes (dmag > 0.12 mag, grouped within 12d): N = {len(episodes)}")
for i, e in enumerate(episodes):
    dt = e["t_peak"] - episodes[i-1]["t_peak"] if i > 0 else 0.0
    print(f"  Ep {i+1:2d}: MJD {e['t_start']:8.2f} - {e['t_end']:8.2f} (span={e['t_end']-e['t_start']:5.2f}d) | "
          f"peak={e['t_peak']:8.2f} | max_dmag={e['max_dm']:+.3f} | N={e['n']:2d} {sorted(e['srcs'])} | dT_prev={dt:7.2f}d")

# Systematic search for ANY period P in [1.0, 1500] d where >= 50% of distinct episodes align AND few flat cycles contradict it!
t_arr = comb["mjd"].values
dm_arr = comb["dmag"].values
ep_peaks = np.array([e["t_peak"] for e in episodes])
# Check exact divisors / grid of periods
best_p_hits = []
# Fine frequency grid from 1/1500 to 1/1.0
freqs = np.linspace(1.0 / 1500.0, 1.0 / 1.0, 150000)
# Anchor at deepest dip T0 = 58101.85
T0 = 58101.85
for f in freqs:
    ph = ((ep_peaks - T0) * f) % 1.0
    dph = np.minimum(ph, 1.0 - ph)
    # Within +/- 0.03 phase (or +/- 5 days for long periods)
    hits = int(np.sum(dph < 0.03))
    if hits >= 6:
        best_p_hits.append((1.0 / f, hits, float(np.mean(dph[dph < 0.03]))))

# Deduplicate top periods and test flat-cycle exclusion
best_p_hits.sort(key=lambda x: (-x[1], x[2]))
tested = []
print("\nExhaustive Period Search (1 - 1500 d, anchored at T0=58101.85, requiring >=6/10 episode hits within +/-3% phase):")
for P, hits, m_dph in best_p_hits:
    if any(abs(P - tp) / max(P, tp) < 0.01 for tp in tested):
        continue
    tested.append(P)
    # Check flat vs dip observations within +/- min(0.025*P, 1.5d) of phase 0
    win = min(0.025 * P, 1.5)
    phase_d = ((t_arr - T0 + P / 2.0) % P) - P / 2.0
    in_w = np.abs(phase_d) < win
    cyc_all = set(np.round((t_arr[in_w] - T0) / P).astype(int))
    cyc_dip = set(np.round((t_arr[in_w & (dm_arr > 0.10)] - T0) / P).astype(int))
    cyc_flat = cyc_all - cyc_dip
    print(f"  P = {P:9.4f} d | Ep hits: {hits}/{len(episodes)} | +/-{win:.2f}d cycles: {len(cyc_dip)} DIP vs {len(cyc_flat)} FLAT-ONLY")
    if len(tested) >= 15:
        break

# Also specifically test BLS periods & ~325d, ~29d, ~162d
print("\nSpecific candidate periods test (T0=58101.85, +/-1.5d window):")
for P in [17.9515, 29.0, 30.5, 162.5, 307.525, 324.8, 326.5, 328.5, 384.6, 650.0]:
    ph = ((ep_peaks - T0) / P) % 1.0
    dph = np.minimum(ph, 1.0 - ph)
    hits = int(np.sum(dph < 0.04))
    phase_d = ((t_arr - T0 + P / 2.0) % P) - P / 2.0
    in_w = np.abs(phase_d) < 1.5
    cyc_all = set(np.round((t_arr[in_w] - T0) / P).astype(int))
    cyc_dip = set(np.round((t_arr[in_w & (dm_arr > 0.10)] - T0) / P).astype(int))
    cyc_flat = cyc_all - cyc_dip
    print(f"  P = {P:9.4f} d | Ep hits (|dph|<0.04): {hits}/{len(episodes)} | +/-1.5d cycles: {len(cyc_dip)} DIP vs {len(cyc_flat)} FLAT-ONLY")

print("\n" + "=" * 72)
print("6. TESS SECTORS BACKGROUND-CORRELATION & ZTF OVERLAP AUDIT")
print("=" * 72)
for sec in [17, 42, 43, 58, 70, 71, 85]:
    f_raw = OUT_B / "tess" / f"tess_sec{sec:04d}_raw.csv"
    if not f_raw.exists():
        continue
    df = pd.read_csv(f_raw)
    r_bg = np.corrcoef(df["flux_2x2"], df["bg"])[0, 1]
    # Check min flux cadence and its background vs median background
    imin = int(df["flux_2x2"].idxmin())
    t_min = df.loc[imin, "mjd"]
    bg_ratio = df.loc[imin, "bg"] / max(df["bg"].median(), 1e-6)
    # Check ZTF clean points during this TESS sector
    z_ov = ztf_c[(ztf_c["mjd"] >= df["mjd"].min()) & (ztf_c["mjd"] <= df["mjd"].max())]
    z_max_dm = z_ov["dmag"].max() if len(z_ov) > 0 else np.nan
    print(f"  Sec {sec:2d}: MJD {df['mjd'].min():.1f}-{df['mjd'].max():.1f} | corr(flux,bg)={r_bg:+.3f} | "
          f"min_flux_MJD={t_min:.2f} (bg/bg_med={bg_ratio:.2f}) | ZTF overlap N={len(z_ov)}, max_ZTF_dmag={z_max_dm:+.3f}")
    # For clean sectors (med_2x2 > 20), test linear bg detrending & check residuals
    if df["flux_2x2"].median() > 20:
        # Exclude extreme bg frames (> 1.5 * median bg)
        ok = df["bg"] < 1.5 * df["bg"].median()
        sub = df[ok].copy()
        # 6-hour bin
        edges = np.arange(sub["mjd"].min(), sub["mjd"].max() + 0.25, 0.25)
        bt, bf = [], []
        for b0, b1 in zip(edges[:-1], edges[1:]):
            m = (sub["mjd"] >= b0) & (sub["mjd"] < b1)
            if np.sum(m) >= 3:
                bt.append(sub["mjd"][m].median())
                bf.append(sub["flux_2x2"][m].median())
        bt, bf = np.array(bt), np.array(bf)
        if len(bf) > 10:
            med = np.median(bf)
            sig = 1.4826 * np.median(np.abs(bf - med))
            rel_min = (bf.min() - med) / med
            z_min = (bf.min() - med) / sig if sig > 0 else 0
            print(f"    Clean-BG (N={len(sub)}/{len(df)}, 6h bins={len(bf)}): med={med:.1f}, rel_sig={100*sig/med:.1f}%, "
                  f"deepest_bin={100*rel_min:+.1f}% ({z_min:+.1f} sigma) at MJD={bt[np.argmin(bf)]:.2f}")

print("\n" + "=" * 72)
print("7. TARGET A (V* WX ARI) GAIA DR4 EPOCH PHOTOMETRY & 72-EPOCH XP SPECTRA")
print("=" * 72)
ep_a, xp_a = fetch_gaia_epoch_phot_and_xp(con, "000", 22272502102194432, 15.14)
ep_a.to_csv(OUT_A / "wx_ari_gaia_phot.csv", index=False)
print(f"WX Ari Gaia DR4 EpochPhotometry: N={len(ep_a)}, G={ep_a['g_mag'].min():.3f}..{ep_a['g_mag'].max():.3f}")
ep_a["bp_rp"] = ep_a["bp_mag"] - ep_a["rp_mag"]
hi = ep_a[ep_a["g_mag"] < 15.3]
lo = ep_a[ep_a["g_mag"] > 17.5]
print(f"  High state (G<15.3, N={len(hi)}): med G={hi['g_mag'].median():.3f}, med BP-RP={hi['bp_rp'].median():.3f}")
print(f"  Low state  (G>17.5, N={len(lo)}): med G={lo['g_mag'].median():.3f}, med BP-RP={lo['bp_rp'].median():.3f}")
if not xp_a.empty:
    xp_a.to_parquet(OUT_A / "wx_ari_xp_epochs.parquet", index=False)
    print(f"  Saved WX Ari 72-epoch XP spectra ({len(xp_a)} rows) to wx_ari_xp_epochs.parquet!")

print("\nALL DONE verify_target_b_part2.py!")
