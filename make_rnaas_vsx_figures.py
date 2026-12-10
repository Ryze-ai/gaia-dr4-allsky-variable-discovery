#!/usr/bin/env python3
"""
Generate print-ready white-background figures for:
  1. RNAAS Figure 1 (4-panel journal-grade PDF + PNG, white background, colorblind-safe Okabe-Ito palette):
     - (a) 11-yr Gaia DR4 + ZTF optical light curve with 2016-2018 storm, Mar 2022 dip, and ~2.0% differential secular veil
     - (b) Zoomed Oct-Nov 2018 ZTF 3-band & 10-day resolved dip vs. flat control star Comp1 (104" away)
     - (c) Space (Gaia DR4 dBP vs dRP) + Ground (ZTF dg vs dr) dust extinction vector (11.4-sigma ODR non-grey!)
     - (d) Periodicity exclusion test (P=326.86 d 2016-2018 dips vs. 120 flat 2019-2024 ZTF field=604 epochs) + 10-band SED inset
  2. AAVSO VSX submission supporting JD light curve (vsx_lightcurve_jd.png):
     - Standard JD (2456850 - 2461000) multi-band light curve formatted specifically for VSX moderators.
"""
import math
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

BASE_DIR = Path(__file__).resolve().parent
OUT_B = BASE_DIR / "results" / "verify_b"
PKG_DIR = BASE_DIR / "rnaas_package"
PKG_DIR.mkdir(parents=True, exist_ok=True)
_export_dir = os.environ.get("EXPORT_FIG_DIR", "").strip()
EXPORT_FIG_DIR = Path(_export_dir) if _export_dir else None

# Load verified datasets
ep_b = pd.read_csv(OUT_B / "gaia_dr4_epoch_phot.csv").sort_values("mjd_g")
ztf_t = pd.read_csv(OUT_B / "ztf_target_full.csv")
ztf_c = ztf_t[(ztf_t["catflags"] == 0) & (ztf_t["field"] == 604)].copy().sort_values("mjd")
comp1 = pd.read_csv(OUT_B / "ztf_comp_1_104561429793447424.csv")
comp1 = comp1[comp1["field"] == 604].copy().sort_values("mjd")
sed_df = pd.read_csv(OUT_B / "sed_10band.csv")

g0 = float(ep_b[ep_b["mjd_g"] < 57300]["g_mag"].median())
med_g = float(ep_b["g_mag"].median())
med_bp = float(ep_b[ep_b["bp_mag"] > 15]["bp_mag"].median())
med_rp = float(ep_b[ep_b["rp_mag"] > 14]["rp_mag"].median())

ep_b["g_err"] = 1.085736 * ep_b["g_flux_error"] / ep_b["g_flux"]
ep_b["dg_pre"] = ep_b["g_mag"] - g0
ep_b["dbp_med"] = ep_b["bp_mag"] - med_bp
ep_b["drp_med"] = ep_b["rp_mag"] - med_rp

ztf_c["year"] = (2000.0 + (ztf_c["mjd"] - 51544.5) / 365.25).astype(int)
z_base = {}
for fc in ["zg", "zr", "zi"]:
    sub = ztf_c[(ztf_c["filtercode"] == fc) & (ztf_c["year"].isin([2023, 2024]))]
    if len(sub) < 10:
        sub = ztf_c[ztf_c["filtercode"] == fc]
    z_base[fc] = float(sub["mag"].median())
ztf_c["dmag"] = ztf_c["mag"] - ztf_c["filtercode"].map(z_base)

c1_base = comp1.groupby("filtercode")["mag"].median().to_dict()
comp1["dmag"] = comp1["mag"] - comp1["filtercode"].map(c1_base)

# Differential ZTF-zr (single-OID field=604) yearly baseline
t_r = ztf_c[ztf_c["filtercode"] == "zr"].sort_values("mjd")
c_r = comp1[comp1["filtercode"] == "zr"].sort_values("mjd")
m_r = pd.merge_asof(t_r[["mjd", "mag"]], c_r[["mjd", "mag"]], on="mjd", tolerance=0.0005, suffixes=("_t", "_c")).dropna()
m_r["diff"] = m_r["mag_t"] - m_r["mag_c"]
m_r["year"] = (2000.0 + (m_r["mjd"] - 51544.5) / 365.25).astype(int)
m_r["ddiff"] = m_r["diff"] - m_r[m_r["year"].isin([2023, 2024])]["diff"].median()
yr_mjd, yr_med, yr_err = [], [], []
for yr, grp in m_r[m_r["ddiff"].abs() < 0.07].groupby("year"):
    yr_mjd.append(grp["mjd"].median())
    md = grp["ddiff"].median()
    yr_med.append(md)
    yr_err.append(1.4826 * np.median(np.abs(grp["ddiff"] - md)) / np.sqrt(len(grp)))

# ============================================================================
# 1. PRINT-READY RNAAS FIGURE 1 (WHITE BACKGROUND, 2x2)
# ============================================================================
plt.rcdefaults()
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.linewidth": 0.9,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
})

fig = plt.figure(figsize=(13.5, 9.2), dpi=220)
fig.patch.set_facecolor("white")
gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.29, wspace=0.24, left=0.07, right=0.97, top=0.93, bottom=0.07)

fig.suptitle(
    "Gaia DR4 104561395433708544 (ZTF18acakklx): High-Latitude (z = −786 pc) Dust Dipper & Secular Veil",
    fontsize=12.5, fontweight="bold", y=0.975
)

# --- Panel (a): 11-yr Optical Timeline + Secular Veil ---
ax1 = fig.add_subplot(gs[0, 0])
ax1.axvspan(57410, 58445, color="#fee2e2", alpha=0.85, zorder=0, label="2016–2018 Active Storm")
for idx_t, (t0, t1) in enumerate([(58764, 58789), (59447, 59472), (59474, 59498), (59882, 59910), (60610, 60636)]):
    ax1.axvspan(t0, t1, color="#e0f2fe", alpha=0.9, zorder=0, label="TESS 5 clean sectors (flat)" if idx_t == 0 else None)

ax1.scatter(ep_b["mjd_g"], ep_b["dg_pre"], s=24, color="#d97706", edgecolor="black", lw=0.4, zorder=5, label="Gaia DR4 G (N=78)")
for fc, col, lbl in [("zg", "#0284c7", "ZTF zg (451, f604)"), ("zr", "#ea580c", "ZTF zr (815, f604)"), ("zi", "#7c3aed", "ZTF zi (135, f604)")]:
    sub = ztf_c[ztf_c["filtercode"] == fc]
    ax1.scatter(sub["mjd"], sub["dmag"], s=8, color=col, alpha=0.45, zorder=3, label=lbl)

ax1.errorbar(yr_mjd, yr_med, yerr=yr_err, fmt="k-s", ms=4.2, lw=1.5, zorder=7, label="Diff. ZTF-r baseline (veil)")
ax1.axhline(0.0, color="#64748b", ls="--", lw=0.8)
ax1.annotate("Dec 2017 Peak\nΔG = +0.69 mag", xy=(58101.8, 0.688), xytext=(57000, 0.48),
             fontsize=8.0, color="#92400e", fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="#92400e", lw=1.0))
ax1.annotate("Mar 2022\nΔg = +0.21", xy=(59640.2, 0.21), xytext=(59680, 0.37),
             fontsize=8.0, color="#0369a1",
             arrowprops=dict(arrowstyle="->", color="#0369a1", lw=1.0))
ax1.invert_yaxis()
ax1.set_ylim(0.76, -0.09)
ax1.set_xlim(56830, 61020)
ax1.set_xlabel("MJD (2014–2025)")
ax1.set_ylabel("Δmag from Clean Baseline (fainter ↓)")
ax1.set_title("(a) 11-Yr Multi-Survey Optical Light Curve & Secular Veil", fontsize=10.5, fontweight="bold")
ax1.legend(loc="lower right", fontsize=7.0, ncol=2, framealpha=0.92)
ax1.grid(alpha=0.22)

# --- Panel (b): Zoomed Oct-Nov 2018 Resolved Dip + Flat Comparison Star ---
ax2 = fig.add_subplot(gs[0, 1])
z_zm = ztf_c[(ztf_c["mjd"] >= 58390) & (ztf_c["mjd"] <= 58438)]
c_zm = comp1[(comp1["mjd"] >= 58390) & (comp1["mjd"] <= 58438)]
for fc, col, mk in [("zg", "#0284c7", "o"), ("zr", "#ea580c", "s"), ("zi", "#7c3aed", "^")]:
    sub = z_zm[z_zm["filtercode"] == fc]
    ax2.errorbar(sub["mjd"], sub["dmag"], yerr=sub["magerr"], fmt=mk+"-", ms=4.5, lw=1.0, color=col, label=f"Target ZTF {fc}")
ax2.scatter(c_zm["mjd"], c_zm["dmag"] - 0.12, s=18, marker="x", color="#15803d", lw=1.1, label="Control Star Comp1 (104″ away, −0.12)")
ax2.axhline(0.0, color="#64748b", ls=":", lw=0.8)
ax2.axhline(-0.12, color="#15803d", ls=":", lw=0.7, alpha=0.6)
ax2.annotate("Oct 6: 3-band dip\nΔg=+0.32, Δr=+0.20, Δi=+0.21", xy=(58397.4, 0.324), xytext=(58399.8, 0.365),
             fontsize=7.3, color="#0369a1", va="bottom",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85),
             arrowprops=dict(arrowstyle="->", color="#0369a1", lw=0.9))
ax2.annotate("10-day resolved dip\n(Oct 31 – Nov 10;\nΔg=+0.16, Δi=+0.14)", xy=(58428.22, 0.157), xytext=(58416.8, 0.228),
             fontsize=7.3, color="#9a3412", ha="right", va="top",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.85),
             arrowprops=dict(arrowstyle="->", color="#9a3412", lw=0.9))
ax2.invert_yaxis()
ax2.set_ylim(0.38, -0.20)
ax2.set_xlim(58390, 58438)
ax2.set_xlabel("MJD (2018 Oct – Nov)")
ax2.set_ylabel("Δmag (fainter ↓)")
ax2.set_title("(b) ZTF (field=604) 3-Band & 10-Day Dip vs. Flat Control Star", fontsize=10.2, fontweight="bold")
ax2.legend(loc="lower right", fontsize=7.2, framealpha=0.95)
ax2.grid(alpha=0.22)

# --- Panel (c): Dust Extinction Vector (Error-Weighted ODR) ---
ax3 = fig.add_subplot(gs[1, 0])
good_g = ep_b[(ep_b["bp_mag"] > 15.0) & (ep_b["rp_mag"] > 14.0) & ep_b["dbp_med"].notna() & ep_b["drp_med"].notna()]
ax3.scatter(good_g["drp_med"], good_g["dbp_med"], s=28, color="#0284c7", edgecolor="black", lw=0.4, zorder=5,
            label="Gaia DR4 ΔBP vs ΔRP (N=69)")

zg_df = ztf_c[ztf_c["filtercode"] == "zg"].sort_values("mjd")
zr_df = ztf_c[ztf_c["filtercode"] == "zr"].sort_values("mjd")
pgr = []
for _, rw in zg_df.iterrows():
    dt = np.abs(zr_df["mjd"].values - rw["mjd"])
    j = int(np.argmin(dt))
    if dt[j] < 0.25:
        pgr.append((zr_df["dmag"].iloc[j], rw["dmag"]))
pgr = np.array(pgr)
pgr_dip = pgr[(pgr[:, 0] > 0.06) & (pgr[:, 1] > 0.06)]
ax3.scatter(pgr[:, 0], pgr[:, 1], s=7, color="#ea580c", alpha=0.20, zorder=2,
            label=f"ZTF f604 all pairs Δg vs Δr (N={len(pgr)})")
ax3.scatter(pgr_dip[:, 0], pgr_dip[:, 1], s=44, marker="D", color="#ea580c", edgecolor="black", lw=0.5, zorder=6,
            label=f"ZTF simultaneous dips (N={len(pgr_dip)})")

xx = np.linspace(-0.04, 0.58, 100)
ax3.plot(xx, 1.00 * xx, "--", color="#64748b", lw=1.3, label="Grey Eclipse (slope = 1.00)")
ax3.plot(xx, 1.71 * xx, ":", color="#be185d", lw=1.4, label="ISM R_V=3.1 ΔBP/ΔRP (1.71)")
ax3.plot(xx, 1.622 * xx, "-", color="#0284c7", lw=2.0, label="Gaia ODR (N=69): 1.622 ± 0.054 (11.4σ ≠ grey)")
ax3.plot(xx, 1.346 * xx, "-.", color="#ea580c", lw=1.5, label="ZTF ODR (N=393): 1.35 ± 0.08 (ISM 1.44)")
ax3.text(0.03, 0.94, "Error-Weighted ODR: R_G = 1.97 ± 0.15\n→ Sub-μm Silicate/Carbon Dust\n(Rules Out Achromatic Binary Eclipse)",
         transform=ax3.transAxes, va="top", fontsize=7.9,
         bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#0284c7", lw=0.9))
ax3.set_xlim(-0.05, 0.59)
ax3.set_ylim(-0.07, 0.95)
ax3.set_xlabel("Redder-Band Fading: ΔRP (Gaia) or Δr (ZTF) [mag]")
ax3.set_ylabel("Bluer-Band Fading: ΔBP (Gaia) or Δg (ZTF) [mag]")
ax3.set_title("(c) Space & Ground Dust Reddening Vector (ODR)", fontsize=10.5, fontweight="bold")
ax3.legend(loc="lower right", fontsize=6.7, framealpha=0.92)
ax3.grid(alpha=0.22)

# --- Panel (d): Periodicity Exclusion Audit + 10-Band SED Inset ---
ax4 = fig.add_subplot(gs[1, 1])
P_fit, T0_fit = 326.86, 58100.11
cycles = [-2, -1, 0, 1, 2, 3, 4, 5, 7]
max_dips, n_obs_list, colors_bar, labels_c = [], [], [], []
for k in cycles:
    tk = T0_fit + k * P_fit
    yr_approx = 2000.0 + (tk - 51544.5) / 365.25
    g_w = ep_b[np.abs(ep_b["mjd_g"] - tk) <= 12.0]
    z_w = ztf_c[np.abs(ztf_c["mjd"] - tk) <= 12.0]
    vals = []
    if len(g_w):
        vals.extend(g_w["dg_pre"].tolist())
    if len(z_w):
        vals.extend(z_w["dmag"].tolist())
    mx = max(vals) if vals else 0.0
    max_dips.append(mx)
    n_obs_list.append(len(vals))
    colors_bar.append("#e11d48" if mx > 0.10 else "#cbd5e1")
    labels_c.append(f"k={k:+d}\n({yr_approx:.1f})")

n_flat_tot = sum(n_obs_list[4:])
x_pos = np.arange(len(cycles))
bars = ax4.bar(x_pos, max_dips, width=0.60, color=colors_bar, edgecolor="#1e293b", lw=0.7)
for b, mx, nobs in zip(bars, max_dips, n_obs_list):
    y_txt = mx + 0.018 if mx < 0.05 or mx > 0.12 else mx + 0.048
    ax4.text(b.get_x() + b.get_width() / 2, y_txt, f"N={nobs}", ha="center", va="bottom", fontsize=7.4, color="#334155")
ax4.axhline(0.10, color="#d97706", ls="--", lw=1.1, label="Dip threshold (+0.10 mag)")
ax4.axvline(3.5, color="#0284c7", ls=":", lw=1.3)
ax4.text(0.55, 0.56, "2016–2018:\n4 Aligned Dips\n(P = 326.9 d)", ha="center", fontsize=7.8, color="#9f1239",
         bbox=dict(boxstyle="round,pad=0.28", facecolor="#fff1f2", edgecolor="#e11d48", lw=0.8))
ax4.text(6.15, 0.19, f"2019–2024: 5 Cycles ALL FLAT\n(N = {n_flat_tot} ZTF f604 → No Rigid EB)", ha="center", fontsize=7.3, color="#0369a1",
         bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0f9ff", edgecolor="#0284c7", lw=0.8))
ax4.set_xticks(x_pos)
ax4.set_xticklabels(labels_c, fontsize=7.6)
ax4.set_ylim(0, 0.85)
ax4.set_ylabel("Max Δmag within ±12 d of Ephemeris")
ax4.set_title("(d) Periodicity Audit & 10-Band SED (Inset)", fontsize=10.5, fontweight="bold")
ax4.grid(axis="y", alpha=0.22)

# Clean SED Inset in upper-right empty space of Panel (d)
ax_ins = ax4.inset_axes([0.52, 0.44, 0.45, 0.50])
ax_ins.set_facecolor("#ffffff")
c_cgs, h_cgs, k_cgs = 2.99792458e10, 6.62607015e-27, 1.380649e-16
R_sun_cm, d_cm = 6.957e10, 1379.6 * 3.08567758e18
lam_grid = np.logspace(np.log10(0.42), np.log10(13.5), 180)
a_ratio = np.interp(
    lam_grid,
    [0.40, 0.4866, 0.6215, 0.7545, 0.8679, 0.9633, 1.235, 1.662, 2.159, 3.353, 4.603, 12.0],
    [1.45, 1.155, 0.843, 0.628, 0.487, 0.399, 0.243, 0.131, 0.078, 0.039, 0.026, 0.015],
)
nu_g = c_cgs / (lam_grid * 1e-4)
b_nu = (2.0 * h_cgs * (nu_g ** 3) / (c_cgs ** 2)) / np.expm1(h_cgs * nu_g / (k_cgs * 4424.0))
f_bb = nu_g * math.pi * b_nu * ((1.332 * R_sun_cm / d_cm) ** 2) * (10.0 ** (-0.4 * 0.366 * a_ratio))
ax_ins.plot(lam_grid, f_bb, "-", color="#0284c7", lw=1.3, label="4424 K BB (A_V=0.37)")
ax_ins.scatter(sed_df["lam_um"], sed_df["nu_fnu"], s=18, color="#1e293b", zorder=5, label="PS1+2MASS+WISE")
ax_ins.scatter([11.56], [1.72e-13], s=26, marker="v", color="#dc2626", zorder=6, label="W3 lim (<1.7% L_bol)")
ax_ins.set_xscale("log")
ax_ins.set_yscale("log")
ax_ins.set_xlim(0.40, 15.0)
ax_ins.set_ylim(5e-14, 1.5e-11)
ax_ins.tick_params(labelsize=6.3)
ax_ins.set_xlabel("λ [μm]", fontsize=6.8, labelpad=1)
ax_ins.set_ylabel(r"$\lambda F_\lambda$", fontsize=6.8, labelpad=1)
ax_ins.set_title("SED: Pure K-Star (W1−W2=−0.08)", fontsize=7.1, pad=2)
ax_ins.legend(loc="lower left", fontsize=5.6, framealpha=0.88)
ax_ins.grid(alpha=0.2)

fig.savefig(PKG_DIR / "rnaas_fig1_target_b.pdf", facecolor="white")
fig.savefig(PKG_DIR / "rnaas_fig1_target_b.png", dpi=220, facecolor="white")
if EXPORT_FIG_DIR and EXPORT_FIG_DIR.exists():
    fig.savefig(EXPORT_FIG_DIR / "rnaas_fig1_target_b.png", dpi=220, facecolor="white")
plt.close(fig)
print("Saved RNAAS Figure 1 (PDF + PNG)!")

# ============================================================================
# 2. AAVSO VSX SUPPORTING JD LIGHT CURVE (vsx_lightcurve_jd.png)
# ============================================================================
fig_v, (vx1, vx2, vx3) = plt.subplots(
    3, 1, figsize=(11.8, 9.8), dpi=180,
    gridspec_kw={"height_ratios": [1.15, 1.0, 0.95], "hspace": 0.36}
)
fig_v.patch.set_facecolor("white")
fig_v.suptitle(
    "AAVSO VSX Supporting Light Curve | Gaia DR3/DR4 104561395433708544 (UCAC4 576-004438, ZTF18acakklx)\n"
    "J2000.0: 02h 06m 57.92s  +25d 03m 07.9s  |  Type: DIP  |  Range: 16.41 – 17.09 G (Gaia DR4)",
    fontsize=10.6, fontweight="bold", y=0.98
)

# Panel 1: Full 2014-2025 JD light curve (full JD numbers on x-axis per VSX preference)
vx1.errorbar(ep_b["mjd_g"] + 2400000.5, ep_b["g_mag"], yerr=ep_b["g_err"], fmt="o", ms=4.2, color="#d97706",
             ecolor="#b45309", zorder=5, label="Gaia DR4 G (16.41–17.09, N=78)")
for fc, col, off, lbl in [("zg", "#0284c7", -0.95, "ZTF g − 0.95 (17.39–17.72, catflags=0, f604)"),
                          ("zr", "#ea580c", +0.15, "ZTF r + 0.15 (16.27–16.47, catflags=0, f604)"),
                          ("zi", "#7c3aed", +0.55, "ZTF i + 0.55 (15.89–16.09, catflags=0, f604)")]:
    sub = ztf_c[ztf_c["filtercode"] == fc]
    vx1.scatter(sub["mjd"] + 2400000.5, sub["mag"] + off, s=7, color=col, alpha=0.5, zorder=3, label=lbl)
vx1.invert_yaxis()
vx1.set_ylim(17.16, 16.33)
vx1.set_xlim(2456830, 2461020)
vx1.ticklabel_format(style="plain", axis="x", useOffset=False)
vx1.set_xlabel("Julian Date (JD / BJD)")
vx1.set_ylabel("Apparent / Shifted Mag (fainter ↓)")
vx1.set_title("1. Full 11-Yr Combined Light Curve (Gaia DR4 G + ZTF g/r/i; Minima: JD 2458102.354, 2458397.874, 2458428.719, 2459640.659)", fontsize=9.2, fontweight="bold")
vx1.legend(loc="lower right", fontsize=7.6, ncol=2, framealpha=0.94)
vx1.grid(alpha=0.25)

# Panel 2: Zoomed Gaia DR4 BP, G, RP during 2016-2018 active dimming storm
g_st = ep_b[(ep_b["mjd_g"] >= 57350) & (ep_b["mjd_g"] <= 58250)]
g_st_c = g_st[g_st["bp_mag"] > 15]
vx2.plot(g_st["mjd_g"] + 2400000.5, g_st["g_mag"], "o-", ms=4.5, lw=1.0, color="#d97706",
         label="Gaia DR4 G (deepest min 17.093 at BJD 2458102.354; ≥9 d dip)")
vx2.plot(g_st_c["mjd_bp"] + 2400000.5, g_st_c["bp_mag"], "^--", ms=3.8, lw=0.85, color="#0284c7",
         label="Gaia DR4 BP (strong dust reddening: ODR ΔBP/ΔRP = 1.62 ± 0.05, R_G = 1.97 ± 0.15)")
vx2.plot(g_st_c["mjd_rp"] + 2400000.5, g_st_c["rp_mag"], "v--", ms=3.8, lw=0.85, color="#dc2626",
         label="Gaia DR4 RP")
vx2.invert_yaxis()
vx2.set_ylim(18.25, 15.40)
vx2.ticklabel_format(style="plain", axis="x", useOffset=False)
vx2.set_xlabel("Barycentric Julian Date (BJD_TCB)")
vx2.set_ylabel("Gaia Apparent Mag (fainter ↓)")
vx2.set_title("2. Zoomed 2016–2018 Active Dust-Dimming Storm (Gaia DR4 Multi-Band Reddening)", fontsize=9.2, fontweight="bold")
vx2.legend(loc="lower left", fontsize=7.6, framealpha=0.94)
vx2.grid(alpha=0.25)

# Panel 3: Zoomed Oct-Nov 2018 ZTF (catflags=0) dips vs exposure-matched flat control star Comp1
z_zm_v = ztf_c[(ztf_c["mjd"] >= 58390) & (ztf_c["mjd"] <= 58438)]
c_zm_v = comp1[(comp1["mjd"] >= 58390) & (comp1["mjd"] <= 58438)]
for fc, col, mk in [("zg", "#0284c7", "o"), ("zr", "#ea580c", "s"), ("zi", "#7c3aed", "^")]:
    sub = z_zm_v[z_zm_v["filtercode"] == fc]
    vx3.errorbar(sub["mjd"] + 2400000.5, sub["dmag"], yerr=sub["magerr"], fmt=mk+"-", ms=4.3, lw=1.0, color=col,
                 label=f"Target ZTF {fc} (Δmag from 2023–24 base)")
vx3.scatter(c_zm_v["mjd"] + 2400000.5, c_zm_v["dmag"] - 0.12, s=22, marker="x", color="#15803d", lw=1.2,
            label="Control Star Comp1 (Gaia 104561429793447424, 104″ away, shifted −0.12)")
vx3.axhline(0.0, color="#64748b", ls=":", lw=0.8)
vx3.axhline(-0.12, color="#15803d", ls=":", lw=0.7, alpha=0.6)
vx3.invert_yaxis()
vx3.set_ylim(0.38, -0.20)
vx3.set_xlim(2458390.5, 2458438.5)
vx3.ticklabel_format(style="plain", axis="x", useOffset=False)
vx3.set_xlabel("Julian Date (JD_UTC, Oct – Nov 2018)")
vx3.set_ylabel("Δmag (fainter ↓)")
vx3.set_title("3. Ground Verification: ZTF 3-Band Dip (JD 2458397.87) & 10-Day Resolved Dip vs. Flat Control Star", fontsize=9.2, fontweight="bold")
vx3.legend(loc="lower right", fontsize=7.3, ncol=2, framealpha=0.95)
vx3.grid(alpha=0.25)

fig_v.subplots_adjust(left=0.075, right=0.975, top=0.905, bottom=0.055)
fig_v.savefig(PKG_DIR / "vsx_lightcurve_jd.png", dpi=180, facecolor="white")
if EXPORT_FIG_DIR and EXPORT_FIG_DIR.exists():
    fig_v.savefig(EXPORT_FIG_DIR / "vsx_lightcurve_jd.png", dpi=180, facecolor="white")
plt.close(fig_v)
print("Saved upgraded 3-panel VSX JD light curve PNG!")
