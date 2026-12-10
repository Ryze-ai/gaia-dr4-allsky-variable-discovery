"""
AstroForensic All-Sky Gaia DR4 Pipeline — Stage 4:
Publication-Grade All-Sky Overview Figure & Top Brand-New Gold Discovery Dossier Gallery.
"""

import json
import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent / "results" / "allsky_dr4"
LC_DIR = BASE_DIR / "lightcurves"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)
_export_dir = os.environ.get("EXPORT_FIG_DIR", "").strip()
EXPORT_FIG_DIR = Path(_export_dir) if _export_dir else None


def make_allsky_overview():
    s1 = json.loads((BASE_DIR / "stage1_funnel_summary.json").read_text())
    s2 = json.loads((BASE_DIR / "stage2_crossmatch_summary.json").read_text())
    s3 = json.loads((BASE_DIR / "stage3_forensic_summary.json").read_text())

    cat = pd.read_csv(BASE_DIR / "allsky_crossmatched_catalog.csv", dtype={"region": str})
    ver = pd.read_csv(BASE_DIR / "allsky_stage3_forensic_verified.csv", dtype={"region": str})
    gold = ver[ver["forensic_tier"] == "GOLD_DISCOVERY"].copy()
    silver = ver[ver["forensic_tier"] == "SILVER_CANDIDATE"].copy()
    uncat = cat[cat["is_uncataloged_vsx_simbad"] == True].copy()

    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })

    fig = plt.figure(figsize=(16.5, 10.8), dpi=200)
    gs = fig.add_gridspec(2, 2, hspace=0.34, wspace=0.42)

    # Panel (a): Galactic Aitoff Sky Map
    ax1 = fig.add_subplot(gs[0, 0], projection="aitoff")
    ax1.grid(True, color="#cbd5e1", lw=0.6, alpha=0.8)

    # Shade Galactic plane |b| < 20 deg
    lon_grid = np.linspace(-np.pi, np.pi, 300)
    ax1.fill_between(
        lon_grid, np.deg2rad(-20), np.deg2rad(20),
        color="#f1f5f9", alpha=0.85, zorder=0, label=r"Galactic plane ($|b| < 20^\circ$)"
    )

    def to_aitoff(l_deg, b_deg):
        l_wrap = ((np.asarray(l_deg, dtype=float) + 180.0) % 360.0) - 180.0
        return -np.deg2rad(l_wrap), np.deg2rad(np.asarray(b_deg, dtype=float))

    # Plot all clean unclassified uncataloged
    lx, bx = to_aitoff(uncat["l"], uncat["b"])
    ax1.scatter(lx, bx, s=6, color="#94a3b8", alpha=0.45, lw=0, zorder=2, label=f"Uncataloged Stage-2 ({len(uncat):,})")

    if len(silver):
        lx, bx = to_aitoff(silver["l"], silver["b"])
        ax1.scatter(lx, bx, s=22, color="#f59e0b", edgecolors="#78350f", lw=0.4, alpha=0.85, zorder=3, label=f"Silver Verified ({len(silver)})")

    if len(gold):
        lx, bx = to_aitoff(gold["l"], gold["b"])
        ax1.scatter(lx, bx, s=55, marker="*", color="#dc2626", edgecolors="#450a0a", lw=0.45, zorder=4, label=f"Gold Uncataloged ({len(gold)})")

    # Highlight Target B if present
    tb = gold[gold["source_id"] == 104561395433708544]
    if len(tb):
        lx, bx = to_aitoff(tb["l"], tb["b"])
        ax1.scatter(lx, bx, s=130, facecolors="none", edgecolors="#2563eb", lw=1.6, zorder=5, label="Target B (VSX target)")

    ax1.set_title("(a) All-Sky 1,788-Region Gaia DR4 Discoveries (Galactic Aitoff)", pad=12)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=8, frameon=True)

    # Panel (b): Forensic Discovery Funnel (log-scale horizontal bars)
    ax2 = fig.add_subplot(gs[0, 1])
    stages = [
        ("Gaia DR4 VariSummary\n(1,788 Regions)", s1["n_vs_total_allsky"], "#1e293b"),
        ("VariClassifierResult\n(GVD Variable Pool)", s1["n_vcr_allsky"], "#334155"),
        ("Coherent Bright\n(N≥35, ΔG≥0.45)", s1["n_coherent_bright_all"], "#475569"),
        ("Non-SOS Clean\nUnclassified (S1)", s1["final_clean_unclassified"], "#2563eb"),
        ("Uncataloged in VSX\n& SIMBAD (S2)", s2["n_uncataloged_total"], "#0891b2"),
        ("Stage-3 Forensic\nCohort Vetted", s3["n_cohort_vetted"], "#d97706"),
        ("Galactic Gold + Silver\nNew Discoveries", s3.get("gold_total_galactic", 0) + s3.get("silver_total_galactic", 0), "#dc2626"),
    ]
    labels = [x[0] for x in stages][::-1]
    vals = [max(1, int(x[1])) for x in stages][::-1]
    cols = [x[2] for x in stages][::-1]
    y_pos = np.arange(len(labels))
    bars = ax2.barh(y_pos, vals, color=cols, height=0.62, edgecolor="none", alpha=0.92)
    ax2.set_xscale("log")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.5)
    ax2.set_xlabel("Number of Sources (log scale)")
    ax2.set_title("(b) End-to-End 1,788-Region Discovery Funnel")
    ax2.grid(axis="x", color="#e2e8f0", lw=0.7)
    ax2.set_xlim(1, max(vals) * 18)
    for bar, v in zip(bars, vals):
        ax2.text(v * 1.25, bar.get_y() + bar.get_height() / 2, f"{v:,}", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#0f172a")

    # Panel (c): CMD (M_G vs BP-RP) of Verified Gold & Silver Discoveries
    ax3 = fig.add_subplot(gs[1, 0])
    gs_all = ver[ver["forensic_tier"].isin(["GOLD_DISCOVERY", "SILVER_CANDIDATE"]) & ver["M_G"].notna() & ver["bp_rp"].notna()].copy()
    track_styles = {
        "HIGH_LAT_DIPPER": ("#dc2626", "*", 75, "High-Lat Dipper (|b|≥20°)"),
        "LOW_LAT_DIPPER": ("#ea580c", "D", 32, "Low-Lat Dipper (|b|<20°)"),
        "OUTBURSTER_ERUPTIVE": ("#2563eb", "^", 40, "Outburster / Eruptive"),
        "DEEP_STATE_SWITCH": ("#7c3aed", "s", 38, "Deep State Switch"),
        "COLOR_ASYM_MUTATOR": ("#059669", "P", 42, "Color-Asym Mutator"),
        "SMOOTH_SECULAR_OTHER": ("#64748b", "o", 26, "Smooth Secular / Other"),
    }
    for trk, (col, mk, sz, lbl) in track_styles.items():
        sub = gs_all[gs_all["discovery_track"] == trk]
        if len(sub):
            ax3.scatter(sub["bp_rp"], sub["M_G"], s=sz, marker=mk, color=col, edgecolors="#1e293b", lw=0.4, alpha=0.88, label=f"{lbl} ({len(sub)})")
    ax3.invert_yaxis()
    ax3.set_xlabel(r"Gaia DR4 Color $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)")
    ax3.set_ylabel(r"Absolute Magnitude $M_G$ (mag, $\varpi/\sigma_\varpi \geq 5$)")
    ax3.set_title("(c) Gaia DR4 Color-Magnitude Diagram of Verified Discoveries")
    ax3.grid(True, color="#e2e8f0", lw=0.7)
    ax3.legend(fontsize=7.5, loc="lower left", frameon=True, framealpha=0.92)

    # Panel (d): ODR Dust-Reddening Slope vs AllWISE W1-W2
    ax4 = fig.add_subplot(gs[1, 1])
    odr_sub = ver[
        ver["forensic_tier"].isin(["GOLD_DISCOVERY", "SILVER_CANDIDATE"])
        & ver["odr_bp_rp_slope"].notna()
        & ver["W1_W2"].notna()
        & (ver["odr_bp_rp_slope"] > 0.2)
        & (ver["odr_bp_rp_slope"] < 3.5)
    ].copy()
    ax4.axhline(1.00, color="#64748b", ls="--", lw=1.1, label="Grey Eclipse (1.00)")
    ax4.axhline(1.62, color="#dc2626", ls=":", lw=1.3, label=r"ISM Dust ($R_V=3.1$, $\Delta$BP/$\Delta$RP $\approx 1.62$)")
    ax4.axvline(0.25, color="#0284c7", ls="-.", lw=1.1, label=r"IR-Excess Threshold ($W1-W2 = 0.25$)")
    ax4.axvspan(-0.5, 0.25, ymin=0.25, ymax=0.85, color="#fef2f2", alpha=0.45, zorder=0)
    if len(odr_sub):
        hi = odr_sub[odr_sub["is_high_lat"] == True]
        lo = odr_sub[odr_sub["is_high_lat"] == False]
        if len(lo):
            ax4.errorbar(
                lo["W1_W2"], lo["odr_bp_rp_slope"], yerr=np.minimum(lo["odr_bp_rp_err"], 0.6),
                fmt="o", ms=5, color="#f59e0b", ecolor="#fcd34d", elinewidth=0.9, alpha=0.8,
                label=f"Low-Lat Verified ({len(lo)})", zorder=2
            )
        if len(hi):
            ax4.errorbar(
                hi["W1_W2"], hi["odr_bp_rp_slope"], yerr=np.minimum(hi["odr_bp_rp_err"], 0.6),
                fmt="*", ms=9, color="#dc2626", ecolor="#fca5a5", elinewidth=1.0, alpha=0.95,
                label=f"High-Lat Verified ({len(hi)})", zorder=3
            )
    ax4.set_xlim(-0.4, min(2.2, max(1.0, float(odr_sub["W1_W2"].max()) + 0.15)) if len(odr_sub) else 1.5)
    ax4.set_ylim(0.3, 3.2)
    ax4.set_xlabel(r"AllWISE Mid-IR Color $W1 - W2$ (mag)")
    ax4.set_ylabel(r"Gaia DR4 ODR Reddening Slope $\Delta \mathrm{BP} / \Delta \mathrm{RP}$")
    ax4.set_title("(d) Dust-Reddening Slope vs. Mid-IR Excess (Boyajian-Like Zone Shaded)")
    ax4.grid(True, color="#e2e8f0", lw=0.7)
    ax4.legend(fontsize=7.5, loc="upper right", frameon=True, framealpha=0.92)

    fig.suptitle(
        f"AstroForensic All-Sky Gaia DR4 Survey (1,788/1,788 Regions | {s1['n_vs_total_allsky']:,} VariSummary Sources)",
        fontsize=13, fontweight="bold", y=0.98,
    )
    out_p = FIG_DIR / "allsky_1788_discovery_overview.png"
    fig.savefig(out_p, bbox_inches="tight", dpi=200)
    plt.close(fig)
    if EXPORT_FIG_DIR and EXPORT_FIG_DIR.exists():
        shutil.copy2(out_p, EXPORT_FIG_DIR / "allsky_1788_discovery_overview.png")
    print("Saved overview figure:", out_p, flush=True)


def make_top_gold_gallery():
    gold = pd.read_csv(BASE_DIR / "allsky_gold_uncataloged_discoveries.csv", dtype={"region": str})
    # Prioritize brand-new discoveries (excluding already-submitted Target B) with strongest multi-survey / high-lat evidence
    new_gold = gold[gold["source_id"] != 104561395433708544].copy()
    if len(new_gold) == 0:
        new_gold = gold.copy()
    new_gold["_score"] = (
        new_gold["is_high_lat"].astype(int) * 4.0
        + new_gold["ztf_confirmed"].astype(int) * 3.0
        + (new_gold["discovery_track"] == "HIGH_LAT_DIPPER").astype(int) * 2.5
        + (~new_gold["has_ir_excess"].fillna(False)).astype(int) * 1.5
        + np.minimum(new_gold["odr_z_nongrey"].fillna(0.0).clip(lower=0.0), 10.0) * 0.3
        + np.minimum(new_gold["range_g"].fillna(0.0), 2.5)
    )
    top = new_gold.sort_values("_score", ascending=False).head(6).reset_index(drop=True)
    n_show = len(top)
    if n_show == 0:
        print("No Gold discoveries to plot.", flush=True)
        return

    fig, axes = plt.subplots(n_show, 2, figsize=(15.5, 3.0 * n_show), dpi=180, gridspec_kw={"width_ratios": [2.2, 1.0]})
    if n_show == 1:
        axes = np.array([axes])

    for i, row in top.iterrows():
        sid = int(row["source_id"])
        ax_lc = axes[i, 0]
        ax_col = axes[i, 1]

        g_p = LC_DIR / f"{sid}_gaia.csv"
        z_p = LC_DIR / f"{sid}_ztf.csv"
        nw_p = LC_DIR / f"{sid}_nw.csv"

        if g_p.exists():
            gdf = pd.read_csv(g_p)
            ax_lc.errorbar(gdf["mjd_g"], gdf["g_mag"], yerr=gdf["g_err"].fillna(0.01), fmt="o-", ms=3.8, lw=0.8, color="#1d4ed8", alpha=0.9, label=f"Gaia DR4 G (N={len(gdf)})")

            # Right panel: BP vs RP ODR scatter
            sim = gdf[gdf["bp_mag"].notna() & gdf["rp_mag"].notna() & (gdf["bp_flux_over_error"] > 5) & (gdf["rp_flux_over_error"] > 5)]
            if len(sim) >= 5:
                dbp = sim["bp_mag"] - sim["bp_mag"].median()
                drp = sim["rp_mag"] - sim["rp_mag"].median()
                ax_col.scatter(drp, dbp, s=18, color="#dc2626", alpha=0.8, label="Gaia transits")
                xr = np.linspace(min(-0.05, drp.min()), max(0.1, drp.max()), 50)
                ax_col.plot(xr, xr, "--", color="#64748b", lw=1.0, label="Grey (1.00)")
                ax_col.plot(xr, 1.62 * xr, ":", color="#0f766e", lw=1.1, label="ISM (1.62)")
                if pd.notna(row.get("odr_bp_rp_slope")):
                    sl = float(row["odr_bp_rp_slope"])
                    se = float(row["odr_bp_rp_err"]) if pd.notna(row.get("odr_bp_rp_err")) else 0.0
                    ax_col.plot(xr, sl * xr, "-", color="#dc2626", lw=1.4, label=f"ODR={sl:.2f}±{se:.2f}")

        if z_p.exists():
            zdf = pd.read_csv(z_p)
            for bnd, col, lbl in [("zr", "#ea580c", "ZTF r"), ("zg", "#16a34a", "ZTF g")]:
                sub = zdf[zdf["filtercode"] == bnd]
                if len(sub) >= 3:
                    # Shift ZTF slightly to Gaia median G for clean visual comparison
                    shift = float(row["ep_g_med"]) - float(sub["mag"].median()) if pd.notna(row.get("ep_g_med")) else 0.0
                    ax_lc.scatter(sub["mjd"], sub["mag"] + shift, s=9, color=col, alpha=0.55, label=f"{lbl} ({shift:+.2f}, N={len(sub)})")

        ax_lc.invert_yaxis()
        ax_lc.grid(True, color="#e2e8f0", lw=0.6)
        ax_lc.set_ylabel("Mag (G-aligned)")
        if i == n_show - 1:
            ax_lc.set_xlabel("MJD (days)")
            ax_col.set_xlabel(r"$\Delta \mathrm{RP}$ (mag)")
        ax_col.set_ylabel(r"$\Delta \mathrm{BP}$ (mag)")
        ax_col.grid(True, color="#e2e8f0", lw=0.6)

        d_str = f"{row['d_pc']:.0f} pc" if pd.notna(row.get("d_pc")) else "plx<5σ"
        w_str = f"W1-W2={row['W1_W2']:+.2f}" if pd.notna(row.get("W1_W2")) else "No WISE"
        z_str = f"ZTF={int(row['ztf_n_clean'])}pt" if row.get("ztf_confirmed") else "Gaia-only"
        ax_lc.set_title(
            f"#{i+1} Gaia DR4 {sid} | {row['discovery_track']} ({row['proposed_vsx_type']}) | "
            f"b={row['b']:+.1f}°, G={row['g_mag']:.2f}, ΔG={row['range_g']:.2f}, {d_str}, {w_str}, {z_str}",
            fontsize=9.2, loc="left",
        )
        ax_lc.legend(fontsize=7.2, loc="lower left", ncol=3, frameon=True, framealpha=0.9)
        ax_col.legend(fontsize=7.0, loc="upper left", frameon=True, framealpha=0.9)
        ax_col.set_title(f"Color Track (nb4={int(row['n_nb_4arcsec'])}, nb10={int(row['n_nb_10arcsec'])})", fontsize=8.8)

    fig.suptitle(
        "Top 6 Brand-New All-Sky Gold Uncataloged Variable Star Discoveries (VSX = 0, SIMBAD = 0, 4\"-Isolated)",
        fontsize=12.5, fontweight="bold", y=0.995,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_p = FIG_DIR / "allsky_top_gold_dossiers.png"
    fig.savefig(out_p, bbox_inches="tight", dpi=180)
    plt.close(fig)
    if EXPORT_FIG_DIR and EXPORT_FIG_DIR.exists():
        shutil.copy2(out_p, EXPORT_FIG_DIR / "allsky_top_gold_dossiers.png")
    print("Saved top Gold dossiers figure:", out_p, flush=True)


def main():
    make_allsky_overview()
    make_top_gold_gallery()


if __name__ == "__main__":
    main()
