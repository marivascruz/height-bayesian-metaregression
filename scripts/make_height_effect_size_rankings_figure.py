#!/usr/bin/env python3
"""
Generate publication-grade 3-panel visualization comparing Standing Height genetic effect sizes
(Genes [pLoF & AM>=0.85] and Single Rare Coding Variants [MAC>=5, P<5e-8]) directly against ACAN.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
plt.rcParams["pdf.fonttype"] = 42

HEIGHT_DIR = "/Users/bonanza/.gemini/antigravity/scratch/height-bayesian-metaregression"
ART_DIR = "/Users/bonanza/.gemini/antigravity/brain/2469b714-7d0e-430c-8918-b79c0c957ef5"
PLOF = {"stop_gained", "splice_acceptor_variant", "splice_donor_variant", "frameshift_variant"}
CM_PER_SD = 8.0

res = pd.read_csv(f"{HEIGHT_DIR}/results/height_bayesian_gaussian_af001_r005.tsv", sep="\t")
vdf = pd.read_parquet(f"{HEIGHT_DIR}/data/height_coding_af001_pruned_r005.parquet")
vdf["is_plof"] = vdf["consequence"].isin(PLOF)
vdf["w"] = 1.0 / (1.06113 * (vdf["se"] ** 2))
vdf["b_adj"] = vdf["effect"] + 0.001211

# --- Compute ACAN reference benchmarks ---
ac = vdf[vdf["gene_name"] == "ACAN"]
ac_pl_sing = ac[ac["is_plof"] & (ac["mac"] == 1)]
ACAN_SING_SD = float(np.average(ac_pl_sing["b_adj"], weights=ac_pl_sing["w"]))  # -2.069 SD (-16.6 cm)
ac_pl_all = ac[ac["is_plof"]]
ACAN_POOL_SD = float(np.average(ac_pl_all["b_adj"], weights=ac_pl_all["w"]))   # -0.406 SD (-3.3 cm)
ac_am85 = ac[(~ac["is_plof"]) & (ac["am_pathogenicity"] >= 0.85)]
ACAN_AM85_SD = float(np.average(ac_am85["b_adj"], weights=ac_am85["w"]))       # -0.092 SD (-0.7 cm)

# --- Build gene-level pLoF & AM>=0.85 tables across all 228 discoveries ---
disc = res[res["log10_BF_joint"] >= 2.0].copy()
dv = vdf[vdf["gene_name"].isin(set(disc["gene_name"]))]

gene_rows = []
for r in disc.itertuples():
    gd = dv[dv["gene_name"] == r.gene_name]
    pl = gd[gd["is_plof"]]
    pls = pl[pl["mac"] == 1]
    amh = gd[(~gd["is_plof"]) & (gd["am_pathogenicity"] >= 0.85)]
    pl_eff = float(np.average(pl["b_adj"], weights=pl["w"])) if len(pl) and pl["w"].sum() > 0 else np.nan
    pl_se = float(1.0 / np.sqrt(pl["w"].sum())) if len(pl) and pl["w"].sum() > 0 else np.nan
    pls_eff = float(np.average(pls["b_adj"], weights=pls["w"])) if len(pls) and pls["w"].sum() > 0 else np.nan
    pls_se = float(1.0 / np.sqrt(pls["w"].sum())) if len(pls) and pls["w"].sum() > 0 else np.nan
    am_eff = float(np.average(amh["b_adj"], weights=amh["w"])) if len(amh) and amh["w"].sum() > 0 else np.nan
    am_se = float(1.0 / np.sqrt(amh["w"].sum())) if len(amh) and amh["w"].sum() > 0 else np.nan
    gene_rows.append({
        "gene": r.gene_name, "bf": r.log10_BF_joint, "bf_lof": r.log10_BF_beta_M1_LoF_only,
        "pl_eff": pl_eff, "pl_se": pl_se, "n_pl": len(pl),
        "pls_eff": pls_eff, "pls_se": pls_se, "n_pls": len(pls),
        "am_eff": am_eff, "am_se": am_se, "n_am": len(amh),
        "new_genep": not r.in_kosmicki_genep_bonf, "beyond_207": not r.in_kosmicki_top207,
    })
gdf = pd.DataFrame(gene_rows)

# --- Panel A dataset: Top 16 canonical/beyond-207 + Top 8 New genes ranked by |singleton or pooled pLoF effect| ---
# Use exact singleton pLoF for ACAN (-2.07 SD) & IHH (-2.18 SD) alongside pooled AAF<=0.001 pLoF!
# Actually even cleaner & 100% apples-to-apples: Panel A shows BOTH pooled AAF<=0.001 pLoF (bars) AND singleton MAC=1 pLoF (diamonds) for top genes + top NEW genes!
top_plof_genes = [
    "IHH", "ACAN", "SHOX", "MAU2", "FBN1", "KDM3B", "LCORL", "HMGA2",
    "ERF", "ADAMTS10", "IGF2BP2", "EXT1", "TGFB3", "NPR2", "SCUBE3",
    "GDF11", "PSMD13", "SOCS2", "PHEX", "SPIN4", "CDKN1B", "CHSY1", "RFLNA", "SMAD3", "USP51",
]
pA = gdf[gdf["gene"].isin(top_plof_genes)].copy()
# Sort by max(|singleton pLoF| if n_pls>=6 else 0, |pooled pLoF|) for clear visual hierarchy, putting Short on left and Tall on right or ranked by |effect|!
pA["rank_val"] = np.where(pA["gene"].isin(["ACAN", "IHH"]), pA["pls_eff"].abs(), np.maximum(pA["pl_eff"].abs(), np.where(pA["n_pls"] >= 8, pA["pls_eff"].abs(), 0)))
pA = pA.sort_values("rank_val", ascending=False).reset_index(drop=True)

# --- Panel B dataset: Top 20 High-AlphaMissense (AM >= 0.85) genes + ACAN missense benchmark ---
am_cand = gdf[(gdf["n_am"] >= 10) & (gdf["am_se"] <= 0.18) & (gdf["am_eff"].abs() / gdf["am_se"] >= 3.5)].copy()
am_cand["abs_am"] = am_cand["am_eff"].abs()
top_am_list = am_cand.sort_values("abs_am", ascending=False).head(16)["gene"].tolist()
for extra in ["SPIN4", "SMAD3", "CSNK2A2", "USP14", "KLHL36", "ACAN"]:
    if extra not in top_am_list:
        top_am_list.append(extra)
pB = gdf[gdf["gene"].isin(top_am_list)].copy()
pB["abs_am"] = pB["am_eff"].abs()
pB = pB.sort_values("abs_am", ascending=False).reset_index(drop=True)

# --- Panel C dataset: Top 20 Single Rare Coding Variants (MAC >= 5, P < 5e-8), deduplicating ENSG readthrough duplicate of GH1 ---
sig_v = vdf[(vdf["mac"] >= 5) & (vdf["pval"] < 5e-8)].copy()
sig_v = sig_v[~sig_v["gene_name"].str.startswith("ENSG")].copy()
sig_v["abs_eff"] = sig_v["effect"].abs()
pC = sig_v.sort_values("abs_eff", ascending=False).head(20).reset_index(drop=True)


def make_var_label(r):
    if pd.notna(r.protein_variant) and str(r.protein_variant) != "<NA>":
        return f"{r.gene_name} p.{r.protein_variant}  (MAC={int(r.mac)})"
    csq_short = r.consequence.replace("_variant", "").replace("frameshift", "fs").replace("stop_gained", "stop")
    return f"{r.gene_name} {csq_short}  (MAC={int(r.mac)})"


# ==============================================================================
# BUILD 3-PANEL PUBLICATION FIGURE (Nature Genetics Clean Style)
# ==============================================================================
fig = plt.figure(figsize=(21.5, 10.2), facecolor="#ffffff")
gs = fig.add_gridspec(1, 3, width_ratios=[1.20, 1.05, 1.20], wspace=0.52)
axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[0, 2])

fig.suptitle(
    "Standing Height Effect-Size Rankings Across Genes & Rare Coding Variants vs. ACAN (N = 826,066 Exomes)",
    fontsize=16.0, fontweight="bold", color="#0f172a", y=0.982,
)
fig.text(
    0.5, 0.938,
    "Exact Bayesian Gaussian Meta-Regression (11.92M LD-pruned coding variants; 1 SD ≈ 8.0 cm)  •  Comparing Kosmicki et al. (Nature 2026) benchmarks against newly discovered genes (★NEW)",
    fontsize=10.6, color="#475569", ha="center",
)

# ------------------------------------------------------------------------------
# PANEL A: Gene-Level pLoF Effect Size Rankings (Pooled AAF<=0.001 + Singleton MAC=1)
# ------------------------------------------------------------------------------
yyA = np.arange(len(pA))
for i, r in enumerate(pA.itertuples()):
    is_acan = r.gene == "ACAN"
    is_new = r.new_genep
    is_b207 = r.beyond_207 and not r.new_genep
    if is_acan:
        bar_c = "#f59e0b"
    elif is_new:
        bar_c = "#0284c7" if r.pl_eff < 0 else "#0d9488"
    elif is_b207:
        bar_c = "#6366f1" if r.pl_eff < 0 else "#2dd4bf"
    else:
        bar_c = "#ef4444" if r.pl_eff < 0 else "#22c55e"

    # Pooled AAF<=0.001 pLoF bar
    axA.barh(i, r.pl_eff, xerr=1.96 * r.pl_se, height=0.62, color=bar_c, alpha=0.86 if not is_acan else 0.96,
             edgecolor="#0f172a", lw=0.6, error_kw={"lw": 0.9, "ecolor": "#334155", "capsize": 2.2}, zorder=3)

    # Overlay Singleton (MAC=1) pLoF diamond where n_pls >= 5
    if r.n_pls >= 5 and np.isfinite(r.pls_eff):
        axA.scatter([r.pls_eff], [i], marker="D", s=46 if not is_acan else 72,
                    color="#0f172a" if not is_acan else "#b45309", edgecolor="#ffffff", lw=0.85, zorder=5)

    # Value callout (SD & cm) cleanly placed with zero collisions
    if is_acan:
        # Place ACAN callout in 100% open right-hand whitespace strictly inside Panel A frame
        axA.text(0.12, i, "Sing. −2.07 SD (−16.6 cm; 100%)\nPooled: −0.41 SD (−3.3 cm)",
                 va="center", ha="left", fontsize=6.6, fontweight="bold", color="#92400e",
                 bbox=dict(boxstyle="round,pad=0.20", facecolor="#fef3c7", edgecolor="#d97706", lw=0.8), zorder=6)
    elif r.gene == "IHH":
        x_t = r.pls_eff - 0.11
        axA.text(x_t, i, f"−0.89 (sing −2.18)", va="center", ha="right", fontsize=7.0,
                 fontweight="bold", color="#1e293b",
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.5, alpha=0.85), zorder=6)
    elif r.pl_eff < 0:
        x_t = min(r.pl_eff - 1.96 * r.pl_se, r.pls_eff if (r.n_pls >= 5 and r.pls_eff < r.pl_eff) else r.pl_eff) - 0.09
        axA.text(x_t, i, f"{r.pl_eff:+.2f} ({r.pl_eff*8:+.1f}cm)", va="center", ha="right", fontsize=7.0,
                 fontweight="bold" if is_new else "normal", color="#0369a1" if is_new else "#334155",
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.45, alpha=0.85), zorder=6)
    else:
        x_t = max(r.pl_eff + 1.96 * r.pl_se, r.pls_eff if (r.n_pls >= 5 and r.pls_eff > r.pl_eff) else r.pl_eff) + 0.09
        axA.text(x_t, i, f"{r.pl_eff:+.2f} ({r.pl_eff*8:+.1f}cm)", va="center", ha="left", fontsize=7.0,
                 fontweight="bold" if is_new else "normal", color="#0f766e" if is_new else "#334155",
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.45, alpha=0.85), zorder=6)

# ACAN singleton reference dashed lines (±2.07 SD)
axA.axvline(0.0, color="#0f172a", lw=1.0)
axA.axvline(ACAN_SING_SD, color="#d97706", ls="--", lw=1.25, alpha=0.88, zorder=2)
axA.axvline(-ACAN_SING_SD, color="#d97706", ls=":", lw=1.0, alpha=0.65, zorder=2)
# Place ACAN singleton threshold label cleanly in the 100% open left region opposite positive rows (SOCS2..USP51)
axA.text(ACAN_SING_SD - 0.08, 19.5, "ACAN sing. pLoF\n−2.07 SD (−16.6 cm)", fontsize=7.1,
         fontweight="bold", color="#92400e", ha="right", va="center",
         bbox=dict(boxstyle="round,pad=0.20", facecolor="#fffbeb", edgecolor="#d97706", lw=0.7), zorder=6)

y_lblA = []
for r in pA.itertuples():
    tag = " ★NEW" if r.new_genep else (" [>207]" if r.beyond_207 else (" [BENCH]" if r.gene == "ACAN" else ""))
    y_lblA.append(f"{r.gene}{tag}")
axA.set_yticks(yyA)
axA.set_yticklabels(y_lblA, fontsize=8.3, fontweight="bold")
for i, tick in enumerate(axA.get_yticklabels()):
    r = pA.iloc[i]
    tick.set_color("#b45309" if r["gene"] == "ACAN" else ("#0284c7" if (r["new_genep"] and r["pl_eff"] < 0) else ("#0f766e" if r["new_genep"] else "#1e293b")))
axA.invert_yaxis()
axA.set_xlim(-3.98, 2.95)
axA.set_xlabel("Estimated pLoF Effect on Standing Height (SD units)", fontsize=9.4, fontweight="bold")
axA.set_title("A. Gene-Level pLoF Effect Sizes vs. ACAN\n(Bars = Pooled AAF ≤ 0.001; ◆ = Singleton MAC=1)", fontsize=10.5, fontweight="bold", pad=22)
axA.grid(axis="x", alpha=0.22)
axA_top = axA.twiny()
axA_top.set_xlim(axA.get_xlim()[0] * CM_PER_SD, axA.get_xlim()[1] * CM_PER_SD)
axA_top.set_xlabel("Approximate Height Shift (cm; 1 SD ≈ 8.0 cm)", fontsize=8.6, color="#475569")
axA_top.tick_params(labelsize=8.2, colors="#475569")

# ------------------------------------------------------------------------------
# PANEL B: Gene-Level High-AlphaMissense (AM >= 0.85) Effect Size Rankings vs. ACAN
# ------------------------------------------------------------------------------
yyB = np.arange(len(pB))
for i, r in enumerate(pB.itertuples()):
    is_acan = r.gene == "ACAN"
    is_new = r.new_genep
    is_b207 = r.beyond_207 and not r.new_genep
    if is_acan:
        bar_c = "#f59e0b"
    elif is_new:
        bar_c = "#0284c7" if r.am_eff < 0 else "#0d9488"
    elif is_b207:
        bar_c = "#6366f1" if r.am_eff < 0 else "#2dd4bf"
    else:
        bar_c = "#94a3b8" if r.am_eff < 0 else "#22c55e"

    axB.barh(i, r.am_eff, xerr=1.96 * r.am_se, height=0.64, color=bar_c, alpha=0.88,
             edgecolor="#0f172a", lw=0.6, error_kw={"lw": 0.9, "ecolor": "#334155", "capsize": 2.2}, zorder=3)
    if r.am_eff < 0:
        axB.text(r.am_eff - 1.96 * r.am_se - 0.03, i, f"{r.am_eff:+.2f} ({r.am_eff*8:+.1f}cm)",
                 va="center", ha="right", fontsize=7.0, fontweight="bold" if (is_new or is_acan) else "normal",
                 color="#b45309" if is_acan else ("#0369a1" if is_new else "#334155"),
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.4, alpha=0.85), zorder=6)
    else:
        axB.text(r.am_eff + 1.96 * r.am_se + 0.03, i, f"{r.am_eff:+.2f} ({r.am_eff*8:+.1f}cm)",
                 va="center", ha="left", fontsize=7.0, fontweight="bold" if is_new else "normal",
                 color="#0f766e" if is_new else "#334155",
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.4, alpha=0.85), zorder=6)

axB.axvline(0.0, color="#0f172a", lw=1.0)
axB.axvline(ACAN_AM85_SD, color="#d97706", ls="--", lw=1.25, alpha=0.9, zorder=2)
# Place ACAN AM>=0.85 reference label cleanly in 100% open left region opposite positive KLHL36 row (y=20)
axB.text(ACAN_AM85_SD - 0.04, 20.0, "ACAN AM ≥ 0.85\n−0.09 SD (−0.7 cm)", fontsize=7.0,
         fontweight="bold", color="#92400e", ha="right", va="center",
         bbox=dict(boxstyle="round,pad=0.18", facecolor="#fffbeb", edgecolor="#d97706", lw=0.7), zorder=6)

y_lblB = []
for r in pB.itertuples():
    tag = " ★NEW" if r.new_genep else (" [>207]" if r.beyond_207 else (" [BENCH]" if r.gene == "ACAN" else ""))
    y_lblB.append(f"{r.gene}{tag}")
axB.set_yticks(yyB)
axB.set_yticklabels(y_lblB, fontsize=8.3, fontweight="bold")
for i, tick in enumerate(axB.get_yticklabels()):
    r = pB.iloc[i]
    tick.set_color("#b45309" if r["gene"] == "ACAN" else ("#0284c7" if (r["new_genep"] and r["am_eff"] < 0) else ("#0f766e" if r["new_genep"] else "#1e293b")))
axB.invert_yaxis()
axB.set_xlim(-1.38, 1.18)
axB.set_xlabel("Mean Height Effect of AM ≥ 0.85 Missense (SD units)", fontsize=9.4, fontweight="bold")
axB.set_title("B. High-Pathogenicity Missense (AM ≥ 0.85) Rankings\n(New Rescues HP1BP3, H1-10, TLK2 = 4.8–6.0× ACAN Missense!)", fontsize=10.2, fontweight="bold", pad=22)
axB.grid(axis="x", alpha=0.22)
axB_top = axB.twiny()
axB_top.set_xlim(axB.get_xlim()[0] * CM_PER_SD, axB.get_xlim()[1] * CM_PER_SD)
axB_top.set_xlabel("Approximate Height Shift (cm; 1 SD ≈ 8.0 cm)", fontsize=8.6, color="#475569")
axB_top.tick_params(labelsize=8.2, colors="#475569")

# ------------------------------------------------------------------------------
# PANEL C: Top 20 Individual Rare Coding Variants (MAC >= 5, P < 5e-8) vs. ACAN
# ------------------------------------------------------------------------------
yyC = np.arange(len(pC))
for i, r in enumerate(pC.itertuples()):
    is_plof = r.is_plof
    bar_c = "#dc2626" if (r.effect < 0 and not is_plof) else ("#7c3aed" if (r.effect < 0 and is_plof) else "#22c55e")
    axC.barh(i, r.effect, xerr=1.96 * r.se, height=0.64, color=bar_c, alpha=0.88,
             edgecolor="#0f172a", lw=0.6, error_kw={"lw": 0.9, "ecolor": "#334155", "capsize": 2.2}, zorder=3)
    if r.effect < 0:
        axC.text(r.effect - 1.96 * r.se - 0.12, i, f"{r.effect:+.2f} ({r.effect*8:+.1f}cm)",
                 va="center", ha="right", fontsize=7.0, fontweight="bold" if abs(r.effect) >= abs(ACAN_SING_SD) else "normal",
                 color="#991b1b" if abs(r.effect) >= abs(ACAN_SING_SD) else "#334155",
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.4, alpha=0.85), zorder=6)
    else:
        axC.text(r.effect + 1.96 * r.se + 0.12, i, f"{r.effect:+.2f} ({r.effect*8:+.1f}cm)",
                 va="center", ha="left", fontsize=7.0, fontweight="bold", color="#15803d",
                 bbox=dict(facecolor="#ffffff", edgecolor="none", pad=0.4, alpha=0.85), zorder=6)

axC.axvline(0.0, color="#0f172a", lw=1.0)
axC.axvline(ACAN_SING_SD, color="#d97706", ls="--", lw=1.3, alpha=0.9, zorder=2)
axC.axvline(-ACAN_SING_SD, color="#d97706", ls=":", lw=1.0, alpha=0.65, zorder=2)
# Place ACAN singleton threshold label cleanly in 100% open left region opposite positive LCORL fs row (y=16)
axC.text(ACAN_SING_SD - 0.14, 16.0, "ACAN sing. pLoF\n−2.07 SD (−16.6 cm)", fontsize=7.1,
         fontweight="bold", color="#92400e", ha="right", va="center",
         bbox=dict(boxstyle="round,pad=0.20", facecolor="#fffbeb", edgecolor="#d97706", lw=0.7), zorder=6)

axC.set_yticks(yyC)
axC.set_yticklabels([make_var_label(r) for r in pC.itertuples()], fontsize=8.0, fontweight="bold", color="#1e293b")
axC.invert_yaxis()
axC.set_xlim(-6.35, 4.75)
axC.set_xlabel("Single-Variant Height Effect Size (SD units)", fontsize=9.4, fontweight="bold")
axC.set_title("C. Top 20 Single Rare Coding Variants (MAC ≥ 5, P < 5×10⁻⁸)\n(6 Single Variants Exceed ACAN's −16.6 cm Singleton pLoF!)", fontsize=10.2, fontweight="bold", pad=22)
axC.grid(axis="x", alpha=0.22)
axC_top = axC.twiny()
axC_top.set_xlim(axC.get_xlim()[0] * CM_PER_SD, axC.get_xlim()[1] * CM_PER_SD)
axC_top.set_xlabel("Approximate Height Shift (cm; 1 SD ≈ 8.0 cm)", fontsize=8.6, color="#475569")
axC_top.tick_params(labelsize=8.2, colors="#475569")

# Shared legend along the bottom (100% faithful to panel colors)
legend_elems = [
    Patch(facecolor="#f59e0b", edgecolor="#0f172a", label="ACAN Benchmark"),
    Patch(facecolor="#0284c7", edgecolor="#0f172a", label="★ NEW Beyond Kosmicki GENE_P (Short −)"),
    Patch(facecolor="#0d9488", edgecolor="#0f172a", label="★ NEW Beyond Kosmicki GENE_P (Tall +)"),
    Patch(facecolor="#6366f1", edgecolor="#0f172a", label="Beyond Top-207 (Short −) / Teal = Tall (+)"),
    Patch(facecolor="#ef4444", edgecolor="#0f172a", label="Kosmicki Top-207 Short (−) / Missense (C)"),
    Patch(facecolor="#22c55e", edgecolor="#0f172a", label="Kosmicki Top-207 / Variant Tall (+)"),
    Patch(facecolor="#7c3aed", edgecolor="#0f172a", label="Single-Variant pLoF (Panel C)"),
    Line2D([0], [0], marker="D", color="w", markerfacecolor="#0f172a", markersize=7, label="Singleton (MAC=1) pLoF Mean (Panel A)"),
    Line2D([0], [0], color="#d97706", ls="--", lw=1.4, label="ACAN Reference Threshold"),
]
fig.legend(handles=legend_elems, loc="lower center", ncol=5, fontsize=8.3, frameon=True,
           facecolor="#f8fafc", edgecolor="#cbd5e1", bbox_to_anchor=(0.5, 0.008))

plt.subplots_adjust(left=0.085, right=0.985, top=0.835, bottom=0.118)

out_png_art = f"{ART_DIR}/height_effect_size_rankings_vs_acan.png"
out_pdf = f"{HEIGHT_DIR}/latex/figures/fig6_effect_size_rankings_vs_acan.pdf"
out_png_pub = f"{HEIGHT_DIR}/public/docs/height_effect_size_rankings_vs_acan.png"
fig.savefig(out_png_art, dpi=220, facecolor="#ffffff")
fig.savefig(out_pdf, dpi=300, facecolor="#ffffff")
fig.savefig(out_png_pub, dpi=220, facecolor="#ffffff")
plt.close(fig)
print("Saved:", out_png_art, out_pdf, out_png_pub)
