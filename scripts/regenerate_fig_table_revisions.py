"""Regenerate Study 2 Figures 1, 2, 4 and Study 3 Figure 1 at 600 DPI (PNG + LZW TIF).

Revisions:
  - Study 2 Fig 1: Accurate title ("EUR Drug-Target Cis-MR & Non-UKB External Replication"),
    exact values verified from CSVs (S2-10 = 0.413 from 0.413499).
  - Study 2 Fig 2: Adds crisp 4-item colour legend distinguishing all 4 track classes.
  - Study 2 Fig 4: Adds SLC5A2 rs8050500 (from MAF_83populations.tsv) and orders all 6 panels
    canonically: GLP1R -> SLC5A2 -> PNPLA3 -> HSD17B13 -> IL6R -> TYK2.
  - Study 3 Fig 1: Reorders tracks canonically (UGT1A1 -> MTHFR -> CUBN -> G6PD) while keeping
    stable track IDs S3-01..S3-12, standardizes 3-decimal CI formatting, preserves S3-06
    clipped arrowheads and MTHFR* footnote.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
SCRATCH = Path(r"C:\Users\Dr. Atanu Dutta\.gemini\antigravity\brain\e58648f4-b7f5-48a8-ba11-060f85e878d2\scratch")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
})

def save_pair(fig, png_path: Path, tif_path: Path, dpi=600):
    fig.savefig(png_path, dpi=dpi, facecolor="white")
    plt.close(fig)
    im = Image.open(png_path)
    im.save(tif_path, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
    print(f"Saved {png_path.name} ({im.size}, {png_path.stat().st_size:,} B) + TIF ({tif_path.stat().st_size:,} B)")

# ==============================================================================
# 1. STUDY 2 FIGURE 1 — EUR Drug-Target Cis-MR & Non-UKB External Replication
# ==============================================================================
def build_s2_fig1():
    rows = [
        ("S2-01  GLP1R → T2D (EUR, 1-SNP Wald)",         0.359,  0.181,  0.713, "OR 0.359 (0.181–0.713), P=0.003   [ABF 0.982 | SuSiE 0.197 (Discordant)]", "#b91c1c"),
        ("S2-02  GIPR → T2D (EUR, 1-SNP Wald)",          0.208,  0.144,  0.299, "OR 0.208 (0.144–0.299), P=2.30e-17  [ABF 0.988 | SuSiE 0.981 (Shared)]",  "#1b365d"),
        ("S2-03  PNPLA3 → MASLD (Ghodsian, 1-SNP)",      0.0076, 0.0046, 0.012, "OR 0.0076 (0.0046–0.012), P=1.50e-81  [ABF 1.000 (Ghodsian) | FinnGen SuSiE 0.999]", "#1b365d"),
        ("S2-04  PNPLA3 → Biopsy MASLD (Anstee, 1-SNP)", 0.0018, 0.0008, 0.004, "OR 0.0018 (0.0008–0.004), P=2.60e-49  [Non-UKB Biopsy | SuSiE 0.997]", "#0f766e"),
        ("S2-05  PNPLA3 → Cirrhosis (FinnGen R13, 1-SNP)", 0.0150, 0.0099, 0.023, "OR 0.0150 (0.0099–0.023), P=2.29e-88  [Non-UKB Replication | SuSiE 0.953]", "#0f766e"),
        ("S2-06  HSD17B13 → MASLD (Ghodsian, 3-SNP LD)", 0.060,  0.0150, 0.241, "OR 0.060 (0.0150–0.241), P=7.10e-05  [3-SNP LD-Adjusted | 1-SNP P=0.395]", "#1b365d"),
        ("S2-07  HSD17B13 → Biopsy MASLD (Anstee, 3-SNP)", 0.072, 0.0074, 0.697, "OR 0.072 (0.0074–0.697), P=0.023   [Non-UKB Biopsy Replication]", "#0f766e"),
        ("S2-08  HSD17B13 → Cirrhosis (FinnGen R13, 3-SNP)", 0.073, 0.0236, 0.223, "OR 0.073 (0.0236–0.223), P=4.75e-06  [1-SNP Wald P=0.033 | 3-SNP LD]", "#0f766e"),
        ("S2-09  HSD17B13 → CKD (CKDGen, 3-SNP LD)",     3.364,  1.877,  6.027, "OR 3.364 (1.877–6.027), P=4.56e-05  [Discordant vs FinnGen CKD (OR 0.413)]", "#b91c1c"),
        ("S2-10  HSD17B13 → CKD (FinnGen R13, 3-SNP LD)", 0.413, 0.196,  0.871, "OR 0.413 (0.196–0.871), P=0.020   [Opposite direction vs CKDGen]", "#b91c1c"),
        ("S2-11  SLC5A2 → CKD (CKDGen, 4-SNP Full*)",    0.288,  0.145,  0.572, "OR 0.288 (0.145–0.572), P=3.85e-04  [Exploratory post-hoc partition]", "#d97706"),
        ("S2-12  SLC5A2 → CKD (FinnGen R13, 4-SNP)",     0.682,  0.271,  1.714, "OR 0.682 (0.271–1.714), P=0.415   [Inconclusive replication (P=0.415)]", "#64748b"),
    ]
    n = len(rows)
    fig, ax = plt.subplots(figsize=(10.8, 6.45), dpi=600, facecolor="white")
    fig.subplots_adjust(left=0.335, right=0.525, top=0.835, bottom=0.115)

    ys = np.arange(n)[::-1]
    ax.axvline(1.0, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)
    for y, (lbl, est, lo, hi, txt, col) in zip(ys, rows):
        ax.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                    markersize=7.0, elinewidth=2.0, capsize=0, zorder=4)
        ax.text(1.045, y, txt, transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=7.55, color="#0f172a")

    ax.set_xscale("log")
    ax.set_xlim(0.00055, 9.5)
    ax.set_xticks([0.001, 0.01, 0.1, 1.0, 5.0])
    ax.set_xticklabels(["0.001", "0.01", "0.1", "1.0", "5.0"], fontsize=8.5)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.1, color="#0f172a")
    ax.set_ylim(-0.65, n - 0.35)
    ax.set_xlabel("Odds Ratio (95% CI, log scale) per biomarker-scaled cis-locus perturbation",
                  fontsize=9.0, fontweight="bold", labelpad=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.suptitle("EUR Drug-Target Cis-MR & Non-UKB External Replication (S2-01 to S2-12)",
                 x=0.5, y=0.955, fontsize=11.0, fontweight="bold", color="#0f172a")
    legend_handles = [
        Line2D([0], [0], marker="o", color="#1b365d", lw=1.8, ms=6.2, label="Primary EUR Discovery Track"),
        Line2D([0], [0], marker="o", color="#0f766e", lw=1.8, ms=6.2, label="Non-UKB External Replication"),
        Line2D([0], [0], marker="o", color="#b91c1c", lw=1.8, ms=6.2, label="Discordant Coloc / Renal Direction"),
        Line2D([0], [0], marker="o", color="#d97706", lw=1.8, ms=6.2, label="Exploratory Sensitivity"),
        Line2D([0], [0], marker="o", color="#64748b", lw=1.8, ms=6.2, label="Inconclusive Replication"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.50, 0.915),
               ncol=3, frameon=False, fontsize=7.9, columnspacing=1.6, handletextpad=0.5)
    fig.text(0.015, 0.018, "Note: S2 = Study 2; all 12 tracks display European (EUR) estimates. S2-10 exact OR = 0.4135 (rounds to 0.413). *4-SNP Glycaemic-Pure SLC5A2 excludes erythrocytic rs8050500.",
             fontsize=6.7, color="#475569")

    out = ROOT / "Study 2/High_Res_Figures_600DPI"
    save_pair(fig, out / "Figure_1_Study2_MultiAncestry_Forest_600dpi.png", out / "Figure_1_Study2_MultiAncestry_Forest_600dpi.tif")

# ==============================================================================
# 2. STUDY 2 FIGURE 2 — Erythrocytic HbA1c Partitioning + 4-Item Colour Legend
# ==============================================================================
def build_s2_fig2():
    rows = [
        ("SLC5A2 (Glycemic-Pure, 4 SNPs) → CKD",       0.29, 0.14, 0.57, "OR 0.29 (0.14–0.57), P = 3.85e-4", "#0f766e"),
        ("SLC5A2 (All-HbA1c, 5 SNPs) → CKD",           0.58, 0.28, 1.23, "OR 0.58 (0.28–1.23), P = 0.157",   "#94a3b8"),
        ("GLP1R (All-HbA1c = Pure, 6 SNPs) → T2D",     0.34, 0.20, 0.58, "OR 0.34 (0.20–0.58), P = 6.71e-5", "#1b365d"),
        ("GIPR (Glycemic-Strict, 3 SNPs) → T2D",       0.32, 0.20, 0.50, "OR 0.32 (0.20–0.50), P = 1.01e-6", "#1b365d"),
        ("GIPR (All-HbA1c = Pure, 4 SNPs) → T2D",      0.24, 0.15, 0.37, "OR 0.24 (0.15–0.37), P = 1.69e-10", "#1b365d"),
        ("TMPRSS6 (rs855791, Ery. Control) → T2D",     1.00, 0.86, 1.17, "OR 1.00 (0.86–1.17), P = 0.992",   "#b45309"),
        ("HFE (8 SNPs, Ery. Control) → T2D",           1.14, 0.95, 1.36, "OR 1.14 (0.95–1.36), P = 0.172",   "#b45309"),
        ("G6PD (rs7064040, Ery. Control) → T2D",       0.30, 0.18, 0.50, "OR 0.30 (0.18–0.50), P = 5.21e-6", "#b45309"),
    ]
    n = len(rows)
    fig, ax = plt.subplots(figsize=(9.6, 4.75), dpi=600, facecolor="white")
    fig.subplots_adjust(left=0.365, right=0.735, top=0.815, bottom=0.145)

    ys = np.arange(n)[::-1]
    ax.axvline(1.0, color="#64748b", linestyle="--", linewidth=1.1, zorder=1)
    for xtick in [0.25, 0.50, 2.00]:
        ax.axvline(xtick, color="#e2e8f0", linestyle=":", linewidth=0.85, zorder=0)

    for y, (lbl, est, lo, hi, txt, col) in zip(ys, rows):
        ax.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                    markersize=8.2, elinewidth=2.2, capsize=3.8, capthick=1.6, zorder=4)
        ax.text(1.04, y, txt, transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=8.4, color="#0f172a")

    ax.set_xscale("log")
    ax.set_xlim(0.10, 3.2)
    ax.set_xticks([0.10, 0.25, 0.50, 1.00, 2.00])
    ax.set_xticklabels(["0.10", "0.25", "0.50", "1.00", "2.00"], fontsize=9.0)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in rows], fontsize=8.8, color="#0f172a")
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlabel("Odds Ratio (95% CI, log scale) per 1-SD Lower HbA1c", fontsize=9.8, fontweight="bold", labelpad=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Crisp 4-item colour legend
    legend_handles = [
        Line2D([0], [0], marker="o", color="#0f766e", lw=2.0, ms=7.0, label="Glycaemic-Pure SLC5A2 (CKD)"),
        Line2D([0], [0], marker="o", color="#94a3b8", lw=2.0, ms=7.0, label="All-HbA1c Unfiltered SLC5A2 (CKD)"),
        Line2D([0], [0], marker="o", color="#1b365d", lw=2.0, ms=7.0, label="Incretin Tracks: GLP1R / GIPR (T2D)"),
        Line2D([0], [0], marker="o", color="#b45309", lw=2.0, ms=7.0, label="Erythrocytic Negative Controls (T2D)"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.50, 0.965),
               ncol=2, frameon=True, facecolor="#f8fafc", edgecolor="#cbd5e1",
               fontsize=8.2, columnspacing=2.0, handletextpad=0.6, borderpad=0.55)

    out = ROOT / "Study 2/High_Res_Figures_600DPI"
    save_pair(fig, out / "Figure_2_Study2_HbA1c_Erythrocytic_Unmasking_600dpi.png", out / "Figure_2_Study2_HbA1c_Erythrocytic_Unmasking_600dpi.tif")

# ==============================================================================
# 3. STUDY 2 FIGURE 4 — 6 Sentinels Canonically Ordered (+ SLC5A2 rs8050500)
# ==============================================================================
def build_s2_fig4():
    sp = pd.read_csv(ROOT / "results/study2_arm2/study2_arm2_83subpop_sentinel_profiles.tsv", sep="\t")
    pop_meta = sp[["pop_code", "linguistic_group", "pop_description"]].drop_duplicates("pop_code")

    slc = pd.read_csv(SCRATCH / "slc5a2_rs8050500_83subpop.tsv", sep="\t").merge(pop_meta, on="pop_code", how="left")
    assert slc["linguistic_group"].notna().all(), "Missing pop metadata for SLC5A2!"
    slc["gene"] = "SLC5A2"
    slc["rsid"] = "rs8050500"
    slc["panel"] = "target"
    slc["note"] = "Erythrocytic/HbA1c"

    all_prof = pd.concat([sp[sp["panel"] == "target"], slc[sp.columns.intersection(slc.columns)]], ignore_index=True)

    # Canonical order + exact F_ST from study2_arm2_83subpop_variant_summary.tsv
    vs = pd.read_csv(ROOT / "results/study2_arm2/study2_arm2_83subpop_variant_summary.tsv", sep="\t")
    fst_map = dict(zip(vs["snp"], vs["hudson_fst_83subpop"]))

    panels = [
        ("GLP1R",    "rs6923761",  "p.Gly168Ser (incretin)"),
        ("SLC5A2",   "rs8050500",  "MCH/HbA1c tag (SGLT2)"),
        ("PNPLA3",   "rs738409",   "p.Ile148Met (MASLD)"),
        ("HSD17B13", "rs72613567", "Splice donor (MASLD)"),
        ("IL6R",     "rs2228145",  "p.Asp358Ala (sIL-6R)"),
        ("TYK2",     "rs34536443", "p.Pro1104Ala (TB risk)"),
    ]
    grp_order = ["Indo-European", "Dravidian", "Austroasiatic", "Tibeto-Burman", "Isolate / Other"]
    grp_abbr = ["IE", "DR", "AA", "TB", "CAO"]
    grp_colors = {
        "Indo-European": "#3b6285",
        "Dravidian": "#c0504d",
        "Austroasiatic": "#4ca068",
        "Tibeto-Burman": "#925ea8",
        "Isolate / Other": "#f59e0b",
    }

    def short_label(desc: str) -> str:
        # e.g. "Indo-European · W. Coastal Plains (Non-Tribal 05) (IE_WCP_2_05)" -> two lines
        parts = desc.rsplit(" (", 1)
        if len(parts) == 2:
            left = parts[0].replace(" (", "\n(")
            code = "(" + parts[1]
            return f"{left} {code}"
        return desc

    fig, axes = plt.subplots(2, 6, figsize=(20.4, 7.05), dpi=600, facecolor="white",
                             gridspec_kw={"height_ratios": [1.05, 1.0], "hspace": 0.44, "wspace": 0.58})
    fig.subplots_adjust(left=0.088, right=0.988, top=0.875, bottom=0.095)

    rng = np.random.default_rng(42)
    for col_i, (gene, rsid, subtxt) in enumerate(panels):
        sub = all_prof[all_prof["rsid"] == rsid].copy()
        assert len(sub) == 83, f"{gene} {rsid} got {len(sub)} rows!"
        q = sub["af"].to_numpy()
        ihom = float(np.mean(q ** 2) / (np.mean(q) ** 2))
        fst = float(fst_map[rsid])

        # Top row: boxplot + jitter by linguistic group
        ax_top = axes[0, col_i]
        data = [sub.loc[sub["linguistic_group"] == g, "af"].to_numpy() * 100.0 for g in grp_order]
        bp = ax_top.boxplot(data, tick_labels=grp_abbr, patch_artist=True, widths=0.58,
                            medianprops=dict(color="#f59e0b", lw=1.4),
                            whiskerprops=dict(color="#475569", lw=0.8),
                            capprops=dict(color="#475569", lw=0.8),
                            flierprops=dict(marker="o", markersize=3.0, markeredgecolor="#334155", alpha=0.6))
        for patch, g in zip(bp["boxes"], grp_order):
            patch.set_facecolor(grp_colors[g])
            patch.set_alpha(0.68)
            patch.set_edgecolor("#475569")
            patch.set_linewidth(0.7)
        for gi, (vals, g) in enumerate(zip(data, grp_order), start=1):
            if len(vals):
                xj = gi + rng.uniform(-0.14, 0.14, size=len(vals))
                ax_top.scatter(xj, vals, s=5.5, color=grp_colors[g], alpha=0.75, edgecolors="none", zorder=3)
        ax_top.set_title(f"{gene} {rsid}\n{subtxt}\n$F_{{ST}}$={fst:.3f}, $I_{{hom}}$={ihom:.2f}×",
                         fontsize=7.3, fontweight="bold", pad=5, color="#0f172a")
        ax_top.set_ylabel("Allele Frequency (%)" if col_i == 0 else "", fontsize=7.6)
        ax_top.tick_params(axis="both", labelsize=6.8)
        ax_top.spines["top"].set_visible(False)
        ax_top.spines["right"].set_visible(False)
        ax_top.grid(axis="y", color="#e2e8f0", lw=0.5, zorder=0)

        # Bottom row: top 12 subpopulations horizontal bars
        ax_bot = axes[1, col_i]
        top12 = sub.sort_values("af", ascending=False).head(12).iloc[::-1]
        y_pos = np.arange(len(top12))
        bar_cols = [grp_colors[g] for g in top12["linguistic_group"]]
        ax_bot.barh(y_pos, top12["af"].to_numpy() * 100.0, color=bar_cols, edgecolor="none", height=0.72, zorder=3)
        ax_bot.set_yticks(y_pos)
        ylabels = [short_label(d) for d in top12["pop_description"]]
        ax_bot.set_yticklabels(ylabels, fontsize=4.35, color="#1e293b", linespacing=1.05)
        ax_bot.set_title(f"Top 12 Subpopulations ({rsid})", fontsize=6.9, fontweight="bold", pad=4, color="#0f172a")
        ax_bot.set_xlabel("Subpopulation AF (%)", fontsize=6.8)
        ax_bot.tick_params(axis="x", labelsize=6.5)
        ax_bot.tick_params(axis="y", pad=1.5, length=2)
        ax_bot.spines["top"].set_visible(False)
        ax_bot.spines["right"].set_visible(False)
        ax_bot.grid(axis="x", color="#e2e8f0", lw=0.5, zorder=0)

    fig.suptitle("GenomeIndia 83-Subpopulation Stratification: Metabolic, Hepatic & Inflammatory Sentinels (Canonical Order)",
                 x=0.5, y=0.972, fontsize=11.0, fontweight="bold", color="#0f172a")
    fig.text(0.5, 0.022,
             "Linguistic groups: IE = Indo-European  |  DR = Dravidian  |  AA = Austroasiatic  |  TB = Tibeto-Burman  |  CAO = African-Origin Admixed Outgroup   ·   I_hom = equal-subpopulation-weighted Wahlund inflation (matching Table 2)",
             ha="center", fontsize=7.6, style="italic", color="#334155")

    out = ROOT / "Study 2/High_Res_Figures_600DPI"
    save_pair(fig, out / "Figure_4_Study2_Sentinel_83Subpop_600dpi.png", out / "Figure_4_Study2_Sentinel_83Subpop_600dpi.tif")

# ==============================================================================
# 4. STUDY 3 FIGURE 1 — Canonically Ordered (UGT1A1 -> MTHFR -> CUBN -> G6PD)
# ==============================================================================
def build_s3_fig1():
    panel_a = [
        ("S3-01  UGT1A1 → Cholelithiasis (EUR, 7-SNP)",          1.1132, 1.0906, 1.1363, "OR 1.113 (1.091–1.136), P=1.28e-24  [ABF 0.996 | SuSiE max 0.00007 (Discordant)]", "#b91c1c", False),
        ("S3-02  UGT1A1 → CAD (EUR, 7-SNP IVW)",                 1.0054, 0.9913, 1.0197, "OR 1.005 (0.991–1.020), P=0.452     [Null (LD-adj 48-SNP OR 1.000, P=0.952)]",     "#64748b", False),
        ("S3-03  UGT1A1 → T2D (EUR, 7-SNP IVW)",                 1.0282, 1.0109, 1.0459, "OR 1.028 (1.011–1.046), P=0.001     [LD-adj 49-SNP OR 1.010, P=0.244]",            "#1b365d", False),
        ("S3-07  MTHFR → T2D (EUR, 1-SNP Wald*)",                1.3478, 1.1319, 1.6050, "OR 1.348 (1.132–1.605), P=8.06e-04  [Per 1-SD lower folate (rs1801133)]",          "#1b365d", False),
        ("S3-04  CUBN → B12-Def Anaemia (EUR, 2-SNP)",           3.8209, 0.9471, 15.4144,"OR 3.821 (0.947–15.414), P=0.060     [Per 1-SD lower B12 | Stringent]",              "#d97706", False),
        ("S3-05  CUBN → B12-Def Anaemia (EUR, 3-SNP LD)",        3.5226, 2.4059, 5.1576, "OR 3.523 (2.406–5.158), P=9.60e-11  [Per 1-SD lower B12 | LD-adjusted]",            "#1b365d", False),
        ("S3-06  CUBN → Megaloblastic Anaemia (SAS, 2-SNP)",     3.0381, 0.1266, 72.9248,"OR 3.038 (0.127–72.925), P=0.493     [Per 1-SD lower B12 | Wide CI (clipped)]",       "#64748b", True),
        ("S3-08  G6PD → Diagnosed T2D (EUR, chrX)",              0.3007, 0.1793, 0.5042, "OR 0.301 (0.179–0.504), P=5.21e-06  [Compatible with HbA1c ascertainment]",          "#b91c1c", False),
    ]
    panel_b = [
        ("S3-11  MTHFR → Homocysteine (EUR, 1-SNP*)",            1.7375, 1.1581, 2.3168, "β +1.737 (+1.158 to +2.317), P=4.15e-09  [Per 1-SD lower folate (SD Hcy)]", "#1b365d"),
        ("S3-12  MTHFR → Homocysteine (SAS, 1-SNP)",             0.8745, 0.5829, 1.1662, "β +0.875 (+0.583 to +1.166), P=4.15e-09  [Per 1-SD lower folate (shared Hcy)]", "#0f766e"),
        ("S3-09  CUBN → Homocysteine (EUR, 2-SNP)",              1.1032, 0.6700, 1.5364, "β +1.103 (+0.670 to +1.536), P=5.99e-07  [Per 1-SD lower B12 (SD Hcy)]", "#1b365d"),
        ("S3-10  CUBN → Homocysteine (SAS, 1-SNP)",              0.3497, 0.0244, 0.6749, "β +0.350 (+0.024 to +0.675), P=0.035     [Shared Hcy outcome (descriptive)]", "#0f766e"),
    ]

    fig = plt.figure(figsize=(10.6, 7.25), dpi=600, facecolor="white")
    gs = fig.add_gridspec(2, 1, height_ratios=[8.1, 4.1], left=0.335, right=0.555, top=0.845, bottom=0.105, hspace=0.40)

    # Panel A
    ax1 = fig.add_subplot(gs[0])
    ys1 = np.arange(len(panel_a))[::-1]
    xlim_lo, xlim_hi = 0.085, 25.0
    ax1.axvline(1.0, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)
    for y, (lbl, est, lo, hi, txt, col, clipped) in zip(ys1, panel_a):
        if clipped:
            lo_c, hi_c = max(lo, xlim_lo * 1.07), min(hi, xlim_hi * 0.90)
            ax1.plot([lo_c, hi_c], [y, y], color=col, lw=2.0, zorder=3)
            ax1.annotate("", xy=(xlim_hi * 0.97, y), xytext=(hi_c, y),
                         arrowprops=dict(arrowstyle="-|>", color=col, lw=1.7, mutation_scale=9), zorder=4)
            ax1.scatter([est], [y], s=48, color=col, zorder=5)
        else:
            ax1.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                         markersize=6.8, elinewidth=2.0, capsize=0, zorder=4)
        ax1.text(1.045, y, txt, transform=ax1.get_yaxis_transform(),
                 va="center", ha="left", fontsize=7.25, color="#0f172a")

    ax1.set_xscale("log")
    ax1.set_xlim(xlim_lo, xlim_hi)
    ax1.set_xticks([0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 15.0])
    ax1.set_xticklabels(["0.1", "0.25", "0.5", "1.0", "2.0", "5.0", "15.0"], fontsize=8.1)
    ax1.set_yticks(ys1)
    ax1.set_yticklabels([r[0] for r in panel_a], fontsize=7.8, color="#0f172a")
    ax1.set_ylim(-0.65, len(panel_a) - 0.35)
    ax1.set_xlabel("Odds Ratio (95% CI, log scale) — Binary Clinical Outcomes", fontsize=8.6, fontweight="bold", labelpad=5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B
    ax2 = fig.add_subplot(gs[1])
    ys2 = np.arange(len(panel_b))[::-1]
    ax2.axvline(0.0, color="#64748b", linestyle="--", linewidth=1.0, zorder=1)
    for y, (lbl, est, lo, hi, txt, col) in zip(ys2, panel_b):
        ax2.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt="o", color=col,
                     markersize=6.8, elinewidth=2.0, capsize=0, zorder=4)
        ax2.text(1.045, y, txt, transform=ax2.get_yaxis_transform(),
                 va="center", ha="left", fontsize=7.25, color="#0f172a")

    ax2.set_xlim(-0.20, 2.55)
    ax2.set_xticks([0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    ax2.set_xticklabels(["0.0", "0.5", "1.0", "1.5", "2.0", "2.5"], fontsize=8.1)
    ax2.set_yticks(ys2)
    ax2.set_yticklabels([r[0] for r in panel_b], fontsize=7.8, color="#0f172a")
    ax2.set_ylim(-0.65, len(panel_b) - 0.35)
    ax2.set_xlabel("Effect Size β (SD Homocysteine per 1-SD Lower Vitamin B12 or Folate, 95% CI)", fontsize=8.6, fontweight="bold", labelpad=5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Study 3 (S3): Multi-Ancestry Cis-MR Forest Plot — Canonical Locus Order",
                 x=0.5, y=0.960, fontsize=11.0, fontweight="bold", color="#0f172a")
    legend_handles = [
        Line2D([0], [0], marker="o", color="#1b365d", lw=1.8, ms=6.2, label="EUR Primary / LD-Adjusted Track"),
        Line2D([0], [0], marker="o", color="#0f766e", lw=1.8, ms=6.2, label="SAS De Novo Track"),
        Line2D([0], [0], marker="o", color="#b91c1c", lw=1.8, ms=6.2, label="Discordant Coloc / Ascertainment Flag"),
        Line2D([0], [0], marker="o", color="#d97706", lw=1.8, ms=6.2, label="Stringent Sensitivity"),
        Line2D([0], [0], marker="o", color="#64748b", lw=1.8, ms=6.2, label="Null / Imprecise"),
    ]
    fig.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.50, 0.922),
               ncol=3, frameon=False, fontsize=7.7, columnspacing=1.5, handletextpad=0.5)
    fig.text(0.015, 0.022,
             "Note: Stable track IDs (S3-01 to S3-12) match manuscript text and tables; rows ordered canonically (UGT1A1 → MTHFR → CUBN → G6PD). *rs1801133 functional-sentinel exception (P = 1.01 × 10⁻⁵, F = 19.5).",
             fontsize=6.6, color="#475569")

    out = ROOT / "Study 3/High_Res_Figures_600DPI"
    save_pair(fig, out / "Figure_1_Study3_MultiAncestry_Forest_600dpi.png", out / "Figure_1_Study3_MultiAncestry_Forest_600dpi.tif")

if __name__ == "__main__":
    build_s2_fig1()
    build_s2_fig2()
    build_s2_fig4()
    build_s3_fig1()
