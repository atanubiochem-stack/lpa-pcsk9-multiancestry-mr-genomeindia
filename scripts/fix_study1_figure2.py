"""Regenerate Study 1 Figure 2 (600 DPI PNG + LZW TIF) with all 8 variants plotted accurately.

Fixes the two defects flagged in Soumyajit Comment #2:
  1. Adds the previously missing LPA coloc lead rs118039278 (EUR 0.0806, GI 0.0082) as a
     distinct gold diamond so its 9.8x attenuation arrow anchors directly to the marker.
  2. Removes overlapping labels by placing a clean zoomed inset (Panel A) showing all five
     low-frequency / India-rare cis-variants with exact non-crossing leader arrows and rsIDs.

All values are read directly from verified raw TSVs.
"""
from pathlib import Path
import shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, ConnectionPatch
from PIL import Image

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
BACKUP_DIR = Path(r"C:\Users\Dr. Atanu Dutta\.gemini\antigravity\brain\e58648f4-b7f5-48a8-ba11-060f85e878d2\scratch\backups_before_fig2")
BACKUP_DIR.mkdir(parents=True, exist_ok=True)

OUT_DIR = ROOT / "Study 1" / "High_Res_Figures_600DPI"
PNG_OUT = OUT_DIR / "Figure_2_GenomeIndia_Translational_Audit_600dpi.png"
TIF_OUT = OUT_DIR / "Figure_2_GenomeIndia_Translational_Audit_600dpi.tif"

for p in (PNG_OUT, TIF_OUT):
    dst = BACKUP_DIR / p.name
    if p.exists() and not dst.exists():
        shutil.copy2(p, dst)

# Load verified data
inst = pd.read_csv(ROOT / "results/arm2_genomeindia/arm2_instrument_af_audit.tsv", sep="\t")
cs = pd.read_csv(ROOT / "results/arm2_genomeindia/arm2_credible_set_af_audit.tsv", sep="\t")
coloc_only = cs[~cs["snp"].isin(inst["snp"])].drop_duplicates(subset=["gene", "snp"]).copy()
plof_lpa = pd.read_csv(ROOT / "results/presubmission_audit/s1_lpa_plof_sensitivity.tsv", sep="\t")
plof_all = pd.read_csv(ROOT / "results/arm2_genomeindia/arm2_plof_burden_summary.tsv", sep="\t")

assert len(inst[inst["gene"] == "LPA"]) == 4
assert len(inst[inst["gene"] == "PCSK9"]) == 3
assert list(coloc_only["snp"]) == ["rs118039278"]

def get_xy(df, snp):
    r = df[df["snp"] == snp].iloc[0]
    return float(r["eaf_eur"]), float(r["eaf_gi"])

lpa_all24 = float(plof_lpa.loc[plof_lpa["subset"] == "LPA_all_24_HC_pLoF", "hwe_carriers_per_100k"].iloc[0])
lpa_uniq23 = float(plof_lpa.loc[plof_lpa["subset"] == "LPA_unique_exon_23_HC_pLoF_excl_Ex16_KIV2boundary", "hwe_carriers_per_100k"].iloc[0])
lpa_call15 = float(plof_lpa.loc[plof_lpa["subset"] == "LPA_in_83subpop_15_HC_pLoF", "hwe_carriers_per_100k"].iloc[0])
pcsk9_all3 = float(plof_all.loc[plof_all["gene"] == "PCSK9", "carriers_per_100k"].iloc[0])

# Print sanity ratios
for snp, df in [("rs118039278", coloc_only), ("rs11591147", inst)]:
    ex, gy = get_xy(df, snp)
    print(f"{snp}: EUR={ex:.6f}, GI={gy:.6f}, ratio={ex/gy:.2f}x")

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.9,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
})

# Exact figure aspect ratio matching existing Study 1 Main Manuscript embedding (5590 x 2519 => 2.219)
FIG_W, FIG_H = 5590 / 600, 2519 / 600
fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=600, facecolor="white")
gs = fig.add_gridspec(1, 2, width_ratios=[1.18, 0.92], left=0.068, right=0.975, bottom=0.145, top=0.895, wspace=0.22)

C_LPA = "#1b365d"
C_COLOC = "#f59e0b"
C_PCSK9 = "#c2410c"
C_TEAL = "#0f766e"
C_BLUE = "#2563eb"
C_LINE = "#94a3b8"
C_ARROW = "#475569"

# ------------------------------------------------------------------
# Panel A: EUR vs. GenomeIndia Cis-Variant Frequencies (all 8 SNPs)
# ------------------------------------------------------------------
ax = fig.add_subplot(gs[0, 0])
ax.plot([0, 0.72], [0, 0.72], linestyle="--", color=C_LINE, linewidth=1.0, zorder=1)

lpa_inst = inst[inst["gene"] == "LPA"]
pcsk9_inst = inst[inst["gene"] == "PCSK9"]

ax.scatter(
    lpa_inst["eaf_eur"], lpa_inst["eaf_gi"],
    s=46, marker="o", color=C_LPA, edgecolors="white", linewidth=0.55,
    label="LPA cis-MR instruments (n=4)", zorder=4,
)
ax.scatter(
    pcsk9_inst["eaf_eur"], pcsk9_inst["eaf_gi"],
    s=42, marker="s", color=C_PCSK9, edgecolors="white", linewidth=0.55,
    label="PCSK9 cis-MR instruments (n=3)", zorder=5,
)
ax.scatter(
    coloc_only["eaf_eur"], coloc_only["eaf_gi"],
    s=60, marker="D", color=C_COLOC, edgecolors="#1e293b", linewidth=0.7,
    label="LPA coloc lead (rs118039278)", zorder=6,
)

# Label the 3 upper/common variants cleanly on main Panel A
main_labels = [
    ("PCSK9 rs472495", get_xy(inst, "rs472495"), (0.575, 0.560), "right", "top", C_PCSK9),
    ("LPA rs62439764", get_xy(inst, "rs62439764"), (0.535, 0.455), "center", "bottom", C_LPA),
    ("LPA rs1247513", get_xy(inst, "rs1247513"), (0.185, 0.295), "center", "bottom", C_LPA),
]
for txt, xy, xytext, ha, va, col in main_labels:
    ax.annotate(
        txt, xy=xy, xytext=xytext,
        fontsize=6.4, fontweight="bold", color="#0f172a", ha=ha, va=va,
        arrowprops=dict(arrowstyle="-|>", color=C_ARROW, lw=0.7, shrinkA=1.5, shrinkB=4.5, mutation_scale=7),
        zorder=7,
    )

# Dashed zoom rectangle around low-frequency cluster (x: -0.008..0.095, y: -0.015..0.088)
zx0, zx1, zy0, zy1 = -0.007, 0.095, -0.014, 0.087
rect = Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0,
                 fill=False, edgecolor="#475569", linestyle=":", linewidth=0.95, zorder=2)
ax.add_patch(rect)

ax.set_xlim(-0.025, 0.72)
ax.set_ylim(-0.035, 0.72)
ax.set_xticks(np.arange(0.0, 0.71, 0.1))
ax.set_yticks(np.arange(0.0, 0.71, 0.1))
ax.tick_params(labelsize=7.5)
ax.set_xlabel("European Reference Allele Frequency (EUR)", fontsize=8.3, fontweight="bold", labelpad=5)
ax.set_ylabel("GenomeIndia Allele Frequency (N = 9,768)", fontsize=8.3, fontweight="bold", labelpad=5)
ax.set_title("A. EUR vs. GenomeIndia Cis-Variant Frequencies", fontsize=9.2, fontweight="bold", loc="left", pad=7)
ax.legend(loc="upper left", fontsize=6.4, frameon=True, facecolor="white", edgecolor="#cbd5e1",
          borderpad=0.45, handletextpad=0.4, labelspacing=0.35)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# Zoomed inset in the clean lower-right quadrant of Panel A
axin = ax.inset_axes([0.415, 0.055, 0.565, 0.405])
axin.set_facecolor("#f8fafc")
axin.plot([0, 0.092], [0, 0.092], linestyle="--", color=C_LINE, linewidth=0.8, zorder=1)

axin.scatter(
    lpa_inst["eaf_eur"], lpa_inst["eaf_gi"],
    s=46, marker="o", color=C_LPA, edgecolors="white", linewidth=0.6, zorder=4,
)
axin.scatter(
    pcsk9_inst["eaf_eur"], pcsk9_inst["eaf_gi"],
    s=44, marker="s", color=C_PCSK9, edgecolors="white", linewidth=0.6, zorder=5,
)
axin.scatter(
    coloc_only["eaf_eur"], coloc_only["eaf_gi"],
    s=62, marker="D", color=C_COLOC, edgecolors="#1e293b", linewidth=0.75, zorder=6,
)

# Careful zero-overlap, zero-crossing labels inside inset
inset_labels = [
    ("PCSK9 rs7525503", get_xy(inst, "rs7525503"), (0.032, 0.074), "left", "center", 5.6),
    ("LPA rs73022401", get_xy(inst, "rs73022401"), (0.000, 0.043), "left", "center", 5.6),
    ("LPA rs118133674", get_xy(inst, "rs118133674"), (0.031, 0.050), "left", "center", 5.6),
    ("PCSK9 rs11591147\n(MR & coloc; 43× lower)", get_xy(inst, "rs11591147"), (0.030, 0.017), "left", "center", 5.3),
    ("LPA rs118039278\n(coloc; 9.8× lower)", get_xy(coloc_only, "rs118039278"), (0.094, 0.032), "right", "bottom", 5.3),
]
for txt, xy, xytext, ha, va, fs in inset_labels:
    axin.annotate(
        txt, xy=xy, xytext=xytext,
        fontsize=fs, fontweight="bold" if "lower" in txt else "normal", color="#0f172a",
        ha=ha, va=va, linespacing=1.15,
        arrowprops=dict(arrowstyle="-|>", color=C_ARROW, lw=0.65, shrinkA=1.2, shrinkB=4.2, mutation_scale=6.5),
        zorder=7,
    )

axin.set_xlim(-0.004, 0.097)
axin.set_ylim(-0.008, 0.089)
axin.set_xticks([0.00, 0.02, 0.04, 0.06, 0.08])
axin.set_yticks([0.00, 0.02, 0.04, 0.06, 0.08])
axin.tick_params(labelsize=5.9, pad=1.8, length=2.5)
axin.set_title("Low-frequency cluster (zoom)", fontsize=6.3, fontweight="bold", color="#334155", pad=2.5)
for sp in axin.spines.values():
    sp.set_edgecolor("#475569")
    sp.set_linewidth(0.8)

# Subtle dashed connector lines from zoom box corner to inset left edge
for (bx, by), (ix, iy) in [((zx1, zy1), (0.0, 1.0)), ((zx1, zy0), (0.0, 0.0))]:
    con = ConnectionPatch(
        xyA=(bx, by), coordsA=ax.transData,
        xyB=(ix, iy), coordsB=axin.transAxes,
        color="#94a3b8", linestyle=":", linewidth=0.75, zorder=0,
    )
    ax.add_artist(con)

# ------------------------------------------------------------------
# Panel B: GenomeIndia pLoF Carrier Burden & KIV-2 QC
# ------------------------------------------------------------------
ax2 = fig.add_subplot(gs[0, 1])
labels = [
    "LPA All\n24 HC pLoFs",
    "LPA Unique-Exon\n23 HC pLoFs\n(excl. KIV-2 Ex16)",
    "LPA Callable\n15 HC pLoFs\n(83-subpop)",
    "PCSK9 All\n3 HC pLoFs",
]
vals = [lpa_all24, lpa_uniq23, lpa_call15, pcsk9_all3]
colors = [C_LPA, C_TEAL, C_BLUE, C_PCSK9]

bars = ax2.bar(np.arange(len(vals)), vals, width=0.60, color=colors, edgecolor="none", zorder=3)
for b, v in zip(bars, vals):
    ax2.text(
        b.get_x() + b.get_width() / 2, v + 190,
        f"{int(round(v)):,}",
        ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#0f172a",
    )

ax2.set_xticks(np.arange(len(labels)))
ax2.set_xticklabels(labels, fontsize=6.7, color="#1e293b")
ax2.set_ylim(0, 8250)
ax2.set_yticks(np.arange(0, 8001, 1000))
ax2.tick_params(axis="y", labelsize=7.5)
ax2.yaxis.grid(True, linestyle="-", color="#e2e8f0", linewidth=0.55, zorder=0)
ax2.set_ylabel("Model-Projected Carrier Rate (per 100,000)", fontsize=8.3, fontweight="bold", labelpad=5)
ax2.set_title("B. GenomeIndia pLoF Carrier Burden & KIV-2 QC", fontsize=8.8, fontweight="bold", loc="left", pad=7)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)

fig.savefig(PNG_OUT, dpi=600, facecolor="white")
plt.close(fig)

# Save exact LZW-compressed 600 DPI TIFF from the PNG
im = Image.open(PNG_OUT)
print(f"Saved PNG: {PNG_OUT.name} | size={im.size} | aspect={im.size[0]/im.size[1]:.4f}")
im.save(TIF_OUT, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
print(f"Saved TIF: {TIF_OUT.name} | bytes={TIF_OUT.stat().st_size}")
