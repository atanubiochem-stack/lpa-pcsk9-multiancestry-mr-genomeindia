#!/usr/bin/env python3
"""
Regenerate corrected publication-grade figures (600 DPI PNG & TIF):
  1. Study 2 Figure 5 — Matched AN-Weighted Wahlund Enrichment (fixed: removes
     upward-biased double-sampled bootstrap CIs around W_obs where TYK2 8.22x fell
     below 8.80-25.79; improves legend color contrast).
  2. Study 3 Figure 5 — Matched AN-Weighted Wahlund Enrichment (same fix).
  3. Study 3 Figure 2 — Module C Non-Glycaemic Erythrocytic HbA1c Distortion
     (fixed: plots zero-UKB MAGIC_FG_EUR_NonUKB & MAGIC_FG_SAS_NonUKB /
     GenesHealth_RandGlucose_SAS instead of 100%-UKB PanUKBB_FG_EUR; explicitly
     labels exposure orientation, blank chrX G6PD cis-MCH panel, row 3 cohort,
     and clips ultra-wide CIs with arrowheads).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
from PIL import Image

ROOT = Path(r"C:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
WB_PATH = ROOT / "results/presubmission_audit/presubmission_wahlund_bootstrap_s1_s2_s3.tsv"
S3_MR_PATH = ROOT / "results/study3_arm1/study3_arm1_mr_results.csv"
S3_MAGIC_PATH = ROOT / "results/presubmission_audit/s3_erythrocytic_magic_triangulation.csv"


def save_png_and_tif(fig, png_path: Path, tif_path: Path, dpi: int = 600):
    png_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=dpi, facecolor="white", bbox_inches="tight", pad_inches=0.18)
    with Image.open(png_path) as im:
        im.convert("RGB").save(tif_path, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
    plt.close(fig)
    print(f"Saved {png_path.name} ({png_path.stat().st_size:,} B) + {tif_path.name} ({tif_path.stat().st_size:,} B)")


def fmt_p(p: float, k_zero_hint: bool = False) -> str:
    if p == 0.0 or k_zero_hint:
        return "P < 0.0005"
    if p < 0.01:
        return f"P = {p:.4f}"
    return f"P = {p:.4f}"


def make_wahlund_fig5(study_key: str, gene_order: list, title: str, png_out: Path, tif_out: Path):
    wb = pd.read_csv(WB_PATH, sep="\t")
    sub = wb[
        (wb["study"] == study_key)
        & (wb["entity_type"].str.contains("pLoF", na=False))
        & (wb["weighting_scheme"] == "an_weighted")
        & (wb["obs_ratio"].notna())
    ].copy()
    sub = sub.set_index("gene").loc[gene_order].reset_index()

    n = len(sub)
    fig, ax = plt.subplots(figsize=(10.2, max(4.2, 0.72 * n + 1.55)), dpi=150)

    col_sig = "#0F766E"     # deep teal
    col_ns = "#C2410C"      # burnt orange (clearly distinct from null grey!)
    col_null = "#64748B"    # cool slate grey
    col_null_bar = "#94A3B8"

    y_positions = np.arange(n)[::-1]
    x_min_vals, x_max_vals = [], []

    for y, row in zip(y_positions, sub.itertuples()):
        obs = float(row.obs_ratio)
        nmed = float(row.null_median)
        nlo = float(row.null_ci95_low)
        nhi = float(row.null_ci95_high)
        pval = float(row.p_empirical)
        is_sig = pval < 0.05
        col = col_sig if is_sig else col_ns

        # Observed fixed ratio (no upward-biased double-sampled bootstrap CI)
        ax.scatter([obs], [y + 0.14], s=110, color=col, edgecolor="white", linewidth=0.9, zorder=5)
        # Valid panmictic sampling null median & 95% interval
        ax.plot([nlo, nhi], [y - 0.16, y - 0.16], color=col_null_bar, linewidth=3.4, solid_capstyle="butt", zorder=3)
        ax.scatter([nmed], [y - 0.16], s=58, marker="D", color=col_null, edgecolor="white", linewidth=0.7, zorder=4)

        x_min_vals.extend([obs, nlo])
        x_max_vals.extend([obs, nhi])

        p_str = fmt_p(pval, k_zero_hint=(pval == 0.0))
        status = "Significant" if is_sig else "Inconclusive"
        label_txt = f"Obs {obs:.1f}× vs Null {nmed:.1f}× ({p_str}; {status})"
        ax.text(
            1.02, y, label_txt,
            transform=ax.get_yaxis_transform(),
            va="center", ha="left",
            fontsize=8.9,
            fontweight="bold" if is_sig else "normal",
            color="#0F172A" if is_sig else "#334155",
        )

    ax.set_xscale("log")
    lo_lim = min(x_min_vals) * 0.72
    hi_lim = max(x_max_vals) * 1.28
    ax.set_xlim(lo_lim, hi_lim)
    ax.set_ylim(-0.65, n - 0.35)
    ax.set_yticks(y_positions)
    ax.set_yticklabels(
        [f"{r.gene} ({int(r.n_callable_plofs_83)}/{int(r.n_total_plofs_9768)} callable)" for r in sub.itertuples()],
        fontsize=9.3, fontweight="bold", color="#0F172A"
    )
    ax.grid(axis="x", which="major", linestyle=":", color="#CBD5E1", linewidth=0.8, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#334155")
    ax.spines["bottom"].set_color("#334155")
    ax.set_xlabel("Matched AN-Weighted Wahlund Ratio (Log Scale; B = 2,000 Panmictic Null Draws)", fontsize=9.8, fontweight="bold", labelpad=8)
    ax.set_title(title, fontsize=11.0, fontweight="bold", loc="left", pad=30, color="#0F172A")

    h_sig = mlines.Line2D([], [], color=col_sig, marker="o", linestyle="None", markersize=8.5,
                          markeredgecolor="white", markeredgewidth=0.8, label="Observed $W_{obs}$ (P < 0.05 vs panmictic null)")
    h_ns = mlines.Line2D([], [], color=col_ns, marker="o", linestyle="None", markersize=8.5,
                         markeredgecolor="white", markeredgewidth=0.8, label="Observed $W_{obs}$ (inconclusive, P ≥ 0.05)")
    h_null = mlines.Line2D([], [], color=col_null, marker="D", linestyle="-", linewidth=3.0,
                           markersize=6.5, markeredgecolor="white", markeredgewidth=0.6,
                           label="Panmictic null median & 95% interval")
    ax.legend(
        handles=[h_sig, h_ns, h_null],
        loc="lower left", bbox_to_anchor=(-0.18, 1.01),
        ncol=3, frameon=False, fontsize=8.5, handletextpad=0.5, columnspacing=1.2
    )

    fig.text(
        0.01, -0.02,
        "Note: Fixed observed AN-weighted ratio (W_obs) is benchmarked against the B = 2,000 panmictic sampling null (seed 42; 19,372 callable chromosomes).\n"
        "Double-sampled unconditional binomial percentile CIs around W_obs are omitted because finite-sample variance inflates resampled E_w[q²] above W_obs (Jensen's inequality).",
        fontsize=7.3, color="#475569", ha="left", va="top"
    )
    plt.subplots_adjust(right=0.61, left=0.22, top=0.83, bottom=0.14)
    save_png_and_tif(fig, png_out, tif_out, dpi=600)


def make_study3_fig2(png_out: Path, tif_out: Path):
    s3m = pd.read_csv(S3_MR_PATH)
    s3t = pd.read_csv(S3_MAGIC_PATH)

    # Primary r2<0.001 non-FG rows from study3_arm1_mr_results.csv
    base = s3m[
        (s3m["target"].isin(["TMPRSS6", "HFE", "G6PD"]))
        & (s3m["ld_setting"] == "r2_0.001")
        & (s3m["source_mode"].isin(["EUR_discovery", "SAS_de_novo", "EUR_projected_in_SAS"]))
        & (s3m["method"].str.contains("Wald|Inverse variance weighted", case=False))
        & (s3m["outcome"].isin(["HbA1c", "HbA1c_UKB", "MCH", "MCV", "Ferritin", "T2D"]))
    ].copy()
    base["ci_lo"] = base["beta_mimic"] - 1.96 * base["se"]
    base["ci_hi"] = base["beta_mimic"] + 1.96 * base["se"]

    # Map clean y labels
    def map_label(row):
        ol = str(row["outcome_label"])
        if ol == "Type 2 Diabetes":
            return "Type 2 Diabetes (UKB SAS)"
        return ol
    base["y_lbl"] = base.apply(map_label, axis=1)
    base["panel"] = np.where(
        base["comparison_key"].str.contains("MCH"),
        "Cis-MCH Instrument (per 1-SD higher MCH)",
        "Cis-HbA1c Instrument (per 1-SD lower HbA1c)"
    )

    # Build ZERO-UKB Glucose rows from s3_erythrocytic_magic_triangulation.csv!
    # Also note SAS G6PD has no MAGIC/GH glucose; use SAS_PanUKBB_FG_GRCh38 with explicit note?
    # Wait: keep strictly zero-UKB MAGIC FG (EUR & SAS) + GH Random Glucose (SAS de novo)!
    glu_specs = [
        # (target, panel, source_mode, track_id, nsnp, outcome)
        ("G6PD",    "Cis-HbA1c Instrument (per 1-SD lower HbA1c)", "EUR_discovery",        "G6PD_EUR_HbA1c_MAGIC_tag", 1, "MAGIC_FG_EUR_NonUKB"),
        ("HFE",     "Cis-HbA1c Instrument (per 1-SD lower HbA1c)", "EUR_discovery",        "HFE_EUR_HbA1c",            8, "MAGIC_FG_EUR_NonUKB"),
        ("HFE",     "Cis-HbA1c Instrument (per 1-SD lower HbA1c)", "EUR_projected_in_SAS", "HFE_EUR_HbA1c",            2, "MAGIC_FG_SAS_NonUKB"),
        ("TMPRSS6", "Cis-HbA1c Instrument (per 1-SD lower HbA1c)", "EUR_discovery",        "TMPRSS6_EUR_HbA1c",        1, "MAGIC_FG_EUR_NonUKB"),
        ("TMPRSS6", "Cis-HbA1c Instrument (per 1-SD lower HbA1c)", "EUR_projected_in_SAS", "TMPRSS6_EUR_HbA1c",        1, "MAGIC_FG_SAS_NonUKB"),
        ("HFE",     "Cis-MCH Instrument (per 1-SD higher MCH)",    "EUR_discovery",        "HFE_EUR_MCH",              9, "MAGIC_FG_EUR_NonUKB"),
        ("HFE",     "Cis-MCH Instrument (per 1-SD higher MCH)",    "EUR_projected_in_SAS", "HFE_EUR_MCH",              4, "MAGIC_FG_SAS_NonUKB"),
        ("HFE",     "Cis-MCH Instrument (per 1-SD higher MCH)",    "SAS_de_novo",          "HFE_SAS_GH_MCH",           1, "GenesHealth_RandGlucose_SAS"),
        ("TMPRSS6", "Cis-MCH Instrument (per 1-SD higher MCH)",    "EUR_discovery",        "TMPRSS6_EUR_MCH",          3, "MAGIC_FG_EUR_NonUKB"),
        ("TMPRSS6", "Cis-MCH Instrument (per 1-SD higher MCH)",    "EUR_projected_in_SAS", "TMPRSS6_EUR_MCH",          3, "MAGIC_FG_SAS_NonUKB"),
        ("TMPRSS6", "Cis-MCH Instrument (per 1-SD higher MCH)",    "SAS_de_novo",          "TMPRSS6_SAS_GH_MCH",       1, "GenesHealth_RandGlucose_SAS"),
    ]
    glu_rows = []
    for tgt, pan, smode, tid, nsnp, outc in glu_specs:
        hit = s3t[(s3t["track_id"] == tid) & (s3t["nsnp"] == nsnp) & (s3t["outcome"] == outc) & (s3t["source_mode"] == smode)]
        if len(hit) == 0:
            raise RuntimeError(f"Missing triangulation row: {tgt} {tid} {nsnp} {outc} {smode}")
        r = hit.iloc[0]
        glu_rows.append({
            "target": tgt, "panel": pan, "source_mode": smode,
            "y_lbl": "Glucose (MAGIC FG / GH Rnd)*",
            "beta_mimic": float(r["beta_mimic"]),
            "ci_lo": float(r["ci_low"]),
            "ci_hi": float(r["ci_high"]),
        })
    # Also include G6PD SAS de novo Pan-UKBB FG clearly in its own row? Or keep label explicit:
    g6_sas_fg = s3m[(s3m["track_id"] == "G6PD_SAS_HbA1c") & (s3m["outcome"] == "FG")].iloc[0]
    glu_rows.append({
        "target": "G6PD",
        "panel": "Cis-HbA1c Instrument (per 1-SD lower HbA1c)",
        "source_mode": "SAS_de_novo",
        "y_lbl": "Glucose (UKB SAS FG)",
        "beta_mimic": float(g6_sas_fg["beta_mimic"]),
        "ci_lo": float(g6_sas_fg["beta_mimic"] - 1.96 * g6_sas_fg["se"]),
        "ci_hi": float(g6_sas_fg["beta_mimic"] + 1.96 * g6_sas_fg["se"]),
    })

    df = pd.concat([
        base[["target", "panel", "source_mode", "y_lbl", "beta_mimic", "ci_lo", "ci_hi"]],
        pd.DataFrame(glu_rows)
    ], ignore_index=True)

    y_order_all = [
        "Glucose (UKB SAS FG)",
        "Glucose (MAGIC FG / GH Rnd)*",
        "Ferritin (GH SAS N=38k)",
        "HbA1c (GH SAS N=38k)",
        "HbA1c (UKB EUR)",
        "HbA1c (UKB SAS)",
        "MCH (GH SAS N=38k)",
        "MCH (UKB EUR)",
        "MCH (UKB SAS)",
        "MCV (GH SAS N=38k)",
        "MCV (UKB EUR)",
        "MCV (UKB SAS)",
        "Type 2 Diabetes (UKB SAS)",
        "Type 2 Diabetes (FinnGen)",
        "Type 2 Diabetes (UKB EUR)"
    ]
    # Keep only rows that exist per target
    targets = ["G6PD", "HFE", "TMPRSS6"]
    panels = [
        "Cis-HbA1c Instrument (per 1-SD lower HbA1c)",
        "Cis-MCH Instrument (per 1-SD higher MCH)",
    ]
    track_styles = {
        "EUR_discovery":        ("EUR Discovery",        "#1B4F72", "o",  0.19),
        "EUR_projected_in_SAS": ("EUR projected in SAS", "#117A65", "^",  0.00),
        "SAS_de_novo":          ("SAS De Novo",          "#D35400", "s", -0.19),
    }

    # Consistent per-column x-limits with clipping & arrowheads for extreme sparse SAS CIs
    col_xlims = {
        panels[0]: (-2.9, 3.1),
        panels[1]: (-1.05, 1.45),
    }

    fig, axes = plt.subplots(3, 2, figsize=(12.2, 8.2), sharey="row", sharex="col", dpi=150,
                             gridspec_kw={"wspace": 0.04, "hspace": 0.08, "height_ratios": [1, 1.15, 1.15]})

    for ri, tgt in enumerate(targets):
        sub_t = df[df["target"] == tgt]
        present_y = [lbl for lbl in y_order_all if lbl in set(sub_t["y_lbl"])]
        # Match original ordering (Glucose at bottom, T2D at top)
        y_map = {lbl: yi for yi, lbl in enumerate(present_y)}

        for ci, pan in enumerate(panels):
            ax = axes[ri, ci]
            xlo_lim, xhi_lim = col_xlims[pan]
            ax.axvline(0, color="#64748B", linestyle="--", linewidth=1.0, zorder=1)
            ax.grid(axis="x", color="#E2E8F0", linewidth=0.7, zorder=0)
            ax.grid(axis="y", color="#F1F5F9", linewidth=0.6, zorder=0)

            sub_p = sub_t[sub_t["panel"] == pan]
            if len(sub_p) == 0:
                ax.text(
                    0.5, 0.5, "No chrX cis-MCH instrument\n(G6PD evaluated via cis-HbA1c only)",
                    transform=ax.transAxes, ha="center", va="center",
                    fontsize=8.6, color="#64748B", style="italic",
                    bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.8)
                )
            else:
                for row in sub_p.itertuples():
                    lbl_t, col, mk, dy = track_styles[row.source_mode]
                    yy = y_map[row.y_lbl] + dy
                    lo_clip = max(row.ci_lo, xlo_lim + 0.04 * (xhi_lim - xlo_lim))
                    hi_clip = min(row.ci_hi, xhi_lim - 0.04 * (xhi_lim - xlo_lim))
                    left_clipped = row.ci_lo < xlo_lim + 0.02 * (xhi_lim - xlo_lim)
                    right_clipped = row.ci_hi > xhi_lim - 0.02 * (xhi_lim - xlo_lim)

                    ax.plot([lo_clip, hi_clip], [yy, yy], color=col, linewidth=1.55, zorder=3)
                    # Caps on unclipped ends, arrowheads on clipped ends
                    cap = 0.13
                    if not left_clipped:
                        ax.plot([lo_clip, lo_clip], [yy - cap, yy + cap], color=col, linewidth=1.2, zorder=3)
                    else:
                        ax.annotate("", xy=(xlo_lim + 0.01 * (xhi_lim - xlo_lim), yy), xytext=(lo_clip + 0.06, yy),
                                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2, mutation_scale=8))
                    if not right_clipped:
                        ax.plot([hi_clip, hi_clip], [yy - cap, yy + cap], color=col, linewidth=1.2, zorder=3)
                    else:
                        ax.annotate("", xy=(xhi_lim - 0.01 * (xhi_lim - xlo_lim), yy), xytext=(hi_clip - 0.06, yy),
                                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2, mutation_scale=8))

                    if xlo_lim <= row.beta_mimic <= xhi_lim:
                        ax.scatter([row.beta_mimic], [yy], color=col, marker=mk, s=34, zorder=4, edgecolor="white", linewidth=0.35)

            ax.set_xlim(xlo_lim, xhi_lim)
            ax.set_ylim(-0.6, len(present_y) - 0.4)
            ax.set_yticks(list(range(len(present_y))))
            if ci == 0:
                ax.set_yticklabels(present_y, fontsize=8.0, color="#1E293B")
            else:
                ax.tick_params(axis="y", length=0)
            if ri == 0:
                ax.set_title(pan, fontsize=9.5, fontweight="bold", pad=7,
                             color="#0F172A",
                             bbox=dict(boxstyle="square,pad=0.3", facecolor="#EAEDED", edgecolor="#94A3B8", linewidth=0.7))
            if ci == 1:
                ax.text(1.022, 0.5, tgt, transform=ax.transAxes, rotation=270,
                        ha="left", va="center", fontsize=9.6, fontweight="bold", color="#0F172A",
                        bbox=dict(boxstyle="square,pad=0.32", facecolor="#EAEDED", edgecolor="#94A3B8", linewidth=0.7))
            if ri == 2:
                ax.set_xlabel("Causal Effect (β / log-OR, 95% CI)", fontsize=9.2, fontweight="bold", labelpad=5)
            ax.tick_params(axis="x", labelsize=8.2)
            for sp in ax.spines.values():
                sp.set_color("#475569")
                sp.set_linewidth(0.8)

    # Legend
    handles = [
        mlines.Line2D([], [], color=c, marker=m, linestyle="-", linewidth=1.6, markersize=6.5, label=l)
        for l, c, m, _ in track_styles.values()
    ]
    fig.legend(handles=handles,
               loc="lower center", bbox_to_anchor=(0.56, 0.048), ncol=3, frameon=False, fontsize=8.6)

    fig.suptitle(
        "Non-Glycaemic Erythrocytic Distortion of HbA1c Across TMPRSS6, HFE, and G6PD",
        fontsize=11.8, fontweight="bold", y=0.985, color="#0F172A"
    )
    fig.text(
        0.56, 0.945,
        "Strong shifts in MCH/MCV & HbA1c with no clear zero-UKB MAGIC Fasting Glucose or Genes & Health Random Glucose shift",
        ha="center", fontsize=9.4, color="#334155"
    )
    fig.text(
        0.01, 0.004,
        "*Zero-UKB MAGIC FG (EUR & SAS) is in mmol/L; Genes & Health Random Glucose (SAS De Novo MCH) and all other continuous traits are in 1-SD rank-INT units. "
        "Note: 100%-UKB-overlapping Pan-UKBB EUR FG (not plotted) showed negative shifts\n(G6PD β = −0.417, P = 6.58×10⁻⁴; TMPRSS6 −0.085; HFE −0.067), "
        "whereas zero-UKB MAGIC EUR FG was null (G6PD β = +0.009, P = 0.941). Arrows indicate CIs clipped at axis limits (e.g., G6PD EUR→SAS T2D lower bound −4.71).",
        fontsize=7.2, color="#475569", ha="left", va="bottom"
    )
    plt.subplots_adjust(left=0.205, right=0.945, top=0.90, bottom=0.155)
    save_png_and_tif(fig, png_out, tif_out, dpi=600)


if __name__ == "__main__":
    make_wahlund_fig5(
        "Study_2",
        ["GIPR", "TMPRSS6", "HFE", "IL6R", "SLC5A2", "HSD17B13", "TYK2"],
        "Calibrated AN-Weighted Wahlund Enrichment Across Study 2 Drug-Target Loci",
        ROOT / "Study 2/High_Res_Figures_600DPI/Figure_5_Study2_pLoF_Wahlund_Bootstrap_600dpi.png",
        ROOT / "Study 2/High_Res_Figures_600DPI/Figure_5_Study2_pLoF_Wahlund_Bootstrap_600dpi.tif",
    )
    make_wahlund_fig5(
        "Study_3",
        ["CUBN", "TMPRSS6", "HFE", "UGT1A1", "MTHFR", "TCN2"],
        "Calibrated AN-Weighted Wahlund Enrichment Across Study 3 Biochemical & Nutritional Loci",
        ROOT / "Study 3/High_Res_Figures_600DPI/Figure_5_Study3_pLoF_Wahlund_Bootstrap_600dpi.png",
        ROOT / "Study 3/High_Res_Figures_600DPI/Figure_5_Study3_pLoF_Wahlund_Bootstrap_600dpi.tif",
    )
    make_study3_fig2(
        ROOT / "Study 3/High_Res_Figures_600DPI/Figure_2_Study3_HbA1c_Bias_Unmasking_600dpi.png",
        ROOT / "Study 3/High_Res_Figures_600DPI/Figure_2_Study3_HbA1c_Bias_Unmasking_600dpi.tif",
    )
