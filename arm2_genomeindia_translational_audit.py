#!/usr/bin/env python3
"""
Arm 2: GenomeIndia Translational & Targetability Audit Pipeline
================================================================
Ingests Arm 1 outputs:
  - results/arm1_mr/arm1_instruments_for_genomeindia.tsv
  - results/arm1_mr/arm1_coloc_credible_sets_for_genomeindia.tsv

Cross-references against:
  1. GenomeIndia 9768GI_SummaryStats (GRCh38 headerless per-chr TSVs:
     CHROM, POS, ID, REF, ALT, AF; N = 9,768 WGS -> AN = 19,536).
  2. Optional gnomAD v4 sites TSV (NFE & SAS allele frequencies).
  3. Optional VEP + LOFTEE annotated GenomeIndia gene extract for pLoF burden.

Outputs (results/arm2_genomeindia/):
  - arm2_instrument_af_audit.tsv         (effect-allele-aligned AF, Fst, R^2 ratio)
  - arm2_credible_set_af_audit.tsv       (coloc 95% credible-set transferability)
  - arm2_plof_burden_summary.tsv         (cumulative pLoF carrier & homozygote rates)
  - arm2_genomeindia_af_comparison.pdf   (Figure 4: EUR vs GenomeIndia AF plot)
"""

from __future__ import annotations

import gzip
import math
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================
CONFIG: Dict[str, object] = {
    # Inputs from Arm 1
    "arm1_instruments_tsv": Path("results/arm1_mr/arm1_instruments_for_genomeindia.tsv"),
    "arm1_credible_sets_tsv": Path("results/arm1_mr/arm1_coloc_credible_sets_for_genomeindia.tsv"),

    # GenomeIndia 9768GI_SummaryStats directory (extracted from 9768GI_SummaryStats.tar.gz)
    # Expected per-chromosome files matching e.g. chr6*.tsv(.gz) or 6*.tsv(.gz)
    "genomeindia_dir": Path("9768GI_SummaryStats"),
    "genomeindia_n": 9768,

    # Optional gnomAD v4 reference TSV (columns: chr, pos_grch38, ref, alt, af_nfe, af_sas)
    "gnomad_tsv": Path("data/gnomad/gnomad_v4_lpa_pcsk9_grch38.tsv.gz"),

    # Optional VEP+LOFTEE annotated GenomeIndia variants for pLoF burden
    # Columns: gene, chr, pos_grch38, ref, alt, af_gi, consequence, loftee_hc
    "genomeindia_vep_tsv": Path("data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz"),

    # GRCh38 gene boundaries for locus extraction
    "gene_loci": {
        "LPA": {"chr": "6", "start": 160_531_482, "end": 160_664_275},
        "PCSK9": {"chr": "1", "start": 55_039_447, "end": 55_064_852},
    },

    # Output directory
    "out_dir": Path("results/arm2_genomeindia"),
}


# ==============================================================================
# 2. HELPERS: CHROMOSOME NORMALIZATION & GENOMEINDIA STREAMING LOOKUP
# ==============================================================================
def norm_chr(val: object) -> str:
    """Normalize chromosome string to bare number (e.g. 'chr6' -> '6')."""
    s = str(val).strip()
    return s[3:] if s.lower().startswith("chr") else s


def find_gi_chr_file(gi_dir: Path, chrom: str) -> Optional[Path]:
    """Locate the per-chromosome GenomeIndia summary TSV(.gz) for a chromosome."""
    if not gi_dir.exists():
        return None
    patterns = [
        f"chr{chrom}.tsv.gz",
        f"chr{chrom}.tsv",
        f"chr{chrom}_*.tsv.gz",
        f"chr{chrom}_*.tsv",
        f"{chrom}.tsv.gz",
        f"{chrom}.tsv",
        f"*chr{chrom}*.tsv*",
    ]
    for pat in patterns:
        matches = sorted(gi_dir.glob(pat))
        if matches:
            return matches[0]
    return None


def open_text(path: Path):
    """Open plain text or gzipped file transparently."""
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path, "r")


def query_genomeindia_positions(
    gi_dir: Path,
    positions_by_chr: Dict[str, set],
) -> pd.DataFrame:
    """
    Stream per-chromosome 9768GI_SummaryStats TSV files (CHROM, POS, ID, REF, ALT, AF)
    and extract only rows matching requested (chr, pos_grch38) coordinates.
    """
    records: List[Dict[str, object]] = []
    an_approx = 2 * int(CONFIG["genomeindia_n"])

    for chrom, target_positions in positions_by_chr.items():
        chr_file = find_gi_chr_file(gi_dir, chrom)
        if chr_file is None:
            print(f"[WARN] GenomeIndia file for chr{chrom} not found in {gi_dir}")
            continue

        print(f"[INFO] Scanning {chr_file.name} for {len(target_positions)} target positions...")
        with open_text(chr_file) as fh:
            for line in fh:
                if not line or line.startswith("#") or line.startswith("CHROM"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                pos = int(parts[1])
                if pos not in target_positions:
                    continue
                ref = parts[3].upper()
                alt = parts[4].upper()
                try:
                    af_alt = float(parts[5])
                except ValueError:
                    continue
                records.append(
                    {
                        "chr": norm_chr(parts[0]),
                        "pos_grch38": pos,
                        "gi_id": parts[2],
                        "gi_ref": ref,
                        "gi_alt": alt,
                        "gi_af_alt": af_alt,
                        "gi_ac_approx": round(af_alt * an_approx),
                        "gi_an_approx": an_approx,
                    }
                )

    if not records:
        return pd.DataFrame(
            columns=["chr", "pos_grch38", "gi_id", "gi_ref", "gi_alt", "gi_af_alt", "gi_ac_approx", "gi_an_approx"]
        )
    return pd.DataFrame(records)


# ==============================================================================
# 3. ALLELE-ALIGNED HARMONISATION & DIVERGENCE METRICS
# ==============================================================================
def hudson_fst_single_site(p1: float, p2: float) -> float:
    """Compute single-site Hudson-style Fst between two population allele frequencies."""
    if pd.isna(p1) or pd.isna(p2):
        return np.nan
    denom = p1 * (1.0 - p2) + p2 * (1.0 - p1)
    if denom <= 0.0:
        return 0.0
    return max(0.0, ((p1 - p2) ** 2) / denom)


def classify_transferability(maf_eur: float, maf_gi: float) -> str:
    """Categorize cross-ancestry informativity of a causal instrument in India."""
    if pd.isna(maf_gi) or maf_gi == 0.0:
        return "Monomorphic / Absent in GenomeIndia"
    if maf_eur >= 0.05 and maf_gi < 0.01:
        return "EUR-common / India-rare (MAF < 1%)"
    if maf_eur < 0.01 and maf_gi >= 0.05:
        return "India-enriched (MAF >= 5%)"
    if maf_eur >= 0.05 and maf_gi >= 0.05:
        return "Common in both EUR & GenomeIndia"
    return "Low-frequency (1% - 5%)"


def align_and_audit_variants(
    arm1_df: pd.DataFrame,
    gi_df: pd.DataFrame,
    gnomad_df: Optional[pd.DataFrame] = None,
) -> pd.DataFrame:
    """
    Align GenomeIndia (and optional gnomAD) alternate allele frequencies to Arm 1's
    effect_allele, then compute AF shifts, Fst, and expected variance explained (R^2).
    """
    df = arm1_df.copy()
    df["chr"] = df["chr"].map(norm_chr)
    df["pos_grch38"] = df["pos_grch38"].astype(int)
    df["effect_allele"] = df["effect_allele"].str.upper()
    df["other_allele"] = df["other_allele"].str.upper()

    # Merge by chromosome and GRCh38 position, then orient strictly by alleles
    merged = df.merge(gi_df, on=["chr", "pos_grch38"], how="left")

    def orient_gi_eaf(row) -> float:
        if pd.isna(row.get("gi_af_alt")):
            return 0.0  # Absent from 9,768 WGS callset (treated as AF = 0 if covered)
        ea, oa = row["effect_allele"], row["other_allele"]
        ref, alt = row["gi_ref"], row["gi_alt"]
        if ea == alt and oa == ref:
            return float(row["gi_af_alt"])
        if ea == ref and oa == alt:
            return 1.0 - float(row["gi_af_alt"])
        return np.nan

    merged["eaf_gi"] = merged.apply(orient_gi_eaf, axis=1)
    merged["gi_present"] = merged["gi_af_alt"].notna()

    # Keep best allele-matched row per variant if multi-allelic at same position
    dedup_cols = [c for c in ["gene", "outcome", "snp", "effect_allele", "other_allele"] if c in merged.columns]
    merged = (
        merged.sort_values(by=["gi_present", "eaf_gi"], ascending=[False, False])
        .drop_duplicates(subset=dedup_cols, keep="first")
        .reset_index(drop=True)
    )

    # Optional gnomAD v4 merge (NFE and SAS)
    if gnomad_df is not None and not gnomad_df.empty:
        gn = gnomad_df.copy()
        gn["chr"] = gn["chr"].map(norm_chr)
        gn["pos_grch38"] = gn["pos_grch38"].astype(int)
        gn["ref"] = gn["ref"].str.upper()
        gn["alt"] = gn["alt"].str.upper()

        merged = merged.merge(
            gn[["chr", "pos_grch38", "ref", "alt", "af_nfe", "af_sas"]],
            on=["chr", "pos_grch38"],
            how="left",
        )
        for col_in, col_out in [("af_nfe", "eaf_gnomad_nfe"), ("af_sas", "eaf_gnomad_sas")]:
            merged[col_out] = np.where(
                (merged["effect_allele"] == merged["alt"]) & (merged["other_allele"] == merged["ref"]),
                merged[col_in],
                np.where(
                    (merged["effect_allele"] == merged["ref"]) & (merged["other_allele"] == merged["alt"]),
                    1.0 - merged[col_in],
                    np.nan,
                ),
            )
    else:
        merged["eaf_gnomad_nfe"] = merged["eaf_eur"]
        merged["eaf_gnomad_sas"] = np.nan

    # Compute MAF, divergence, Fst, and variance explained ratio (India vs EUR)
    merged["maf_eur"] = np.minimum(merged["eaf_eur"], 1.0 - merged["eaf_eur"])
    merged["maf_gi"] = np.minimum(merged["eaf_gi"], 1.0 - merged["eaf_gi"])
    merged["delta_eaf_gi_vs_eur"] = merged["eaf_gi"] - merged["eaf_eur"]
    merged["fst_gi_vs_eur"] = [
        hudson_fst_single_site(p1, p2) for p1, p2 in zip(merged["eaf_gi"], merged["eaf_eur"])
    ]
    merged["transferability_class"] = [
        classify_transferability(m_eur, m_gi) for m_eur, m_gi in zip(merged["maf_eur"], merged["maf_gi"])
    ]

    # Per-allele variance explained: R^2 = 2 * EAF * (1 - EAF) * beta^2
    if "beta_inh" in merged.columns:
        merged["r2_eur"] = 2.0 * merged["eaf_eur"] * (1.0 - merged["eaf_eur"]) * (merged["beta_inh"] ** 2)
        merged["r2_gi_projected"] = 2.0 * merged["eaf_gi"] * (1.0 - merged["eaf_gi"]) * (merged["beta_inh"] ** 2)
        merged["r2_ratio_gi_to_eur"] = np.where(
            merged["r2_eur"] > 0, merged["r2_gi_projected"] / merged["r2_eur"], np.nan
        )

    return merged


# ==============================================================================
# 4. NATURAL HUMAN KNOCKOUT (pLoF) BURDEN AUDIT
# ==============================================================================
def compute_plof_burden(vep_path: Path, n_samples: int) -> pd.DataFrame:
    """
    Summarize high-confidence VEP+LOFTEE pLoF variants in LPA and PCSK9 from GenomeIndia:
      - Cumulative allele frequency (CAF)
      - Carrier frequency under Hardy-Weinberg (2*CAF*(1-CAF) + CAF^2)
      - Expected homozygote prevalence (CAF^2) and count per 100,000 individuals
    """
    if not vep_path.exists():
        print(f"[INFO] Optional VEP/LOFTEE file not found ({vep_path}); skipping pLoF burden table.")
        return pd.DataFrame()

    df = pd.read_csv(vep_path, sep="\t")
    hc = df[df["loftee_hc"].astype(str).str.upper().isin(["HC", "TRUE", "1"])].copy()
    if hc.empty:
        return pd.DataFrame()

    rows = []
    for gene, grp in hc.groupby("gene"):
        caf = float(grp["af_gi"].sum())
        caf_capped = min(caf, 1.0)
        carrier_freq = 2.0 * caf_capped * (1.0 - caf_capped) + (caf_capped ** 2)
        hom_prev = caf_capped ** 2
        rows.append(
            {
                "gene": gene,
                "n_hc_plof_variants": len(grp),
                "cumulative_af_gi": caf,
                "carrier_freq_hwe": carrier_freq,
                "carriers_per_100k": carrier_freq * 1e5,
                "expected_homozygotes_per_100k": hom_prev * 1e5,
                "expected_homozygotes_in_gi": hom_prev * n_samples,
                "top_plof_variant": grp.sort_values("af_gi", ascending=False).iloc[0]["pos_grch38"],
                "top_plof_af": grp["af_gi"].max(),
            }
        )
    return pd.DataFrame(rows)


# ==============================================================================
# 5. FIGURE 4: EUR vs GENOMEINDIA ALLELE FREQUENCY COMPARISON PLOT
# ==============================================================================
def plot_af_comparison(
    inst_audit: pd.DataFrame,
    out_pdf: Path,
    cs_audit: Optional[pd.DataFrame] = None,
) -> None:
    """Generate publication-ready scatter plot comparing EUR vs GenomeIndia EAF."""
    if inst_audit.empty:
        return

    fig, ax = plt.subplots(figsize=(7.2, 6.0))
    palette = {"LPA": "#1a73e8", "PCSK9": "#d93025"}

    # Identity line and +/- 10% divergence band
    x_line = np.linspace(0, 1, 200)
    ax.plot(x_line, x_line, linestyle="--", color="#5f6368", linewidth=1.0, label="y = x (identical AF)")
    ax.fill_between(
        x_line,
        np.clip(x_line - 0.10, 0, 1),
        np.clip(x_line + 0.10, 0, 1),
        color="#e8eaed",
        alpha=0.55,
        label="±0.10 AF band",
    )

    for gene, grp in inst_audit.groupby("gene"):
        ax.scatter(
            grp["eaf_eur"],
            grp["eaf_gi"],
            s=70,
            alpha=0.90,
            color=palette.get(gene, "#202124"),
            edgecolors="white",
            linewidth=0.7,
            label=f"{gene} cis-instruments (n={len(grp)})",
            zorder=3,
        )

    # Highlight unique coloc lead variants not already plotted as MR instruments
    coloc_leads = pd.DataFrame()
    if cs_audit is not None and not cs_audit.empty:
        coloc_leads = (
            cs_audit[~cs_audit["snp"].isin(inst_audit["snp"])]
            .drop_duplicates(subset=["gene", "snp"])
            .copy()
        )
        for gene, grp in coloc_leads.groupby("gene"):
            ax.scatter(
                grp["eaf_eur"],
                grp["eaf_gi"],
                s=105,
                marker="D",
                color="#fbbc04" if gene == "LPA" else "#ea8600",
                edgecolors="#202124",
                linewidth=1.0,
                label=f"{gene} coloc lead ({', '.join(grp['snp'])})",
                zorder=4,
            )

    # Explicit non-overlapping label offsets (in points) for divergent / India-rare variants
    label_offsets = {
        "rs62439764": (10, -6),
        "rs73022401": (44, 24),
        "rs118133674": (74, 11),
        "rs11591147": (10, -13),
        "rs118039278": (52, -12),
    }

    to_annotate = inst_audit[
        (inst_audit["delta_eaf_gi_vs_eur"].abs() >= 0.08) | (inst_audit["maf_gi"] < 0.01)
    ][["snp", "eaf_eur", "eaf_gi"]].copy()
    if not coloc_leads.empty:
        to_annotate = pd.concat(
            [to_annotate, coloc_leads[["snp", "eaf_eur", "eaf_gi"]]],
            ignore_index=True,
        ).drop_duplicates(subset=["snp"])

    for _, r in to_annotate.iterrows():
        snp = r["snp"]
        dx, dy = label_offsets.get(snp, (8, 6))
        ax.annotate(
            snp,
            (r["eaf_eur"], r["eaf_gi"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.5,
            fontweight="semibold" if snp in set(coloc_leads.get("snp", [])) else "normal",
            color="#202124",
            arrowprops=dict(arrowstyle="-", color="#80868b", lw=0.75, shrinkA=0, shrinkB=3),
            zorder=5,
        )

    ax.set_xlim(-0.03, 1.02)
    ax.set_ylim(-0.06, 1.02)
    ax.set_xlabel("European Effect Allele Frequency (Arm 1 GWAS / gnomAD NFE)", fontsize=10.5)
    ax.set_ylabel("GenomeIndia Effect Allele Frequency (9,768 WGS)", fontsize=10.5)
    ax.set_title("Cross-Ancestry Transferability of LPA and PCSK9 cis-MR Instruments", fontsize=11.5, pad=10)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_pdf, dpi=300)
    fig.savefig(out_pdf.with_suffix(".png"), dpi=300)
    plt.close(fig)


# ==============================================================================
# 6. MASTER PIPELINE RUNNER
# ==============================================================================
def run_arm2_pipeline(cfg: Dict[str, object] = CONFIG) -> None:
    out_dir = Path(cfg["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    inst_path = Path(cfg["arm1_instruments_tsv"])
    cs_path = Path(cfg["arm1_credible_sets_tsv"])

    if not inst_path.exists():
        raise FileNotFoundError(
            f"Arm 1 instrument table not found at {inst_path}. Run arm1_lpa_pcsk9_drug_target_mr.R first."
        )

    inst_df = pd.read_csv(inst_path, sep="\t")
    cs_df = pd.read_csv(cs_path, sep="\t") if cs_path.exists() else pd.DataFrame()
    if not cs_df.empty and "pos_grch38" not in cs_df.columns and "pos" in cs_df.columns:
        cs_df = cs_df.rename(columns={"pos": "pos_grch38"})

    # Collect all unique GRCh38 positions needed across instruments + credible sets
    pos_by_chr: Dict[str, set] = {}
    for df in [inst_df, cs_df]:
        if df.empty:
            continue
        for c, p in zip(df["chr"].map(norm_chr), df["pos_grch38"].astype(int)):
            pos_by_chr.setdefault(c, set()).add(p)

    # Stream GenomeIndia per-chromosome summary files once
    gi_df = query_genomeindia_positions(Path(cfg["genomeindia_dir"]), pos_by_chr)

    # Optional gnomAD v4 reference table
    gnomad_path = Path(cfg["gnomad_tsv"])
    gnomad_df = pd.read_csv(gnomad_path, sep="\t") if gnomad_path.exists() else None

    # Audit independent cis-MR instruments
    inst_audit = align_and_audit_variants(inst_df, gi_df, gnomad_df)
    inst_audit.to_csv(out_dir / "arm2_instrument_af_audit.tsv", sep="\t", index=False)

    # Audit coloc 95% credible sets
    cs_audit = pd.DataFrame()
    if not cs_df.empty:
        cs_audit = align_and_audit_variants(cs_df, gi_df, gnomad_df)
        cs_audit.to_csv(out_dir / "arm2_credible_set_af_audit.tsv", sep="\t", index=False)

    # Optional VEP+LOFTEE pLoF burden summary
    plof_summary = compute_plof_burden(Path(cfg["genomeindia_vep_tsv"]), int(cfg["genomeindia_n"]))
    if not plof_summary.empty:
        plof_summary.to_csv(out_dir / "arm2_plof_burden_summary.tsv", sep="\t", index=False)

    # Generate Figure 4
    plot_af_comparison(inst_audit, out_dir / "arm2_genomeindia_af_comparison.pdf", cs_audit=cs_audit)

    print(f"\n[DONE] Arm 2 GenomeIndia translational audit written to: {out_dir}")


if __name__ == "__main__":
    run_arm2_pipeline(CONFIG)