#!/usr/bin/env python3
"""
Arm 2B: GenomeIndia 83-Subpopulation Deconvolution & Wahlund Homozygosity Audit
================================================================================
Extends Arm 2 (arm2_genomeindia_translational_audit.py) across the 83 Indian
subpopulations of GenomeIndia (N = 9,768 WGS).

Ingests:
  1. Arm 2 outputs (already generated):
     - results/arm2_genomeindia/arm2_instrument_af_audit.tsv
     - results/arm2_genomeindia/arm2_credible_set_af_audit.tsv
  2. VEP + LOFTEE HC pLoF table (same file used in Arm 2):
     - data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz
  3. 83-subpopulation GenomeIndia frequency data (supports THREE formats):
     - Wide TSV(.gz): CHROM, POS, REF, ALT, <POP1>, <POP2>, ... (or AF_<POP>)
     - VCF(.gz):      INFO fields containing AF_<POP>=... (or AC_<POP> & AN_<POP>)
     - Directory:     One TSV(.gz) per subpopulation (CHROM, POS, ID, REF, ALT, AF)
  4. Optional subpopulation metadata TSV/CSV:
     Columns: pop_code, pop_name, linguistic_group, region, n_samples

Outputs (results/arm2_genomeindia/subpop_83/):
  - arm2b_83subpop_variant_af_matrix.tsv         (Supplementary Table: all 83 groups)
  - arm2b_83subpop_transferability_summary.tsv   (PopMin, Median, IQR, PopMax, % MAF>=1%/5%)
  - arm2b_wahlund_plof_homozygosity.tsv          (Pan-Indian HWE q^2 vs Wahlund sum(w_i q_i^2))
  - arm2b_lpa_plof_top_subpopulations.tsv        (Subpopulations ranked by LPA pLoF CAF)
  - Figure5_GenomeIndia_83Subpop_Deconvolution.png / .pdf (300 DPI)

Usage examples:
  # Wide per-chr or combined TSV:
  python3 arm2b_genomeindia_83subpop_audit.py \
    --subpop-wide-tsv data/genomeindia/83subpop_lpa_pcsk9.tsv.gz \
    --subpop-meta data/genomeindia/genomeindia_83pop_metadata.tsv

  # Multi-sample / INFO-tagged VCF(.gz):
  python3 arm2b_genomeindia_83subpop_audit.py \
    --subpop-vcf data/genomeindia/83subpop_lpa_pcsk9.vcf.gz \
    --subpop-meta data/genomeindia/genomeindia_83pop_metadata.tsv

  # Directory with one TSV(.gz) per subpopulation:
  python3 arm2b_genomeindia_83subpop_audit.py \
    --subpop-dir data/genomeindia/83subpop_tsvs/ \
    --subpop-meta data/genomeindia/genomeindia_83pop_metadata.tsv
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ==============================================================================
# 1. UTILITIES
# ==============================================================================
GI_LANG_MAP = {
    "AA": "Austroasiatic",
    "DR": "Dravidian",
    "IE": "Indo-European",
    "TB": "Tibeto-Burman",
}

GI_ZONE_MAP = {
    "BPV": "Brahmaputra Valley",
    "CHR": "Central Himalayas",
    "ECP": "Eastern Coastal Plains",
    "EGH": "Eastern Ghats",
    "EPL": "Eastern Plateau",
    "ERP": "Eastern Riverine Plains",
    "NCH": "N. Central Highlands",
    "NDN": "North Deccan",
    "NER": "North Eastern Range",
    "NGH": "Nilgiri Hills",
    "NRP": "N. Riverine Plains",
    "SCH": "S. Central Highlands",
    "SDN": "South Deccan",
    "WCP": "W. Coastal Plains",
    "WGH": "Western Ghats",
    "WHR": "Western Himalayas",
    "WPL": "Western Plains",
}


def expand_gi_pop_code(pop_code: str, multiline: bool = False) -> str:
    """Decode GenomeIndia code (e.g., DR_WGH_1_01) into human-readable label."""
    if pop_code.upper().startswith("CAO"):
        desc = "African-Origin Admixed Outgroup"
        return f"{desc}\n[{pop_code}]" if multiline else f"{desc} ({pop_code})"
    parts = pop_code.split("_")
    if len(parts) == 4 and parts[0] in GI_LANG_MAP and parts[1] in GI_ZONE_MAP:
        lang = GI_LANG_MAP[parts[0]]
        zone = GI_ZONE_MAP[parts[1]]
        tribe = "Tribal" if parts[2] == "1" else ("Non-Tribal" if parts[2] == "2" else parts[2])
        num = parts[3]
        desc = f"{lang} · {zone} ({tribe} {num})"
        return f"{desc}\n[{pop_code}]" if multiline else f"{desc} ({pop_code})"
    return pop_code


def norm_chr(val: object) -> str:
    s = str(val).strip()
    return s[3:] if s.lower().startswith("chr") else s


def open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path, "r")


def load_target_variants(
    inst_audit_path: Path,
    cs_audit_path: Path,
    vep_path: Optional[Path],
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Build unified target variant table:
      - MR instruments + unique coloc leads (effect-allele oriented)
      - HC pLoF variants from VEP + LOFTEE (ALT-allele oriented)
    """
    inst = pd.read_csv(inst_audit_path, sep="\t")
    inst["chr"] = inst["chr"].map(norm_chr)
    inst["pos_grch38"] = inst["pos_grch38"].astype(int)
    inst["role"] = np.where(inst["snp"] == "rs11591147", "MR & coloc lead", "MR instrument")

    targets = [
        inst[["gene", "snp", "role", "chr", "pos_grch38", "effect_allele", "other_allele", "eaf_eur", "eaf_gi"]].copy()
    ]

    if cs_audit_path.exists():
        cs = pd.read_csv(cs_audit_path, sep="\t")
        cs["chr"] = cs["chr"].map(norm_chr)
        cs["pos_grch38"] = cs["pos_grch38"].astype(int)
        cs_uniq = cs.drop_duplicates(subset=["gene", "snp"]).copy()
        cs_new = cs_uniq[~cs_uniq["snp"].isin(inst["snp"])].copy()
        if not cs_new.empty:
            cs_new["role"] = "Coloc lead"
            targets.append(
                cs_new[["gene", "snp", "role", "chr", "pos_grch38", "effect_allele", "other_allele", "eaf_eur", "eaf_gi"]]
            )

    mr_targets = pd.concat(targets, ignore_index=True)
    mr_targets["effect_allele"] = mr_targets["effect_allele"].str.upper()
    mr_targets["other_allele"] = mr_targets["other_allele"].str.upper()

    plof_df = pd.DataFrame()
    if vep_path is not None and vep_path.exists():
        vep = pd.read_csv(vep_path, sep="\t")
        hc = vep[vep["loftee_hc"].astype(str).str.upper().isin(["HC", "TRUE", "1"])].copy()
        if not hc.empty:
            hc["chr"] = hc["chr"].map(norm_chr)
            hc["pos_grch38"] = hc["pos_grch38"].astype(int)
            hc["ref"] = hc["ref"].str.upper()
            hc["alt"] = hc["alt"].str.upper()
            hc["snp"] = hc.apply(lambda r: f"chr{r['chr']}:{r['pos_grch38']}:{r['ref']}>{r['alt']}", axis=1)
            hc["role"] = "HC pLoF"
            hc["effect_allele"] = hc["alt"]
            hc["other_allele"] = hc["ref"]
            hc["eaf_eur"] = np.nan
            hc["eaf_gi"] = hc["af_gi"].astype(float)
            plof_df = hc[["gene", "snp", "role", "chr", "pos_grch38", "effect_allele", "other_allele", "eaf_eur", "eaf_gi"]].copy()

    return mr_targets, plof_df


# ==============================================================================
# 2. INGEST 83-SUBPOPULATION FREQUENCY DATA (3 FORMATS)
# ==============================================================================
def _orient_af(af_alt: float, ref: str, alt: str, ea: str, oa: str) -> float:
    if pd.isna(af_alt):
        return np.nan
    if ea == alt and oa == ref:
        return float(af_alt)
    if ea == ref and oa == alt:
        return 1.0 - float(af_alt)
    return np.nan


def parse_wide_subpop_tsv(
    tsv_paths: List[Path],
    target_coords: Set[Tuple[str, int]],
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Stream one or more wide TSV(.gz) files with columns:
      CHROM/chr, POS/pos_grch38, [ID], REF, ALT, <pop1>, <pop2>, ... (or AF_<pop1>, ...)
    Only splits/parses lines whose (chr, pos) matches target_coords for low-memory speed on multi-GB files.
    """
    rows: List[Dict[str, object]] = []
    pop_cols: List[str] = []
    clean_pops: List[str] = []
    meta_col_names = {"chrom", "chr", "#chrom", "pos", "pos_grch38", "id", "snp", "rsid", "ref", "alt", "af", "af_gi", "ac", "an"}
    target_chr_strs = {c for c, _ in target_coords}
    target_pos_strs = {str(p) for _, p in target_coords}

    for path in tsv_paths:
        print(f"[INFO] Streaming wide subpopulation table: {path}", flush=True)
        with open_text(path) as fh:
            header_line = fh.readline().rstrip("\r\n")
            headers = header_line.split("\t")
            cols_lower = {c.lower(): i for i, c in enumerate(headers)}
            chr_i = cols_lower.get("chrom") if "chrom" in cols_lower else (cols_lower.get("#chrom") if "#chrom" in cols_lower else cols_lower.get("chr"))
            pos_i = cols_lower.get("pos") if "pos" in cols_lower else cols_lower.get("pos_grch38")
            ref_i = cols_lower.get("ref")
            alt_i = cols_lower.get("alt")
            if any(x is None for x in (chr_i, pos_i, ref_i, alt_i)):
                raise ValueError(f"Required CHROM/POS/REF/ALT columns missing in {path}")

            if not pop_cols:
                pop_indices = [
                    i for i, c in enumerate(headers)
                    if c.lower() not in meta_col_names
                ]
                pop_cols = [headers[i] for i in pop_indices]
                clean_pops = [c[3:] if c.upper().startswith("AF_") else c for c in pop_cols]
            else:
                pop_indices = [headers.index(c) for c in pop_cols]

            max_prefix_idx = max(chr_i, pos_i) + 1
            for line in fh:
                # Fast pre-filter before splitting all 87 columns
                prefix_parts = line.split("\t", max_prefix_idx)
                if len(prefix_parts) <= max_prefix_idx:
                    continue
                pos_s = prefix_parts[pos_i]
                if pos_s not in target_pos_strs:
                    continue
                c_raw = prefix_parts[chr_i]
                c_norm = c_raw[3:] if c_raw.lower().startswith("chr") else c_raw
                if c_norm not in target_chr_strs:
                    continue
                try:
                    pos_int = int(pos_s)
                except ValueError:
                    continue
                if (c_norm, pos_int) not in target_coords:
                    continue

                parts = line.rstrip("\r\n").split("\t")
                rec: Dict[str, object] = {
                    "chr": c_norm,
                    "pos_grch38": pos_int,
                    "ref": parts[ref_i].strip().upper(),
                    "alt": parts[alt_i].strip().upper(),
                }
                for p_clean, idx in zip(clean_pops, pop_indices):
                    val_s = parts[idx] if idx < len(parts) else ""
                    try:
                        rec[p_clean] = float(val_s)
                    except ValueError:
                        rec[p_clean] = np.nan
                rows.append(rec)

    if not rows:
        raise RuntimeError("No target variants matched in the provided wide subpopulation TSV(s).")

    out = pd.DataFrame(rows)
    return out, clean_pops


def parse_subpop_vcf(
    vcf_paths: List[Path],
    target_coords: Set[Tuple[str, int]],
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Stream VCF(.gz) files extracting per-subpopulation INFO tags (AF_<POP>=... or AC_<POP>/AN_<POP>).
    """
    records = []
    pop_set: Set[str] = set()

    for path in vcf_paths:
        print(f"[INFO] Streaming subpopulation VCF: {path}")
        with open_text(path) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 8:
                    continue
                chrom = norm_chr(parts[0])
                pos = int(parts[1])
                if (chrom, pos) not in target_coords:
                    continue
                ref = parts[3].upper()
                alt = parts[4].upper()
                info_dict: Dict[str, str] = {}
                for kv in parts[7].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        info_dict[k] = v

                row: Dict[str, object] = {"chr": chrom, "pos_grch38": pos, "ref": ref, "alt": alt}
                for k, v in info_dict.items():
                    if k.startswith("AF_") and k not in {"AF_ALL", "AF_TOTAL"}:
                        pop = k[3:]
                        try:
                            row[pop] = float(v.split(",")[0])
                            pop_set.add(pop)
                        except ValueError:
                            pass
                records.append(row)

    if not records:
        raise RuntimeError("No target variants matched in the provided subpopulation VCF(s).")
    pop_cols = sorted(pop_set)
    df = pd.DataFrame(records)
    for p in pop_cols:
        if p not in df.columns:
            df[p] = np.nan
    return df[["chr", "pos_grch38", "ref", "alt"] + pop_cols], pop_cols


def parse_subpop_dir(
    subpop_dir: Path,
    target_coords: Set[Tuple[str, int]],
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Scan a directory containing one TSV(.gz) per subpopulation (CHROM, POS, ID, REF, ALT, AF).
    Filename stem (before .tsv/.gz) is used as pop_code.
    """
    files = sorted(list(subpop_dir.glob("*.tsv")) + list(subpop_dir.glob("*.tsv.gz")))
    if not files:
        raise FileNotFoundError(f"No .tsv or .tsv.gz files found in {subpop_dir}")

    pop_records: Dict[Tuple[str, int, str, str], Dict[str, float]] = {}
    pop_cols: List[str] = []

    for f in files:
        pop = f.name.replace(".tsv.gz", "").replace(".tsv", "")
        pop_cols.append(pop)
        with open_text(f) as fh:
            for line in fh:
                if not line or line.startswith("#") or line.startswith("CHROM"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                chrom = norm_chr(parts[0])
                pos = int(parts[1])
                if (chrom, pos) not in target_coords:
                    continue
                key = (chrom, pos, parts[3].upper(), parts[4].upper())
                try:
                    pop_records.setdefault(key, {})[pop] = float(parts[5])
                except ValueError:
                    continue

    rows = []
    for (chrom, pos, ref, alt), af_map in pop_records.items():
        r: Dict[str, object] = {"chr": chrom, "pos_grch38": pos, "ref": ref, "alt": alt}
        for p in pop_cols:
            r[p] = af_map.get(p, 0.0)
        rows.append(r)

    return pd.DataFrame(rows), pop_cols


# ==============================================================================
# 3. ALIGNMENT, TRANSFERABILITY & WAHLUND HOMOZYGOSITY ENGINE
# ==============================================================================
def build_aligned_matrix(
    all_targets: pd.DataFrame,
    subpop_raw: pd.DataFrame,
    pop_cols: List[str],
) -> pd.DataFrame:
    merged = all_targets.merge(subpop_raw, on=["chr", "pos_grch38"], how="left")

    aligned_rows = []
    for _, r in merged.iterrows():
        ea, oa = r["effect_allele"], r["other_allele"]
        ref, alt = str(r.get("ref", "")).upper(), str(r.get("alt", "")).upper()
        if not ((ea == alt and oa == ref) or (ea == ref and oa == alt)):
            continue
        out_r = {
            "gene": r["gene"],
            "snp": r["snp"],
            "role": r["role"],
            "chr": r["chr"],
            "pos_grch38": int(r["pos_grch38"]),
            "effect_allele": ea,
            "other_allele": oa,
            "eaf_eur": r["eaf_eur"],
            "eaf_gi_pan": r["eaf_gi"],
        }
        for p in pop_cols:
            out_r[p] = _orient_af(r[p], ref, alt, ea, oa)
        aligned_rows.append(out_r)

    mat = pd.DataFrame(aligned_rows).drop_duplicates(subset=["gene", "snp", "role"], keep="first")
    return mat.reset_index(drop=True)


def compute_transferability_summary(
    mat: pd.DataFrame,
    pop_cols: List[str],
    meta_df: Optional[pd.DataFrame],
) -> pd.DataFrame:
    rows = []
    for _, r in mat.iterrows():
        vals = pd.to_numeric(r[pop_cols], errors="coerce").dropna()
        mafs = np.minimum(vals, 1.0 - vals)
        pop_max_code = vals.idxmax() if not vals.empty else ""
        pop_min_code = vals.idxmin() if not vals.empty else ""

        entry = {
            "gene": r["gene"],
            "snp": r["snp"],
            "role": r["role"],
            "eaf_eur": r["eaf_eur"],
            "eaf_gi_pan": r["eaf_gi_pan"],
            "n_subpops_nonmissing": int(len(vals)),
            "af_popmin": float(vals.min()) if not vals.empty else np.nan,
            "af_q25": float(vals.quantile(0.25)) if not vals.empty else np.nan,
            "af_median": float(vals.median()) if not vals.empty else np.nan,
            "af_q75": float(vals.quantile(0.75)) if not vals.empty else np.nan,
            "af_popmax": float(vals.max()) if not vals.empty else np.nan,
            "popmax_group": pop_max_code,
            "popmin_group": pop_min_code,
            "pct_subpops_maf_ge_1pct": float((mafs >= 0.01).mean() * 100.0) if not mafs.empty else np.nan,
            "pct_subpops_maf_ge_5pct": float((mafs >= 0.05).mean() * 100.0) if not mafs.empty else np.nan,
        }

        if meta_df is not None and "linguistic_group" in meta_df.columns:
            for lg, gdf in meta_df.groupby("linguistic_group"):
                lg_pops = [p for p in gdf["pop_code"] if p in vals.index]
                if lg_pops:
                    entry[f"mean_af_{lg}"] = float(vals[lg_pops].mean())

        rows.append(entry)
    return pd.DataFrame(rows)


def compute_wahlund_plof_audit(
    mat: pd.DataFrame,
    pop_cols: List[str],
    meta_df: Optional[pd.DataFrame],
    total_n: int = 9768,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare Pan-Indian HWE homozygosity (q_pan^2) against Wahlund-corrected
    subpopulation-stratified homozygosity: sum_i (w_i * q_i^2),
    where q_i = min(1, sum_v AF_{v,i}) is the cumulative HC pLoF AF in subpopulation i.
    """
    plof_mat = mat[mat["role"] == "HC pLoF"].copy()
    if plof_mat.empty:
        return pd.DataFrame(), pd.DataFrame()

    # Subpopulation weights w_i (sample-size weighted if n_samples available, else uniform)
    if meta_df is not None and "n_samples" in meta_df.columns:
        n_map = meta_df.set_index("pop_code")["n_samples"].to_dict()
        weights = np.array([float(n_map.get(p, np.nan)) for p in pop_cols], dtype=float)
        if np.isnan(weights).any() or weights.sum() <= 0:
            weights = np.ones(len(pop_cols), dtype=float)
    else:
        weights = np.ones(len(pop_cols), dtype=float)
    weights = weights / weights.sum()

    summary_rows = []
    lpa_subpop_rank = pd.DataFrame()

    for gene, grp in plof_mat.groupby("gene"):
        # Per-subpopulation cumulative AF across all HC pLoF variants in gene
        subpop_caf = grp[pop_cols].fillna(0.0).sum(axis=0).clip(upper=1.0)
        q_i = subpop_caf.values
        q_pan = float(np.sum(weights * q_i))
        q_pan_reported = float(min(1.0, grp["eaf_gi_pan"].fillna(0.0).sum()))

        hom_hwe_pan = q_pan_reported ** 2
        hom_wahlund = float(np.sum(weights * (q_i ** 2)))
        wahlund_ratio = hom_wahlund / (q_pan ** 2) if q_pan > 0 else np.nan

        carrier_wahlund = float(np.sum(weights * (2.0 * q_i * (1.0 - q_i) + q_i ** 2)))
        popmax_pop = subpop_caf.idxmax()
        popmax_caf = float(subpop_caf.max())
        popmax_carriers_100k = (2.0 * popmax_caf * (1.0 - popmax_caf) + popmax_caf ** 2) * 1e5
        popmax_hom_100k = (popmax_caf ** 2) * 1e5

        summary_rows.append(
            {
                "gene": gene,
                "n_hc_plof_variants": len(grp),
                "pan_indian_caf": q_pan_reported,
                "weighted_mean_subpop_caf": q_pan,
                "hwe_pan_hom_per_100k": hom_hwe_pan * 1e5,
                "wahlund_hom_per_100k": hom_wahlund * 1e5,
                "wahlund_inflation_factor": wahlund_ratio,
                "hwe_pan_hom_in_gi": hom_hwe_pan * total_n,
                "wahlund_hom_in_gi": hom_wahlund * total_n,
                "wahlund_carriers_per_100k": carrier_wahlund * 1e5,
                "popmax_subpop": popmax_pop,
                "popmax_caf": popmax_caf,
                "popmax_carriers_per_100k": popmax_carriers_100k,
                "popmax_hom_per_100k": popmax_hom_100k,
            }
        )

        if gene == "LPA":
            rank_df = pd.DataFrame(
                {
                    "pop_code": pop_cols,
                    "lpa_plof_caf": q_i,
                    "carriers_per_100k": (2.0 * q_i * (1.0 - q_i) + q_i ** 2) * 1e5,
                    "expected_hom_per_100k": (q_i ** 2) * 1e5,
                }
            )
            if meta_df is not None:
                rank_df = rank_df.merge(meta_df, on="pop_code", how="left")
            lpa_subpop_rank = rank_df.sort_values("lpa_plof_caf", ascending=False).reset_index(drop=True)

    return pd.DataFrame(summary_rows), lpa_subpop_rank


# ==============================================================================
# 4. FIGURE 5: 83-SUBPOPULATION DECONVOLUTION & WAHLUND PLOT
# ==============================================================================
def plot_figure5(
    mat: pd.DataFrame,
    pop_cols: List[str],
    wahlund_df: pd.DataFrame,
    lpa_rank: pd.DataFrame,
    meta_df: Optional[pd.DataFrame],
    out_png: Path,
) -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": "#4B5563"})

    # Select key variants for Panel A strip plot
    focus_snps = [
        ("PCSK9 rs472495", "rs472495"),
        ("LPA rs62439764", "rs62439764"),
        ("LPA rs1247513", "rs1247513"),
        ("PCSK9 rs7525503", "rs7525503"),
        ("LPA rs118039278 (coloc)", "rs118039278"),
        ("PCSK9 rs11591147 (coloc)", "rs11591147"),
    ]
    # Add lead LPA pLoF (chr6:160585045) if present
    lead_plof = mat[(mat["gene"] == "LPA") & (mat["pos_grch38"] == 160585045)]
    if not lead_plof.empty:
        focus_snps.append(("LPA lead pLoF (160,585,045)", lead_plof.iloc[0]["snp"]))

    fig = plt.figure(figsize=(15.6, 6.8), dpi=300)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.0], wspace=0.74)

    # Panel A: 83-subpopulation strip plot
    ax1 = fig.add_subplot(gs[0, 0])
    lg_palette = {
        "Indo-European": "#1D4ED8",
        "Dravidian": "#DC2626",
        "Austroasiatic": "#059669",
        "Tibeto-Burman": "#D97706",
    }
    pop_to_lg = (
        meta_df.set_index("pop_code")["linguistic_group"].to_dict()
        if (meta_df is not None and "linguistic_group" in meta_df.columns)
        else {}
    )

    y_labels = []
    rng = np.random.default_rng(42)
    y_idx = 0
    for disp_label, snp_id in focus_snps[::-1]:
        sub = mat[mat["snp"] == snp_id]
        if sub.empty:
            continue
        r = sub.iloc[0]
        vals = pd.to_numeric(r[pop_cols], errors="coerce").dropna()
        jitter = rng.uniform(-0.18, 0.18, size=len(vals))
        colors = [lg_palette.get(pop_to_lg.get(p, ""), "#64748B") for p in vals.index]
        ax1.scatter(vals.values, np.full(len(vals), y_idx) + jitter, s=22, c=colors, alpha=0.72, edgecolors="none", zorder=3)
        # Pan-Indian tick
        ax1.plot([r["eaf_gi_pan"], r["eaf_gi_pan"]], [y_idx - 0.28, y_idx + 0.28], color="#111827", lw=2.0, zorder=4)
        # EUR benchmark diamond
        if pd.notna(r["eaf_eur"]):
            ax1.scatter([r["eaf_eur"]], [y_idx], marker="D", s=65, color="#F59E0B", edgecolors="#111827", lw=0.9, zorder=5)
        y_labels.append(disp_label)
        y_idx += 1

    ax1.set_yticks(range(len(y_labels)))
    ax1.set_yticklabels(y_labels, fontsize=9.2, fontweight="bold")
    ax1.set_xlabel("Effect Allele Frequency across 83 GenomeIndia Subpopulations", fontsize=9.6)
    ax1.set_title("A. Intra-India Allele-Frequency Dispersion vs. EUR Benchmark", fontsize=10.8, fontweight="bold", loc="left", pad=10)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", linestyle=":", color="#E5E7EB", zorder=0)
    lg_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=col, markersize=6, label=lg)
        for lg, col in lg_palette.items()
    ]
    ax1.legend(handles=lg_handles, frameon=False, fontsize=7.8, loc="lower right", ncol=2)

    # Panel B: Top 10 subpopulations by LPA HC pLoF CAF + Wahlund callout
    ax2 = fig.add_subplot(gs[0, 1])
    if not lpa_rank.empty:
        top10 = lpa_rank.head(10).iloc[::-1]
        bar_labels = [
            f"{r['pop_name']} ({r['pop_code']})"
            if ("pop_name" in top10.columns and pd.notna(r.get("pop_name")))
            else expand_gi_pop_code(str(r["pop_code"]), multiline=True)
            for _, r in top10.iterrows()
        ]
        bars = ax2.barh(range(len(top10)), top10["lpa_plof_caf"] * 100.0, height=0.62, color="#1D4ED8", alpha=0.88, zorder=3)
        ax2.set_yticks(range(len(top10)))
        ax2.set_yticklabels(bar_labels, fontsize=7.8, fontweight="bold")
        ax2.set_xlabel("LPA High-Confidence pLoF Cumulative AF (%)", fontsize=9.6)
        ax2.set_title("B. Top 10 Groups for Natural LPA pLoF Burden", fontsize=10.4, fontweight="bold", loc="left", pad=10)
        for bar, v in zip(bars, top10["lpa_plof_caf"] * 100.0):
            ax2.text(v + 0.15, bar.get_y() + bar.get_height() / 2.0, f"{v:.2f}%", va="center", ha="left", fontsize=8.3, fontweight="bold")
        ax2.set_xlim(0, max(top10["lpa_plof_caf"] * 100.0) * 1.22)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)
        ax2.grid(axis="x", linestyle=":", color="#E5E7EB", zorder=0)

        lpa_w = wahlund_df[wahlund_df["gene"] == "LPA"]
        if not lpa_w.empty:
            rw = lpa_w.iloc[0]
            fig.text(
                0.02, 0.015,
                f"Gold diamonds = EUR EAF; black ticks = Pan-Indian EAF. "
                f"LPA expected homozygotes/100k: Pan-Indian HWE = {rw['hwe_pan_hom_per_100k']:.1f} vs. "
                f"Wahlund-corrected = {rw['wahlund_hom_per_100k']:.1f} ({rw['wahlund_inflation_factor']:.2f}× inflation).",
                fontsize=8.5, color="#4B5563",
            )

    fig.suptitle(
        "Figure 5. Subpopulation-Level Deconvolution of LPA and PCSK9 Variants Across 83 GenomeIndia Groups",
        fontsize=12.2, fontweight="bold", y=0.975, color="#111827",
    )
    plt.subplots_adjust(left=0.17, right=0.98, top=0.86, bottom=0.14)
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_png.with_suffix(".pdf"), dpi=300)
    plt.close(fig)


# ==============================================================================
# 5. CLI ENTRYPOINT
# ==============================================================================
def main() -> None:
    ap = argparse.ArgumentParser(description="Arm 2B: GenomeIndia 83-subpopulation deconvolution & Wahlund audit")
    ap.add_argument("--inst-audit", type=Path, default=Path("results/arm2_genomeindia/arm2_instrument_af_audit.tsv"))
    ap.add_argument("--cs-audit", type=Path, default=Path("results/arm2_genomeindia/arm2_credible_set_af_audit.tsv"))
    ap.add_argument("--vep-plof", type=Path, default=Path("data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz"))
    ap.add_argument("--subpop-wide-tsv", type=Path, nargs="+", help="One or more wide TSV(.gz) files with 83 pop AF columns")
    ap.add_argument("--subpop-vcf", type=Path, nargs="+", help="One or more VCF(.gz) files with AF_<POP> INFO tags")
    ap.add_argument("--subpop-dir", type=Path, help="Directory with one TSV(.gz) file per subpopulation")
    ap.add_argument("--subpop-meta", type=Path, default=None, help="Optional metadata TSV/CSV (pop_code, pop_name, linguistic_group, n_samples)")
    ap.add_argument("--out-dir", type=Path, default=Path("results/arm2_genomeindia/subpop_83"))
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    mr_targets, plof_df = load_target_variants(args.inst_audit, args.cs_audit, args.vep_plof)
    all_targets = pd.concat([mr_targets, plof_df], ignore_index=True) if not plof_df.empty else mr_targets
    target_coords = set(zip(all_targets["chr"], all_targets["pos_grch38"].astype(int)))
    print(f"[INFO] Auditing {len(all_targets)} total variants ({len(mr_targets)} MR/coloc + {len(plof_df)} HC pLoF) across 83 subpopulations...")

    if args.subpop_wide_tsv:
        subpop_raw, pop_cols = parse_wide_subpop_tsv(args.subpop_wide_tsv, target_coords)
    elif args.subpop_vcf:
        subpop_raw, pop_cols = parse_subpop_vcf(args.subpop_vcf, target_coords)
    elif args.subpop_dir:
        subpop_raw, pop_cols = parse_subpop_dir(args.subpop_dir, target_coords)
    else:
        raise ValueError("Provide one of --subpop-wide-tsv, --subpop-vcf, or --subpop-dir.")

    meta_df = None
    if args.subpop_meta and args.subpop_meta.exists():
        sep = "\t" if args.subpop_meta.suffix.lower() in {".tsv", ".txt"} else ","
        meta_df = pd.read_csv(args.subpop_meta, sep=sep)
    else:
        prefix_map = {
            "IE_": "Indo-European",
            "DR_": "Dravidian",
            "AA_": "Austroasiatic",
            "TB_": "Tibeto-Burman",
        }
        inferred = []
        for p in pop_cols:
            lg = next((v for k, v in prefix_map.items() if p.startswith(k)), "Isolate / Other")
            inferred.append({"pop_code": p, "linguistic_group": lg})
        meta_df = pd.DataFrame(inferred)

    mat = build_aligned_matrix(all_targets, subpop_raw, pop_cols)
    mat.to_csv(args.out_dir / "arm2b_83subpop_variant_af_matrix.tsv", sep="\t", index=False)

    summary = compute_transferability_summary(mat, pop_cols, meta_df)
    summary.to_csv(args.out_dir / "arm2b_83subpop_transferability_summary.tsv", sep="\t", index=False)

    wahlund_df, lpa_rank = compute_wahlund_plof_audit(mat, pop_cols, meta_df)
    if not wahlund_df.empty:
        wahlund_df.to_csv(args.out_dir / "arm2b_wahlund_plof_homozygosity.tsv", sep="\t", index=False)
        lpa_rank.to_csv(args.out_dir / "arm2b_lpa_plof_top_subpopulations.tsv", sep="\t", index=False)

    plot_figure5(mat, pop_cols, wahlund_df, lpa_rank, meta_df, args.out_dir / "Figure5_GenomeIndia_83Subpop_Deconvolution.png")
    print(f"[DONE] 83-subpopulation deconvolution outputs saved to: {args.out_dir}")


if __name__ == "__main__":
    main()