#!/usr/bin/env python3
"""
GWAS & pQTL Summary Statistics Preprocessor for Arm 1 Drug-Target MR
====================================================================
Streams multi-gigabyte raw summary statistics files with low memory (<50 MB RAM),
extracts variants in the PCSK9 (chr1) and LPA (chr6) cis-windows, converts
LOG10P / neglog10_pval / odds_ratio where needed, and writes compact .tsv.gz
files with the exact 9 canonical columns expected by arm1_lpa_pcsk9_drug_target_mr.R:

    rsid | chr | pos_grch38 | effect_allele | other_allele | eaf | beta | se | pval

Supported input formats (--format):
  - gwas_catalog : EMBL-EBI GWAS Catalog harmonised (.h.tsv.gz) or raw TSV
  - ukb_ppp      : UKB-PPP REGENIE summary stats (CHROM, GENPOS, ALLELE0, ALLELE1, A1FREQ, BETA, SE, LOG10P)
  - finngen      : FinnGen R10/R11/R13 summary stats (#chrom, pos, ref, alt, rsids, pval, beta, sebeta, af_alt)
  - pan_ukbb_sas : Pan-UK Biobank South Asian subset (chr, pos, ref, alt, af_SAS, beta_SAS, se_SAS, neglog10_pval_SAS)

Example usage:
  python3 preprocess_gwas_loci.py \\
    --input raw/GCST90132314.h.tsv.gz \\
    --output data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz \\
    --format gwas_catalog

  python3 preprocess_gwas_loci.py \\
    --input raw/PCSK9_UKBPPP_chr1.gz \\
    --output data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz \\
    --format ukb_ppp \\
    --rsid-map raw/olink_rsid_map_mac5_info03_b0_7_chr1_patched_v2.tsv.gz
"""

from __future__ import annotations

import argparse
import gzip
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple


# ==============================================================================
# 1. CIS-WINDOW DEFINITIONS (+/- 500 kb buffer around gene body; Arm 1 trims to +/- 200 kb)
# ==============================================================================
WINDOWS_GRCH38: Dict[str, Tuple[int, int]] = {
    "1": (55_039_447 - 500_000, 55_064_852 + 500_000),      # PCSK9 (1p32.3)
    "6": (160_531_482 - 500_000, 160_664_275 + 500_000),    # LPA   (6q25.3)
}

# GRCh37 coordinates (used when filtering Pan-UK Biobank prior to liftover to GRCh38)
WINDOWS_GRCH37: Dict[str, Tuple[int, int]] = {
    "1": (55_505_221 - 500_000, 55_530_525 + 500_000),      # PCSK9 GRCh37
    "6": (160_952_515 - 500_000, 161_087_407 + 500_000),    # LPA   GRCh37
}

CANONICAL_HEADER = [
    "rsid",
    "chr",
    "pos_grch38",
    "effect_allele",
    "other_allele",
    "eaf",
    "beta",
    "se",
    "pval",
]


# ==============================================================================
# 2. HELPERS
# ==============================================================================
def open_maybe_gz(path: Path, mode: str = "rt"):
    """Open plain text or gzip/bgzip file transparently."""
    if path.suffix in {".gz", ".bgz"}:
        return gzip.open(path, mode, encoding="utf-8", errors="replace")
    return open(path, mode, encoding="utf-8", errors="replace")


def norm_chr(raw: str) -> str:
    """Normalize chromosome token ('chr6', 'CHR6', '6') -> '6'."""
    s = raw.strip()
    return s[3:] if s.lower().startswith("chr") else s


def pick_col(col_idx: Dict[str, int], candidates: List[str]) -> Optional[int]:
    """Return index of first matching column name (case-insensitive)."""
    lower_map = {k.lower(): v for k, v in col_idx.items()}
    for name in candidates:
        if name.lower() in lower_map:
            return lower_map[name.lower()]
    return None


def safe_float(val: str) -> Optional[float]:
    """Parse float safely, returning None on NA/empty/non-finite."""
    s = val.strip()
    if not s or s.upper() in {"NA", "NAN", ".", "NULL", "INF", "-INF"}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def neglog10_to_p(val: str) -> Optional[float]:
    """Convert -log10(p) (REGENIE LOG10P / Pan-UKBB neglog10_pval) to p-value."""
    x = safe_float(val)
    if x is None or x < 0:
        return None
    if x > 300.0:
        return 1e-300
    return 10.0 ** (-x)


def load_ukbppp_rsid_map(map_path: Optional[Path]) -> Dict[str, str]:
    """
    Optionally load UKB-PPP variant ID -> rsID lookup table (columns: ID, rsid).
    Only keeps entries on chromosomes 1 and 6 to minimize memory.
    """
    if map_path is None:
        return {}
    if not map_path.exists():
        raise FileNotFoundError(f"rsID map file not found: {map_path}")

    mapping: Dict[str, str] = {}
    with open_maybe_gz(map_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {h: i for i, h in enumerate(header)}
        id_i = pick_col(idx, ["ID", "variant", "variant_id"])
        rs_i = pick_col(idx, ["rsid", "rsID", "SNP"])
        if id_i is None or rs_i is None:
            raise ValueError(f"rsID map missing ID/rsid columns: {header}")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(id_i, rs_i):
                continue
            vid, rsid = parts[id_i], parts[rs_i]
            if vid.startswith(("1:", "6:")) and rsid.startswith("rs"):
                mapping[vid] = rsid
    print(f"[INFO] Loaded {len(mapping):,} chr1/chr6 rsIDs from {map_path.name}")
    return mapping


# ==============================================================================
# 3. FORMAT-SPECIFIC STREAMING CONVERTERS
# ==============================================================================
def preprocess_file(
    in_path: Path,
    out_path: Path,
    fmt: str,
    build: str = "GRCh38",
    rsid_map: Optional[Dict[str, str]] = None,
) -> int:
    """Stream raw summary stats, filter to PCSK9 & LPA cis-windows, and standardize."""
    windows = WINDOWS_GRCH37 if build.upper() == "GRCH37" else WINDOWS_GRCH38
    rsid_map = rsid_map or {}

    out_path.parent.mkdir(parents=True, exist_ok=True)
    written = 0

    with open_maybe_gz(in_path, "rt") as fin, gzip.open(out_path, "wt", encoding="utf-8") as fout:
        header_line = fin.readline().rstrip("\r\n")
        sep = "\t" if "\t" in header_line else None
        headers = header_line.split("\t") if sep == "\t" else header_line.split()
        col_idx = {h: i for i, h in enumerate(headers)}

        # Map format-specific columns
        if fmt == "gwas_catalog":
            c_chr  = pick_col(col_idx, ["hm_chrom", "chromosome", "chr", "CHROM"])
            c_pos  = pick_col(col_idx, ["hm_pos", "base_pair_location", "pos", "POS"])
            c_rsid = pick_col(col_idx, ["hm_rsid", "rsid", "variant_id", "SNP"])
            c_ea   = pick_col(col_idx, ["hm_effect_allele", "effect_allele", "A1", "alt"])
            c_oa   = pick_col(col_idx, ["hm_other_allele", "other_allele", "A2", "ref"])
            c_eaf  = pick_col(col_idx, ["hm_effect_allele_frequency", "effect_allele_frequency", "eaf", "af"])
            c_beta = pick_col(col_idx, ["hm_beta", "beta", "BETA"])
            c_or   = pick_col(col_idx, ["hm_odds_ratio", "odds_ratio", "OR"])
            c_se   = pick_col(col_idx, ["standard_error", "se", "SE"])
            c_pval = pick_col(col_idx, ["p_value", "pval", "P"])
            c_logp = None
        elif fmt == "ukb_ppp":
            c_chr  = pick_col(col_idx, ["CHROM", "chr"])
            c_pos  = pick_col(col_idx, ["GENPOS", "POS", "pos"])
            c_rsid = pick_col(col_idx, ["rsid", "ID"])
            c_ea   = pick_col(col_idx, ["ALLELE1", "effect_allele"])
            c_oa   = pick_col(col_idx, ["ALLELE0", "other_allele"])
            c_eaf  = pick_col(col_idx, ["A1FREQ", "eaf"])
            c_beta = pick_col(col_idx, ["BETA", "beta"])
            c_or   = None
            c_se   = pick_col(col_idx, ["SE", "se"])
            c_pval = pick_col(col_idx, ["P", "pval"])
            c_logp = pick_col(col_idx, ["LOG10P", "neglog10_pval"])
        elif fmt == "finngen":
            c_chr  = pick_col(col_idx, ["#chrom", "chrom", "chr"])
            c_pos  = pick_col(col_idx, ["pos", "POS"])
            c_rsid = pick_col(col_idx, ["rsids", "rsid"])
            c_ea   = pick_col(col_idx, ["alt", "ALT"])
            c_oa   = pick_col(col_idx, ["ref", "REF"])
            c_eaf  = pick_col(col_idx, ["af_alt", "af_alt_cases", "eaf"])
            c_beta = pick_col(col_idx, ["beta", "BETA"])
            c_or   = None
            c_se   = pick_col(col_idx, ["sebeta", "se", "SE"])
            c_pval = pick_col(col_idx, ["pval", "p_value"])
            c_logp = None
        elif fmt == "pan_ukbb_sas":
            c_chr  = pick_col(col_idx, ["chr", "CHROM"])
            c_pos  = pick_col(col_idx, ["pos", "POS"])
            c_rsid = pick_col(col_idx, ["rsid", "SNP"])  # May be absent in raw Pan-UKBB
            c_ea   = pick_col(col_idx, ["alt", "ALT"])
            c_oa   = pick_col(col_idx, ["ref", "REF"])
            c_eaf  = pick_col(col_idx, ["af_CSA", "af_SAS", "af_controls_CSA", "af_controls_SAS", "af_cases_CSA", "af_cases_SAS"])
            c_beta = pick_col(col_idx, ["beta_CSA", "beta_SAS"])
            c_or   = None
            c_se   = pick_col(col_idx, ["se_CSA", "se_SAS"])
            c_pval = pick_col(col_idx, ["pval_CSA", "pval_SAS"])
            c_logp = pick_col(col_idx, ["neglog10_pval_CSA", "neglog10_pval_SAS"])
        else:
            raise ValueError(f"Unsupported format: {fmt}")

        required = [("chr", c_chr), ("pos", c_pos), ("ea", c_ea), ("oa", c_oa), ("se", c_se)]
        missing = [name for name, idx in required if idx is None]
        if missing:
            raise ValueError(f"Missing required columns {missing} in {in_path.name}. Found: {headers}")
        if c_beta is None and c_or is None:
            raise ValueError(f"Neither beta nor odds_ratio column found in {in_path.name}.")
        if c_pval is None and c_logp is None:
            raise ValueError(f"Neither pval nor LOG10P/neglog10_pval column found in {in_path.name}.")

        fout.write("\t".join(CANONICAL_HEADER) + "\n")

        for line in fin:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t") if sep == "\t" else line.split()
            if len(parts) <= max(c_chr, c_pos, c_ea, c_oa, c_se):
                continue

            chrom = norm_chr(parts[c_chr])
            if chrom not in windows:
                continue

            try:
                pos = int(float(parts[c_pos]))
            except ValueError:
                continue

            win_start, win_end = windows[chrom]
            if pos < win_start or pos > win_end:
                continue

            ea = parts[c_ea].strip().upper()
            oa = parts[c_oa].strip().upper()
            if len(ea) != 1 or len(oa) != 1:
                continue  # Keep biallelic SNPs

            # Resolve beta (convert OR -> log(OR) if needed)
            beta = safe_float(parts[c_beta]) if c_beta is not None else None
            if beta is None and c_or is not None:
                or_val = safe_float(parts[c_or])
                if or_val is not None and or_val > 0:
                    beta = math.log(or_val)

            se = safe_float(parts[c_se])
            if beta is None or se is None or se <= 0:
                continue

            # Resolve p-value
            pval = safe_float(parts[c_pval]) if c_pval is not None else None
            if pval is None and c_logp is not None:
                pval = neglog10_to_p(parts[c_logp])
            if pval is None:
                continue

            eaf = safe_float(parts[c_eaf]) if c_eaf is not None else None
            eaf_str = f"{eaf:.6g}" if eaf is not None else "NA"

            # Resolve rsID
            raw_id = parts[c_rsid].strip() if c_rsid is not None and c_rsid < len(parts) else ""
            if fmt == "finngen" and "," in raw_id:
                raw_id = raw_id.split(",")[0].strip()
            if fmt == "ukb_ppp" and not raw_id.startswith("rs"):
                raw_id = rsid_map.get(raw_id, raw_id)
            if not raw_id or raw_id in {".", "NA"}:
                raw_id = f"chr{chrom}:{pos}:{oa}:{ea}"

            fout.write(
                f"{raw_id}\t{chrom}\t{pos}\t{ea}\t{oa}\t{eaf_str}\t{beta:.6g}\t{se:.6g}\t{pval:.6e}\n"
            )
            written += 1

    print(f"[DONE] {in_path.name} -> {out_path} ({written:,} cis-window SNPs retained)")
    return written


# ==============================================================================
# 4. CLI ENTRY POINT
# ==============================================================================
def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract PCSK9 (chr1) and LPA (chr6) cis-windows and standardize GWAS summary stats."
    )
    parser.add_argument("--input", required=True, type=Path, help="Raw GWAS/pQTL summary statistics file (.tsv/.gz/.bgz)")
    parser.add_argument("--output", required=True, type=Path, help="Output standardized .tsv.gz path")
    parser.add_argument(
        "--format",
        required=True,
        choices=["gwas_catalog", "ukb_ppp", "finngen", "pan_ukbb_sas"],
        help="Source consortium format",
    )
    parser.add_argument(
        "--build",
        default="GRCh38",
        choices=["GRCh38", "GRCh37"],
        help="Coordinate build of the input file (use GRCh37 for raw Pan-UKBB before liftover)",
    )
    parser.add_argument(
        "--rsid-map",
        default=None,
        type=Path,
        help="Optional UKB-PPP olink_rsid_map TSV.GZ to convert CHR:POS:A0:A1 IDs to rsIDs",
    )
    args = parser.parse_args()

    rsid_map = load_ukbppp_rsid_map(args.rsid_map) if args.rsid_map else None
    preprocess_file(
        in_path=args.input,
        out_path=args.output,
        fmt=args.format,
        build=args.build,
        rsid_map=rsid_map,
    )


if __name__ == "__main__":
    main()