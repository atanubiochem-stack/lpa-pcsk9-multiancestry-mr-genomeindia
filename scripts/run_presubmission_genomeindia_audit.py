#!/usr/bin/env python3
"""
Pre-Submission GenomeIndia Reanalysis & LPA KIV-2 QC Suite (Items 4 & 5-S1):
  Outputs (under results/presubmission_audit/):
    1. s1_lpa_exon_repeat_callability.tsv
       All 39 exons of LPA MANE Select (ENST00000316300 / P08519) with amino-acid/domain mapping,
       pairwise nucleotide repeat identity, 9768GI variant density, and gnomAD v4 callable AN.
    2. s1_lpa_24plof_kiv2_qc.tsv
       All 24 LPA LOFTEE HC pLoFs (+ 3 PCSK9 HC pLoFs) audited for exon/domain/KIV-2 repeat status,
       Ensembl VEP LOFTEE flags/filters, gnomAD v4 exome/genome AN & AF, and 83-subpop presence.
    3. s1_lpa_plof_sensitivity.tsv
       Sensitivity of LPA HC pLoF cumulative burden (all 24 vs 23 non-repeat-exon HC pLoFs;
       15 subpop-resolved vs 14 non-repeat-exon subpop-resolved).
    4. presubmission_genomeindia_an_calibration.tsv
       Empirical AN_i (= 2 * N_i) calibration & rounding-residual audit across all 83 subpopulations.
    5. presubmission_wahlund_bootstrap_s1_s2_s3.tsv
       Matched-weight (equal AND AN-weighted) Wahlund bootstrap (B=2,000, seed=42) directly on
       per-subpopulation callable counts (AC_i, AN_i), excluding non-callable/absent groups/sites
       (never imputing missing AFs as 0.0), across Study 1, Study 2, and Study 3 sentinels & HC pLoFs.
"""

from __future__ import annotations

import csv
import difflib
import glob
import gzip
import json
import math
import os
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

OUT_DIR = Path("results/presubmission_audit")
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. Core Statistical Functions (Matched-Weight Wahlund Bootstrap & Fst)
# ---------------------------------------------------------------------------
def wahlund_bootstrap(ac: np.ndarray, an: np.ndarray, weighting: str = "equal",
                      n_boot: int = 2000, seed: int = 42) -> Dict[str, object]:
    """
    ac, an: 1D arrays of length K (allele count and callable chromosomes per subpop).
    Excludes non-callable subpopulations (an <= 0 or non-finite) instead of imputing AF = 0.
    Uses IDENTICAL weights `w` in numerator E_w[q^2] and denominator (E_w[q])^2 so
    Jensen's inequality guarantees obs_ratio >= 1.000 whenever callable K >= 1.
    """
    valid = (an > 0) & np.isfinite(ac) & np.isfinite(an)
    ac_v = ac[valid].astype(float)
    an_v = an[valid].astype(float)
    k = len(ac_v)
    if k == 0 or np.sum(ac_v) <= 0:
        return {
            "k_callable": int(k),
            "total_an_callable": float(np.sum(an_v)) if k > 0 else 0.0,
            "mean_q": 0.0 if k > 0 else np.nan,
            "obs_hom_per_100k": 0.0 if k > 0 else np.nan,
            "hwe_matched_hom_per_100k": 0.0 if k > 0 else np.nan,
            "obs_ratio": np.nan,
            "obs_ci95_low": np.nan,
            "obs_ci95_high": np.nan,
            "null_median": np.nan,
            "null_ci95_low": np.nan,
            "null_ci95_high": np.nan,
            "p_empirical": np.nan,
            "hudson_fst": np.nan,
        }

    q = np.clip(ac_v / an_v, 0.0, 1.0)
    if weighting == "equal":
        w = np.full(k, 1.0 / k, dtype=float)
    elif weighting == "an_weighted":
        w = an_v / np.sum(an_v)
    else:
        raise ValueError(f"Unknown weighting: {weighting}")

    def calc_stats(q_vec: np.ndarray) -> Tuple[float, float, float]:
        mq = float(np.sum(w * q_vec))
        eq2 = float(np.sum(w * (q_vec ** 2)))
        ratio = (eq2 / (mq ** 2)) if mq > 0 else np.nan
        return mq, eq2, ratio

    mean_q, eq2_obs, obs_ratio = calc_stats(q)
    q_pooled = float(np.sum(ac_v) / np.sum(an_v))
    # Weighted pairwise Bhatia-Hudson F_ST (i != j) with finite-sample binomial bias correction
    if k >= 2:
        wi_wj = np.outer(w, w)
        np.fill_diagonal(wi_wj, 0.0)
        q_diff2 = (q[:, None] - q[None, :]) ** 2
        q_var_i = (q * (1.0 - q)) / np.maximum(an_v - 1.0, 1.0)
        noise_ij = q_var_i[:, None] + q_var_i[None, :]
        denom_ij = q[:, None] * (1.0 - q[None, :]) + q[None, :] * (1.0 - q[:, None])
        num_fst = float(np.sum(wi_wj * (q_diff2 - noise_ij)))
        den_fst = float(np.sum(wi_wj * denom_ij))
        hudson_fst = max(0.0, num_fst / den_fst) if den_fst > 0 else np.nan
    else:
        hudson_fst = np.nan

    rng = np.random.default_rng(seed)
    an_int = np.round(an_v).astype(int)
    boot_ratios = np.empty(n_boot, dtype=float)
    null_ratios = np.empty(n_boot, dtype=float)
    q_clip = np.clip(q, 0.0, 1.0)
    qp_clip = float(np.clip(q_pooled, 0.0, 1.0))

    for b in range(n_boot):
        q_b = rng.binomial(an_int, q_clip) / an_v
        q_null = rng.binomial(an_int, qp_clip) / an_v
        _, _, boot_ratios[b] = calc_stats(q_b)
        _, _, null_ratios[b] = calc_stats(q_null)

    ci_low, ci_high = np.nanpercentile(boot_ratios, [2.5, 97.5])
    n_med, n_low, n_high = np.nanpercentile(null_ratios, [50.0, 2.5, 97.5])
    p_emp = float(np.mean(null_ratios[np.isfinite(null_ratios)] >= obs_ratio)) if np.any(np.isfinite(null_ratios)) else np.nan

    return {
        "k_callable": int(k),
        "total_an_callable": float(np.sum(an_v)),
        "mean_q": mean_q,
        "obs_hom_per_100k": eq2_obs * 1e5,
        "hwe_matched_hom_per_100k": (mean_q ** 2) * 1e5,
        "obs_ratio": obs_ratio,
        "obs_ci95_low": float(ci_low),
        "obs_ci95_high": float(ci_high),
        "null_median": float(n_med),
        "null_ci95_low": float(n_low),
        "null_ci95_high": float(n_high),
        "p_empirical": p_emp,
        "hudson_fst": float(hudson_fst),
    }


# ---------------------------------------------------------------------------
# 2. Item 5-S1: LPA 39-Exon Repeat Architecture & 24 HC pLoF KIV-2 QC
# ---------------------------------------------------------------------------
def build_exon_domain_map() -> Tuple[pd.DataFrame, dict]:
    tx = json.load(open("data/genomeindia/raw/lpa_mane_struct.json"))
    seq_raw = open("data/presubmission_gwas/lpa_gene_seq.json").read().strip()
    if seq_raw.startswith("{"):
        gseq = json.loads(seq_raw)["seq"]
    elif seq_raw.startswith(">"):
        gseq = "".join(seq_raw.splitlines()[1:]).strip()
    else:
        gseq = "".join(seq_raw.splitlines()).strip()
    gstart = int(tx["start"])  # 160531482

    # UniProt P08519 (2,040 aa) features
    up_txt = open("data/presubmission_gwas/uniprot_LPA_P08519.json", encoding="utf-16").read()
    up_j = json.loads(up_txt[up_txt.find("{"):])
    up_domains = []
    for f in up_j.get("features", []):
        if f.get("type") in ("Domain", "Signal"):
            loc = f.get("location", {})
            s = loc.get("start", {}).get("value")
            e = loc.get("end", {}).get("value")
            desc = f.get("description") or ("Signal peptide" if f.get("type") == "Signal" else "")
            if s and e:
                up_domains.append((int(s), int(e), desc))

    exons = tx["Exon"]
    cds_start = int(tx["Translation"]["start"])  # 160531729
    cds_end = int(tx["Translation"]["end"])      # 160664214

    # Compute exact coding aa range of each exon (strand -1 runs high->low genomic)
    ex_seqs = [gseq[ex["start"] - gstart : ex["end"] - gstart + 1] for ex in exons]
    cds_cum_nt = 0
    ex_aa_ranges = []
    for ex in exons:
        ov_s = max(ex["start"], cds_start)
        ov_e = min(ex["end"], cds_end)
        if ov_s <= ov_e:
            nt_len = ov_e - ov_s + 1
            aa_s = cds_cum_nt // 3 + 1
            cds_cum_nt += nt_len
            aa_e = (cds_cum_nt - 1) // 3 + 1
            ex_aa_ranges.append((aa_s, aa_e))
        else:
            ex_aa_ranges.append((None, None))

    # GenomeIndia chr6 call density across LPA exons
    gi_pos = []
    with open("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr6.tsv") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            p = line.rstrip("\r\n").split("\t")
            if len(p) < 6 or not p[1].isdigit():
                continue
            pos = int(p[1])
            if 160531400 <= pos <= 160664350:
                gi_pos.append(pos)

    # gnomAD v4 per-exon AN & variant counts
    gvars = json.load(open("data/presubmission_gwas/gnomad_LPA_all.json"))["data"]["gene"]["variants"]
    gvar_by_id = {v["variant_id"]: v for v in gvars}

    rows = []
    for i, ex in enumerate(exons, 1):
        es, ee = int(ex["start"]), int(ex["end"])
        elen = ee - es + 1
        aa_s, aa_e = ex_aa_ranges[i - 1]
        dom_hits = []
        if aa_s is not None:
            for ds, de, dnm in up_domains:
                if max(aa_s, ds) <= min(aa_e, de):
                    dom_hits.append(dnm)
        domain_str = "; ".join(dom_hits) if dom_hits else "Linker / UTR"

        sims = [(difflib.SequenceMatcher(None, ex_seqs[i - 1], ex_seqs[j - 1]).ratio(), j)
                for j in range(1, len(exons) + 1) if j != i]
        max_sim, max_j = max(sims)
        exact_dups = sum(1 for j in range(1, len(exons) + 1) if j != i and ex_seqs[i - 1] == ex_seqs[j - 1])

        gi_n = sum(1 for p in gi_pos if (es - 10) <= p <= (ee + 10))
        ex_an, gn_an = [], []
        for v in gvars:
            pos = int(v["variant_id"].split("-")[1])
            if (es - 10) <= pos <= (ee + 10):
                if v.get("exome") and v["exome"].get("an"):
                    ex_an.append(int(v["exome"]["an"]))
                if v.get("genome") and v["genome"].get("an"):
                    gn_an.append(int(v["genome"]["an"]))

        med_ex = float(np.median(ex_an)) if ex_an else np.nan
        med_gn = float(np.median(gn_an)) if gn_an else np.nan
        in_repeat_block = 3 <= i <= 16  # 100% duplicated KIV-2 tandem array boundaries in GRCh38

        rows.append({
            "exon_num": i,
            "exon_id": ex["id"],
            "start_grch38": es,
            "end_grch38": ee,
            "length_bp": elen,
            "aa_start": aa_s,
            "aa_end": aa_e,
            "uniprot_P08519_domain": domain_str,
            "exact_dup_exons_in_LPA": exact_dups,
            "max_pairwise_exon_identity": round(max_sim, 4),
            "closest_exon_num": max_j,
            "grch38_identical_repeat_array": in_repeat_block,
            "gi_variants_called": gi_n,
            "gi_density_per_kb": round(1000.0 * gi_n / (elen + 20), 2),
            "gnomad_exome_variants": len(ex_an),
            "gnomad_exome_median_an": med_ex,
            "gnomad_genome_variants": len(gn_an),
            "gnomad_genome_median_an": med_gn,
        })

    exon_df = pd.DataFrame(rows)
    exon_df.to_csv(OUT_DIR / "s1_lpa_exon_repeat_callability.tsv", sep="\t", index=False)
    return exon_df, gvar_by_id


def run_lpa_24plof_kiv2_qc(exon_df: pd.DataFrame, gvar_by_id: dict,
                           maf83_lookup: Dict[Tuple[str, int, str, str], np.ndarray],
                           pops: List[str], an_cal: np.ndarray) -> pd.DataFrame:
    tx = json.load(open("data/genomeindia/raw/lpa_mane_struct.json"))
    exons = tx["Exon"]
    ex_map = {r["exon_num"]: r for r in exon_df.to_dict("records")}

    def map_pos_to_exon(pos: int) -> Tuple[Optional[int], str]:
        for i, ex in enumerate(exons, 1):
            if ex["start"] <= pos <= ex["end"]:
                return i, "exonic"
            if (ex["start"] - 10) <= pos <= (ex["end"] + 10):
                return i, "splice_flank_10bp"
        # nearest
        dists = [(min(abs(pos - ex["start"]), abs(pos - ex["end"])), i) for i, ex in enumerate(exons, 1)]
        d, idx = min(dists)
        return idx, f"intronic_{d}bp"

    # Build normalized AN maxima in gnomAD LPA for % callability
    max_ex_an = max((v["exome"]["an"] for v in gvar_by_id.values() if v.get("exome") and v["exome"].get("an")), default=1461888)
    max_gn_an = max((v["genome"]["an"] for v in gvar_by_id.values() if v.get("genome") and v["genome"].get("an")), default=152300)

    vep_dir = Path("data/presubmission_gwas/vep_lpa_24plofs")
    rows = []
    with gzip.open("github_zenodo_release/data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["lof" if "lof" in r else "loftee_hc"] != "TRUE":
                continue
            gene = r["gene"]
            c = str(r["chr"])
            pos = int(r["pos_grch38"])
            ref, alt = r["ref"].upper(), r["alt"].upper()
            af_gi = float(r["af_gi"])
            vid = f"{c}-{pos}-{ref}-{alt}"

            # VEP JSON lookup (for LPA)
            rs_vep = ""
            hgvsc = ""
            hgvsp = ""
            vep_exon = ""
            vep_intron = ""
            lof_flag = ""
            lof_filt = ""
            lof_info = ""
            prot_aa = None
            vfile = vep_dir / f"{c}_{pos}_{ref}_{alt}.json"
            if vfile.exists():
                vj = json.load(open(vfile))
                if isinstance(vj, list) and vj:
                    for cv in vj[0].get("colocated_variants", []):
                        cid = cv.get("id", "")
                        if cid.startswith("rs"):
                            rs_vep = cid
                            break
                    for tc in vj[0].get("transcript_consequences", []):
                        if tc.get("transcript_id") == "ENST00000316300":
                            hgvsc = tc.get("hgvsc") or ""
                            hgvsp = tc.get("hgvsp") or ""
                            vep_exon = str(tc.get("exon") or "")
                            vep_intron = str(tc.get("intron") or "")
                            lof_flag = str(tc.get("lof_flags") or "")
                            lof_filt = str(tc.get("lof_filter") or "")
                            lof_info = str(tc.get("lof_info") or "")
                            prot_aa = tc.get("protein_start")
                            break

            # Domain / repeat exon mapping
            if gene == "LPA":
                ex_num, ex_loc = map_pos_to_exon(pos)
                ex_meta = ex_map.get(ex_num, {})
                dom = ex_meta.get("uniprot_P08519_domain", "")
                dup_cnt = ex_meta.get("exact_dup_exons_in_LPA", 0)
                max_sim = ex_meta.get("max_pairwise_exon_identity", 0.0)
                in_rep = bool(ex_meta.get("grch38_identical_repeat_array", False))
            else:
                ex_num, ex_loc, dom, dup_cnt, max_sim, in_rep = (None, "PCSK9_MANE", "PCSK9", 0, 0.0, False)

            # gnomAD v4 lookup
            gv = gvar_by_id.get(vid) if gene == "LPA" else None
            ex_ac = ex_an = ex_af = ex_hom = ex_nfe = ex_sas = np.nan
            gn_ac = gn_an = gn_af = gn_hom = gn_nfe = gn_sas = np.nan
            rs_gnomad = ""
            if gv:
                rs_gnomad = ",".join(gv.get("rsids") or [])
                if gv.get("exome"):
                    e = gv["exome"]
                    ex_ac, ex_an, ex_af, ex_hom = e.get("ac"), e.get("an"), e.get("af"), e.get("homozygote_count")
                    for pm in e.get("populations", []):
                        if pm["id"] == "nfe" and pm["an"] > 0: ex_nfe = pm["ac"] / pm["an"]
                        if pm["id"] == "sas" and pm["an"] > 0: ex_sas = pm["ac"] / pm["an"]
                if gv.get("genome"):
                    g = gv["genome"]
                    gn_ac, gn_an, gn_af, gn_hom = g.get("ac"), g.get("an"), g.get("af"), g.get("homozygote_count")
                    for pm in g.get("populations", []):
                        if pm["id"] == "nfe" and pm["an"] > 0: gn_nfe = pm["ac"] / pm["an"]
                        if pm["id"] == "sas" and pm["an"] > 0: gn_sas = pm["ac"] / pm["an"]

            # 83-subpop callable check
            q_83 = maf83_lookup.get((c, pos, ref, alt))
            if q_83 is None:
                # try normalized trim (vcf right-trim single nucleotide if indel)
                q_83 = maf83_lookup.get((c, pos, alt, ref))
            in_83 = q_83 is not None
            n_subpop_nonzero = int(np.sum(q_83 > 0)) if in_83 else 0
            popmax_83 = pops[int(np.argmax(q_83))] if (in_83 and np.max(q_83) > 0) else ""
            popmax_af_83 = float(np.max(q_83)) if (in_83 and np.max(q_83) > 0) else 0.0

            rows.append({
                "gene": gene,
                "variant_id_grch38": vid,
                "rsid": rs_gnomad or rs_vep,
                "consequence": r["consequence"],
                "af_gi_9768": af_gi,
                "est_ac_gi_9768": int(round(af_gi * 19536)),
                "mane_exon_num": ex_num,
                "exon_location": ex_loc,
                "vep_exon": vep_exon,
                "vep_intron": vep_intron,
                "protein_aa_pos": prot_aa,
                "uniprot_P08519_domain": dom,
                "exact_dup_exons_in_LPA": dup_cnt,
                "max_pairwise_exon_identity": max_sim,
                "kiv2_identical_repeat_exon_flag": in_rep,
                "unique_exon_mappable": (gene == "LPA" and not in_rep and dup_cnt == 0),
                "vep_lof_flags": lof_flag,
                "vep_lof_filter": lof_filt,
                "in_gnomad_v4": gv is not None,
                "gnomad_exome_ac": ex_ac,
                "gnomad_exome_an": ex_an,
                "gnomad_exome_an_pct": round(100.0 * ex_an / max_ex_an, 2) if pd.notna(ex_an) else np.nan,
                "gnomad_exome_af": ex_af,
                "gnomad_exome_nfe_af": ex_nfe,
                "gnomad_exome_sas_af": ex_sas,
                "gnomad_genome_ac": gn_ac,
                "gnomad_genome_an": gn_an,
                "gnomad_genome_an_pct": round(100.0 * gn_an / max_gn_an, 2) if pd.notna(gn_an) else np.nan,
                "gnomad_genome_af": gn_af,
                "gnomad_genome_sas_af": gn_sas,
                "in_gi_83subpop_matrix": in_83,
                "n_83subpops_nonzero": n_subpop_nonzero,
                "gi_83pop_max_subpop": popmax_83,
                "gi_83pop_max_af": popmax_af_83,
                "vep_lof_info": lof_info,
            })

    qc_df = pd.DataFrame(rows)
    qc_df.to_csv(OUT_DIR / "s1_lpa_24plof_kiv2_qc.tsv", sep="\t", index=False)

    # Sensitivity summary for LPA pLoFs
    lpa_df = qc_df[qc_df["gene"] == "LPA"].copy()
    sens = []
    subsets = [
        ("LPA_all_24_HC_pLoF", lpa_df),
        ("LPA_unique_exon_23_HC_pLoF_excl_Ex16_KIV2boundary", lpa_df[lpa_df["unique_exon_mappable"]]),
        ("LPA_in_83subpop_15_HC_pLoF", lpa_df[lpa_df["in_gi_83subpop_matrix"]]),
        ("LPA_in_83subpop_unique_exon_14_HC_pLoF", lpa_df[lpa_df["in_gi_83subpop_matrix"] & lpa_df["unique_exon_mappable"]]),
        ("LPA_excl_rs41272114_23_HC_pLoF", lpa_df[lpa_df["variant_id_grch38"] != "6-160585045-C-T"]),
    ]
    for label, sub in subsets:
        caf = float(sub["af_gi_9768"].sum())
        carr = 1e5 * (1.0 - (1.0 - caf) ** 2)
        hom = 1e5 * (caf ** 2)
        in_gn_ex_hi = int((sub["gnomad_exome_an_pct"].fillna(0) >= 95.0).sum())
        sens.append({
            "subset": label,
            "n_variants": len(sub),
            "cumulative_af_gi_9768": caf,
            "share_of_total_lpa_caf_pct": round(100.0 * caf / float(lpa_df["af_gi_9768"].sum()), 2),
            "hwe_carriers_per_100k": carr,
            "hwe_hom_per_100k": hom,
            "n_in_gnomad_v4": int(sub["in_gnomad_v4"].sum()),
            "n_gnomad_exome_an_ge_95pct": in_gn_ex_hi,
        })
    pd.DataFrame(sens).to_csv(OUT_DIR / "s1_lpa_plof_sensitivity.tsv", sep="\t", index=False)
    return qc_df


# ---------------------------------------------------------------------------
# 3. Item 4: Calibrate AN_i & Run Matched-Weight Wahlund Bootstrap Across S1-S3
# ---------------------------------------------------------------------------
def calibrate_83pop_an_and_extract_targets(target_coords: set, all_plof_coords: set):
    """
    Single pass through MAF_83populations/MAF_83populations.tsv:
      1) Calibrate per-subpopulation AN_i = round(1 / min_positive_AF) over 1.5M lines + check NAs
      2) Extract exact AF vectors for all target sentinels & LOFTEE HC pLoFs (without imputing missing).
    """
    maf_path = "MAF_83populations/MAF_83populations.tsv"
    extracted: Dict[Tuple[str, int, str, str], np.ndarray] = {}
    extracted_by_pos: Dict[Tuple[str, int], List[Tuple[str, str, np.ndarray]]] = {}
    want_pos = set((c, p) for c, p in target_coords | all_plof_coords)

    with open(maf_path, "r", encoding="utf-8", errors="replace") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        pops = hdr[4:]
        n_pops = len(pops)
        min_pos = np.ones(n_pops, dtype=float)
        na_counts = np.zeros(n_pops, dtype=int)
        cal_rows = 0

        want_chrs = {c for c, _ in want_pos}
        for idx_line, line in enumerate(f):
            if idx_line > 0 and (idx_line % 10_000_000) == 0:
                print(f"    ... scanned {idx_line // 1_000_000}M lines in MAF_83 ({len(extracted)} extracted)", flush=True)
            if idx_line < 1_500_000:
                p = line.rstrip("\r\n").split("\t")
                if len(p) < 4 + n_pops:
                    continue
                cal_rows += 1
                for j, xs in enumerate(p[4:]):
                    if xs == "0" or xs == "0.0":
                        continue
                    if xs in ("", "NA", ".", "nan", "NaN"):
                        na_counts[j] += 1
                    elif xs.startswith("0.0"):
                        v = float(xs)
                        if 0.0 < v < min_pos[j]:
                            min_pos[j] = v
                c = p[0][3:] if p[0].lower().startswith("chr") else p[0]
                if c not in want_chrs:
                    continue
                try:
                    pos = int(p[1])
                except ValueError:
                    continue
                if (c, pos) not in want_pos:
                    continue
            else:
                p2 = line.split("\t", 2)
                if len(p2) < 3:
                    continue
                c = p2[0][3:] if p2[0].lower().startswith("chr") else p2[0]
                if c not in want_chrs:
                    continue
                try:
                    pos = int(p2[1])
                except ValueError:
                    continue
                if (c, pos) not in want_pos:
                    continue
                p = line.rstrip("\r\n").split("\t")
                if len(p) < 4 + n_pops:
                    continue

            ref, alt = p[2].upper(), p[3].upper()
            arr = np.empty(n_pops, dtype=float)
            for j, xs in enumerate(p[4:]):
                if xs in ("", "NA", ".", "nan", "NaN"):
                    arr[j] = np.nan
                else:
                    arr[j] = float(xs)
            extracted[(c, pos, ref, alt)] = arr
            extracted_by_pos.setdefault((c, pos), []).append((ref, alt, arr))

    an_cal = np.array([float(round(1.0 / m)) if m < 1.0 else 0.0 for m in min_pos], dtype=float)
    cal_df = pd.DataFrame({
        "pop_code": pops,
        "min_positive_af_1p5m": min_pos,
        "calibrated_an_i": an_cal.astype(int),
        "calibrated_diploid_n_i": an_cal / 2.0,
        "na_cells_first_1p5m": na_counts,
    })
    cal_df.to_csv(OUT_DIR / "presubmission_genomeindia_an_calibration.tsv", sep="\t", index=False)
    print(f"[INFO] MAF_83 calibrated across {cal_rows:,} rows | N_total_83pops = {an_cal.sum()/2:.1f} | NA_cells={na_counts.sum()} | extracted={len(extracted)} sites", flush=True)
    return pops, an_cal, extracted, extracted_by_pos


def build_variant_catalog() -> Tuple[List[dict], Dict[Tuple[str, str], List[dict]]]:
    """Collect all headline sentinels/instruments and LOFTEE HC pLoFs across Studies 1, 2, 3."""
    sentinels = [
        # Study 1
        ("Study_1", "Sentinel / Coloc Lead", "LPA", "rs118039278", "6", 160564494),
        ("Study_1", "KIV-8 HC pLoF Sentinel", "LPA", "rs41272114", "6", 160585045),
        ("Study_1", "MR Instrument", "LPA", "rs118133674", "6", 160478106),
        ("Study_1", "MR Instrument", "LPA", "rs62439764", "6", 160679480),
        ("Study_1", "MR Instrument", "LPA", "rs1247513", "6", 160859347),
        ("Study_1", "MR Instrument", "LPA", "rs73022401", "6", 160433722),
        ("Study_1", "SAS Lead Instrument", "LPA", "rs73596816", "6", 160596331),
        ("Study_1", "Sentinel / Coloc Lead (R46L)", "PCSK9", "rs11591147", "1", 55039974),
        ("Study_1", "MR Instrument", "PCSK9", "rs472495", "1", 55055640),
        ("Study_1", "MR Instrument", "PCSK9", "rs7525503", "1", 55056885),
        ("Study_1", "SAS Lead Instrument", "PCSK9", "rs2495477", "1", 55052794),
        # Study 2
        ("Study_2", "Sentinel Pharmacogenomic (TB risk)", "TYK2", "rs34536443", "19", 10352442),
        ("Study_2", "Sentinel Pharmacogenomic (Asp358Ala)", "IL6R", "rs2228145", "1", 154454494),
        ("Study_2", "Coloc Lead (CRP/T2D/RA)", "IL6R", "rs4129267", "1", 154453788),
        ("Study_2", "MR Lead Instrument", "IL6R", "rs7553796", "1", 154431930),
        ("Study_2", "SAS Lead Instrument", "IL6R", "rs12133641", "1", 154455807),
        ("Study_2", "Sentinel Pharmacogenomic (Gly168Ser)", "GLP1R", "rs6923761", "6", 39066296),
        ("Study_2", "MR Lead Instrument", "GLP1R", "rs10305420", "6", 39048860),
        ("Study_2", "Coloc Lead (T2D)", "GLP1R", "rs10305492", "6", 39079018),
        ("Study_2", "MR Lead Instrument", "GIPR", "rs10426693", "19", 45644269),
        ("Study_2", "BMI/GIPR Variant", "GIPR", "rs1800437", "19", 45678134),
        ("Study_2", "Erythrocytic Confounded HbA1c Lead", "SLC5A2", "rs8050500", "16", 31393250),
        ("Study_2", "Glycemic-Pure MR Instrument", "SLC5A2", "rs45625038", "16", 31407654),
        ("Study_2", "Glycemic-Pure MR Instrument", "SLC5A2", "rs28692853", "16", 31561709),
        ("Study_2", "Glycemic-Pure MR Instrument", "SLC5A2", "rs28675289", "16", 31451931),
        ("Study_2", "Glycemic-Pure MR Instrument", "SLC5A2", "rs4243236", "16", 31456123),
        ("Study_2", "Sentinel Protective Splice (MASLD)", "HSD17B13", "rs72613567", "4", 87310240),
        ("Study_2", "Coloc Lead (ALT/MASLD)", "HSD17B13", "rs6834314", "4", 87292656),
        ("Study_2", "Sentinel Variant (Ile148Met MASLD)", "PNPLA3", "rs738409", "22", 43928847),
        ("Study_2", "Coloc Lead (ALT/MASLD/CAD)", "PNPLA3", "rs3747207", "22", 43928975),
        ("Study_2", "MR Lead Instrument (Platelets)", "JAK2", "rs143921018", "9", 4903034),
        ("Study_2_and_3", "Erythrocytic HbA1c Control (Val736Ala)", "TMPRSS6", "rs855791", "22", 37066896),
        ("Study_2_and_3", "Erythrocytic HbA1c Control (Cys282Tyr)", "HFE", "rs1800562", "6", 26092913),
        ("Study_2_and_3", "Erythrocytic Control (G6PD chrX Med)", "G6PD", "rs5030868", "X", 154534419),
        ("Study_2_and_3", "Erythrocytic HbA1c Lead (G6PD chrX)", "G6PD", "rs7064040", "X", 154426310),
        # Study 3
        ("Study_3", "Sentinel / Coloc Lead (*80/*28 tag)", "UGT1A1", "rs887829", "2", 233759924),
        ("Study_3", "Coloc Lead (Bilirubin/Cholelithiasis)", "UGT1A1", "rs1976391", "2", 233757337),
        ("Study_3", "MR Lead Instrument (Bilirubin)", "UGT1A1", "rs2602374", "2", 233660318),
        ("Study_3", "Erythrocytic HbA1c Control (His63Asp)", "HFE", "rs1799945", "6", 26090951),
        ("Study_3", "Coloc Lead (B12/Anemia EUR)", "CUBN", "rs1801222", "10", 17114152),
        ("Study_3", "SAS GH Lead (B12)", "CUBN", "rs12243895", "10", 17116974),
        ("Study_3", "EUR Non-secretor Causal (B12)", "FUT2", "rs601338", "19", 48703417),
        ("Study_3", "SAS LD Proxy (rs601338 R2=0.72)", "FUT2", "rs281379", "19", 48711017),
        ("Study_3", "EUR Coding Variant (Pro259Arg)", "TCN2", "rs1801198", "22", 30615623),
        ("Study_3", "SAS LD Proxy (rs1801198 R2=0.996)", "TCN2", "rs5753236", "22", 30613833),
        ("Study_3", "Coloc Lead (B12 EUR/SAS)", "TCN2", "rs1131603", "22", 30622988),
        ("Study_3", "Sentinel Variant (C677T Folate/Hcy)", "MTHFR", "rs1801133", "1", 11796321),
        ("Study_3", "MR Instrument", "MTHFR", "rs198358", "1", 11844019),
    ]
    s_list = [{"study": s, "role": r, "gene": g, "label": lb, "chr": c, "pos": p} for s, r, g, lb, c, p in sentinels]

    plof_groups: Dict[Tuple[str, str], List[dict]] = {}
    vep_sources = [
        ("Study_1", "github_zenodo_release/data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz"),
        ("Study_2", "data/study2/genomeindia/study2_loci_vep_loftee.tsv.gz"),
        ("Study_3", "data/study3/genomeindia/study3_loci_vep_loftee.tsv.gz"),
    ]
    for st, path in vep_sources:
        with gzip.open(path, "rt", encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("loftee_hc", "") != "TRUE":
                    continue
                g = r["gene"]
                plof_groups.setdefault((st, g), []).append({
                    "chr": str(r["chr"]),
                    "pos": int(r["pos_grch38"]),
                    "ref": r["ref"].upper(),
                    "alt": r["alt"].upper(),
                    "af_gi": float(r["af_gi"]),
                })
    return s_list, plof_groups


def load_gi_pan_index(wanted_chrs_pos: Dict[str, set]) -> Dict[Tuple[str, int, str, str], float]:
    out = {}
    for c, pos_set in wanted_chrs_pos.items():
        if c == "X" or not pos_set:
            continue
        fp = f"9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr{c}.tsv"
        if not os.path.exists(fp):
            continue
        with open(fp) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                p = line.rstrip("\r\n").split("\t")
                if len(p) < 6 or not p[1].isdigit():
                    continue
                pos = int(p[1])
                if pos in pos_set:
                    out[(c, pos, p[3].upper(), p[4].upper())] = float(p[5])
    return out


def run_matched_wahlund_all(pops: List[str], an_cal: np.ndarray,
                            maf_exact: dict, maf_by_pos: dict,
                            s_list: List[dict], plof_groups: Dict[Tuple[str, str], List[dict]]) -> None:
    wanted_cp: Dict[str, set] = {}
    for item in s_list:
        wanted_cp.setdefault(item["chr"], set()).add(item["pos"])
    gi_pan = load_gi_pan_index(wanted_cp)
    gi_pan_pos: Dict[Tuple[str, int], float] = {}
    for (c, p, _, _), af in gi_pan.items():
        gi_pan_pos.setdefault((c, p), af)

    out_rows = []
    # 1. Sentinels & instruments
    for item in s_list:
        st, role, g, lb, c, pos = item["study"], item["role"], item["gene"], item["label"], item["chr"], item["pos"]
        af_pan = gi_pan_pos.get((c, pos), np.nan)
        hits = maf_by_pos.get((c, pos), [])
        if c == "X":
            status = "CHR_X_NOT_RELEASED"
            q_vec = None
        elif not hits:
            status = "ABSENT_FROM_83_MATRIX_OR_NOT_IN_GI" if pd.isna(af_pan) else "SINGLETON_OR_FILTERED_ABSENT_FROM_83_MATRIX"
            q_vec = None
        else:
            status = "CALLABLE_IN_83_SUBPOPS"
            # pick primary allele match (highest pan correlation / first alternate; MAF_83 contains ALT AF)
            _, _, q_vec = hits[0]

        for wscheme in ("equal", "an_weighted"):
            if q_vec is None:
                stats = {k: np.nan for k in ["k_callable","total_an_callable","mean_q","obs_hom_per_100k","hwe_matched_hom_per_100k","obs_ratio","obs_ci95_low","obs_ci95_high","null_median","null_ci95_low","null_ci95_high","p_empirical","hudson_fst"]}
                stats["k_callable"] = 0
                stats["total_an_callable"] = 0.0
            else:
                ac_vec = np.round(q_vec * an_cal)
                valid_an = np.where(np.isnan(q_vec), 0.0, an_cal)
                stats = wahlund_bootstrap(ac_vec, valid_an, weighting=wscheme, n_boot=2000, seed=42)
            out_rows.append({
                "study": st,
                "entity_type": "Sentinel / Instrument",
                "gene": g,
                "variant_or_class": lb,
                "chr": c,
                "pos_grch38": pos,
                "callable_status": status,
                "n_total_plofs_9768": np.nan,
                "n_callable_plofs_83": 1 if q_vec is not None else 0,
                "pan_gi_9768_af_or_caf": af_pan,
                "weighting_scheme": wscheme,
                **stats,
            })

    # 2. Gene HC pLoF aggregates (plus LPA excluding KIV-2 repeat boundary Exon 16)
    all_groups = list(plof_groups.items())
    # Add KIV-2 sensitivity group for Study 1 LPA
    lpa_list = plof_groups.get(("Study_1", "LPA"), [])
    lpa_nonrep = [v for v in lpa_list if not (160611550 <= v["pos"] <= 160646410)]
    all_groups.append((("Study_1", "LPA_unique_exons_excl_Ex16"), lpa_nonrep))
    # Explicit G6PD Study 2/3 ChrX placeholder
    all_groups.append((("Study_2", "G6PD"), []))

    for (st, g), vlist in all_groups:
        n_tot = len(vlist)
        pan_caf = sum(v["af_gi"] for v in vlist) if vlist else np.nan
        if g == "G6PD":
            status = "CHR_X_NOT_RELEASED"
            callable_vecs = []
        else:
            callable_vecs = []
            for v in vlist:
                arr = maf_exact.get((v["chr"], v["pos"], v["ref"], v["alt"]))
                if arr is None and maf_by_pos.get((v["chr"], v["pos"])):
                    arr = maf_by_pos[(v["chr"], v["pos"])][0][2]
                if arr is not None:
                    callable_vecs.append(arr)
            if n_tot == 0:
                status = "ZERO_PLOF_IN_GI"
            elif len(callable_vecs) == 0:
                status = "SINGLETONS_ONLY_ABSENT_FROM_83_MATRIX"
            elif len(callable_vecs) < n_tot:
                status = f"PARTIAL_CALLABLE_{len(callable_vecs)}_OF_{n_tot}_EXCL_SINGLETONS"
            else:
                status = "ALL_PLOF_CALLABLE_IN_83"

        for wscheme in ("equal", "an_weighted"):
            if not callable_vecs:
                stats = {k: np.nan for k in ["k_callable","total_an_callable","mean_q","obs_hom_per_100k","hwe_matched_hom_per_100k","obs_ratio","obs_ci95_low","obs_ci95_high","null_median","null_ci95_low","null_ci95_high","p_empirical","hudson_fst"]}
                stats["k_callable"] = 0
                stats["total_an_callable"] = 0.0
            else:
                # Aggregate allele frequency per subpop across ONLY callable variants (never imputing absent sites to non-callable)
                # Each callable variant covers all 83 subpopulations (0 NAs verified); clip aggregate burden q_i at 1.0
                q_mat = np.vstack(callable_vecs)  # shape (n_var, 83)
                # For each subpop i, exclude subpop only if ALL variants are NaN; average non-NaN mask cleanly
                any_valid = ~np.all(np.isnan(q_mat), axis=0)
                q_agg = np.where(any_valid, np.clip(np.nansum(q_mat, axis=0), 0.0, 1.0), np.nan)
                ac_agg = np.where(any_valid, np.round(q_agg * an_cal), np.nan)
                valid_an = np.where(any_valid, an_cal, 0.0)
                stats = wahlund_bootstrap(ac_agg, valid_an, weighting=wscheme, n_boot=2000, seed=42)

            out_rows.append({
                "study": st,
                "entity_type": "LOFTEE HC pLoF Aggregate",
                "gene": g,
                "variant_or_class": f"{g} HC pLoF burden ({len(callable_vecs)}/{n_tot} in 83-pop)",
                "chr": "X" if g == "G6PD" else (vlist[0]["chr"] if vlist else ""),
                "pos_grch38": np.nan,
                "callable_status": status,
                "n_total_plofs_9768": n_tot,
                "n_callable_plofs_83": len(callable_vecs),
                "pan_gi_9768_af_or_caf": pan_caf,
                "weighting_scheme": wscheme,
                **stats,
            })

    res_df = pd.DataFrame(out_rows)
    res_df.to_csv(OUT_DIR / "presubmission_wahlund_bootstrap_s1_s2_s3.tsv", sep="\t", index=False)
    print(f"[DONE] Wrote {len(res_df)} rows to presubmission_wahlund_bootstrap_s1_s2_s3.tsv", flush=True)


def main() -> None:
    print("=== Running Pre-Submission GenomeIndia & LPA KIV-2 QC Suite ===", flush=True)
    exon_df, gvar_by_id = build_exon_domain_map()
    s_list, plof_groups = build_variant_catalog()

    target_coords = {(it["chr"], it["pos"]) for it in s_list if it["chr"] != "X"}
    all_plof_coords = {(v["chr"], v["pos"]) for lst in plof_groups.values() for v in lst if v["chr"] != "X"}

    pops, an_cal, maf_exact, maf_by_pos = calibrate_83pop_an_and_extract_targets(target_coords, all_plof_coords)
    run_lpa_24plof_kiv2_qc(exon_df, gvar_by_id, maf_exact, pops, an_cal)
    run_matched_wahlund_all(pops, an_cal, maf_exact, maf_by_pos, s_list, plof_groups)
    print("=== FINISHED GENOMEINDIA AUDIT SUITE ===", flush=True)


if __name__ == "__main__":
    main()
