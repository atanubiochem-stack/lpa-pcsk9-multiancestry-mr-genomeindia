#!/usr/bin/env python3
"""Run South Asian T2D MR replication across ALL 17 autosomal loci of Studies 1, 2, and 3
using Suzuki Nature 2024 T2DGGI SAS (Ncases<=16,832, Neff<=41,577) and
Mahajan Nat Genet 2022 DIAMANTE SAS (Neff~40,852).
Verifies Study 1/2/3 instrument scaling directions before computing IVW/Wald ORs.
"""
import math
from pathlib import Path
import pandas as pd, numpy as np

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
OUT_CSV = ROOT / "results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv"

t2dggi = pd.read_csv(ROOT / "data/ext_t2dggi/T2DGGI_SAS_18loci_GRCh38.tsv.gz", sep="\t", dtype={"chr": str})
t2dggi = t2dggi[t2dggi["pos_grch38"].notna() & (t2dggi["pos_grch38"] != "")].copy()
t2dggi["pos_grch38"] = t2dggi["pos_grch38"].astype(float).astype(int)

diam = pd.read_csv(ROOT / "data/ext_t2dggi/DIAMANTE_SAS_18loci_GRCh38.tsv.gz", sep="\t", dtype={"chr": str})
diam = diam[diam["pos_grch38"].notna() & (diam["pos_grch38"] != "")].copy()
diam["pos_grch38"] = diam["pos_grch38"].astype(float).astype(int)

# Verify Study 1 PCSK9 rs11591147 & LPA rs118133674 sign direction against CAD/LDL-C
s1_eur = pd.read_csv(ROOT / "results/arm1_mr/arm1_instruments_for_genomeindia.tsv", sep="\t", dtype={"chr": str})
s1_sas = pd.read_csv(ROOT / "results/arm1b_sas/arm1_instruments_for_genomeindia.tsv", sep="\t", dtype={"chr": str})
s1_mr = pd.read_csv(ROOT / "results/arm1_mr/arm1_mr_results.csv")
print("=== SANITY CHECK: Study 1 EUR T2D & CAD direction ===")
print(s1_mr.head(6).to_string(index=False))

# Check raw Pan-UKBB/UKBPPP beta sign for Study 1 rs11591147 (T allele lowers PCSK9! -> beta_raw is NEGATIVE!)
pcsk9_raw = pd.read_csv(ROOT / "data/gwas/syn51364943_UKBPPP_PCSK9_GRCh38.tsv.gz", sep="\t", nrows=50000)
hit_p = pcsk9_raw[pcsk9_raw["rsid"] == "rs11591147"]
if len(hit_p):
    print("  Raw UKBPPP PCSK9 rs11591147:", hit_p[["rsid","effect_allele","other_allele","beta"]].to_dict(orient="records"))
print("  arm1_instruments rs11591147:", s1_eur[s1_eur["snp"]=="rs11591147"][["snp","effect_allele","other_allele","beta_inh"]].to_dict(orient="records"))

PAL = {("A","T"),("T","A"),("C","G"),("G","C")}

def align_beta(ea_e, oa_e, eaf_e, ea_o, oa_o, eaf_o, beta_o):
    """Align outcome beta_o to exposure effect allele ea_e. Handle palindromes via EAF."""
    ea_e, oa_e = str(ea_e).upper(), str(oa_e).upper()
    ea_o, oa_o = str(ea_o).upper(), str(oa_o).upper()
    comp = {"A":"T","T":"A","C":"G","G":"C"}
    if len(ea_e) != 1 or len(oa_e) != 1 or len(ea_o) != 1 or len(oa_o) != 1:
        return None, "indel"
    if (ea_e, oa_e) in PAL:
        if {ea_e, oa_e} != {ea_o, oa_o}: return None, "mismatch"
        if pd.notna(eaf_e) and pd.notna(eaf_o):
            ee, eo = float(eaf_e), float(eaf_o)
            if 0.42 < ee < 0.58 or 0.42 < eo < 0.58:
                return None, "ambig_pal"
            if ea_e == ea_o:
                return (float(beta_o), "pal_fwd") if abs(ee - eo) < abs(ee - (1 - eo)) else (-float(beta_o), "pal_flip_strand")
            else:
                return (-float(beta_o), "pal_swap") if abs(ee - (1 - eo)) < abs(ee - eo) else (float(beta_o), "pal_swap_strand")
        return None, "pal_no_eaf"
    if ea_e == ea_o and oa_e == oa_o:
        return float(beta_o), "fwd"
    if ea_e == oa_o and oa_e == ea_o:
        return -float(beta_o), "swap"
    cea, coa = comp.get(ea_o), comp.get(oa_o)
    if ea_e == cea and oa_e == coa:
        return float(beta_o), "strand_fwd"
    if ea_e == coa and oa_e == cea:
        return -float(beta_o), "strand_swap"
    return None, "mismatch"

def run_ivw(inst_df, out_df, exp_beta_col, exp_se_col, exp_eaf_col, rsid_col, scale_sign=-1.0):
    """scale_sign=-1.0 means we orient exposure to LOWERING (beta_exp_oriented = scale_sign * exp_beta)."""
    # Match by (chr, pos_grch38)
    m = inst_df.merge(out_df, on=["chr", "pos_grch38"], suffixes=("_e", "_o"))
    # Avoid duplicate rows per instrument
    matched = []
    skipped = []
    for r in inst_df.itertuples(index=False):
        rs = getattr(r, rsid_col)
        ch = str(r.chr)
        pos = int(r.pos_grch38)
        cand = out_df[(out_df["chr"] == ch) & (out_df["pos_grch38"] == pos)]
        if len(cand) == 0:
            skipped.append(f"{rs}:missing"); continue
        ok = False
        for co in cand.itertuples(index=False):
            bo, how = align_beta(r.effect_allele, r.other_allele, getattr(r, exp_eaf_col),
                                 co.effect_allele, co.other_allele, co.eaf, co.beta)
            if bo is not None:
                bx = scale_sign * float(getattr(r, exp_beta_col))
                se_x = float(getattr(r, exp_se_col))
                se_y = float(co.se)
                matched.append((rs, bx, se_x, bo, se_y, how, getattr(co, "neff", np.nan), getattr(co, "ncases", np.nan)))
                ok = True; break
        if not ok:
            skipped.append(f"{rs}:allele_{how}")
    if not matched:
        return {"k_matched": 0, "k_total": len(inst_df), "matched_snps": "", "skipped": ";".join(skipped)}
    bxs = np.array([x[1] for x in matched])
    bys = np.array([x[3] for x in matched])
    seys = np.array([x[4] for x in matched])
    ratios = bys / bxs
    w = (bxs ** 2) / (seys ** 2)
    b_ivw = float(np.sum(w * ratios) / np.sum(w))
    se_fe = float(math.sqrt(1.0 / np.sum(w)))
    k = len(matched)
    q = float(np.sum(w * ((ratios - b_ivw) ** 2))) if k > 1 else 0.0
    qp = float(1.0 - math.erf(math.sqrt(q / 2.0))) if (k == 2 and q >= 0) else np.nan
    if k > 2:
        from scipy.stats import chi2
        qp = float(chi2.sf(q, k - 1))
    se_re = se_fe * math.sqrt(q / (k - 1)) if (k > 1 and q > (k - 1)) else se_fe
    z = b_ivw / se_re
    pval = math.erfc(abs(z) / math.sqrt(2))
    or_est = math.exp(b_ivw)
    ci_lo = math.exp(b_ivw - 1.96 * se_re)
    ci_hi = math.exp(b_ivw + 1.96 * se_re)
    mde_hi = math.exp(2.8016 * se_re)
    mde_lo = math.exp(-2.8016 * se_re)
    neffs = [x[6] for x in matched if pd.notna(x[6])]
    ncas = [x[7] for x in matched if pd.notna(x[7])]
    return {
        "k_matched": k, "k_total": len(inst_df),
        "matched_snps": ";".join(f"{x[0]}({x[5]})" for x in matched),
        "skipped": ";".join(skipped),
        "beta": b_ivw, "se": se_re, "OR": or_est, "ci_low": ci_lo, "ci_high": ci_hi,
        "pval": pval, "Q": q, "Q_pval": qp,
        "mde80_or_lo": mde_lo, "mde80_or_hi": mde_hi,
        "neff_mean": float(np.mean(neffs)) if neffs else 40852.0,
        "ncases_mean": float(np.mean(ncas)) if ncas else np.nan,
    }

results = []

# Note: verify beta_inh direction: in Study 1 arm1_instruments, beta_inh for rs11591147 (T allele lowers PCSK9)
# is +1.15328 => already INHIBITION/LOWERING direction! So scale_sign = +1.0 for Study 1 beta_inh!
# (We verify live against raw UKBPPP above and print.)
for study_lbl, df_i in [("Study 1 EUR-proj", s1_eur), ("Study 1 SAS-denovo", s1_sas)]:
    for gene, g in df_i.groupby("gene"):
        for oname, odf in [("T2DGGI_SAS", t2dggi), ("DIAMANTE_SAS", diam)]:
            res = run_ivw(g, odf, "beta_inh", "se_inh", "eaf_eur", "snp", scale_sign=+1.0)
            res.update({"study": study_lbl, "target": gene, "track": f"{gene} lowering (1-SD)", "outcome": oname})
            results.append(res)

# Study 2 instruments (r2<0.001 + r2<0.10 key sets + SLC5A2 4-SNP pure + rs4243236)
s2_inst = pd.read_csv(ROOT / "results/study2_arm1/study2_arm1_instruments.csv", dtype={"chr": str})
s2_sets = [
    ("Study 2 EUR-proj", "GLP1R", "1-SNP r2<0.001 (HbA1c lowering)", s2_inst[(s2_inst.target=="GLP1R")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
    ("Study 2 EUR-proj", "GLP1R", "6-SNP r2<0.10 (HbA1c lowering)",  s2_inst[(s2_inst.target=="GLP1R")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.10")], -1.0),
    ("Study 2 EUR-proj", "GIPR",  "1-SNP r2<0.001 (HbA1c lowering)", s2_inst[(s2_inst.target=="GIPR")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
    ("Study 2 EUR-proj", "GIPR",  "4-SNP r2<0.10 (HbA1c lowering)",  s2_inst[(s2_inst.target=="GIPR")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.10")], -1.0),
    ("Study 2 EUR-proj", "SLC5A2","1-SNP rs8050500 (HbA1c lowering)",s2_inst[(s2_inst.target=="SLC5A2")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
    ("Study 2 EUR-proj", "SLC5A2","4-SNP Glyc-Pure (excl rs8050500)",s2_inst[(s2_inst.target=="SLC5A2")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.10")&(s2_inst.rsid!="rs8050500")], -1.0),
    ("Study 2 EUR-proj", "SLC5A2","rs4243236 single (HbA1c lowering)",s2_inst[(s2_inst.target=="SLC5A2")&(s2_inst.rsid=="rs4243236")].drop_duplicates("rsid"), -1.0),
    ("Study 2 EUR-proj", "PNPLA3","1-SNP rs3747207 (ALT lowering)",  s2_inst[(s2_inst.target=="PNPLA3")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
    ("Study 2 EUR-proj", "HSD17B13","2-SNP r2<0.001 (ALT lowering)", s2_inst[(s2_inst.target=="HSD17B13")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
    ("Study 2 EUR-proj", "IL6R",  "4-SNP r2<0.001 (sIL-6R raising)", s2_inst[(s2_inst.target=="IL6R")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], +1.0),
    ("Study 2 SAS-denovo","IL6R", "1-SNP rs12133641 (sIL-6R raising)",s2_inst[(s2_inst.target=="IL6R")&(s2_inst.ancestry=="SAS_DENOVO")&(s2_inst.ld_setting=="r2_0.001")], +1.0),
    ("Study 2 EUR-proj", "TYK2",  "2-SNP r2<0.001 (WBC lowering)",   s2_inst[(s2_inst.target=="TYK2")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
    ("Study 2 EUR-proj", "JAK2",  "4-SNP r2<0.001 (Plt lowering)",   s2_inst[(s2_inst.target=="JAK2")&(s2_inst.ancestry=="EUR")&(s2_inst.ld_setting=="r2_0.001")], -1.0),
]
for st, tgt, trk, g, sgn in s2_sets:
    for oname, odf in [("T2DGGI_SAS", t2dggi), ("DIAMANTE_SAS", diam)]:
        res = run_ivw(g, odf, "beta", "se", "eaf", "rsid", scale_sign=sgn)
        res.update({"study": st, "target": tgt, "track": trk, "outcome": oname})
        results.append(res)

# Study 3 instruments (key r2<0.001 tracks + His63Asp rs1799945 + FUT2 rs492602/rs601338)
s3_inst = pd.read_csv(ROOT / "results/study3_arm1/study3_arm1_instruments.csv", dtype={"chr": str})
s3_inst = s3_inst[s3_inst["chr"] != "X"].copy()  # chrX absent in both zips
# Filter r2_0.001 primary tracks + key functional SNPs
s3_tracks = [
    ("UGT1A1_EUR_PanUKBB", "Study 3 EUR-proj", "UGT1A1", "7-SNP Bilirubin raising", +1.0),
    ("UGT1A1_SAS_GH",      "Study 3 SAS-GH",   "UGT1A1", "3-SNP Bilirubin raising (GH SAS)", +1.0),
    ("MTHFR_EUR_Folate",   "Study 3 EUR-proj", "MTHFR",  "rs1801133 Folate lowering", -1.0),
    ("MTHFR_SAS_GH_Folate","Study 3 SAS-GH",   "MTHFR",  "rs1801133 Folate lowering (GH SAS)", -1.0),
    ("CUBN_EUR_B12",       "Study 3 EUR-proj", "CUBN",   "2-SNP B12 lowering", -1.0),
    ("CUBN_SAS_GH_B12",    "Study 3 SAS-GH",   "CUBN",   "2-SNP B12 lowering (GH SAS)", -1.0),
    ("TCN2_EUR_B12",       "Study 3 EUR-proj", "TCN2",   "1-SNP B12 lowering", -1.0),
    ("TMPRSS6_EUR_HbA1c",  "Study 3 EUR-proj", "TMPRSS6","rs855791 HbA1c lowering", -1.0),
    ("HFE_EUR_HbA1c",      "Study 3 EUR-proj", "HFE",    "8-SNP HbA1c lowering", -1.0),
]
for tid, st, tgt, trk, sgn in s3_tracks:
    g = s3_inst[(s3_inst["track_id"]==tid) & (s3_inst["ld_setting"]=="r2_0.001")]
    if len(g) == 0:
        # Fallback print available track_ids containing tgt
        alt = sorted(s3_inst[s3_inst["target"]==tgt]["track_id"].unique().tolist())
        print(f"  NOTE S3 missing track_id={tid}; available for {tgt}: {alt}")
        continue
    for oname, odf in [("T2DGGI_SAS", t2dggi), ("DIAMANTE_SAS", diam)]:
        res = run_ivw(g, odf, "beta", "se", "eaf", "rsid", scale_sign=sgn)
        res.update({"study": st, "target": tgt, "track": trk, "outcome": oname})
        results.append(res)

# Also check HFE His63Asp rs1799945 (chr6:26090951 GRCh38) and TMPRSS6 rs855791 (chr22:37066896) and FUT2 rs492602 (chr19:48703160) directly in T2DGGI/DIAMANTE!
print("\n=== DIRECT SENTINEL LOOKUPS IN T2DGGI SAS & DIAMANTE SAS ===")
for name, ch, pos38 in [
    ("LPA rs10455872", "6", 160589086), ("LPA rs118039278", "6", 160564494),
    ("LPA rs55730499", "6", 160585045), ("PCSK9 rs11591147", "1", 55039974),
    ("HFE Cys282Tyr rs1800562", "6", 26092913), ("HFE His63Asp rs1799945", "6", 26090951),
    ("TMPRSS6 rs855791", "22", 37066896), ("FUT2 rs492602", "19", 48703160),
    ("FUT2 rs601338", "19", 48703417), ("MTHFR rs1801133", "1", 11796321),
    ("PNPLA3 rs738409", "22", 43928847), ("GIPR rs10426693", "19", 45644269),
    ("GLP1R rs10305420", "6", 39048860),
]:
    t_h = t2dggi[(t2dggi["chr"]==ch) & (t2dggi["pos_grch38"]==pos38)]
    d_h = diam[(diam["chr"]==ch) & (diam["pos_grch38"]==pos38)]
    ts = f"EA={t_h.iloc[0].effect_allele} EAF={t_h.iloc[0].eaf:.4f} β={t_h.iloc[0].beta:+.4f} SE={t_h.iloc[0].se:.4f} P={t_h.iloc[0].pval:.3g} Nc={t_h.iloc[0].ncases:.0f}" if len(t_h) else "MISSING"
    ds = f"EA={d_h.iloc[0].effect_allele} EAF={d_h.iloc[0].eaf:.4f} β={d_h.iloc[0].beta:+.4f} SE={d_h.iloc[0].se:.4f} P={d_h.iloc[0].pval:.3g}" if len(d_h) else "MISSING"
    print(f"  {name:24s} | T2DGGI: {ts} | DIAMANTE: {ds}")

df_res = pd.DataFrame(results)
df_res.to_csv(OUT_CSV, sep="\t", index=False)
print(f"\n=== SAVED {OUT_CSV} ({len(df_res)} rows) ===")
cols = ["study","target","track","outcome","k_matched","k_total","OR","ci_low","ci_high","pval","mde80_or_lo","mde80_or_hi"]
pd.set_option("display.max_columns", 20); pd.set_option("display.width", 220)
print(df_res[cols].to_string(index=False))
