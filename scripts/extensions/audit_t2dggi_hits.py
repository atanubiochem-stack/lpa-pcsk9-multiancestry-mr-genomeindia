import math
from pathlib import Path
import pandas as pd, numpy as np

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
t2 = pd.read_csv(ROOT / "data/ext_t2dggi/T2DGGI_SAS_18loci_GRCh38.tsv.gz", sep="\t", dtype={"chr": str})
t2 = t2[t2.pos_grch38.notna() & (t2.pos_grch38 != "")].copy()
t2["pos_grch38"] = t2["pos_grch38"].astype(float).astype(int)

# 1. Check HFE 8 SNPs + His63Asp rs1799945
s3 = pd.read_csv(ROOT / "results/study3_arm1/study3_arm1_instruments.csv", dtype={"chr": str})
hfe = s3[(s3.track_id == "HFE_EUR_HbA1c") & (s3.ld_setting == "r2_0.001")]
print("=== HFE 8-SNP INDIVIDUAL WALD RATIOS (per 1-SD lower HbA1c) IN T2DGGI SAS ===")
for r in hfe.itertuples(index=False):
    h = t2[(t2.chr == str(r.chr)) & (t2.pos_grch38 == int(r.pos_grch38))]
    if not len(h): print("  MISS", r.rsid); continue
    c = h.iloc[0]
    ea_e, oa_e, ea_o, oa_o = r.effect_allele.upper(), r.other_allele.upper(), c.effect_allele.upper(), c.other_allele.upper()
    if ea_e == ea_o and oa_e == oa_o: by = c.beta
    elif ea_e == oa_o and oa_e == ea_o: by = -c.beta
    else: print("  MISMATCH", r.rsid, ea_e, oa_e, ea_o, oa_o); continue
    bx = -r.beta
    w = by / bx; se = c.se / abs(bx)
    print(f"  {r.rsid:12s} pos={r.pos_grch38} {ea_e}/{oa_e} EAF_e={r.eaf:.4f} EAF_t2={c.eaf:.4f} bx={bx:+.4f} by={by:+.4f} P_out={c.pval:.3g} OR={math.exp(w):.3f} [{math.exp(w-1.96*se):.3f}-{math.exp(w+1.96*se):.3f}] Nc={c.ncases:.0f}")

# 2. Check GIPR 4 SNPs (r2<0.10) individual Wald ratios
s2 = pd.read_csv(ROOT / "results/study2_arm1/study2_arm1_instruments.csv", dtype={"chr": str})
gipr = s2[(s2.target == "GIPR") & (s2.ancestry == "EUR") & (s2.ld_setting == "r2_0.10")]
print("\n=== GIPR 4-SNP INDIVIDUAL WALD RATIOS (per 1-SD lower HbA1c) IN T2DGGI SAS ===")
for r in gipr.itertuples(index=False):
    h = t2[(t2.chr == str(r.chr)) & (t2.pos_grch38 == int(r.pos_grch38))]
    c = h.iloc[0]
    ea_e, oa_e, ea_o, oa_o = r.effect_allele.upper(), r.other_allele.upper(), c.effect_allele.upper(), c.other_allele.upper()
    by = c.beta if (ea_e==ea_o and oa_e==oa_o) else (-c.beta if (ea_e==oa_o and oa_e==ea_o) else np.nan)
    bx = -r.beta
    w = by / bx; se = c.se / abs(bx)
    print(f"  {r.rsid:12s} pos={r.pos_grch38} {ea_e}/{oa_e} EAF_e={r.eaf:.4f} EAF_t2={c.eaf:.4f} bx={bx:+.4f} by={by:+.4f} P_out={c.pval:.3g} OR={math.exp(w):.3f} [{math.exp(w-1.96*se):.3f}-{math.exp(w+1.96*se):.3f}]")

# 3. Check Study 1 skipped 5th LPA SAS SNP & 4 matched SNPs + Study 2 skipped GLP1R 6th SNP
mr_out = pd.read_csv(ROOT / "results/presubmission_audit/s1_s2_s3_t2dggi_diamante_sas_mr.tsv", sep="\t")
print("\n=== SKIPPED SNPs IN T2DGGI RUNS ===")
for r in mr_out[(mr_out.outcome=="T2DGGI_SAS") & (mr_out.skipped.notna()) & (mr_out.skipped!="")].itertuples(index=False):
    print(f"  {r.study} | {r.target} | {r.track} | k={r.k_matched}/{r.k_total} | skipped={r.skipped}")

# 4. Also check Q_pval for GIPR 4-SNP and HFE 8-SNP!
print("\n=== Q / Q_pval FOR MULTI-SNP KEY TRACKS (T2DGGI SAS) ===")
for r in mr_out[(mr_out.outcome=="T2DGGI_SAS") & (mr_out.k_matched>=2)].itertuples(index=False):
    print(f"  {r.study:18s} | {r.target:8s} | {r.track:32s} | k={r.k_matched}/{r.k_total} | OR={r.OR:.3f} [{r.ci_low:.3f}-{r.ci_high:.3f}] P={r.pval:.3g} Q={r.Q:.2f} Qp={r.Q_pval:.3g}")

# 5. Also check Study 1/2/3 EUR vs T2DGGI SAS Cochran's Q P_het
def p_het(b1, se1, b2, se2):
    z = (b1 - b2) / math.sqrt(se1**2 + se2**2)
    return math.erfc(abs(z) / math.sqrt(2))

# S1 LPA EUR FinnGen R10 (OR 1.032 [0.957-1.112]), PCSK9 EUR (OR 0.794? check Study 1 T2D PCSK9!)
s1_mr = pd.read_csv(ROOT / "results/arm1_mr/arm1_mr_results.csv")
print("\n=== S1 EUR T2D BENCHMARKS ===")
print(s1_mr[s1_mr.outcome.str.contains("Diabetes|T2D", case=False) & s1_mr.method.str.contains("Inverse")][["id.exposure","or","or_lci95","or_uci95","b","se","pval"]].to_string(index=False))
for gene, row_t2 in [("LPA", mr_out[(mr_out.study=="Study 1 SAS-denovo")&(mr_out.target=="LPA")&(mr_out.outcome=="T2DGGI_SAS")].iloc[0]),
                     ("LPA_EURp", mr_out[(mr_out.study=="Study 1 EUR-proj")&(mr_out.target=="LPA")&(mr_out.outcome=="T2DGGI_SAS")].iloc[0])]:
    sub = s1_mr[(s1_mr["id.exposure"]=="LPA") & s1_mr.outcome.str.contains("Diabetes|T2D", case=False) & s1_mr.method.str.contains("Inverse")].iloc[0]
    print(f"  P_het EUR vs T2DGGI ({gene}): {p_het(sub.b, sub.se, row_t2.beta, row_t2.se):.3f}")

# S2 GIPR 1-SNP EUR FinnGen R13 (OR 0.208 [0.144-0.299])
b_g_eur = math.log(0.208); se_g_eur = (math.log(0.299)-math.log(0.144))/(2*1.96)
g_t2 = mr_out[(mr_out.study=="Study 2 EUR-proj")&(mr_out.target=="GIPR")&(mr_out.track.str.startswith("1-SNP"))&(mr_out.outcome=="T2DGGI_SAS")].iloc[0]
print(f"  P_het GIPR 1-SNP EUR (0.208) vs T2DGGI ({g_t2.OR:.3f}): {p_het(b_g_eur, se_g_eur, g_t2.beta, g_t2.se):.3f}")
# S3 MTHFR EUR Xue2018 (OR 1.348, P=8.06e-4 -> z=3.351)
b_m_eur = math.log(1.348); se_m_eur = b_m_eur / 3.351
m_t2 = mr_out[(mr_out.study=="Study 3 EUR-proj")&(mr_out.target=="MTHFR")&(mr_out.outcome=="T2DGGI_SAS")].iloc[0]
print(f"  P_het MTHFR EUR Xue2018 (1.348) vs T2DGGI ({m_t2.OR:.3f}): {p_het(b_m_eur, se_m_eur, m_t2.beta, m_t2.se):.4f}")
# S3 HFE EUR FinnGen R13 (OR 1.125, P=0.225 -> z=1.213)
b_h_eur = math.log(1.125); se_h_eur = b_h_eur / 1.213
h_t2 = mr_out[(mr_out.study=="Study 3 EUR-proj")&(mr_out.target=="HFE")&(mr_out.outcome=="T2DGGI_SAS")].iloc[0]
print(f"  P_het HFE 8-SNP EUR FinnGen (1.125) vs T2DGGI ({h_t2.OR:.3f}): {p_het(b_h_eur, se_h_eur, h_t2.beta, h_t2.se):.4f}")
# Check HFE His63Asp rs1799945 alone in T2DGGI SAS!
# (In Study 3 SAS_GH HbA1c, His63Asp rs1799945 is the SAS de novo HFE instrument!)
gh_hba = pd.read_csv(ROOT / "data/study3/gwas/SAS_GH_HbA1c_GRCh38.tsv.gz", sep="\t", dtype={"chr": str})
his_gh = gh_hba[gh_hba.pos_grch38 == 26090951]
his_t2 = t2[(t2.chr=="6") & (t2.pos_grch38 == 26090951)]
if len(his_gh) and len(his_t2):
    eg, et = his_gh.iloc[0], his_t2.iloc[0]
    by = et.beta if (eg.effect_allele==et.effect_allele and eg.other_allele==et.other_allele) else -et.beta
    bx = -eg.beta # per 1-SD lower HbA1c in GH SAS
    w = by/bx; se = et.se/abs(bx)
    print(f"  HFE His63Asp rs1799945 (GH SAS HbA1c -> T2DGGI SAS): bx={bx:+.4f} by={by:+.4f} P_out={et.pval:.3g} OR={math.exp(w):.3f} [{math.exp(w-1.96*se):.3f}-{math.exp(w+1.96*se):.3f}] P_mr={math.erfc(abs(w/se)/math.sqrt(2)):.3f}")
