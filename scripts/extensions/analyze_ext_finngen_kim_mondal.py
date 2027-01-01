import re, json
from pathlib import Path
import requests, pandas as pd, openpyxl

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; academic-research-fetch/1.0)"}

# ---------------- 1. FINNGEN R13 IN-SAMPLE SUSIE CREDIBLE SETS ----------------
print("=== 1. FINNGEN R13 IN-SAMPLE SUSIE CREDIBLE SETS ===", flush=True)
fdir = ROOT / "data/ext_finngen_susie"
fdir.mkdir(parents=True, exist_ok=True)
BASE_FG = "https://storage.googleapis.com/finngen-public-data-r13/finemap/summary"
ENDPOINTS = ["T2D", "NAFLD", "CIRRHOSIS_BROAD", "K11_CHOLELITH", "N14_CHRONKIDNEYDIS"]

# GRCh38 gene cis regions +/- 500 kb
LOCI_38 = [
    ("GLP1R",    "6",  39048781 - 500_000, 39091303 + 500_000),
    ("GIPR",     "19", 45668221 - 500_000, 45683722 + 500_000),
    ("SLC5A2",   "16", 31483018 - 500_000, 31490876 + 500_000),
    ("PNPLA3",   "22", 43923792 - 500_000, 43952246 + 500_000),
    ("HSD17B13", "4",  87283000 - 500_000, 87320000 + 500_000),
    ("IL6R",     "1",  154405193 - 500_000, 154469450 + 500_000),
    ("TYK2",     "19", 10350533 - 500_000, 10380608 + 500_000),
    ("JAK2",     "9",  4984390 - 500_000, 5128183 + 500_000),
    ("UGT1A1",   "2",  233760270 - 500_000, 233773299 + 500_000),
    ("TMPRSS6",  "22", 37065041 - 500_000, 37110926 + 500_000),
    ("HFE",      "6",  26087454 - 500_000, 26098571 + 500_000),
    ("G6PD",     "X",  154531390 - 500_000, 154547569 + 500_000),
    ("LPA",      "6",  160531482 - 500_000, 160664275 + 500_000),
    ("PCSK9",    "1",  55039447 - 500_000, 55064852 + 500_000),
]

fg_hits = []
for ep in ENDPOINTS:
    for suf in ["SUSIE.cred.summary.tsv", "SUSIE.snp.filter.tsv"]:
        fn = f"finngen_R13_{ep}.{suf}"
        p = fdir / fn
        if not p.exists():
            r = requests.get(f"{BASE_FG}/{fn}", timeout=60)
            if r.status_code == 200:
                p.write_bytes(r.content)
            else:
                print(f"  MISS {fn}: {r.status_code}", flush=True)
                continue
    cs = pd.read_csv(fdir / f"finngen_R13_{ep}.SUSIE.cred.summary.tsv", sep="\t", dtype=str)
    snps = pd.read_csv(fdir / f"finngen_R13_{ep}.SUSIE.snp.filter.tsv", sep="\t", dtype=str)
    # Parse chrom/pos from cs region or snps
    print(f"  {ep}: cred_sets={len(cs)}, filtered_snps={len(snps)}, cs_cols={list(cs.columns)[:10]}", flush=True)
    c_col = "chromosome" if "chromosome" in snps.columns else "chrom"
    p_col = "position" if "position" in snps.columns else "pos"
    snps["_chr"] = snps[c_col].astype(str).str.replace("chr", "", regex=False).replace({"23": "X"})
    snps["_pos"] = pd.to_numeric(snps[p_col], errors="coerce")
    for g, ch, lo, hi in LOCI_38:
        sub = snps[(snps["_chr"] == ch) & (snps["_pos"] >= lo) & (snps["_pos"] <= hi)].copy()
        if len(sub) > 0:
            sub["endpoint"] = ep
            sub["locus"] = g
            # Keep top PIP SNPs per CS
            sub["_pip"] = pd.to_numeric(sub.get("prob", sub.get("pip", 0)), errors="coerce")
            sub_cs = sub[pd.to_numeric(sub.get("cs", -1), errors="coerce") > 0].sort_values(["cs", "_pip"], ascending=[True, False])
            if len(sub_cs) > 0:
                print(f"    HIT {ep} x {g}: {len(sub_cs)} CS SNPs across CS={sorted(sub_cs['cs'].unique().tolist())}", flush=True)
                for cs_id, grp in sub_cs.groupby("cs"):
                    top = grp.iloc[0]
                    print(f"      CS{cs_id} (n={len(grp)}): top={top.get('rsid')} {top.get('v')} pos={top.get(p_col)} PIP={top.get('prob')} beta={top.get('beta')} p={top.get('p')} gene={top.get('most_severe_gene', top.get('gene_most_severe',''))}", flush=True)
                    fg_hits.append({
                        "endpoint": ep, "locus": g, "cs": cs_id, "cs_size": len(grp),
                        "top_rsid": top.get("rsid"), "top_v": top.get("v"), "chr": ch,
                        "pos_grch38": top.get(p_col), "pip": top.get("prob"),
                        "beta": top.get("beta"), "se": top.get("se"), "pval": top.get("p"),
                        "cs_log10bf": top.get("cs_log10bf"), "cs_min_r2": top.get("cs_min_r2"),
                        "most_severe": top.get("most_severe", top.get("consequence", "")),
                    })
if fg_hits:
    out_fg = ROOT / "results/presubmission_audit/finngen_r13_insample_susie_loci.tsv"
    pd.DataFrame(fg_hits).to_csv(out_fg, sep="\t", index=False)
    print(f"  SAVED {out_fg} ({len(fg_hits)} CS rows)", flush=True)

# ---------------- 2. KIM ET AL. 2026 EXACT KNOCKOUT & SUBPOP SUMMARY ----------------
print("\n=== 2. KIM ET AL. 2026 TABLE OF CONTENTS & ST14/ST16/ST12 ===", flush=True)
kxlsx = ROOT / "data/ext_kim2026/41588_2026_2553_MOESM4_ESM.xlsx"
wb = openpyxl.load_workbook(kxlsx, read_only=True, data_only=True)
toc = wb["Table of contents"]
for row in toc.iter_rows(values_only=True):
    if row and row[0] in ("ST2","ST8","ST9","ST10","ST11","ST12","ST13","ST14","ST15","ST16","ST18"):
        print(f"  {row[0]}: {str(row[1])} || {str(row[2])[:180]}", flush=True)

GENES = ["LPA","PCSK9","GLP1R","GIPR","SLC5A2","PNPLA3","HSD17B13","IL6R","TYK2","JAK2","UGT1A1","MTHFR","CUBN","TCN2","FUT2","TMPRSS6","HFE","G6PD"]
gset = set(GENES)

# Extract ST14 (all pLoF, pDM, pLoF+pDM)
st14 = list(wb["ST14"].iter_rows(values_only=True))
h14 = list(st14[0])
r14 = [dict(zip(h14, row)) for row in st14[1:] if len(row) > 1 and row[1] in gset]
df14 = pd.DataFrame(r14)

# Extract ST16 (pLoF biallelic gene catalog across G&H, gnomAD v4, DeCODE, BiB, etc.)
st16 = list(wb["ST16"].iter_rows(values_only=True))
h16 = list(st16[0])
r16 = [dict(zip(h16, row)) for row in st16[1:] if len(row) > 0 and row[0] in gset]
df16 = pd.DataFrame(r16)

out_k14 = ROOT / "results/presubmission_audit/kim2026_st14_18genes.tsv"
out_k16 = ROOT / "results/presubmission_audit/kim2026_st16_18genes.tsv"
df14.to_csv(out_k14, sep="\t", index=False)
df16.to_csv(out_k16, sep="\t", index=False)
print("\n  ST14 pLoF rows:", flush=True)
print(df14[df14["consequence"] == "pLoF"].to_string(index=False), flush=True)
print("\n  ST16 rows:", flush=True)
print(df16.to_string(index=False), flush=True)

# Also check ST15 (recessive exwas hits) for our 18 genes or HbA1c/Bilirubin/B12
st15 = list(wb["ST15"].iter_rows(values_only=True))
h15 = list(st15[0])
r15 = [dict(zip(h15, row)) for row in st15[1:] if len(row) > 1 and (row[1] in gset)]
print(f"\n  ST15 (recessive sig) hits in our 18 genes: {len(r15)}", flush=True)
for x in r15: print("   ", x, flush=True)
wb.close()

# ---------------- 3. MONDAL ET AL. 2026 FULL CHECK ----------------
print("\n=== 3. MONDAL ET AL. 2026 CHECK FOR PER-SUBPOP MEDIANS ===", flush=True)
mx = ROOT / "data/ext_mondal2026/media-1.xlsx"
wb_m = openpyxl.load_workbook(mx, read_only=True, data_only=True)
pop_pat = re.compile(r'^(?:DR|IE|AA|TB|CA|OT)_[A-Z]{3}_\d_\d{2}$')
for sn in wb_m.sheetnames:
    ws = wb_m[sn]
    pops = set()
    rows_n = 0
    bili_hits = 0
    for row in ws.iter_rows(values_only=True):
        rows_n += 1
        for c in row:
            if c is None: continue
            sc = str(c).strip()
            if pop_pat.match(sc): pops.add(sc)
            if "bilirubin" in sc.lower(): bili_hits += 1
    if pops or bili_hits:
        print(f"  [{sn}] rows={rows_n} unique_subpop_codes={len(pops)} bili_mentions={bili_hits} sample_pops={sorted(pops)[:6]}", flush=True)
# Peek S6 structure
s6 = list(wb_m["S6"].iter_rows(values_only=True))
print("  S6 first 12 rows:", flush=True)
for r in s6[:12]:
    if any(x is not None for x in r): print("   ", r[:8], flush=True)
wb_m.close()

# ---------------- 4. DIAGRAM DOWNLOADS.HTML FORM CHECK ----------------
print("\n=== 4. DIAGRAM DOWNLOADS.HTML CHECK ===", flush=True)
r = requests.get("https://diagram-consortium.org/downloads.html", headers=HEADERS, timeout=30)
if r.status_code == 200:
    txt = r.text
    for kw in ["DIAMANTE", "T2DGGI", "Suzuki", "Mahajan"]:
        for m in re.finditer(kw, txt, re.I):
            seg = txt[max(0, m.start()-100):min(len(txt), m.end()+350)]
            seg_c = re.sub(r"\s+", " ", seg)
            if "href" in seg_c.lower() or "download" in seg_c.lower() or "form" in seg_c.lower() or "agree" in seg_c.lower() or "sas" in seg_c.lower():
                print(f"  [{kw}]: {seg_c[:420]}", flush=True)
                break

# ---------------- 5. CHECK LOCAL SAS_GH FILES & EBI FTP SIZES ----------------
print("\n=== 5. GENES & HEALTH STUDY 2 COVERAGE & FTP PROBE ===", flush=True)
for rel in ["data/presubmission_gwas/SAS_GH_Creatinine_GCST90448603_GRCh38.tsv.gz", "data/presubmission_gwas/SAS_GH_RandomGlucose_GCST90448611_GRCh38.tsv.gz"]:
    df = pd.read_csv(ROOT / rel, sep="\t", nrows=500000, dtype={"chr": str})
    hits = {}
    for g, ch, lo, hi in LOCI_38:
        n = int(((df["chr"] == ch) & (df["pos_grch38"] >= lo) & (df["pos_grch38"] <= hi)).sum())
        if n: hits[g] = n
    print(f"  {Path(rel).name}: rows={len(df):,}, loci={hits}", flush=True)

for acc, nm in [
    ("GCST90448599", "ALT"), ("GCST90448604", "CRP"), ("GCST90448614", "HbA1c"),
    ("GCST90448624", "Platelets"), ("GCST90448626", "RDW"), ("GCST90448638", "WBC"),
]:
    url = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90448001-GCST90449000/{acc}/{acc}.tsv.gz"
    rh = requests.head(url, timeout=20, allow_redirects=True)
    sz = int(rh.headers.get("Content-Length", 0))
    print(f"  {acc} ({nm}): HTTP {rh.status_code}, size={sz/1e6:.1f} MB", flush=True)
