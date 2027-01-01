#!/usr/bin/env python3
"""Stream-extract +/-250 kb GRCh37 cis windows around all 18 Study 1-3 loci from
Suzuki Nature 2024 T2DGGI SAS and Mahajan Nat Genet 2022 DIAMANTE SAS zip archives,
lift to GRCh38 via local hg19ToHg38.over.chain.gz, and save compact TSV.gz files.
Also prints chrX coverage and max Ncases/Neff observed.
"""
import gzip, time, zipfile
from pathlib import Path
from pyliftover import LiftOver

ROOT = Path(r"c:\Users\Dr. Atanu Dutta\Desktop\Mendelian Randomisation")
D = ROOT / "data/ext_t2dggi"
CHAIN = ROOT / "data/pan_ukbb/hg19ToHg38.over.chain.gz"

# GRCh37 (hg19) gene bounds +/- 250 kb (verify Study 1-3 all covered)
LOCI_37 = [
    ("LPA",      "6",  160952515 - 250_000, 161087407 + 250_000),
    ("PCSK9",    "1",  55505221 - 250_000,  55530525 + 250_000),
    ("GLP1R",    "6",  39016574 - 250_000,  39055519 + 250_000),
    ("GIPR",     "19", 46171479 - 250_000,  46186980 + 250_000),
    ("SLC5A2",   "16", 31494323 - 250_000,  31502181 + 250_000),
    ("PNPLA3",   "22", 44319619 - 250_000,  44348073 + 250_000),
    ("HSD17B13", "4",  88224000 - 250_000,  88260000 + 250_000),
    ("IL6R",     "1",  154377669 - 250_000, 154441926 + 250_000),
    ("TYK2",     "19", 10461204 - 250_000,  10491279 + 250_000),
    ("JAK2",     "9",  4984390 - 250_000,   5128183 + 250_000),
    ("UGT1A1",   "2",  234668879 - 250_000, 234681945 + 250_000),
    ("MTHFR",    "1",  11845787 - 250_000,  11866160 + 250_000),
    ("CUBN",     "10", 16865965 - 250_000,  17171851 + 250_000),
    ("TCN2",     "22", 31003084 - 250_000,  31023209 + 250_000),
    ("FUT2",     "19", 49199228 - 250_000,  49209216 + 250_000),
    ("TMPRSS6",  "22", 37461045 - 250_000,  37506930 + 250_000),
    ("HFE",      "6",  26087509 - 250_000,  26098571 + 250_000),
    ("G6PD",     "X",  153759606 - 250_000, 153775787 + 250_000),
]
BY_CHR = {}
for g, ch, lo, hi in LOCI_37:
    BY_CHR.setdefault(ch, []).append((g, lo, hi))

lo_obj = LiftOver(str(CHAIN))
def lift38(ch, p37):
    res = lo_obj.convert_coordinate("chr" + ch, p37)
    return str(int(res[0][1])) if res else ""

# 1. T2DGGI SAS
t0 = time.time()
out1 = D / "T2DGGI_SAS_18loci_GRCh38.tsv.gz"
print(">>> Extracting T2DGGI SAS...", flush=True)
n_tot = n_kept = n_x = 0
max_nc = max_nctrl = max_neff = 0.0
counts = {}
with zipfile.ZipFile(D / "Suzuki.Nature2024.T2DGGI.SAS.sumstats.zip", "r") as z:
    with z.open("SAS_Metal_LDSC-CORR_Neff.v2.txt") as raw, gzip.open(out1, "wt", encoding="utf-8") as fout:
        hdr = raw.readline().decode("utf-8", "replace").strip()
        print("  HDR:", hdr, flush=True)
        fout.write("chr\tpos_grch37\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\tncases\tncontrols\tneff\tgene\n")
        for bl in raw:
            n_tot += 1
            parts = bl.decode("ascii", "ignore").strip().split("\t")
            if len(parts) < 11: continue
            c = parts[0].replace("chr", "")
            if c in ("X", "23"): n_x += 1; c = "X"
            if c not in BY_CHR: continue
            try: p37 = int(parts[1])
            except ValueError: continue
            ghit = None
            for g, lo, hi in BY_CHR[c]:
                if lo <= p37 <= hi: ghit = g; break
            if ghit is None: continue
            p38 = lift38(c, p37)
            nc, nctrl, neff = float(parts[8]), float(parts[9]), float(parts[10])
            if nc > max_nc: max_nc = nc
            if nctrl > max_nctrl: max_nctrl = nctrl
            if neff > max_neff: max_neff = neff
            fout.write(f"{c}\t{p37}\t{p38}\t{parts[2].upper()}\t{parts[3].upper()}\t{parts[6]}\t{parts[4]}\t{parts[5]}\t{parts[7]}\t{parts[8]}\t{parts[9]}\t{parts[10]}\t{ghit}\n")
            counts[ghit] = counts.get(ghit, 0) + 1
            n_kept += 1
print(f"  DONE T2DGGI SAS in {time.time()-t0:.1f}s: total={n_tot:,} chrX_total={n_x:,} kept={n_kept:,} size={out1.stat().st_size:,} B", flush=True)
print(f"  MAX Ncases={max_nc:,.0f} Ncontrols={max_nctrl:,.0f} Neff={max_neff:,.1f}", flush=True)
print(f"  Locus counts: {dict(sorted(counts.items()))}", flush=True)

# 2. DIAMANTE SAS
t0 = time.time()
out2 = D / "DIAMANTE_SAS_18loci_GRCh38.tsv.gz"
print("\n>>> Extracting DIAMANTE SAS...", flush=True)
n_tot = n_kept = n_x = 0
counts2 = {}
with zipfile.ZipFile(D / "Mahajan.NatGen2022.DIAMANTE-SAS.sumstat.zip", "r") as z:
    with z.open("DIAMANTE-SAS.sumstat.txt") as raw, gzip.open(out2, "wt", encoding="utf-8") as fout:
        hdr = raw.readline().decode("utf-8", "replace").strip()
        print("  HDR:", hdr, flush=True)
        fout.write("rsid\tchr\tpos_grch37\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\tgene\n")
        for bl in raw:
            n_tot += 1
            parts = bl.decode("ascii", "ignore").strip().split()
            if len(parts) < 10: continue
            c = parts[0].replace("chr", "")
            if c in ("X", "23"): n_x += 1; c = "X"
            if c not in BY_CHR: continue
            try: p37 = int(parts[1])
            except ValueError: continue
            ghit = None
            for g, lo, hi in BY_CHR[c]:
                if lo <= p37 <= hi: ghit = g; break
            if ghit is None: continue
            p38 = lift38(c, p37)
            fout.write(f"{parts[3]}\t{c}\t{p37}\t{p38}\t{parts[4].upper()}\t{parts[5].upper()}\t{parts[6]}\t{parts[7]}\t{parts[8]}\t{parts[9]}\t{ghit}\n")
            counts2[ghit] = counts2.get(ghit, 0) + 1
            n_kept += 1
print(f"  DONE DIAMANTE SAS in {time.time()-t0:.1f}s: total={n_tot:,} chrX_total={n_x:,} kept={n_kept:,} size={out2.stat().st_size:,} B", flush=True)
print(f"  Locus counts: {dict(sorted(counts2.items()))}", flush=True)
