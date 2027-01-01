#!/usr/bin/env python3
"""
Fetch cis-loci across Studies 1-3 for external non-overlapping replication &
negative-control triangulation (Item 3 & Item 5):
  Tabix HTTP Range (GRCh38):
    - Anstee 2020 biopsy MASLD (GCST90011885, 0% UKB, N=1,483/17,781 EUR)
    - Liver fat MRI-PDFF (GCST90566817, N=27,243 EUR [UKB imaging subcohort])
    - FinnGen R13 CKD (N14_CHRONKIDNEYDIS, 0% UKB, N=14,402/477,611 EUR)
    - FinnGen R13 Cirrhosis (CIRRHOSIS_BROAD, 0% UKB, N=6,090/494,096 EUR)
    - Genes & Health Creatinine SAS (GCST90448603, 0% UKB, N=38,000 SAS)
    - Genes & Health Random Glucose SAS (GCST90448611, 0% UKB, N=38,000 SAS)
  Streamed GRCh37 + Liftover -> GRCh38:
    - Wuttke 2019 CKDGen eGFR EUR non-UKB (GCST008059 nstud42)
    - MAGIC 2hGlu EUR (GCST90002227, 0% UKB, N=63,396)
    - MAGIC Fasting Glucose EUR (GCST90002232, 0% UKB, N=200,622)
    - MAGIC Fasting Glucose SAS (GCST90002234, 0% UKB, N=9,343)
    - MAGIC HbA1c EUR (GCST90002244, 0% UKB, N=146,806)
"""

from __future__ import annotations

import glob
import gzip
import math
import os
import struct
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests
from pyliftover import LiftOver

OUT_DIR = Path("data/presubmission_gwas")
RAW_DIR = OUT_DIR / "raw"
CHAIN_PATH = "data/pan_ukbb/hg19ToHg38.over.chain.gz"

# Broad cis windows spanning Studies 1, 2, and 3 targets
REGIONS_GRCH38: List[Tuple[str, int, int]] = [
    ("6", 160100000, 161100000),   # S1: LPA
    ("1", 54800000, 55300000),     # S1: PCSK9
    ("6", 38840000, 39300000),     # S2: GLP1R
    ("19", 45460000, 45900000),    # S2: GIPR
    ("16", 31280000, 31700000),    # S2: SLC5A2
    ("1", 154200000, 154700000),   # S2: IL6R
    ("19", 10150000, 10600000),    # S2: TYK2
    ("9", 4780000, 5330000),       # S2: JAK2
    ("4", 87100000, 87550000),     # S2: HSD17B13
    ("22", 43720000, 44170000),    # S2: PNPLA3
    ("22", 36860000, 37320000),    # S2/S3: TMPRSS6
    ("6", 25880000, 26300000),     # S2/S3: HFE
    ("X", 154250000, 154780000),   # S2/S3: G6PD
    ("2", 233500000, 233950000),   # S3: UGT1A1
    ("10", 16650000, 17370000),    # S3: CUBN
    ("19", 48600000, 48850000),    # S3: FUT2
    ("22", 30500000, 30750000),    # S3: TCN2
    ("1", 11650000, 12050000),     # S3: MTHFR
]

REGIONS_GRCH37: List[Tuple[str, int, int]] = [
    ("6", 160500000, 161550000),   # LPA
    ("1", 55250000, 55800000),     # PCSK9
    ("6", 38810000, 39270000),     # GLP1R
    ("19", 45960000, 46410000),    # GIPR
    ("16", 31290000, 31720000),    # SLC5A2
    ("1", 154170000, 154670000),   # IL6R
    ("19", 10260000, 10720000),    # TYK2
    ("9", 4780000, 5330000),       # JAK2
    ("4", 88020000, 88480000),     # HSD17B13
    ("22", 44110000, 44570000),    # PNPLA3
    ("22", 37250000, 37720000),    # TMPRSS6
    ("6", 25880000, 26300000),     # HFE
    ("X", 153500000, 154050000),   # G6PD
    ("2", 234400000, 234860000),   # UGT1A1
    ("10", 16690000, 17420000),    # CUBN
    ("19", 49100000, 49360000),    # FUT2
    ("22", 30890000, 31150000),    # TCN2
    ("1", 11710000, 12110000),     # MTHFR
]

# Fast O(1) dict by chrom -> list of (start, end)
def _index_regions(regs: List[Tuple[str, int, int]]) -> Dict[str, List[Tuple[int, int]]]:
    out: Dict[str, List[Tuple[int, int]]] = {}
    for c, s, e in regs:
        out.setdefault(c, []).append((s, e))
    return out

IDX_38 = _index_regions(REGIONS_GRCH38)
IDX_37 = _index_regions(REGIONS_GRCH37)

def norm_chr(c: str) -> str:
    s = str(c).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    if s in ("23", "x", "X"):
        return "X"
    return s

def in_idx(idx_map: Dict[str, List[Tuple[int, int]]], c: str, pos: int) -> bool:
    for s, e in idx_map.get(c, ()):
        if s <= pos <= e:
            return True
    return False

def safe_float(val: str) -> Optional[float]:
    s = val.strip()
    if not s or s.upper() in {"NA", "NAN", ".", "NULL", "INF", "-INF"}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None

def reg2bins(beg: int, end: int) -> List[int]:
    end -= 1
    bins = [0]
    for k in range(1 + (beg >> 26), 2 + (end >> 26)):
        bins.append(k)
    for k in range(9 + (beg >> 23), 10 + (end >> 23)):
        bins.append(k)
    for k in range(73 + (beg >> 20), 74 + (end >> 20)):
        bins.append(k)
    for k in range(585 + (beg >> 17), 586 + (end >> 17)):
        bins.append(k)
    for k in range(4681 + (beg >> 14), 4682 + (end >> 14)):
        bins.append(k)
    return bins

def fetch_curl(url: str, byte_range: Optional[str] = None, max_tries: int = 5) -> bytes:
    for attempt in range(max_tries):
        cmd = ["curl.exe", "-s", "-L", "--fail", "--connect-timeout", "20", "--max-time", "120"]
        if byte_range:
            cmd.extend(["-r", byte_range])
        cmd.append(url)
        res = subprocess.run(cmd, capture_output=True)
        if res.returncode == 0 and res.stdout:
            return res.stdout
        time.sleep(min(10, 2 * (attempt + 1)))
    raise RuntimeError(f"curl failed for {url} range={byte_range}")

def fetch_range_chunked(url: str, start: int, end: int, max_span: int = 32_000_000) -> bytes:
    if end - start + 1 <= max_span:
        return fetch_curl(url, f"{start}-{end}")
    out = bytearray()
    cur = start
    while cur <= end:
        nxt = min(cur + max_span - 1, end)
        out.extend(fetch_curl(url, f"{cur}-{nxt}"))
        cur = nxt + 1
    return bytes(out)

def parse_tbi_ranges(tbi_bytes: bytes, regions: List[Tuple[str, int, int]]) -> List[Tuple[int, int]]:
    raw = gzip.decompress(tbi_bytes)
    if raw[:4] != b"TBI\x01":
        raise ValueError("Invalid TBI magic")
    n_ref, _fmt, _cs, _cb, _ce, _meta, _skip, l_nm = struct.unpack_from("<8i", raw, 4)
    offset = 36
    names = [n.decode() for n in raw[offset : offset + l_nm].split(b"\x00")[:-1]]
    offset += l_nm
    target_by_ref: Dict[int, List[Tuple[int, int]]] = {}
    for idx, rname in enumerate(names):
        norm = norm_chr(rname)
        for reg_chr, beg, end in regions:
            if norm == reg_chr:
                target_by_ref.setdefault(idx, []).append((beg - 1, end))
    byte_intervals: List[Tuple[int, int]] = []
    for ref_idx in range(n_ref):
        n_bin = struct.unpack_from("<i", raw, offset)[0]
        offset += 4
        bins_data: Dict[int, List[Tuple[int, int]]] = {}
        need_ref = ref_idx in target_by_ref
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", raw, offset)
            offset += 8
            if need_ref:
                bins_data[bin_id] = [
                    struct.unpack_from("<QQ", raw, offset + 16 * c) for c in range(n_chunk)
                ]
            offset += 16 * n_chunk
        n_intv = struct.unpack_from("<i", raw, offset)[0]
        offset += 4
        if need_ref:
            intv = struct.unpack_from(f"<{n_intv}Q", raw, offset)
            for beg, end in target_by_ref[ref_idx]:
                q_bins = reg2bins(beg, end)
                lin_idx = beg >> 14
                min_voff = intv[lin_idx] if lin_idx < n_intv else 0
                end_lin = (end >> 14) + 2
                end_voff = 0
                for k in range(end_lin, min(end_lin + 128, n_intv)):
                    if intv[k] > min_voff:
                        end_voff = intv[k]
                        break
                for b in q_bins:
                    for cnk_beg, cnk_end in bins_data.get(b, ()):
                        if cnk_end > min_voff and (end_voff == 0 or cnk_beg <= end_voff):
                            s_voff = max(cnk_beg, min_voff)
                            e_voff = min(cnk_end, end_voff) if end_voff > 0 else cnk_end
                            if e_voff >= s_voff:
                                byte_intervals.append((s_voff >> 16, (e_voff >> 16) + 65536))
        offset += 8 * n_intv
    if not byte_intervals:
        return []
    byte_intervals.sort()
    merged: List[Tuple[int, int]] = [byte_intervals[0]]
    for s, e in byte_intervals[1:]:
        ps, pe = merged[-1]
        if s <= pe + 65536:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged

def iter_bgzf_lines(buf: bytes) -> List[str]:
    pos = 0
    chunks: List[bytes] = []
    n = len(buf)
    while pos + 18 <= n:
        if buf[pos] != 31 or buf[pos + 1] != 139 or not (buf[pos + 3] & 4):
            break
        xlen = struct.unpack_from("<H", buf, pos + 10)[0]
        sub = pos + 12
        end_sub = sub + xlen
        bsize = None
        while sub + 4 <= end_sub:
            si1, si2, slen = struct.unpack_from("<BBH", buf, sub)
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", buf, sub + 4)[0]
                break
            sub += 4 + slen
        if bsize is None or pos + bsize + 1 > n:
            break
        chunks.append(gzip.decompress(buf[pos : pos + bsize + 1]))
        pos += bsize + 1
    return b"".join(chunks).decode("utf-8", "replace").splitlines()

def build_rsid_lookups() -> Tuple[Dict[Tuple[str, int, str, str], str], Dict[Tuple[str, int, str, str], str]]:
    """Build GRCh38 lookup from existing S1/S2/S3 GWAS files + GRCh37 lookup from 1000G EUR/SAS .bim."""
    lk38: Dict[Tuple[str, int, str, str], str] = {}
    for pat in ["data/gwas/*.tsv.gz", "data/pan_ukbb/*.tsv.gz", "data/study2/gwas/*.tsv.gz", "data/study3/gwas/*.tsv.gz"]:
        for fp in glob.glob(pat):
            with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as f:
                hdr = f.readline().rstrip("\r\n").split("\t")
                cols = {c: i for i, c in enumerate(hdr)}
                if not ("rsid" in cols and "chr" in cols):
                    continue
                pc = cols.get("pos_grch38", cols.get("pos", -1))
                if pc < 0:
                    continue
                rc, cc, eac, oac = cols["rsid"], cols["chr"], cols["effect_allele"], cols["other_allele"]
                for line in f:
                    p = line.rstrip("\r\n").split("\t")
                    if len(p) <= max(rc, cc, pc, eac, oac):
                        continue
                    rs = p[rc]
                    if not rs.startswith("rs"):
                        continue
                    c = norm_chr(p[cc])
                    try:
                        pos = int(p[pc])
                    except ValueError:
                        continue
                    if not in_idx(IDX_38, c, pos):
                        continue
                    ea, oa = p[eac].upper(), p[oac].upper()
                    lk38.setdefault((c, pos, ea, oa), rs)
                    lk38.setdefault((c, pos, oa, ea), rs)

    lk37: Dict[Tuple[str, int, str, str], str] = {}
    for bf in ["data/ld_ref/EUR.bim", "data/ld_ref/SAS.bim"]:
        if not os.path.exists(bf):
            continue
        with open(bf, "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                p = line.rstrip("\r\n").split("\t")
                if len(p) < 6:
                    continue
                c = norm_chr(p[0])
                rs = p[1]
                if not rs.startswith("rs"):
                    continue
                try:
                    pos37 = int(p[3])
                except ValueError:
                    continue
                if not in_idx(IDX_37, c, pos37):
                    continue
                a1, a2 = p[4].upper(), p[5].upper()
                lk37.setdefault((c, pos37, a1, a2), rs)
                lk37.setdefault((c, pos37, a2, a1), rs)

    print(f"[INFO] Lookups built: GRCh38={len(lk38)//2:,} pairs | GRCh37_1kg={len(lk37)//2:,} pairs", flush=True)
    return lk38, lk37

def fetch_tabix_file(name: str, url: str, schema: str, out_path: Path) -> None:
    if out_path.exists() and out_path.stat().st_size > 1000:
        print(f">>> Skipping tabix {name} (exists: {out_path})", flush=True)
        return
    print(f">>> Tabix-fetching {name} ...", flush=True)
    ranges = parse_tbi_ranges(fetch_curl(url + ".tbi"), REGIONS_GRCH38)
    hdr_lines = iter_bgzf_lines(fetch_curl(url, "0-65535"))
    cols = hdr_lines[0].lstrip("#").split("\t")
    idx = {c: i for i, c in enumerate(cols)}

    seen = set()
    kept = 0
    tmp = out_path.with_suffix(".tmp.gz")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    extra_check_rows = []
    with gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        for s, e in ranges:
            for line in iter_bgzf_lines(fetch_range_chunked(url, s, e)):
                if not line or line.startswith("#") or line.startswith("chromosome\t") or line.startswith("chrom\t"):
                    continue
                parts = line.split("\t")
                if len(parts) < len(cols) - 2 or len(parts) <= max(idx.values()):
                    continue
                if schema == "finngen":
                    c = norm_chr(parts[idx["chrom"]])
                    try:
                        pos = int(parts[idx["pos"]])
                    except ValueError:
                        continue
                    if not in_idx(IDX_38, c, pos):
                        continue
                    ea, oa = parts[idx["alt"]].upper(), parts[idx["ref"]].upper()
                    rsid = parts[idx["rsids"]].split(",")[0].strip()
                    eaf = safe_float(parts[idx["af_alt"]])
                    beta = safe_float(parts[idx["beta"]])
                    se = safe_float(parts[idx["sebeta"]])
                    pval = safe_float(parts[idx["pval"]])
                elif schema in ("gwas_catalog", "anstee_or"):
                    c = norm_chr(parts[idx["chromosome"]])
                    try:
                        pos = int(parts[idx["base_pair_location"]])
                    except ValueError:
                        continue
                    if not in_idx(IDX_38, c, pos):
                        continue
                    ea, oa = parts[idx["effect_allele"]].upper(), parts[idx["other_allele"]].upper()
                    rs_col = idx.get("rsid", idx.get("variant_id", -1))
                    rsid = parts[rs_col].strip().split(",")[0] if rs_col >= 0 else ""
                    eaf = safe_float(parts[idx["effect_allele_frequency"]]) if "effect_allele_frequency" in idx else None
                    se = safe_float(parts[idx["standard_error"]])
                    pval = safe_float(parts[idx["p_value"]])
                    if schema == "anstee_or":
                        orv = safe_float(parts[idx["odds_ratio"]])
                        beta = math.log(orv) if (orv is not None and orv > 0) else None
                        if rsid in ("rs738409", "rs6834314", "rs72613567"):
                            extra_check_rows.append((rsid, ea, oa, orv, beta, parts[idx.get("lnOR", -1)] if "lnOR" in idx else "NA", pval))
                    else:
                        beta = safe_float(parts[idx["beta"]])
                else:
                    raise ValueError(schema)

                if not rsid or not rsid.startswith("rs") or len(ea) > 10 or len(oa) > 10 or "," in ea or "," in oa or "*" in ea or "*" in oa:
                    continue
                if None in (beta, se, pval) or se <= 0:
                    continue
                key = (c, pos, ea, oa, rsid)
                if key in seen:
                    continue
                seen.add(key)
                eaf_s = f"{eaf:.6g}" if eaf is not None else "NA"
                gz.write(f"{rsid}\t{c}\t{pos}\t{ea}\t{oa}\t{eaf_s}\t{beta:.6g}\t{se:.6g}\t{pval:.6g}\n")
                kept += 1
    tmp.replace(out_path)
    print(f"    Saved {out_path.name}: {kept:,} SNPs", flush=True)
    if extra_check_rows:
        print(f"    [SIGN CHECK {name}]: {extra_check_rows}", flush=True)

def download_with_resume(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    head = requests.head(url, allow_redirects=True, timeout=20)
    total = int(head.headers.get("Content-Length", "0"))
    accept_ranges = "bytes" in head.headers.get("Accept-Ranges", "").lower()

    if total > 0 and accept_ranges:
        existing = dest.stat().st_size if dest.exists() else 0
        if existing > total:
            dest.unlink(missing_ok=True)
            existing = 0
        if existing < total:
            chunk_sz = 512 * 1024
            ranges = []
            pos = existing
            idx = 0
            while pos < total:
                end = min(total - 1, pos + chunk_sz - 1)
                ranges.append((idx, pos, end))
                pos = end + 1
                idx += 1

            def fetch_chunk(item: tuple[int, int, int]) -> tuple[int, Path]:
                ci, s, e = item
                exp = e - s + 1
                pfile = dest.with_name(f"{dest.name}.part.{ci}")
                if pfile.exists() and pfile.stat().st_size == exp:
                    return ci, pfile
                for attempt in range(12):
                    pfile.unlink(missing_ok=True)
                    cmd = [
                        "curl.exe", "-s", "-S", "-L", "--http1.1",
                        "--speed-limit", "1500", "--speed-time", "15",
                        "--connect-timeout", "15", "--max-time", "45",
                        "-r", f"{s}-{e}",
                        "-o", str(pfile), url,
                    ]
                    res = subprocess.run(cmd, capture_output=True, text=True)
                    got = pfile.stat().st_size if pfile.exists() else 0
                    if res.returncode == 0 and got == exp:
                        return ci, pfile
                    time.sleep(min(6, 0.5 * (attempt + 1)))
                raise RuntimeError(f"Chunk failed: {url} @{s}-{e}")

            with ThreadPoolExecutor(max_workers=10) as cex:
                futs = [cex.submit(fetch_chunk, r) for r in ranges]
                done_cnt = 0
                for fut in as_completed(futs):
                    fut.result()
                    done_cnt += 1
                    if done_cnt == len(ranges) or done_cnt % 25 == 0:
                        print(f"    [{dest.name}] chunks {done_cnt}/{len(ranges)} ({100.0 * done_cnt / len(ranges):.1f}%)", flush=True)

            with open(dest, "ab") as fout:
                for ci, s, e in ranges:
                    pfile = dest.with_name(f"{dest.name}.part.{ci}")
                    with open(pfile, "rb") as fin:
                        fout.write(fin.read())
                    pfile.unlink(missing_ok=True)
        final_sz = dest.stat().st_size
        if final_sz != total:
            raise RuntimeError(f"Size mismatch for {dest.name}: {final_sz} != {total}")
        print(f"    Downloaded {dest.name} ({final_sz:,} bytes)", flush=True)
        return

    for attempt in range(8):
        try:
            existing = dest.stat().st_size if dest.exists() else 0
            if total > 0 and existing == total:
                return
            if total > 0 and existing > total:
                dest.unlink(missing_ok=True)
            cmd = [
                "curl.exe", "-s", "-S", "-L", "--http1.1", "-C", "-",
                "--speed-limit", "5000", "--speed-time", "30",
                "--connect-timeout", "20", "--max-time", "1200",
                "--retry", "3", "--retry-delay", "2",
                "-o", str(dest), url,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            cur_sz = dest.stat().st_size if dest.exists() else 0
            if res.returncode == 0 and (total == 0 or cur_sz >= total):
                print(f"    Downloaded {dest.name} ({cur_sz:,} bytes)", flush=True)
                return
            msg = res.stderr.strip() or f"rc={res.returncode}, size={cur_sz}/{total}"
            raise RuntimeError(msg)
        except Exception as e:
            print(f"    retry {attempt+1}/8 ({dest.name}): {e}", flush=True)
            time.sleep(min(15, 2 * (attempt + 1)))
    raise RuntimeError(f"Download failed: {url}")

def process_grch37_stream(name: str, url: str, mode: str, out_path: Path, lo: LiftOver, lk38: dict, lk37: dict) -> None:
    if out_path.exists() and out_path.stat().st_size > 1000:
        print(f">>> Skipping stream {name} (exists: {out_path})", flush=True)
        return
    raw_file = RAW_DIR / Path(url).name
    print(f">>> Downloading {name} ({raw_file.name}) ...", flush=True)
    download_with_resume(url, raw_file)

    tmp = out_path.with_suffix(".tmp.gz")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    kept = 0
    total_lines = 0
    with gzip.open(raw_file, "rt", encoding="utf-8", errors="replace") as fin, gzip.open(tmp, "wt", encoding="utf-8", newline="\n") as fout:
        fout.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")
        hdr = fin.readline().rstrip("\r\n")
        sep = "\t" if "\t" in hdr else None
        cols = hdr.split(sep)
        idx = {c: i for i, c in enumerate(cols)}
        for line in fin:
            total_lines += 1
            parts = line.rstrip("\r\n").split(sep)
            if len(parts) < 8:
                continue
            if mode == "wuttke_egfr":
                c = norm_chr(parts[idx["Chr"]])
                try:
                    pos37 = int(parts[idx["Pos_b37"]])
                except ValueError:
                    continue
                if not in_idx(IDX_37, c, pos37):
                    continue
                rs_orig = parts[idx["RSID"]].strip()
                ea, oa = parts[idx["Allele1"]].upper(), parts[idx["Allele2"]].upper()
                eaf = safe_float(parts[idx["Freq1"]])
                beta = safe_float(parts[idx["Effect"]])
                se = safe_float(parts[idx["StdErr"]])
                pval = safe_float(parts[idx["P-value"]])
            elif mode == "magic_grch37":
                c = norm_chr(parts[idx["chromosome"]])
                try:
                    pos37 = int(parts[idx["base_pair_location"]])
                except ValueError:
                    continue
                if not in_idx(IDX_37, c, pos37):
                    continue
                ea, oa = parts[idx["effect_allele"]].upper(), parts[idx["other_allele"]].upper()
                rs_orig = parts[idx["variant"]].strip() if "variant" in idx else ""
                if not rs_orig or not rs_orig.startswith("rs"):
                    rs_orig = lk37.get((c, pos37, ea, oa), "")
                eaf = safe_float(parts[idx["effect_allele_frequency"]])
                beta = safe_float(parts[idx["beta"]])
                se = safe_float(parts[idx["standard_error"]])
                pval = safe_float(parts[idx["p_value"]])
            else:
                raise ValueError(mode)

            if len(ea) > 10 or len(oa) > 10 or "," in ea or "," in oa or "*" in ea or "*" in oa:
                continue
            if None in (beta, se, pval) or se <= 0:
                continue
            lifted = lo.convert_coordinate(f"chr{c}", pos37)
            if not lifted:
                continue
            lc, pos38, _, _ = lifted[0]
            c38 = norm_chr(lc)
            if not in_idx(IDX_38, c38, pos38):
                continue
            rsid = rs_orig if (rs_orig and rs_orig.startswith("rs")) else lk38.get((c38, pos38, ea, oa), "")
            if not rsid or not rsid.startswith("rs"):
                rsid = f"chr{c38}_{pos38}_{oa}_{ea}"
            key = (c38, pos38, ea, oa, rsid)
            if key in seen:
                continue
            seen.add(key)
            eaf_s = f"{eaf:.6g}" if eaf is not None else "NA"
            fout.write(f"{rsid}\t{c38}\t{pos38}\t{ea}\t{oa}\t{eaf_s}\t{beta:.6g}\t{se:.6g}\t{pval:.6g}\n")
            kept += 1
    tmp.replace(out_path)
    # Remove raw file after clean cis extraction to save disk space
    try:
        raw_file.unlink()
    except OSError:
        pass
    print(f"    Extracted {out_path.name}: {kept:,} SNPs from {total_lines:,} lines", flush=True)

def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    lk38, lk37 = build_rsid_lookups()
    lo = LiftOver(CHAIN_PATH)

    tabix_jobs = [
        ("Anstee_MASLD_GCST90011885",
         "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90011001-GCST90012000/GCST90011885/harmonised/GCST90011885.h.tsv.gz",
         "anstee_or",
         OUT_DIR / "Anstee_MASLD_GCST90011885_GRCh38.tsv.gz"),
        ("LiverFat_MRIPDFF_GCST90566817",
         "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90566001-GCST90567000/GCST90566817/harmonised/GCST90566817.h.tsv.gz",
         "gwas_catalog",
         OUT_DIR / "LiverFat_MRIPDFF_GCST90566817_GRCh38.tsv.gz"),
        ("FinnGenR13_CKD",
         "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_N14_CHRONKIDNEYDIS.gz",
         "finngen",
         OUT_DIR / "FinnGenR13_CKD_GRCh38.tsv.gz"),
        ("FinnGenR13_Cirrhosis",
         "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_CIRRHOSIS_BROAD.gz",
         "finngen",
         OUT_DIR / "FinnGenR13_Cirrhosis_GRCh38.tsv.gz"),
        ("SAS_GH_Creatinine",
         "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90448001-GCST90449000/GCST90448603/harmonised/GCST90448603.h.tsv.gz",
         "gwas_catalog",
         OUT_DIR / "SAS_GH_Creatinine_GCST90448603_GRCh38.tsv.gz"),
        ("SAS_GH_RandomGlucose",
         "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90448001-GCST90449000/GCST90448611/harmonised/GCST90448611.h.tsv.gz",
         "gwas_catalog",
         OUT_DIR / "SAS_GH_RandomGlucose_GCST90448611_GRCh38.tsv.gz"),
    ]
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(fetch_tabix_file, *j) for j in tabix_jobs]
        for fut in as_completed(futs):
            fut.result()

    stream_jobs = [
        ("Wuttke_CKDGen_eGFR_EA_GCST008059",
         "http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008059/20171017_MW_eGFR_overall_EA_nstud42.dbgap.txt.gz",
         "wuttke_egfr",
         OUT_DIR / "Wuttke_CKDGen_eGFR_EA_GCST008059_GRCh38.tsv.gz"),
        ("MAGIC_2hGlu_EUR_GCST90002227",
         "https://magicinvestigators.org/downloads/MAGIC1000G_2hGlu_EUR.tsv.gz",
         "magic_grch37",
         OUT_DIR / "MAGIC_2hGlu_EUR_GCST90002227_GRCh38.tsv.gz"),
        ("MAGIC_FG_EUR_GCST90002232",
         "https://magicinvestigators.org/downloads/MAGIC1000G_FG_EUR.tsv.gz",
         "magic_grch37",
         OUT_DIR / "MAGIC_FG_EUR_GCST90002232_GRCh38.tsv.gz"),
        ("MAGIC_FG_SAS_GCST90002234",
         "https://magicinvestigators.org/downloads/MAGIC1000G_FG_SAS.tsv.gz",
         "magic_grch37",
         OUT_DIR / "MAGIC_FG_SAS_GCST90002234_GRCh38.tsv.gz"),
        ("MAGIC_HbA1c_EUR_GCST90002244",
         "https://magicinvestigators.org/downloads/MAGIC1000G_HbA1c_EUR.tsv.gz",
         "magic_grch37",
         OUT_DIR / "MAGIC_HbA1c_EUR_GCST90002244_GRCh38.tsv.gz"),
    ]
    # Run cleanly across fast CKDGen Freiburg + AWS CloudFront CDN mirrors
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(process_grch37_stream, j[0], j[1], j[2], j[3], lo, lk38, lk37) for j in stream_jobs]
        for fut in as_completed(futs):
            fut.result()

    print("\n=== ALL EXTERNAL PRESUBMISSION GWAS CIS EXTRACTS COMPLETE ===", flush=True)

if __name__ == "__main__":
    main()
