#!/usr/bin/env python3
"""
Fetch Pan-UK Biobank South Asian (CSA) cis-window summary statistics via
Tabix (.tbi) + BGZF HTTP byte-range requests, save raw GRCh37 cis-extracts
(.tsv.gz), lift coordinates GRCh37 -> GRCh38 using UCSC hg19ToHg38.over.chain.gz,
resolve rsIDs from local GRCh38 GWAS/1000G references, and write canonical
9-column GRCh38 .tsv.gz files ready for arm1_lpa_pcsk9_drug_target_mr.R.
"""

from __future__ import annotations

import gzip
import math
import struct
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

from pyliftover import LiftOver


# GRCh37 cis-windows (+/- 1 Mb around PCSK9 and LPA)
REGIONS_GRCH37: List[Tuple[str, int, int]] = [
    ("1", 54_505_221, 56_530_525),     # PCSK9 GRCh37
    ("6", 159_952_515, 162_087_407),   # LPA GRCh37
]

PAN_UKBB_DATASETS = [
    {
        "name": "PanUKBB_CSA_30790_LPA",
        "url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/biomarkers-30790-both_sexes-irnt.tsv.bgz",
        "tbi_url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/biomarkers-30790-both_sexes-irnt.tsv.bgz.tbi",
        "raw_out": Path("data/pan_ukbb/raw_cis/biomarkers-30790-both_sexes-irnt.CSA.cis_grch37.tsv.bgz"),
        "out_grch38": Path("data/pan_ukbb/PanUKBB_CSA_30790_Lpa_GRCh38.tsv.gz"),
    },
    {
        "name": "PanUKBB_CSA_30780_LDLC",
        "url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/biomarkers-30780-both_sexes-irnt.tsv.bgz",
        "tbi_url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/biomarkers-30780-both_sexes-irnt.tsv.bgz.tbi",
        "raw_out": Path("data/pan_ukbb/raw_cis/biomarkers-30780-both_sexes-irnt.CSA.cis_grch37.tsv.bgz"),
        "out_grch38": Path("data/pan_ukbb/PanUKBB_CSA_30780_LDLC_GRCh38.tsv.gz"),
    },
    {
        "name": "PanUKBB_CSA_411.4_CAD",
        "url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-411.4-both_sexes.tsv.bgz",
        "tbi_url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/phecode-411.4-both_sexes.tsv.bgz.tbi",
        "raw_out": Path("data/pan_ukbb/raw_cis/phecode-411.4-both_sexes.CSA.cis_grch37.tsv.bgz"),
        "out_grch38": Path("data/pan_ukbb/PanUKBB_CSA_411.4_CAD_GRCh38.tsv.gz"),
    },
    {
        "name": "PanUKBB_CSA_I63_AIS",
        "url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/icd10-I63-both_sexes.tsv.bgz",
        "tbi_url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/icd10-I63-both_sexes.tsv.bgz.tbi",
        "raw_out": Path("data/pan_ukbb/raw_cis/icd10-I63-both_sexes.CSA.cis_grch37.tsv.bgz"),
        "out_grch38": Path("data/pan_ukbb/PanUKBB_CSA_I63_AIS_GRCh38.tsv.gz"),
    },
    {
        "name": "PanUKBB_CSA_250.2_T2D",
        "url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/phecode-250.2-both_sexes.tsv.bgz",
        "tbi_url": "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files_tabix/phecode-250.2-both_sexes.tsv.bgz.tbi",
        "raw_out": Path("data/pan_ukbb/raw_cis/phecode-250.2-both_sexes.CSA.cis_grch37.tsv.bgz"),
        "out_grch38": Path("data/pan_ukbb/PanUKBB_CSA_250.2_T2D_GRCh38.tsv.gz"),
    },
]


def fetch_curl(url: str, byte_range: str | None = None, expected_len: int | None = None) -> bytes:
    cmd = ["curl.exe", "-sS", "-L", "--fail", "--http1.1", "--connect-timeout", "15", "--speed-limit", "1024", "--speed-time", "30", "--max-time", "240"]
    if byte_range is not None:
        cmd += ["-r", byte_range]
    cmd.append(url)
    last_err = None
    for attempt in range(6):
        try:
            data = subprocess.check_output(cmd, timeout=250)
            if expected_len is not None and len(data) > expected_len:
                raise RuntimeError(f"Unexpected extra bytes: {len(data)} > {expected_len}")
            return data
        except Exception as e:
            last_err = e
            print(f"    retry {attempt + 1}/6 ({byte_range or 'full'}): {e}")
            time.sleep(min(10, 2 * (attempt + 1)))
    raise last_err


def fetch_range_chunked(url: str, start: int, end: int, chunk_size: int = 262144) -> bytes:
    parts: List[bytes] = []
    cur = start
    while cur <= end:
        nxt = min(end, cur + chunk_size - 1)
        exp = nxt - cur + 1
        data = fetch_curl(url, f"{cur}-{nxt}", expected_len=exp)
        parts.append(data)
        if len(data) < exp:
            break
        cur = nxt + 1
    return b"".join(parts)


def reg2bins(beg: int, end: int) -> set[int]:
    bins = {0}
    end -= 1
    for shift, offset in [(26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)]:
        for k in range(offset + (beg >> shift), offset + (end >> shift) + 1):
            bins.add(k)
    return bins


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
        norm = rname[3:] if rname.lower().startswith("chr") else rname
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
                for b in q_bins:
                    for cnk_beg, cnk_end in bins_data.get(b, ()):
                        if cnk_end > min_voff:
                            s_voff = max(cnk_beg, min_voff)
                            byte_intervals.append((s_voff >> 16, (cnk_end >> 16) + 65536))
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


def build_grch38_rsid_lookup() -> Dict[Tuple[str, int, str, str], str]:
    """Build (chr, pos_grch38, allele_a, allele_b) -> rsid lookup from local GRCh38 GWAS files."""
    lookup: Dict[Tuple[str, int, str, str], str] = {}
    for p in sorted(Path("data/gwas").glob("*.tsv.gz")):
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as f:
            _ = f.readline()
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 5:
                    continue
                rsid, c, pos_s, ea, oa = parts[0], parts[1], parts[2], parts[3].upper(), parts[4].upper()
                if not rsid.startswith("rs"):
                    continue
                pos = int(pos_s)
                lookup.setdefault((c, pos, ea, oa), rsid)
                lookup.setdefault((c, pos, oa, ea), rsid)
    print(f"[INFO] Built GRCh38 rsID lookup with {len(lookup) // 2:,} allele-pairs")
    return lookup


def safe_float(val: str) -> float | None:
    s = val.strip()
    if not s or s.upper() in {"NA", "NAN", ".", "NULL"}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def main() -> None:
    lo = LiftOver("data/pan_ukbb/hg19ToHg38.over.chain.gz")
    rsid_lookup = build_grch38_rsid_lookup()
    reg_lookup = {c: (b, e) for c, b, e in REGIONS_GRCH37}

    for ds in PAN_UKBB_DATASETS:
        if ds["out_grch38"].exists() and ds["out_grch38"].stat().st_size > 1000:
            print(f"\n>>> Skipping {ds['name']} (already exists: {ds['out_grch38']})", flush=True)
            continue
        print(f"\n>>> Fetching {ds['name']} ...", flush=True)
        tbi_bytes = fetch_curl(ds["tbi_url"])
        ranges = parse_tbi_ranges(tbi_bytes, REGIONS_GRCH37)
        print(f"  Merged byte ranges: {ranges}", flush=True)

        hdr_lines = iter_bgzf_lines(fetch_curl(ds["url"], "0-65535"))
        header = hdr_lines[0]
        cols = header.split("\t")
        idx = {c: i for i, c in enumerate(cols)}
        af_col = "af_CSA" if "af_CSA" in idx else "af_controls_CSA"
        keep_cols = ["chr", "pos", "ref", "alt", af_col, "beta_CSA", "se_CSA", "neglog10_pval_CSA", "low_confidence_CSA"]
        keep_idx = [idx[c] for c in keep_cols]

        ds["raw_out"].parent.mkdir(parents=True, exist_ok=True)
        ds["out_grch38"].parent.mkdir(parents=True, exist_ok=True)
        raw_tmp = ds["raw_out"].with_suffix(".tmp.bgz")
        lift_tmp = ds["out_grch38"].with_suffix(".tmp.gz")

        raw_cnt = 0
        lift_cnt = 0
        seen_raw = set()
        seen_lift = set()

        with gzip.open(raw_tmp, "wt", encoding="utf-8", newline="\n") as fraw, \
             gzip.open(lift_tmp, "wt", encoding="utf-8", newline="\n") as flift:
            fraw.write("\t".join(["chr", "pos", "ref", "alt", "af_CSA", "beta_CSA", "se_CSA", "neglog10_pval_CSA", "low_confidence_CSA"]) + "\n")
            flift.write("rsid\tchr\tpos_grch38\teffect_allele\tother_allele\teaf\tbeta\tse\tpval\n")

            for s, e in ranges:
                buf = fetch_range_chunked(ds["url"], s, e)
                for line in iter_bgzf_lines(buf):
                    if not line or line.startswith("chr\t"):
                        continue
                    parts = line.split("\t")
                    if len(parts) <= max(keep_idx):
                        continue
                    c = parts[idx["chr"]].strip()
                    c_norm = c[3:] if c.lower().startswith("chr") else c
                    if c_norm not in reg_lookup:
                        continue
                    try:
                        pos37 = int(parts[idx["pos"]])
                    except ValueError:
                        continue
                    b37, e37 = reg_lookup[c_norm]
                    if not (b37 <= pos37 <= e37):
                        continue

                    ref = parts[idx["ref"]].strip().upper()
                    alt = parts[idx["alt"]].strip().upper()
                    key_r = (c_norm, pos37, ref, alt)
                    if key_r in seen_raw:
                        continue
                    seen_raw.add(key_r)

                    # Skip rows missing CSA summary stats
                    af_v = safe_float(parts[idx[af_col]])
                    beta_v = safe_float(parts[idx["beta_CSA"]])
                    se_v = safe_float(parts[idx["se_CSA"]])
                    nlp_v = safe_float(parts[idx["neglog10_pval_CSA"]])
                    if beta_v is None or se_v is None or se_v <= 0 or nlp_v is None:
                        continue

                    raw_row = [parts[i].strip() for i in keep_idx]
                    fraw.write("\t".join(raw_row) + "\n")
                    raw_cnt += 1

                    # Lift GRCh37 -> GRCh38 for biallelic SNPs
                    if len(ref) != 1 or len(alt) != 1:
                        continue
                    lifted = lo.convert_coordinate(f"chr{c_norm}", pos37)
                    if not lifted:
                        continue
                    lc, pos38, strand, _ = lifted[0]
                    lc_norm = lc[3:] if lc.lower().startswith("chr") else lc
                    if lc_norm != c_norm:
                        continue

                    rsid = rsid_lookup.get((c_norm, pos38, alt, ref)) or f"chr{c_norm}:{pos38}:{ref}:{alt}"
                    key_l = (c_norm, pos38, alt, ref)
                    if key_l in seen_lift:
                        continue
                    seen_lift.add(key_l)

                    pval = 1e-300 if nlp_v > 300.0 else (10.0 ** (-nlp_v))
                    af_str = f"{af_v:.6g}" if af_v is not None else "NA"
                    flift.write(f"{rsid}\t{c_norm}\t{pos38}\t{alt}\t{ref}\t{af_str}\t{beta_v:.6g}\t{se_v:.6g}\t{pval:.6e}\n")
                    lift_cnt += 1

        raw_tmp.replace(ds["raw_out"])
        lift_tmp.replace(ds["out_grch38"])
        print(f"  Raw CSA GRCh37: {raw_cnt:,} -> {ds['raw_out']} ({ds['raw_out'].stat().st_size/1024:.1f} KB)")
        print(f"  Lifted GRCh38 : {lift_cnt:,} -> {ds['out_grch38']} ({ds['out_grch38'].stat().st_size/1024:.1f} KB)")


if __name__ == "__main__":
    main()
