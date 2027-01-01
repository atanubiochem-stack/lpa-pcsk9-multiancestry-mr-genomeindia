#!/usr/bin/env python3
"""
Fetch and preprocess cis-window summary statistics for Arm 1 (LPA and PCSK9)
directly from remote BGZF+Tabix-indexed GWAS Catalog (.h.tsv.gz) and FinnGen (.gz)
files using HTTP byte-range requests.

Outputs standardized 9-column .tsv.gz files in data/gwas/ matching CONFIG$col_map:
  rsid, chr, pos_grch38, effect_allele, other_allele, eaf, beta, se, pval
"""

from __future__ import annotations

import gzip
import io
import struct
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple


REGIONS: List[Tuple[str, int, int]] = [
    ("1", 54_000_000, 56_100_000),     # PCSK9 cis-region (+/- ~1 Mb)
    ("6", 159_500_000, 161_700_000),   # LPA cis-region (+/- ~1 Mb)
]

DATASETS = [
    {
        "name": "GCST90468081 (LPA)",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90468001-GCST90469000/GCST90468081/harmonised/GCST90468081.h.tsv.gz",
        "out": Path("data/gwas/GCST90468081_UKB_Lpa_GRCh38.tsv.gz"),
        "schema": "gwas_catalog",
    },
    {
        "name": "GCST90239658 (LDL-C)",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90239001-GCST90240000/GCST90239658/harmonised/GCST90239658.h.tsv.gz",
        "out": Path("data/gwas/GCST90239658_GLGC2021_LDLC_GRCh38.tsv.gz"),
        "schema": "gwas_catalog",
    },
    {
        "name": "GCST90132314 (CAD)",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz",
        "out": Path("data/gwas/GCST90132314_Aragam2022_CAD_GRCh38.tsv.gz"),
        "schema": "gwas_catalog",
    },
    {
        "name": "GCST90104540 (AIS)",
        "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90104001-GCST90105000/GCST90104540/harmonised/GCST90104540.h.tsv.gz",
        "out": Path("data/gwas/GCST90104540_GIGASTROKE_AIS_GRCh38.tsv.gz"),
        "schema": "gwas_catalog",
    },
    {
        "name": "finngen_R10_T2D",
        "url": "https://storage.googleapis.com/finngen-public-data-r10/summary_stats/finngen_R10_T2D.gz",
        "out": Path("data/gwas/finngen_R10_T2D_GRCh38.tsv.gz"),
        "schema": "finngen",
    },
]


def fetch_curl(url: str, byte_range: str | None = None, expected_len: int | None = None) -> bytes:
    import time
    cmd = [
        "curl.exe", "-sS", "-L", "--fail", "--http1.1",
        "--connect-timeout", "15", "--max-time", "45",
    ]
    if byte_range is not None:
        cmd += ["-r", byte_range]
    cmd.append(url)
    last_err = None
    for attempt in range(8):
        try:
            data = subprocess.check_output(cmd, timeout=50)
            if expected_len is not None and len(data) > expected_len:
                raise RuntimeError(f"Unexpected extra bytes: {len(data)} > {expected_len}")
            return data
        except Exception as e:
            last_err = e
            print(f"    retry {attempt + 1}/8 ({byte_range or 'full'}): {e}")
            time.sleep(min(10, 2 * (attempt + 1)))
    raise last_err


def fetch_range_chunked(url: str, start: int, end: int, chunk_size: int = 262144) -> bytes:
    """Fetch [start, end] inclusive in chunks so flaky FTP/HTTP servers can retry cleanly."""
    parts: List[bytes] = []
    cur = start
    while cur <= end:
        nxt = min(end, cur + chunk_size - 1)
        exp = nxt - cur + 1
        data = fetch_curl(url, f"{cur}-{nxt}", expected_len=exp)
        parts.append(data)
        print(f"    fetched {cur}-{nxt} ({len(data)} bytes)")
        if len(data) < exp:
            break  # Reached EOF
        cur = nxt + 1
    return b"".join(parts)


def reg2bins(beg: int, end: int) -> set[int]:
    """Tabix 0-based half-open [beg, end) bin set."""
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
                chunks = [struct.unpack_from("<QQ", raw, offset + 16 * c) for c in range(n_chunk)]
                bins_data[bin_id] = chunks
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
                            coff_start = s_voff >> 16
                            coff_end = (cnk_end >> 16) + 65536
                            byte_intervals.append((coff_start, coff_end))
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
    """Decompress all complete BGZF blocks in buf and return decoded lines."""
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


def parse_header_indices(header_line: str, schema: str) -> Dict[str, int]:
    cols = header_line.lstrip("#").split("\t")
    col_idx = {c: i for i, c in enumerate(cols)}
    if schema == "gwas_catalog":
        mapping = {
            "rsid": "rsid",
            "chr": "chromosome",
            "pos_grch38": "base_pair_location",
            "effect_allele": "effect_allele",
            "other_allele": "other_allele",
            "eaf": "effect_allele_frequency",
            "beta": "beta",
            "se": "standard_error",
            "pval": "p_value",
        }
    elif schema == "finngen":
        mapping = {
            "rsid": "rsids",
            "chr": "chrom",
            "pos_grch38": "pos",
            "effect_allele": "alt",
            "other_allele": "ref",
            "eaf": "af_alt",
            "beta": "beta",
            "se": "sebeta",
            "pval": "pval",
        }
    else:
        raise ValueError(f"Unknown schema: {schema}")
    return {out_k: col_idx[src_k] for out_k, src_k in mapping.items()}


def process_dataset(ds: dict) -> None:
    out_path: Path = ds["out"]
    if out_path.exists() and out_path.stat().st_size > 1000:
        print(f"\n>>> Skipping {ds['name']} (already exists: {out_path})")
        return

    print(f"\n>>> Fetching {ds['name']} ...")
    url = ds["url"]
    tbi_bytes = fetch_curl(url + ".tbi")
    ranges = parse_tbi_ranges(tbi_bytes, REGIONS)
    print(f"  Merged byte ranges: {len(ranges)} -> {ranges}")

    # Read header from block 0
    hdr_buf = fetch_curl(url, "0-65535")
    hdr_lines = iter_bgzf_lines(hdr_buf)
    if not hdr_lines:
        raise RuntimeError(f"Could not read header from {url}")
    header_line = hdr_lines[0]
    idx_map = parse_header_indices(header_line, ds["schema"])

    region_lookup = {c: (beg, end) for c, beg, end in REGIONS}
    out_cols = ["rsid", "chr", "pos_grch38", "effect_allele", "other_allele", "eaf", "beta", "se", "pval"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(".tmp.gz")

    kept = 0
    seen = set()
    with gzip.open(tmp_path, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("\t".join(out_cols) + "\n")
        for s, e in ranges:
            buf = fetch_range_chunked(url, s, e)
            for line in iter_bgzf_lines(buf):
                if not line or line.startswith("#") or line.startswith("chromosome\t"):
                    continue
                parts = line.split("\t")
                if len(parts) <= max(idx_map.values()):
                    continue
                chrom = parts[idx_map["chr"]]
                norm_c = chrom[3:] if chrom.lower().startswith("chr") else chrom
                if norm_c not in region_lookup:
                    continue
                try:
                    pos = int(parts[idx_map["pos_grch38"]])
                except ValueError:
                    continue
                beg, end = region_lookup[norm_c]
                if not (beg <= pos <= end):
                    continue

                rsid = parts[idx_map["rsid"]].strip()
                if ds["schema"] == "finngen" and "," in rsid:
                    rsid = rsid.split(",")[0].strip()
                if not rsid or rsid == "NA":
                    continue

                ea = parts[idx_map["effect_allele"]].strip()
                oa = parts[idx_map["other_allele"]].strip()
                key = (norm_c, pos, ea, oa, rsid)
                if key in seen:
                    continue
                seen.add(key)

                row = [
                    rsid,
                    norm_c,
                    str(pos),
                    ea,
                    oa,
                    parts[idx_map["eaf"]].strip(),
                    parts[idx_map["beta"]].strip(),
                    parts[idx_map["se"]].strip(),
                    parts[idx_map["pval"]].strip(),
                ]
                gz.write("\t".join(row) + "\n")
                kept += 1

    tmp_path.replace(out_path)
    size_kb = out_path.stat().st_size / 1024
    print(f"  Wrote {kept} variants -> {out_path} ({size_kb:.1f} KB)")


def main() -> None:
    for ds in DATASETS:
        process_dataset(ds)


if __name__ == "__main__":
    main()
