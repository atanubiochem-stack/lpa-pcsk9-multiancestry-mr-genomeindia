#!/usr/bin/env python3
"""
Annotate GenomeIndia (9768GI_SummaryStats) exonic & splice-region variants in
PCSK9 (ENST00000302118) and LPA (ENST00000316300) using Ensembl REST VEP + LOFTEE,
producing data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz for Arm 2.
"""

from __future__ import annotations

import gzip
import json
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List, Tuple


GENES = [
    {
        "gene": "PCSK9",
        "chr": "1",
        "tx_id": "ENST00000302118",
        "struct_json": Path("data/genomeindia/raw/pcsk9_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr1.tsv"),
    },
    {
        "gene": "LPA",
        "chr": "6",
        "tx_id": "ENST00000316300",
        "struct_json": Path("data/genomeindia/raw/lpa_mane_struct.json"),
        "gi_tsv": Path("9768GI_SummaryStats/GI_9768_CBR-NIBMG_JointCall_AF_chr6.tsv"),
    },
]

OUT_PATH = Path("data/genomeindia/genomeindia_lpa_pcsk9_vep_loftee.tsv.gz")
SPLICE_PAD = 25


def load_exon_intervals(struct_json: Path, pad: int = SPLICE_PAD) -> List[Tuple[int, int]]:
    data = json.loads(struct_json.read_text(encoding="utf-8"))
    exons = data.get("Exon", [])
    intervals = sorted((int(e["start"]) - pad, int(e["end"]) + pad) for e in exons)
    # Merge overlapping intervals
    merged: List[Tuple[int, int]] = []
    for s, e in intervals:
        if merged and s <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
        else:
            merged.append((s, e))
    return merged


def overlaps_any(pos: int, ref_len: int, intervals: List[Tuple[int, int]]) -> bool:
    v_start = pos
    v_end = pos + max(1, ref_len) - 1
    for s, e in intervals:
        if v_end >= s and v_start <= e:
            return True
    return False


def query_vep_batch(vcf_lines: List[str]) -> List[dict]:
    url = "https://rest.ensembl.org/vep/human/region?LoF=loftee"
    body = json.dumps({"variants": vcf_lines}).encode("utf-8")
    for attempt in range(6):
        req = urllib.request.Request(
            url,
            data=body,
            headers={"Content-Type": "application/json", "Accept": "application/json"},
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=90) as resp:
                return json.load(resp)
        except urllib.error.HTTPError as e:
            if e.code == 429:
                wait = float(e.headers.get("Retry-After", 2.0))
                time.sleep(wait)
            elif e.code in {500, 502, 503, 504}:
                time.sleep(2.0 * (attempt + 1))
            else:
                raise
        except Exception:
            if attempt == 5:
                raise
            time.sleep(2.0 * (attempt + 1))
    return []


def main() -> None:
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    all_rows: List[Tuple[str, str, int, str, str, float, str, str]] = []

    for gcfg in GENES:
        gene = gcfg["gene"]
        chrom = gcfg["chr"]
        tx_id = gcfg["tx_id"]
        intervals = load_exon_intervals(gcfg["struct_json"])
        min_pos, max_pos = intervals[0][0], intervals[-1][1]

        candidates: List[Tuple[int, str, str, float]] = []
        with open(gcfg["gi_tsv"], "r", encoding="utf-8", errors="replace") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                try:
                    pos = int(parts[1])
                except ValueError:
                    continue
                if pos < min_pos:
                    continue
                if pos > max_pos:
                    break
                ref = parts[3].strip().upper()
                alt = parts[4].strip().upper()
                if not ref or not alt or "*" in alt or "," in alt:
                    continue
                if not overlaps_any(pos, len(ref), intervals):
                    continue
                try:
                    af = float(parts[5])
                except ValueError:
                    continue
                candidates.append((pos, ref, alt, af))

        print(f"[{gene}] Found {len(candidates)} GenomeIndia variants in {tx_id} exons (+/-{SPLICE_PAD} bp)", flush=True)

        batch_size = 50
        for i in range(0, len(candidates), batch_size):
            batch = candidates[i : i + batch_size]
            vcf_lines = [f"{chrom} {pos} {gene}_{pos}_{ref}_{alt} {ref} {alt} . . ." for pos, ref, alt, _ in batch]
            vep_res = query_vep_batch(vcf_lines)
            time.sleep(0.2)  # Stay well below Ensembl 15 req/sec limit

            # Map results back by id
            af_lookup = {f"{gene}_{pos}_{ref}_{alt}": (pos, ref, alt, af) for pos, ref, alt, af in batch}
            for item in vep_res:
                vid = item.get("id", "")
                if vid not in af_lookup:
                    continue
                pos, ref, alt, af = af_lookup[vid]
                tx_csqs = [
                    tc for tc in item.get("transcript_consequences", [])
                    if tc.get("transcript_id") == tx_id
                ]
                if not tx_csqs:
                    conseq = item.get("most_severe_consequence", "")
                    loftee_hc = "FALSE"
                else:
                    tc = tx_csqs[0]
                    conseq = ",".join(tc.get("consequence_terms", []))
                    lof_val = str(tc.get("lof") or "").upper()
                    loftee_hc = "TRUE" if lof_val == "HC" else "FALSE"
                all_rows.append((gene, chrom, pos, ref, alt, af, conseq, loftee_hc))

            print(f"[{gene}] Annotated {min(i + batch_size, len(candidates))}/{len(candidates)}", flush=True)

    with gzip.open(OUT_PATH, "wt", encoding="utf-8", newline="\n") as gz:
        gz.write("gene\tchr\tpos_grch38\tref\talt\taf_gi\tconsequence\tloftee_hc\n")
        for gene, chrom, pos, ref, alt, af, conseq, hc in all_rows:
            gz.write(f"{gene}\t{chrom}\t{pos}\t{ref}\t{alt}\t{af:.8g}\t{conseq}\t{hc}\n")

    hc_count = sum(1 for r in all_rows if r[7] == "TRUE")
    print(f"[DONE] Wrote {len(all_rows)} annotated variants ({hc_count} LOFTEE HC pLoF) -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
