#!/usr/bin/env python3
"""
step2_opengenome2.py -- STEP 2 소스별 정리: OpenGenome2 (IMG/VR 서열) + MetaVR uvig.tsv

입력  raw/opengenome2/imgvr.fasta.gz   OpenGenome2의 IMG/VR 서열 (받은 단위)
      raw/opengenome2/uvig.tsv         MetaVR metadata (MetaVR 전체, 서열이 있는 것만 씀)
출력  step2/opengenome2.ledger.tsv, .fasta.gz, .summary.json

A. 소스 사전 필터 (대장에 넣지 않고 summary의 prefilter에 건수만)
   complete 후보가 될 수 없는 것만 뺀다. complete 여부는 step4가 기존 학습 기준으로 판정한다.
   제외  topology = Provirus / is_concatemer = True
         completeness_method가 아래 '통과'에 해당하지 않음 (HMM lower-bound, AAI medium, GVClass,
         Host flanking genes, Provirus, \\N 등)
   통과  DTR·ITR (신뢰도 표기·quality 무관)
         AAI-based (high-confidence) 또는 신뢰도 표기 없는 AAI-based, completeness >= 99
         quality = Complete 인 HMM-based / NCBI import
B. 대장에서 제외 (removed_reason)
   vmag         topology = Virus MAG, 또는 ID가 GVMAG(Giant Virus MAG 카탈로그)로 시작
   taxon        세균 바이러스 계통이 아님 (archaea 전용 order·family, viriform, 다른 class 등)
                분류 미지정(class 없음)은 빼지 않고 taxonomy_status = unverified
   host         host가 Archaea 또는 Eukaryota (MetaVR host는 phage의 host)
   duplicate_id 같은 id가 fasta에 두 번 이상: 두 번째부터 accession = <id>#2, #3 …
   no_metadata  서열은 있으나 MetaVR uvig.tsv에 행이 없음 (IMG/VR v4에는 있었으나 MetaVR에서 빠진 UViG)
                summary에 메타게놈(33…)·분리주 게놈 번호대별, 30 kb 이상 건수를 따로 집계
host 컬럼   isolation_host = host_taxonomy 원문(GTDB 표기), host_method = host_taxonomy_method
            (iPHoP / vOTU / Isolate taxonomy / VirusHostDB), Bacteria·Archaea면 phage_host
분류        ictv_taxonomy의 계급 접두사(r__ k__ p__ c__ o__ f__ g__ s__)를 그대로 칸에 나눔
"""
import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DupIds, LEDGER_COLS, THREADS, lineage_reason, FastaWriter, read_fasta,  # noqa: E402
                    gc_percent, taxonomy_status, write_json, write_tsv, kept_taxonomy_status)

csv.field_size_limit(sys.maxsize)
SOURCE = "OpenGenome2"
NULLS = {"", "\\n", "na", "nan", "none"}

RANK_PREFIX = {"r": "realm", "k": "kingdom", "p": "phylum", "c": "class", "o": "order",
               "f": "family", "g": "genus", "s": "species"}


def norm(v):
    return (v or "").strip().casefold()


def lineage(s):
    out = {}
    if norm(s) in NULLS:
        return out
    for tok in s.split(";"):
        if "__" in tok:
            r, n = tok.strip().split("__", 1)
            if n and r in RANK_PREFIX:
                out[RANK_PREFIX[r]] = n
    return out


def host_domain(s):
    if norm(s) in NULLS:
        return "NA"
    m = re.match(r"d__([^;]+)", s.strip())
    return m.group(1) if m else "other"


def prefilter(r):
    """통과면 None, 아니면 사유."""
    topo, cm, q = norm(r["uvig_topology"]), norm(r["completeness_method"]), norm(r["quality"])
    if topo == "provirus":
        return "provirus"
    if norm(r["is_concatemer"]) in {"true", "t", "yes", "1"}:
        return "concatemer"
    if cm.startswith(("dtr", "itr")):
        return None
    if cm in {"aai-based (high-confidence)", "aai-based"}:
        try:
            return None if float(r["completeness"]) >= 99 else "completeness: AAI < 99"
        except ValueError:
            return "completeness: AAI value missing"
    if q == "complete" and cm.startswith(("hmm-based", "ncbi import")):
        return None
    return f"completeness: {r['completeness_method'] or 'NA'}"


def taxon_reason(lin, hdom):
    """세균 바이러스면 None, 아니면 사유. 분류 미지정은 빼지 않음 (taxonomy_status=unverified)."""
    why = lineage_reason(lin.get("class"), lin.get("order"), lin.get("family"))
    return None if why == "unclassified" else why


def fasta_id(header, known):
    fid = header.split(None, 1)[0]
    for v in (fid, fid.split("|", 1)[0]):
        for w in (v, v[len("IMGVR_UViG_"):] if v.startswith("IMGVR_UViG_") else "IMGVR_UViG_" + v):
            if w in known:
                return w
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True, help="raw/opengenome2")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    fa = a.raw / "imgvr.fasta.gz"

    # 1) 받은 서열의 header → uvig id 후보 (uvig.tsv 24M행 중 이것만 읽기 위해)
    import gzip
    with gzip.open(fa, "rt", encoding="utf-8") as fh:
        headers = [l[1:].split(None, 1)[0] for l in fh if l.startswith(">")]
    want = set()
    for h in headers:
        for v in (h, h.split("|", 1)[0]):
            want.update({v, v[len("IMGVR_UViG_"):] if v.startswith("IMGVR_UViG_") else "IMGVR_UViG_" + v})
    print(f"fasta records: {len(headers):,}", file=sys.stderr)

    # 2) uvig.tsv: 받은 서열에 해당하는 행만, 사전 필터
    pre, meta, stats = Counter(), {}, Counter()
    with open(a.raw / "uvig.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            uid = r["uvig"].strip()
            if uid not in want:
                continue
            why = prefilter(r)
            if why:
                pre[why] += 1
                meta[uid] = None          # 메타데이터는 있으나 사전 필터에서 빠짐
            else:
                meta[uid] = r

    # 3) 서열 스트리밍 → 대장 + kept 서열
    rows, reasons, hostdom, seen = [], Counter(), Counter(), DupIds()
    with FastaWriter(a.out / "opengenome2.fasta.gz", a.threads) as fw:
        for header, seq in read_fasta(fa):
            uid = fasta_id(header, meta)
            if uid is None:
                acc = header.split(None, 1)[0]
                if acc in seen:               # 같은 id가 fasta에 두 번: 두 번째부터 '<id>#k' 행
                    rows.append(seen.row(acc, SOURCE, seq)); reasons["duplicate_id"] += 1
                    continue
                seen.add(acc)
                core = acc[len("IMGVR_UViG_"):] if acc.startswith("IMGVR_UViG_") else acc
                if core.startswith("GVMAG"):
                    # Giant Virus MAG 카탈로그 ID: binning으로 모은 거대 바이러스(진핵생물 바이러스) genome
                    reason, kind = "vmag", "GVMAG id (giant virus MAG)"
                else:
                    reason = "no_metadata"
                    kind = "metagenome (33…)" if core.startswith("33") else "isolate genome number range"
                rows.append({"accession": acc, "source": SOURCE, "status": "removed",
                             "removed_reason": reason, "length": len(seq), "gc": gc_percent(seq.upper())})
                reasons[reason] += 1
                stats[f"not in MetaVR: {kind}"] += 1
                if len(seq) >= 30000:
                    stats[f"not in MetaVR: {kind}, >=30kb"] += 1
                continue
            if uid in seen:               # 같은 id가 fasta에 두 번: 두 번째부터 '<id>#k' 행
                rows.append(seen.row(uid, SOURCE, seq)); reasons["duplicate_id"] += 1
                continue
            seen.add(uid)
            r = meta[uid]
            if r is None:
                continue                  # 사전 필터 (건수는 pre에)
            seq = seq.upper()
            lin = lineage(r["ictv_taxonomy"])
            hdom = host_domain(r["host_taxonomy"])
            if norm(r["uvig_topology"]) == "virus mag":
                reason = "vmag"
            elif taxon_reason(lin, hdom):
                reason = "taxon"; stats[f"taxon: {taxon_reason(lin, hdom)}"] += 1
            elif hdom in ("Archaea", "Eukaryota"):
                reason = "host"
            else:
                reason = ""
            ht = "" if norm(r["host_taxonomy"]) in NULLS else r["host_taxonomy"]
            hm = "" if norm(r["host_taxonomy_method"]) in NULLS else r["host_taxonomy_method"]
            extra = {k: r.get(k, "") for k in ("taxon_oid", "votu", "discovery", "genomad_score", "viral_confidence",
                                                "checkv_contamination", "uvig_topology", "is_concatemer",
                                                "ictv_taxonomy_method", "genetic_code", "length")}
            rows.append({
                "accession": uid, "source": SOURCE, "sub_source": r.get("source", ""),
                "status": "removed" if reason else "kept", "removed_reason": reason,
                "length": len(seq), "gc": gc_percent(seq),
                "taxonomy": "" if norm(r["ictv_taxonomy"]) in NULLS else r["ictv_taxonomy"],
                **{k: lin.get(k, "") for k in ("realm", "kingdom", "phylum", "class", "order", "family", "genus", "species")},
                "genome_type": "" if norm(r["genome_type"]) in NULLS else r["genome_type"],
                "taxonomy_status": taxonomy_status(lin.get("class")),
                "source_completeness": r["completeness"], "source_completeness_method": r["completeness_method"],
                "source_quality": r["quality"],
                "isolation_host": ht, "host_domain": hdom, "host_method": hm,
                "phage_host": ht if hdom in ("Bacteria", "Archaea") else "",
                "source_db": "MetaVR", "source_extra": json.dumps(extra, ensure_ascii=False),
            })
            reasons[reason or "kept"] += 1; hostdom[hdom] += 1
            if hm:
                stats[f"host_method: {hm}"] += 1
            if not reason:
                fw.write(uid, seq)

    write_tsv(a.out / "opengenome2.ledger.tsv", rows, LEDGER_COLS)
    summary = {"source": SOURCE, "fasta_records": len(headers),
               "prefilter_removed (not in ledger)": dict(pre), "prefilter_total": sum(pre.values()),
               "ledger_records": len(rows), "status": dict(reasons), "kept_taxonomy_status": kept_taxonomy_status(rows), "host_domain": dict(hostdom),
               "checks": dict(stats)}
    assert summary["prefilter_total"] + len(rows) == len(headers), \
        "받은 서열 수 = 사전 필터 + 대장"
    write_json(a.out / "opengenome2.summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
