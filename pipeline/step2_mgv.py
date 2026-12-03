#!/usr/bin/env python3
"""
step2_mgv.py -- STEP 2 소스별 정리: MGV v1.0 (사람 장 메타게놈 바이러스 189,680)

입력  raw/mgv/mgv_contigs.fna.gz, mgv_contig_info.tsv, mgv_host_assignments.tsv
출력  step2/mgv.ledger.tsv, .fasta.gz, .summary.json

A. 소스 사전 필터 (대장에 넣지 않고 summary의 prefilter에 건수만)
   제외  prophage = Yes   (host DNA에 끼어 있던 영역을 잘라낸 서열, README)
         checkv_quality가 Complete가 아니고, High-quality이면서 completeness > 99도 아님
   통과  checkv_quality = Complete (닫힌 genome, README) / High-quality & completeness > 99
         MGV는 completeness_method가 없어 방법별로 나눌 수 없다. 판정은 4단계 통합 CheckV.
B. 대장에서 제외 (removed_reason)
   taxon   세균 바이러스 계통이 아님. ictv_order는 옛 ICTV 이름 그대로:
             Caudovirales -> Caudoviricetes, Microviridae -> Microviricetes,
             Inoviridae·Tubulavirales -> Faserviricetes
           분류 미지정은 빼지 않고 taxonomy_status = unverified (baltimore가 비었거나 DNA·dsDNA·ssDNA일 때)
           -> 4단계 geNomad가 판정
   host    host_domain = Archaea / Eukaryota
host 컬럼   isolation_host = host 계통 원문(UHGG/GTDB 표기), host_method = MGV 방법(README),
            Bacteria·Archaea면 phage_host
            sample_host = Homo sapiens, isolation_source = human gut (MGV 전체가 사람 장 시료)
"""
import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DupIds, LEDGER_COLS, THREADS, FastaWriter, read_fasta, gc_percent,  # noqa: E402
                    non_phage_family, taxonomy_status, write_json, write_tsv, kept_taxonomy_status)

SOURCE = "MGV"
NULLS = {"", "na", "nan", "none", "null", "unassigned", "unclassified", "\\n"}
ORDER_TO_CLASS = {"caudovirales": "Caudoviricetes", "microviridae": "Microviricetes",
                  "inoviridae": "Faserviricetes", "tubulavirales": "Faserviricetes"}
FAMILY_TO_CLASS = {"microviridae": "Microviricetes", "inoviridae": "Faserviricetes",
                   "plectroviridae": "Faserviricetes", "paulinoviridae": "Faserviricetes"}
HOST_RANKS = [("d", "host_domain"), ("p", "host_phylum"), ("c", "host_class"), ("o", "host_order"),
              ("f", "host_family"), ("g", "host_genus"), ("s", "host_species")]
HOST_METHOD = "CRISPR spacer + 1kb near-identical BLAST to UHGG (MGV)"


def norm(v):
    return (v or "").strip().casefold()


def val(v):
    return "" if norm(v) in NULLS else v.strip()


def prefilter(r):
    if norm(r["prophage"]) in {"yes", "true", "1"}:
        return "prophage (host-flanked region excised)"
    q = norm(r["checkv_quality"])
    if q == "complete":
        return None
    try:
        comp = float(r["completeness"])
    except ValueError:
        comp = None
    if q == "high-quality" and comp is not None and comp > 99:
        return None
    return f"completeness: {r['checkv_quality'] or 'NA'}" + (" (<=99)" if q == "high-quality" else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True, help="raw/mgv")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    host = {}
    with open(a.raw / "mgv_host_assignments.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            host[r["contig_id"].strip()] = r

    pre, meta, stats_meta = Counter(), {}, Counter()
    with open(a.raw / "mgv_contig_info.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            why = prefilter(r)
            cid = r["contig_id"].strip()
            if cid in meta:
                stats_meta["duplicate id in metadata"] += 1
            meta[cid] = why if why else r

    rows, reasons, hostdom, stats = [], Counter(), Counter(), stats_meta
    seen_ids = DupIds()
    n_fa = 0
    with FastaWriter(a.out / "mgv.fasta.gz", a.threads) as fw:
        for header, seq in read_fasta(a.raw / "mgv_contigs.fna.gz"):
            n_fa += 1
            cid = header.split(None, 1)[0]
            if cid not in meta:
                if cid in seen_ids:
                    rows.append(seen_ids.row(cid, SOURCE, seq)); reasons["duplicate_id"] += 1
                    continue
                seen_ids.add(cid)
                rows.append({"accession": cid, "source": SOURCE, "status": "removed",
                             "removed_reason": "no_metadata", "length": len(seq)})
                reasons["no_metadata"] += 1
                continue
            if cid in seen_ids:                # 같은 id가 fasta에 두 번: 두 번째부터 '<id>#k' 행
                rows.append(seen_ids.row(cid, SOURCE, seq)); reasons["duplicate_id"] += 1
                continue
            r = meta[cid]
            seen_ids.add(cid)
            if isinstance(r, str):                # 사전 필터 사유
                pre[r] += 1
                continue
            seq = seq.upper()
            h = host.get(cid, {})
            hdom = val(h.get("host_domain", "")) or "NA"
            hlin = ";".join(f"{p}__{val(h.get(k, ''))}" for p, k in HOST_RANKS) if h else ""
            order, fam, genus, balt = val(r["ictv_order"]), val(r["ictv_family"]), val(r["ictv_genus"]), val(r["baltimore"])
            cls = ORDER_TO_CLASS.get(norm(order)) or FAMILY_TO_CLASS.get(norm(fam), "")

            if non_phage_family(fam):
                reason = "taxon"; stats["taxon: non-phage family"] += 1
            elif norm(order) in ORDER_TO_CLASS or norm(fam) in FAMILY_TO_CLASS:
                reason = ""
            elif not order and norm(balt) in {"", "dna", "dsdna", "ssdna"}:
                reason = ""; stats["unassigned kept as unverified"] += 1
            else:
                reason = "taxon"; stats[f"taxon: order={order or 'NA'} baltimore={balt or 'NA'} host={hdom}"] += 1
            if not reason and hdom in ("Archaea", "Eukaryota"):
                reason = "host"

            extra = {k: r.get(k, "") for k in ("votu_id", "temperate_score", "virulent_score",
                                                "stop_codon_readthrough", "gc", "length", "prophage")}
            extra["host_species_uhgg"] = h.get("host_species", "")
            tax = ";".join(x for x in (f"o__{order}" if order else "", f"f__{fam}" if fam else "",
                                       f"g__{genus}" if genus else "") if x)
            rows.append({
                "accession": cid, "source": SOURCE, "sub_source": "MGV v1.0",
                "status": "removed" if reason else "kept", "removed_reason": reason,
                "length": len(seq), "gc": gc_percent(seq),
                "taxonomy": tax, "class": cls, "order": order, "family": fam, "genus": genus,
                "genome_type": balt, "taxonomy_status": taxonomy_status(cls),
                "source_completeness": r["completeness"], "source_quality": r["checkv_quality"],
                "isolation_source": "human gut",
                "isolation_host": hlin, "host_domain": hdom, "host_method": HOST_METHOD if h else "",
                "phage_host": hlin if hdom in ("Bacteria", "Archaea") else "",
                "sample_host": "Homo sapiens",
                "source_db": "MGV v1.0 (2021-07-08)", "source_extra": json.dumps(extra, ensure_ascii=False),
            })
            reasons[reason or "kept"] += 1; hostdom[hdom] += 1
            if not reason:
                fw.write(cid, seq)

    stats["metadata id without sequence"] = len(set(meta) - set(seen_ids))
    write_tsv(a.out / "mgv.ledger.tsv", rows, LEDGER_COLS)
    summary = {"source": SOURCE, "fasta_records": n_fa,
               "prefilter_removed (not in ledger)": dict(pre), "prefilter_total": sum(pre.values()),
               "ledger_records": len(rows), "status": dict(reasons), "kept_taxonomy_status": kept_taxonomy_status(rows), "host_domain": dict(hostdom),
               "checks": dict(stats)}
    assert summary["prefilter_total"] + len(rows) == n_fa, \
        "받은 서열 수 = 사전 필터 + 대장"
    write_json(a.out / "mgv.summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
