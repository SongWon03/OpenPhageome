#!/usr/bin/env python3
"""
step2_gpd.py -- STEP 2 소스별 정리: GPD (Gut Phage Database, 사람 장 142,809)

입력  raw/gpd/GPD_sequences.fa.gz, GPD_metadata.tsv
출력  step2/gpd.ledger.tsv, .fasta.gz, .summary.json

A. 소스 사전 필터 (대장에 넣지 않고 summary의 prefilter에 건수만)
   제외  checkV_prophage = Yes, 또는 checkV_termini = complete-prophage (host가 붙은 provirus)
         termini에 DTR·ITR이 없고 checkV_completion <= 99
   통과  termini에 DTR·ITR (예: 55-bp-DTR), 또는 checkV_completion > 99
         completeness 방법 칸이 없어 판정은 4단계 통합 CheckV.
B. 대장에서 제외 (removed_reason)
   taxon   세균 바이러스가 아닌 family (common.non_phage_family)
   host    host가 Archaea (Host_range_taxon의 phylum이 archaea phylum)
분류  Predicted_phage_taxon:
        Podoviridae·Siphoviridae·Myoviridae(2022년 폐지)·Herelleviridae -> Caudoviricetes
        Microviridae·Gokushovirinae -> Microviricetes, Tectiviridae -> Tectiliviricetes
      폐지된 family 이름은 family 칸에 넣지 않고 taxonomy 원문에만 둔다.
      NA는 빼지 않고 taxonomy_status = unverified (4단계 geNomad가 판정)
host  isolation_host·phage_host = Host_range_taxon 원문 (phylum/class/order/family, GTDB 표기)
      host_method: Source=Isolate면 그 세균 분리주 게놈 안에서 발견, Metagenome이면 CRISPR·prophage 대응 예측
      sample_host = Homo sapiens, isolation_source = human gut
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

SOURCE = "GPD"
CAUDO_OLD = {"podoviridae", "siphoviridae", "myoviridae"}          # 2022 ICTV에서 폐지
TAXON_MAP = {  # Predicted_phage_taxon -> (class, family, subfamily)
    "podoviridae": ("Caudoviricetes", "", ""), "siphoviridae": ("Caudoviricetes", "", ""),
    "myoviridae": ("Caudoviricetes", "", ""), "herelleviridae": ("Caudoviricetes", "Herelleviridae", ""),
    "microviridae": ("Microviricetes", "Microviridae", ""),
    "gokushovirinae": ("Microviricetes", "", "Gokushovirinae"),
    "tectiviridae": ("Tectiliviricetes", "Tectiviridae", ""),
}
ARCHAEA_PHYLA = {"euryarchaeota", "methanobacteriota", "halobacteriota", "thermoplasmatota", "crenarchaeota",
                 "thermoproteota", "nanoarchaeota", "asgardarchaeota", "thaumarchaeota", "micrarchaeota",
                 "aenigmatarchaeota", "iainarchaeota", "hadarchaeota", "altiarchaeota", "undinarchaeota"}
HOST_METHOD = {"isolate": "found in bacterial isolate genome (GPD)",
               "metagenome": "CRISPR spacer and/or prophage assignment (GPD)"}


def norm(v):
    return (v or "").strip().casefold()


def val(v):
    return "" if norm(v) in {"", "na", "nan", "none", "null"} else v.strip()


def prefilter(r):
    t = norm(r["checkV_termini"])
    if norm(r["checkV_prophage"]) == "yes" or t == "complete-prophage":
        return "prophage"
    if "dtr" in t or "itr" in t:
        return None
    try:
        return None if float(r["checkV_completion"]) > 99 else "completeness: no termini, <=99"
    except ValueError:
        return "completeness: value missing"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True, help="raw/gpd")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    pre, meta, stats_meta = Counter(), {}, Counter()
    with open(a.raw / "GPD_metadata.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            why = prefilter(r)
            gid = r["GPD_id"].strip()
            if gid in meta:
                stats_meta["duplicate id in metadata"] += 1
            meta[gid] = why if why else r

    rows, reasons, hostdom, stats, n_fa = [], Counter(), Counter(), stats_meta, 0
    seen_ids = DupIds()
    with FastaWriter(a.out / "gpd.fasta.gz", a.threads) as fw:
        for header, seq in read_fasta(a.raw / "GPD_sequences.fa.gz"):
            n_fa += 1
            parts = header.strip().split(None, 1)          # 공백·탭 모두 구분자 (GPD header는 탭)
            gid, desc = parts[0], (parts[1] if len(parts) > 1 else "")
            if gid not in meta:
                if gid in seen_ids:
                    rows.append(seen_ids.row(gid, SOURCE, seq)); reasons["duplicate_id"] += 1
                    continue
                seen_ids.add(gid)
                rows.append({"accession": gid, "source": SOURCE, "status": "removed",
                             "removed_reason": "no_metadata", "length": len(seq)})
                reasons["no_metadata"] += 1
                continue
            if gid in seen_ids:                # 같은 id가 fasta에 두 번: 두 번째부터 '<id>#k' 행
                rows.append(seen_ids.row(gid, SOURCE, seq)); reasons["duplicate_id"] += 1
                continue
            r = meta[gid]
            if isinstance(r, str):                # 사전 필터 사유
                pre[r] += 1
                seen_ids.add(gid)
                continue
            seen_ids.add(gid)
            seq = seq.upper()
            taxon = val(r["Predicted_phage_taxon"])
            cls, fam, subfam = TAXON_MAP.get(norm(taxon), ("", "", ""))
            if taxon and norm(taxon) not in TAXON_MAP:
                stats[f"unmapped taxon: {taxon}"] += 1
            host = val(r["Host_range_taxon"])
            phylum = host.split("/")[0] if host else ""
            hdom = ("Archaea" if norm(phylum) in ARCHAEA_PHYLA else "Bacteria") if host else "NA"

            if non_phage_family(taxon):
                reason = "taxon"
            elif hdom == "Archaea":
                reason = "host"
            else:
                reason = ""
            src = norm(r["Source"])
            extra = {k: r.get(k, "") for k in ("GPD_VC", "Host_range_isolates", "checkV_MIUViG", "checkV_viral_region",
                                                "checkV_host_region", "Metagenomic_runs_detected",
                                                "Continents_detected", "Countries_detected", "Novel", "Size")}
            if taxon.casefold() in CAUDO_OLD:
                extra["family_old_ictv"] = taxon
            rows.append({
                "accession": gid, "source": SOURCE, "sub_source": r["Source"],
                "status": "removed" if reason else "kept", "removed_reason": reason,
                "length": len(seq), "gc": gc_percent(seq), "description": desc,
                "taxonomy": f"GPD:{taxon}" if taxon else "",
                "class": cls, "family": fam, "subfamily": subfam,
                "taxonomy_status": taxonomy_status(cls),
                "source_completeness": r["checkV_completion"], "source_completeness_method": r["checkV_termini"],
                "source_quality": r["checkV_MIUViG"],
                "isolation_source": "human gut",
                "isolation_host": host, "host_domain": hdom,
                "host_method": HOST_METHOD.get(src, "") if host else "",
                "phage_host": host if hdom in ("Bacteria", "Archaea") else "",
                "sample_host": "Homo sapiens",
                "source_db": "GPD (Camarillo-Guerrero 2021)", "source_extra": json.dumps(extra, ensure_ascii=False),
            })
            reasons[reason or "kept"] += 1; hostdom[hdom] += 1
            if not reason:
                fw.write(gid, seq)

    stats["metadata id without sequence"] = len(set(meta) - set(seen_ids))
    write_tsv(a.out / "gpd.ledger.tsv", rows, LEDGER_COLS)
    summary = {"source": SOURCE, "fasta_records": n_fa,
               "prefilter_removed (not in ledger)": dict(pre), "prefilter_total": sum(pre.values()),
               "ledger_records": len(rows), "status": dict(reasons), "kept_taxonomy_status": kept_taxonomy_status(rows), "host_domain": dict(hostdom),
               "checks": dict(stats)}
    assert summary["prefilter_total"] + len(rows) == n_fa, \
        "받은 서열 수 = 사전 필터 + 대장"
    write_json(a.out / "gpd.summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
