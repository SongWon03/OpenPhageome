#!/usr/bin/env python3
"""
step2_ncbi.py -- STEP 2 소스별 정리: NCBI Virus

입력  raw/ncbi_virus/{main,add_rna}/  *_sequences.csv, merged_acc.txt, *.zip(datasets)
      raw/ncbi_taxonomy/              nodes.dmp, names.dmp, merged.dmp (서열과 같은 날짜판)
출력  step2/ncbi.ledger.tsv           받은 accession 전부, 1행씩 (common.LEDGER_COLS)
      step2/ncbi.fasta.gz             kept 서열만, header=accession, 대문자, 한 줄
      step2/ncbi.summary.json         건수·검사

제외 (removed_reason)
  taxon           family가 archaea 전용 / Adenoviridae / *viriformidae (common.non_phage_family)
  host            isolation host가 Archaea
  not_downloaded  accession 목록에는 있으나 zip에 서열이 없음
host 컬럼
  isolation_host  레코드에 적힌 host 그대로
  phage_host      isolation host가 세균·고세균일 때
  sample_host     isolation host가 진핵생물일 때 (예: Homo sapiens)
분류  virus taxId -> taxdump rank. 찾는 순서:
      1) 자기 taxId  2) jsonl lineage의 부모 taxId
      3) 지워진 종 taxId면 raw/ncbi_refresh의 현재 lineage (taxId, 없으면 학명)
      4) CSV family 이름 / 종명 첫 단어(genus).  못 찾으면 비워 둠. species는 CSV 값.
"""
import argparse
import csv
import io
import json
import sys
import zipfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (LEDGER_COLS, THREADS, DOMAIN_TAXID, TaxDump, FastaWriter, read_fasta,  # noqa: E402
                    first, gc_percent, non_phage_family, taxonomy_status, write_json, write_tsv, kept_taxonomy_status)

SOURCE = "NCBI"
BATCHES = {"main": "ncbi_virus_phage_complete.zip", "add_rna": "add.zip"}
FNA = "ncbi_dataset/data/genomic.fna"
REPORT = "ncbi_dataset/data/data_report.jsonl"
KNOWN_JSONL = {"accession", "completeness", "geneCount", "isAnnotated", "length", "nucleotide",
               "releaseDate", "sourceDatabase", "submitter", "updateDate", "virus", "proteinCount",
               "location", "bioprojects", "host", "isolate", "sraAccessions", "biosample",
               "isLabHost", "labHost"}


def host_domain(host):
    if not host:
        return "NA"
    ids = {x.get("taxId") for x in host.get("lineage", [])} | {host.get("taxId")}
    for tid, dom in DOMAIN_TAXID.items():
        if tid in ids:
            return dom
    return "other"          # 예: 'wastewater metagenome' 같은 시료 종류


def read_csv_meta(d):
    meta = {}
    for f in sorted(d.glob("*_sequences.csv")):
        taxon = f.name.rsplit("_", 2)[0]
        with f.open(newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                r = {k: (v or "").strip() for k, v in r.items()}
                r["_query"] = taxon
                meta[r["Accession"]] = r
    return meta


def curate_record(acc, title, seq, r, c, td, stats, refresh=None):
    """레코드 하나 -> 대장 1행. 제외 판정 포함."""
    host = r.get("host") or {}
    hdom = host_domain(host) if host else "NA"
    virus = r.get("virus") or {}
    vt = virus.get("taxId")
    # taxdump에서 찾을 taxId: 자기 자신 -> 없으면 jsonl lineage를 아래(부모)부터 거슬러 올라감.
    # 종 단위 taxId는 수시로 생기고 지워져서 taxdump 판과 어긋나지만, 부모(genus/family)는 남아 있다.
    anchor, up = None, 0
    if td:
        cands = [vt] + [x.get("taxId") for x in reversed(virus.get("lineage") or []) if x.get("taxId") != vt]
        for up, t in enumerate(cands):
            if t is not None and td.resolve(t) is not None:
                anchor = t
                break
    if td and anchor is None and refresh and acc in refresh:
        # 지워진 종 taxId: step1_ncbi_refresh로 다시 받은 현재 lineage를 아래부터 거슬러 찾기 (taxId, 없으면 학명)
        for x in reversed((refresh[acc].get("virus") or {}).get("lineage") or []):
            t = x.get("taxId")
            t = t if t is not None and td.resolve(t) is not None else td.find_name(x.get("name"))
            if t is not None:
                anchor, up = t, -2
                break
    if td and anchor is None:
        # 그래도 없을 때: CSV의 family 이름, 종명 첫 단어(genus)로 찾기
        if not virus.get("lineage"):
            stats["jsonl virus lineage empty"] += 1
        sp = first(c.get("Species"), virus.get("organismName")).split()
        for nm in (c.get("Family"), sp[0] if sp and sp[0].endswith("virus") else ""):
            t = td.find_name(nm) if nm else None
            if t is not None:
                anchor, up = t, -1
                break
    if anchor is not None:
        rk, tax = td.ranks(anchor), td.lineage_str(anchor)
        if up == 0:
            stats["taxonomy: own taxId in taxdump"] += 1
            if td.resolve(vt) != vt:
                stats["taxonomy: own taxId merged (remapped)"] += 1
        else:
            how = {-2: "via refreshed lineage", -1: "via name in CSV"}.get(up, "via ancestor taxId")
            stats[f"taxonomy: {how} ({td.rank.get(td.resolve(anchor), '?')})"] += 1
            tax += ";" + first(virus.get("organismName"), c.get("Species"))
            rk.pop("species", None)
    else:
        # 어디서도 못 찾으면 비워 둔다 (추정으로 채우지 않음)
        rk, tax = {}, ""
        stats["taxonomy: not found (left empty)"] += 1

    family = first(c.get("Family"), rk.get("family"))
    reason = "taxon" if non_phage_family(c.get("Family")) else ("host" if hdom == "Archaea" else "")

    iso, loc, sub = r.get("isolate") or {}, r.get("location") or {}, r.get("submitter") or {}
    host_name = first(host.get("organismName"), c.get("Host"))
    if c.get("Host") and host.get("organismName") and c["Host"] != host["organismName"]:
        stats["host differs (csv vs jsonl)"] += 1
    if r and r.get("length") not in (None, len(seq)):
        stats["length mismatch (fna vs report)"] += 1

    extra = {"query_taxon": c.get("_query", ""), "is_lab_host": r.get("isLabHost", ""),
             "bioprojects": r.get("bioprojects", ""), "biosample": r.get("biosample", ""),
             "sra": r.get("sraAccessions", ""), "update_date": (r.get("updateDate") or "")[:10],
             "gene_count": r.get("geneCount", ""), "protein_count": r.get("proteinCount", ""),
             "submitter_affiliation": sub.get("affiliation", ""), "submitter_country": sub.get("country", ""),
             "geo_region": loc.get("geographicRegion", ""), "genotype": c.get("Genotype", ""),
             "host_csv": c.get("Host", "")}
    for k in set(r) - KNOWN_JSONL:          # 예상 밖 필드도 버리지 않음
        extra[f"jsonl_{k}"] = r[k]
        stats[f"extra jsonl field: {k}"] += 1

    return reason, {
        "accession": acc, "source": SOURCE,
        "status": "removed" if reason else "kept", "removed_reason": reason,
        "length": len(seq), "gc": gc_percent(seq),
        "organism_name": first(c.get("Organism_Name"), virus.get("organismName")),
        "description": title,
        "taxonomy": tax, "taxid": vt if vt is not None else "",
        **{k: rk.get(k, "") for k in ("realm", "kingdom", "phylum", "class", "order", "subfamily", "genus")},
        "family": family, "species": first(c.get("Species"), rk.get("species")),
        "genome_type": c.get("Molecule_type", ""), "taxonomy_status": taxonomy_status(rk.get("class")),
        "source_completeness": first(c.get("Nuc_Completeness"), (r.get("completeness") or "").lower()),
        "isolate": first(iso.get("name"), c.get("Isolate")),
        "isolation_source": first(iso.get("source"), c.get("Tissue_Specimen_Source")),
        "geo_location": first(loc.get("geographicLocation"), c.get("Geo_Location")),
        "collection_date": first(iso.get("collectionDate"), c.get("Collection_Date")),
        "isolation_host": host_name, "host_taxid": host.get("taxId", ""), "host_domain": hdom,
        "host_method": "GenBank host field" if host_name else "",
        "phage_host": host_name if hdom in ("Bacteria", "Archaea") else "",
        "sample_host": host_name if hdom == "Eukaryota" else "",
        "lab_host": r.get("labHost", ""),
        "source_db": r.get("sourceDatabase", ""),
        "release_date": first(c.get("Release_Date"), (r.get("releaseDate") or "")[:10]),
        "submitters": first(c.get("Submitters"), ", ".join(sub.get("names", []))),
        "source_extra": json.dumps(extra, ensure_ascii=False),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True, help="raw/ncbi_virus")
    ap.add_argument("--taxdump", type=Path, help="raw/ncbi_taxonomy")
    ap.add_argument("--out", type=Path, required=True, help="step2/")
    ap.add_argument("--refresh", type=Path, help="raw/ncbi_refresh (step1_ncbi_refresh.py 결과)")
    ap.add_argument("--legacy-removed", type=Path, help="이전 removed.tsv (대조용, 선택)")
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    td = TaxDump(a.taxdump) if a.taxdump else None
    refresh = {}
    if a.refresh and (a.refresh / "refresh.jsonl").exists():
        for line in open(a.refresh / "refresh.jsonl", encoding="utf-8"):
            if line.strip():
                rec = json.loads(line); refresh[rec["accession"]] = rec

    rows, stats, reasons, hostdom = [], Counter(), Counter(), Counter()
    with FastaWriter(a.out / "ncbi.fasta.gz", a.threads) as fw:
        for batch, zname in BATCHES.items():
            d = a.raw / batch
            acc_list = [l.strip() for l in (d / "merged_acc.txt").read_text().splitlines() if l.strip()]
            cmeta = read_csv_meta(d)
            if set(acc_list) != set(cmeta):
                stats[f"{batch}: accession list vs CSV mismatch"] += len(set(acc_list) ^ set(cmeta))
            got = set()
            with zipfile.ZipFile(d / zname) as z:
                report = {}
                with z.open(REPORT) as fh:
                    for line in io.TextIOWrapper(fh, encoding="utf-8"):
                        rec = json.loads(line); report[rec["accession"]] = rec
                with z.open(FNA) as fh:
                    for header, seq in read_fasta(fh):
                        acc, _, title = header.partition(" ")
                        seq = seq.upper()
                        reason, row = curate_record(acc, title, seq, report.get(acc, {}), cmeta.get(acc, {}), td, stats, refresh)
                        row["sub_source"] = batch
                        if acc in got:
                            stats["duplicate accession in zip"] += 1
                        got.add(acc)
                        rows.append(row); reasons[reason or "kept"] += 1; hostdom[row["host_domain"]] += 1
                        if not reason:
                            fw.write(acc, seq)
            for acc in acc_list:
                if acc not in got:
                    rows.append({"accession": acc, "source": SOURCE, "sub_source": batch,
                                 "status": "removed", "removed_reason": "not_downloaded"})
                    reasons["not_downloaded"] += 1
            stats[f"{batch} accessions"] = len(acc_list)

    write_tsv(a.out / "ncbi.ledger.tsv", rows, LEDGER_COLS)
    summary = {"source": SOURCE, "records": len(rows), "status": dict(reasons), "kept_taxonomy_status": kept_taxonomy_status(rows),
               "host_domain": dict(hostdom), "checks": dict(stats)}
    if a.legacy_removed and a.legacy_removed.exists():
        with a.legacy_removed.open(newline="", encoding="utf-8") as fh:
            old = {r["Accession"].strip() for r in csv.DictReader(fh, delimiter="\t")}
        new = {r["accession"] for r in rows if r["removed_reason"] in ("taxon", "host")}
        summary["vs_legacy"] = {"legacy_removed": len(old), "new_removed": len(new),
                                "only_legacy": sorted(old - new)[:20], "only_new": sorted(new - old)[:20]}
    write_json(a.out / "ncbi.summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
