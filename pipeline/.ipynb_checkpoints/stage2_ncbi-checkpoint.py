#!/usr/bin/env python3
"""
stage2_ncbi.py -- 소스별 정리: NCBI Virus

입력  raw/ncbi_virus/{main,add_rna}/  (*_sequences.csv, merged_acc.txt, *.zip)
출력  stage2/ncbi.ledger.tsv   accession 대장 초판 (받은 accession 전부, 1행씩)
      stage2/ncbi.fasta.gz     kept 서열만, header = accession, 대문자, 한 줄
      stage2/ncbi.summary.json 건수 (sources 표에 들어감)

규칙 (removed_reason)
  taxon          family가 archaea 전용(ICTV MSL41), Adenoviridae, *viriformidae
  host           host lineage에 Archaea (taxId 2157)
  not_downloaded accession 목록에는 있으나 zip에 서열이 없음
  유지           host Eukaryota, host 없음 / domain 해석 불가

host 컬럼
  isolation_host  레코드에 적힌 host 그대로
  phage_host     phage가 감염하는 미생물 (host가 세균·고세균일 때만)
  sample_host    시료를 채취한 동식물 (host가 진핵생물일 때만, 예: Homo sapiens)
  둘 다 빈칸      host가 없거나 'wastewater metagenome' 같은 시료 종류일 때 (isolation_host에만 남음)

metadata: zip 안 data_report.jsonl 우선, 비면 CSV 값으로 보충
  host domain : jsonl host lineage taxId (외부 조회 없음)
  family      : CSV Family (기존 결과 재현용), 비면 jsonl lineage
  realm~genus : jsonl lineage 이름 접미사(-viria/-virae/-viricota/-viricetes/-virales/-viridae/-virinae/-virus)
  gc          : 서열에서 계산 (G+C / 길이 x 100)
  description : genomic.fna header

사용
  python stage2_ncbi.py --raw ~/data-model-2/Bacteriophage/OpenPhageome/raw/ncbi_virus \
      --out ~/data-model-2/Bacteriophage/OpenPhageome/stage2 \
      --legacy-removed ~/data-model-2/Bacteriophage/NCBI_Virus/ncbi_virus_phage.removed.tsv
"""
import argparse
import csv
import io
import json
import os
import shutil
import subprocess
import sys
import zipfile
from collections import Counter
from pathlib import Path

ARCHAEA_FAMILIES = {
    "Ahpuchviridae", "Altumviridae", "Anaerodiviridae", "Aoguangviridae", "Apasviridae",
    "Armatusviridae", "Assalcaviridae", "Blefusviridae", "Chaacviridae", "Clermontviridae",
    "Dallocaviridae", "Danacaviridae", "Druskaviridae", "Ekchuahviridae", "Fervensviridae",
    "Fuxiviridae", "Graaviviridae", "Gulliviridae", "Hafunaviridae", "Haloferuviridae",
    "Halomagnusviridae", "Infernusviridae", "Jasonviridae", "Kairosviridae", "Krittikaviridae",
    "Kunpengviridae", "Leisingerviridae", "Lilliviridae", "Lutetiaviridae", "Madisaviridae",
    "Pigerviridae", "Pungoviridae", "Pyrstoviridae", "Quasboviridae", "Saladoviridae",
    "Saparoviridae", "Satyavativiridae", "Seadebiviridae", "Shortaselviridae", "Skuldviridae",
    "Soleiviridae", "Speroviridae", "Suolaviridae", "Tenebraviridae", "Turriviridae",
    "Usuviridae", "Verdandiviridae", "Vertoviridae", "Yangangviridae", "Yanlukaviridae",
}
NON_PHAGE_FAMILIES = {"Adenoviridae"}
DOMAIN_TAXID = {2: "Bacteria", 2157: "Archaea", 2759: "Eukaryota"}

# 다섯 소스 공통 대장 컬럼
LEDGER_COLS = [
    "accession", "source", "sub_source", "status", "removed_reason", "length", "gc",
    "organism_name", "description",
    "taxonomy", "taxid", "realm", "kingdom", "phylum", "class", "order", "family", "subfamily",
    "genus", "species", "genome_type",
    "source_completeness", "source_completeness_method", "source_quality",
    "isolate", "isolation_source", "geo_location", "collection_date",
    "isolation_host", "host_taxid", "host_domain", "phage_host", "sample_host", "lab_host",
    "source_db", "release_date", "submitters", "source_extra",
]
RANK_SUFFIX = [("realm", "viria"), ("kingdom", "virae"), ("phylum", "viricota"), ("class", "viricetes"),
               ("order", "virales"), ("family", "viridae"), ("subfamily", "virinae"), ("genus", "virus")]
SUB_SOURCES = {"main": "ncbi_virus_phage_complete.zip", "add_rna": "add.zip"}
FNA = "ncbi_dataset/data/genomic.fna"
REPORT = "ncbi_dataset/data/data_report.jsonl"


def lineage_str(lin):
    return ";".join(x.get("name") or f"taxid:{x.get('taxId')}" for x in lin or [])


def ranks(lin):
    out = {}
    for x in lin or []:
        n = (x.get("name") or "").strip()
        if not n or " " in n:
            continue
        for rank, suf in RANK_SUFFIX:
            if n.endswith(suf) and rank not in out:
                out[rank] = n
    return out


def host_domain(host):
    if not host:
        return "NA"
    ids = {x.get("taxId") for x in host.get("lineage", [])} | {host.get("taxId")}
    for tid, dom in DOMAIN_TAXID.items():
        if tid in ids:
            return dom
    return "other"   # 예: '... metagenome' 처럼 세포 생물 lineage가 아닌 host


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


def first(*vals):
    for v in vals:
        if v not in (None, ""):
            return v
    return ""


def open_gz_writer(path, threads):
    if shutil.which("pigz"):
        fh = open(path, "wb")
        p = subprocess.Popen(["pigz", "-n", "-p", str(threads), "-c"], stdin=subprocess.PIPE, stdout=fh)
        return p, fh
    import gzip
    return None, gzip.open(path, "wb")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--legacy-removed", type=Path, help="기존 removed.tsv (대조용, 선택)")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("THREADS", 40)))
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    p, gzfh = open_gz_writer(a.out / "ncbi.fasta.gz", a.threads)
    sink = p.stdin if p else gzfh
    stats, reasons, hostdom, rows = Counter(), Counter(), Counter(), []
    seen = set()

    for sub, zname in SUB_SOURCES.items():
        d = a.raw / sub
        acc_list = [l.strip() for l in (d / "merged_acc.txt").read_text().splitlines() if l.strip()]
        cmeta = read_csv_meta(d)
        if set(acc_list) != set(cmeta):
            print(f"[warn] {sub}: merged_acc.txt와 CSV accession 불일치 "
                  f"(acc-only {len(set(acc_list) - set(cmeta))}, csv-only {len(set(cmeta) - set(acc_list))})",
                  file=sys.stderr)
        with zipfile.ZipFile(d / zname) as z:
            report = {}
            with z.open(REPORT) as fh:
                for line in io.TextIOWrapper(fh, encoding="utf-8"):
                    r = json.loads(line)
                    report[r["accession"]] = r

            # 서열: 한 번 스트리밍, 판정 후 kept만 기록
            def flush(header, chunks):
                if header is None:
                    return
                acc, _, title = header[1:].partition(" ")
                seq = "".join(chunks).upper()
                r = report.get(acc, {})
                c = cmeta.get(acc, {})
                host = r.get("host")
                hdom = host_domain(host)
                virus = r.get("virus") or {}
                rk = ranks(virus.get("lineage"))
                iso = r.get("isolate") or {}
                f = c.get("Family", "")
                if f in ARCHAEA_FAMILIES or f in NON_PHAGE_FAMILIES or f.endswith("viriformidae"):
                    reason = "taxon"
                elif hdom == "Archaea":
                    reason = "host"
                else:
                    reason = ""
                if r and r.get("length") not in (None, len(seq)):
                    stats["length mismatch (fna vs report)"] += 1
                host_jsonl = (host or {}).get("organismName", "")
                if c.get("Host") and host_jsonl and c["Host"] != host_jsonl:
                    stats["host differs (csv vs jsonl)"] += 1
                if host_jsonl and not c.get("Host"):
                    stats["host only in jsonl"] += 1
                sub_ = r.get("submitter") or {}
                loc = r.get("location") or {}
                extra = {"query_taxon": c.get("_query", ""), "is_lab_host": r.get("isLabHost", ""),
                         "bioprojects": r.get("bioprojects", ""), "biosample": r.get("biosample", ""),
                         "sra": r.get("sraAccessions", ""), "update_date": (r.get("updateDate") or "")[:10],
                         "gene_count": r.get("geneCount", ""), "protein_count": r.get("proteinCount", ""),
                         "is_annotated": r.get("isAnnotated", ""),
                         "submitter_affiliation": sub_.get("affiliation", ""), "submitter_country": sub_.get("country", ""),
                         "geo_region": loc.get("geographicRegion", ""), "genotype": c.get("Genotype", ""),
                         "host_csv": c.get("Host", "")}
                known = {"accession", "completeness", "geneCount", "isAnnotated", "length", "nucleotide",
                         "releaseDate", "sourceDatabase", "submitter", "updateDate", "virus", "proteinCount",
                         "location", "bioprojects", "host", "isolate", "sraAccessions", "biosample",
                         "isLabHost", "labHost"}
                for k in set(r) - known:          # 예상 밖 필드는 버리지 않고 그대로 보존
                    extra[f"jsonl_{k}"] = r[k]
                    stats[f"unexpected jsonl field: {k}"] += 1
                rows.append({
                    "accession": acc, "source": "NCBI", "sub_source": sub,
                    "status": "removed" if reason else "kept", "removed_reason": reason,
                    "length": len(seq),
                    "gc": round(100 * (seq.count("G") + seq.count("C")) / len(seq), 2) if seq else "",
                    "organism_name": first(c.get("Organism_Name"), virus.get("organismName")),
                    "description": title,
                    "taxonomy": lineage_str(virus.get("lineage")), "taxid": virus.get("taxId", ""),
                    "realm": rk.get("realm", ""), "kingdom": rk.get("kingdom", ""),
                    "phylum": rk.get("phylum", ""), "class": rk.get("class", ""), "order": rk.get("order", ""),
                    "family": first(f, rk.get("family")), "subfamily": rk.get("subfamily", ""),
                    "genus": rk.get("genus", ""),
                    "species": c.get("Species", ""), "genome_type": c.get("Molecule_type", ""),
                    "source_completeness": first(c.get("Nuc_Completeness"), (r.get("completeness") or "").lower()),
                    "source_completeness_method": "", "source_quality": "",
                    "isolate": first(iso.get("name"), c.get("Isolate")),
                    "isolation_source": first(iso.get("source"), c.get("Tissue_Specimen_Source")),
                    "geo_location": first((r.get("location") or {}).get("geographicLocation"), c.get("Geo_Location")),
                    "collection_date": first(iso.get("collectionDate"), c.get("Collection_Date")),
                    "isolation_host": first(host_jsonl, c.get("Host")),
                    "host_taxid": (host or {}).get("taxId", ""),
                    "host_domain": hdom,
                    "phage_host": first(host_jsonl, c.get("Host")) if hdom in ("Bacteria", "Archaea") else "",
                    "sample_host": first(host_jsonl, c.get("Host")) if hdom == "Eukaryota" else "",
                    "lab_host": r.get("labHost", ""),
                    "source_db": r.get("sourceDatabase", ""),
                    "release_date": first(c.get("Release_Date"), (r.get("releaseDate") or "")[:10]),
                    "submitters": first(c.get("Submitters"), ", ".join((r.get("submitter") or {}).get("names", []))),
                    "source_extra": json.dumps(extra, ensure_ascii=False),
                })
                if acc in seen:
                    stats["duplicate accession across batches"] += 1
                seen.add(acc)
                if not r:
                    stats["no data_report record"] += 1
                hostdom[hdom] += 1
                reasons[reason or "kept"] += 1
                if not reason:
                    sink.write(f">{acc}\n{seq}\n".encode())

            header, chunks = None, []
            with z.open(FNA) as fh:
                for line in io.TextIOWrapper(fh, encoding="utf-8"):
                    if line.startswith(">"):
                        flush(header, chunks)
                        header, chunks = line.rstrip("\n"), []
                    else:
                        chunks.append(line.strip())
                flush(header, chunks)

        got = {r["accession"] for r in rows if r["sub_source"] == sub}
        for acc in acc_list:
            if acc not in got:
                rows.append({c: "" for c in LEDGER_COLS} | {
                    "accession": acc, "source": "NCBI", "sub_source": sub, "status": "removed",
                    "removed_reason": "not_downloaded"})
                reasons["not_downloaded"] += 1
        stats[f"{sub} accessions"] = len(acc_list)

    if p:
        p.stdin.close(); p.wait()
    gzfh.close()

    # 따옴표 이스케이프 없는 순수 TSV (값 안의 탭·줄바꿈은 공백으로)
    def clean(v):
        return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")
    with (a.out / "ncbi.ledger.tsv").open("w", encoding="utf-8") as fh:
        fh.write("\t".join(LEDGER_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(clean(r.get(c, "")) for c in LEDGER_COLS) + "\n")

    summary = {"records": len(rows), "status": dict(reasons), "host_domain": dict(hostdom), "checks": dict(stats)}

    if a.legacy_removed and a.legacy_removed.exists():
        with a.legacy_removed.open(newline="", encoding="utf-8") as fh:
            old = {r["Accession"].strip() for r in csv.DictReader(fh, delimiter="\t")}
        new = {r["accession"] for r in rows if r["removed_reason"] in ("taxon", "host")}
        summary["vs_legacy"] = {"legacy_removed": len(old), "new_removed": len(new),
                                "only_legacy": sorted(old - new)[:20], "n_only_legacy": len(old - new),
                                "only_new": sorted(new - old)[:20], "n_only_new": len(new - old)}

    (a.out / "ncbi.summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()