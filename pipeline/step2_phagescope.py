#!/usr/bin/env python3
"""
step2_phagescope.py -- STEP 2 소스별 정리: PhageScope (다른 소스와 겹치지 않는 17개 DB + TemPhD)

입력  raw/phagescope/<DB>.fasta.gz   이름은 .fasta.gz지만 실제로는 tar.gz 묶음 (PhageScope 배포 원본).
                                    묶음 안에 서열마다 fasta 파일 하나 (GOV2는 파일 하나에 전부).
                                    디스크에 풀지 않고 tarfile로 바로 읽는다.
      raw/phagescope/all_phage_meta_data_v2.tsv
      raw/ncbi_taxonomy/  (분류 이름·host 이름 해석)
출력  step2/phagescope.ledger.tsv, .fasta.gz, .summary.json

A. 소스 사전 필터 (대장에 넣지 않고 summary의 prefilter에 건수만)
   제외  TemPhD 전체 (세균 게놈에서 잘라낸 prophage. 소스 단위 제외)
         Completeness가 Complete·High-quality가 아님 (Medium, Low, Not-determined)
   통과  Complete, High-quality. PhageScope에는 completeness 숫자·방법·prophage 칸이 없어
         등급으로만 거른다. complete 여부는 step4가 판정한다 (Complete만).
B. 대장에서 제외 (removed_reason)
   taxon        세균 바이러스 계통이 아님 (common.lineage_reason). Taxonomy 이름은 taxdump에서 찾아
                class까지 올린다. 폐지·비공식 이름만 대응표(ALIAS): Caudovirales·Siphoviridae·Myoviridae·
                Podoviridae·CrAss-like -> Caudoviricetes, Microviridae·Gokushoviridae -> Microviricetes
                (taxdump에 노드 없음), NCLDV·CressDNAParvo -> 진핵생물 바이러스
                NCBI의 다른 분류군과 이름만 같은 경우(NAME_COLLISION: IGVD의 Noraviridae)는 해석하지 않는다.
                찾을 수 없거나 class가 없으면 빼지 않고 taxonomy_status = unverified
   host         host가 Archaea·Eukaryota (host 이름을 taxdump에서 찾아 domain 판정.
                taxdump의 현재 학명만 찾으므로 옛 이름(Firmicutes 등)은 unresolved로 남는다)
   no_metadata  묶음에 서열은 있으나 metadata에 Phage_ID가 없음
"""
import argparse
import csv
import io
import json
import sys
import tarfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (DupIds, FastaWriter, LEDGER_COLS, THREADS, TaxDump, gc_percent,  # noqa: E402
                    kept_taxonomy_status, lineage_reason, norm, taxonomy_status, write_json, write_tsv)

csv.field_size_limit(sys.maxsize)
SOURCE = "PhageScope"
EXCLUDE_DB = {"TemPhD": "source: TemPhD (excised prophage)"}
PASS_QUALITY = {"complete", "high-quality"}
EMPTY = {"", "-", "na", "nan", "none", "unknown", "filtered"}
ALIAS = {"caudovirales": ("Caudoviricetes", ""), "siphoviridae": ("Caudoviricetes", ""),
         "myoviridae": ("Caudoviricetes", ""), "podoviridae": ("Caudoviricetes", ""),
         "crass-like": ("Caudoviricetes", ""),
         # NCBI taxdump(2026-11-01)에 'Microviridae' 노드가 없음 → GPD·MGV와 같은 대응표로 class만
         "microviridae": ("Microviricetes", ""), "gokushoviridae": ("Microviricetes", ""),
         "gokushovirinae": ("Microviricetes", ""),
         "ncldv": ("", "eukaryotic virus (NCLDV)"), "cressdnaparvo": ("", "eukaryotic virus (CRESS-DNA/Parvo)")}

# IGVD(Shah et al. 영아 장 virome)의 family 이름이 NCBI의 다른 분류군과 겹치는 경우.
# IGVD 'Noraviridae'는 사람 이름을 딴 phage family 이름(Madsviridae, Jeppeviridae 등과 같은 계열)이고,
# NCBI의 Noraviridae는 Picornavirales(진핵 RNA 바이러스)라서 그대로 해석하면 taxon으로 제외된다.
NAME_COLLISION = {("IGVD", "noraviridae")}


def iter_tar_fasta(path):
    """tar.gz 묶음 안의 fasta 파일들 -> (id, 서열). header가 없으면 파일 이름을 id로."""
    with tarfile.open(path, "r:gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            fh = tf.extractfile(m)
            header, chunks = None, []
            for line in io.TextIOWrapper(fh, encoding="utf-8", errors="replace"):
                if line.startswith(">"):
                    if header is not None:
                        yield header, "".join(chunks)
                    header, chunks = line[1:].strip().split(None, 1)[0] if line[1:].strip() else "", []
                else:
                    chunks.append(line.strip())
            if header is None and chunks:
                header = Path(m.name).stem
            if header is not None:
                yield header or Path(m.name).stem, "".join(chunks)


class Names:
    """PhageScope Taxonomy·Host 이름 -> taxdump 해석 (결과 캐시)."""

    def __init__(self, td):
        self.td, self.tax, self.host = td, {}, {}

    def taxonomy(self, raw, db=""):
        """-> (ranks dict, reason or None, how)"""
        if (raw, db) in self.tax:
            return self.tax[(raw, db)]
        out = ({}, None, "empty")
        if norm(raw) not in EMPTY:
            parts = [p.strip() for p in raw.split(";") if p.strip()]
            if (db, norm(parts[-1])) in NAME_COLLISION:     # 같은 이름의 다른 분류군: NCBI로 해석하지 않음
                self.tax[(raw, db)] = ({}, None, "unresolved")
                return self.tax[(raw, db)]
            a = ALIAS.get(norm(parts[-1]))
            if a:
                cls, bad = a
                out = ({"class": cls} if cls else {}, bad or None, "alias")
            else:
                for p in reversed(parts):          # 가장 낮은 계급 이름부터
                    hits = self.td.find_any(p)
                    if len(hits) == 1:
                        out = (self.td.ranks(hits[0]), None, "taxdump")
                        break
                else:
                    out = ({}, None, "unresolved")
        self.tax[(raw, db)] = out
        return out

    def domain(self, raw):
        if raw in self.host:
            return self.host[raw]
        dom = "NA"
        if norm(raw) not in EMPTY:
            doms = set()
            for name in (raw, raw.split()[0]):     # 종 이름 -> 안 되면 속명
                hits = self.td.find_any(name)
                doms = {self.td.domain(t) for t in hits}
                if hits:
                    break
            dom = doms.pop() if len(doms) == 1 else ("ambiguous" if doms else "unresolved")
        self.host[raw] = dom
        return dom


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True, help="raw/phagescope")
    ap.add_argument("--taxdump", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    archives = sorted(a.raw.glob("*.fasta.gz"))
    dbs = {p.name[:-len(".fasta.gz")] for p in archives}

    meta = {}
    with open(a.raw / "all_phage_meta_data_v2.tsv", newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["Phage_source"] in dbs:          # 받은 묶음에 해당하는 행만
                meta[r["Phage_ID"].strip()] = r

    names = Names(TaxDump(a.taxdump))
    pre, rows, reasons, hostdom, stats, n_seq = Counter(), [], Counter(), Counter(), Counter(), 0
    seen = DupIds()
    with FastaWriter(a.out / "phagescope.fasta.gz", a.threads) as fw:
        for arc in archives:
            db = arc.name[:-len(".fasta.gz")]
            for pid, seq in iter_tar_fasta(arc):
                n_seq += 1
                stats[f"sequences in {db}"] += 1
                if db in EXCLUDE_DB:
                    pre[EXCLUDE_DB[db]] += 1
                    continue
                if pid in seen:               # 같은 Phage_ID 두 번째부터 '<id>#k' 행
                    rows.append(seen.row(pid, SOURCE, seq, db)); reasons["duplicate_id"] += 1
                    continue
                seen.add(pid)
                r = meta.get(pid)
                if r is None:
                    rows.append({"accession": pid, "source": SOURCE, "sub_source": db, "status": "removed",
                                 "removed_reason": "no_metadata", "length": len(seq)})
                    reasons["no_metadata"] += 1
                    continue
                if r["Phage_source"] != db:
                    stats["Phage_source differs from archive"] += 1
                q = norm(r["Completeness"])
                if q not in PASS_QUALITY:
                    pre[f"completeness: {r['Completeness'] or 'NA'}"] += 1
                    continue
                seq = seq.upper()
                rk, bad, how = names.taxonomy(r["Taxonomy"], db)
                stats[f"taxonomy via {how}"] += 1
                why = bad or lineage_reason(rk.get("class"), rk.get("order"), rk.get("family"))
                host = "" if norm(r["Host"]) in EMPTY else r["Host"].strip()
                hdom = names.domain(host) if host else "NA"
                if why and why != "unclassified":
                    reason = "taxon"; stats[f"taxon: {why}"] += 1
                elif hdom in ("Archaea", "Eukaryota"):
                    reason = "host"
                else:
                    reason = ""
                extra = {"lifestyle_phagescope": r.get("Lifestyle", ""), "cluster": r.get("Cluster", ""),
                         "subcluster": r.get("Subcluster", ""), "taxonomy_resolved_by": how,
                         "length_meta": r.get("Length", ""), "gc_meta": r.get("GC_content", "")}
                rows.append({
                    "accession": pid, "source": SOURCE, "sub_source": db,
                    "status": "removed" if reason else "kept", "removed_reason": reason,
                    "length": len(seq), "gc": gc_percent(seq),
                    "taxonomy": "" if norm(r["Taxonomy"]) in EMPTY else r["Taxonomy"],
                    **{k: rk.get(k, "") for k in ("realm", "kingdom", "phylum", "class", "order", "family",
                                                   "subfamily", "genus")},
                    "taxonomy_status": taxonomy_status(rk.get("class")),
                    "source_quality": r["Completeness"],
                    "isolation_host": host, "host_domain": hdom,
                    "host_method": "PhageScope host annotation" if host else "",
                    "phage_host": host if hdom in ("Bacteria", "Archaea") else "",
                    "source_db": f"PhageScope ({db})", "source_extra": json.dumps(extra, ensure_ascii=False),
                })
                reasons[reason or "kept"] += 1; hostdom[hdom] += 1
                if not reason:
                    fw.write(pid, seq)

    write_tsv(a.out / "phagescope.ledger.tsv", rows, LEDGER_COLS)
    summary = {"source": SOURCE, "sequences": n_seq,
               "prefilter_removed (not in ledger)": dict(pre), "prefilter_total": sum(pre.values()),
               "ledger_records": len(rows), "status": dict(reasons),
               "kept_taxonomy_status": kept_taxonomy_status(rows), "host_domain": dict(hostdom),
               "unresolved_taxonomy_names": sorted({k[0] for k, v in names.tax.items() if v[2] == "unresolved"})[:30],
               "checks": dict(stats)}
    assert summary["prefilter_total"] + len(rows) == n_seq
    write_json(a.out / "phagescope.summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
