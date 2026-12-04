#!/usr/bin/env python3
"""
step6_release.py -- STEP 6 공개 파일 (전체 DB + complete 세트)

입력  step2~step5 결과
출력  release/<version>/
  all/                      ① 전체 DB: STEP 2를 통과한 모든 record (complete 아님, ACGT 외 문자, 분류 미지정 포함)
    records.parquet, records.tsv.gz   accession 1행씩 (STEP 2에서 제외된 것도 사유와 함께): 원본 metadata 전부
                                      + complete, phage_basis, in_complete_set, opg_id, genome_role
    record_index.parquet              accession → opg_id·상태만 담은 가벼운 표 (웹의 accession 찾기)
    sequences.parquet, sequences.tsv  고유 서열(seq_key) 1행씩: complete, n_non_acgt, complete 세트 여부·빠진 사유
    sequences.fasta.gz                고유 서열 (header = seq_key)
  complete/                 ② complete 세트: complete, ACGT만, 세균 바이러스 근거, 99%·회전 중복 제거 → 웹·학습용
    genomes.parquet, genomes.tsv      opg_id 1행씩. 웹 표의 칸 + 맨 오른쪽 metadata(JSON: 각 값의 출처)
    sequences.parquet                 opg_id, length, sequence (조건으로 서열을 바로 뽑기 위한 것; opg_id 순)
    genomes.fasta.gz                  대표 서열 (header = opg_id)
    members.tsv                       묶인 서열: seq_key, opg_id, 역할 (representative / 99% identity / circular rotation)
  README.md, columns.tsv, summary.json, opg_export.py
  LICENSE.md, SOURCES.tsv, licenses/, hf_dataset_card.md   출처·라이선스 (sources.py)
  --docs-only: 표·서열은 건드리지 않고 문서(README, LICENSE, SOURCES, dataset card)만 다시 쓴다.

genome 1행의 값 채우기
  대표 record(대표 서열의 대표 accession) 값을 먼저 쓰고, 빈 칸만 같은 genome의 다른 record에서 채운다.
  다른 record 순서: 대표 서열과 같은 서열 > NCBI > PhageScope > MGV > GPD > OpenGenome2 > accession 순
  분류(realm…species)와 host는 칸 묶음째로 한 record에서 가져온다 (서로 다른 record 값이 섞이지 않게).
  합쳐진 record끼리 class가 엇갈리면: 그 class를 주는 소스가 많은 쪽 > family까지 있는 쪽 > 위 순서.
  엇갈린 값은 metadata의 taxonomy_conflict에 남는다.
class 이름
  공개 파일의 class 칸은 현재 이름으로 통일한다 (CLASS_CURRENT). 소스가 준 원문은 taxonomy 칸에 남는다.
host_genus
  phage_host에서 속 이름만 뽑는다 (GTDB의 g__ 칸 또는 이름의 첫 단어).
  n_host_genera는 합쳐진 record들의 서로 다른 속 수.
Baltimore
  genome_type(분자 종류) 원문 → "Group I (dsDNA)" 형식. 원문이 없거나 DNA/RNA처럼 모호하면 class로 정함
  (Caudoviricetes·Tectiliviricetes → I, Microviricetes·Faserviricetes → II, Vidaverviricetes → III,
   Leviviricetes → IV). baltimore_basis에 'genome_type' 또는 'class'를 적는다.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import LEDGER_COLS, TAX_RANKS, THREADS, read_fasta, read_tsv, write_json, write_tsv  # noqa: E402
import sources  # noqa: E402

# ── 소스 ──────────────────────────────────────────────────────────────────
STEP2_SOURCES = ["ncbi", "phagescope", "mgv", "gpd", "opengenome2"]
SRC_PRI = {"NCBI": 0, "PhageScope": 1, "MGV": 2, "GPD": 3, "OpenGenome2": 4}
HOST = ["isolation_host", "host_taxid", "host_domain", "host_method", "phage_host"]

# ── 분류·Baltimore ────────────────────────────────────────────────────────
BALTIMORE = {"I": "dsDNA", "II": "ssDNA", "III": "dsRNA", "IV": "+ssRNA", "V": "-ssRNA",
             "VI": "ssRNA-RT", "VII": "dsDNA-RT"}
# 같은 분류군의 옛 class 이름 → 현재 이름. 공개 파일의 class 칸은 현재 이름으로 통일하고,
# 소스가 준 원문은 taxonomy 칸에 그대로 남는다. (ICTV: Microviridae가 class Microviricetes로 올라가면서
# Malgrandaviricetes를 대체. NCBI taxdump 2026-11-01도 Microviricetes를 쓴다.)
CLASS_CURRENT = {"Malgrandaviricetes": "Microviricetes"}
CLASS_BALT = {"Caudoviricetes": "I", "Tectiliviricetes": "I", "Microviricetes": "II", "Malgrandaviricetes": "II",
              "Faserviricetes": "II", "Vidaverviricetes": "III", "Leviviricetes": "IV"}

# ── host 속 ───────────────────────────────────────────────────────────────
_NOT_GENUS = {"bacteria", "bacterium", "uncultured", "unclassified", "unidentified", "environmental", "marine", "candidate",
              "endosymbiont", "symbiont", "unknown", "metagenome", "synthetic", "mixed", "firmicutes", "human", "gut"}
_NOT_GENUS_SUFFIX = ("aceae", "ales", "ota", "bacteria", "mycetes", "proteobacteria", "oidetes", "idae", "ineae")

# ── 표의 칸 ───────────────────────────────────────────────────────────────
GENOME_COLS = (["opg_id", "accession", "source", "description", "length", "gc",
                "complete_rule", "phage_basis", "baltimore", "baltimore_basis", "genome_type"] + TAX_RANKS +
               ["taxonomy_status", "isolation_host", "phage_host", "host_genus", "n_host_genera", "sample_host", "host_domain", "host_method",
                "lab_host", "lifestyle", "isolation_source", "geo_location", "collection_date", "release_date",
                "n_sequences", "n_records", "sources", "metadata"])
RECORD_COLS = (["accession", "opg_id", "genome_role", "in_complete_set", "status", "removed_step", "removed_reason",
                "seq_key", "rep_accession", "n_non_acgt", "complete", "complete_rule", "phage_basis"] +
               [c for c in LEDGER_COLS if c not in ("accession", "status", "removed_reason")])
SEQ_COLS = ["seq_key", "length", "gc", "n_non_acgt", "complete", "complete_by", "phage_basis", "in_complete_set",
            "not_in_set_reason", "opg_id", "genome_role", "rep_accession", "rep_source", "n_accessions", "sources"]
# 웹이 accession으로 찾을 때 읽는 가벼운 표 (all/records의 일부 칸)
INDEX_COLS = ["accession", "acc_key", "source", "sub_source", "opg_id", "genome_role", "in_complete_set", "status",
              "removed_step", "removed_reason", "complete", "complete_rule", "length", "not_in_set_reason"]
INT_COLS = {"length", "n_non_acgt", "n_sequences", "n_records", "n_accessions", "n_host_genera"}
FLOAT_COLS = {"gc"}


def baltimore(genome_type, cls):
    g = (genome_type or "").replace(" ", "").casefold()
    if g.endswith("-rt") or g.endswith("(rt)"):
        grp = "VII" if g.startswith("dsdna") else "VI" if g.startswith("ssrna") else None
    elif g == "dsdna":
        grp = "I"
    elif g.startswith("ssdna"):
        grp = "II"                                     # ssDNA, ssDNA(+), ssDNA(-), ssDNA(+/-)
    elif g == "dsrna":
        grp = "III"
    elif g in ("ssrna(+)", "ssrna+", "+ssrna", "(+)ssrna"):
        grp = "IV"
    elif g in ("ssrna(-)", "ssrna-", "-ssrna", "(-)ssrna"):
        grp = "V"
    else:
        grp = None                                     # DNA, RNA, ssRNA, unknown 등 모호
    if grp:
        return f"Group {grp} ({BALTIMORE[grp]})", "genome_type"
    if cls in CLASS_BALT:
        grp = CLASS_BALT[cls]
        return f"Group {grp} ({BALTIMORE[grp]})", "class"
    return "", ""


def taxonomy_record(recs):
    """genome의 분류를 가져올 record와, class가 엇갈리면 {class: [소스]}.
    recs는 이미 대표 서열 > 소스 순서로 정렬되어 있다. class가 하나면 그 첫 record (예전과 같음).
    엇갈리면 (1) 그 class를 주는 소스가 더 많은 쪽 (2) family까지 있는 쪽 (3) 정렬 순서가 앞선 쪽."""
    withc = [r for r in recs if r.get("class")]
    if not withc:
        return next((r for r in recs if any(r.get(t) for t in TAX_RANKS)), None), None
    classes = {}
    for i, r in enumerate(withc):
        c = classes.setdefault(r["class"], {"src": set(), "family": False, "first": i})
        c["src"].add(r["source"]); c["family"] |= bool(r.get("family"))
    if len(classes) == 1:
        return withc[0], None
    best = max(classes, key=lambda k: (len(classes[k]["src"]), classes[k]["family"], -classes[k]["first"]))
    tr = next(r for r in withc if r["class"] == best and (r.get("family") or not classes[best]["family"]))
    return tr, {k: sorted(v["src"], key=lambda x: SRC_PRI.get(x, 9)) for k, v in classes.items()}


def host_genus(r):
    """phage_host에서 속 이름. GTDB 계통(g__…)이면 그 칸, 이름이면 첫 단어. 속을 알 수 없으면 ''.
    GTDB 접미사(Bacillus_A)는 떼어 묶는다. GPD의 host는 family까지만 있어 속이 없다."""
    s = (r.get("phage_host") or "").strip()
    if not s:
        return ""
    if "g__" in s:
        m = re.search(r"g__([^;]*)", s)
        g = m.group(1).strip() if m else ""
    elif "__" in s or "/" in s:
        return ""                                   # 속 칸이 없는 계통 문자열 (GPD: phylum/class/order/family)
    else:
        w = re.sub(r"[\[\]'\"]", "", s).split()
        while w and w[0].lower() in ("candidatus", "uncultured", "unclassified", "unidentified"):
            w = w[1:]
        g = w[0] if w else ""
    g = re.sub(r"_[A-Z]+$", "", g)
    if not re.fullmatch(r"[A-Z][a-z]{2,}", g) or g.lower() in _NOT_GENUS or g.lower().endswith(_NOT_GENUS_SUFFIX):
        return ""
    return g


# ── 파일 쓰기 도구 ────────────────────────────────────────────────────────
def compress(path, threads):
    gz = Path(str(path) + ".gz")
    if shutil.which("pigz"):
        subprocess.run(["pigz", "-f", "-n", "-p", str(threads), str(path)], check=True)
    else:
        subprocess.run(["gzip", "-f", "-n", str(path)], check=True)
    return gz


def link(src, dst):
    dst.unlink(missing_ok=True)
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def to_parquet(tsv, out, cols):
    try:
        import pyarrow as pa
        import pyarrow.csv as pacsv
        import pyarrow.parquet as pq
    except ImportError:
        return False
    tbl = pacsv.read_csv(tsv, read_options=pacsv.ReadOptions(block_size=1 << 26),
                         parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False),
                         convert_options=pacsv.ConvertOptions(
                             column_types={c: pa.int64() if c in INT_COLS else pa.float64() if c in FLOAT_COLS
                                           else pa.string() for c in cols},
                             strings_can_be_null=False))
    pq.write_table(tbl, out, compression="zstd")
    return True


def sequences_parquet(fasta, out, order, lengths, max_bp=2_000_000_000):
    """대표 서열을 opg_id 순으로 parquet에. 메모리를 아끼려고 max_bp씩 나눠 FASTA를 여러 번 읽는다.
    row group을 작게(256행) 두어 원격에서 조건에 맞는 서열만 범위 요청으로 받을 수 있게."""
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        return False
    schema = pa.schema([("opg_id", pa.string()), ("length", pa.int64()), ("sequence", pa.large_string())])
    chunks, cur, bp = [], [], 0
    for oid in order:
        cur.append(oid); bp += lengths[oid]
        if bp >= max_bp:
            chunks.append(cur); cur, bp = [], 0
    if cur:
        chunks.append(cur)
    part = Path(str(out) + ".part")
    with pq.ParquetWriter(part, schema, compression="zstd") as w:
        for ch in chunks:
            want, got = set(ch), {}
            for oid, seq in read_fasta(fasta):
                if oid in want:
                    got[oid] = seq
            w.write_table(pa.table({"opg_id": ch, "length": [lengths[o] for o in ch],
                                    "sequence": [got[o] for o in ch]}, schema=schema), row_group_size=256)
    part.replace(out)
    return True


# ── 조립 ──────────────────────────────────────────────────────────────────
def load_records(R):
    """step2 대장의 모든 record에 step3~5 결과를 붙인다. class는 현재 이름으로 통일."""
    mem = {(m["source"], m["accession"]): m for m in read_tsv(R / "step3/members.tsv")}
    comp = {(c["source"], c["accession"]): c for c in read_tsv(R / "step4/records_complete.tsv")}
    useq = {u["seq_key"]: u for u in read_tsv(R / "step4/unique_complete.tsv")}
    clus = {c["seq_key"]: c for c in read_tsv(R / "step5/clusters.tsv")}
    gen5 = {g["opg_id"]: g for g in read_tsv(R / "step5/genomes.tsv")}
    criteria = json.loads((R / "step4/criteria.json").read_text())

    records, by_key, renamed = [], defaultdict(list), Counter()
    for s in STEP2_SOURCES:
        p = R / "step2" / f"{s}.ledger.tsv"
        if not p.exists():
            continue
        for r in read_tsv(p):
            m = mem[(r["source"], r["accession"])]
            c = comp.get((r["source"], r["accession"]), {})
            r = dict(r)
            if r.get("class") in CLASS_CURRENT:
                renamed[f"{r['source']}: {r['class']} -> {CLASS_CURRENT[r['class']]}"] += 1
                r["class"] = CLASS_CURRENT[r["class"]]
            r.update(status=m["status"], removed_reason=m["removed_reason"], removed_step=m["removed_step"],
                     seq_key=m["seq_key"], rep_accession=m["rep_accession"], n_non_acgt=m["n_non_acgt"],
                     complete=c.get("complete", ""), complete_rule=c.get("complete_rule", ""),
                     phage_basis=c.get("phage_basis", ""))
            k = m["seq_key"]
            r["opg_id"], r["in_complete_set"] = "", ""
            if k in clus:
                cl = clus[k]
                r["opg_id"], r["in_complete_set"] = cl["opg_id"], "yes"
                if cl["role"] == "representative":
                    r["genome_role"] = "representative" if m["status"] == "kept" else "identical sequence"
                else:
                    r["genome_role"] = cl["role"] if m["status"] == "kept" else f"identical sequence; {cl['role']}"
                by_key[k].append(r)
            elif k:
                r["in_complete_set"] = "no"
                r["genome_role"] = f"not in complete set ({useq[k]['not_in_set_reason']})"
            else:
                r["genome_role"] = f"excluded ({m['removed_step']}: {m['removed_reason']})"
            records.append(r)
    return records, by_key, renamed, useq, clus, gen5, criteria


def build_genomes(by_key, useq, clus, gen5):
    """opg_id 1행씩. 대표 record 값을 먼저 쓰고 빈 칸은 같은 genome의 다른 record에서 채운다."""
    keys_of = defaultdict(list)
    for k, c in clus.items():
        keys_of[c["opg_id"]].append(k)

    def order(rep_key):
        def f(r):
            return (r["seq_key"] != rep_key, r["status"] != "kept", SRC_PRI.get(r["source"], 9),
                    not r["accession"].startswith(("NC_", "AC_")), r["accession"])
        return f

    genomes, stats = [], Counter()
    for oid in sorted(gen5):
        g5 = gen5[oid]
        rk = g5["rep_seq_key"]
        recs = sorted((r for k in keys_of[oid] for r in by_key[k]), key=order(rk))
        rep = recs[0]
        assert rep["seq_key"] == rk and rep["status"] == "kept"
        meta = {"representative": f"{rep['source']}:{rep['accession']}"}
        row = {c: rep.get(c, "") for c in GENOME_COLS if c in rep}

        # 분류: class가 있는 첫 record. 합쳐진 record끼리 class가 엇갈리면 taxonomy_record의 규칙으로
        tr, conflict = taxonomy_record(recs)
        if conflict:
            meta["taxonomy_conflict"] = conflict
            stats["class conflict among merged records"] += 1
            if tr is not next(r for r in recs if r.get("class")):
                stats["class chosen by agreement, not source order"] += 1
        for t in TAX_RANKS + ["taxonomy_status"]:
            row[t] = tr.get(t, "") if tr else ""
        if tr is not None and tr is not rep:
            meta["taxonomy_from"] = f"{tr['source']}:{tr['accession']}"; stats["taxonomy filled from other record"] += 1
        # host: phage host 또는 isolation_host가 있는 첫 record, sample_host는 따로
        hr = next((r for r in recs if r.get("phage_host") or r.get("isolation_host")), None)
        for h in HOST:
            row[h] = hr.get(h, "") if hr else ""
        if hr is not None:
            meta["host_from"] = f"{hr['source']}:{hr['accession']}"
            if hr is not rep:
                stats["host filled from other record"] += 1
        genera = [g for g in (host_genus(r) for r in recs) if g]
        row["host_genus"] = (host_genus(hr) if hr else "") or (genera[0] if genera else "")
        row["n_host_genera"] = len(set(genera))
        if len(set(genera)) > 1:
            meta["host_genera"] = sorted(set(genera))
        stats[f"host_genus: {'assigned' if row['host_genus'] else 'known host, no genus' if hr else 'no host'}"] += 1
        sr = next((r for r in recs if r.get("sample_host")), None)
        row["sample_host"] = sr["sample_host"] if sr else ""
        if sr is not None and sr is not rep:
            meta["sample_host_from"] = f"{sr['source']}:{sr['accession']}"
        # 그 밖의 한 칸짜리 값
        for col in ("description", "genome_type", "lab_host", "isolation_source", "geo_location",
                    "collection_date", "release_date"):
            if not row.get(col):
                x = next((r for r in recs if r.get(col)), None)
                if x is not None:
                    row[col] = x[col]; meta[f"{col}_from"] = f"{x['source']}:{x['accession']}"
        if not row.get("description"):
            row["description"] = rep.get("organism_name", "")
        # complete 근거와 세균 바이러스 근거 (대표 서열 기준)
        cr = next((r for r in recs if r["seq_key"] == rk and r["complete"] == "yes"), None)
        row["complete_rule"] = f"{cr['source']}: {cr['complete_rule']}" if cr else ""
        if cr is not None:
            meta["complete_from"] = f"{cr['source']}:{cr['accession']}"
        row["phage_basis"] = useq[rk]["phage_basis"]
        pr = next((r for r in recs if r["seq_key"] == rk and r["phage_basis"] == row["phage_basis"]), None)
        if pr is not None:
            meta["phage_basis_from"] = f"{pr['source']}:{pr['accession']}"
        # lifestyle (PhageScope 주석만; MGV temperate/virulent 점수는 records에 원문 보존)
        lr = None
        for r in recs:
            if r["source"] == "PhageScope":
                try:
                    v = json.loads(r.get("source_extra") or "{}").get("lifestyle_phagescope", "")
                except json.JSONDecodeError:
                    v = ""
                if v and v.casefold() not in ("na", "none", "-"):
                    lr = (r, v); break
        row["lifestyle"] = lr[1].lower() if lr else ""
        if lr:
            meta["lifestyle_from"] = f"PhageScope:{lr[0]['accession']}"
        # Baltimore
        row["baltimore"], row["baltimore_basis"] = baltimore(row.get("genome_type"), row.get("class"))
        stats[f"baltimore basis: {row['baltimore_basis'] or 'none'}"] += 1
        # 묶음 정보
        row.update(opg_id=oid, accession=rep["accession"], source=rep["source"], length=g5["length"],
                   gc=rep.get("gc", ""), n_sequences=g5["n_sequences"],
                   n_records=len(recs), sources=";".join(sorted({r["source"] for r in recs}, key=SRC_PRI.get)))
        meta["dedup"] = {"identical_records": sum(r["genome_role"].startswith("identical") for r in recs),
                         "99_identity_sequences": sum(clus[k]["role"].startswith("99%") for k in keys_of[oid]),
                         "rotation_sequences": sum(clus[k]["role"].startswith("circular") for k in keys_of[oid])}
        row["metadata"] = json.dumps(meta, ensure_ascii=False, separators=(",", ":"))
        genomes.append(row)
        stats[f"phage_basis: {row['phage_basis']}"] += 1
    return genomes, stats


def write_tables(R, out, threads, records, genomes, useq, clus, gen5):
    """all/ 과 complete/ 의 표·서열 파일. parquet을 모두 썼으면 True."""
    A, C = out / "all", out / "complete"
    A.mkdir(parents=True, exist_ok=True); C.mkdir(parents=True, exist_ok=True)
    u3 = {u["seq_key"]: u for u in read_tsv(R / "step3/unique.tsv")}
    seq_rows = []
    for k, u in useq.items():
        cl = clus.get(k)
        seq_rows.append({**u3[k], **u, "opg_id": cl["opg_id"] if cl else "",
                         "genome_role": cl["role"] if cl else ""})
    write_tsv(A / "sequences.tsv", seq_rows, SEQ_COLS)
    write_tsv(C / "genomes.tsv", genomes, GENOME_COLS)
    write_tsv(C / "members.tsv", list(clus.values()), ["seq_key", "opg_id", "role", "linked_to", "length"])
    rec_tsv = A / "records.tsv"
    write_tsv(rec_tsv, records, RECORD_COLS)
    idx_tsv = A / "record_index.tsv"
    write_tsv(idx_tsv, ({**r, "acc_key": re.sub(r"\.\d+$", "", r["accession"]).lower(),
                         "not_in_set_reason": useq[r["seq_key"]]["not_in_set_reason"] if r["seq_key"] else ""}
                        for r in records), INDEX_COLS)
    pq_ok = all([to_parquet(C / "genomes.tsv", C / "genomes.parquet", GENOME_COLS),
                 to_parquet(A / "sequences.tsv", A / "sequences.parquet", SEQ_COLS),
                 to_parquet(rec_tsv, A / "records.parquet", RECORD_COLS),
                 to_parquet(idx_tsv, A / "record_index.parquet", INDEX_COLS)])
    if pq_ok:
        idx_tsv.unlink()
    compress(rec_tsv, threads)
    link(R / "step3/unique.fasta.gz", A / "sequences.fasta.gz")
    link(R / "step5/genomes.fasta.gz", C / "genomes.fasta.gz")
    if pq_ok:
        sequences_parquet(R / "step5/genomes.fasta.gz", C / "sequences.parquet", sorted(gen5),
                          {o: int(g["length"]) for o, g in gen5.items()})
    shutil.copy2(Path(__file__).resolve().parent / "opg_export.py", out / "opg_export.py")
    (out / "columns.tsv").write_text(COLUMNS, encoding="utf-8")
    return pq_ok


def write_summary(a, R, records, genomes, useq, renamed, stats, criteria, pq_ok):
    """summary.json: 건수·기준·검사. 문서(README 등)는 이 파일만으로 다시 만들 수 있다."""
    s2 = {s: json.loads((R / "step2" / f"{s}.summary.json").read_text())
          for s in STEP2_SOURCES if (R / "step2" / f"{s}.summary.json").exists()}
    s4 = json.loads((R / "step4/summary.json").read_text())
    s5 = json.loads((R / "step5/summary.json").read_text())
    by_src = defaultdict(Counter)
    for r in records:
        c = by_src[r["source"]]
        c["records"] += 1
        if r["genome_role"].startswith("excluded"):
            c["excluded in step2"] += 1
        elif r["in_complete_set"] == "yes":
            c["in complete set"] += 1
            if r["genome_role"] == "representative":
                c["genome representative"] += 1
        else:
            c["all only (not in complete set)"] += 1
    summary = {
        "version": a.version,
        "all": {"records": len(records), "records_with_sequence": sum(1 for r in records if r["seq_key"]),
                "unique_sequences": len(useq),
                "complete_unique_sequences": s4["complete_unique_sequences"],
                "not in complete set, by reason": s4["unique sequences by reason"]},
        "complete": {"sequences": s5["complete_set_sequences"], "genomes": len(genomes),
                     "genomes_with_>1_sequence": s5["genomes_with_>1_sequence"],
                     "mmseqs_clusters": s5["mmseqs_clusters"],
                     "rotation_pairs": s5["rotation"].get("rotation pairs", 0)},
        "md comparison": s4["md comparison (records, complete + basis, before cross-source dedup)"],
        "by_source": {k: dict(v) for k, v in by_src.items()},
        "prefilter_not_in_records": {s: v.get("prefilter_total", 0) for s, v in s2.items()},
        "criteria": criteria,
        "host_genus_by_source": {src: dict(Counter("assigned" if g["host_genus"] else "none" for g in genomes if g["source"] == src))
                                 for src in SRC_PRI},
        "class_renamed_records": dict(renamed),
        "class_by_genome": dict(Counter(g["class"] or "(none)" for g in genomes).most_common()),
        "dedup_params": s5["params"],
        "parquet": pq_ok,
        "checks": dict(stats),
    }
    write_json(a.out / "summary.json", summary)
    return summary


def write_docs(a, summary):
    """README.md, LICENSE.md, SOURCES.tsv, licenses/, HF dataset card (summary.json과 sources.py에서)."""
    body = readme(a.version, summary) + "\n" + sources.readme_section()
    (a.out / "README.md").write_text(body, encoding="utf-8")
    (a.out / "SOURCES.tsv").write_text(sources.sources_tsv(), encoding="utf-8")
    (a.out / "LICENSE.md").write_text(sources.license_md(a.version, a.data_license), encoding="utf-8")
    (a.out / "licenses").mkdir(exist_ok=True)
    shutil.copy2(Path(__file__).resolve().parent.parent / "licenses" / "Apache-2.0.txt", a.out / "licenses" / "Apache-2.0.txt")
    (a.out / "hf_dataset_card.md").write_text(sources.hf_card(a.version, a.data_license, body, a.hf_repo), encoding="utf-8")


def readme(ver, s):
    criteria, dedup = s["criteria"], s["dedup_params"]
    crit = "\n".join(f"| {k} | {v} |" for k, v in criteria["complete"].items())
    basis = "\n".join(f"| `{k}` | {v} |" for k, v in criteria["phage_basis"].items())
    md = "\n".join(f"| {k} | {v['md']:,} | {v['now']:,} | {v['diff']:+,} |" for k, v in s["md comparison"].items())
    src = "\n".join(f"| {k} | {v.get('records', 0):,} | {v.get('excluded in step2', 0):,} | "
                    f"{v.get('all only (not in complete set)', 0):,} | {v.get('in complete set', 0):,} | "
                    f"{v.get('genome representative', 0):,} |" for k, v in s["by_source"].items())
    why = "\n".join(f"| {k} | {v:,} |" for k, v in s["all"]["not in complete set, by reason"].items())
    return f"""# OpenPhageome {ver}

Bacteriophage genomes from NCBI Virus, PhageScope, MGV, GPD and OpenGenome2 (IMG/VR + MetaVR metadata).
Two layers are released from one pipeline:

| layer | folder | what | dedup | count |
|---|---|---|---|---:|
| all | `all/` | every source record that passed per-source curation, with its original metadata: incomplete genomes, non-ACGT sequences and unclassified records included | identical sequence (both strands) | {s['all']['unique_sequences']:,} sequences / {s['all']['records']:,} records |
| complete set | `complete/` | complete, ACGT-only, with a bacterial-virus basis | ≥99% identity + circular rotation | **{s['complete']['genomes']:,} genomes** |

Training subsets are drawn from the complete set with `opg_export.py` (a SQL condition on `complete/genomes`).

## Files
| file | one row per | content |
|---|---|---|
| `complete/genomes.parquet`, `.tsv` | genome (opg_id) | web-table columns + `metadata` (JSON: which record each value came from) |
| `complete/sequences.parquet` | genome | opg_id, length, sequence (for condition-based download) |
| `complete/genomes.fasta.gz` | genome | representative sequence, header = opg_id |
| `complete/members.tsv` | sequence | sequences merged into each genome and how (99% identity / circular rotation) |
| `all/records.parquet`, `.tsv.gz` | source accession | all source metadata, exclusion reason, complete, complete-set membership, opg_id |
| `all/sequences.parquet`, `.tsv` | unique sequence | complete, n_non_acgt, bacterial-virus basis, why not in the complete set |
| `all/sequences.fasta.gz` | unique sequence | header = seq_key |
| `all/record_index.parquet` | source accession | accession → opg_id and status; the web page uses it to look up any accession |
| `columns.tsv` | column | description of every column |
| `LICENSE.md`, `SOURCES.tsv`, `licenses/` | source | terms of each source, Apache-2.0 notice, citations |

## Complete genome criterion
CheckV and geNomad were **not** re-run. A record is complete when its source's own completeness annotation meets
the rule below (the rules used for our earlier model-training set). A sequence is complete when any of its
identical records is complete.

| source | rule |
|---|---|
{crit}

## Bacterial-virus basis (`phage_basis`)
A sequence enters the complete set only with one of these (taken from any identical record):

| basis | meaning |
|---|---|
{basis}

A record whose class is missing and whose realm is only *Riboviria* counts as unclassified: it needs a
Bacteria host (basis `host`).

## Complete set = complete ∧ ACGT-only ∧ basis
| unique sequences in `all/` | count |
|---|---:|
{why}

Comparison with the earlier training-set collection (records per source that are complete and have a basis,
before cross-source de-duplication):

| source | earlier | {ver} | difference |
|---|---:|---:|---:|
{md}

## Processing
1. **Collect** each source as downloaded (raw files fixed with SHA-256).
2. **Per-source curation** (removed records stay in `all/records` with a reason): prophage/provirus, concatemer,
   virus MAG, host Archaea, predicted eukaryotic host (metagenome sources), non-bacterial-virus lineages.
   NCBI `/host` values that are eukaryotes are kept as `sample_host` (the organism the sample came from).
   Source prefilters (prophage, clearly partial genomes) are only counted in `summary.json`.
3. **Identical sequences** (either strand) → one `seq_key`. Non-ACGT characters are counted in `n_non_acgt`.
4. **Complete** and **basis** as above.
5. **Complete set de-duplication**
   - MMseqs2 `{dedup['mmseqs']}`: the shorter sequence must be ≥99% covered at ≥99% identity.
   - minimap2 `{dedup['minimap2']}`: circular genomes that differ only in start position.
   - One representative per group: NCBI RefSeq > NCBI GenBank > longer.
   - opg_id is kept across releases (registry keyed by sequence).
6. No length limit.

## Records by source
| source | records | excluded in step 2 | in `all/` only | in complete set | genome representative |
|---|---:|---:|---:|---:|---:|
{src}

## Known limitations
- **Segmented dsRNA phages (Cystoviridae, Baltimore group III) are not included.** They were not part of the NCBI
  download, and the lineage rule does not accept class Vidaverviricetes, so the few metagenome records were removed
  (reason `taxon` in `all/records`). Their genomes have three segments, while one sequence is one genome here.
  Baltimore groups V, VI and VII have no known bacterial viruses.
- Completeness is each source's own annotation; CheckV and geNomad were not re-run on the merged set.
- Hosts of metagenome-derived records are predictions; `host_method` says how each was assigned.
- `baltimore` is empty when neither a molecule type nor an ICTV class is known ({s['checks'].get('baltimore basis: none', 0):,} genomes).
- `lifestyle` comes from PhageScope annotations only.
- PhageScope host names are matched to current NCBI Taxonomy scientific names only. A host written under an
  earlier name (for example Firmicutes) is not resolved to a domain, so an unclassified record whose only
  evidence is such a host has no bacterial-virus basis and stays in `all/` only.
- When the records merged into one genome disagree on the class, the genome takes the class given by more source
  databases, then the one that also gives a family, then the usual source order
  ({s['checks'].get('class conflict among merged records', 0):,} genomes; both values are kept in `metadata` as `taxonomy_conflict`).
- `class` uses the current name: records that a source labels Malgrandaviricetes are written as Microviricetes
  (the source's own lineage text is kept in `taxonomy`). Ranks below class are as each source gives them, so
  earlier names (order Petitvirales, family Microviridae) and current ones appear side by side.

## Condition-based download
```
pip install duckdb
python opg_export.py --release <this folder or hf://datasets/...> \\
    --where "class = 'Microviricetes' AND length <= 10000" --out microviricetes_10k
```
Writes `sequences.fasta.gz`, `metadata.tsv` and `manifest.json` (release, condition, count, SHA-256).
"""


COLUMNS = """column\ttable\tdescription
opg_id\tcomplete/genomes, all/*\tOpenPhageome genome ID; stable across releases
accession\tcomplete/genomes, all/records\tsource accession (genomes: the representative record)
source\tcomplete/genomes, all/records\tsource database (NCBI, PhageScope, MGV, GPD, OpenGenome2)
length\tall\tsequence length (bp)
gc\tall\tGC content (%)
n_non_acgt\tall/records, all/sequences\tnumber of characters other than A/C/G/T
complete\tall/records, all/sequences\tyes if the source's completeness annotation meets the v0.1 rule (README)
complete_rule\tcomplete/genomes, all/records\twhich rule was met (or why not)
phage_basis\tcomplete/genomes, all/*\twhy the genome is treated as a bacterial virus: source / taxonomy / host
in_complete_set\tall/records, all/sequences\tyes if the sequence is in the complete set
not_in_set_reason\tall/sequences\tnot complete / non-ACGT / no bacterial-virus basis
genome_role\tall/records\trepresentative / identical sequence / 99% identity (mmseqs2) / circular rotation (minimap2) / not in complete set / excluded
baltimore\tcomplete/genomes\tBaltimore group, e.g. Group I (dsDNA)
baltimore_basis\tcomplete/genomes\tgenome_type (molecule type reported by the source) or class (inferred from ICTV class)
genome_type\tcomplete/genomes, all/records\tmolecule type as reported by the source
realm..species\tcomplete/genomes, all/records\ttaxonomy ranks (NCBI taxdump for NCBI/PhageScope; source lineage otherwise)
taxonomy_status\tcomplete/genomes, all/records\tassigned (class known) / unverified
isolation_host\tcomplete/genomes, all/records\thost exactly as written in the source record
phage_host\tcomplete/genomes, all/records\tbacterial or archaeal host of the phage
host_genus\tcomplete/genomes\tgenus of the phage host (GTDB suffixes such as _A removed); empty when the source gives the host only above genus
n_host_genera\tcomplete/genomes\tnumber of distinct host genera among the merged records
sample_host\tcomplete/genomes, all/records\teukaryote the sample came from (e.g. Homo sapiens)
host_domain\tcomplete/genomes, all/records\tBacteria / Archaea / Eukaryota / NA
host_method\tcomplete/genomes, all/records\thow the source assigned the host (GenBank host field, iPHoP, CRISPR …)
lab_host\tcomplete/genomes, all/records\tlaboratory host (NCBI)
lifestyle\tcomplete/genomes\tPhageScope lifestyle annotation
isolation_source, geo_location, collection_date, release_date\tcomplete/genomes, all/records\tas reported by the source
n_sequences\tcomplete/genomes\tdistinct sequences merged into the genome
n_records\tcomplete/genomes\tsource accessions merged into the genome
sources\tcomplete/genomes, all/sequences\tsources that contain the genome
metadata\tcomplete/genomes\tJSON: record each filled value came from, duplicate counts
seq_key\tall\tsequence key: SHA-256 of the lexicographically smaller strand (first 31 hex)
status, removed_step, removed_reason\tall/records\tcuration outcome
source_completeness, source_completeness_method, source_quality\tall/records\tcompleteness values as reported by the source
source_extra\tall/records\tJSON: remaining source-specific fields
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", type=Path, default=Path("."), help="step2…step5가 있는 곳")
    ap.add_argument("--version", default="v0.1")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    ap.add_argument("--data-license", default="CC-BY-4.0", help="OpenPhageome이 만든 부분의 라이선스")
    ap.add_argument("--hf-repo", default="CSBL-at-Korea-University/OpenPhageome", help="HF dataset repo (dataset card 링크용)")
    ap.add_argument("--docs-only", action="store_true",
                    help="표·서열은 그대로 두고 문서만 다시 쓴다 (출처·인용 문구만 바뀌었을 때). 이미 있는 summary.json을 읽는다")
    a = ap.parse_args()
    R = a.root
    a.out.mkdir(parents=True, exist_ok=True)
    if a.docs_only:
        write_docs(a, json.loads((a.out / "summary.json").read_text()))
        print(f"docs rewritten in {a.out}: README.md, LICENSE.md, SOURCES.tsv, hf_dataset_card.md")
        return

    records, by_key, renamed, useq, clus, gen5, criteria = load_records(R)
    genomes, stats = build_genomes(by_key, useq, clus, gen5)
    pq_ok = write_tables(R, a.out, a.threads, records, genomes, useq, clus, gen5)
    summary = write_summary(a, R, records, genomes, useq, renamed, stats, criteria, pq_ok)
    write_docs(a, summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
