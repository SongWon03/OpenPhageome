#!/usr/bin/env python3
"""
opg_export.py -- OpenPhageome complete 세트에서 조건에 맞는 genome의 서열과 metadata를 뽑는다.

웹에서 고른 조건(SQL WHERE 문)과 같은 문장을 그대로 넣는다.

  pip install duckdb
  python opg_export.py --release release/v0.1 --where "class = 'Microviricetes'" --out microviricetes
  python opg_export.py --release hf://datasets/<org>/OpenPhageome/v0.1 --where "length <= 10000" --out small

--release  release 폴더 (로컬 경로, https://…, hf://datasets/…). complete/genomes.parquet,
           complete/sequences.parquet 를 읽는다. 원격이면 필요한 부분만 받는다.
--where    complete/genomes 의 칸에 대한 조건 (columns.tsv 참고). 비우면 전체.
출력  <out>/sequences.fasta.gz   header = opg_id
      <out>/metadata.tsv         complete/genomes 의 해당 행
      <out>/manifest.json        release, 조건문, 개수, 총 길이, SHA-256 (같은 release에서 같은 세트를 다시 만들 수 있게)
"""
import argparse
import datetime
import gzip
import hashlib
import json
import sys
from pathlib import Path


def clean(v):
    return "" if v is None else str(v).replace("\t", " ").replace("\n", " ")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", required=True)
    ap.add_argument("--where", default="")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--limit", type=int, default=0, help="개수 확인용: 앞에서 N개만")
    a = ap.parse_args()
    try:
        import duckdb
    except ImportError:
        sys.exit("duckdb가 필요합니다: pip install duckdb")

    rel = a.release.rstrip("/")
    gpath, spath = f"{rel}/complete/genomes.parquet", f"{rel}/complete/sequences.parquet"
    where = f"WHERE {a.where}" if a.where.strip() else ""
    limit = f"LIMIT {a.limit}" if a.limit else ""
    con = duckdb.connect()
    sel = f"SELECT * FROM read_parquet('{gpath}') {where} ORDER BY opg_id {limit}"
    try:
        cur = con.execute(sel)
    except duckdb.Error as e:
        sys.exit(f"조건문 오류: {e}")
    cols = [d[0] for d in cur.description]
    a.out.mkdir(parents=True, exist_ok=True)
    ids = []
    with open(a.out / "metadata.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        while rows := cur.fetchmany(10000):
            for r in rows:
                fh.write("\t".join(clean(v) for v in r) + "\n")
                ids.append(r[0])
    if not ids:
        sys.exit("조건에 맞는 genome이 없습니다")

    con.execute("CREATE TEMP TABLE want(opg_id VARCHAR)")
    con.executemany("INSERT INTO want VALUES (?)", [(i,) for i in ids])
    cur = con.execute(f"SELECT s.opg_id, s.sequence FROM read_parquet('{spath}') s "
                      f"JOIN want USING (opg_id) ORDER BY s.opg_id")
    h, n, bp = hashlib.sha256(), 0, 0
    with gzip.open(a.out / "sequences.fasta.gz", "wt", compresslevel=6) as fo:
        while rows := cur.fetchmany(1000):
            for oid, seq in rows:
                rec = f">{oid}\n{seq}\n"
                fo.write(rec); h.update(rec.encode()); n += 1; bp += len(seq)
    if n != len(ids):
        sys.exit(f"서열 수({n})와 metadata 수({len(ids)})가 다릅니다")

    version = ""
    try:
        version = json.loads(con.execute(f"SELECT content FROM read_text('{rel}/summary.json')").fetchone()[0]).get("version", "")
    except Exception:
        pass
    manifest = {"release": rel, "version": version, "where": a.where, "limit": a.limit,
                "genomes": n, "total_bp": bp, "fasta_sha256 (uncompressed)": h.hexdigest(),
                "created": datetime.datetime.now().isoformat(timespec="seconds"),
                "duckdb": duckdb.__version__}
    (a.out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
