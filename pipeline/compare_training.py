#!/usr/bin/env python3
"""
compare_training.py -- 학습에 쓴 FASTA와 OpenPhageome release의 조건 세트를 서열 기준으로 비교

  python3 pipeline/compare_training.py --train <학습 FASTA 또는 그 폴더> --release release/v0.1 \
      --where "class = 'Microviricetes' AND length <= 10000" --out compare_training

--train에는 FASTA 파일 여러 개나 폴더를 줄 수 있다. 폴더면 그 아래(하위 폴더 포함)의
.fa .fna .fasta .fas (.gz 포함)를 모두 읽는다 (예: train/val/test를 합쳐서 비교). 숨은 폴더(.ipynb_checkpoints 등)는 건너뛴다.
서열로 맞춘다: 학습 서열을 대문자로 바꾸고 A/C/G/T 외 글자(앞의 tag 등)를 지운 뒤 step3와 같은 seq_key를 만들어
all/sequences에서 찾는다. 그래서 header 형식이나 대표 accession이 달라도 같은 서열이면 맞는다.
seq_key는 양 strand를 같게 보지만 원형 회전은 다르게 본다. 서열로 못 찾으면 header의 accession으로 한 번 더 찾는다.

출력 (화면과 --out 폴더)
  학습 서열 하나하나의 행방
    matched            조건 세트의 genome에 들어 있음 (대표든 묶인 서열이든)
    outside condition  complete 세트에는 있으나 그 genome이 조건 밖 (class가 다르거나, 대표 서열 길이가 조건 밖)
    not complete set   전체 DB에는 있으나 complete 세트에서 빠짐 (사유와 함께)
    same accession     서열은 다르지만 같은 accession의 record가 있음 (회전·버전 차이 등)
    not in DB          서열도 accession도 없음
  조건 세트 genome 하나하나: 학습 서열이 하나도 안 맞으면 DB에만 있는 genome
  training_seqs.tsv, db_only.tsv
"""
import argparse
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import read_fasta, write_tsv  # noqa: E402
from step3_merge import seq_key  # noqa: E402


FASTA_EXT = (".fa", ".fna", ".fasta", ".fas")


def fasta_files(paths):
    out = []
    for p in paths:
        if p.is_dir():
            # 숨은 폴더·파일(.ipynb_checkpoints 등 자동 저장 사본)은 건너뛴다
            out += sorted(f for f in p.rglob("*") if f.is_file() and f.name.lower().removesuffix(".gz").endswith(FASTA_EXT)
                          and not any(part.startswith(".") for part in f.relative_to(p).parts))
        elif p.is_file():
            out.append(p)
        else:
            sys.exit(f"없는 경로: {p}")
    if not out:
        sys.exit(f"FASTA 파일을 찾지 못했습니다 ({', '.join(FASTA_EXT)}, .gz 포함): {' '.join(map(str, paths))}")
    return out


def acc_key(header):
    v = (header or "").strip().split()[0] if (header or "").strip() else ""
    v = v.rsplit(":", 1)[-1]
    return re.sub(r"\.\d+$", "", v).lower()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--train", type=Path, nargs="+", required=True, help="학습에 쓴 FASTA 파일(여러 개 가능) 또는 그 폴더")
    ap.add_argument("--release", type=Path, required=True, help="release/<version>")
    ap.add_argument("--where", required=True, help="complete/genomes에 대한 조건 (웹의 조건문과 같은 문장)")
    ap.add_argument("--out", type=Path, default=Path("compare_training"))
    a = ap.parse_args()
    import duckdb

    con = duckdb.connect()
    R = a.release
    con.execute(f"CREATE TABLE seqs AS SELECT seq_key, opg_id, in_complete_set, not_in_set_reason, genome_role "
                f"FROM '{R}/all/sequences.parquet'")
    con.execute(f"CREATE TABLE g AS SELECT * EXCLUDE (metadata) FROM '{R}/complete/genomes.parquet'")
    con.execute(f"CREATE TABLE sub AS SELECT opg_id FROM g WHERE {a.where}")
    con.execute(f"CREATE TABLE rec AS SELECT acc_key, accession, source, opg_id, genome_role FROM '{R}/all/record_index.parquet'")

    # 학습 서열
    rows, removed, non_acgt_letters, per_file = [], Counter(), 0, []
    files = fasta_files(a.train)
    for f in files:
        n0 = len(rows)
        for header, seq in read_fasta(f):
            up = seq.upper()
            clean = re.sub(r"[^ACGT]", "", up)
            extra = re.sub(r"[ACGT]", "", up)
            if extra:
                removed[extra[:4]] += 1
                non_acgt_letters += sum(ch.isalpha() for ch in extra)
            rows.append((header.split()[0] if header.strip() else "", acc_key(header), seq_key(clean), len(clean)))
        per_file.append((f, len(rows) - n0))
    if not rows:
        sys.exit(f"학습 FASTA에 서열이 없습니다: {' '.join(map(str, files))}")
    con.execute("CREATE TABLE t (header VARCHAR, acc_key VARCHAR, seq_key VARCHAR, length BIGINT)")
    con.executemany("INSERT INTO t VALUES (?, ?, ?, ?)", rows)

    con.execute("""
    CREATE TABLE tr AS
    SELECT t.*, s.opg_id AS s_opg, s.not_in_set_reason, gg.class AS g_class, gg.length AS g_length,
           (s.opg_id IN (SELECT opg_id FROM sub)) AS in_sub,
           (SELECT min(r.opg_id) FROM rec r WHERE r.acc_key = t.acc_key) AS acc_opg,
           (SELECT count(*) FROM rec r WHERE r.acc_key = t.acc_key) AS acc_hits
    FROM t LEFT JOIN seqs s USING (seq_key) LEFT JOIN g gg ON gg.opg_id = s.opg_id""")
    con.execute("""
    CREATE TABLE tr2 AS SELECT *,
      CASE WHEN s_opg IS NULL AND not_in_set_reason IS NULL AND acc_hits = 0 THEN 'not in DB'
           WHEN s_opg IS NULL AND not_in_set_reason IS NULL THEN 'same accession, different sequence'
           WHEN coalesce(s_opg, '') = '' THEN 'not complete set: ' || not_in_set_reason
           WHEN in_sub THEN 'matched'
           ELSE 'outside condition' END AS fate,
      CASE WHEN coalesce(s_opg, '') <> '' AND NOT in_sub THEN 'class=' || coalesce(nullif(g_class, ''), '(none)') ||
                ', genome length ' || CASE WHEN g_length <= 10000 THEN '<=10 kb' ELSE '>10 kb' END ELSE '' END AS detail
    FROM tr""")

    n_t = con.execute("SELECT count(*) FROM t").fetchone()[0]
    n_sub = con.execute("SELECT count(*) FROM sub").fetchone()[0]
    print(f"학습 서열 {n_t:,}  (파일 {len(files)}개)")
    for f, n in per_file:
        print(f"  {n:>8,}  {f}")
    n_uk = con.execute("SELECT count(DISTINCT seq_key) FROM t").fetchone()[0]
    if n_uk < n_t:
        print(f"  같은 서열이 두 번 이상 나옴: 고유 서열 {n_uk:,} (파일 사이나 안에서 {n_t - n_uk:,}개 중복)")
    if removed:
        print(f"  A/C/G/T 외 글자를 지운 서열 {sum(removed.values()):,} (앞부분 예: {dict(removed.most_common(5))});"
              f" 그중 N 같은 염기 문자 {non_acgt_letters:,}자")
    print(f"조건 세트 genome {n_sub:,}  (WHERE {a.where})")
    for label, w in (("length <= 10000 만", "length <= 10000"), ("class = 'Microviricetes' 만", "class = 'Microviricetes'")):
        print(f"  참고: {label}: {con.execute(f'SELECT count(*) FROM g WHERE {w}').fetchone()[0]:,}")

    print("\n== 학습 서열의 행방")
    for fate, n in con.execute("SELECT fate, count(*) FROM tr2 GROUP BY 1 ORDER BY 2 DESC").fetchall():
        print(f"  {n:>8,}  {fate}")
    out = con.execute("SELECT detail, count(*) FROM tr2 WHERE fate = 'outside condition' GROUP BY 1 ORDER BY 2 DESC").fetchall()
    for d, n in out:
        print(f"  {'':>8}    outside condition: {n:,}  {d}")
    dup = con.execute("SELECT count(*), sum(k) FROM (SELECT s_opg, count(*) k FROM tr2 WHERE fate = 'matched' "
                      "GROUP BY 1 HAVING count(*) > 1)").fetchone()
    m_gen = con.execute("SELECT count(DISTINCT s_opg) FROM tr2 WHERE fate = 'matched'").fetchone()[0]
    print(f"\n== genome 단위\n  학습 서열이 들어간 조건 세트 genome {m_gen:,}")
    if dup[0]:
        print(f"  그중 학습 서열 2개 이상이 한 genome으로 묶인 것 {dup[0]:,} (학습 서열 {int(dup[1]):,}개): DB 쪽 중복 제거가 더 묶음")

    con.execute("""
    CREATE TABLE dbo AS
    SELECT g.opg_id, g.accession, g.source, g.sources, g.length, g.class, g.family, g.n_sequences, g.n_records,
           EXISTS (SELECT 1 FROM rec r JOIN t ON t.acc_key = r.acc_key WHERE r.opg_id = g.opg_id) AS same_accession_in_training
    FROM g WHERE g.opg_id IN (SELECT opg_id FROM sub)
      AND g.opg_id NOT IN (SELECT s_opg FROM tr2 WHERE fate = 'matched')""")
    n_dbo = con.execute("SELECT count(*) FROM dbo").fetchone()[0]
    print(f"  학습 서열이 하나도 안 맞은 조건 세트 genome (DB에만 있음) {n_dbo:,}")
    for same, n in con.execute("SELECT same_accession_in_training, count(*) FROM dbo GROUP BY 1 ORDER BY 1").fetchall():
        print(f"    {n:>8,}  {'학습 FASTA에 같은 accession이 있음 (서열만 다름)' if same else '학습 FASTA에 서열도 accession도 없음'}")
    print("    대표 소스별:", dict(con.execute("SELECT source, count(*) FROM dbo GROUP BY 1 ORDER BY 2 DESC").fetchall()))
    print("    소스 조합 상위:", dict(con.execute("SELECT sources, count(*) FROM dbo GROUP BY 1 ORDER BY 2 DESC LIMIT 6").fetchall()))
    print(f"\n  확인: {m_gen:,} (학습과 겹침) + {n_dbo:,} (DB에만) = {m_gen + n_dbo:,} = 조건 세트 {n_sub:,}")

    a.out.mkdir(parents=True, exist_ok=True)
    cols = ["header", "acc_key", "seq_key", "length", "fate", "detail", "s_opg", "not_in_set_reason", "acc_opg"]
    write_tsv(a.out / "training_seqs.tsv", (dict(zip(cols, r)) for r in con.execute(f"SELECT {', '.join(cols)} FROM tr2 ORDER BY fate, header").fetchall()), cols)
    dcols = ["opg_id", "accession", "source", "sources", "length", "class", "family", "n_sequences", "n_records", "same_accession_in_training"]
    write_tsv(a.out / "db_only.tsv", (dict(zip(dcols, r)) for r in con.execute(f"SELECT {', '.join(dcols)} FROM dbo ORDER BY source, opg_id").fetchall()), dcols)
    print(f"\n  자세한 목록: {a.out}/training_seqs.tsv, {a.out}/db_only.tsv")


if __name__ == "__main__":
    main()
