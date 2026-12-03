#!/usr/bin/env python3
"""
step1_ncbi_refresh.py -- STEP 1 보충: 분류를 찾을 수 없는 NCBI 레코드만 현재 상태로 다시 받기

왜: 다운로드 패키지의 virus taxId 중 일부는 NCBI가 이미 지운 종 단위 번호이고(delnodes),
    그 레코드는 lineage에 자기 번호만 있어 부모 계통을 알 수 없다.
    해당 accession만 `datasets summary`로 다시 받으면 현재 lineage(이름)가 나온다.

입력  raw/ncbi_virus/{main,add_rna}/*.zip, raw/ncbi_taxonomy/
출력  raw/ncbi_refresh/refresh.jsonl, accessions.txt, MANIFEST.tsv, SHA256SUMS (읽기 전용)
필요  datasets (예: conda activate ncbi_datasets)
"""
import argparse
import datetime as dt
import hashlib
import io
import json
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import TaxDump, write_tsv  # noqa: E402

BATCHES = {"main": "ncbi_virus_phage_complete.zip", "add_rna": "add.zip"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, required=True, help="raw/ncbi_virus")
    ap.add_argument("--taxdump", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="raw/ncbi_refresh")
    a = ap.parse_args()
    if not shutil.which("datasets"):
        sys.exit("datasets 명령이 없습니다: conda activate ncbi_datasets 후 다시 실행하세요")
    if a.out.exists():
        sys.exit(f"{a.out} 가 이미 있습니다 (다시 받으려면 chmod -R u+w 후 지우기)")

    td = TaxDump(a.taxdump)
    miss = []
    for b, z in BATCHES.items():
        with zipfile.ZipFile(a.raw / b / z) as zf, zf.open("ncbi_dataset/data/data_report.jsonl") as fh:
            for line in io.TextIOWrapper(fh, encoding="utf-8"):
                r = json.loads(line)
                t = (r.get("virus") or {}).get("taxId")
                if t is not None and td.resolve(t) is None:
                    miss.append(r["accession"])
    print(f"taxdump에 없는 virus taxId: {len(miss)}", file=sys.stderr)
    a.out.mkdir(parents=True)
    acc = a.out / "accessions.txt"
    acc.write_text("\n".join(miss) + "\n")
    out = a.out / "refresh.jsonl"
    if miss:
        with open(out, "w") as fh:
            subprocess.run(["datasets", "summary", "virus", "genome", "accession", "--inputfile", str(acc),
                            "--as-json-lines"], stdout=fh, check=True)
    else:
        out.write_text("")
    n = sum(1 for _ in open(out))
    if n != len(miss):
        print(f"[warn] 요청 {len(miss)}개 중 {n}개만 받음", file=sys.stderr)
    now = dt.datetime.now().isoformat(timespec="seconds")
    rows = []
    for f in (acc, out):
        h = hashlib.sha256(f.read_bytes()).hexdigest()
        rows.append({"file": f.name, "bytes": f.stat().st_size, "sha256": h, "retrieved_at": now,
                     "url": "datasets summary virus genome accession",
                     "note": "virus taxId가 taxdump에 없는 레코드의 현재 lineage"})
    write_tsv(a.out / "MANIFEST.tsv", rows, list(rows[0]))
    (a.out / "SHA256SUMS").write_text("".join(f"{r['sha256']}  {r['file']}\n" for r in rows))
    for p in [a.out, *a.out.iterdir()]:
        p.chmod(p.stat().st_mode & ~0o222)
    print(f"{a.out}: {n} records", file=sys.stderr)


if __name__ == "__main__":
    main()
