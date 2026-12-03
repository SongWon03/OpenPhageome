#!/usr/bin/env python3
"""
step3_merge.py -- STEP 3 병합 + 완전 중복 제거 + ACGT 외 문자 제거

입력  step2/<source>.ledger.tsv, step2/<source>.fasta.gz   (step2가 끝난 소스 전부)
출력  step3/members.tsv        받은 accession 전부 1행씩: 최종 상태와 서열 키
      step3/unique.fasta.gz    고유 서열만. header = seq_key  (CheckV·clustering 입력)
      step3/summary.json

seq_key = "s" + SHA-256(min(서열, 역상보))[:31]
  - 양 strand 중복을 같은 키로 묶는다. (rotation만 다른 원형 중복은 step5에서)
  - header를 accession이 아니라 seq_key로 두므로, 대표 accession이 나중에 바뀌어도
    step4 CheckV 결과를 그대로 다시 쓸 수 있다.
판정 (members.removed_reason, 앞 step의 사유는 그대로 유지)
  exact      같은 seq_key의 대표가 아닌 accession. rep_accession이 대표를 가리킴
  non_acgt   서열에 A/C/G/T 외 문자가 있음 (같은 키의 accession 전부)
대표 accession (exact 묶음 안)
  NCBI RefSeq > NCBI GenBank > 그 외 소스 (SOURCE_ORDER 순) > accession 사전순
"""
import argparse
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import THREADS, FastaWriter, read_fasta, read_tsv, write_json, write_tsv  # noqa: E402

SOURCE_ORDER = ["ncbi", "phagescope", "mgv", "gpd", "opengenome2"]
MEMBER_COLS = ["accession", "source", "sub_source", "status", "removed_reason", "removed_step",
               "seq_key", "rep_accession", "length", "taxonomy_status"]
_RC = str.maketrans("ACGT", "TGCA")
_NON_ACGT = re.compile(r"[^ACGT]")


def seq_key(seq):
    rc = seq.translate(_RC)[::-1]
    return "s" + hashlib.sha256(min(seq, rc).encode()).hexdigest()[:31]


def rep_rank(row, src_idx):
    refseq = 0 if row["source"] == "NCBI" and row["accession"].startswith(("NC_", "AC_")) else 1
    return (src_idx, refseq, row["accession"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--step2", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    sources = [s for s in SOURCE_ORDER if (a.step2 / f"{s}.ledger.tsv").exists()]
    if not sources:
        sys.exit("step2 결과가 없습니다")

    members, by_acc = [], {}
    for s in sources:
        for r in read_tsv(a.step2 / f"{s}.ledger.tsv"):
            m = {c: r.get(c, "") for c in MEMBER_COLS}
            m["removed_step"] = "step2" if r["status"] == "removed" else ""
            key = (r["source"], r["accession"])
            if key in by_acc:
                sys.exit(f"대장에 같은 accession이 두 번: {key}")
            by_acc[key] = m; members.append(m)

    # 서열 스트리밍: kept 서열마다 키 계산. 고유 키의 서열만 디스크에 한 번 쓴다.
    stats, key_members, key_bad = Counter(), defaultdict(list), {}
    tmp = a.out / "unique.candidates.fasta.gz"
    with FastaWriter(tmp, a.threads) as fw:
        for i, s in enumerate(sources):
            src_name = next(iter(read_tsv(a.step2 / f"{s}.ledger.tsv")))["source"]
            for acc, seq in read_fasta(a.step2 / f"{s}.fasta.gz"):
                m = by_acc.get((src_name, acc))
                if m is None or m["status"] != "kept":
                    sys.exit(f"fasta에 있으나 대장에서 kept가 아님: {s} {acc}")
                seq = seq.upper()
                k = seq_key(seq)
                m["seq_key"] = k
                if k not in key_members:
                    bad = bool(_NON_ACGT.search(seq))
                    key_bad[k] = bad
                    if not bad:
                        fw.write(k, seq)
                key_members[k].append((m, i))
                stats["kept sequences read"] += 1

    # 판정: non_acgt -> exact
    for k, ms in key_members.items():
        if key_bad[k]:
            for m, _ in ms:
                m.update(status="removed", removed_reason="non_acgt", removed_step="step3")
            stats["non_acgt keys"] += 1
            continue
        ms.sort(key=lambda x: rep_rank(x[0], x[1]))
        rep = ms[0][0]["accession"]
        for j, (m, _) in enumerate(ms):
            m["rep_accession"] = rep
            if j:
                m.update(status="removed", removed_reason="exact", removed_step="step3")
        if len(ms) > 1:
            stats["exact groups"] += 1
            if len({x[0]["source"] for x in ms}) > 1:
                stats["exact groups spanning sources"] += 1

    # 고유 서열 FASTA: 후보에서 그대로 (non_acgt는 이미 빠짐)
    tmp.replace(a.out / "unique.fasta.gz")
    write_tsv(a.out / "members.tsv", members, MEMBER_COLS)

    # 검사: 모든 accession이 정확히 하나의 상태를 가짐 / kept 수 = 고유 서열 수
    status = Counter((m["status"], m["removed_reason"] or "-") for m in members)
    n_unique = sum(1 for m in members if m["status"] == "kept")
    n_written = sum(1 for k, b in key_bad.items() if not b)
    assert n_unique == n_written, (n_unique, n_written)
    assert all(m["status"] == "removed" or m["seq_key"] for m in members), "kept인데 seq_key 없음"

    summary = {"sources": sources, "accessions": len(members), "unique_sequences": n_written,
               "status": {f"{s}:{r}": n for (s, r), n in sorted(status.items())},
               "kept_by_source": dict(Counter(m["source"] for m in members if m["status"] == "kept")),
               "checks": dict(stats)}
    write_json(a.out / "summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
