#!/usr/bin/env python3
"""
step5_cluster.py -- STEP 5 complete 세트의 99% 묶기 + 원형 회전 중복 + opg ID

입력  step4/complete_set.fasta.gz             complete 세트 서열 (complete, ACGT만, 세균 바이러스 근거; header = seq_key)
      step4/unique_complete.tsv, step3/unique.tsv
      registry/opg_ids.tsv                    지난 릴리스에서 준 ID (없으면 새로 시작). 이 파일은 지우지 않는다.
출력  step5/clusters.tsv       complete 세트 서열 1행씩: opg_id, 역할 (representative / 99% identity / circular rotation),
                               linked_to = 이 서열을 묶음에 연결한 서열 (mmseqs 묶음의 기준 서열 또는 회전 상대)
      step5/rotation_pairs.tsv minimap2로 찾은 회전 쌍 (identity, coverage)
      step5/genomes.tsv        opg_id 1행씩: 대표 seq_key, 묶인 서열 수, 길이
      step5/genomes.fasta.gz   대표 서열 (header = opg_id)
      step5/summary.json

complete 세트만 묶는 이유: 기존 학습 데이터와 같은 대상이고, 긴 불완전 contig가 MMseqs2 묶음의 중심이 되어
서로 다른 complete genome을 한 묶음으로 끌어들이는 일을 막는다. 전체 DB는 완전히 같은 서열만 묶는다 (step3).

1) MMseqs2 easy-linclust (기존 학습 데이터와 같은 값)
     --min-seq-id 0.99 -c 0.99 --cov-mode 1   : 짧은 쪽(member)이 99% 이상 덮이고 99% 이상 같으면 같은 묶음
     --max-seq-len은 가장 긴 서열 길이에 맞춘다 (200 kb 상한 없음)
2) 원형 회전 중복: minimap2로 서열을 두 번 이어 붙인 표적(seq+seq)에 정렬
     (query와 표적 모두 1)의 묶음마다 서열 하나)
     -x asm5 -c -N 50 --secondary=yes
     같다고 보는 조건: identity >= 0.99, query coverage >= 0.99, 두 서열 길이 차 <= 1% (양방향)
       (기존 노트북은 길이 차를 한쪽만 봐서 긴 genome 안에 든 짧은 조각도 지웠다. 여기서는 길이가 거의 같은 것만)
3) 1)과 2)의 연결을 합쳐(union-find) 한 묶음 = 한 genome = 한 opg ID
   대표 서열: NCBI RefSeq > NCBI GenBank > 길이 긴 것 > seq_key 사전순
   MMseqs2 결과는 step5/mmseqs/에 남겨 두고, 입력 서열 집합·값이 같으면 다시 쓴다
4) opg ID: 묶음 안 서열 중 예전에 ID를 받은 것이 있으면 그 ID를 다시 씀 (가장 작은 번호).
   없으면 마지막 번호 + 1. registry에는 seq_key → opg_id를 덧붙이기만 한다.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import THREADS, FastaWriter, read_fasta, read_tsv, write_json, write_tsv  # noqa: E402

REG_COLS = ["seq_key", "opg_id", "first_release"]


class UF:
    def __init__(self, keys):
        self.p = {k: k for k in keys}

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def run(cmd, log):
    print("+ " + " ".join(map(str, cmd)), file=sys.stderr)
    with open(log, "a") as lf:
        subprocess.run(list(map(str, cmd)), check=True, stdout=lf, stderr=lf)


def mmseqs_clusters(a, max_len, keys):
    """MMseqs2 묶음. 고유 서열 집합과 값이 지난번과 같으면 지난 결과를 다시 쓴다
    (앞 단계 기준이 바뀌어도 입력 서열이 같으면 몇 시간짜리 계산을 반복하지 않도록)."""
    import hashlib
    d = a.out / "mmseqs"
    clu, pfile = d / "clu_cluster.tsv", d / "params.json"
    params = {"min_seq_id": a.min_seq_id, "cov": a.cov, "cov_mode": a.cov_mode,
              "max_seq_len": max(65536, max_len + 1),
              "seq_keys_sha256": hashlib.sha256("\n".join(sorted(keys)).encode()).hexdigest()}
    if clu.exists():
        old = json.loads(pfile.read_text()) if pfile.exists() else None
        pairs = read_clu(clu)
        same_keys = {m for _, m in pairs} == set(keys)
        if (old == params) or (old is None and same_keys
                               and clu.stat().st_mtime > a.fasta.stat().st_mtime):
            print(f"mmseqs: 지난 결과 재사용 ({clu})", file=sys.stderr)
            pfile.write_text(json.dumps(params, indent=1))
            return pairs, True
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    run([a.mmseqs, "easy-linclust", a.fasta, d / "clu", d / "tmp",
         "--min-seq-id", a.min_seq_id, "-c", a.cov, "--cov-mode", a.cov_mode, "--dbtype", 2,
         "--max-seq-len", max(65536, max_len + 1), "--threads", a.threads], a.out / "mmseqs.log")
    pairs = read_clu(clu)
    shutil.rmtree(d / "tmp", ignore_errors=True)
    for f in ("clu_all_seqs.fasta", "clu_rep_seq.fasta"):
        (d / f).unlink(missing_ok=True)
    pfile.write_text(json.dumps(params, indent=1))
    return pairs, False


def read_clu(path):
    pairs = []
    with open(path) as fh:
        for line in fh:
            rep, mem = line.rstrip("\n").split("\t")[:2]
            pairs.append((rep.split()[0], mem.split()[0]))
    return pairs


def rotation_edges(a, qkeys, tkeys):
    """query(qkeys)가 표적(tkeys, 두 번 이어 붙임)의 회전과 같은 쌍. 길이가 거의 같은 것만."""
    d = a.out / "rotation"
    d.mkdir(parents=True, exist_ok=True)
    q, t = d / "query.fa", d / "target_doubled.fa"
    n = 0
    with open(q, "w") as fq, open(t, "w") as ft:
        for k, seq in read_fasta(a.fasta):
            if k in qkeys:
                fq.write(f">{k}\n{seq}\n")
            if k in tkeys:
                ft.write(f">{k}\n{seq}{seq}\n"); n += 1
    edges, stats = [], Counter()
    if n < 1 or len(qkeys) < 2:
        return edges, stats
    cmd = [a.minimap2, "-c", "-x", "asm5", "-t", a.threads, "-I", a.mm2_index_size, "-N", 50,
           "--secondary=yes", t, q]
    print("+ " + " ".join(map(str, cmd)), file=sys.stderr)
    with open(a.out / "minimap2.log", "w") as lf:
        p = subprocess.Popen(list(map(str, cmd)), stdout=subprocess.PIPE, stderr=lf, text=True)
        seen = set()
        for line in p.stdout:
            f = line.split("\t", 12)
            qn, ql, qs, qe, tn, tl = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[6]) // 2
            if qn == tn:
                continue
            stats["alignments"] += 1
            ident = int(f[9]) / int(f[10])
            qcov = (qe - qs) / ql
            if ident < a.rot_id or qcov < a.rot_cov:
                continue
            if abs(ql - tl) > a.rot_len_tol * max(ql, tl):
                stats["passed id/cov but length differs > tol (not merged)"] += 1
                continue
            pair = tuple(sorted((qn, tn)))
            if pair not in seen:
                seen.add(pair); edges.append((qn, tn, round(ident, 5), round(qcov, 5)))
        if p.wait() != 0:
            sys.exit("minimap2 실패: step5/minimap2.log 확인")
    stats["rotation pairs"] = len(edges)
    if not a.keep_tmp:
        q.unlink(); t.unlink()
    return edges, stats


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--step3", type=Path, required=True)
    ap.add_argument("--step4", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--registry", type=Path, required=True)
    ap.add_argument("--release", default="v0.1")
    ap.add_argument("--threads", type=int, default=THREADS)
    ap.add_argument("--mmseqs", default=os.environ.get("MMSEQS", "mmseqs"))
    ap.add_argument("--minimap2", default=os.environ.get("MINIMAP2", "minimap2"))
    ap.add_argument("--min-seq-id", type=float, default=0.99)
    ap.add_argument("--cov", type=float, default=0.99)
    ap.add_argument("--cov-mode", type=int, default=1)
    ap.add_argument("--rot-id", type=float, default=0.99)
    ap.add_argument("--rot-cov", type=float, default=0.99)
    ap.add_argument("--rot-len-tol", type=float, default=0.01)
    ap.add_argument("--mm2-index-size", default="8G")
    ap.add_argument("--keep-tmp", action="store_true")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "minimap2.log").unlink(missing_ok=True)
    a.fasta = a.step4 / "complete_set.fasta.gz"

    in_set = {u["seq_key"] for u in read_tsv(a.step4 / "unique_complete.tsv") if u["in_complete_set"] == "yes"}
    info = {u["seq_key"]: u for u in read_tsv(a.step3 / "unique.tsv") if u["seq_key"] in in_set}
    assert set(info) == in_set, "step3과 step4의 고유 서열이 다름"
    max_len = max(int(u["length"]) for u in info.values())

    def rank(k):
        u = info[k]
        ncbi = "NCBI" in u["sources"].split(";")
        refseq = u["rep_source"] == "NCBI" and u["rep_accession"].startswith(("NC_", "AC_"))
        return (not refseq, not ncbi, -int(u["length"]), k)

    # 1) MMseqs2
    pairs, mm_reused = mmseqs_clusters(a, max_len, info.keys())
    mm_rep = {m: r for r, m in pairs}
    assert set(mm_rep) == set(info), "mmseqs 결과에 빠진 서열이 있음"
    uf = UF(info)
    for r, m in pairs:
        uf.union(r, m)
    mm_reps = set(mm_rep.values())

    # 2) 회전
    # mmseqs 묶음마다 하나 (rank가 가장 앞선 서열)를 query와 표적으로
    mm_members = defaultdict(list)
    for m, r in mm_rep.items():
        mm_members[r].append(m)
    anchor = {r: min(ms, key=rank) for r, ms in mm_members.items()}
    rot_q = set(anchor.values())
    edges, rstats = rotation_edges(a, rot_q, rot_q)
    rot_linked = {}
    for x, y, _, _ in edges:
        uf.union(x, y)
        rot_linked.setdefault(x, y); rot_linked.setdefault(y, x)
    write_tsv(a.out / "rotation_pairs.tsv",
              [dict(zip(["seq_key_a", "seq_key_b", "identity", "coverage"], e)) for e in edges],
              ["seq_key_a", "seq_key_b", "identity", "coverage"])

    # 3) 묶음 + 대표
    groups = defaultdict(list)
    for k in info:
        groups[uf.find(k)].append(k)

    clusters = []
    for ks in groups.values():
        ks.sort(key=rank)
        clusters.append(ks)
    # 새 ID 순서: NCBI 대표 먼저, 대표 accession 순 (재실행해도 같은 순서)
    clusters.sort(key=lambda ks: (info[ks[0]]["rep_source"] != "NCBI", info[ks[0]]["rep_accession"], ks[0]))

    # 4) opg ID
    reg = {r["seq_key"]: r for r in read_tsv(a.registry)} if a.registry.exists() else {}
    last = max((int(r["opg_id"].split("_")[1]) for r in reg.values()), default=0)
    used, new_reg, ids = set(), [], {}
    stats = Counter()
    for ks in clusters:
        old = sorted({reg[k]["opg_id"] for k in ks if k in reg} - used)
        if old:
            oid = old[0]; stats["opg ids reused"] += 1
        else:
            last += 1; oid = f"opg_{last:08d}"; stats["opg ids new"] += 1
        used.add(oid)
        for k in ks:
            ids[k] = oid
            if k not in reg:
                new_reg.append({"seq_key": k, "opg_id": oid, "first_release": a.release})

    rows, genomes = [], []
    for ks in clusters:
        rep = ks[0]
        mm_of_rep = mm_rep[rep]
        for k in ks:
            if k == rep:
                role, via = "representative", ""
            elif mm_rep[k] != mm_of_rep and k in rot_linked:
                role, via = "circular rotation (minimap2)", rot_linked[k]
            else:
                via = anchor[mm_rep[k]] if anchor[mm_rep[k]] != k else mm_rep[k]
                role = "99% identity (mmseqs2)"
            rows.append({"seq_key": k, "opg_id": ids[k], "role": role, "linked_to": via,
                         "length": info[k]["length"]})
            stats[f"role: {role}"] += 1
        genomes.append({"opg_id": ids[rep], "rep_seq_key": rep, "n_sequences": len(ks),
                        "length": info[rep]["length"]})
    genomes.sort(key=lambda g: g["opg_id"])

    write_tsv(a.out / "clusters.tsv", rows, ["seq_key", "opg_id", "role", "linked_to", "length"])
    write_tsv(a.out / "genomes.tsv", genomes, ["opg_id", "rep_seq_key", "n_sequences", "length"])

    rep_id = {g["rep_seq_key"]: g["opg_id"] for g in genomes}
    n = 0
    with FastaWriter(a.out / "genomes.fasta.gz", a.threads) as fw:      # unique.fasta 순서 그대로 (메모리 절약)
        for k, seq in read_fasta(a.fasta):
            if k in rep_id:
                fw.write(rep_id[k], seq); n += 1
    assert n == len(genomes), (n, len(genomes))

    # registry: 덧붙이기만 (임시 파일 → 이름 바꾸기)
    a.registry.parent.mkdir(parents=True, exist_ok=True)
    tmp = a.registry.with_suffix(".tsv.part")
    write_tsv(tmp, list(reg.values()) + new_reg, REG_COLS)
    tmp.replace(a.registry)

    summary = {
        "complete_set_sequences": len(info), "mmseqs_clusters": len(mm_reps), "mmseqs_reused": mm_reused, "genomes (opg ids)": len(genomes),
        "genomes_with_>1_sequence": sum(g["n_sequences"] > 1 for g in genomes),
        "rotation_checked_sequences": len(rot_q), "rotation": dict(rstats),
        "params": {"mmseqs": f"easy-linclust --min-seq-id {a.min_seq_id} -c {a.cov} --cov-mode {a.cov_mode} "
                             f"--max-seq-len {max(65536, max_len + 1)}",
                   "minimap2": f"-c -x asm5 -N 50 --secondary=yes, doubled target; identity >= {a.rot_id}, "
                               f"coverage >= {a.rot_cov}, length difference <= {a.rot_len_tol:.0%}"},
        "registry": {"path": str(a.registry), "entries_before": len(reg), "entries_added": len(new_reg)},
        "checks": dict(stats),
    }
    assert sum(g["n_sequences"] for g in genomes) == len(info)
    write_json(a.out / "summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
