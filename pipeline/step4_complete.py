#!/usr/bin/env python3
"""
step4_complete.py -- STEP 4 complete 판정 + complete 세트(웹·학습용) 판정

CheckV·geNomad를 다시 돌리지 않는다. 각 소스가 준 완전성 값에 기존 학습 데이터
(bacteriophage_genome_collection.md) 기준을 그대로 적용한다.

입력  step2/<source>.ledger.tsv, step3/members.tsv, step3/unique.tsv, step3/unique.fasta.gz
출력  step4/records_complete.tsv   accession 1행씩: complete, complete_rule, phage_basis
      step4/unique_complete.tsv    고유 서열 1행씩: complete, phage_basis, n_non_acgt, in_complete_set, 빠진 사유
      step4/complete_set.fasta.gz  complete 세트 서열 (header = seq_key) → step5 입력
      step4/criteria.json, step4/summary.json

A. complete (record 단위, md 기준)
  NCBI         Nuc_Completeness = complete
  OpenGenome2  completeness_method DTR 또는 ITR (신뢰도 무관) 이고 quality = Complete
               또는 AAI-based (high-confidence) 이고 completeness >= 99
               (HMM-based, 신뢰도 표기 없는 AAI-based, NCBI import는 complete 아님)
  MGV          checkv_quality = Complete 이고 completeness >= 90
  (경계값은 실제 학습 데이터(merged_v3)와 같게 '이상': AAI 99.0 36건, MGV 90 8건이 기존 데이터에 있었음)
  GPD          checkV_termini DTR 또는 ITR 이고 checkV_completion > 90
  PhageScope   Completeness = Complete
B. 세균 바이러스 근거 phage_basis (record 단위, 하나라도 맞으면)
  source    phage만 모은 소스: NCBI (phage 분류군으로 받음), GPD (gut phage database)
  taxonomy  분류가 세균 바이러스 계통 (common.lineage_reason) — host를 몰라도 됨
            PhageScope가 붙인 family 이름이 NCBI에 없을 때도 (예: IGVD의 Madsviridae, Jeppeviridae): PhageScope는
            phage 데이터베이스이고, 기존 학습 데이터도 이 이름들을 포함했음
  host      분류가 없고 host가 Bacteria
  (없음)    분류가 없고 host도 모름 (class 없이 realm Riboviria만 있는 것도 분류 없음과 같게: host Bacteria면 host)
            세균 바이러스가 아닌 family (virophage Lavidaviridae, viroid Pospiviroidae·Avsunviroidae)는 host와 무관하게 없음
C. 고유 서열 판정 (같은 서열의 record를 모아서)
  complete        record 중 하나라도 complete
  phage_basis     record 중 하나라도 근거가 있으면 (source > taxonomy > host 순으로 대표값)
  in_complete_set complete 이고 ACGT만 (n_non_acgt = 0) 이고 근거가 있음
"""
import argparse
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import THREADS, FastaWriter, lineage_reason, read_fasta, read_tsv, write_json, write_tsv  # noqa: E402

CRITERIA = {
    "NCBI": "Nuc_Completeness = complete (submitter-declared complete genome)",
    "OpenGenome2": "MetaVR completeness_method = DTR or ITR (any confidence) and quality = Complete; "
                   "or completeness_method = AAI-based (high-confidence) and completeness >= 99. "
                   "HMM-based, AAI-based without a confidence label and NCBI import are not complete",
    "MGV": "CheckV quality = Complete and CheckV completeness >= 90",
    "GPD": "CheckV termini = DTR or ITR and CheckV completion > 90",
    "PhageScope": "PhageScope Completeness = Complete",
}
PHAGE_BASIS = {
    "source": "phage-only source: NCBI Virus downloaded by bacteriophage taxa, or GPD (Gut Phage Database)",
    "taxonomy": "taxonomy is a bacterial-virus lineage (host may be unknown), or a phage family name assigned by "
                "PhageScope that is not in NCBI Taxonomy (e.g. IGVD families such as Madsviridae)",
    "host": "no taxonomy (or realm Riboviria only), but the host is Bacteria",
}
# 세균 바이러스가 아닌 family: 분류 칸이 비어 있어도 host 예측으로 들어오지 않게 (OG2 Pospiviroidae, PhageScope Lavidaviridae)
NOT_BACTERIAL_FAMILIES = {"Lavidaviridae": "virophage", "Pospiviroidae": "viroid", "Avsunviroidae": "viroid"}
# 기존 학습 데이터 merged_v3/phage_all.metadata.tsv의 소스별 행 수 (md 표의 MGV 19,288은 병합 전 숫자)
MD_COUNTS = {"NCBI": 38539, "OpenGenome2": 66661, "MGV": 19129, "GPD": 9585, "PhageScope": 35829}
STEP2_SOURCES = ["ncbi", "opengenome2", "mgv", "gpd", "phagescope"]
BASIS_ORDER = ["source", "taxonomy", "host"]


def norm(v):
    return (v or "").strip().casefold()


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def judge(r):
    """(complete: bool, 맞은 기준 또는 안 맞은 이유)."""
    src = r["source"]
    comp, meth, qual = r["source_completeness"], r["source_completeness_method"], r["source_quality"]
    c = num(comp)
    if src == "NCBI":
        ok = norm(comp) == "complete"
        return ok, "Nuc_Completeness=complete" if ok else f"Nuc_Completeness={comp or 'NA'}"
    if src == "OpenGenome2":
        m = norm(meth)
        if m.startswith(("dtr", "itr")):
            if norm(qual) == "complete":
                return True, f"{meth} + quality Complete"
            return False, f"{meth} but quality={qual or 'NA'}"
        if m == "aai-based (high-confidence)":
            if c is not None and c >= 99:
                return True, "AAI-based (high-confidence) >= 99"
            return False, f"AAI-based (high-confidence) {comp or 'NA'} < 99"
        return False, f"method={meth or 'NA'}"
    if src == "MGV":
        if norm(qual) != "complete":
            return False, f"CheckV quality={qual or 'NA'}"
        if c is not None and c >= 90:
            return True, "CheckV Complete, completeness >= 90"
        return False, f"CheckV Complete but completeness={comp or 'NA'}"
    if src == "GPD":
        t = norm(meth)
        if "dtr" not in t and "itr" not in t:
            return False, f"termini={meth or 'NA'}"
        if c is not None and c > 90:
            return True, f"{meth} + completion > 90"
        return False, f"{meth} but completion={comp or 'NA'}"
    if src == "PhageScope":
        ok = norm(qual) == "complete"
        return ok, "Completeness=Complete" if ok else f"Completeness={qual or 'NA'}"
    return False, f"unknown source {src}"


def _resolved_by(r):
    try:
        return json.loads(r.get("source_extra") or "{}").get("taxonomy_resolved_by", "")
    except json.JSONDecodeError:
        return ""


def phage_basis(r):
    cls, order, fam = r.get("class", ""), r.get("order", ""), r.get("family", "")
    tax = r.get("taxonomy", "") or ""
    if fam in NOT_BACTERIAL_FAMILIES or any(f in tax for f in NOT_BACTERIAL_FAMILIES):
        return ""
    if r["source"] in ("NCBI", "GPD"):
        return "source"
    if lineage_reason(cls, order, fam) is None:
        return "taxonomy"
    if r["source"] == "PhageScope" and tax and _resolved_by(r) == "unresolved":
        return "taxonomy"                            # PhageScope가 붙인 phage family 이름 (NCBI에 없음)
    if r.get("host_domain") == "Bacteria":
        return "host"
    return ""


def bucket(r):
    src = r["source"]
    c = num(r["source_completeness"])
    cb = "NA" if c is None else (">99" if c > 99 else ">90" if c > 90 else ">=50" if c >= 50 else "<50")
    if src == "NCBI":
        return r["source_completeness"] or "NA"
    if src == "PhageScope":
        return r["source_quality"] or "NA"
    return f"{r['source_completeness_method'] or '-'} | {r['source_quality'] or '-'} | {cb}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--step2", type=Path, required=True)
    ap.add_argument("--step3", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    members = {(m["source"], m["accession"]): m for m in read_tsv(a.step3 / "members.tsv")}
    rows, cross = [], defaultdict(Counter)
    key_comp, key_basis = defaultdict(list), defaultdict(set)
    md_like, basis_rec = Counter(), defaultdict(Counter)
    for s in STEP2_SOURCES:
        p = a.step2 / f"{s}.ledger.tsv"
        if not p.exists():
            continue
        for r in read_tsv(p):
            m = members[(r["source"], r["accession"])]
            if r["removed_reason"] == "duplicate_id":
                continue                                  # 서열 없는 중복 id 행
            ok, rule = judge(r)
            pb = phage_basis(r)
            rows.append({"accession": r["accession"], "source": r["source"], "seq_key": m["seq_key"],
                         "status": m["status"], "complete": "yes" if ok else "no", "complete_rule": rule,
                         "phage_basis": pb})
            if not m["seq_key"]:                          # STEP 2에서 제외된 record
                continue
            cross[r["source"]][f"{bucket(r)} -> {'yes' if ok else 'no'}"] += 1
            basis_rec[r["source"]][pb or "none"] += 1
            if ok:
                key_comp[m["seq_key"]].append(f"{r['source']}:{r['accession']}")
                if pb:
                    md_like[r["source"]] += 1             # md 숫자와 같은 조건 (소스별, 중복 제거 전)
            if pb:
                key_basis[m["seq_key"]].add(pb)

    uniq = list(read_tsv(a.step3 / "unique.tsv"))
    out_keys, why_out = [], Counter()
    for u in uniq:
        k = u["seq_key"]
        by = key_comp.get(k, [])
        basis = next((b for b in BASIS_ORDER if b in key_basis.get(k, ())), "")
        reasons = [x for x, bad in (("not complete", not by), ("non-ACGT", int(u["n_non_acgt"]) > 0),
                                    ("no bacterial-virus basis", not basis)) if bad]
        out_keys.append({"seq_key": k, "length": u["length"], "n_non_acgt": u["n_non_acgt"],
                         "complete": "yes" if by else "no",
                         "complete_by": ";".join(by[:20]) + (f";…(+{len(by) - 20})" if len(by) > 20 else ""),
                         "phage_basis": basis, "in_complete_set": "no" if reasons else "yes",
                         "not_in_set_reason": "; ".join(reasons)})
        why_out["; ".join(reasons) or "in complete set"] += 1
    write_tsv(a.out / "records_complete.tsv", rows,
              ["accession", "source", "seq_key", "status", "complete", "complete_rule", "phage_basis"])
    write_tsv(a.out / "unique_complete.tsv", out_keys,
              ["seq_key", "length", "n_non_acgt", "complete", "complete_by", "phage_basis",
               "in_complete_set", "not_in_set_reason"])

    in_set = {u["seq_key"] for u in out_keys if u["in_complete_set"] == "yes"}
    n = 0
    with FastaWriter(a.out / "complete_set.fasta.gz", a.threads) as fw:
        for k, seq in read_fasta(a.step3 / "unique.fasta.gz"):
            if k in in_set:
                fw.write(k, seq); n += 1
    assert n == len(in_set), (n, len(in_set))
    (a.out / "complete.fasta.gz").unlink(missing_ok=True)       # 이전 버전 산출물

    write_json(a.out / "criteria.json", {"complete": CRITERIA, "phage_basis": PHAGE_BASIS})
    summary = {
        "unique_sequences": len(uniq),
        "complete_unique_sequences": sum(u["complete"] == "yes" for u in out_keys),
        "complete_set_sequences": len(in_set),
        "unique sequences by reason": dict(why_out.most_common()),
        "md comparison (records, complete + basis, before cross-source dedup)":
            {s: {"now": md_like[s], "md": MD_COUNTS[s], "diff": md_like[s] - MD_COUNTS[s]} for s in MD_COUNTS},
        "phage_basis by source (records kept+exact)": {s: dict(c) for s, c in basis_rec.items()},
        "criteria": CRITERIA,
        "check: source value -> complete": {s: dict(c.most_common(30)) for s, c in cross.items()},
    }
    write_json(a.out / "summary.json", summary)
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
