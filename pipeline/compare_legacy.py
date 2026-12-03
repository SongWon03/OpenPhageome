#!/usr/bin/env python3
"""
compare_legacy.py -- 기존 학습 데이터(merged_v3)와 OpenPhageome release의 accession을 소스별로 직접 비교

  python3 pipeline/compare_legacy.py --legacy ~/data-model-2/Bacteriophage/merged_v3/phage_all.metadata.tsv \
      --release release/v0.1

비교 대상 (md 숫자와 같은 조건)
  기존   legacy metadata의 행 (소스별)
  지금   all/records 중 서열이 있고 complete = yes 이고 phage_basis가 있는 record
legacy 파일의 칸 이름을 몰라도 되도록, 소스마다 우리 accession과 가장 많이 겹치는 칸을 찾아 쓴다.
accession은 'SRC:id' 형식이면 ':' 뒤만, 끝의 버전(.1)은 떼고 비교한다.
출력  소스별: 기존 / 지금 / 둘 다 / 기존에만 / 지금에만, 그리고 각각이 왜 다른지 (우리 쪽 판정 사유별 개수)
      compare_legacy/<source>.legacy_only.tsv, .ours_only.tsv
"""
import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(sys.maxsize)


def key(v):
    v = (v or "").strip().split()[0] if (v or "").strip() else ""
    v = v.rsplit(":", 1)[-1]
    return re.sub(r"\.\d+$", "", v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--legacy", type=Path, required=True)
    ap.add_argument("--release", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("compare_legacy"))
    a = ap.parse_args()
    import duckdb

    cols = ["accession", "source", "seq_key", "complete", "complete_rule", "phage_basis", "taxonomy_status",
            "class", "host_domain", "genome_role", "removed_reason", "in_complete_set", "n_non_acgt", "length"]
    recs = duckdb.sql(f"SELECT {', '.join(cols)} FROM read_parquet('{a.release}/all/records.parquet')").fetchall()
    ours = {}
    for r in recs:
        d = dict(zip(cols, r))
        ours.setdefault(key(d["accession"]), d)
    md_like = {k for k, d in ours.items() if d["seq_key"] and d["complete"] == "yes" and d["phage_basis"]}

    with open(a.legacy, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        lcols = rd.fieldnames
        rows = list(rd)
    scol = next((c for c in lcols if c.lower() == "source"), None)
    if scol is None:
        sys.exit(f"legacy 파일에 source 칸이 없습니다: {lcols[:15]}")
    by_label = defaultdict(list)
    for r in rows:
        by_label[r[scol]].append(r)

    a.out.mkdir(exist_ok=True)
    print(f"legacy rows {len(rows):,}  columns {len(lcols)}  source labels {dict(Counter(r[scol] for r in rows))}\n")
    for label, rs in sorted(by_label.items(), key=lambda x: -len(x[1])):
        # 이 소스에서 우리 accession과 가장 많이 겹치는 칸
        best = max(lcols, key=lambda c: sum(1 for r in rs[:5000] if key(r.get(c)) in ours))
        lk = {key(r.get(best)) for r in rs} - {""}
        srcs = Counter(ours[k]["source"] for k in lk if k in ours)
        src = srcs.most_common(1)[0][0] if srcs else "?"
        now = {k for k in md_like if ours[k]["source"] == src}
        both, lonly, oonly = lk & now, lk - now, now - lk
        print(f"== legacy '{label}' → {src}  (id column: {best})")
        print(f"   legacy {len(lk):,} | now {len(now):,} | both {len(both):,} | legacy only {len(lonly):,} | now only {len(oonly):,}")
        why_l = Counter()
        for k in lonly:
            d = ours.get(k)
            if d is None:
                why_l["not in our records (source prefilter or not downloaded)"] += 1
            elif not d["seq_key"]:
                why_l[f"removed in step2: {d['removed_reason']}"] += 1
            elif d["complete"] != "yes":
                why_l[f"not complete: {d['complete_rule']}"] += 1
            elif not d["phage_basis"]:
                why_l[f"no basis (class={d['class'] or '-'}, host={d['host_domain'] or '-'})"] += 1
            else:
                why_l[f"source differs: {d['source']}"] += 1
        why_o = Counter(f"basis={ours[k]['phage_basis']}, taxonomy={ours[k]['taxonomy_status']}, "
                        f"class={ours[k]['class'] or '-'}" for k in oonly)
        if why_l:
            print("   legacy only, why:")
            for w, n in why_l.most_common(12):
                print(f"      {n:>7,}  {w}")
        if why_o:
            print("   now only, what:")
            for w, n in why_o.most_common(12):
                print(f"      {n:>7,}  {w}")
        print()
        for name, ks in (("legacy_only", lonly), ("ours_only", oonly)):
            with open(a.out / f"{src}.{name}.tsv", "w") as fh:
                fh.write("\t".join(["key"] + cols) + "\n")
                for k in sorted(ks):
                    d = ours.get(k, {})
                    fh.write("\t".join([k] + [str(d.get(c, "")) for c in cols]) + "\n")


if __name__ == "__main__":
    main()
