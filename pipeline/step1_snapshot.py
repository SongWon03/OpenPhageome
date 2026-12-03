#!/usr/bin/env python3
"""
step1_snapshot.py -- STEP 1 원본 보관: 받은 파일을 raw/<source>/ 에 고정

  - 파일을 복사한다. --compress면 비압축 서열(.fna/.fasta/.fa)을 원본에서 바로 .gz로 쓴다.
  - .part로 쓴 뒤 끝나면 이름을 바꾼다 (중간에 끊겨도 미완성 파일이 남지 않음).
  - 압축한 파일은 원래 내용의 해시를 CONTENT_SHA256에 남기고, 압축본을 풀어 대조한다.
  - SHA256SUMS, MANIFEST.tsv(파일·크기·해시·받은 시각·URL·메모)를 쓰고 폴더를 읽기 전용으로 잠근다.

예
  python step1_snapshot.py --raw raw --source mgv --compress \
      --url https://portal.nersc.gov/MGV/ --note "MGV v1.0 2021-07-08" \
      ~/data-model-2/Bacteriophage/MGV/{mgv_contigs.fna,mgv_contig_info.tsv,mgv_host_assignments.tsv,README.txt}
"""
import argparse
import datetime as dt
import gzip
import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import THREADS, write_tsv  # noqa: E402

SEQ_SUFFIX = {".fna", ".fasta", ".fa"}


def sha256(path, gz=False):
    h = hashlib.sha256()
    with (gzip.open(path, "rb") if gz else open(path, "rb")) as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--compress", action="store_true")
    ap.add_argument("--url", default="")
    ap.add_argument("--note", default="")
    ap.add_argument("--threads", type=int, default=THREADS)
    a = ap.parse_args()

    dst = a.raw / a.source
    if dst.exists():
        sys.exit(f"{dst} 가 이미 있습니다. 다시 만들려면 chmod -R u+w 후 지우세요.")
    dst.mkdir(parents=True)
    manifest, content = [], []
    for f in a.files:
        f = f.expanduser()
        compress = a.compress and f.suffix in SEQ_SUFFIX
        out = dst / (f.name + ".gz" if compress else f.name)
        part = Path(str(out) + ".part")
        if compress:
            content.append(f"{sha256(f)}  {f.name}")
            z = ["pigz", "-n", "-p", str(a.threads), "-c"] if shutil.which("pigz") else ["gzip", "-n", "-c"]
            with open(part, "wb") as fh:
                subprocess.run(z + [str(f)], stdout=fh, check=True)
        else:
            shutil.copy2(f, part)
        part.replace(out)
        shutil.copystat(f, out)                       # mtime = 원래 받은 시각
        if compress and sha256(out, gz=True) != content[-1].split()[0]:
            sys.exit(f"압축본 내용 불일치: {out}")
        mtime = dt.datetime.fromtimestamp(f.stat().st_mtime).isoformat(timespec="seconds")
        manifest.append({"file": out.name, "bytes": out.stat().st_size, "sha256": sha256(out),
                         "retrieved_at": mtime, "compressed_here": compress, "url": a.url, "note": a.note})
        print(f"  {out.name}  ok", file=sys.stderr)

    if content:
        (dst / "CONTENT_SHA256").write_text("\n".join(content) + "\n")
    write_tsv(dst / "MANIFEST.tsv", manifest, list(manifest[0]))
    (dst / "SHA256SUMS").write_text("".join(f"{m['sha256']}  {m['file']}\n" for m in manifest))
    for p in [dst, *dst.iterdir()]:
        p.chmod(p.stat().st_mode & ~0o222)
    print(f"{dst}  ({len(manifest)} files) 잠금 완료", file=sys.stderr)


if __name__ == "__main__":
    main()
