#!/usr/bin/env python3
"""
serve_site.py -- 웹 페이지를 서버에서 바로 띄워 보기 (공개 전 확인용)

  python3 pipeline/serve_site.py --site site --data release/v0.1 --port 8000
  → 내 노트북에서:  ssh -L 8000:localhost:8000 <서버>   후 브라우저로 http://localhost:8000

  /            site/ (index.html, app.js, style.css)
  /data/…      release 폴더 (parquet을 필요한 부분만 받도록 HTTP Range 지원)
  /config.json 이 서버용 설정을 즉석에서 만듦 (data_url = data/, release_ref = 서버의 release 경로)
  /duckdb/…    --duckdb-local을 주면 DuckDB-WASM 로컬 사본 (인터넷이 막힌 곳에서 시험할 때만)
"""
import argparse
import json
import mimetypes
import os
import re
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

mimetypes.add_type("application/wasm", ".wasm")
mimetypes.add_type("text/javascript", ".mjs")
mimetypes.add_type("text/plain", ".tsv")
mimetypes.add_type("text/markdown", ".md")
mimetypes.add_type("font/woff2", ".woff2")


def make_handler(site, data, duck, release_ref, test_tsv=False):
    class H(SimpleHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def translate_path(self, path):
            p = path.split("?", 1)[0].split("#", 1)[0]
            for prefix, root in (("/data/", data), ("/duckdb/", duck)):
                if root and p.startswith(prefix):
                    return str((root / p[len(prefix):]).resolve())
            return str((site / p.lstrip("/")).resolve())

        def do_GET(self):
            if self.path.split("?")[0] == "/config.json":
                body = json.dumps({"data_url": "data/", "release_ref": release_ref,
                                   "icons": sorted(p.stem for p in (site / "icons").glob("*.svg")),
                                   **({"duckdb_local": "duckdb/"} if duck else {}),
                                   **({"test_tsv": True} if test_tsv else {})}).encode()
                self.send_response(200)
                self.send_header("Content-Type", "application/json")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return
            path = Path(self.translate_path(self.path))
            if not any(str(path).startswith(str(r)) for r in (site, data, duck) if r):
                self.send_error(403); return
            rng = self.headers.get("Range")
            if not rng or not path.is_file():
                return super().do_GET()
            m = re.match(r"bytes=(\d*)-(\d*)$", rng.strip())
            size = path.stat().st_size
            if not m:
                self.send_error(416); return
            start = int(m.group(1)) if m.group(1) else max(0, size - int(m.group(2) or 0))
            end = int(m.group(2)) if m.group(1) and m.group(2) else size - 1
            end = min(end, size - 1)
            if start > end:
                self.send_error(416); return
            self.send_response(206)
            self.send_header("Content-Type", self.guess_type(str(path)))
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
            self.send_header("Content-Length", str(end - start + 1))
            self.end_headers()
            with open(path, "rb") as fh:
                fh.seek(start)
                left = end - start + 1
                while left > 0:
                    chunk = fh.read(min(1 << 20, left))
                    if not chunk:
                        break
                    self.wfile.write(chunk); left -= len(chunk)

        def end_headers(self):
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Access-Control-Expose-Headers", "Content-Range, Content-Length, Accept-Ranges")
            super().end_headers()

        def do_HEAD(self):
            path = Path(self.translate_path(self.path))
            if path.is_file():
                self.send_response(200)
                self.send_header("Content-Type", self.guess_type(str(path)))
                self.send_header("Content-Length", str(path.stat().st_size))
                self.end_headers()
            else:
                super().do_HEAD()
    return H


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", type=Path, default=Path("site"))
    ap.add_argument("--data", type=Path, required=True, help="release/<version>")
    ap.add_argument("--port", type=int, default=8000)
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--duckdb-local", type=Path, default=None, help="시험용: DuckDB-WASM 로컬 사본")
    ap.add_argument("--test-tsv", action="store_true", help="시험용: parquet 대신 TSV")
    a = ap.parse_args()
    site, data = a.site.resolve(), a.data.resolve()
    duck = a.duckdb_local.resolve() if a.duckdb_local else None
    srv = ThreadingHTTPServer((a.host, a.port), make_handler(site, data, duck, os.path.relpath(data), a.test_tsv))
    print(f"http://{a.host}:{a.port}  (site={site}, data={data})  Ctrl+C로 종료", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
