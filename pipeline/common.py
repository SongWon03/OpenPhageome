"""
common.py -- 모든 step이 함께 쓰는 정의와 입출력.

  LEDGER_COLS   step2 accession 대장 컬럼 (다섯 소스 공통)
  DupIds        fasta 안의 같은 id 처리
  lineage_reason  세균 바이러스 계통 판정 (다섯 소스 공통 목록)
  TaxDump       NCBI taxdump: taxId -> lineage / rank / domain
  read_fasta    FASTA(.gz/.zip 내부 포함) 스트리밍
  FastaWriter   .fasta.gz 쓰기 (pigz 있으면 병렬)
  write_tsv / read_tsv   따옴표 처리 없는 순수 TSV
  write_json
"""
import gzip
import io
import json
import os
import shutil
import subprocess
from collections import Counter
from pathlib import Path

THREADS = int(os.environ.get("THREADS", 40))


def norm(v):
    """비교용: 앞뒤 공백 제거 + 소문자."""
    return (v or "").strip().casefold()


# ── step2 accession 대장: 다섯 소스 공통 컬럼 ─────────────────────────────
LEDGER_COLS = [
    "accession", "source", "sub_source", "status", "removed_reason", "length", "gc",
    "organism_name", "description",
    "taxonomy", "taxid", "realm", "kingdom", "phylum", "class", "order", "family", "subfamily",
    "genus", "species", "genome_type", "taxonomy_status",
    "source_completeness", "source_completeness_method", "source_quality",
    "isolate", "isolation_source", "geo_location", "collection_date",
    "isolation_host", "host_taxid", "host_domain", "host_method", "phage_host", "sample_host", "lab_host",
    "source_db", "release_date", "submitters", "source_extra",
]
# step2의 removed_reason: taxon, host, vmag, not_downloaded, no_metadata, duplicate_id
# (step3은 exact를 더한다)


class DupIds:
    """같은 id가 fasta에 두 번 이상: 두 번째부터 대장에 '<id>#2', '<id>#3' 행으로 남긴다 (removed_reason=duplicate_id).
    받은 서열 수 = 사전 필터 + 대장 행 수 가 항상 성립하도록."""
    def __init__(self):
        self.n = {}

    def seen(self, acc):
        return acc in self.n

    def add(self, acc):
        self.n[acc] = 1

    def row(self, acc, source, seq, sub_source=""):
        self.n[acc] += 1
        return {"accession": f"{acc}#{self.n[acc]}", "source": source, "sub_source": sub_source,
                "status": "removed", "removed_reason": "duplicate_id", "length": len(seq),
                "gc": gc_percent(seq.upper()), "source_extra": json.dumps({"duplicate_of": acc})}

    def __contains__(self, acc):
        return acc in self.n

    def __iter__(self):
        return iter(self.n)


TAX_RANKS = ["realm", "kingdom", "phylum", "class", "order", "family", "subfamily", "genus", "species"]
DOMAIN_TAXID = {2: "Bacteria", 2157: "Archaea", 2759: "Eukaryota"}

# 세균 바이러스가 아닌 family (ICTV MSL41). 다섯 소스가 같은 목록을 쓴다.
ARCHAEA_FAMILIES = {
    "Ahpuchviridae", "Altumviridae", "Anaerodiviridae", "Aoguangviridae", "Apasviridae",
    "Armatusviridae", "Assalcaviridae", "Blefusviridae", "Chaacviridae", "Clermontviridae",
    "Dallocaviridae", "Danacaviridae", "Druskaviridae", "Ekchuahviridae", "Fervensviridae",
    "Fuxiviridae", "Graaviviridae", "Gulliviridae", "Hafunaviridae", "Haloferuviridae",
    "Halomagnusviridae", "Infernusviridae", "Jasonviridae", "Kairosviridae", "Krittikaviridae",
    "Kunpengviridae", "Leisingerviridae", "Lilliviridae", "Lutetiaviridae", "Madisaviridae",
    "Pigerviridae", "Pungoviridae", "Pyrstoviridae", "Quasboviridae", "Saladoviridae",
    "Saparoviridae", "Satyavativiridae", "Seadebiviridae", "Shortaselviridae", "Skuldviridae",
    "Soleiviridae", "Speroviridae", "Suolaviridae", "Tenebraviridae", "Turriviridae",
    "Usuviridae", "Verdandiviridae", "Vertoviridae", "Yangangviridae", "Yanlukaviridae",
}
NON_PHAGE_FAMILIES = {"Adenoviridae"}

# 세균 바이러스 계통 (ICTV MSL41, 옛 이름 포함). 모든 소스가 같은 기준으로 판정한다.
BAC_CLASSES = {"Caudoviricetes", "Faserviricetes", "Microviricetes", "Malgrandaviricetes",
               "Belvinaviricetes", "Ainoaviricetes", "Leviviricetes"}
TECTI_CLASS, TECTI_ORDERS = "Tectiliviricetes", {"Kalamavirales", "Vinavirales"}
BAC_FAMILIES = {"Plasmaviridae", "Obscuriviridae", "Tectiviridae", "Corticoviridae", "Autolykiviridae",
                "Finnlakeviridae", "Inoviridae", "Paulinoviridae", "Plectroviridae", "Microviridae",
                "Matsushitaviridae", "Hakuzoviridae", "Leviviridae", "Fiersviridae", "Steitzviridae",
                "Atkinsviridae", "Solspiviridae", "Blumeviridae", "Duinviridae"}
BAC_ORDERS = {"Norzivirales", "Timlovirales", "Divaquavirales"}
ARCHAEA_ORDERS = {"Adrikavirales", "Atroposvirales", "Belfryvirales", "Coyopavirales", "Juravirales",
                  "Kirjokansivirales", "Magrovirales", "Methanobavirales", "Nakonvirales", "Thumleimavirales"}


def lineage_reason(c, o, f):
    """세균 바이러스 계통이면 None, 아니면 사유. class·order·family가 모두 없으면 'unclassified'."""
    if f and f.endswith("viriformidae"):
        return "viriform"
    if o in ARCHAEA_ORDERS or f in ARCHAEA_FAMILIES:
        return "archaea-only taxon"
    if f in NON_PHAGE_FAMILIES:
        return "non-phage family"
    if c in BAC_CLASSES or o in BAC_ORDERS or f in BAC_FAMILIES:
        return None
    if c == TECTI_CLASS:
        return None if o in TECTI_ORDERS else f"{c} other order"
    if c:
        return "other class"
    return "unclassified"


def non_phage_family(f):
    f = (f or "").strip()
    return f in ARCHAEA_FAMILIES or f in NON_PHAGE_FAMILIES or f.endswith("viriformidae")


def taxonomy_status(cls):
    """class가 있으면 assigned, 없으면 unverified (분류로 세균 바이러스임을 확인하지 못한 record.
    complete 세트에 들어가려면 step4에서 다른 근거가 있어야 한다)."""
    return "assigned" if (cls or "").strip() else "unverified"


def kept_taxonomy_status(rows):
    """kept 행의 taxonomy_status 건수 (summary용)."""
    return dict(Counter(r.get("taxonomy_status", "") for r in rows if r.get("status") == "kept"))


def first(*vals):
    for v in vals:
        if v not in (None, ""):
            return v
    return ""


# ── NCBI taxdump ──────────────────────────────────────────────────────────
class TaxDump:
    """nodes.dmp / names.dmp / merged.dmp. 계급은 이름 접미사가 아니라 NCBI rank로 정한다."""

    def __init__(self, d):
        d = Path(d)
        self.parent, self.rank, self.name, self.merged = {}, {}, {}, {}
        with open(d / "nodes.dmp", encoding="utf-8") as fh:
            for line in fh:
                f = line.split("\t|\t")
                t = int(f[0]); self.parent[t] = int(f[1]); self.rank[t] = f[2]
        if (d / "merged.dmp").exists():
            with open(d / "merged.dmp", encoding="utf-8") as fh:
                for line in fh:
                    f = line.rstrip("\t|\n").split("\t|\t")
                    self.merged[int(f[0])] = int(f[1])
        with open(d / "names.dmp", encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\t|\n").split("\t|\t")
                if f[3] == "scientific name":
                    self.name[int(f[0])] = f[1]

    def resolve(self, t):
        try:
            t = int(t)
        except (TypeError, ValueError):
            return None
        t = self.merged.get(t, t)
        return t if t in self.parent else None

    def find_name(self, name, ranks=("genus", "subfamily", "family", "order", "class")):
        """학명 -> taxId (주어진 계급 중 하나, 정확히 하나일 때만)."""
        if not hasattr(self, "_by_name"):
            want = set(TAX_RANKS) - {"species"}
            self._by_name = {}
            for t, n in self.name.items():
                if self.rank.get(t) in want:
                    self._by_name.setdefault(n, []).append(t)
        hits = [t for t in self._by_name.get((name or "").strip(), []) if self.rank.get(t) in ranks]
        return hits[0] if len(hits) == 1 else None

    def find_any(self, name):
        """학명 -> taxId 목록 (계급 무관). 동명이인이 있으면 여러 개."""
        if not hasattr(self, "_by_name_all"):
            self._by_name_all = {}
            for t, n in self.name.items():
                self._by_name_all.setdefault(n, []).append(t)
        return self._by_name_all.get((name or "").strip(), [])

    def lineage(self, t):
        t = self.resolve(t)
        out, seen = [], set()
        while t is not None and t != 1 and t not in seen:
            seen.add(t); out.append(t); t = self.parent.get(t)
        return out[::-1]

    def ranks(self, t):
        return {self.rank[x]: self.name.get(x, "") for x in self.lineage(t) if self.rank.get(x) in TAX_RANKS}

    def lineage_str(self, t):
        return ";".join(self.name.get(x, "") for x in self.lineage(t))

    def domain(self, t):
        ids = set(self.lineage(t))
        for tid, dom in DOMAIN_TAXID.items():
            if tid in ids:
                return dom
        return "other" if ids else "NA"


# ── FASTA ─────────────────────────────────────────────────────────────────
def _open_text(path_or_fh):
    if hasattr(path_or_fh, "read"):
        return io.TextIOWrapper(path_or_fh, encoding="utf-8")
    p = Path(path_or_fh)
    return gzip.open(p, "rt", encoding="utf-8") if p.suffix == ".gz" else open(p, encoding="utf-8")


def read_fasta(path_or_fh):
    """(header_without_>, sequence) 를 하나씩. 서열은 줄바꿈 제거, 대소문자 그대로."""
    header, chunks = None, []
    with _open_text(path_or_fh) as fh:
        for line in fh:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
        if header is not None:
            yield header, "".join(chunks)


class FastaWriter:
    """한 줄 서열 FASTA를 .gz로. pigz가 있으면 THREADS 병렬, 끝나면 .part -> 최종 이름."""

    def __init__(self, path, threads=THREADS):
        self.path, self.part = Path(path), Path(str(path) + ".part")
        self.fh = open(self.part, "wb")
        if shutil.which("pigz"):
            self.proc = subprocess.Popen(["pigz", "-n", "-p", str(threads), "-c"],
                                         stdin=subprocess.PIPE, stdout=self.fh)
            self.sink = self.proc.stdin
        else:
            self.proc, self.sink = None, gzip.GzipFile(fileobj=self.fh, mode="wb", mtime=0)

    def write(self, name, seq):
        self.sink.write(f">{name}\n{seq}\n".encode())

    def close(self):
        self.sink.close()
        if self.proc:
            self.proc.wait()
        self.fh.close()
        self.part.replace(self.path)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        if exc[0] is None:
            self.close()


def gc_percent(seq):
    return round(100 * (seq.count("G") + seq.count("C")) / len(seq), 2) if seq else ""


# ── TSV / JSON ────────────────────────────────────────────────────────────
def _clean(v):
    return "" if v is None else str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_tsv(path, rows, cols):
    path = Path(path); part = Path(str(path) + ".part")
    with open(part, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(_clean(r.get(c, "")) for c in cols) + "\n")
    part.replace(path)


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(cols, line.rstrip("\n").split("\t")))


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
