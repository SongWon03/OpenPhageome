// OpenPhageome web. DuckDB-WASM reads complete/genomes.parquet; every condition becomes one SQL sentence,
// and that sentence drives the table, the downloads, the command line, the statistics and the page URL.

const cfg = await (await fetch("config.json", { cache: "no-store" })).json();
const DATA = new URL(cfg.data_url.replace(/\/?$/, "/"), location.href).href;      // release folder (HTTP)
const REF = cfg.release_ref || DATA.replace(/\/$/, "");                             // release path for opg_export.py
// 오프라인 시험(test_tsv)에서만 parquet 대신 같은 내용의 TSV를 읽는다. 공개 사이트는 항상 parquet.
const EXT = cfg.test_tsv ? "tsv" : "parquet";
const G_URL = DATA + `complete/genomes.${EXT}`, S_URL = DATA + `complete/sequences.${EXT}`;
const src = f => cfg.test_tsv ? `read_csv('${f}.tsv', delim='\t', header=true, quote='', escape='', all_varchar=false)`
                              : `read_parquet('${f}.parquet')`;
const PAGE = 50, FASTA_MAX_GENOMES = 2000, FASTA_MAX_BP = 150e6;

const TAX = ["realm", "kingdom", "phylum", "class", "order", "family", "subfamily", "genus", "species"];
const DEFAULT_COLS = ["opg_id", "accession", "description", "length", "gc", "baltimore", ...TAX,
  "isolation_host", "phage_host", "sample_host", "lifestyle", "complete_rule", "sources", "metadata"];
// 검색창이 찾는 칸: ID·이름뿐 아니라 왼쪽 묶음으로 고를 수 있는 것(소스, Baltimore, 분류, host, lifestyle)도
const SEARCH_COLS = ["opg_id", "accession", "description", "sources", "baltimore", ...TAX, "host_genus", "phage_host", "isolation_host", "lifestyle"];
const PRESETS = [
  ["Default", DEFAULT_COLS],
  ["Taxonomy", ["opg_id", "accession", "length", "baltimore", ...TAX, "taxonomy_status"]],
  ["Host", ["opg_id", "accession", "description", "class", "host_genus", "phage_host", "isolation_host", "n_host_genera", "host_domain",
    "host_method", "sample_host", "lab_host", "lifestyle", "isolation_source", "geo_location"]],
  ["Provenance", ["opg_id", "accession", "source", "complete_rule", "phage_basis", "n_sequences", "n_records", "sources",
    "release_date", "collection_date", "metadata"]],
  ["All", null],
];
const REMOVED = { taxon: "its lineage is not a bacterial virus", host: "its host is an archaeon or a eukaryote", vmag: "it is a binned virus MAG",
  no_metadata: "the source has no metadata for it", duplicate_id: "its ID appears twice in the source file",
  not_downloaded: "its sequence was not downloaded" };
const NUM = new Set(["length", "gc", "n_sequences", "n_records"]);
const SRC = ["NCBI", "PhageScope", "MGV", "GPD", "OpenGenome2"];
const BASIS_LABEL = { source: "Phage-only source (NCBI, GPD)", taxonomy: "Taxonomy", host: "Bacterial host, no taxonomy" };
const DETAIL_GROUPS = [
  ["Genome", ["opg_id", "accession", "source", "description", "length", "gc", "complete_rule", "phage_basis"]],
  ["Classification", ["baltimore", "baltimore_basis", "genome_type", ...TAX, "taxonomy_status"]],
  ["Host & sample", ["isolation_host", "phage_host", "host_genus", "n_host_genera", "sample_host", "host_domain", "host_method", "lab_host", "lifestyle",
    "isolation_source", "geo_location", "collection_date", "release_date"]],
  ["Merged records", ["n_sequences", "n_records", "sources"]],
];

const $ = id => document.getElementById(id);
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const sq = s => "'" + String(s).replace(/'/g, "''") + "'";                         // SQL string literal
const nf = new Intl.NumberFormat("en-US");
const fmt = n => nf.format(Number(n));
const size = bp => bp >= 1e7 ? `${fmt(Math.round(bp / 1e6))}\u00a0Mbp` : bp >= 1e4 ? `${(bp / 1e6).toFixed(2)}\u00a0Mbp` : `${fmt(bp)}\u00a0bp`;
const kb = bp => bp >= 1e6 ? `${(bp / 1e6).toFixed(bp >= 1e7 ? 0 : 1)} Mb` : bp >= 1000 ? `${(bp / 1000).toFixed(bp >= 1e4 ? 0 : 1)} kb` : `${Math.round(bp)} bp`;
const plain = v => (typeof v === "bigint" ? Number(v) : v);

// ── DuckDB-WASM ─────────────────────────────────────────────────────────────
async function openDuckDB() {
  let duckdb, bundles;
  if (cfg.duckdb_local) {                         // 오프라인 시험용: 묶어 둔 로컬 사본
    const base = new URL(cfg.duckdb_local.replace(/\/?$/, "/"), location.href).href;
    duckdb = await import(base + "duckdb-browser.mjs");
    bundles = { mvp: { mainModule: base + "duckdb-mvp.wasm", mainWorker: base + "duckdb-browser-mvp.worker.js" },
                eh: { mainModule: base + "duckdb-eh.wasm", mainWorker: base + "duckdb-browser-eh.worker.js" } };
  } else {
    const v = cfg.duckdb_version ? "@" + cfg.duckdb_version : "";
    duckdb = await import(`https://cdn.jsdelivr.net/npm/@duckdb/duckdb-wasm${v}/+esm`);
    bundles = duckdb.getJsDelivrBundles();
  }
  const bundle = await duckdb.selectBundle(bundles);
  const workerUrl = URL.createObjectURL(new Blob([`importScripts("${bundle.mainWorker}");`], { type: "text/javascript" }));
  const db = new duckdb.AsyncDuckDB(new duckdb.VoidLogger(), new Worker(workerUrl));
  await db.instantiate(bundle.mainModule, bundle.pthreadWorker);
  URL.revokeObjectURL(workerUrl);
  await db.registerFileURL(`genomes.${EXT}`, G_URL, duckdb.DuckDBDataProtocol.HTTP, false);
  await db.registerFileURL(`sequences.${EXT}`, S_URL, duckdb.DuckDBDataProtocol.HTTP, false);
  await db.registerFileURL(`record_index.${EXT}`, DATA + `all/record_index.${EXT}`, duckdb.DuckDBDataProtocol.HTTP, false);
  return db.connect();
}
let conn;
async function q(sql) {
  const t = await conn.query(sql);
  return t.toArray().map(r => { const o = r.toJSON(); for (const k in o) o[k] = plain(o[k]); return o; });
}

// ── 조건: 화면 ↔ SQL ↔ URL ───────────────────────────────────────────────────
const state = { sort: "opg_id", dir: "ASC", page: 0, cols: [...DEFAULT_COLS], allCols: [], total: 0, ready: false };
// 체크 묶음: col이 있으면 그 칸의 값, kind "sources"면 sources 칸에 그 소스가 들어 있는지. top이 있으면 지금 많은 순 N개만.
const FACETS = [
  { key: "src", box: "f-sources", label: "Found in", kind: "sources" },
  { key: "balt", box: "f-baltimore", label: "Baltimore", col: "baltimore", order: "name" },
  { key: "cls", box: "f-class", label: "Class", col: "class" },
  { key: "hg", box: "f-hostgenus", label: "Host genus", col: "host_genus", top: 30, empty: "No host genus" },
  { key: "life", box: "f-lifestyle", label: "Lifestyle", col: "lifestyle", empty: "Not annotated" },
  { key: "basis", box: "f-basis", label: "Basis", col: "phage_basis", labels: BASIS_LABEL },
];
const FIELDS = [["q", "q"], ["lmin", "len-min"], ["lmax", "len-max"], ["gmin", "gc-min"], ["gmax", "gc-max"], ["host", "host"], ["adv", "adv"]];
const NONE = "(none)";
const active = f => f.kind === "sources" || state.allCols.includes(f.col);
const labelOf = (f, v) => (f.labels && f.labels[v]) || v || f.empty || "Not assigned";
const checked = box => [...$(box).querySelectorAll("input:checked")].map(i => i.value);
const inList = (col, vals) => {
  const named = vals.filter(v => v !== ""), parts = [];
  if (named.length) parts.push(`${col} IN (${named.map(sq).join(", ")})`);
  if (vals.includes("")) parts.push(`${col} = ''`);
  return parts.length > 1 ? `(${parts.join(" OR ")})` : parts[0];
};
const like = s => /[%_\\]/.test(s)
  ? sq("%" + s.replace(/[%_\\]/g, m => "\\" + m) + "%") + " ESCAPE '\\'"     // %, _ 를 글자 그대로 찾을 때만
  : sq("%" + s + "%");

// 조건 조각을 이름별로. except를 주면 그 묶음의 조건만 뺀다 (묶음 안 개수를 셀 때).
function buildWhere(except = null) {
  const c = {}, t = $("q").value.trim(), host = $("host").value.trim(), adv = $("adv").value.trim();
  if (t) c.q = `concat_ws(' ', ${SEARCH_COLS.filter(k => state.allCols.includes(k)).map(k => k === "order" ? '"order"' : k).join(", ")}) ILIKE ${like(t)}`;
  for (const f of FACETS) {
    if (!active(f)) continue;
    const v = checked(f.box);
    if (!v.length) continue;
    c[f.key] = f.kind === "sources"
      ? (v.length === 1 ? `sources LIKE ${like(v[0])}` : `(${v.map(x => `sources LIKE ${like(x)}`).join(" OR ")})`)
      : inList(f.col, v);
  }
  const num = id => { const v = $(id).value.trim(); return v === "" || isNaN(Number(v)) ? null : Number(v); };
  const lmin = num("len-min"), lmax = num("len-max"), gmin = num("gc-min"), gmax = num("gc-max");
  if (lmin !== null) c.lmin = `length >= ${Math.round(lmin * 1000)}`;
  if (lmax !== null) c.lmax = `length <= ${Math.round(lmax * 1000)}`;
  if (gmin !== null) c.gmin = `gc >= ${gmin}`;
  if (gmax !== null) c.gmax = `gc <= ${gmax}`;
  if (host) c.host = `phage_host ILIKE ${like(host)}`;
  if (adv) c.adv = `(${adv})`;
  return Object.entries(c).filter(([k]) => k !== except).map(([, v]) => v).join(" AND ");
}

// 조건 하나 = 칩 하나. 칩의 ×는 그 조건만 지운다.
function chipList() {
  const out = [], val = id => $(id).value.trim();
  const clearField = id => () => { $(id).value = ""; };
  if (val("q")) out.push(["Search", val("q"), clearField("q")]);
  for (const f of FACETS)
    for (const i of $(f.box).querySelectorAll("input:checked")) {
      const v = i.value;
      out.push([f.label, i.dataset.label, () => { for (const x of $(f.box).querySelectorAll("input")) if (x.value === v) x.checked = false; }]);
    }
  const range = (a, b, label, unit) => {
    if (val(a) || val(b)) out.push([label, `${val(a) || "…"} to ${val(b) || "…"} ${unit}`, () => { $(a).value = ""; $(b).value = ""; }]);
  };
  range("len-min", "len-max", "Length", "kb"); range("gc-min", "gc-max", "GC", "%");
  if (val("host")) out.push(["Host name contains", val("host"), clearField("host")]);
  if (val("adv")) out.push(["SQL", val("adv"), clearField("adv")]);
  return out;
}
function drawChips() {
  const chips = chipList();
  $("chips").replaceChildren(...chips.map(([label, text, clear]) => {
    const el = document.createElement("span"); el.className = "chip";
    el.innerHTML = `<b>${esc(label)}</b><span>${esc(text)}</span>`;
    const b = Object.assign(document.createElement("button"), { type: "button", textContent: "×" });
    b.setAttribute("aria-label", `Remove condition: ${label} ${text}`);
    b.onclick = () => { clear(); refresh(); };
    el.append(b); return el;
  }));
}

function stateToParams() {
  const p = new URLSearchParams();
  for (const [key, id] of FIELDS) { const v = $(id).value.trim(); if (v) p.set(key, v); }
  for (const f of FACETS) for (const v of checked(f.box)) p.append(f.key, v === "" ? NONE : v);
  if (state.sort !== "opg_id" || state.dir !== "ASC") { p.set("sort", state.sort); p.set("dir", state.dir.toLowerCase()); }
  if (state.page) p.set("p", String(state.page + 1));
  return p;
}
function paramsToState(p) {
  for (const [key, id] of FIELDS) $(id).value = p.get(key) || "";
  for (const f of FACETS) {
    const want = new Set(p.getAll(f.key).map(v => v === NONE ? "" : v));
    const have = new Set();
    for (const i of $(f.box).querySelectorAll("input")) { i.checked = want.has(i.value); have.add(i.value); }
    for (const v of want) if (!have.has(v) && active(f))                     // 목록에 아직 없는 값 (상위 N개 밖)
      $(f.box).insertAdjacentHTML("beforeend", facetRow(f, v, 0, 1, true));
  }
  state.sort = state.allCols.includes(p.get("sort")) ? p.get("sort") : "opg_id";
  state.dir = p.get("dir") === "desc" ? "DESC" : "ASC";
  state.page = Math.max(0, (parseInt(p.get("p"), 10) || 1) - 1);
  for (const d of document.querySelectorAll(".fgroup"))                       // 값이 있는 묶음은 펼쳐 둔다
    if (d.querySelector("input:checked") || [...d.querySelectorAll("input:not([type=checkbox]),textarea")].some(i => i.value)) d.open = true;
}
const parseHash = () => {
  const m = location.hash.match(/^#\/(browse|training|subsets|statistics|about)(?:\?(.*))?$/);
  const tab = m ? (m[1] === "subsets" ? "training" : m[1]) : "browse";      // #/subsets는 예전 주소
  return { tab, params: new URLSearchParams(m && m[2] ? m[2] : "") };
};
let currentTab = "browse";
function writeUrl() {
  const qs = stateToParams().toString();
  for (const a of document.querySelectorAll(".tabs a, #to-stats"))        // 로고(.brand)는 조건 없는 첫 화면으로
    a.setAttribute("href", `#/${a.dataset.tab}${qs ? "?" + qs : ""}`);
  const target = `#/${currentTab}${qs ? "?" + qs : ""}`;
  if (location.hash !== target) history.replaceState(null, "", target);
}

const shellDq = s => '"' + s.replace(/(["\\$`])/g, "\\$1") + '"';
function cliFor(where, out = null) {
  const name = out || (checked("f-class")[0] || "subset").toLowerCase().replace(/[^a-z0-9]+/g, "_").replace(/^_|_$/g, "") || "subset";
  return `python opg_export.py --release ${REF} \\\n    --where ${shellDq(where)} \\\n    --out ${name}`;
}

// ── Browse ──────────────────────────────────────────────────────────────────
const facetRow = (f, v, n, max, isChecked) => `<label class="${n ? "" : "zero"}"><input type="checkbox" value="${esc(v)}" data-label="${esc(labelOf(f, v))}"${isChecked ? " checked" : ""}>` +
  `<span class="nm" title="${esc(labelOf(f, v))}">${esc(labelOf(f, v))}</span><span class="n">${fmt(n)}</span>` +
  `<span class="share" aria-hidden="true"><i style="width:${(100 * n / max).toFixed(1)}%"></i></span></label>`;
// 묶음마다, 다른 조건은 모두 적용하고 자기 조건만 뺀 개수를 다시 센다.
async function updateFacets(id) {
  await Promise.all(FACETS.filter(active).map(async f => {
    const where = buildWhere(f.key), W = where ? `WHERE ${where}` : "";
    const rows = f.kind === "sources"
      ? Object.entries((await q(`SELECT ${SRC.map((s, i) => `count(*) FILTER (WHERE sources LIKE '%${s}%') AS s${i}`).join(", ")} FROM g ${W}`))[0]).map(([k, n]) => ({ v: SRC[+k.slice(1)], n }))
      : await q(`SELECT "${f.col}" AS v, count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY 2 DESC`);
    if (id !== runId) return;
    const count = new Map(rows.map(r => [r.v ?? "", r.n])), on = new Set(checked(f.box));
    let values;
    if (f.top) values = [...new Set([...on, ...rows.slice(0, f.top).map(r => r.v ?? "")])].sort((a, b) => (count.get(b) || 0) - (count.get(a) || 0));
    else values = f.values;
    const max = Math.max(1, ...values.map(v => count.get(v) || 0));
    const focused = document.activeElement?.closest?.(`#${f.box}`) ? document.activeElement.value : null;
    $(f.box).innerHTML = values.map(v => facetRow(f, v, count.get(v) || 0, max, on.has(v))).join("");
    if (focused !== null) [...$(f.box).querySelectorAll("input")].find(i => i.value === focused)?.focus();
  }));
}
function showMsg(t) { $("msg").hidden = !t; $("msg").textContent = t || ""; }

let lastWhere = null, runId = 0, timer = null, version = "";
// 내려받기 직전에 호출: 아직 반영 안 된 입력(300 ms 대기 중)이 있으면 지금 조건으로 다시 계산한다.
async function settle() {
  clearTimeout(timer);
  if (!lastWhere || lastWhere.where !== buildWhere()) await refresh();
  return lastWhere && lastWhere.where === buildWhere() ? lastWhere : null;
}

async function refresh(resetPage = true) {
  if (!state.ready) return;
  const where = buildWhere(), W = where ? `WHERE ${where}` : "", id = ++runId;
  if (resetPage) state.page = 0;
  $("where").textContent = where || "(all genomes)";
  $("cli").textContent = cliFor(where);
  drawChips();
  writeUrl();
  try {
    const [cnt] = await q(`SELECT count(*) AS n, coalesce(sum(length),0) AS bp FROM g ${W}`);
    if (id !== runId) return;
    lastWhere = { where, n: cnt.n, bp: cnt.bp };
    $("count").innerHTML = `${fmt(cnt.n)} ${cnt.n === 1 ? "genome" : "genomes"} <small>${where ? `of ${fmt(state.total)}; ` : ""}${size(cnt.bp)} in total</small>`;
    $("dl-fa").disabled = !cnt.n; $("dl-tsv").disabled = !cnt.n;
    $("dl-scope").textContent = where ? `Current selection: ${fmt(cnt.n)} ${cnt.n === 1 ? "genome" : "genomes"}` : `All ${fmt(cnt.n)} genomes`;
    $("to-stats-text").textContent = where ? "Statistics of Current Selection" : "Statistics of All Genomes";
    showMsg("");
    await Promise.all([drawTable(W, cnt.n), updateFacets(id)]);
    lookup(id);
    if (currentTab === "statistics") drawStats();
  } catch (e) {
    if (id !== runId) return;
    lastWhere = null;
    $("count").textContent = "This condition cannot be run";
    showMsg(`${String(e.message || e).split("\n")[0]} Check the SQL condition or remove it.`);
    $("tbl").tBodies[0].innerHTML = ""; $("empty").hidden = true;
    $("dl-fa").disabled = true; $("dl-tsv").disabled = true;
  }
}

async function drawTable(W, n) {
  const cols = state.cols.filter(c => c !== "metadata");
  const last = Math.max(0, Math.ceil(n / PAGE) - 1);
  if (state.page > last) state.page = last;
  const rows = await q(`SELECT ${cols.map(c => `"${c}"`).join(", ")} FROM g ${W} ORDER BY "${state.sort}" ${state.dir}, opg_id LIMIT ${PAGE} OFFSET ${state.page * PAGE}`);
  $("page").textContent = n ? `Page ${fmt(state.page + 1)} of ${fmt(last + 1)}` : "";
  $("prev").disabled = state.page === 0; $("next").disabled = state.page >= last;
  $("empty").hidden = n > 0; $("tbl").hidden = n === 0;
  let meta = {};
  if (state.cols.includes("metadata") && rows.length) {             // metadata(값마다 어느 record에서 왔는지)는 보이는 행만 원본에서
    const m = await q(`SELECT opg_id, metadata FROM ${src('genomes')} WHERE opg_id IN (${rows.map(r => sq(r.opg_id)).join(",")})`);
    meta = Object.fromEntries(m.map(r => [r.opg_id, r.metadata]));
  }
  $("tbl").tHead.innerHTML = "<tr>" + state.cols.map(c => c === "metadata" ? `<th class="plain" scope="col">metadata</th>`
    : `<th scope="col"${c === state.sort ? ` aria-sort="${state.dir === "ASC" ? "ascending" : "descending"}"` : ""}>` +
      `<button type="button" data-col="${c}" title="Sort by ${esc(c)}">${esc(c)}</button></th>`).join("") + "</tr>";
  $("tbl").tBodies[0].innerHTML = rows.map(r => `<tr data-id="${esc(r.opg_id)}">` + state.cols.map(c => {
    if (c === "metadata") return `<td class="meta" title="${esc(meta[r.opg_id])}">${esc(metaSummary(meta[r.opg_id]))}</td>`;
    if (c === "opg_id") return `<td><button type="button" class="idbtn" translate="no" aria-label="Open details of ${esc(r.opg_id)}">${esc(r.opg_id)}</button></td>`;
    const v = c === "accession" ? accLink(r[c], r) : esc(r[c]);
    return `<td class="${NUM.has(c) ? "num" : ""}" title="${esc(r[c])}">${c === "length" ? fmt(r[c]) : v}</td>`;
  }).join("") + "</tr>").join("");
  writeUrl();
}
function metaSummary(s) {
  try { const m = JSON.parse(s); return Object.entries(m).map(([k, v]) => `${k}: ${typeof v === "object" ? JSON.stringify(v) : v}`).join("; "); }
  catch { return s || ""; }
}
function accLink(acc, r) {
  if (!acc) return "";
  if ((r.source || "").startsWith("NCBI") || /^[A-Z]{1,2}_?\d+\.\d+$/.test(acc))
    return `<a href="https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(acc)}" target="_blank" rel="noopener" translate="no">${esc(acc)}</a>`;
  return `<span translate="no">${esc(acc)}</span>`;
}

async function openDetail(id) {
  const [r] = await q(`SELECT * FROM ${src('genomes')} WHERE opg_id = ${sq(id)}`);
  if (!r) return;
  $("dtitle").textContent = r.opg_id;
  const shown = new Set(["metadata"]);
  const cellOf = (k, v) => k === "accession" ? accLink(v, r) : k === "length" ? `${fmt(v)} bp` : k === "gc" ? `${v}%` : esc(v);
  let html = "";
  for (const [title, keys] of DETAIL_GROUPS) {
    const rows = keys.filter(k => k in r && r[k] !== "" && r[k] !== null);
    keys.forEach(k => shown.add(k));
    if (rows.length) html += `<h3>${esc(title)}</h3><dl>${rows.map(k => `<dt>${esc(k)}</dt><dd>${cellOf(k, r[k])}</dd>`).join("")}</dl>`;
  }
  const rest = Object.keys(r).filter(k => !shown.has(k) && r[k] !== "" && r[k] !== null);
  if (rest.length) html += `<h3>Other</h3><dl>${rest.map(k => `<dt>${esc(k)}</dt><dd>${esc(r[k])}</dd>`).join("")}</dl>`;
  html += `<h3>Records merged into this genome</h3><div id="d-records"><p class="none">Loading…</p></div>`;
  $("dbody").innerHTML = `<div class="dactions"><button type="button" class="btn small" id="d-fasta">Download Sequence</button></div>` + html;
  $("d-fasta").onclick = async e => {
    const b = e.currentTarget; b.disabled = true; b.textContent = "Fetching…";
    try {
      const [s] = await q(`SELECT sequence FROM ${src('sequences')} WHERE opg_id = ${sq(r.opg_id)}`);
      if (!s) throw new Error("not found");
      save(`${r.opg_id}.fasta`, `>${r.opg_id} ${r.accession}\n${s.sequence}\n`); b.textContent = "Saved";
    } catch { b.textContent = "Could not fetch; use the command line"; }
    setTimeout(() => { b.disabled = false; b.textContent = "Download Sequence"; }, 2500);
  };
  $("detail").showModal();
  detailRecords(r.opg_id);
}
async function detailRecords(id) {
  const box = () => $("dtitle").textContent === id ? $("d-records") : null;
  if (!(await ensureRec())) { if (box()) box().innerHTML = `<p class="none">The record list is not available for this release.</p>`; return; }
  const rows = await q(`SELECT accession, source, sub_source, genome_role, complete FROM rec WHERE opg_id = ${sq(id)}
    ORDER BY (genome_role <> 'representative'), source, accession LIMIT 200`);
  if (!box()) return;
  box().innerHTML = rows.length ? `<table><thead><tr><th>Accession</th><th>Source</th><th>Role</th><th>Complete</th></tr></thead><tbody>` +
    rows.map(x => `<tr><td>${accLink(x.accession, x)}</td><td>${esc(x.source)}${x.sub_source && x.sub_source !== x.source ? ` (${esc(x.sub_source)})` : ""}</td>` +
      `<td>${esc(x.genome_role)}</td><td>${esc(x.complete)}</td></tr>`).join("") + `</tbody></table>` : `<p class="none">No record found.</p>`;
}

// ── accession 찾기: 대표가 아닌 accession, 제외된 accession도 all/record_index에서 찾는다 ──
let recState = null;                                   // null = 아직 안 읽음, Promise<boolean>
function ensureRec() {
  recState ??= conn.query(`CREATE TABLE rec AS SELECT * FROM ${src('record_index')}`).then(() => true, e => { console.warn("record index", e); return false; });
  return recState;
}
async function lookup(id) {
  const t = $("q").value.trim(), box = $("lookup");
  if (t.length < 4 || /\s/.test(t)) { box.hidden = true; return; }
  if (!(await ensureRec()) || id !== runId) { box.hidden = true; return; }
  const key = t.replace(/\.\d+$/, "").toLowerCase();
  let rows = await q(`SELECT * FROM rec WHERE acc_key = ${sq(key)} OR lower(accession) = ${sq(t.toLowerCase())} ORDER BY (opg_id = ''), accession LIMIT 6`);
  if (!rows.length && key.length >= 6) rows = await q(`SELECT * FROM rec WHERE acc_key LIKE ${sq(key.replace(/[%_]/g, "") + "%")} ORDER BY (opg_id = ''), accession LIMIT 6`);
  if (id !== runId) return;
  if (!rows.length) { box.hidden = true; return; }
  box.innerHTML = rows.map(r => {
    const acc = `<code translate="no">${esc(r.accession)}</code> (${esc(r.source)})`;
    if (r.opg_id) return `<p>${acc} is in <code translate="no">${esc(r.opg_id)}</code> as: ${esc(r.genome_role)}.` +
      `<button type="button" class="link" data-show="${esc(r.opg_id)}">Show this genome</button></p>`;
    if (r.status === "removed" && !r.not_in_set_reason && r.removed_step === "step2")
      return `<p>${acc} was left out during curation because ${esc(REMOVED[r.removed_reason] || r.removed_reason)}.</p>`;
    return `<p>${acc} is in the full database but not in the complete set: ${esc(r.not_in_set_reason || r.genome_role)}.</p>`;
  }).join("");
  box.hidden = false;
}

// ── 내려받기 (브라우저) ──────────────────────────────────────────────────────
function save(name, text, type = "text/plain") {
  const a = Object.assign(document.createElement("a"), { href: URL.createObjectURL(new Blob([text], { type })), download: name });
  document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}
const cell = v => String(v ?? "").replace(/[\t\n\r]/g, " ");
const fileStem = n => `openphageome_${version || "data"}_${n}genomes`;
async function downloadTsv() {
  const cur = await settle();
  if (!cur) return;                                   // 조건문 오류: 화면에 이미 표시됨
  const W = cur.where ? `WHERE ${cur.where}` : "";
  $("dl-tsv").disabled = true; showMsg("Preparing metadata…");
  try {
    const rows = await q(`SELECT * FROM ${src('genomes')} ${W} ORDER BY opg_id`);
    const cols = rows.length ? Object.keys(rows[0]) : [];
    save(`${fileStem(rows.length)}.tsv`, [cols.join("\t"), ...rows.map(r => cols.map(c => cell(r[c])).join("\t"))].join("\n") + "\n",
      "text/tab-separated-values");
    showMsg(`Saved metadata of ${fmt(rows.length)} genomes.`);
  } catch (e) { showMsg(`The download failed: ${String(e.message || e).split("\n")[0]} Try again, or use the command line.`); }
  $("dl-tsv").disabled = false;
}
async function downloadFasta() {
  const cur = await settle();
  if (!cur) return;
  const { where, n, bp } = cur;
  if (n > FASTA_MAX_GENOMES || bp > FASTA_MAX_BP) {
    showMsg(`${fmt(n)} genomes (${size(bp)}) is too large for a browser download; the limit is ${fmt(FASTA_MAX_GENOMES)} genomes or ` +
      `${FASTA_MAX_BP / 1e6}\u00a0Mbp. Copy the command below to download this selection.`);
    setCli(true);
    return;
  }
  $("dl-fa").disabled = true; showMsg("Fetching sequences…");
  try {
    const ids = await q(`SELECT opg_id FROM g ${where ? "WHERE " + where : ""} ORDER BY opg_id`);
    const rows = await q(`SELECT opg_id, sequence FROM ${src('sequences')} WHERE opg_id IN (${ids.map(r => sq(r.opg_id)).join(",")}) ORDER BY opg_id`);
    save(`${fileStem(rows.length)}.fasta`, rows.map(r => `>${r.opg_id}\n${r.sequence}\n`).join(""));
    showMsg(rows.length === ids.length ? `Saved sequences of ${fmt(rows.length)} genomes.`
      : `Only ${fmt(rows.length)} of ${fmt(ids.length)} sequences were found. Use the command line and report this.`);
  } catch (e) { showMsg(`The download failed: ${String(e.message || e).split("\n")[0]} Try again, or use the command line.`); }
  $("dl-fa").disabled = false;
}
function setCli(open) {
  $("clipanel").hidden = !open;
  $("cli-toggle").setAttribute("aria-expanded", String(open));
}

// ── About ───────────────────────────────────────────────────────────────────
async function fillAbout(summary) {
  const fig = [[fmt(state.total), "complete genomes"]];
  if (summary.all) fig.push([fmt(summary.all.unique_sequences), "unique sequences in the full database"], [fmt(summary.all.records), "source records"]);
  fig.push([String(SRC.length), "source databases"]);
  $("about-figures").innerHTML = fig.map(([v, k]) => `<div><b>${v}</b><span>${esc(k)}</span></div>`).join("");
  if (summary.criteria && summary.criteria.complete) {
    $("about-criteria").innerHTML = `<p>CheckV and geNomad were not re-run. A record is complete when its source’s own annotation meets the rule; ` +
      `a sequence is complete when any identical record is.</p><div class="tablewrap flat"><table><thead><tr><th>Source</th><th>Rule</th></tr></thead><tbody>` +
      Object.entries(summary.criteria.complete).map(([k, v]) => `<tr><td translate="no">${esc(k)}</td><td>${esc(v.replace(/>=/g, "≥"))}</td></tr>`).join("") + `</tbody></table></div>`;
  }
  try {
    const text = await (await fetch(DATA + "SOURCES.tsv")).text();
    const [head, ...lines] = text.trim().split("\n").map(l => l.split("\t"));
    const ix = k => head.indexOf(k);
    $("about-sources").tBodies[0].innerHTML = lines.map(l => `<tr><td><a href="${esc(l[ix("url")])}" target="_blank" rel="noopener">${esc(l[ix("name")])}</a></td>` +
      `<td>${esc(l[ix("retrieved")])}</td><td>${esc(l[ix("short")] ?? l[ix("license")])}</td><td>${esc(l[ix("cite")])}</td></tr>`).join("");
  } catch {
    $("about-sources").tBodies[0].innerHTML = `<tr><td colspan="4">The source table could not be loaded. See the full terms below.</td></tr>`;
  }
}

// ── Statistics: 분포 하나 = 항목 하나. 새 분포는 이 목록에 한 줄 추가 ─────────
// hist의 bins: 고를 수 있는 구간. log = 길이가 10배 될 때마다의 구간 수, lin = 구간 폭(그 칸의 단위).
const STATS = [
  { title: "Genome length distribution", wide: true, type: "hist", xlabel: "Genome length", col: "length", show: kb, noun: "length", def: 2,
    bins: [{ log: 4 }, { log: 8 }, { log: 16 }, { log: 32 }, { lin: 2000 }, { lin: 5000 }, { lin: 10000 }, { lin: 20000 }] },
  { title: "GC content distribution", type: "hist", xlabel: "GC content", col: "gc", show: v => `${+v.toFixed(1)}%`, noun: "GC", def: 1,
    bins: [{ lin: 0.5 }, { lin: 1 }, { lin: 2 }, { lin: 5 }] },
  { title: "Genomes by class", sub: "ICTV class of each genome, under its current name.", type: "bar", top: 12,
    sql: W => `SELECT class AS k, count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY 2 DESC` },
  { title: "Genomes by Baltimore group", sub: "From the molecule type the source reports; from the class when that is missing.", type: "bar",
    sql: W => `SELECT baltimore AS k, count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY (k = ''), k` },
  { title: "Genomes by source database", sub: "A genome merged from several sources is counted once in each of them.", type: "bar", labelEmpty: "",
    sql: W => `SELECT * FROM (${SRC.map(s => `SELECT '${s}' AS k, count(*) FILTER (WHERE sources LIKE '%${s}%') AS n FROM g ${W}`).join(" UNION ALL ")})` },
  { title: "Genomes by family", sub: "Family as each source gives it, so earlier and current names can both appear.", type: "bar", top: 15,
    sql: W => `SELECT family AS k, count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY 2 DESC` },
  { title: "Genomes by host assignment method", sub: "How the source assigned the phage host.", type: "bar", top: 10,
    sql: W => `SELECT host_method AS k, count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY 2 DESC`, labelEmpty: "No host" },
  { title: "Genomes by host genus", sub: "Genus of the phage host. Genomes without a host genus are left out.", type: "bar", top: 30, needs: "host_genus",
    sql: W => `SELECT host_genus AS k, count(*) AS n FROM g ${cond(W, "host_genus <> ''")} GROUP BY 1 ORDER BY 2 DESC` },
  { title: "Genomes by number of host genera", sub: "Distinct host genera among the source records merged into one genome.", type: "bar", needs: "n_host_genera",
    sql: W => `SELECT CASE WHEN n_host_genera >= 3 THEN '3 or more' WHEN n_host_genera = 0 THEN 'No host genus' ELSE CAST(n_host_genera AS VARCHAR) END AS k,
      count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY min(n_host_genera)` },
];
// 히스토그램의 다섯 수 요약 (최소, Q1, 중앙값, Q3, 최대): 값은 그림 위 한 줄에, 위치는 그림 안 세로선으로.
const FIVE = [["lo", "Min", "edge"], ["q1", "Q1", "quart"], ["med", "Median", "med"], ["q3", "Q3", "quart"], ["hi", "Max", "edge"]];
async function fiveNumbers(st, W) {
  const c = `"${st.col}"`;
  const [r] = await q(`SELECT count(*) AS n, min(${c}) AS lo, quantile_cont(${c}, 0.25) AS q1, median(${c}) AS med, ` +
    `quantile_cont(${c}, 0.75) AS q3, max(${c}) AS hi FROM g ${cond(W, `${c} > 0`)}`);
  return r && r.n ? Object.fromEntries(FIVE.map(([k]) => [k, Number(r[k])])) : null;
}
function cond(W, extra) { return W ? `${W} AND ${extra}` : `WHERE ${extra}`; }
function niceStep(max) {
  const raw = max / 4, mag = 10 ** Math.floor(Math.log10(Math.max(raw, 1)));
  return [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => s >= raw) || mag * 10;
}
function barChart(st, rows) {
  let data = rows.map(r => ({ k: r.k === "" || r.k === null ? (st.labelEmpty ?? "Not assigned") : String(r.k), n: r.n }));
  if (st.top && data.length > st.top) {
    const rest = data.slice(st.top);
    data = [...data.slice(0, st.top), { k: `Other (${fmt(rest.length)})`, n: rest.reduce((s, r) => s + r.n, 0) }];
  }
  const max = Math.max(1, ...data.map(d => d.n)), total = data.reduce((s, d) => s + d.n, 0) || 1;
  return `<div class="hbar" role="list">` + data.map(d => `<div class="row" role="listitem"><span class="lab" title="${esc(d.k)}">${esc(d.k)}</span>` +
    `<span class="track"><span class="bar" style="width:${(100 * d.n / max).toFixed(2)}%" tabindex="0" data-tip-k="${esc(d.k)}" ` +
    `data-tip-v="${fmt(d.n)} genomes, ${(100 * d.n / total).toFixed(1)}%"></span></span><span class="val">${fmt(d.n)}</span></div>`).join("") + `</div>`;
}

// 히스토그램의 구간: b번째 구간은 [edge(b), edge(b+1)). 값 v가 놓이는 자리(구간 단위)는 at(v).
const binOf = st => st.bins[st.cur ?? st.def];
const round0 = s => s.replace(/\.0(?=\D)/, "");                       // "5.0 kb" → "5 kb"
const binLabel = (st, o) => o.log ? `${o.log} bins` : round0(st.show(o.lin));
const binSub = (st, o) => `Each bar is one ${st.noun} bin: ` + (o.log ? `${o.log} bins per tenfold ${st.noun} (log scale).` : `${round0(st.show(o.lin))} wide.`);
const histSql = (st, o, W) => `SELECT CAST(floor(${o.log ? `log10("${st.col}") * ${o.log}` : `"${st.col}" / ${o.lin}`}) AS INTEGER) AS b, count(*) AS n ` +
  `FROM g ${cond(W, `"${st.col}" > 0`)} GROUP BY 1 ORDER BY 1`;
const edge = (o, b) => o.log ? 10 ** (b / o.log) : b * o.lin;
const at = (o, v) => o.log ? Math.log10(v) * o.log : v / o.lin;
function axisTicks(o, from, to) {
  if (o.log) {                                             // 1, 2, 5, 10, 20, 50, … 범위가 넓으면 10의 거듭제곱만
    const all = [];
    for (let d = Math.floor(Math.log10(from)); d <= Math.ceil(Math.log10(to)); d++) for (const m of [1, 2, 5]) all.push(m * 10 ** d);
    const inside = all.filter(v => v >= from && v <= to);
    return inside.length > 10 ? inside.filter(v => /^1/.test(String(v))) : inside;
  }
  const raw = (to - from) / 7, mag = 10 ** Math.floor(Math.log10(raw)), step = [1, 2, 5, 10].map(m => m * mag).find(s => s >= raw);
  const out = [];
  for (let v = Math.ceil(from / step) * step; v <= to + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}
function histChart(st, rows, five) {
  const o = binOf(st), by = new Map(rows.map(r => [Number(r.b), r.n]));
  const lo = Math.min(...by.keys());
  let hi = Math.max(...by.keys()), note = "", over = 0;
  if (o.lin) {                                             // 선형 눈금의 길고 거의 빈 꼬리: 99%가 들어오는 구간까지만 그린다
    const all = rows.reduce((s, r) => s + r.n, 0);
    let acc = 0, cut = hi;
    for (let b = lo; b <= hi; b++) { acc += by.get(b) || 0; if (acc >= all * 0.99) { cut = Math.max(b, lo + 19); break; } }
    if (hi - cut > 0.25 * (hi - lo + 1)) {                 // 꼬리가 그림의 1/4을 넘을 때만
      for (let b = cut + 1; b <= hi; b++) over += by.get(b) || 0;
      hi = cut; note = `${fmt(over)} genomes at ${round0(st.show(edge(o, hi + 1)))} or above are not drawn here; they are in the table.`;
    }
  }
  const bins = []; for (let b = lo; b <= hi; b++) bins.push({ b, n: by.get(b) || 0 });
  const max = Math.max(...bins.map(x => x.n)), step = niceStep(max), top = Math.ceil(max / step) * step;
  const total = bins.reduce((s, x) => s + x.n, 0) + over;
  const yticks = []; for (let t = 0; t <= top; t += step) yticks.push(t);
  const lab = b => `${st.show(edge(o, b))} to ${st.show(edge(o, b + 1))}`;
  const span = hi + 1 - lo, tickText = v => v === 0 ? "0" : round0(st.show(v));
  const xs = axisTicks(o, edge(o, lo), edge(o, hi + 1)).map(v => [(at(o, v) - lo) / span, tickText(v)]);
  const dense = bins.length > 60;
  const marks = five ? FIVE.map(([k, , cls]) => [(at(o, five[k]) - lo) / span, cls]).filter(([f]) => f >= 0 && f <= 1) : [];
  const legend = five ? `<dl class="five">` + FIVE.map(([k, name, cls]) => `<div><dt><i class="${cls}" aria-hidden="true"></i>${name}</dt>` +
    `<dd>${esc(round0(st.show(five[k])))}</dd></div>`).join("") + `</dl>` : "";
  return legend + `<div class="hist${dense ? " dense" : ""}">` + yticks.map(t => `<div class="grid" style="bottom:${(100 * t / top).toFixed(2)}%"><span>${fmt(t)}</span></div>`).join("") +
    `<div class="bars">` + bins.map(x => `<div class="col${x.n ? "" : " z"}" style="height:${(100 * x.n / top).toFixed(2)}%"${dense ? "" : ` tabindex="0"`} ` +
      `data-tip-k="${esc(lab(x.b))}" data-tip-v="${fmt(x.n)} genomes, ${(100 * x.n / total).toFixed(1)}%"></div>`).join("") + `</div>` +
    marks.map(([f, cls]) => `<span class="mark ${cls}" style="left:${(100 * f).toFixed(2)}%" aria-hidden="true"></span>`).join("") + `</div>` +
    `<div class="xaxis" aria-hidden="true">${xs.map(([f, t]) => `<span class="${f < .03 ? "l" : f > .97 ? "r" : ""}" style="left:${(100 * f).toFixed(2)}%">${esc(t)}</span>`).join("")}</div>` +
    `<div class="xlabel">${esc(st.xlabel)}${o.log ? " (log scale)" : ""}</div>` + (note ? `<p class="histnote">${esc(note)}</p>` : "") +
    `<details><summary>Show as table</summary><table><thead><tr><th>${esc(st.xlabel)}</th><th>Genomes</th></tr></thead><tbody>` +
    bins.map(x => `<tr><td>${esc(lab(x.b))}</td><td class="num">${fmt(x.n)}</td></tr>`).join("") +
    (over ? `<tr><td>${esc(round0(st.show(edge(o, hi + 1))))} or above</td><td class="num">${fmt(over)}</td></tr>` : "") + `</tbody></table></details>`;
}
function binSelect(st, i) {
  const opt = k => `<option value="${k}"${k === (st.cur ?? st.def) ? " selected" : ""}>${esc(binLabel(st, st.bins[k]))}</option>`;
  const idx = st.bins.map((_, k) => k), logs = idx.filter(k => st.bins[k].log), lins = idx.filter(k => st.bins[k].lin);
  const body = logs.length ? `<optgroup label="Log scale, per tenfold ${st.noun}">${logs.map(opt).join("")}</optgroup>` +
    `<optgroup label="Linear, bin width">${lins.map(opt).join("")}</optgroup>` : lins.map(opt).join("");
  return `<label class="binsel">${logs.length ? "Binning" : "Bin width"} <select data-stat="${i}">${body}</select></label>`;
}
let statsKey = null, statsW = "";
async function drawStat(i, key) {
  const st = STATS[i], box = $(`stat-${i}`);
  if (st.needs && !state.allCols.includes(st.needs)) { box.closest(".stat").hidden = true; return; }
  if (st.type === "hist") $(`stat-sub-${i}`).textContent = binSub(st, binOf(st));
  try {
    const rows = await q(st.type === "hist" ? histSql(st, binOf(st), statsW) : st.sql(statsW));
    const five = st.type === "hist" ? await fiveNumbers(st, statsW) : null;
    if (statsKey !== key) return;
    box.innerHTML = !rows.length || rows.every(r => !r.n) ? `<p class="none">No genome in this selection.</p>`
      : st.type === "hist" ? histChart(st, rows, five) : barChart(st, rows);
  } catch (e) { box.innerHTML = `<p class="none">This chart could not be computed.</p>`; console.error(e); }
}
async function drawStats() {
  const sel = document.querySelector("#stat-scope input:checked").value === "sel";
  const where = sel && lastWhere ? lastWhere.where : "";
  const key = where + "|" + sel;
  $("stat-scope-text").textContent = sel
    ? (where ? `${fmt(lastWhere.n)} genomes that match the conditions set in Browse.` : "No condition is set in Browse, so this is every genome.")
    : `All ${fmt(state.total)} genomes of the complete set.`;
  if (key === statsKey) return;
  statsKey = key; statsW = where ? `WHERE ${where}` : "";
  const grid = $("stats");
  if (!grid.children.length)
    grid.innerHTML = STATS.map((st, i) => `<article class="stat${st.wide ? " wide" : ""}"><div class="stathd"><div><h2>${esc(st.title)}</h2>` +
      `<p class="sub" id="stat-sub-${i}">${esc(st.sub || "")}</p></div>${st.type === "hist" ? binSelect(st, i) : ""}</div>` +
      `<div id="stat-${i}"><p class="none">Loading…</p></div></article>`).join("");
  grid.style.opacity = ".55";                                         // 다시 계산하는 동안 이전 그림 유지
  await Promise.all(STATS.map((_, i) => drawStat(i, key)));
  if (statsKey === key) grid.style.opacity = "";
}
function initTooltip() {
  const tip = $("tip");
  const show = (el, x, y) => {
    tip.replaceChildren(Object.assign(document.createElement("b"), { textContent: el.dataset.tipV }), document.createElement("br"),
      document.createTextNode(el.dataset.tipK));
    tip.hidden = false;
    const r = tip.getBoundingClientRect();
    tip.style.left = Math.max(6, Math.min(x + 12, innerWidth - r.width - 6)) + "px";
    tip.style.top = Math.max(6, y - r.height - 10) + "px";
  };
  document.addEventListener("pointermove", e => { const el = e.target.closest?.("[data-tip-k]"); el ? show(el, e.clientX, e.clientY) : (tip.hidden = true); });
  document.addEventListener("focusin", e => { const el = e.target.closest?.("[data-tip-k]"); if (el) { const r = el.getBoundingClientRect(); show(el, r.left + r.width / 2, r.top); } });
  document.addEventListener("focusout", () => { tip.hidden = true; });
}

// ── Training Sets: training_sets.json의 항목마다 조건 하나 ────────────────────
async function drawSubsets() {
  let list = [];
  try { list = (await (await fetch("training_sets.json", { cache: "no-store" })).json()).sets || []; } catch { /* 파일 없음 */ }
  if (!list.length) { $("subsets").innerHTML = `<p class="none">No training set has been published yet.</p>`; return; }
  $("subsets").innerHTML = list.map((d, i) => `<article class="subset"><h2>${esc(d.title || d.name)}` +
    `${d.example ? `<span class="tag">Example</span>` : ""}<span class="n" id="sub-n-${i}"></span></h2>` +
    `<p>${esc(d.purpose || "")}${d.added ? ` Added ${esc(d.added)}.` : ""}</p>` +
    `<div class="cmdrow"><span class="cmdlab">SQL condition</span><code translate="no">${esc(d.where)}</code><button type="button" class="copy" data-text="${esc(d.where)}">Copy</button></div>` +
    `<div class="cmdrow"><span class="cmdlab">Command</span><code translate="no" id="sub-cli-${i}">${esc(cliFor(d.where, d.name))}</code><button type="button" class="copy" data-copy="sub-cli-${i}">Copy</button></div>` +
    `<div class="actions"><a class="btn small" href="#/browse?adv=${encodeURIComponent(d.where)}">Open in Browse</a>` +
    (d.links || []).map(l => `<a href="${esc(l.url)}" target="_blank" rel="noopener">${esc(l.label)}</a>`).join("") + `</div></article>`).join("");
  list.forEach(async (d, i) => {
    try {
      const [c] = await q(`SELECT count(*) AS n, coalesce(sum(length),0) AS bp FROM g WHERE ${d.where}`);
      $(`sub-n-${i}`).textContent = `${fmt(c.n)} genomes, ${size(c.bp)}`;
    } catch { $(`sub-n-${i}`).textContent = "This condition cannot be run on this release"; }
  });
}

// ── 탭 ──────────────────────────────────────────────────────────────────────
function showTab(tab) {
  currentTab = tab;
  for (const v of document.querySelectorAll(".view")) v.hidden = v.id !== `view-${tab}`;
  for (const a of document.querySelectorAll(".tabs a")) a.dataset.tab === tab ? a.setAttribute("aria-current", "page") : a.removeAttribute("aria-current");
  document.title = `${{ browse: "Browse", training: "Training Sets", about: "About", statistics: "Statistics" }[tab]} | OpenPhageome ${version}`.trim();
  if (tab === "statistics" && state.ready) drawStats();
}
async function route() {
  const { tab, params } = parseHash();
  const changed = state.ready && params.toString() !== stateToParams().toString();
  if (changed) paramsToState(params);
  const tabChanged = tab !== currentTab;
  showTab(tab);
  if (changed) await refresh(false);
  if (tabChanged) scrollTo(0, 0);
  writeUrl();
}

// ── 시작 ────────────────────────────────────────────────────────────────────
async function init() {
  showTab(parseHash().tab);
  initTooltip();
  $("link-data").href = DATA.includes("huggingface.co/datasets/") ? DATA.replace(/\/resolve\/main\/.*$/, "") : DATA;
  for (const a of document.querySelectorAll("a.rel")) { a.href = DATA + a.dataset.rel; a.target = "_blank"; a.rel = "noopener"; }
  $("exporter").href = DATA + "opg_export.py";
  for (const el of document.querySelectorAll(".exticon"))               // site/icons/<이름>.svg 가 있으면 그 그림으로 (make site가 목록을 config에 적음)
    if ((cfg.icons || []).includes(el.dataset.icon)) el.innerHTML = `<img src="icons/${el.dataset.icon}.svg" alt="" height="20">`;

  conn = await openDuckDB();
  await conn.query(`CREATE TABLE g AS SELECT * EXCLUDE (metadata) FROM ${src('genomes')}`);
  state.allCols = (await q(`SELECT column_name AS c FROM (DESCRIBE SELECT * FROM ${src('genomes')})`)).map(r => r.c);
  state.cols = DEFAULT_COLS.filter(c => state.allCols.includes(c));

  let summary = {};
  try { summary = await (await fetch(DATA + "summary.json")).json(); } catch { /* 없어도 됨 */ }
  const [tot] = await q(`SELECT count(*) AS n FROM g`);
  state.total = tot.n;
  version = summary.version || "";
  $("ver").textContent = version;
  $("lead-title").textContent = `Search ${fmt(tot.n)} complete bacteriophage genomes`;
  $("foot").innerHTML = `<p>Data: <code translate="no">${esc(REF)}</code>. Complete means each source’s own completeness annotation; ` +
    `duplicates are merged at 99% identity (MMseqs2) and across circular rotations (minimap2).</p>` +
    `<p>Sequences and source metadata keep each source’s terms. Cite the sources of the records you use: ` +
    `<a href="${DATA}LICENSE.md" target="_blank" rel="noopener">sources, licenses and citations</a>.</p>`;

  for (const f of FACETS) {
    if (!active(f)) { $(f.box).closest(".fgroup").querySelector(`#${f.box}`).hidden = true; continue; }
    if (f.kind === "sources") f.values = SRC;
    else if (!f.top) f.values = (await q(`SELECT "${f.col}" AS v, count(*) AS n FROM g GROUP BY 1 ORDER BY ${f.order === "name" ? `(v = ''), v` : "2 DESC"}`)).map(r => r.v ?? "");
  }
  if (!state.allCols.includes("host_genus")) $("fg-hostgenus").firstElementChild.textContent = "Phage host";
  $("colpick").innerHTML = state.allCols.map(c => `<label><input type="checkbox" value="${c}"${state.cols.includes(c) ? " checked" : ""}> ${esc(c)}</label>`).join("");
  $("presets").innerHTML = PRESETS.map(([name]) => `<button type="button" data-preset="${name}" aria-pressed="${name === "Default"}">${name}</button>`).join("");
  fillAbout(summary);
  drawSubsets();

  // 이벤트
  const later = () => { clearTimeout(timer); timer = setTimeout(() => refresh(), 300); };
  for (const el of [$("filters"), $("q")]) { el.addEventListener("input", later); el.addEventListener("change", later); }
  const reset = () => { document.querySelectorAll("#filters input, #filters textarea, #q").forEach(i => i.type === "checkbox" ? (i.checked = false) : (i.value = "")); refresh(); };
  $("reset").onclick = reset; $("empty-reset").onclick = reset;
  $("colpick").addEventListener("change", () => {
    const on = new Set(checked("colpick"));
    state.cols = state.allCols.filter(c => on.has(c));
    if (!state.cols.includes("opg_id")) state.cols.unshift("opg_id");
    $("presets").querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", "false"));
    refresh(false);
  });
  $("presets").addEventListener("click", e => {
    const name = e.target.closest("button")?.dataset.preset; if (!name) return;
    const want = PRESETS.find(p => p[0] === name)[1];
    state.cols = want ? want.filter(c => state.allCols.includes(c)) : [...state.allCols];
    $("colpick").querySelectorAll("input").forEach(i => { i.checked = state.cols.includes(i.value); });
    $("presets").querySelectorAll("button").forEach(b => b.setAttribute("aria-pressed", String(b.dataset.preset === name)));
    refresh(false);
  });
  $("lookup").addEventListener("click", e => { const id = e.target.closest("[data-show]")?.dataset.show; if (id) { $("q").value = id; refresh(); } });
  document.addEventListener("click", e => { const d = document.querySelector(".colpick"); if (d.open && !d.contains(e.target)) d.open = false; });
  $("tbl").tHead.addEventListener("click", e => {
    const c = e.target.closest("button")?.dataset.col; if (!c) return;
    state.dir = state.sort === c && state.dir === "ASC" ? "DESC" : "ASC"; state.sort = c; refresh(false);
  });
  $("tbl").tBodies[0].addEventListener("click", e => { if (!e.target.closest("a")) { const id = e.target.closest("tr")?.dataset.id; if (id) openDetail(id); } });
  $("detail").addEventListener("click", e => { if (e.target === $("detail")) $("detail").close(); });
  const turn = d => { state.page += d; refresh(false).then(() => $("tablewrap").scrollTo(0, 0)); };
  $("prev").onclick = () => turn(-1); $("next").onclick = () => turn(1);
  $("dl-tsv").onclick = downloadTsv; $("dl-fa").onclick = downloadFasta;
  $("cli-toggle").onclick = () => setCli($("clipanel").hidden);
  $("stat-scope").addEventListener("change", drawStats);
  $("stats").addEventListener("change", e => {                         // 히스토그램 구간 바꾸기: 그 그림만 다시
    const i = e.target.closest("select[data-stat]")?.dataset.stat; if (i === undefined) return;
    STATS[i].cur = Number(e.target.value); drawStat(Number(i), statsKey);
  });
  $("to-stats").addEventListener("click", () => {                      // 지금 고른 조건의 통계로
    document.querySelector(`#stat-scope input[value=${buildWhere() ? "sel" : "all"}]`).checked = true;
  });
  document.querySelector(".brand").addEventListener("click", () => scrollTo(0, 0));
  document.addEventListener("click", async e => {
    const b = e.target.closest(".copy"); if (!b) return;
    await navigator.clipboard.writeText(b.dataset.text ?? $(b.dataset.copy).textContent); b.textContent = "Copied"; setTimeout(() => (b.textContent = "Copy"), 1400);
  });
  addEventListener("hashchange", route);

  if (matchMedia("(max-width: 900px)").matches) document.querySelectorAll(".fgroup").forEach(d => { d.open = false; });   // 좁은 화면: 결과가 먼저 보이게
  state.ready = true;
  const { params } = parseHash();
  paramsToState(params);
  await refresh(false);
  if (currentTab === "statistics") drawStats();
}

init().catch(e => {
  $("count").textContent = "The genome table could not be loaded";
  showMsg(`${String(e.message || e).split("\n")[0]} Reload the page; if it keeps failing, the data host may be unreachable.`);
  console.error(e);
});
