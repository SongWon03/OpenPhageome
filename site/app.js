// OpenPhageome web: DuckDB-WASM reads complete/genomes.parquet; every filter becomes one SQL condition,
// and that same condition drives the table, the in-browser downloads and the command-line export.

const cfg = await (await fetch("config.json", { cache: "no-store" })).json();
const DATA = new URL(cfg.data_url.replace(/\/?$/, "/"), location.href).href;      // release folder (HTTP)
const REF = cfg.release_ref || DATA.replace(/\/$/, "");                             // release path for opg_export.py
// 오프라인 시험(test_tsv)에서만 parquet 대신 같은 내용의 TSV를 읽는다. 공개 사이트는 항상 parquet.
const EXT = cfg.test_tsv ? "tsv" : "parquet";
const G_URL = DATA + `complete/genomes.${EXT}`, S_URL = DATA + `complete/sequences.${EXT}`;
const src = f => cfg.test_tsv ? `read_csv('${f}.tsv', delim='\t', header=true, quote='', escape='', all_varchar=false)`
                              : `read_parquet('${f}.parquet')`;
const PAGE = 50, FASTA_MAX_GENOMES = 2000, FASTA_MAX_BP = 150e6;

const DEFAULT_COLS = ["opg_id", "accession", "description", "length", "baltimore", "gc", "class", "family",
  "isolation_host", "phage_host", "sample_host", "lifestyle", "complete_rule", "n_sequences", "sources", "metadata"];
const NUM = new Set(["length", "gc", "n_sequences", "n_records"]);
const $ = id => document.getElementById(id);
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const sq = s => "'" + String(s).replace(/'/g, "''") + "'";                         // SQL string literal
const fmt = n => Number(n).toLocaleString("en-US");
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
  return db.connect();
}
let conn;
async function q(sql) {
  const t = await conn.query(sql);
  return t.toArray().map(r => { const o = r.toJSON(); for (const k in o) o[k] = plain(o[k]); return o; });
}

// ── 조건 → SQL ──────────────────────────────────────────────────────────────
const state = { sort: "opg_id", dir: "ASC", page: 0, cols: [...DEFAULT_COLS], allCols: [] };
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
const size = bp => bp >= 1e7 ? `${fmt(Math.round(bp / 1e6))} Mbp` : bp >= 1e4 ? `${(bp / 1e6).toFixed(2)} Mbp` : `${fmt(bp)} bp`;

function buildWhere() {
  const c = [], t = $("q").value.trim(), host = $("host").value.trim(), adv = $("adv").value.trim();
  if (t) c.push(`(opg_id ILIKE ${like(t)} OR accession ILIKE ${like(t)} OR description ILIKE ${like(t)})`);
  const src = checked("f-sources");
  if (src.length) c.push(src.length === 1 ? `sources LIKE ${like(src[0])}` : `(${src.map(s => `sources LIKE ${like(s)}`).join(" OR ")})`);
  for (const [box, col] of [["f-baltimore", "baltimore"], ["f-class", "class"], ["f-lifestyle", "lifestyle"], ["f-basis", "phage_basis"]]) {
    const v = checked(box); if (v.length) c.push(inList(col, v));
  }
  const num = id => { const v = $(id).value.trim(); return v === "" ? null : Number(v); };
  const lmin = num("len-min"), lmax = num("len-max"), gmin = num("gc-min"), gmax = num("gc-max");
  if (lmin !== null) c.push(`length >= ${Math.round(lmin * 1000)}`);
  if (lmax !== null) c.push(`length <= ${Math.round(lmax * 1000)}`);
  if (gmin !== null) c.push(`gc >= ${gmin}`);
  if (gmax !== null) c.push(`gc <= ${gmax}`);
  if (host) c.push(`phage_host ILIKE ${like(host)}`);
  if (adv) c.push(`(${adv})`);
  return c.join(" AND ");
}
const shellDq = s => '"' + s.replace(/(["\\$`])/g, "\\$1") + '"';
function cliFor(where) {
  const name = (checked("f-class")[0] || "subset").toLowerCase().replace(/[^a-z0-9]+/g, "_").replace(/^_|_$/g, "") || "subset";
  return `python opg_export.py --release ${REF} \\\n    --where ${shellDq(where)} \\\n    --out ${name}`;
}

// ── 화면 ────────────────────────────────────────────────────────────────────
function facet(box, rows, labelOf = v => v || "(none)") {
  $(box).innerHTML = rows.map(r => `<label><input type="checkbox" value="${esc(r.v)}"> ${esc(labelOf(r.v))}<span class="n">${fmt(r.n)}</span></label>`).join("");
}
function showMsg(t) { $("msg").hidden = !t; $("msg").textContent = t || ""; }

let lastWhere = null, runId = 0;
async function refresh(resetPage = true) {
  const where = buildWhere(), W = where ? `WHERE ${where}` : "", id = ++runId;
  if (resetPage) state.page = 0;
  $("where").textContent = where || "(all genomes)";
  $("cli").textContent = cliFor(where);
  try {
    const [cnt] = await q(`SELECT count(*) AS n, coalesce(sum(length),0) AS bp FROM g ${W}`);
    if (id !== runId) return;
    lastWhere = { where, n: cnt.n, bp: cnt.bp };
    $("count").textContent = `${fmt(cnt.n)} genomes · ${size(cnt.bp)}`;
    $("dl-fa").disabled = !cnt.n; $("dl-tsv").disabled = !cnt.n;
    const cls = await q(`SELECT class AS v, count(*) AS n FROM g ${W} GROUP BY 1 ORDER BY 2 DESC LIMIT 8`);
    $("classbars").innerHTML = cls.map(r => `<div><span>${esc(r.v || "(no class)")}</span><span class="n">${fmt(r.n)}</span><i><b style="width:${(100 * r.n / cnt.n).toFixed(1)}%"></b></i></div>`).join("");
    showMsg("");
    await drawTable(W, cnt.n);
  } catch (e) {
    if (id !== runId) return;
    $("count").textContent = "Condition error";
    showMsg(String(e.message || e).split("\n")[0]);
    $("tbl").tBodies[0].innerHTML = "";
  }
}

async function drawTable(W, n) {
  const cols = state.cols.filter(c => c !== "metadata");
  const rows = await q(`SELECT ${cols.map(c => `"${c}"`).join(", ")} FROM g ${W} ORDER BY "${state.sort}" ${state.dir}, opg_id LIMIT ${PAGE} OFFSET ${state.page * PAGE}`);
  const last = Math.max(0, Math.ceil(n / PAGE) - 1);
  $("page").textContent = `${fmt(state.page + 1)} / ${fmt(last + 1)}`;
  $("prev").disabled = state.page === 0; $("next").disabled = state.page >= last;
  let meta = {};
  if (state.cols.includes("metadata") && rows.length) {             // metadata는 보이는 행만 원본 parquet에서
    const m = await q(`SELECT opg_id, metadata FROM ${src('genomes')} WHERE opg_id IN (${rows.map(r => sq(r.opg_id)).join(",")})`);
    meta = Object.fromEntries(m.map(r => [r.opg_id, r.metadata]));
  }
  $("tbl").tHead.innerHTML = "<tr>" + state.cols.map(c => `<th data-col="${c}"${c === state.sort ? ` aria-sort="${state.dir === "ASC" ? "ascending" : "descending"}"` : ""}>${esc(c)}</th>`).join("") + "</tr>";
  $("tbl").tBodies[0].innerHTML = rows.map(r => `<tr data-id="${esc(r.opg_id)}">` + state.cols.map(c => {
    if (c === "metadata") return `<td class="meta" title="${esc(meta[r.opg_id])}">${esc(metaSummary(meta[r.opg_id]))}</td>`;
    const v = c === "accession" ? accLink(r[c], r) : esc(r[c]);
    return `<td class="${NUM.has(c) ? "num" : ""}" title="${esc(r[c])}">${c === "length" ? fmt(r[c]) : v}</td>`;
  }).join("") + "</tr>").join("");
}
function metaSummary(s) {
  try { const m = JSON.parse(s); return Object.entries(m).map(([k, v]) => `${k}: ${typeof v === "object" ? JSON.stringify(v) : v}`).join(" · "); }
  catch { return s || ""; }
}
function accLink(acc, r) {
  if (!acc) return "";
  if ((r.source || "").startsWith("NCBI") || /^[A-Z]{1,2}_?\d+\.\d+$/.test(acc))
    return `<a href="https://www.ncbi.nlm.nih.gov/nuccore/${encodeURIComponent(acc)}" target="_blank" rel="noopener">${esc(acc)}</a>`;
  return esc(acc);
}

async function openDetail(id) {
  const [r] = await q(`SELECT * FROM ${src('genomes')} WHERE opg_id = ${sq(id)}`);
  if (!r) return;
  $("dtitle").textContent = `${r.opg_id} · ${r.accession}`;
  let metaHtml = "";
  try { metaHtml = `<h3>metadata</h3><pre>${esc(JSON.stringify(JSON.parse(r.metadata), null, 2))}</pre>`; } catch { /* 빈 값 */ }
  $("dbody").innerHTML = "<table>" + Object.entries(r).filter(([k, v]) => k !== "metadata" && v !== "" && v !== null)
    .map(([k, v]) => `<tr><th>${esc(k)}</th><td>${k === "accession" ? accLink(v, r) : esc(v)}</td></tr>`).join("") + "</table>" + metaHtml;
  $("detail").showModal();
}

// ── 내려받기 (브라우저) ──────────────────────────────────────────────────────
function save(name, text, type = "text/plain") {
  const a = Object.assign(document.createElement("a"), { href: URL.createObjectURL(new Blob([text], { type })), download: name });
  document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 4000);
}
const cell = v => String(v ?? "").replace(/[\t\n\r]/g, " ");
async function downloadTsv() {
  const W = lastWhere.where ? `WHERE ${lastWhere.where}` : "";
  $("dl-tsv").disabled = true; showMsg("Preparing metadata…");
  try {
    const rows = await q(`SELECT * FROM ${src('genomes')} ${W} ORDER BY opg_id`);
    const cols = rows.length ? Object.keys(rows[0]) : [];
    save("openphageome_metadata.tsv", [cols.join("\t"), ...rows.map(r => cols.map(c => cell(r[c])).join("\t"))].join("\n") + "\n",
      "text/tab-separated-values");
    showMsg("");
  } catch (e) { showMsg(String(e.message || e)); }
  $("dl-tsv").disabled = false;
}
async function downloadFasta() {
  const { where, n, bp } = lastWhere;
  if (n > FASTA_MAX_GENOMES || bp > FASTA_MAX_BP) {
    showMsg(`${fmt(n)} genomes / ${size(bp)} is more than the browser download allows ` +
      `(${fmt(FASTA_MAX_GENOMES)} genomes or ${FASTA_MAX_BP / 1e6} Mbp). Use the command line above.`);
    return;
  }
  $("dl-fa").disabled = true; showMsg("Fetching sequences…");
  try {
    const ids = await q(`SELECT opg_id FROM g ${where ? "WHERE " + where : ""} ORDER BY opg_id`);
    const rows = await q(`SELECT opg_id, sequence FROM ${src('sequences')} WHERE opg_id IN (${ids.map(r => sq(r.opg_id)).join(",")}) ORDER BY opg_id`);
    save("openphageome_sequences.fasta", rows.map(r => `>${r.opg_id}\n${r.sequence}\n`).join(""));
    showMsg("");
  } catch (e) { showMsg(String(e.message || e)); }
  $("dl-fa").disabled = false;
}

// ── 시작 ────────────────────────────────────────────────────────────────────
async function init() {
  conn = await openDuckDB();
  $("count").textContent = "Loading genome table…";
  await conn.query(`CREATE TABLE g AS SELECT * EXCLUDE (metadata) FROM ${src('genomes')}`);
  state.allCols = (await q(`SELECT column_name AS c FROM (DESCRIBE SELECT * FROM ${src('genomes')})`)).map(r => r.c);
  state.cols = DEFAULT_COLS.filter(c => state.allCols.includes(c));

  let summary = {};
  try { summary = await (await fetch(DATA + "summary.json")).json(); } catch { /* 없어도 됨 */ }
  const [tot] = await q(`SELECT count(*) AS n, sum(n_records) AS r, sum(length) AS bp FROM g`);
  $("ver").textContent = summary.version || "";
  document.title = `OpenPhageome ${summary.version || ""}`;
  $("stats").innerHTML = [[fmt(tot.n), "complete genomes"], [fmt(tot.r), "source records merged"],
    [fmt(Math.round(tot.bp / 1e6)) + " Mbp", "total length"],
    [summary.all ? fmt(summary.all.records) : "", "records in the full database"]]
    .filter(x => x[0]).map(([v, k]) => `<div><b>${v}</b><span>${k}</span></div>`).join("");
  $("links").innerHTML = [["README", "README.md"], ["Column descriptions", "columns.tsv"], ["Sources & licenses", "LICENSE.md"],
    ["Full database (all/)", "all/"], ["Complete set files (complete/)", "complete/"], ["opg_export.py", "opg_export.py"]]
    .map(([t, p]) => `<a href="${DATA + p}" target="_blank" rel="noopener">${t}</a>`).join("");
  $("exporter").href = DATA + "opg_export.py";
  $("foot").innerHTML = `Data: <code>${esc(REF)}</code>. Complete = each source's own completeness annotation (rules in the README); ` +
    `de-duplicated at 99% identity (MMseqs2) and circular rotation (minimap2). ` +
    `Sequences and source metadata keep each source's terms; please cite the sources of the records you use ` +
    `(<a href="${DATA}LICENSE.md" target="_blank" rel="noopener">sources, licenses and citations</a>).`;

  const SRC = ["NCBI", "PhageScope", "MGV", "GPD", "OpenGenome2"];
  const srcN = await q(`SELECT ${SRC.map((s, i) => `count(*) FILTER (WHERE sources LIKE '%${s}%') AS s${i}`).join(", ")} FROM g`);
  facet("f-sources", SRC.map((s, i) => ({ v: s, n: srcN[0]["s" + i] })));
  facet("f-baltimore", await q(`SELECT baltimore AS v, count(*) AS n FROM g GROUP BY 1 ORDER BY (v = ''), v`));
  facet("f-class", await q(`SELECT class AS v, count(*) AS n FROM g GROUP BY 1 ORDER BY 2 DESC`));
  facet("f-lifestyle", await q(`SELECT lifestyle AS v, count(*) AS n FROM g GROUP BY 1 ORDER BY 2 DESC`), v => v || "(not annotated)");
  facet("f-basis", await q(`SELECT phage_basis AS v, count(*) AS n FROM g GROUP BY 1 ORDER BY 2 DESC`),
    v => ({ source: "source (NCBI phage taxa, GPD)", taxonomy: "taxonomy", host: "host (no taxonomy, bacterial host)" }[v] || v));
  $("colpick").innerHTML = state.allCols.map(c => `<label><input type="checkbox" value="${c}"${state.cols.includes(c) ? " checked" : ""}> ${esc(c)}</label>`).join("");

  // 이벤트
  let timer;
  const later = () => { clearTimeout(timer); timer = setTimeout(() => refresh(), 300); };
  $("filters").addEventListener("input", later);
  $("filters").addEventListener("change", later);
  $("reset").onclick = () => { $("filters").querySelectorAll("input,textarea").forEach(i => i.type === "checkbox" ? (i.checked = false) : (i.value = "")); refresh(); };
  $("colpick").addEventListener("change", () => {
    const on = new Set(checked("colpick"));
    state.cols = state.allCols.filter(c => on.has(c));
    if (!state.cols.includes("opg_id")) state.cols.unshift("opg_id");
    refresh(false);
  });
  $("tbl").tHead.addEventListener("click", e => {
    const c = e.target.closest("th")?.dataset.col; if (!c || c === "metadata") return;
    state.dir = state.sort === c && state.dir === "ASC" ? "DESC" : "ASC"; state.sort = c; refresh(false);
  });
  $("tbl").tBodies[0].addEventListener("click", e => { if (!e.target.closest("a")) { const id = e.target.closest("tr")?.dataset.id; if (id) openDetail(id); } });
  $("prev").onclick = () => { state.page--; refresh(false); };
  $("next").onclick = () => { state.page++; refresh(false); };
  $("dl-tsv").onclick = downloadTsv;
  $("dl-fa").onclick = downloadFasta;
  document.querySelectorAll(".copy").forEach(b => b.onclick = async () => {
    await navigator.clipboard.writeText($(b.dataset.copy).textContent); b.textContent = "Copied"; setTimeout(() => (b.textContent = "Copy"), 1200);
  });
  await refresh();
}

init().catch(e => { $("count").textContent = "Could not load the data"; showMsg(String(e.message || e)); console.error(e); });
