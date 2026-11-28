import { drawCircular, drawLinear } from "./map.js";
import { SequenceView } from "./seqview.js";

const api = async (path, body) => {
  const res = await fetch(`/api${path}`, body
    ? { method: "POST", headers: { "content-type": "application/json" },
        body: JSON.stringify(body) }
    : {});
  if (!res.ok) throw new Error((await res.json()).detail || res.statusText);
  return res.json();
};

const $ = (sel) => document.querySelector(sel);
const state = {
  doc: null, features: [], predicted: null, cuts: [],
  view: "circular", source: "file", digest: null, amplicon: null,
  variants: [], method: "ligation", sequence: "", selection: null,
  readGroups: [], tracks: [],
};

let sequenceView = null;

/* Which feature set the map and table are showing. */
const shown = () =>
  state.source === "predicted" && state.predicted ? state.predicted : state.features;

/* ---------- files ---------- */

async function loadWorkspace() {
  const ws = await api("/workspace");
  $("#root").textContent = ws.root;
  const list = $("#files");
  list.innerHTML = "";
  for (const f of ws.files) {
    const row = document.createElement("div");
    row.className = "file";
    row.innerHTML = `${f.stem}<span class="fmt">${f.format}</span>` +
      (f.folder ? `<div class="fmt" style="margin-left:0">${f.folder}</div>` : "");
    row.title = f.path;
    row.dataset.kind = f.kind;
    row.onclick = () => openDoc(f.path, row);
    list.appendChild(row);
  }
  /* Open a real design rather than whichever file was touched most recently. */
  const first = list.querySelector('.file[data-kind="design"]') || list.firstChild;
  if (first) first.click();
}

async function openDoc(path, row) {
  document.querySelectorAll(".file").forEach((e) => e.classList.remove("active"));
  if (row) row.classList.add("active");
  /* A FASTA of a whole plasmid cannot declare its topology, so assume circular. */
  const circular = /\.(fa|fasta|fna)$/i.test(path) ? true : null;
  state.doc = await api("/open", { path, circular });
  const payload = await api(`/doc/${encodeURIComponent(state.doc.doc_id)}/features`);
  state.features = payload.features;
  state.primers = payload.primers;
  state.cuts = [];
  state.digest = null;
  state.predicted = null;
  state.amplicon = null;
  state.variants = [];
  state.source = "file";
  setSourceTab("file");
  renderHeader();
  renderMap();
  renderFeatures();
  loadSequence();
  $("#digest-out").innerHTML = `<div class="empty">No digest run yet.</div>`;
  $("#annotate-out").innerHTML =
    `<div class="empty">Match this sequence against your feature library.</div>`;
  refreshDbStats();
  loadSequencing();
  loadAssemblyParts();
}

async function loadSequence() {
  if (!sequenceView) {
    sequenceView = new SequenceView($("#seqview"), {
      onSelect: onSequenceSelect,
      onReadClick: showTrace,
      onAddPrimer: addPrimer,
    });
    sequenceView.readPicker.addEventListener("change", (e) =>
      loadReadTrack(e.target.value));
  }
  const payload = await api(
    `/doc/${encodeURIComponent(state.doc.doc_id)}/sequence`);
  state.sequence = payload.sequence;
  state.tracks = [];
  sequenceView.load(state.sequence, shown(), state.cuts);
  sequenceView.setReads([]);
  $("#trace").style.display = "none";
  populateReadPicker();
}

function populateReadPicker() {
  const groups = state.readGroups.filter((g) => g.folder !== ".");
  sequenceView.readPicker.innerHTML =
    `<option value="">none</option>` + groups.map((g, i) =>
      `<option value="${i}">${esc(g.folder.split("/").pop())} (${g.count})</option>`
    ).join("");
}

async function loadReadTrack(index) {
  if (index === "") {
    state.tracks = [];
    sequenceView.setReads([]);
    $("#trace").style.display = "none";
    return;
  }
  const group = state.readGroups.filter((g) => g.folder !== ".")[Number(index)];
  if (!group) return;
  let data;
  try {
    data = await api("/reads", { doc_id: state.doc.doc_id, paths: group.files });
  } catch (err) {
    sequenceView.selLabel.innerHTML =
      `<span class="danger">${esc(err.message)}</span>`;
    return;
  }
  state.tracks = data.tracks;
  sequenceView.setReads(data.tracks);
  const mismatches = data.tracks.reduce((n, t) => n + t.mismatches.length, 0);
  sequenceView.selLabel.innerHTML =
    `${data.tracks.length} read(s) placed on ${data.rows} row(s)
     \u00b7 ${mismatches} mismatch(es)` +
    (data.unplaced.length ? ` \u00b7 <span class="warn">${
      data.unplaced.length} unplaced</span>` : "");
}

/* ---------- primers on the design ---------- */

async function addPrimer(selection, strand) {
  let result;
  try {
    result = await api("/primers/add", {
      doc_id: state.doc.doc_id,
      start: selection.start + 1, end: selection.end, strand,
    });
  } catch (err) {
    sequenceView.selLabel.innerHTML =
      `<span class="danger">${esc(err.message)}</span>`;
    return;
  }
  const p = result.primer;
  state.dirty = true;
  /* Re-fetch rather than splice: the primer is now a feature too, and the
   * map, table and sequence view should all see the same list. */
  const payload = await api(`/doc/${encodeURIComponent(state.doc.doc_id)}/features`);
  state.features = payload.features;
  state.primers = payload.primers;
  state.doc.feature_count = payload.features.length;
  state.doc.primer_count = payload.primers.length;
  renderHeader();
  renderMap();
  renderFeatures();
  sequenceView.load(state.sequence, shown(), state.cuts);
  sequenceView.setReads(state.tracks);
  sequenceView.selLabel.innerHTML =
    `added <b>${esc(p.name)}</b> \u00b7 ${p.length} nt \u00b7 Tm ${p.tm}\u00b0
     \u00b7 ${Math.round(p.gc * 100)}% GC
     <button class="ghost sv-save" style="margin-left:8px;padding:1px 8px;
       font-size:11px">Save a copy</button>`;
  const save = sequenceView.selLabel.querySelector(".sv-save");
  if (save) save.onclick = saveDocument;
}

async function saveDocument() {
  try {
    const result = await api("/doc/save", { doc_id: state.doc.doc_id });
    state.dirty = false;
    sequenceView.selLabel.innerHTML =
      `saved <b>${esc(result.path)}</b> with ${result.primers} primer(s)`;
  } catch (err) {
    sequenceView.selLabel.innerHTML =
      `<span class="danger">${esc(err.message)}</span>`;
  }
}

/* ---------- chromatogram ---------- */

async function showTrace(readName, refPosition) {
  const track = state.tracks.find((t) => t.name === readName);
  const host = $("#trace");
  if (!track || !track.has_trace) {
    host.style.display = "none";
    return;
  }
  const half = 15;
  let data;
  try {
    data = await api(`/trace?doc_id=${encodeURIComponent(state.doc.doc_id)}` +
      `&path=${encodeURIComponent(track.source)}` +
      `&start=${Math.max(1, refPosition - half)}&end=${refPosition + half}`);
  } catch (err) {
    host.style.display = "";
    host.innerHTML = `<div class="hdr danger">${esc(err.message)}</div>`;
    return;
  }
  host.style.display = "";
  drawTrace(host, data, refPosition);
}

const CHANNEL_COLOR = { A: "#1e9e4a", C: "#2563c9", G: "#1c1c1a", T: "#c0392b" };

function drawTrace(host, data, focus) {
  const W = 760, H = 110, pad = 18;
  const peaks = data.bases.filter((b) => b.peak !== null);
  if (!peaks.length) { host.innerHTML = `<div class="hdr">no trace here</div>`; return; }
  const first = peaks[0].peak - data.sample_start;
  const last = peaks[peaks.length - 1].peak - data.sample_start;
  const span = Math.max(1, last - first) + 12;
  const x = (sample) => pad + ((sample - first + 6) / span) * (W - 2 * pad);
  const y = (value) => H - 20 - (value / data.max) * (H - 36);

  const paths = Object.entries(data.traces).map(([base, samples]) => {
    let d = "";
    for (let i = 0; i < samples.length; i++) {
      const px = x(i), py = y(samples[i]);
      if (px < 0 || px > W) continue;
      d += `${d ? "L" : "M"}${px.toFixed(1)},${py.toFixed(1)}`;
    }
    return `<path d="${d}" fill="none" stroke="${CHANNEL_COLOR[base] || "#888"}"
      stroke-width="1.1" opacity=".85"/>`;
  }).join("");

  const labels = data.bases.map((b) => {
    if (b.peak === null) return "";
    const px = x(b.peak - data.sample_start);
    const mismatch = state.sequence[b.ref - 1] !== b.base;
    const mark = b.ref === focus
      ? `<rect x="${px - 5}" y="2" width="10" height="${H - 4}"
          fill="#2f6f4e" opacity=".10"/>` : "";
    return `${mark}<text x="${px}" y="${H - 6}" text-anchor="middle"
      class="trace-base${mismatch ? " mm" : ""}">${b.base}</text>`;
  }).join("");

  host.innerHTML = `
    <div class="hdr"><b>${esc(data.name)}</b>
      ${data.reversed ? "· reverse complement" : "· forward"}
      · reference ${data.bases[0].ref.toLocaleString()}–${
        data.bases[data.bases.length - 1].ref.toLocaleString()}</div>
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">${paths}${labels}</svg>`;
}

/* A selection in the sequence view drives the map highlight and the primer
 * panel, so the three stay in step without a framework. */
function onSequenceSelect(selection, designNow) {
  state.selection = selection;
  state.amplicon = { start: selection.start + 1, end: selection.end };
  renderMap();
  $("#design-range").value = `${selection.start + 1}-${selection.end}`;
  if (designNow) {
    /* Primer3 places primers OUTSIDE the target, so the product always
     * exceeds the selection. Sizing the range from the selection keeps the
     * amplicon tight around what was actually chosen, instead of returning
     * whatever fits the generic 200-1500 default. */
    const span = selection.end - selection.start;
    runDesign({ min_product: span + 40, max_product: span + 600 });
    document.querySelector('.tab[data-view="circular"]').click();
  }
}

function setSourceTab(which) {
  document.querySelectorAll(".tab[data-source]").forEach((t) =>
    t.classList.toggle("active", t.dataset.source === which));
}

async function refreshDbStats() {
  try {
    const s = await api("/db/stats");
    const packs = Object.entries(s.packs)
      .map(([k, v]) => `${v} ${k}`).join(" \u00b7 ");
    $("#db-stats").textContent =
      `${s.total.toLocaleString()} entries \u2014 ${packs || "empty"}`;
  } catch { $("#db-stats").textContent = "library unavailable"; }
}

function renderHeader() {
  const d = state.doc;
  $("#docname").textContent = d.name;
  const bits = [
    `${d.length.toLocaleString()} bp`,
    d.circular ? "circular" : "linear",
    `${(d.gc * 100).toFixed(1)}% GC`,
    `${d.feature_count} features`,
  ];
  if (d.dam || d.dcm) {
    bits.push(`${[d.dam && "dam", d.dcm && "dcm"].filter(Boolean).join("+")}+`);
  }
  $("#docmeta").textContent = bits.join("  ·  ");
}

/* ---------- map ---------- */

function renderMap() {
  const sequenceMode = state.view === "sequence";
  document.querySelector(".layout").classList.toggle("reading", sequenceMode);
  $("#mapwrap").style.display = sequenceMode ? "none" : "";
  $("#seqview").style.display = sequenceMode ? "" : "none";
  if (sequenceMode) {
    if (sequenceView && state.sequence) {
      sequenceView.load(state.sequence, shown(), state.cuts);
      if (state.selection) {
        sequenceView.select(state.selection.start, state.selection.end);
      }
    }
    return;
  }
  const host = $("#map");
  const opts = {
    onSelect: (f) => highlightFeature(f.name),
    amplicon: state.amplicon,
    variants: state.variants,
  };
  const feats = shown();
  if (state.view === "circular" && state.doc.circular) {
    drawCircular(host, state.doc, feats, state.cuts, opts);
  } else {
    drawLinear(host, state.doc, feats, state.cuts, opts);
  }
}

/* ---------- features ---------- */

function renderFeatures() {
  const rows = shown().map((f) => {
    const where = f.wraps
      ? `<span class="warn">${f.start.toLocaleString()}–${f.end.toLocaleString()}</span>`
      : `${f.start.toLocaleString()}–${f.end.toLocaleString()}`;
    const marks = [];
    if (f.wraps) marks.push(`<span class="pill">wraps origin</span>`);
    if (f.segments.length > 1 && !f.wraps) {
      marks.push(`<span class="pill grey">${f.segments.length} segments</span>`);
    }
    if (f.tier) {
      const pct = f.identity && f.identity < 1
        ? ` ${Math.round(f.identity * 100)}%` : "";
      marks.push(`<span class="pill grey">${f.tier}${pct}</span>`);
    }
    return `<tr class="row" data-name="${esc(f.name)}">
      <td><span class="swatch" style="background:${f.color || "#c8c8c2"}"></span>
          ${esc(f.name)} ${marks.join(" ")}</td>
      <td class="muted">${esc(f.type)}</td>
      <td class="mono">${f.strand < 0 ? "←" : "→"} ${where}</td>
      <td class="mono muted">${f.length.toLocaleString()}</td></tr>`;
  });
  $("#features").innerHTML = `<table>
    <thead><tr><th>Feature</th><th>Type</th><th>Position</th><th>bp</th></tr></thead>
    <tbody>${rows.join("")}</tbody></table>`;
  document.querySelectorAll("#features tr.row").forEach((tr) => {
    tr.onclick = () => highlightFeature(tr.dataset.name);
  });
}

function highlightFeature(name) {
  document.querySelectorAll("#map .feat-arc").forEach((g) => {
    g.style.opacity = g.dataset.name === name ? "1" : "0.28";
  });
  setTimeout(() => {
    document.querySelectorAll("#map .feat-arc").forEach((g) => (g.style.opacity = "1"));
  }, 1600);
}

const esc = (s) => String(s).replace(/[&<>"]/g,
  (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

/* ---------- assembly ---------- */

async function loadAssemblyParts() {
  let ws;
  try { ws = await api("/workspace"); } catch { return; }
  const designs = ws.files.filter(
    (f) => f.kind === "design" && f.path !== (state.doc && state.doc.path));
  $("#asm-paths").innerHTML = designs.slice(0, 40).map((f) =>
    `<option value="${esc(f.path)}">${esc(f.stem)}</option>`).join("");
}

function setMethod(method) {
  state.method = method;
  document.querySelectorAll(".seg .opt").forEach((o) =>
    o.classList.toggle("on", o.dataset.method === method));
  $("#asm-enzyme").style.display = method === "gibson" ? "none" : "";
  $("#asm-parts").style.display = method === "ligation" ? "none" : "";
  if (method === "golden_gate") $("#asm-enzymes").value = "BsaI";
  if (method === "ligation") $("#asm-enzymes").value = "AgeI, NheI";
}

async function runAssemble() {
  const paths = [...$("#asm-paths").selectedOptions].map((o) => o.value);
  const body = {
    doc_id: state.doc.doc_id,
    method: state.method,
    enzymes: $("#asm-enzymes").value.split(/[\s,]+/).filter(Boolean),
    paths,
    dephosphorylate: $("#asm-cip").checked,
  };
  $("#asm-out").innerHTML = `<div class="empty">Planning\u2026</div>`;
  let data;
  try { data = await api("/assemble", body); }
  catch (err) {
    $("#asm-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }

  const frags = (data.fragments || []).map((f) =>
    `<tr><td class="mono">${esc(f.name)}</td>
      <td class="mono muted">${f.left ? esc(f.left) + " \u2192 " + esc(f.right) : ""}</td>
    </tr>`).join("");

  const products = (data.products || []).map((p) => {
    const junctions = p.junctions.map((j) => {
      const cls = j.seal === "nicked" ? " nick"
        : j.seal === "no_ligation" ? " dead" : "";
      const sites = j.regenerated.length
        ? ` \u00b7 regenerates ${esc(j.regenerated.join(", "))}` : "";
      return `<div class="jn${cls}">${esc(j.upstream)} \u2502 ${esc(j.downstream)}
        \u00b7 ${esc(j.overhang)} \u00b7 ${esc(j.seal)}${sites}</div>`;
    }).join("");
    return `<div class="prod">
      <div><b>${p.length.toLocaleString()} bp</b>
        <span class="pill${p.circular ? "" : " grey"}">${
          p.circular ? "circular" : "linear"}</span>
        ${p.circular && !p.transforms
          ? '<span class="pill" style="background:#fdecec;color:#9b2c2c">will not transform</span>'
          : ""}</div>
      <div class="muted" style="font-size:11.5px">${esc(p.layout)}</div>
      ${junctions}</div>`;
  }).join("");

  const risks = (data.risks || []).map((r) =>
    `<div class="risk">\u26a0 ${esc(r.detail)}</div>`).join("");
  const warns = (data.warnings || []).length
    ? `<div class="flash">${data.warnings.map(esc).join("<br>")}</div>` : "";

  $("#asm-out").innerHTML =
    (frags ? `<table><tbody>${frags}</tbody></table>
      <div class="muted" style="font-size:11px;margin:7px 0 3px">PRODUCTS</div>` : "")
    + (products || `<div class="empty">No product.</div>`) + risks + warns;
}

/* ---------- sequencing ---------- */

async function loadSequencing() {
  let data;
  try { data = await api("/sequencing"); } catch { return; }
  state.readGroups = data.groups;
  if (sequenceView) populateReadPicker();
  const groups = data.groups.filter((g) => g.folder !== ".");
  if (!groups.length) {
    $("#seq-folders").innerHTML =
      `<div class="muted" style="font-size:11.5px">No sequencing files here.</div>`;
    return;
  }
  $("#seq-folders").innerHTML = groups.map((g, i) => {
    const label = g.folder.split("/").pop();
    return `<div class="folder" data-i="${i}">${esc(label)}
      <span class="muted">${g.count}</span></div>`;
  }).join("");
  document.querySelectorAll("#seq-folders .folder").forEach((row) => {
    row.onclick = () => runAlign(groups[Number(row.dataset.i)]);
  });
}

async function runAlign(group) {
  $("#align-out").innerHTML = `<div class="empty">Aligning ${group.count} file(s)\u2026</div>`;
  let data;
  try {
    data = await api("/align", { doc_id: state.doc.doc_id, paths: group.files });
  } catch (err) {
    $("#align-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }

  state.variants = [];
  for (const r of data.results) {
    for (const d of r.differences || []) {
      state.variants.push({ start: d.start, end: d.end, frameshift: d.frameshift });
    }
  }
  renderMap();

  $("#align-out").innerHTML = data.results.map((r) => {
    if (r.error) {
      return `<div class="clone"><div class="nm">${esc(r.file.split("/").pop())}</div>
        <div class="hl danger">${esc(r.error)}</div></div>`;
    }
    if (r.mode === "reads") {
      const gaps = r.uncovered_junctions.length
        ? `<div class="diff fs">${r.uncovered_junctions.length} junction(s) not
           covered, including ${esc(r.uncovered_junctions[0].left)} \u2502 ${
           esc(r.uncovered_junctions[0].right)}</div>`
        : `<div class="diff">every feature junction covered</div>`;
      return `<div class="clone">
        <div class="nm">${esc(r.name)} <span class="verdict v-reads">reads</span></div>
        <div class="hl">${r.placed}/${r.reads} placed \u00b7 mean depth ${
          r.mean_depth}\u00d7 \u00b7 ${r.uncovered_bp.toLocaleString()} bp uncovered</div>
        ${gaps}</div>`;
    }
    const pct = (r.identity * 100).toFixed(4).replace(/\.?0+$/, "");
    const diffs = (r.differences || []).map((d) =>
      `<div class="diff${d.frameshift ? " fs" : ""}${d.artifact ? " art" : ""}">${
        esc(d.text)}</div>`).join("");
    const notes = (r.notes || []).map((x) =>
      `<div class="diff art">${esc(x)}</div>`).join("");
    return `<div class="clone">
      <div class="nm">${esc(r.name)}
        <span class="verdict v-${r.status}">${r.status}</span>
        <span class="muted" style="font-weight:400">${pct}%</span></div>
      <div class="hl">${esc(r.headline)}</div>${diffs}${notes}</div>`;
  }).join("");
}

/* ---------- PCR and primer design ---------- */

async function runPcr() {
  const f = $("#pcr-f").value.trim(), r = $("#pcr-r").value.trim();
  if (!f || !r) return;
  $("#pcr-out").innerHTML = `<div class="empty">Amplifying\u2026</div>`;
  let result;
  try {
    result = await api("/pcr", { doc_id: state.doc.doc_id, forward: f, reverse: r });
  } catch (err) {
    $("#pcr-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }

  state.amplicon = result.products.length
    ? { start: result.products[0].start, end: result.products[0].end } : null;
  renderMap();

  const warn = result.warnings.length
    ? `<div class="flash">${result.warnings.map(esc).join("<br>")}</div>` : "";

  const sites = [...result.forward_sites, ...result.reverse_sites].map((s) => `
    <tr><td class="mono">${s.strand > 0 ? "\u2192" : "\u2190"} ${
      s.start.toLocaleString()}</td>
      <td class="mono">${s.annealed} nt @ ${s.tm}\u00b0</td>
      <td class="muted">${s.tail ? `+${s.tail.length} nt tail` : "no tail"}${
        s.mismatches.length ? ` \u00b7 ${s.mismatches.length} mm` : ""}</td></tr>`).join("");

  const products = result.products.length
    ? result.products.map((p) => `<tr>
        <td class="mono">${p.length.toLocaleString()} bp</td>
        <td class="muted">${p.spans_origin
          ? '<span class="pill">crosses origin</span> ' : ""}${
          esc(p.features.slice(0, 3).join(", "))}</td></tr>`).join("")
    : `<tr><td colspan="2" class="muted">no product</td></tr>`;

  $("#pcr-out").innerHTML = warn + `
    <table><thead><tr><th>Product</th><th>Carries</th></tr></thead>
    <tbody>${products}</tbody></table>
    <div class="muted" style="margin:8px 0 4px;font-size:11px">
      BINDING \u2014 Tm shown is the annealed portion only</div>
    <table><tbody>${sites}</tbody></table>`;
}

async function runDesign(sizing) {
  const match = /^(\d+)\s*[-:\u2013]\s*(\d+)$/.exec($("#design-range").value.trim());
  if (!match) {
    $("#pcr-out").innerHTML =
      `<div class="flash danger">Give a range like 316-1266.</div>`;
    return;
  }
  $("#pcr-out").innerHTML = `<div class="empty">Designing\u2026</div>`;
  let result;
  try {
    result = await api("/primers/design", {
      doc_id: state.doc.doc_id,
      start: Number(match[1]), end: Number(match[2]),
      ...(sizing || {}),
    });
  } catch (err) {
    $("#pcr-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }
  if (!result.pairs.length) {
    $("#pcr-out").innerHTML = `<div class="flash">No pair passed the filters.
      Every candidate either missed the thermodynamic window or bound the
      template more than once.</div>`;
    return;
  }
  $("#pcr-out").innerHTML = result.pairs.map((p, i) => `
    <div style="border-bottom:1px solid var(--line);padding:6px 0">
      <div><b>${p.product_size.toLocaleString()} bp</b>
        <span class="muted">\u0394Tm ${p.tm_difference}\u00b0</span>
        <button class="ghost use-pair" data-i="${i}"
          style="float:right;padding:2px 8px;font-size:11px">Use</button></div>
      <div class="mono" style="font-size:11px;margin-top:3px">
        &rarr; ${esc(p.forward.sequence)}
        <span class="muted">${p.forward.tm}\u00b0 GC${
          Math.round(p.forward.gc * 100)}%</span></div>
      <div class="mono" style="font-size:11px">
        &larr; ${esc(p.reverse.sequence)}
        <span class="muted">${p.reverse.tm}\u00b0 GC${
          Math.round(p.reverse.gc * 100)}%</span></div>
    </div>`).join("");
  document.querySelectorAll(".use-pair").forEach((b) => {
    b.onclick = () => {
      const pair = result.pairs[Number(b.dataset.i)];
      $("#pcr-f").value = pair.forward.sequence;
      $("#pcr-r").value = pair.reverse.sequence;
      runPcr();
    };
  });
}

/* ---------- annotation ---------- */

async function runAnnotate() {
  if (!state.doc) return;
  $("#annotate-out").innerHTML = `<div class="empty">Matching\u2026</div>`;
  let result;
  try {
    result = await api("/annotate", { doc_id: state.doc.doc_id, fuzzy: true });
  } catch (err) {
    $("#annotate-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }
  state.predicted = result.features;
  state.source = "predicted";
  setSourceTab("predicted");
  renderMap();
  renderFeatures();

  const tiers = Object.entries(result.by_tier)
    .map(([k, v]) => `${v} ${k}`).join(" \u00b7 ");
  const novel = result.features.filter((f) => f.is_new);
  $("#annotate-out").innerHTML = `
    <div class="muted" style="margin-bottom:6px">
      ${result.features.length} matched \u2014 ${tiers}</div>
    ${novel.length ? `<div class="flash"><b>${novel.length} not already in the
      file:</b><br>${novel.map((f) =>
        `${esc(f.name)} <span class="muted">${f.start.toLocaleString()}\u2013${
          f.end.toLocaleString()} (${esc(f.tier)})</span>`).join("<br>")}</div>`
      : `<div class="muted" style="font-size:12px">Everything matched is already
         annotated in the file.</div>`}`;
}

async function runHarvest() {
  if (!state.doc) return;
  const result = await api("/db/harvest", { doc_id: state.doc.doc_id });
  const merged = result.merged.length
    ? `<br>merged ${result.merged.length} duplicate name(s)` : "";
  $("#annotate-out").innerHTML =
    `<div class="flash">${esc(result.message)}${merged}</div>`;
  refreshDbStats();
}

/* ---------- digest ---------- */

async function runDigest() {
  const names = $("#enzymes").value.split(/[\s,]+/).filter(Boolean);
  if (!names.length) return;
  $("#digest-out").innerHTML = `<div class="empty">Cutting…</div>`;
  let result;
  try {
    result = await api("/digest", { doc_id: state.doc.doc_id, enzymes: names });
  } catch (err) {
    $("#digest-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }
  state.digest = result;
  state.cuts = result.sites;
  if (sequenceView) sequenceView.setCuts(state.cuts);
  renderMap();

  const blocked = result.blocked.length
    ? `<div class="flash"><b>${result.blocked.length} site${
        result.blocked.length > 1 ? "s" : ""} blocked by methylation.</b><br>` +
      result.blocked.map((b) =>
        `${esc(b.enzyme)} at ${b.position.toLocaleString()} — ${esc(b.reason)}`
      ).join("<br>") + `</div>`
    : "";

  const frags = result.fragments.map((f) => `<tr>
      <td class="mono">${f.length.toLocaleString()}</td>
      <td class="mono muted">${f.left.kind}${esc(f.left.bases)} → ${
        f.right.kind}${esc(f.right.bases)}</td>
      <td class="muted">${f.wraps ? '<span class="pill">wraps</span> ' : ""}${
        f.circular ? '<span class="pill grey">uncut circle</span>' : ""}${
        esc(f.features.slice(0, 3).join(", "))}${
        f.features.length > 3 ? ` +${f.features.length - 3}` : ""}</td>
    </tr>`).join("");

  $("#digest-out").innerHTML = blocked + `
    <div class="muted" style="margin-bottom:6px">
      ${result.sites.length} cut${result.sites.length === 1 ? "" : "s"} ·
      ${result.fragments.length} fragment${result.fragments.length === 1 ? "" : "s"}</div>
    <table><thead><tr><th>bp</th><th>Ends</th><th>Carries</th></tr></thead>
    <tbody>${frags}</tbody></table>
    <div id="gelhost" style="margin-top:10px"></div>`;
  drawGel($("#gelhost"), result.gel);
}

function drawGel(host, gel) {
  const W = 300, H = 210, laneW = 56, top = 10, bottom = H - 16;
  const ns = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("width", "100%");
  svg.id = "gel";
  const y = (m) => top + m * (bottom - top);

  const lane = (x, bands, label, isLadder) => {
    const t = document.createElementNS(ns, "text");
    t.setAttribute("x", x + laneW / 2); t.setAttribute("y", H - 4);
    t.setAttribute("class", "gellbl"); t.setAttribute("text-anchor", "middle");
    t.textContent = label; svg.appendChild(t);
    for (const b of bands) {
      const r = document.createElementNS(ns, "rect");
      r.setAttribute("x", x); r.setAttribute("y", y(b.mobility));
      r.setAttribute("width", laneW); r.setAttribute("height", isLadder ? 1.4 : 2.6);
      r.setAttribute("class", "band");
      r.setAttribute("opacity", isLadder ? 0.45 : Math.max(0.25, b.intensity));
      svg.appendChild(r);
      if (!isLadder) {
        const lb = document.createElementNS(ns, "text");
        lb.setAttribute("x", x + laneW + 5);
        lb.setAttribute("y", y(b.mobility) + 3.5);
        lb.setAttribute("class", "gellbl");
        lb.textContent = b.bp.toLocaleString() + (b.note ? " ⚠" : "");
        if (b.note) { const ti = document.createElementNS(ns, "title");
                      ti.textContent = b.note; lb.appendChild(ti); }
        svg.appendChild(lb);
      }
    }
  };
  lane(12, gel.ladder, "ladder", true);
  lane(92, gel.bands, "digest", false);
  host.innerHTML = ""; host.appendChild(svg);
}

/* ---------- wiring ---------- */

document.addEventListener("DOMContentLoaded", () => {
  $("#run-digest").onclick = runDigest;
  $("#run-annotate").onclick = runAnnotate;
  $("#run-pcr").onclick = runPcr;
  $("#run-assemble").onclick = runAssemble;
  document.querySelectorAll(".seg .opt").forEach((o) => {
    o.onclick = () => setMethod(o.dataset.method);
  });
  $("#run-design").onclick = runDesign;
  $("#run-harvest").onclick = runHarvest;
  document.querySelectorAll(".tab[data-source]").forEach((tab) => {
    tab.onclick = () => {
      if (tab.dataset.source === "predicted" && !state.predicted) return runAnnotate();
      state.source = tab.dataset.source;
      setSourceTab(state.source);
      renderMap();
      renderFeatures();
    };
  });
  $("#enzymes").addEventListener("keydown", (e) => {
    if (e.key === "Enter") runDigest();
  });
  document.querySelectorAll(".tab[data-view]").forEach((tab) => {
    tab.onclick = () => {
      document.querySelectorAll(".tab[data-view]").forEach(
        (t) => t.classList.remove("active"));
      tab.classList.add("active");
      state.view = tab.dataset.view;
      renderMap();
    };
  });
  loadWorkspace().catch((e) => {
    $("#files").innerHTML = `<div class="flash danger">${esc(e.message)}</div>`;
  });
});
