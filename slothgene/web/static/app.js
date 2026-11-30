import { drawCircular, drawLinear } from "./map.js";
import { SequenceView } from "./seqview.js";

const $ = (sel) => document.querySelector(sel);

/* Every request shows on one thin bar under the header.  Nothing here takes
   long, but a click that is answered by nothing at all reads as broken. */
let inFlight = 0;
const api = async (path, body) => {
  inFlight += 1;
  $("#progress").hidden = false;
  try {
    let res;
    try {
      res = await fetch(`/api${path}`, body
        ? { method: "POST", headers: { "content-type": "application/json" },
            body: JSON.stringify(body) }
        : {});
    } catch {
      throw new Error("Cannot reach slothgene. Is the server still running?");
    }
    if (!res.ok) {
      let detail = res.statusText;
      try {
        const payload = await res.json();
        if (typeof payload.detail === "string") detail = payload.detail;
        else if (Array.isArray(payload.detail) && payload.detail[0]) {
          detail = payload.detail[0].msg || detail;
        }
      } catch { /* not JSON: the status text will have to do */ }
      throw new Error(detail);
    }
    return await res.json();
  } finally {
    inFlight -= 1;
    if (!inFlight) $("#progress").hidden = true;
  }
};

/* ---------- small conveniences ---------- */

function toast(message, kind = "") {
  const note = document.createElement("div");
  note.className = `toast ${kind}`.trim();
  note.textContent = message;
  $("#toasts").appendChild(note);
  setTimeout(() => {
    note.classList.add("out");
    setTimeout(() => note.remove(), 260);
  }, kind === "error" ? 5200 : 2400);
}

/* What the page was loaded from.  A tool whose own files change while it is
   open can be running yesterday's copy and look no different, so when the
   tab comes back to the front it asks whether that is still what the server
   has -- and says so once rather than quietly carrying on. */
let loadedVersion = null;
let versionNoticed = false;

async function checkVersion() {
  if (versionNoticed) return;
  let report;
  try {
    report = await api("/version");
  } catch {
    return;                             // the server is down; not our news
  }
  /* An old server has no idea what this field is, which is itself the
     answer: it is running code from before the field existed. */
  if (report.server_stale === undefined) {
    return staleNotice("the server is running code from before this page was "
      + "built", "restart <code>slothgene serve</code>");
  }
  if (report.server_stale) {
    return staleNotice("slothgene's code has changed since this server started",
      "restart <code>slothgene serve</code> \u2014 reloading will not help, "
      + "Python reads its code once");
  }
  if (loadedVersion === null) { loadedVersion = report.static; return; }
  if (report.static !== loadedVersion) {
    staleNotice("slothgene has been updated since this page was opened", null);
  }
}

/* Said once, and it does not fade: it is about the thing you are looking at
   rather than about something you just did. */
function staleNotice(what, cure) {
  versionNoticed = true;
  const note = document.createElement("div");
  note.className = "toast action";
  note.innerHTML = `${esc(what)}; ${cure || "reload the page"}.`;
  if (!cure) {
    const button = document.createElement("button");
    button.className = "ghost sm";
    button.textContent = "Reload";
    button.onclick = () => location.reload();
    note.appendChild(button);
  }
  $("#toasts").appendChild(note);
}

/* A button that is working says so, and cannot be pressed twice. */
async function busy(button, work) {
  if (!button) return work();
  if (button.classList.contains("busy")) return undefined;
  button.classList.add("busy");
  try { return await work(); }
  finally { button.classList.remove("busy"); }
}

/* Preferences survive a reload; a browser that refuses storage just forgets. */
const prefs = {
  get(key, fallback = null) {
    try {
      const raw = localStorage.getItem(`slothgene:${key}`);
      return raw === null ? fallback : JSON.parse(raw);
    } catch { return fallback; }
  },
  set(key, value) {
    try { localStorage.setItem(`slothgene:${key}`, JSON.stringify(value)); }
    catch { /* private window */ }
  },
};

async function copyText(text, what) {
  try {
    await navigator.clipboard.writeText(text);
    toast(`Copied ${what}`);
  } catch {
    toast("The browser would not allow copying", "error");
  }
}

/* Results belong to a panel; make sure the one just written to is in view. */
function openPanel(id) {
  const panel = document.getElementById(id);
  if (!panel) return;
  const wasOpen = panel.open;
  panel.open = true;
  const box = panel.getBoundingClientRect();
  const host = panel.parentElement.getBoundingClientRect();
  if (!wasOpen || box.top < host.top || box.top > host.bottom - 120) {
    panel.scrollIntoView({ behavior: "smooth", block: "nearest" });
    panel.classList.remove("flash-open");
    void panel.offsetWidth;                 // restart the animation
    panel.classList.add("flash-open");
  }
}

/* ...and that the result itself is, once it has been written. */
const reveal = (selector) => requestAnimationFrame(() =>
  $(selector).scrollIntoView({ behavior: "smooth", block: "nearest" }));

const needDoc = () => {
  if (state.doc) return true;
  toast("Open a design first", "error");
  return false;
};
const state = {
  doc: null, features: [], predicted: null, cuts: [],
  view: "circular", source: "file", digest: null, amplicon: null,
  variants: [], method: "ligation", sequence: "", selection: null,
  readGroups: [], tracks: [], files: [], root: "",
  dirtyDocs: new Set(),          // doc paths with edits not yet saved
  cutters: null,                 // cached /cutters answer for the open design
  bands: [],                     // history colours: which piece made which stretch
  armedCut: null,                // where a piece being picked off the map starts
  //: The cut positions that stay lit: one while picking, both once picked.
  picked: [],
  //: Whether the single cutters are drawn alongside whatever a digest found.
  showCutters: prefs.get("cutters", false),
};

/* The enzymes that cut this molecule exactly once, in the shape a map and
   the sequence view draw cuts in. */
const uniqueCutterSites = () =>
  ((state.cutters && state.cutters["1"]) || [])
    .filter((e) => !e.blocked)
    .map((e) => ({ enzyme: e.enzyme, cut: e.cuts[0], crick: e.cricks[0] }));

/* What a digest found, plus the single cutters when they are turned on.  A
   site found both ways is one site, not two stacked on each other.

   All of them are drawn at full strength.  Isoschizomers read the same six
   bases and cut in different places -- NheI and BmtI four bases apart -- and
   seeing both steps at once is how you tell what either of them does.  The
   rest fades only once a cut is picked, which is the point at which one of
   them is the one you mean. */
function allCuts() {
  const out = [...state.cuts];
  if (state.showCutters) {
    const held = new Set(out.map((c) => `${c.enzyme}@${c.cut}`));
    for (const c of uniqueCutterSites()) {
      if (!held.has(`${c.enzyme}@${c.cut}`)) out.push(c);
    }
  }
  return out;
}

let sequenceView = null;

/* Which feature set the map and table are showing. */
const shown = () =>
  state.source === "predicted" && state.predicted ? state.predicted : state.features;

/* ---------- files ---------- */

async function loadWorkspace() {
  const ws = await api("/workspace");
  state.files = ws.files;
  state.root = ws.root;
  /* The path is clipped from the left so its end stays readable; the mark
     keeps the leading slash from being reordered to the far side. */
  $("#root").textContent = `\u200e${ws.root}`;
  $("#root").title = `Workspace folder: ${ws.root}`;
  /* Unsaved edits are held by the server, so a reload of the page does not
     lose them -- and must not lose the reminder that they are unsaved. */
  try {
    const kept = JSON.parse(sessionStorage.getItem(`slothgene:dirty:${ws.root}`) || "[]");
    const known = new Set(ws.files.map((f) => f.path));
    kept.filter((path) => known.has(path)).forEach((path) => state.dirtyDocs.add(path));
  } catch { /* nothing kept */ }
  renderFiles();
  /* Come back to the design that was open last time; failing that, a real
     design rather than whichever file was touched most recently.  Never a
     trace: /api/open cannot read one. */
  const openable = ws.files.filter((f) => f.openable);
  const last = prefs.get(`last:${ws.root}`);
  const first = openable.find((f) => f.path === last)
    || openable.find((f) => f.kind === "design") || openable[0];
  if (first) openDoc(first.path);
}

function fileRow(f) {
  const row = document.createElement("button");
  row.className = "file";
  row.innerHTML = `${esc(f.stem)}<span class="fmt">${esc(f.format)}</span>` +
    (f.openable && f.folder
      ? `<span class="sub-label">${esc(f.folder)}</span>` : "");
  row.title = f.openable ? f.path : `${f.path}\nCompare this folder with the open design`;
  row.dataset.path = f.path;
  if (state.doc && state.doc.path === f.path) row.classList.add("active");
  if (state.dirtyDocs.has(f.path)) row.classList.add("dirty-file");
  /* A trace or a read set belongs to Sequencing, not to /api/open. */
  row.onclick = () => (f.openable ? openDoc(f.path) : openRead(f));
  row.addEventListener("contextmenu", (event) => {
    event.preventDefault();
    showMenu([
      { header: f.path },
      { label: "Delete\u2026", danger: true, action: () => deleteFile(f) },
    ], event.clientX, event.clientY);
  });
  return row;
}

/* Deleting is the one thing in here that cannot be taken back, so it says
   what it is about to do and waits for an answer, rather than asking "are
   you sure" about a file it has not named. */
async function deleteFile(f) {
  const open = state.doc && state.doc.path === f.path;
  const edited = state.dirtyDocs.has(f.path);
  if (!confirm(
      `Delete ${f.path} from the workspace?\n\n`
      + `This removes the file from disk and cannot be undone.`
      + (edited ? `\n\nIt has edits that were never saved.` : "")
      + (open ? `\n\nIt is the design you have open.` : ""))) return;
  try {
    await api("/file/delete", { path: f.path });
  } catch (err) {
    return toast(`Could not delete: ${err.message}`, "error");
  }
  state.dirtyDocs.delete(f.path);
  const ws = await api("/workspace");
  state.files = ws.files;
  renderFiles();
  loadAssemblyParts();
  toast(`Deleted ${f.stem}`);
  /* Whatever was on screen is a file that no longer exists; the next design
     in the list is a better place to be than a view of nothing. */
  if (open) {
    const next = state.files.find((x) => x.openable);
    if (next) openDoc(next.path); else location.reload();
  }
}

function renderFiles() {
  const list = $("#files");
  const needle = $("#file-filter").value.trim().toLowerCase();
  const match = (f) => !needle || f.path.toLowerCase().includes(needle);
  list.innerHTML = "";

  if (!state.files.length) {
    list.innerHTML = `<div class="empty">Nothing to open in this folder yet.<br><br>
      Put <code>.dna</code>, GenBank or FASTA files here, or start again on
      another folder:<br><code>slothgene serve path/to/designs</code></div>`;
    return;
  }

  const designs = state.files.filter((f) => f.openable && match(f));
  const reads = state.files.filter((f) => !f.openable && match(f));
  if (!designs.length && !reads.length) {
    list.innerHTML = `<div class="empty">No file matches \u201c${esc(needle)}\u201d.</div>`;
    return;
  }

  if (designs.length) {
    const head = document.createElement("div");
    head.className = "group-label";
    head.textContent = `Designs (${designs.length})`;
    list.appendChild(head);
    designs.forEach((f) => list.appendChild(fileRow(f)));
  }

  /* A cloning project holds far more sequencing results than plasmids, so
     they are folded away by folder instead of burying the designs. */
  if (reads.length) {
    const head = document.createElement("div");
    head.className = "group-label";
    head.textContent = `Sequencing results (${reads.length})`;
    list.appendChild(head);
    const folders = new Map();
    for (const f of reads) {
      const key = f.folder || ".";
      if (!folders.has(key)) folders.set(key, []);
      folders.get(key).push(f);
    }
    for (const [folder, files] of folders) {
      const group = document.createElement("details");
      group.className = "reads-group";
      group.open = Boolean(needle);
      const summary = document.createElement("summary");
      summary.innerHTML = `<span>${esc(folderLabel(folder))}</span>
        <span class="muted">${files.length}</span>`;
      summary.title = folder;
      group.appendChild(summary);
      files.forEach((f) => group.appendChild(fileRow(f)));
      list.appendChild(group);
    }
  }
}

/* A sequencing file is not a document: /api/open would reject it. Clicking
   one means "compare this folder against the design", which is runAlign. */
function openRead(f) {
  const folder = f.folder || ".";
  const group = (state.readGroups || []).find((g) => g.folder === folder);
  if (!group || !needDoc()) return;
  runAlign(group);
}


async function openDoc(path) {
  /* A FASTA of a whole plasmid cannot declare its topology, so assume circular. */
  const circular = /\.(fa|fasta|fna)$/i.test(path) ? true : null;
  let doc, payload;
  try {
    doc = await api("/open", { path, circular });
    payload = await api(`/doc/${encodeURIComponent(doc.doc_id)}/features`);
  } catch (err) {
    /* Whatever was open stays open: a file that will not parse should not
       cost you the one you were working on. */
    toast(`Could not open ${path.split("/").pop()}: ${err.message}`, "error");
    return;
  }
  state.doc = doc;
  /* The workspace lists files by their path under the root; make sure the
     document answers to the same name, whatever the parser recorded. */
  state.doc.path = path;
  prefs.set(`last:${state.root}`, path);
  state.features = payload.features;
  state.primers = payload.primers;
  state.cuts = [];
  state.armedCut = null;
  state.picked = [];
  state.digest = null;
  state.predicted = null;
  state.amplicon = null;
  state.variants = [];
  state.selection = null;
  state.cutters = null;
  state.source = "file";
  setSourceTab("file");
  document.querySelectorAll(".file").forEach((e) =>
    e.classList.toggle("active", e.dataset.path === path));
  document.title = `${doc.name} \u2014 slothgene`;

  /* A linear molecule has no circular map; say so rather than quietly
     drawing a linear one under a tab called Circular. */
  const circularTab = document.querySelector('.tab[data-view="circular"]');
  circularTab.disabled = !doc.circular;
  circularTab.title = doc.circular ? "" : "This molecule is linear";
  /* ...but only for this molecule: the next circular one opens the way the
     user last chose to look at things. */
  state.bands = [];
  setView(homeView(), false, false);

  $("#feature-filter").value = "";
  /* The scan belongs to the molecule, so a new one needs its own -- quietly,
     since the toggle was already on when the file was opened. */
  if (state.showCutters) {
    fetchCutters().then(() => {
      if (!state.showCutters) return;
      if (sequenceView) sequenceView.setCuts(allCuts());
      renderMap();
    }).catch(() => {});
  }
  renderSelectionBar();
  renderHeader();
  renderMap();
  renderFeatures();
  renderHistory();
  loadSequence();
  $("#digest-out").innerHTML =
    `<div class="empty">Name the enzymes and press Cut.</div>`;
  $("#pcr-out").innerHTML =
    `<div class="empty">Paste two primers, or design a pair for a region.</div>`;
  $("#asm-out").innerHTML = `<div class="empty">Plan a join from this design.</div>`;
  $("#align-out").innerHTML = "";
  $("#annotate-out").innerHTML =
    `<div class="empty">Match this sequence against your feature library.</div>`;
  $("#cutters").open = false;
  $("#cutters-out").innerHTML = "";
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
      onContextMenu: sequenceMenu,
      onCopy: copySelection,
      onCutPick: (position) => pickCut(
        allCuts().find((c) => c.cut === position) || { cut: position, enzyme: "cut" }),
      onPrimerOpen: showPrimer,
      findHost: $("#findbar"),
    });
    sequenceView.readPicker.addEventListener("change", (e) =>
      loadReadTrack(e.target.value));
  }
  const payload = await api(
    `/doc/${encodeURIComponent(state.doc.doc_id)}/sequence`);
  state.sequence = payload.sequence;
  state.tracks = [];
  sequenceView.circular = Boolean(state.doc.circular);
  loadSequenceView();
  sequenceView.setReads([]);
  $("#trace").style.display = "none";
  populateReadPicker();
}

/* The workspace root arrives as "."; nobody calls a folder that. */
const folderLabel = (folder) =>
  !folder || folder === "." ? "workspace root" : folder.split("/").pop();

function populateReadPicker() {
  const groups = state.readGroups;
  sequenceView.readPicker.innerHTML =
    `<option value="">none</option>` + groups.map((g, i) =>
      `<option value="${i}">${esc(folderLabel(g.folder))} (${g.count})</option>`
    ).join("");
}

async function loadReadTrack(index) {
  if (index === "") {
    state.tracks = [];
    sequenceView.setReads([]);
    $("#trace").style.display = "none";
    return;
  }
  const group = state.readGroups[Number(index)];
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

/* Every oligo the design carries, placed where it anneals.  A primer_bind
   feature is an oligo somebody already drew in, so it joins them rather than
   being painted twice -- once as a bar and once as an arrow. */
function primerTrack() {
  const out = [];
  const placed = new Set();
  for (const p of state.primers || []) {
    (p.sites || []).forEach((site, i) => {
      placed.add(p.name);
      out.push({
        name: p.name, start: site.start, end: site.end, strand: site.strand,
        sequence: p.sequence, length: p.length, gc: p.gc, tm: site.tm,
        annealed: site.annealed, mismatches: site.mismatches, tail: site.tail,
        siteIndex: i + 1, siteCount: p.sites.length,
      });
    });
  }
  for (const f of shown()) {
    if (f.type !== "primer_bind" || placed.has(f.name)) continue;
    /* An oligo annotated in the file but not stored as a primer still has
       a sequence: the bases it sits on, read along its own strand. */
    const bases = f.segments
      .map((seg) => state.sequence.slice(seg.start - 1, seg.end)).join("");
    const sequence = f.strand < 0 ? revcomp(bases) : bases;
    /* One oligo crossing the origin is one arrow that wraps, not two
       separate binding sites that happen to share a name. */
    const spans = f.wraps ? [{ start: f.start, end: f.end }] : f.segments;
    for (const seg of spans) {
      out.push({ name: f.name, start: seg.start, end: seg.end,
                 strand: f.strand, sequence, length: sequence.length });
    }
  }
  return out;
}

function loadSequenceView() {
  sequenceView.load(
    state.sequence, shown().filter((f) => f.type !== "primer_bind"), allCuts());
  sequenceView.setPrimers(primerTrack());
}

/* ---------- right-click ---------- */

const revcomp = (s) => [...s].reverse()
  .map((b) => ({ A: "T", C: "G", G: "C", T: "A", N: "N" }[b.toUpperCase()] || "N"))
  .join("");

function closeMenu() {
  const open = $("#ctx");
  if (open) open.remove();
}

function showMenu(items, x, y) {
  closeMenu();
  const menu = document.createElement("div");
  menu.id = "ctx";
  menu.className = "ctx";
  for (const item of items) {
    if (item.header) {
      const head = document.createElement("div");
      head.className = "ctx-head";
      head.textContent = item.header;
      menu.appendChild(head);
      continue;
    }
    const row = document.createElement("button");
    row.className = item.danger ? "ctx-item danger" : "ctx-item";
    row.textContent = item.label;
    row.disabled = Boolean(item.disabled);
    row.onclick = () => { closeMenu(); item.action(); };
    menu.appendChild(row);
  }
  document.body.appendChild(menu);
  /* Keep it on screen: near the bottom edge it opens upwards instead. */
  const box = menu.getBoundingClientRect();
  menu.style.left = `${Math.min(x, window.innerWidth - box.width - 8)}px`;
  menu.style.top = `${Math.min(y, window.innerHeight - box.height - 8)}px`;
  setTimeout(() => {
    document.addEventListener("click", closeMenu, { once: true });
    document.addEventListener("keydown", (e) => e.key === "Escape" && closeMenu(),
      { once: true });
  }, 0);
}

function sequenceMenu(info, x, y) {
  if (info.kind === "primer") {
    const primer = (state.primers || []).find((p) => p.name === info.name);
    /* An oligo imported as a plain annotation is still an oligo; read off
       the strand it sits on it copies and edits like any other. */
    const onStrand = state.sequence.slice(info.start - 1, info.end);
    const sequence = primer ? primer.sequence
      : (info.sequence || (info.strand < 0 ? revcomp(onStrand) : onStrand));
    showMenu([
      { header: info.name },
      { label: "Edit as a new primer\u2026",
        action: () => openPrimerDialog({
          sequence, name: `${info.name}_2`,
        }) },
      { label: "Copy sequence", disabled: !sequence,
        action: () => sequence && copyText(sequence, info.name) },
      { label: "Remove primer", danger: true,
        action: () => removePrimer(info.name) },
    ], x, y);
    return;
  }
  const picked = state.sequence.slice(info.start, info.end);
  showMenu([
    { header: `${(info.end - info.start).toLocaleString()} bp selected` },
    { label: "New primer from selection\u2026",
      action: () => openPrimerDialog({ sequence: picked }) },
    { label: "New reverse primer\u2026",
      action: () => openPrimerDialog({ sequence: revcomp(picked) }) },
    { label: "Design a primer pair here", disabled: info.end - info.start < 60,
      action: () => {
        $("#design-range").value = `${info.start + 1}-${info.end}`;
        runDesign();
      } },
    { label: "Copy selection",
      action: () => copyText(picked, `${picked.length.toLocaleString()} bp`) },
    { label: "Copy reverse complement",
      action: () => copyText(revcomp(picked),
        `${picked.length.toLocaleString()} bp (reverse complement)`) },
  ], x, y);
}

function copySelection(selection = state.selection) {
  if (!selection || !state.sequence) return;
  const picked = state.sequence.slice(selection.start, selection.end);
  copyText(picked, `${picked.length.toLocaleString()} bp`);
}

/* ---------- the cloning planner ---------- */

/* A cloning is a backbone from one file and an insert from another.  The
   assembly panel plans a join inside the open design; this plans between
   files, which is the job people actually have. */
let clonePieces = [];
let cloneMethod = "ligation";
let clonePlan = null;                   // the last answer, shown in the pane
let cloneProduct = 0;                   // which product the pane is showing

const CLONE_HINTS = {
  ligation: "Cut a backbone and an insert, each from its own file, and join "
    + "them through their sticky ends.",
  gibson: "Pieces join through shared ends, so an insert goes in whole \u2014 "
    + "a gBlock or a PCR product with tails. Cut the backbone to open it.",
  golden_gate: "One Type IIS enzyme cuts every part, so parts go in whole. "
    + "A part carrying an extra site will not assemble as intended.",
};

function setCloneMethod(method) {
  cloneMethod = method;
  $("#cl-methods").querySelectorAll(".opt").forEach(
    (b) => b.classList.toggle("on", b.dataset.method === method));
  $("#cl-hint").textContent = CLONE_HINTS[method];
  $("#cl-enzyme-row").hidden = method !== "golden_gate";
  $("#cl-cip").closest("label").hidden = method !== "ligation";
  renderClonePieces();
  clonePieces.forEach((p, i) => loadCloneFragments(i));
  updateClonePlan();
}

function openCloneDialog() {
  if (!needDoc()) return;
  const designs = cloneSources();
  const other = designs.find((f) => f.path !== state.doc.path) || designs[0];
  const enzymes = $("#asm-enzymes").value || "EcoRI, BamHI";
  /* A selection on the map is the region you mean to replace. */
  const picked = state.selection
    ? [state.selection.start + 1, state.selection.end]
    : [1, Math.min(100, state.doc.length)];
  clonePieces = [
    { role: "vector", path: state.doc.path || (designs[0] && designs[0].path),
      enzymes, data: null, chosen: 0, open: "cut", remove: picked, strand: 1 },
    { role: "insert", path: other && other.path, enzymes, data: null,
      chosen: 0, open: "cut", remove: [1, 600], strand: 1 },
  ];
  clonePlan = null;
  cloneProduct = 0;
  $("#cl-name").value = "";
  $("#cl-save").hidden = true;
  $("#clone-dialog").hidden = false;
  setCloneMethod(cloneMethod);
}

function closeCloneDialog() {
  $("#clone-dialog").hidden = true;
}

/* Pairs of the file's own oligos that bracket a region, newest first.

   A primer pair designed for this construct names a region far better than
   two numbers copied out of another panel: it is the thing that will
   actually be ordered, and its ends are where the product really starts and
   stops.  A forward and a reverse that both bind, read round the circle
   from the forward one, bracket the span between them. */
function primerSites(piece, strand) {
  const out = [];
  for (const primer of (piece.data && piece.data.primers) || []) {
    for (const site of primer.sites || []) {
      /* One clean site: an oligo that lands in three places does not name a
         region, and picking which of them was meant is a different job. */
      if (!site.mismatches && Math.sign(site.strand) === strand) {
        out.push({ name: primer.name, site });
      }
    }
  }
  const once = out.filter(
    (p) => out.filter((q) => q.name === p.name).length === 1);
  return once.sort((a, b) => a.site.start - b.site.start);
}

/* The region two chosen oligos name, read from the one that primes forward
   round to the one that primes back. */
function spanFromPair(piece, forward, reverse) {
  const length = piece.data && piece.data.length;
  const f = primerSites(piece, 1).find((p) => p.name === forward);
  const r = primerSites(piece, -1).find((p) => p.name === reverse);
  if (!length || !f || !r) return null;
  const from = f.site.start;
  const to = r.site.end;
  const amplified = ((to - from) % length + length) % length + 1;
  return { from, to, amplified, removed: length - amplified };
}

/* The Type IIS enzyme the whole Golden Gate reaction runs on. */
const ggEnzyme = () => ($("#cl-enzyme")?.value || "").trim() || "BsaI";

/* Anything that opens as a molecule can be a piece: a gBlock or an amplicon
   usually arrives as a FASTA, which is not listed as a design. */
const cloneSources = () => (state.files || []).filter((f) => f.openable);

function renderClonePieces() {
  /* Re-rendering throws away the box being typed into, and the enzyme box
     is re-rendered on every keystroke it debounces.  Put the caret back. */
  const live = document.activeElement;
  const card = live && live.closest ? live.closest(".cl-piece") : null;
  /* Only a box worth putting the caret back into: a radio or an <svg> in the
     card has no usable class name, and one pasted into a selector throws --
     which used to leave the redrawn cards with none of their handlers. */
  const cls = card ? String(live.className).split(" ")[0] : "";
  const keep = /^[\w-]+$/.test(cls) ? {
    i: card.dataset.i, cls,
    from: live.selectionStart, to: live.selectionEnd,
  } : null;
  const designs = cloneSources();
  $("#cl-pieces").innerHTML = clonePieces.map((piece, i) => {
    const options = designs.map((f) =>
      `<option value="${esc(f.path)}"${f.path === piece.path ? " selected" : ""}>${
        esc(f.stem)}</option>`).join("");
    const label = piece.role === "vector" ? "Backbone" : `Insert ${i > 1 ? i : ""}`;
    return `<div class="cl-piece" data-i="${i}">
      <div class="field-row">
        <b>${esc(label.trim())}</b>
        <span class="spacer"></span>
        ${i > 1 ? `<button class="ghost sm cl-drop">Remove</button>` : ""}
      </div>
      ${cloneMethod === "golden_gate" && piece.role === "vector" ? "" : `
      <div class="field-row cl-open">
        <label class="chk"><input type="radio" name="cl-open-${i}" value="cut"${
          piece.open === "cut" ? " checked" : ""}> ${
          cloneMethod === "golden_gate" ? `Release with ${esc(ggEnzyme())}`
            : piece.role === "vector" ? "Cut with enzymes"
            : "Cut out a fragment"}</label>
        <label class="chk"><input type="radio" name="cl-open-${i}" value="${
          piece.role === "vector" ? "pcr" : "amplify"}"${
          piece.open === "cut" ? "" : " checked"}> ${
          piece.role === "vector" ? "Linearise by PCR" : "PCR amplify a region"}</label>
      </div>`}
      <div class="field-row">
        <select class="cl-file" aria-label="${esc(label.trim())} file">${options}</select>
        ${piece.open !== "cut" || (cloneMethod === "golden_gate" && piece.open === "cut")
          ? "" :
          `<input class="cl-enz mono" value="${esc(piece.enzymes)}" spellcheck="false"
             aria-label="Cut with" list="enzyme-list" placeholder="${
               cloneMethod === "gibson" ? "cut to open (optional)" : "EcoRI, BamHI"}">`}
      </div>
      ${piece.open === "cut" && cloneMethod !== "golden_gate"
        ? `<div class="cl-chips">${cutterChips(piece)}</div>` : ""}
      <div class="cl-mini" data-i="${i}"></div>
      ${piece.open !== "cut" ? `
      ${pairPicker(piece, i)}
      <div class="field-row">
        <label class="field sm">${piece.role === "vector" ? "Remove" : "Amplify"} from
          <input class="cl-from" type="number" min="1" value="${piece.remove[0]}"></label>
        <label class="field sm">to
          <input class="cl-to" type="number" min="1" value="${piece.remove[1]}"></label>
        ${piece.role === "vector" ? "" : `<label class="chk"><input type="checkbox"
          class="cl-flip"${piece.strand < 0 ? " checked" : ""}> reverse</label>`}
      </div>
      <div class="hint">${esc(pcrOpenNote(piece))}</div>` :
        /* Golden Gate cuts every part with the one Type IIS enzyme chosen for
           the reaction, so there is nothing to choose per piece -- but the
           mode still has to say that, rather than render an empty card. */
        cloneMethod === "golden_gate"
          ? `<div class="hint">The whole file goes in, and ${
              esc(ggEnzyme())} releases the part from it. Its sites have to be
              there already; if they are not, amplify the region instead.</div>`
        : `<div class="cl-frags">${renderCloneFragments(piece, i)}</div>`}
    </div>`;
  }).join("");

  if (keep) {
    const back = $(`#cl-pieces .cl-piece[data-i="${keep.i}"] .${keep.cls}`);
    if (back) {
      back.focus();
      try { back.setSelectionRange(keep.from, keep.to); } catch { /* not text */ }
    }
  }

  $("#cl-pieces").querySelectorAll(".cl-piece").forEach((row) => {
    const i = Number(row.dataset.i);
    row.querySelector(".cl-file").onchange = (e) => {
      clonePieces[i].path = e.target.value;
      clonePieces[i].chosen = 0;
      loadCloneFragments(i);
    };
    const enzBox = row.querySelector(".cl-enz");
    if (enzBox) {
      /* The box and the plan have to agree on every keystroke; only the
         fetch is worth waiting for.  Reading the value when the debounce
         fires instead loses whatever was typed in the meantime. */
      const later = debounceClone(i, () => loadCloneFragments(i));
      enzBox.addEventListener("focus", () => suggestEnzymes(enzBox));
      enzBox.oninput = (e) => {
        clonePieces[i].enzymes = e.target.value;
        clonePieces[i].chosen = e.target.value.trim() ? 0 : -1;
        suggestEnzymes(enzBox);
        later(e);
      };
    }
    row.querySelectorAll(".cl-open input").forEach((radio) => {
      radio.onchange = () => {
        clonePieces[i].open = radio.value;
        renderClonePieces();
        updateClonePlan();
      };
    });
    const from = row.querySelector(".cl-from");
    const to = row.querySelector(".cl-to");
    if (from && to) {
      const edit = () => {
        clonePieces[i].remove = [Number(from.value), Number(to.value)];
        row.querySelector(".hint").textContent = pcrOpenNote(clonePieces[i]);
        updateClonePlan();
      };
      from.oninput = edit;
      to.oninput = edit;
    }
    mountPieceMap(row.querySelector(".cl-mini"), i);
    const chose = (end) => (event) => {
      const piece = clonePieces[i];
      piece.pair = { ...(piece.pair || {}), [end]: event.target.value };
      const span = spanFromPair(piece, piece.pair.forward, piece.pair.reverse);
      if (span) {
        /* An insert is what the pair amplifies; a vector is opened by taking
           that region out, so its primers point the other way and the range
           to remove is everything they do not amplify. */
        const n = piece.data.length;
        piece.remove = piece.role === "vector"
          ? [(span.to % n) + 1, ((span.from - 2 + n) % n) + 1]
          : [span.from, span.to];
      }
      renderClonePieces();
      updateClonePlan();
    };
    const pf = row.querySelector(".cl-pf");
    const pr = row.querySelector(".cl-pr");
    if (pf) pf.onchange = chose("forward");
    if (pr) pr.onchange = chose("reverse");
    const flip = row.querySelector(".cl-flip");
    if (flip) flip.onchange = () => {
      clonePieces[i].strand = flip.checked ? -1 : 1;
      updateClonePlan();
    };
    bindPieceParts(row, i);
    const drop = row.querySelector(".cl-drop");
    if (drop) drop.onclick = () => {
      clonePieces.splice(i, 1);
      renderClonePieces();
      updateClonePlan();
    };
  });
}

/* The parts of a card that the answer from /api/fragments rewrites. */
function bindPieceParts(row, i) {
  row.querySelectorAll(".enz-chip").forEach((chip) => {
    chip.onclick = () => {
      const name = chip.dataset.enz;
      const have = clonePieces[i].enzymes.split(/[\s,]+/).filter(Boolean);
      const next = have.some((e) => e.toLowerCase() === name.toLowerCase())
        ? have.filter((e) => e.toLowerCase() !== name.toLowerCase())
        : have.concat(name);
      clonePieces[i].enzymes = next.join(", ");
      clonePieces[i].chosen = next.length ? 0 : -1;
      loadCloneFragments(i);
    };
  });
  row.querySelectorAll(".cl-frags input").forEach((radio) => {
    radio.onchange = () => {
      clonePieces[i].chosen = Number(radio.value);
      updateClonePlan();
    };
  });
}

/* Redraw just what the fragments answer changes, leaving the enzyme box as
   it is.  Replacing that input closes the browser's own suggestion list, and
   it is re-read on every keystroke -- so the list shut itself the moment the
   name you were halfway through typing was worth suggesting.  False when the
   card is not on screen in this shape and the whole panel has to be drawn. */
function refreshPieceCard(i) {
  const piece = clonePieces[i];
  const row = $(`#cl-pieces .cl-piece[data-i="${i}"]`);
  const chips = row && row.querySelector(".cl-chips");
  const frags = row && row.querySelector(".cl-frags");
  if (!piece || !chips || !frags) return false;
  chips.innerHTML = cutterChips(piece);
  frags.innerHTML = renderCloneFragments(piece, i);
  const mini = row.querySelector(".cl-mini");
  mini.innerHTML = "";
  mountPieceMap(mini, i);
  /* Clicking a chip edits the enzymes without touching the box they are
     typed into; while it has the caret, what is in it is the truth. */
  const box = row.querySelector(".cl-enz");
  if (box && box !== document.activeElement) box.value = piece.enzymes;
  bindPieceParts(row, i);
  return true;
}

/* Each end picked on its own.  Which oligo primes which way is a property
   of where it lands, not of what it was called, so the two lists are built
   from the binding sites -- and either can be chosen first. */
function pairPicker(piece, i) {
  const forwards = primerSites(piece, 1);
  const reverses = primerSites(piece, -1);
  if (!forwards.length && !reverses.length) return "";
  const held = piece.pair || {};
  const list = (cls, label, sites, chosen) => `<label class="field sm" style="flex:1">${
    label}
      <select class="${cls}"${sites.length ? "" : " disabled"}>
        <option value="">${sites.length ? "\u2014 none \u2014"
                                        : "none that bind this way"}</option>
        ${sites.map((p) => `<option value="${esc(p.name)}"${
          p.name === chosen ? " selected" : ""}>${esc(p.name)} \u00b7 ${
          p.site.start.toLocaleString()}</option>`).join("")}
      </select></label>`;
  const span = spanFromPair(piece, held.forward, held.reverse);
  const vector = piece.role === "vector";
  return `<div class="field-row">
    ${list("cl-pf", "Forward primer", forwards, held.forward)}
    ${list("cl-pr", "Reverse primer", reverses, held.reverse)}
  </div>
  ${span ? `<div class="hint">${esc(held.forward)} \u00d7 ${esc(held.reverse)}
    ${vector ? `leaves out ${span.removed.toLocaleString()} bp`
             : `amplifies ${span.amplified.toLocaleString()} bp`}, filled in
    below. The product is made with this pair, tails and all \u2014 pick
    only one of them and a pair is designed instead.</div>` : ""}`;
}

/* Typing enzyme names from memory is the worst part of planning a cloning,
   and the answer is already computed: these are the ones that cut once. */
function cutterChips(piece) {
  const cutters = (piece.data && piece.data.unique_cutters) || [];
  if (!cutters.length) return "";
  const on = new Set(piece.enzymes.split(/[\s,]+/).filter(Boolean)
    .map((e) => e.toLowerCase()));
  // In map order, not alphabetical: cutting an alphabetical list short hides
  // whichever enzyme you were looking for.
  return `<div class="enz-chips">${[...cutters].sort((a, b) => a.cut - b.cut).map((c) =>
    `<button type="button" class="enz-chip${on.has(c.enzyme.toLowerCase()) ? " on" : ""}"
       data-enz="${esc(c.enzyme)}" title="cuts once at ${c.cut.toLocaleString()}, ${
         esc(c.overhang_type)} end">${esc(c.enzyme)}
       <span class="muted">${c.cut.toLocaleString()}</span></button>`).join("")}</div>`;
}

/* The molecule each card is about, drawn small.  Clicking a feature is how
   you say "this is the bit I mean" -- typing two coordinates you had to read
   off another panel is the step that makes planning tiring. */
function mountPieceMap(host, i) {
  const piece = clonePieces[i];
  if (!host || !piece || !piece.data || !piece.data.features) return;
  const data = piece.data;
  if (!data.features.length && !(data.unique_cutters || []).length) return;
  const active = new Set(piece.enzymes.split(/[\s,]+/).filter(Boolean)
    .map((e) => e.toLowerCase()));
  const cuts = (data.unique_cutters || [])
    .filter((c) => active.has(c.enzyme.toLowerCase()))
    .map((c) => ({ enzyme: c.enzyme, cut: c.cut }));

  drawLinear(host, { length: data.length, name: data.name,
                     circular: data.circular, gc: data.gc },
             data.features, cuts,
             { width: 420, onSelect: (f) => pickFromMap(i, f) });
}

/* What clicking a feature means depends on what the card is doing with the
   molecule: name the region, or name the enzymes that flank it. */
function pickFromMap(i, f) {
  const piece = clonePieces[i];
  /* Golden Gate releases its parts with the Type IIS enzyme, so picking a
     pair of flanking cutters is not a move it has: the backbone is taken as
     it is, and clicking a feature on an insert means "amplify that". */
  if (cloneMethod === "golden_gate" && piece.open === "cut") {
    if (piece.role === "vector") return;
    piece.open = "amplify";
    piece.remove = [f.start, f.end];
    piece.strand = f.strand < 0 ? -1 : 1;
    renderClonePieces();
    updateClonePlan();
    return;
  }
  if (piece.open !== "cut") {
    piece.remove = [f.start, f.end];
    if (piece.open === "amplify") piece.strand = f.strand < 0 ? -1 : 1;
    renderClonePieces();
    updateClonePlan();
    return;
  }
  const cutters = piece.data.unique_cutters || [];
  if (!cutters.length) return;
  /* The pair that brackets what you clicked is the pair you would have gone
     looking for by hand -- and on a plasmid "before" can mean round the far
     side of the origin.  A site inside the feature would cut the thing you
     are trying to keep. */
  const n = piece.data.length;
  const inside = (c) => (f.wraps
    ? c.cut >= f.start || c.cut <= f.end
    : c.cut >= f.start && c.cut <= f.end);
  const outside = cutters.filter((c) => !inside(c));
  if (!outside.length) {
    toast(`Every single cutter sits inside ${f.name}`, "error");
    return;
  }
  const away = (from, to) => (piece.data.circular
    ? ((to - from) % n + n) % n : to - from);
  const nearest = (score) => {
    const reachable = outside.filter((c) => score(c) >= 0);
    return reachable.length
      ? reachable.reduce((best, c) => (score(c) < score(best) ? c : best))
      : null;
  };
  const left = nearest((c) => away(c.cut, f.start));
  const right = nearest((c) => away(f.end, c.cut));
  const picked = [left, right].filter(Boolean).map((c) => c.enzyme);
  if (!picked.length) {
    toast(`No single cutter flanks ${f.name}`, "error");
    return;
  }
  piece.enzymes = [...new Set(picked)].join(", ");
  piece.chosen = 0;
  loadCloneFragments(i);
}

function renderCloneFragments(piece, i) {
  const whole = cloneMethod === "gibson" || (piece.data && !piece.data.circular)
    ? `<label class="cl-frag">
         <input type="radio" name="cl-frag-${i}" value="-1"${
           piece.chosen === -1 ? " checked" : ""}>
         <b>whole molecule</b>
         <span class="muted">as it is in the file</span></label>`
    : "";
  if (piece.error) return whole + `<div class="flash danger">${esc(piece.error)}</div>`;
  if (!piece.enzymes.trim()) return whole || `<div class="empty">Name the enzymes.</div>`;
  if (!piece.data) return whole + `<div class="empty">Cutting\u2026</div>`;
  if (!piece.data.fragments.length) {
    return whole + `<div class="flash">${esc(piece.enzymes)} does not cut ${
      esc(piece.data.name)}.</div>`;
  }
  return whole + piece.data.fragments.map((f, index) => `
    <label class="cl-frag">
      <input type="radio" name="cl-frag-${i}" value="${index}"${
        index === piece.chosen ? " checked" : ""}>
      <b>${f.length.toLocaleString()} bp</b>
      <span class="mono muted">${esc(endLabel(f.left))} \u2192 ${
        esc(endLabel(f.right))}</span>
      <span class="muted">${esc(f.features.slice(0, 3).join(", "))}</span>
    </label>`).join("");
}

const endLabel = (end) => (end.kind === "blunt" ? "blunt" : `${end.kind}${end.bases}`);

/* What is written on an end is not what decides whether it joins: two ends
   anneal when their top-strand keys match, and for anything but a
   palindromic overhang the two readings differ. */
const endKey = (end) => end.key || endLabel(end);
const wholePiece = (p) => cloneMethod === "golden_gate" || p.chosen === -1;

/* Whether the chosen pieces can close a circle: some order of them, with
   each one free to go in either way round.  Counting how often an end key
   appears instead -- which is what this did -- calls a vector cut with one
   enzyme and an insert cut with another compatible because each end has a
   twin, and cries mismatch over any insert that has to go in backwards. */
function closes(frags) {
  const flip = (k) => (k === "blunt" ? k : k.slice(0, 2) + revcomp(k.slice(2)));
  const ends = (f, rev) => (rev
    ? [flip(endKey(f.right)), flip(endKey(f.left))]
    : [endKey(f.left), endKey(f.right)]);
  const [head, open] = ends(frags[0], false);
  const walk = (tail, left) => (left.length
    ? left.some((f, i) => [false, true].some((rev) => {
        const [l, r] = ends(f, rev);
        return l === tail && walk(r, left.filter((_, j) => j !== i));
      }))
    : tail === head);
  return walk(open, frags.slice(1));
}

const BLUNT_END = { kind: "blunt", bases: "", key: "blunt" };

/* What the PCR on this piece would give, and why it is worth doing. */
function pcrOpenNote(piece) {
  if (!piece.data) return "Reading the file\u2026";
  if (piece.open === "amplify") {
    const size = amplifiedLength(piece);
    if (size === null) return "The region must lie inside the molecule.";
    if (size < 30) return "Select at least 30 bp to amplify.";
    return `${size.toLocaleString()} bp amplified${
      piece.strand < 0 ? ", reversed" : ""}; the tails this method needs are `
      + "added to the primers for you.";
  }
  const opened = openedLength(piece);
  if (!piece.data.circular) return "This molecule is already linear.";
  if (opened === null) return "The region must lie inside the molecule "
    + "and leave a backbone behind.";
  return `${opened.toLocaleString()} bp backbone, blunt and unphosphorylated; `
    + "the two primers are designed for you.";
}

function amplifiedLength(piece) {
  if (!piece.data) return null;
  const n = piece.data.length;
  const [from, to] = piece.remove;
  if (!(from >= 1 && from <= n && to >= 1 && to <= n)) return null;
  if (!piece.data.circular && to < from) return null;
  return ((to - (from - 1)) % n + n) % n || n;
}

function openedLength(piece) {
  if (!piece.data || !piece.data.circular) return null;
  const n = piece.data.length;
  const [from, to] = piece.remove;
  if (!(from >= 1 && from <= n && to >= 1 && to <= n)) return null;
  const span = ((to - (from - 1)) % n + n) % n || n;
  return n - span || null;              // removing all of it leaves nothing
}

const cloneTimers = {};
const debounceClone = (i, fn) => (e) => {
  const value = e.target.value;
  clearTimeout(cloneTimers[i]);
  cloneTimers[i] = setTimeout(() => fn(value), 350);
};

async function loadCloneFragments(i) {
  const piece = clonePieces[i];
  if (!piece || !piece.path) return;
  /* Two edits in flight answer out of order often enough to matter: the
     slower one would paint the fragments of an enzyme already replaced. */
  const token = (piece.token || 0) + 1;
  piece.token = token;
  /* The molecule itself has not changed while you type an enzyme name, so
     its map and its list of single cutters stay up; only a different file
     makes them wrong. */
  if (piece.dataPath !== piece.path) piece.data = null;
  piece.error = "";
  if (!piece.enzymes.trim() && piece.open !== "pcr") piece.chosen = -1;
  if (!refreshPieceCard(i)) renderClonePieces();
  const named = piece.enzymes.split(/[\s,]+/).filter(Boolean);
  const last = named[named.length - 1] || "";
  const known = (name) =>
    knownEnzymes.some((n) => n.toLowerCase() === name.toLowerCase());
  /* "Bam" on the way to "BamHI" is not a typo yet, and asking the server
     about it only answers 400.  A name finished with a comma or a space, or
     one that is already an enzyme, is sent at once. */
  const enzymes = (document.activeElement
      === $(`#cl-pieces .cl-piece[data-i="${i}"] .cl-enz`)
    && last && !known(last) && !/[\s,]$/.test(piece.enzymes)
    && knownEnzymes.some((n) => n.toLowerCase().startsWith(last.toLowerCase())))
    ? named.slice(0, -1) : named;
  try {
    piece.data = await api("/fragments", { path: piece.path, enzymes });
    piece.dataPath = piece.path;
  } catch (err) {
    piece.error = err.message;
    // Keep the map and the chips: what failed is this set of enzymes, not
    // the molecule they were going to cut.
    if (piece.data && piece.dataPath === piece.path) {
      piece.data = { ...piece.data, cuts: 0, fragments: [] };
    }
  }
  if (clonePieces[i] !== piece || piece.token !== token) return;
  /* A range left over from a longer file would be refused by the server. */
  if (piece.data && piece.data.length) {
    const n = piece.data.length;
    piece.remove = piece.remove.map((x) => Math.min(Math.max(1, x), n));
  }
  /* The biggest piece of a donor plasmid is its own backbone, never the
     insert, so an insert row starts on the next one down -- unless a piece
     further down is the one carrying the origin, which is the backbone
     wherever it happens to fall in the size order. */
  if (cloneMethod === "ligation" && piece.role === "insert"
      && piece.data && piece.data.fragments.length > 1) {
    const backbone = (f) => (f.features || []).some(
      (name) => /\bori\b|origin|^rep/i.test(name));
    const pick = piece.data.fragments.findIndex((f, k) => k > 0 && !backbone(f));
    piece.chosen = pick >= 0 ? pick : 1;
  }
  if (!refreshPieceCard(i)) renderClonePieces();
  updateClonePlan();
}

/* Whether the chosen pieces can actually close, worked out from their ends
   before anything is sent: an end with no partner is the usual reason a
   ligation gives nothing. */
/* What the chosen pieces are, and -- for a restriction cloning, where the
   answer is knowable without the server -- whether they can close. */
function updateClonePlan() {
  /* Any change here makes the last answer obsolete, and a Save button that
     outlives the plan it belongs to saves the wrong construct. */
  if (clonePlan) {
    clonePlan = null;
    $("#cl-save").hidden = true;
    $("#cl-preview").innerHTML = `<div class="empty">The parts changed.
      Plan it again to see the construct.</div>`;
  }
  const out = $("#cl-plan");
  const sizes = [];
  const cut = [];
  let unknown = false;                  // a piece whose ends we cannot see
  for (const piece of clonePieces) {
    if (piece.open === "amplify") {
      const size = amplifiedLength(piece);
      if (size === null || size < 30) {
        out.className = "pd-stats warn";
        out.textContent = pcrOpenNote(piece);
        $("#cl-run").disabled = true;
        renderRibbon();
        return;
      }
      sizes.push(`${size.toLocaleString()} bp amplified`);
      unknown = true;             // its ends are made by the tails, not read
      continue;
    }
    if (piece.open === "pcr") {
      const opened = openedLength(piece);
      if (opened === null) {
        out.className = "pd-stats warn";
        out.textContent = pcrOpenNote(piece);
        $("#cl-run").disabled = true;
        renderRibbon();
        return;
      }
      sizes.push(`${opened.toLocaleString()} bp opened`);
      // Inverse PCR leaves blunt ends, which is what decides what can go in.
      cut.push({ length: opened, left: BLUNT_END, right: BLUNT_END });
      continue;
    }
    if (wholePiece(piece)) {
      const file = (state.files || []).find((f) => f.path === piece.path);
      sizes.push(file ? `${file.stem} whole` : "whole molecule");
      /* A closed plasmid has no ends; sending it whole to a ligation is the
         one case where the answer is knowable before the server says so. */
      if (piece.data && piece.data.circular && cloneMethod !== "golden_gate") {
        out.className = "pd-stats warn";
        out.textContent = `cut or linearise ${
          file ? file.stem : "this plasmid"} first \u2014 a closed circle has `
          + "no ends to join";
        $("#cl-run").disabled = true;
        renderRibbon();
        return;
      }
      if (piece.data && piece.data.whole_ends) {
        cut.push({ length: piece.data.length, ...piece.data.whole_ends });
      } else {
        unknown = true;
      }
      continue;
    }
    const fragment = piece.data && piece.data.fragments[piece.chosen];
    if (!fragment) {
      out.className = "pd-stats muted";
      out.textContent = "\u2014";
      $("#cl-run").disabled = true;
      renderRibbon();
      return;
    }
    sizes.push(`${fragment.length.toLocaleString()} bp`);
    cut.push(fragment);
  }
  $("#cl-run").disabled = clonePieces.length < 2;

  const bits = [sizes.join(" + ")];
  if (cut.length === clonePieces.length) {
    bits[0] += ` \u2192 ${cut.reduce((n, f) => n + f.length, 0).toLocaleString()} bp`;
  }
  let warn = false;
  if (cloneMethod === "ligation") {
    const insert = cut[1];
    if (insert && endKey(insert.left) === endKey(insert.right)) {
      bits.push("the insert has the same end both ways, "
        + "so it can go in either orientation");
    }
    if (!unknown && cut.length === clonePieces.length && !closes(cut)) {
      bits.push("these ends cannot close a circle");
      warn = true;
    }
  } else if (cloneMethod === "gibson") {
    bits.push("the shared ends are measured when you plan it");
  } else {
    bits.push(`cut with ${$("#cl-enzyme").value.trim() || "BsaI"}`);
  }
  out.className = warn ? "pd-stats warn" : "pd-stats";
  out.textContent = bits.join(" \u00b7 ");
  renderRibbon();
}

/* The parts in order, with what joins them: the shape of the plan at a
   glance, which a column of cards does not give you. */
function renderRibbon() {
  const product = clonePlan && (clonePlan.products || [])[cloneProduct];
  /* Once a plan exists the assembler decides the order and which way round
     each piece went, and that is what the junctions belong to; the cards are
     only a guess at it. */
  const nodes = product
    ? product.provenance.map((span) => ({
        name: span.name, size: span.end - span.start + 1,
        flipped: span.strand < 0 }))
    : clonePieces.map((piece) => {
        const file = (state.files || []).find((f) => f.path === piece.path);
        return {
          name: file ? file.stem : "?",
          flipped: piece.strand < 0 && piece.open === "amplify",
          size: piece.open === "pcr" ? openedLength(piece)
            : piece.open === "amplify" ? amplifiedLength(piece)
            : piece.data && piece.data.fragments[piece.chosen]
              ? piece.data.fragments[piece.chosen].length
              : piece.data && piece.data.length,
        };
      });
  const seams = product ? product.seams || [] : [];
  const label = (seam) => !seam ? "\u2500\u2500"
    : seam.homology ? `${seam.homology} bp` : esc(seam.overhang || "blunt");
  const drawn = nodes.map((node, i) => {
    /* An assembled part is named with its own size; printing it again reads
       as two different numbers. */
    const named = String(node.name);
    const size = /bp\)?$/.test(named) ? ""
      : `<span class="muted">${node.size ? kb(node.size) : "\u2026"}</span>`;
    return `<span class="cw-node">${esc(named.slice(0, 26))} ${size}
      ${node.flipped ? '<span class="muted">rev</span>' : ""}</span>`
      + (i < nodes.length - 1 ? `<span class="cw-seam">${label(seams[i])}</span>` : "");
  });
  const close = seams.length >= nodes.length && nodes.length
    ? `<span class="cw-seam">${label(seams[nodes.length - 1])}</span>
       <span class="muted">\u21ba</span>` : "";
  $("#cl-ribbon").innerHTML = drawn.join("") + close;
}

const kb = (bp) => (bp >= 10000 ? `${(bp / 1000).toFixed(1)} kb`
  : bp.toLocaleString() + " bp");

async function runClonePlan() {
  const body = {
    doc_id: state.doc.doc_id,
    method: cloneMethod,
    enzyme: $("#cl-enzyme").value.trim() || "BsaI",
    dephosphorylate: $("#cl-cip").checked,
    pieces: clonePieces.map((p) => ({
      path: p.path, role: p.role, strand: p.strand || 1,
      /* Golden Gate cuts every part with its own enzyme, so the parts go in
         whole whatever the row happens to be showing. */
      fragment: wholePiece(p) ? null : p.chosen,
      /* An amplified piece has no enzyme box on show, so whatever is left
         in it is stale; the sites come from the backbone instead. */
      enzymes: cloneMethod === "golden_gate" || p.open !== "cut"
        ? [] : p.enzymes.split(/[\s,]+/).filter(Boolean),
      remove: p.open === "pcr" ? p.remove : null,
      amplify: p.open === "amplify" ? p.remove : null,
      /* Which oligos the region was named with, so the answer can show them
         beside the pair it suggests. */
      chosen_primers: p.open === "cut" ? []
        : [(p.pair || {}).forward, (p.pair || {}).reverse].filter(Boolean),
    })),
  };
  $("#cl-run").disabled = true;
  let data;
  try { data = await api("/clone", body); }
  catch (err) {
    $("#cl-plan").className = "pd-stats danger";
    $("#cl-plan").textContent = err.message;
    $("#cl-run").disabled = false;
    return;
  }
  $("#cl-run").disabled = false;
  /* We asked about primers and the answer does not mention them at all --
     not "none found", but no such field.  That is a server from before the
     field existed, quietly dropping it, and no reload will change it. */
  if (body.pieces.some((p) => (p.chosen_primers || []).length)
      && data.chosen_primers === undefined) {
    staleNotice("this server does not know about chosen primers",
                "restart <code>slothgene serve</code> to see them");
  }
  clonePlan = data;
  cloneProduct = 0;
  renderWorkbench();
  renderHistory();
}

/* The right-hand pane: what you would actually get, while the plan is still
   open to change.  Closing the dialog to read the answer somewhere else is
   what made the old one tiring. */
function renderWorkbench() {
  const host = $("#cl-preview");
  const data = clonePlan;
  if (!data) return;
  const products = data.products || [];
  const notes = [
    ...(data.warnings || []).map((w) => [`warn`, w]),
    ...(data.risks || []).map((r) => ["warn", r.detail]),
  ].map(([kind, text]) => `<div class="flash ${kind}">${esc(text)}</div>`).join("");

  if (!products.length) {
    host.innerHTML = notes || `<div class="flash">Nothing assembled.</div>`;
    $("#cl-save").hidden = true;
    renderRibbon();
    return;
  }
  cloneProduct = Math.min(cloneProduct, products.length - 1);
  const p = products[cloneProduct];
  const picker = products.length < 2 ? "" :
    `<div class="field-row" id="cl-products">${products.map((x, i) =>
      `<button class="ghost sm${i === cloneProduct ? " on" : ""}" data-i="${i}"
        >${x.length.toLocaleString()} bp</button>`).join("")}</div>`;

  host.innerHTML = `
    ${picker}
    <div class="field-row">
      <b>${p.length.toLocaleString()} bp</b>
      <span class="pill${p.circular ? "" : " grey"}">${
        p.circular ? "circular" : "linear"}</span>
      ${p.circular && !p.transforms
        ? '<span class="pill danger-pill">will not transform</span>' : ""}
      <span class="muted">${Math.round((p.gc || 0) * 100)}% GC</span>
    </div>
    <div class="muted" style="font-size:11.5px">${esc(p.layout)}</div>
    <div id="cl-map"></div>
    <div class="cw-sub">Junctions</div>
    ${(p.seams || []).map(seamCard).join("") || '<div class="empty">None.</div>'}
    ${(data.primers || []).length ? `<div class="cw-sub">Oligos to order</div>`
      + data.primers.map(oligoRow).join("") : ""}
    ${(data.chosen_primers || []).length ? `<div class="cw-sub">Primers you chose</div>
      <div class="hint">${chosenNote(data.chosen_primers)}</div>`
      + data.chosen_primers.map(chosenRow).join("") : ""}
    ${notes}`;

  drawCircular($("#cl-map"),
               { length: p.length, name: $("#cl-name").value.trim() || "construct",
                 circular: p.circular, gc: p.gc },
               p.map || [], [], { width: 540, height: 540,
                                  provenance: p.provenance });
  host.querySelectorAll("#cl-products button").forEach((b) => {
    b.onclick = () => { cloneProduct = Number(b.dataset.i); renderWorkbench(); };
  });
  host.querySelectorAll(".copy-oligo").forEach((b) => {
    b.onclick = () => copyText(b.dataset.seq, b.dataset.name);
  });
  $("#cl-save").hidden = false;
  renderRibbon();
}

/* A seam drawn as both strands with the stagger between them.  "5'CCGG ->
   5'CTAG" asks you to complement bases in your head; this does not. */
function seamCard(seam) {
  const cell = 11, padX = 24, topY = 20, botY = 42, midY = 27;
  const cols = seam.top.length;
  const W = padX * 2 + cols * cell;
  const frame = seam.frame;
  const H = frame ? 64 : 50;
  const wx = padX + seam.watson_col * cell;
  const cx = padX + seam.crick_col * cell;

  const strand = (row, y) => row.map((c, i) =>
    `<text x="${(padX + i * cell + cell / 2).toFixed(1)}" y="${y}"
       text-anchor="middle" class="seam-base ${
         c.src === "up" ? "seam-up" : "seam-down"}">${esc(c.b)}</text>`).join("");

  let codons = "";
  if (frame && frame.codons.length) {
    const column = new Map(seam.top.map((c, i) => [c.at, i]));
    codons = frame.codons.map((c) => {
      const at = column.get(c.at);
      if (at === undefined || at + 3 > cols) return "";
      const x = padX + at * cell + 1;
      return `<g><rect x="${x.toFixed(1)}" y="${botY + 4}" width="${cell * 3 - 2}"
          height="13" rx="2" class="seam-codon${c.aa === "*" ? " stop" : ""}"/>
        <text x="${(x + cell * 1.5).toFixed(1)}" y="${botY + 13.5}"
          text-anchor="middle" class="seam-aa">${esc(c.aa)}</text></g>`;
    }).join("");
  }

  const seal = seam.homology
    ? `<span class="pill">${seam.homology} bp shared${
        seam.tm ? ` \u00b7 Tm ${seam.tm}\u00b0C` : ""}</span>`
    : `<span class="pill${seam.seal === "sealed" ? "" : " grey"}">${
        esc(seam.seal)}</span>`
      + (seam.regenerated.length
        ? ` <span class="pill">regenerates ${esc(seam.regenerated.join(", "))}</span>`
        : "");
  const badge = !frame ? "" : frame.status === "in_frame"
    ? `<span class="pill">in frame: ${esc(frame.upstream)}\u2013${
        esc(frame.downstream)}${frame.linker
          ? ` (${frame.linker} bp linker)` : ""}</span>`
    : `<span class="pill danger-pill">${
        frame.status === "stop_codon" ? "stop codon" : `out of frame by ${
          frame.shift}`} between ${esc(frame.upstream)} and ${
          esc(frame.downstream)}</span>`;

  return `<div class="seam">
    <div class="seam-head">
      <span>${esc(seam.upstream)} <span class="muted">\u2502</span>
        <span style="color:var(--accent)">${esc(seam.downstream)}</span>
        <span class="muted">at ${seam.at.toLocaleString()}</span></span>
      <span>${seal} ${badge}</span>
    </div>
    <svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}">
      <text x="2" y="${topY}" class="seam-tick">5\u2032</text>
      <text x="${W - 2}" y="${topY}" text-anchor="end" class="seam-tick">3\u2032</text>
      <text x="2" y="${botY}" class="seam-tick">3\u2032</text>
      <text x="${W - 2}" y="${botY}" text-anchor="end" class="seam-tick">5\u2032</text>
      ${strand(seam.top, topY)}${strand(seam.bottom, botY)}
      <path d="M${wx},${topY - 10} L${wx},${midY} L${cx},${midY} L${cx},${botY + 3}"
        class="seam-cut"/>
      ${codons}
    </svg></div>`;
}

/* An oligo reads as two things: a 5' tail that anneals to nothing in the
   first cycle, and the 3' core that decides the Tm. */
function oligoRow(p) {
  const body = p.tail
    ? `<span class="o-tail" title="5\u2032 cloning tail">${esc(p.tail)}</span>`
      + `<span class="o-core" title="anneals to the template">${esc(p.anneal)}</span>`
    : `<span class="o-core">${esc(p.sequence)}</span>`;
  return `<div class="oligo">
    <div class="field-row"><b>${esc(p.name)}</b>
      <span class="muted">${p.sequence.length} nt \u00b7 core Tm ${p.tm}\u00b0C</span>
      <span class="spacer"></span>
      <button class="ghost sm copy-oligo" data-seq="${esc(p.sequence)}"
        data-name="${esc(p.name)}">Copy</button></div>
    <div class="oligo-seq">5\u2032-${body}-3\u2032</div></div>`;
}

/* What to say above the oligos the user named the region with.  An oligo
   from the freezer may well already carry the arm this join needs -- plenty
   of stored primers were ordered for exactly this construct -- so the one
   thing not to do is assert that it does not. */
function chosenNote(chosen) {
  const tailed = chosen.filter((p) => ((p.sites || [])[0] || {}).tail).length;
  const needs = cloneMethod === "gibson" ? "homology arm"
    : cloneMethod === "golden_gate" ? "Type IIS overhang" : "restriction site";
  const used = chosen.filter((p) => p.used);
  if (used.length) {
    return `The product was amplified with ${
      used.map((p) => p.name).join(" and ")}, exactly as ${
      used.length > 1 ? "they are" : "it is"} \u2014 whatever tail
      ${used.length > 1 ? "they" : "it"} carr${used.length > 1 ? "y" : "ies"}
      is the ${needs} this join gets, and nothing was added. Set a primer
      back to \u2014 none \u2014 to have a pair designed instead.`;
  }
  if (!tailed) {
    return `These named the region. They are in your freezer but carry no
      ${needs}, so the pair above is what this join needs ordering.`;
  }
  return `These named the region. ${tailed === chosen.length ? "Both" : "One"}
    already carr${tailed === 1 ? "ies" : "y"} a 5\u2032 tail, in orange below.
    If that tail is the ${needs} this join wants, the pair above is a reorder
    of oligos you already have \u2014 slothgene does not compare them for you.`;
}

/* An oligo the user already has.  Its tail, if it has one, is the part that
   does not anneal to the template it was found on -- which is where a
   cloning tail lives, so it is shown the same way a designed one is. */
function chosenRow(p) {
  const site = (p.sites || [])[0];
  const tail = (site && site.tail) || "";
  const body = tail
    ? `<span class="o-tail" title="5\u2032 tail: does not anneal to this template"
        >${esc(tail)}</span><span class="o-core" title="anneals to the template"
        >${esc(p.sequence.slice(tail.length))}</span>`
    : `<span class="o-core">${esc(p.sequence)}</span>`;
  return `<div class="oligo chosen">
    <div class="field-row"><b>${esc(p.name)}</b>
      <span class="muted">${p.length} nt${site
        ? ` \u00b7 ${site.start.toLocaleString()}\u2013${site.end.toLocaleString()} ${
            site.strand > 0 ? "forward" : "reverse"} \u00b7 Tm ${site.tm}\u00b0C${
            tail ? ` \u00b7 ${tail.length} nt 5\u2032 tail` : ""}`
        : " \u00b7 does not bind this file"}</span>
      <span class="spacer"></span>
      <button class="ghost sm copy-oligo" data-seq="${esc(p.sequence)}"
        data-name="${esc(p.name)}">Copy</button></div>
    <div class="oligo-seq">5\u2032-${body}-3\u2032</div>
    </div>`;
}

async function saveClonePlan() {
  if (!clonePlan) return;
  const name = $("#cl-name").value.trim() || `${state.doc.name}_assembly`;
  await busy($("#cl-save"), async () => {
    try {
      const result = await api("/assemble/save", {
        doc_id: state.doc.doc_id, index: cloneProduct, name });
      toast(`Saved ${result.path}`);
      state.files = (await api("/workspace")).files;
      renderFiles();
      closeCloneDialog();
      await openDoc(result.path);
    } catch (err) {
      toast(`Could not save: ${err.message}`, "error");
    }
  });
}

/* ---------- the primer dialog ---------- */

let draftTimer = null;
//: The oligo the dialog was opened about: the one Save writes back to.
let editingPrimer = "";

function openPrimerDialog({ sequence = "", name = "", about = "",
                            editing = "" } = {}) {
  if (!state.doc) return;
  editingPrimer = editing;
  $("#pd-name").value = name;
  $("#pd-seq").value = (sequence || "").toUpperCase();
  /* Opened about an oligo already on the design it is that oligo's window:
     the edit goes back to that entry, and adding from it makes a variant,
     which the server names apart. */
  $("#pd-title").textContent = about || "New primer";
  $("#pd-add").textContent = about ? "Add as a new primer" : "Add primer";
  $("#pd-add").className = editing ? "ghost" : "";
  $("#pd-save").hidden = !editing;
  $("#pd-split").hidden = true;
  paintPrimerBox(0);
  $("#primer-dialog").hidden = false;
  $("#pd-seq").focus();
  // Select-all is for a box you are about to replace, not one you opened to
  // read: on an oligo already on the design, one keystroke would wipe it.
  if (about) $("#pd-seq").setSelectionRange(0, 0); else $("#pd-seq").select();
  checkDraft();
}

/* The oligo written out as the two things it is: the 5' bases that are not
   on the template -- an overlap for Gibson, a restriction site, a tag -- and
   the 3' stretch that anneals and sets the Tm.  Lower case for the annealed
   part is the convention a cloning tool is read in. */
function showPrimerSplit(sequence, site) {
  const host = $("#pd-split");
  const bases = (sequence || "").toUpperCase();
  paintPrimerBox(site ? (site.tail || "").length : 0);
  if (!bases || !site) { host.hidden = true; return; }
  const tail = (site.tail || "").toUpperCase();
  const annealed = bases.slice(tail.length);
  host.hidden = false;
  host.innerHTML = `<span class="muted">5\u2032 </span>`
    + (tail ? `<span class="pd-tail">${esc(tail)}</span>` : "")
    + `<span class="pd-anneal">${esc(annealed)}</span>`
    + `<span class="muted"> 3\u2032</span>`
    + `<span class="pd-note">${tail
        ? `${tail.length} nt of 5\u2032 tail, not on the template \u2014 it ends `
          + `up in the product; ${annealed.length} anneal`
        : `all ${annealed.length} bases anneal; no tail`}</span>`;
}

/* An oligo already on the design, opened about itself. */
function showPrimer(name) {
  const primer = (state.primers || []).find((p) => p.name === name);
  const arrow = primerTrack().find((p) => p.name === name);
  const sequence = primer ? primer.sequence : (arrow && arrow.sequence);
  if (!sequence) return;
  openPrimerDialog({ sequence, name, about: name, editing: name });
}

/* How many 5' bases the last answer said were unaligned.  Typing moves the
   boundary before the server has been asked again, so the box is repainted
   at once with what we knew and again when the answer lands; between the
   two it can be out by the characters just typed, never by more. */
let tailLength = 0;

function paintPrimerBox(length) {
  if (length !== undefined) tailLength = length;
  const box = $("#pd-seq");
  const ghost = $("#pd-ghost");
  if (!box || !ghost) return;
  const bases = box.value;
  const cut = Math.min(tailLength, bases.length);
  ghost.innerHTML = (cut
    ? `<span class="pd-tail">${esc(bases.slice(0, cut))}</span>` : "")
    + esc(bases.slice(cut));
  ghost.scrollTop = box.scrollTop;
}

/* Both ways out of the dialog write the same oligo, so neither is offered
   for bases that are not one. */
const allowPrimerWrite = (ok) => {
  $("#pd-add").disabled = !ok;
  $("#pd-save").disabled = !ok;
};

function closePrimerDialog() {
  $("#primer-dialog").hidden = true;
  clearTimeout(draftTimer);
}

/* What the oligo in the box would actually do, recomputed as it is edited:
   a primer is only as good as where it lands, and that is the server's
   answer, not something to approximate in the browser. */
async function checkDraft() {
  clearTimeout(draftTimer);
  const out = $("#pd-stats");
  const sequence = $("#pd-seq").value.trim();
  if (!sequence) { out.className = "pd-stats muted"; out.textContent = "\u2014"; return; }
  draftTimer = setTimeout(async () => {
    let report;
    try {
      report = await api("/primers/check", {
        doc_id: state.doc.doc_id, sequence,
        name: $("#pd-name").value.trim() || "new primer",
      });
    } catch (err) {
      out.className = "pd-stats danger";
      out.textContent = err.message;
      allowPrimerWrite(false);
      return;
    }
    allowPrimerWrite(report.length >= 8);
    const site = report.sites[0];
    const bits = [
      `${report.length}-mer`,
      `${Math.round(report.gc * 100)}% GC`,
    ];
    if (site) {
      bits.push(`binds ${site.start.toLocaleString()}..${site.end.toLocaleString()} ${
        site.strand > 0 ? "forward" : "reverse"}`);
      bits.push(`Tm ${site.tm}\u00b0C over ${site.annealed} annealed bases`);
      if (site.tail) bits.push(`${site.tail.length} nt 5\u2032 tail`);
      if (site.mismatches) bits.push(`${site.mismatches} mismatch(es)`);
      if (report.sites.length > 1) bits.push(`${report.sites.length} binding sites`);
    } else {
      bits.push("does not bind this template");
    }
    out.className = site ? "pd-stats" : "pd-stats warn";
    out.textContent = bits.join(" \u00b7 ");
    showPrimerSplit(sequence, site);
  }, 220);
}

/* ---------- primers on the design ---------- */

async function removePrimer(name) {
  try {
    await api("/primers/remove", { doc_id: state.doc.doc_id, name });
  } catch (err) {
    sequenceView.selLabel.innerHTML = `<span class="danger">${esc(err.message)}</span>`;
    return;
  }
  markDirty(true);
  await refreshAnnotation();
  sequenceView.selLabel.innerHTML = `removed <b>${esc(name)}</b>`;
  toast(`Removed primer ${name}`);
}

/* Re-read the record: a primer is both an oligo and a feature, and the map,
   the table and the sequence view should never disagree about the list. */
async function refreshAnnotation() {
  const payload = await api(`/doc/${encodeURIComponent(state.doc.doc_id)}/features`);
  state.features = payload.features;
  state.primers = payload.primers;
  state.doc.feature_count = payload.features.length;
  state.doc.primer_count = payload.primers.length;
  renderHeader();
  renderMap();
  renderFeatures();
  renderHistory();
  loadSequenceView();
  sequenceView.setReads(state.tracks);
}

async function addPrimer(selection, strand) {
  return addPrimerFrom({
    start: selection.start + 1, end: selection.end, strand,
  });
}

async function addPrimerFrom(body) {
  let result;
  try {
    result = await api("/primers/add", { doc_id: state.doc.doc_id, ...body });
  } catch (err) {
    sequenceView.selLabel.innerHTML =
      `<span class="danger">${esc(err.message)}</span>`;
    throw err;
  }
  const p = result.primer;
  markDirty(true);
  await refreshAnnotation();
  sequenceView.selLabel.innerHTML =
    `added <b>${esc(p.name)}</b> \u00b7 ${p.length} nt \u00b7 Tm ${p.tm}\u00b0
     \u00b7 ${Math.round(p.gc * 100)}% GC`;
  toast(`Added primer ${p.name}`);
}

/* Edits live in the server's memory until they are saved; the header says
   so for as long as that is true, instead of offering Save once and then
   letting the button scroll away. */
function markDirty(dirty) {
  if (!state.doc) return;
  if (dirty) state.dirtyDocs.add(state.doc.path);
  else state.dirtyDocs.delete(state.doc.path);
  try {
    sessionStorage.setItem(`slothgene:dirty:${state.root}`,
      JSON.stringify([...state.dirtyDocs]));
  } catch { /* private window */ }
  renderDirty();
}

function renderDirty() {
  const dirty = Boolean(state.doc) && state.dirtyDocs.has(state.doc.path);
  $("#dirty").hidden = !dirty;
  $("#save-doc").hidden = !dirty;
  document.querySelectorAll(".file").forEach((row) =>
    row.classList.toggle("dirty-file", state.dirtyDocs.has(row.dataset.path)));
}

async function saveDocument() {
  if (!state.doc) return;
  try {
    const result = await api("/doc/save", { doc_id: state.doc.doc_id });
    markDirty(false);
    toast(`Saved ${result.path}`);
    /* The copy is a new file in the workspace; show it without reopening. */
    const ws = await api("/workspace");
    state.files = ws.files;
    renderFiles();
    loadAssemblyParts();
    renderHistory();
  } catch (err) {
    toast(`Could not save: ${err.message}`, "error");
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
  /* No redraw of the sequence view: it already shows the selection, and
     reloading it would scroll the pane out from under the pointer.  A map
     on screen -- which happens when the find box is used from one -- has to
     be told, or the hit is selected somewhere nobody can see. */
  if (onMap()) renderMap();
  renderSelectionBar();
  $("#design-range").value = `${selection.start + 1}-${selection.end}`;
  if (designNow) {
    /* Primer3 places primers OUTSIDE the target, so the product always
     * exceeds the selection. Sizing the range from the selection keeps the
     * amplicon tight around what was actually chosen, instead of returning
     * whatever fits the generic 200-1500 default. */
    const span = selection.end - selection.start;
    runDesign({ min_product: span + 40, max_product: span + 600 });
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
  $("#docname").title = d.description ? `${d.name}\n${d.description}` : d.name;
  renderDirty();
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
  if (!state.doc) return;
  const sequenceMode = state.view === "sequence";
  $("#mapwrap").style.display = onMap() ? "" : "none";
  $("#seqview").style.display = sequenceMode ? "" : "none";
  $("#histview").style.display = state.view === "history" ? "" : "none";
  if (state.view === "history") return;       // setView fills it in
  renderLegend();
  if (sequenceMode) {
    if (sequenceView && state.sequence) {
      loadSequenceView();
      if (state.selection) {
        sequenceView.select(state.selection.start, state.selection.end);
      }
    }
    return;
  }
  drawMapInto($("#map"), state.view);
}

/* Drawn into whatever host is given, so an export can render the map even
   while the sequence view is the one on screen. */
function drawMapInto(host, view) {
  const opts = {
    onSelect: (f) => pickFeature(f),
    onRange: selectRange,
    selection: state.selection,
    amplicon: state.hoverSpan || state.amplicon,
    variants: state.variants,
    bands: state.bands,
    armedCut: state.armedCut,
    picked: state.picked,
    onCut: pickCut,
  };
  const feats = shown();
  const cuts = allCuts();
  if (view === "circular" && state.doc.circular) {
    drawCircular(host, state.doc, feats, cuts, opts);
  } else {
    drawLinear(host, state.doc, feats, cuts, opts);
  }
}

/* ---------- hover card and linked highlighting ---------- */

function showCard(f, x, y) {
  let card = $("#hovercard");
  if (!card) {
    card = document.createElement("div");
    card.id = "hovercard";
    card.className = "hovercard";
    document.body.appendChild(card);
  }
  const note = f.qualifiers && (f.qualifiers.note || f.qualifiers.product);
  card.innerHTML = `<b>${esc(f.name)}</b>
    <div class="muted">${esc(f.type)} \u00b7 ${f.strand < 0 ? "reverse" : "forward"}</div>
    <div class="mono">${f.start.toLocaleString()}\u2013${f.end.toLocaleString()}
      \u00b7 ${f.length.toLocaleString()} bp${f.wraps ? " \u00b7 wraps origin" : ""}</div>
    ${note ? `<div class="muted note">${esc(String(note).slice(0, 140))}</div>` : ""}`;
  card.hidden = false;
  const box = card.getBoundingClientRect();
  card.style.left = `${Math.min(x + 14, window.innerWidth - box.width - 8)}px`;
  card.style.top = `${Math.min(y + 16, window.innerHeight - box.height - 8)}px`;
}

function hideCard() {
  const card = $("#hovercard");
  if (card) card.hidden = true;
}

/* Hovering a fragment, a product or a gel band shows where it lies on the
   map.  Not in the sequence view: redrawing there would move the page. */
/* A 1-based inclusive stretch of the molecule -- a digest fragment, a PCR
   product, the piece between two cut sites -- made into the selection every
   other panel already reads: copy, primer design, "cut out a fragment". */
function selectSpan(start, end, label = "") {
  if (!state.doc) return;
  const length = state.doc.length;
  const wraps = end < start;
  selectRange(start - 1, wraps ? length : end, true);
  if (wraps) {
    /* A selection cannot cross the origin, but the arc can, so the piece is
       at least drawn whole even where it cannot all be highlighted. */
    state.amplicon = { start, end };
    if (onMap()) renderMap();
  }
  const size = wraps ? length - start + 1 + end : end - start + 1;
  toast(`${label ? `${label}: ` : ""}${size.toLocaleString()} bp selected`
    + (wraps ? ", up to the origin" : ""));
}

/* Two cut sites bracket a piece of a plasmid, which is how one is named at
   the bench -- "the AgeI-NheI fragment".  The first click says where the
   piece starts and the second where it ends, so the pair can be adjacent
   sites or have others between them.  Clicking the armed one again, or Esc,
   puts it down. */
function pickCut(cut) {
  const first = state.armedCut;
  if (first && first.cut === cut.cut) {
    setPicked(null, []);
    return;
  }
  if (!first) {
    setPicked(cut, [cut.cut]);
    toast(`${cut.enzyme} ${cut.cut.toLocaleString()} — now click the site `
      + `at the other end`);
    return;
  }
  /* Both ends stay lit while the piece between them is selected: that pair
     is what the selection means, and an isoschizomer four bases off one of
     them would otherwise read as one of its edges. */
  setPicked(null, [first.cut, cut.cut]);
  /* A cut is numbered by the base after it, so the piece between two of them
     runs from the first one's base up to the one before the second's. */
  const length = state.doc.length;
  selectSpan(first.cut, ((cut.cut - 2 + length) % length) + 1,
             `${first.enzyme}–${cut.enzyme}`);
}

/* ``armed`` is the cut a piece is being measured from, if any; ``picked``
   is every cut that stays at full strength while the rest step back. */
function setPicked(armed, picked) {
  state.armedCut = armed;
  state.picked = picked;
  if (sequenceView) sequenceView.setPicked(armed ? armed.cut : null, picked);
  if (onMap()) renderMap();
}

function linkSpan(node, start, end) {
  const show = (span) => {
    state.hoverSpan = span;
    if (state.doc && onMap()) renderMap();
  };
  node.addEventListener("mouseenter", () => show({ start, end }));
  node.addEventListener("mouseleave", () => show(null));
  // Hovering showed you which piece it was; clicking is how you take it.
  node.addEventListener("click", () => selectSpan(start, end));
}

function linkRows(selector) {
  document.querySelectorAll(selector).forEach((row) =>
    linkSpan(row, Number(row.dataset.start), Number(row.dataset.end)));
}

/* ---------- features ---------- */

function renderFeatures() {
  const all = shown();
  const needle = $("#feature-filter").value.trim().toLowerCase();
  const list = needle
    ? all.filter((f) => `${f.name} ${f.type}`.toLowerCase().includes(needle))
    : all;
  $("#feature-count").textContent = needle
    ? `${list.length} of ${all.length}` : `${all.length}`;
  if (!all.length) {
    $("#features").innerHTML = `<div class="empty">${state.source === "predicted"
      ? "Nothing in your library matches this sequence."
      : "This file carries no features. Try <b>Predicted</b> to match it against your library."
    }</div>`;
    return;
  }
  if (!list.length) {
    $("#features").innerHTML =
      `<div class="empty">No feature matches \u201c${esc(needle)}\u201d.</div>`;
    return;
  }
  const rows = list.map((f) => {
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
    return `<tr class="row" tabindex="0" data-i="${all.indexOf(f)}"
        title="${esc(f.type)} \u00b7 ${f.length.toLocaleString()} bp \u00b7 click to select">
      <td><span class="swatch" style="background:${safeColor(f.color)}"></span>
          ${esc(f.name)} ${marks.join(" ")}
          <div class="muted" style="font-size:11px">${esc(f.type)}</div></td>
      <td class="mono nowrap">${f.strand < 0 ? "←" : "→"} ${where}</td>
      <td class="mono muted nowrap">${f.length.toLocaleString()}</td></tr>`;
  });
  $("#features").innerHTML = `<table>
    <thead><tr><th>Feature</th><th>Position</th><th>bp</th></tr></thead>
    <tbody>${rows.join("")}</tbody></table>`;
  document.querySelectorAll("#features tr.row").forEach((tr) => {
    const pick = () => pickFeature(all[Number(tr.dataset.i)], tr);
    tr.onclick = pick;
    tr.onkeydown = (e) => {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(); }
    };
  });
}

/* Colours come out of the file, which may not be ours. */
const safeColor = (c) =>
  /^#([0-9a-f]{3}|[0-9a-f]{6}|[0-9a-f]{8})$/i.test(c || "") ? c : "#c8c8c2";

/* Choosing a feature -- on a map or in the table -- selects what it covers,
   so every view agrees on what "this one" means: the map bands it, the
   sequence scrolls to it, and the primer panel is ready to amplify it. */
function pickFeature(f, row = null) {
  if (!f) return;
  selectRange(f.start - 1, f.end < f.start ? state.doc.length : f.end, true);
  highlightFeature(f.name);
  const rows = [...document.querySelectorAll("#features tr.row")];
  const target = row || rows.find((tr) => shown()[Number(tr.dataset.i)] === f);
  rows.forEach((tr) => tr.classList.toggle("active", tr === target));
  if (target && !row) target.scrollIntoView({ block: "nearest" });
  if (f.wraps) toast(`${f.name} crosses the origin; selected up to the last base`);
}

/* A selection made on a map, in the same shape the sequence view uses, so
   switching tabs can simply jump to it.  A drag that runs past the origin is
   cut at the origin: the sequence view has no way to show a span that wraps. */
function selectRange(start, end, done = true) {
  if (!state.doc) return;
  const length = state.doc.length;
  const span = Math.max(1, Math.min(Math.round(end - start), length));
  const from = ((Math.round(start) % length) + length) % length;
  const to = Math.min(length, from + span);
  state.selection = { start: from, end: to };
  state.amplicon = { start: from + 1, end: to };
  $("#design-range").value = `${from + 1}-${to}`;
  renderSelectionBar();
  if (!done) return;
  /* Picking a feature from the table while History is open should go to
     where it can be seen, not paint a map nobody is looking at. */
  if (state.view === "history") setView(homeView(), false, false);
  if (state.view === "sequence") {
    if (sequenceView) sequenceView.select(from, to);
  } else {
    renderMap();
  }
}

function renderSelectionBar() {
  const sel = state.selection;
  if (!sel) {
    $("#map-sel").textContent =
      "Drag across the map to select a stretch, or click a feature.";
    return;
  }
  $("#map-sel").innerHTML =
    `<span><b>${(sel.start + 1).toLocaleString()}\u2013${sel.end.toLocaleString()}</b>
      \u00b7 ${(sel.end - sel.start).toLocaleString()} bp selected</span>
     <button class="ghost sm" id="map-goto">Show in sequence</button>
     <button class="ghost sm" id="map-copy">Copy</button>
     <button class="ghost sm" id="map-clear" title="Clear the selection (Esc)">Clear</button>`;
  $("#map-goto").onclick = () => setView("sequence");
  $("#map-copy").onclick = () => copySelection();
  $("#map-clear").onclick = clearSelection;
}

function clearSelection() {
  if (state.picked.length) setPicked(null, []);
  if (!state.selection) return;
  state.selection = null;
  state.amplicon = null;
  document.querySelectorAll("#features tr.row.active").forEach(
    (tr) => tr.classList.remove("active"));
  renderSelectionBar();
  if (state.view === "sequence") {
    if (sequenceView) sequenceView.clearSelection();
  } else {
    renderMap();
  }
}

const onMap = () => state.view === "circular" || state.view === "linear";

/* The view to work in: the one last chosen, except that a linear molecule
   has no circular map.  History is somewhere you visit, not where a newly
   opened file should land, so it is never the remembered one. */
function homeView() {
  const wanted = prefs.get("view", "circular");
  return state.doc && !state.doc.circular && wanted === "circular" ? "linear" : wanted;
}

function setView(view, render = true, remember = true) {
  state.view = view;
  if (remember && view !== "history") prefs.set("view", view);
  document.querySelectorAll(".tab[data-view]").forEach((t) => {
    t.classList.toggle("active", t.dataset.view === view);
    t.setAttribute("aria-selected", String(t.dataset.view === view));
  });
  // Nothing on the history tab is a sequence, so there is nothing to find.
  $("#findbar").hidden = view === "history";
  if (render) renderMap();
  if (render && view === "history") renderHistory();
}

/* ---------- history ---------- */

/* What kind of step an entry is, read from its wording: entries loaded from
   a file carry nothing else to go on. */
const STEP_KINDS = [
  [/^cut with/, "digest", "\u2702\ufe0e"],
  [/^simulated a PCR/, "pcr", "\u21c4"],
  [/^(planned|assembled|saved an assembly)/, "assembly", "\u25ce"],
  [/primer/, "primer", "\u2192"],
  [/^annotated/, "annotate", "\u270e\ufe0e"],
  [/^saved/, "save", "\u2193"],
  [/^opened/, "open", "\u25cb"],
];
const stepKind = (action) =>
  STEP_KINDS.find(([test]) => test.test(action)) || [null, "other", "\u2022"];

/* The whole molecule as a thin bar, with a mark wherever the step acted. */
function stepMap(marks, length) {
  const bars = [];
  for (const m of marks) {
    const spans = m.end >= m.start
      ? [[m.start, m.end]] : [[m.start, length], [1, m.end]];   // crosses the origin
    for (const [a, b] of spans) {
      const x = ((a - 1) / length) * 100;
      const w = Math.max(0.9, ((b - a + 1) / length) * 100);
      bars.push(`<rect x="${Math.min(x, 100 - w).toFixed(2)}" y="0"
        width="${w.toFixed(2)}" height="6"/>`);
    }
  }
  return `<svg class="step-map" viewBox="0 0 100 6" preserveAspectRatio="none"
    aria-hidden="true"><rect class="track" x="0" y="2.5" width="100" height="1"/>${
    bars.join("")}</svg>`;
}

/* The primers a PCR step used ride at the end of its detail; GenBank may
   have wrapped them, so any whitespace inside them is not theirs. */
const STEP_PRIMERS = /;?\s*primers F ([ACGTN\s]+) R ([ACGTN\s]+)$/i;

/* The marks of a step that fit the molecule on screen.  A step read from a
   file can name coordinates of something else entirely -- a plan made
   against a longer parent, or a product never saved -- and those would band
   past the end of the design that is actually open. */
const stepMarks = (entry) => {
  const length = state.doc ? state.doc.length : 0;
  return (entry.marks || []).filter((m) => m.start >= 1 && m.start <= length
    && m.end >= 1 && m.end <= length);
};

let historyShown = null;        // what the view last drew, for Copy as text

async function renderHistory() {
  /* Reading the lineage opens every ancestor file, so it waits until the
     view is actually on screen. */
  if (!state.doc || state.view !== "history") return;
  const docId = state.doc.doc_id;
  const at = (path) => api(`/doc/${encodeURIComponent(docId)}/${path}`);
  let data, tree;
  try {
    [data, tree] = await Promise.all([at("history"), at("lineage")]);
  } catch (err) {
    $("#lineage").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }
  if (!state.doc || state.doc.doc_id !== docId) return;      // moved on
  historyShown = { data, tree };
  renderLineage(tree, data.carries_snapgene_history);

  const length = state.doc.length;
  const steps = [...data.history].reverse();
  const today = new Date().toDateString();
  let day = null;
  const rows = steps.map((e, i) => {
    const when = new Date(e.at);
    const valid = !Number.isNaN(when.getTime());
    let head = "";
    if (valid && when.toDateString() !== day) {
      day = when.toDateString();
      head = `<div class="step-day">${day === today ? "Today" : esc(
        when.toLocaleDateString(undefined,
          { day: "numeric", month: "short", year: "numeric" }))}</div>`;
    }
    const [, kind, icon] = stepKind(e.action);
    const marks = stepMarks(e);
    const oligos = e.oligos || [];
    const detail = (e.detail || "").replace(STEP_PRIMERS, "");
    /* Only the step that *made* this molecule knows where its stretches
       came from.  A PCR with two products also records two labelled spans,
       but those are what came off it, not what went into it.  Marks that do
       not fit the open design belong to something else and are dropped by
       the filter above; a single span or a row of cuts is just shown. */
    const origins = e.action.startsWith("assembled from")
      && marks.some((m) => m.label && m.end > m.start);
    const actions = [
      origins ? `<button class="ghost sm" data-do="origins" data-i="${i}"
            >Show origins on the map</button>`
        : marks.length ? `<button class="ghost sm" data-do="replay"
            data-i="${i}">Show on the map</button>` : "",
      oligos.length ? `<button class="ghost sm" data-do="primers" data-i="${i}"
        title="Load the first pair into PCR &amp; primers">Use primers</button>` : "",
    ].join("");
    return `${head}<div class="step k-${kind}">
      <span class="step-icon" aria-hidden="true">${icon}</span>
      <span class="step-body">
        <span class="step-title"><b>${esc(e.action)}</b>
          <span class="muted">${valid ? esc(when.toLocaleTimeString(undefined,
            { hour: "2-digit", minute: "2-digit" })) : ""}</span></span>
        ${detail ? `<span class="step-detail muted">${esc(detail)}</span>` : ""}
        ${oligos.length ? `<span class="step-oligos">${oligos.map((o) =>
          `<span class="step-oligo" title="${esc(o.name)}, ${
            o.sequence.length} nt"><b>${esc(o.name)}</b>
            <span class="mono">${esc(o.sequence)}</span></span>`).join("")}
          </span>` : ""}
        ${marks.length ? stepMap(marks, length) : ""}
        <span class="step-actions">${actions}</span>
      </span></div>`;
  }).join("");
  const host = $("#history");
  host.innerHTML = rows ? `<div class="steps">${rows}</div>`
    : `<div class="empty">Nothing has been done to this design yet. Digests,
       assemblies and primers are recorded here.</div>`;
  host.querySelectorAll("[data-do]").forEach((button) => {
    const entry = steps[Number(button.dataset.i)];
    button.onclick = {
      /* The step's own marks, not the lineage's: a plan colours what it
         would make, long before anything is saved.  Filtered, so a mark
         left over from a longer molecule cannot band past the end. */
      origins: () => {
        const own = stepMarks(entry);
        showOrigins(own.length ? own : tree.origins);
      },
      replay: () => replayStep(entry),
      primers: () => {
        const [forward, reverse] = entry.oligos || [];
        if (forward) $("#pcr-f").value = forward.sequence;
        if (reverse) $("#pcr-r").value = reverse.sequence;
        openPanel("panel-pcr");
        toast(reverse ? "Primers loaded into PCR & primers"
          : `${forward.name} loaded into PCR & primers`);
      },
    }[button.dataset.do];
  });
}

/* ---------- lineage ---------- */

/* Ancestors to the left, each generation flowing into what it made.  The
   files stay where they are in the workspace: a card links to its file
   rather than carrying a copy of it. */
function renderLineage(tree, snapgeneHistory) {
  const nodes = [];
  const draw = (node, current) => {
    const i = nodes.push(node) - 1;
    const when = node.at ? new Date(node.at) : null;
    const card = node.missing
      ? `<div class="lin-card missing" title="${esc(node.path)}">
           <div class="lin-thumb">?</div>
           <div class="lin-name">${esc(node.name)}</div>
           <div>not in the workspace any more</div></div>`
      : `<div class="lin-card${current ? " current" : ""}" title="${esc(node.path)}">
           <div class="lin-thumb" data-i="${i}"></div>
           <div class="lin-name">${esc(node.name)}</div>
           <div class="muted">${node.length.toLocaleString()} bp · ${
             node.circular ? "circular" : "linear"}</div>
           ${current ? `<div class="muted">this design</div>`
             : `<button class="ghost sm" data-open="${esc(node.path)}">Open</button>`}
         </div>`;
    if (!node.parents.length) return `<div class="lin-node">${card}</div>`;
    return `<div class="lin-node">
      <div class="lin-parents">${node.parents.map((p) => draw(p, false)).join("")}</div>
      <div class="lin-op">${esc(node.how || "assembled")}
        ${when && !Number.isNaN(when.getTime()) ? `<span class="when">${esc(
          when.toLocaleDateString(undefined,
            { day: "numeric", month: "short", year: "numeric" }))}</span>` : ""}
        ${current && node.origins.length
          ? `<button class="ghost sm" id="lin-origins" style="margin-top:4px">
               Show origins on the map</button>` : ""}
      </div>${card}</div>`;
  };
  const host = $("#lineage");
  host.innerHTML = draw(tree, true) + (tree.parents.length ? ""
    : `<div class="hint" style="margin-top:8px">No recorded parents. A product
        saved from Assembly or from the cloning planner remembers the files it
        was made from.${snapgeneHistory ? ` This file also carries SnapGene's
        own history tree, which slothgene does not read.` : ""}</div>`);

  /* The tree grows leftwards into the past, so the design you are actually
     looking at is the one that scrolls off.  Start at it. */
  host.scrollLeft = host.scrollWidth;

  host.querySelectorAll(".lin-thumb[data-i]").forEach((thumb) => {
    const node = nodes[Number(thumb.dataset.i)];
    const about = { name: node.name, length: node.length, circular: node.circular, gc: 0 };
    if (node.circular) {
      /* Drawn full size and cropped to the ring: the labels are hidden
         here, and their margin would shrink the plasmid to a dot. */
      drawCircular(thumb, about, node.features).setAttribute("viewBox", "94 94 432 432");
    } else {
      drawLinear(thumb, about, node.features);
    }
  });
  host.querySelectorAll("[data-open]").forEach((button) => {
    button.onclick = () => openDoc(button.dataset.open);
  });
  if ($("#lin-origins")) $("#lin-origins").onclick = () => showOrigins(tree.origins);
}

/* History colours: each piece of the product in its own colour on the map. */
const ORIGIN_COLORS = ["#2563c9", "#d97706", "#7a4fa3", "#0f9d8a", "#c0392b", "#6b7a1f"];

function showOrigins(origins) {
  /* Bands are drawn against the molecule on screen, so anything recorded
     in another one's coordinates would paint off the end of it. */
  const length = state.doc ? state.doc.length : 0;
  state.bands = origins
    .filter((m) => m.start >= 1 && m.start <= length
      && m.end >= 1 && m.end <= length)
    .map((m, i) => ({ ...m, color: ORIGIN_COLORS[i % ORIGIN_COLORS.length] }));
  setView(homeView() === "sequence" ? (state.doc.circular ? "circular" : "linear")
    : homeView(), true, false);
}

function renderLegend() {
  const legend = $("#map-legend");
  legend.hidden = !onMap() || !state.bands.length;
  if (legend.hidden) return;
  legend.innerHTML = `<span class="muted">Made from</span>` + state.bands.map((b) =>
    `<span class="key"><i style="background:${b.color}"></i>${
      esc(b.label.replace(/_/g, " "))} <span class="muted">${
      b.start.toLocaleString()}–${b.end.toLocaleString()}</span></span>`).join("")
    + `<button class="ghost sm" id="legend-hide">Hide</button>`;
  $("#legend-hide").onclick = () => { state.bands = []; renderMap(); };
}

function historyText() {
  if (!historyShown) return "";
  const { data, tree } = historyShown;
  const lines = [`History of ${tree.name} (${tree.length.toLocaleString()} bp, ${
    tree.circular ? "circular" : "linear"})`];
  /* The operation belongs to the thing it made, not to each of its
     parents; printed per parent it reads as though every one of them was
     assembled the same way. */
  const walk = (node, depth) => {
    if (!node.parents.length) return;
    if (node.how) {
      lines.push(`${"  ".repeat(depth)}${node.how}${
        node.at ? ` (${node.at.replace("T", " ")})` : ""}`);
    }
    for (const parent of node.parents) {
      lines.push(`${"  ".repeat(depth)}  from ${parent.name}${
        parent.missing ? " (file not in the workspace)" : ""}`);
      walk(parent, depth + 2);
    }
  };
  walk(tree, 1);
  lines.push("");
  for (const e of data.history) {
    lines.push(`${e.at.replace("T", " ")}  ${e.action}${e.detail ? ` — ${e.detail}` : ""}`);
    /* The oligos are the half of a step you cannot reconstruct from its
       wording, and they are what gets pasted into an order form. */
    for (const o of e.oligos || []) {
      lines.push(`    ${o.name}: 5'-${o.sequence}-3'`);
    }
  }
  return lines.join("\n");
}

/* Put a past step back on the map from what it recorded, without running it
   again: replaying must not add a new entry to the history it reads from. */
function replayStep(entry) {
  const marks = stepMarks(entry);
  if (!marks.length) return;
  setView(homeView(), true, false);      // out of History, to where it shows
  if (marks.every((m) => m.start === m.end)) {
    state.cuts = marks.map((m) => ({ enzyme: m.label || "cut", cut: m.start }));
    if (sequenceView) sequenceView.setCuts(allCuts());
    renderMap();
    toast(`Showing ${marks.length} cut${marks.length === 1 ? "" : "s"} from “${
      entry.action}”`);
    return;
  }
  const m = marks[0];
  selectRange(m.start - 1, m.end < m.start ? state.doc.length : m.end, true);
  if (m.end < m.start) {
    /* The selection cannot wrap, so it stopped at the origin; the amplicon
       arc can, and a product crossing the origin is the one case where the
       two numbers alone are hard to read. */
    state.amplicon = { start: m.start, end: m.end };
    if (onMap()) renderMap();
  }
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
  const designs = state.files.filter(
    (f) => f.openable && f.path !== (state.doc && state.doc.path));
  $("#asm-paths").innerHTML = designs.length
    ? designs.slice(0, 40).map((f) =>
      `<label title="${esc(f.path)}"><input type="checkbox" value="${esc(f.path)}">
        ${esc(f.stem)}</label>`).join("")
    : `<div class="muted" style="font-size:11.5px;padding:3px 0">
        No other design in this workspace.</div>`;
}

const METHOD_HINT = {
  ligation: "Cut this design, then list every way the fragments can re-join.",
  gibson: "Join this design with others through the overlaps at their ends. "
    + "Name enzymes to open a circular vector first.",
  golden_gate: "One-pot Type IIS assembly of this design with the parts ticked below.",
};

function setMethod(method) {
  state.method = method;
  document.querySelectorAll("#asm-methods .opt").forEach((o) =>
    o.classList.toggle("on", o.dataset.method === method));
  $("#asm-hint").textContent = METHOD_HINT[method] || "";
  /* Gibson needs enzymes too, to open a circular vector first. */
  $("#asm-enzyme").style.display = "";
  $("#asm-enzymes-label").textContent =
    method === "gibson" ? "Enzymes to linearise (optional)"
      : method === "golden_gate" ? "Type IIS enzyme" : "Enzymes";
  $("#asm-cip-row").style.display = method === "ligation" ? "" : "none";
  $("#asm-parts").style.display = method === "ligation" ? "none" : "";
  if (method === "golden_gate") $("#asm-enzymes").value = "BsaI";
  if (method === "ligation") $("#asm-enzymes").value = "AgeI, NheI";
}

async function runAssemble() {
  if (!needDoc()) return;
  const paths = [...document.querySelectorAll("#asm-paths input:checked")]
    .map((o) => o.value);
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
  renderAssembly(data);
}

/* One renderer for every plan, wherever it was planned from. */
function renderAssembly(data) {
  const frags = (data.fragments || []).map((f) =>
    `<tr><td class="mono">${esc(f.name)}</td>
      <td class="mono muted">${f.left ? esc(f.left) + " \u2192 " + esc(f.right) : ""}</td>
    </tr>`).join("");

  const products = (data.products || []).map((p, index) => {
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
      ${junctions}
      <div class="field-row save-product" data-i="${index}" style="margin-top:6px">
        <button class="ghost sm">Save as a design\u2026</button></div></div>`;
  }).join("");

  /* Gibson joins through shared ends rather than sticky ones, so the
     overlaps are what tells you whether the design will work. */
  const overlaps = (data.overlaps || []).map((o) =>
    `<div class="jn">${esc(o.upstream)} \u2502 ${esc(o.downstream)}
      \u00b7 ${o.length} bp shared \u00b7 Tm ${o.tm}\u00b0C</div>`).join("");

  /* Opening a vector by PCR only works if you order the primers it needs. */
  const primers = (data.primers || []).map((p) =>
    `<div class="jn"><b>${esc(p.name)}</b> \u00b7
      <span class="mono">5\u2032-${esc(p.sequence)}-3\u2032</span>
      \u00b7 Tm ${p.tm}\u00b0C</div>`).join("");

  const risks = (data.risks || []).map((r) =>
    `<div class="risk">\u26a0 ${esc(r.detail)}</div>`).join("");
  const warns = (data.warnings || []).length
    ? `<div class="flash">${data.warnings.map(esc).join("<br>")}</div>` : "";

  $("#asm-out").innerHTML =
    (frags ? `<table><tbody>${frags}</tbody></table>
      <div class="muted" style="font-size:11px;margin:7px 0 3px">PRODUCTS</div>` : "")
    + (primers ? `<div class="muted" style="font-size:11px;margin:7px 0 3px">
        PRIMERS TO ORDER</div>${primers}` : "")
    + (overlaps ? `<div class="muted" style="font-size:11px;margin:7px 0 3px">
        OVERLAPS</div>${overlaps}` : "")
    + (products || `<div class="empty">No product.</div>`) + risks + warns;
  document.querySelectorAll("#asm-out .save-product").forEach((row) => {
    row.querySelector("button").onclick = () => askProductName(row);
  });
  renderHistory();
}

/* The button becomes a name box in place: a product is saved once, so it
   does not earn a dialog. */
function askProductName(row) {
  row.innerHTML = `<input type="text" aria-label="Name for the new design"
      value="${esc(state.doc.name)}_assembly" spellcheck="false">
    <button class="sm">Save</button>`;
  const input = row.querySelector("input");
  const button = row.querySelector("button");
  const save = () => busy(button, async () => {
    try {
      const result = await api("/assemble/save", {
        doc_id: state.doc.doc_id, index: Number(row.dataset.i), name: input.value });
      row.innerHTML = `<span class="muted" style="font-size:11.5px">Saved as
        <b>${esc(result.path)}</b>, now in the file list.</span>`;
      toast(`Saved ${result.path}`);
      state.files = (await api("/workspace")).files;
      renderFiles();
      loadAssemblyParts();
      renderHistory();
    } catch (err) {
      toast(`Could not save: ${err.message}`, "error");
      input.focus();
    }
  });
  button.onclick = save;
  input.onkeydown = (e) => { if (e.key === "Enter") save(); };
  input.focus();
  input.select();
}

/* ---------- sequencing ---------- */

async function loadSequencing() {
  let data;
  try { data = await api("/sequencing"); } catch { return; }
  state.readGroups = data.groups;
  if (sequenceView) populateReadPicker();
  const groups = data.groups;
  $("#panel-sequencing .hint").hidden = !groups.length;
  if (!groups.length) {
    $("#seq-folders").innerHTML = `<div class="empty">No sequencing results in this
      workspace. Drop <code>.ab1</code>, FASTQ or assembly FASTA files into a
      folder here and reload.</div>`;
    return;
  }
  $("#seq-folders").innerHTML = groups.map((g, i) => {
    const label = folderLabel(g.folder);
    return `<button class="folder" data-i="${i}" title="${esc(g.folder)}">
      <span>${esc(label)}</span>
      <span class="muted">${g.count} file${g.count === 1 ? "" : "s"}</span></button>`;
  }).join("");
  document.querySelectorAll("#seq-folders .folder").forEach((row) => {
    row.onclick = () => runAlign(groups[Number(row.dataset.i)]);
  });
}

async function runAlign(group) {
  openPanel("panel-sequencing");
  document.querySelectorAll("#seq-folders .folder").forEach((row) =>
    row.classList.toggle("active",
      state.readGroups[Number(row.dataset.i)] === group));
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
    /* A mutation found in reads is as worth pinning as one found in an
       assembly; basecalling artefacts are not. */
    for (const v of r.variants || []) {
      if (!v.artifact) {
        state.variants.push({ start: v.start, end: v.end,
                              frameshift: v.frameshift });
      }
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
      const called = (r.variants || []).map((v) =>
        `<div class="diff${v.artifact ? " art" : ""}">${esc(v.text)}${
          v.effects.length ? " \u00b7 " + esc(v.effects.join("; ")) : ""}</div>`).join("");
      return `<div class="clone">
        <div class="nm">${esc(r.name)} <span class="verdict v-reads">reads</span></div>
        <div class="hl">${r.placed}/${r.reads} placed \u00b7 mean depth ${
          r.mean_depth}\u00d7 \u00b7 ${r.uncovered_bp.toLocaleString()} bp uncovered</div>
        ${called || (r.placed
          ? `<div class="diff">no difference from the reference</div>` : "")}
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
  reveal("#align-out");
}

/* ---------- PCR and primer design ---------- */

async function runPcr() {
  if (!needDoc()) return;
  const f = $("#pcr-f").value.trim(), r = $("#pcr-r").value.trim();
  if (!f || !r) {
    $("#pcr-out").innerHTML =
      `<div class="flash">Amplifying needs both a forward and a reverse primer.</div>`;
    (f ? $("#pcr-r") : $("#pcr-f")).focus();
    return;
  }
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
    ? result.products.map((p) => `<tr class="span-row"
          data-start="${p.start}" data-end="${p.end}">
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
  linkRows("#pcr-out .span-row");
  renderHistory();
  reveal("#pcr-out");
}

async function runDesign(sizing) {
  if (!needDoc()) return;
  openPanel("panel-pcr");
  const match = /^(\d+)\s*[-:\u2013]\s*(\d+)$/.exec($("#design-range").value.trim());
  if (!match) {
    $("#pcr-out").innerHTML =
      `<div class="flash danger">Give a range like 316-1266.</div>`;
    $("#design-range").focus();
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
  $("#pcr-out").innerHTML = `<div class="hint">${result.pairs.length} pair${
    result.pairs.length === 1 ? "" : "s"}, best first. <b>Use</b> runs the PCR;
    click a primer to copy it.</div>` + result.pairs.map((p, i) => `
    <div class="pair">
      <div class="pair-head"><b>${p.product_size.toLocaleString()} bp</b>
        <span class="muted">\u0394Tm ${p.tm_difference}\u00b0</span>
        <span class="spacer"></span>
        <button class="ghost sm use-pair" data-i="${i}">Use</button></div>
      <div class="mono copy-primer" data-seq="${esc(p.forward.sequence)}"
           title="Click to copy" style="cursor:pointer;margin-top:3px">
        &rarr; ${esc(p.forward.sequence)}
        <span class="muted">${p.forward.tm}\u00b0 GC${
          Math.round(p.forward.gc * 100)}%</span></div>
      <div class="mono copy-primer" data-seq="${esc(p.reverse.sequence)}"
           title="Click to copy" style="cursor:pointer">
        &larr; ${esc(p.reverse.sequence)}
        <span class="muted">${p.reverse.tm}\u00b0 GC${
          Math.round(p.reverse.gc * 100)}%</span></div>
    </div>`).join("");
  document.querySelectorAll("#pcr-out .copy-primer").forEach((line) => {
    line.onclick = () => copyText(line.dataset.seq, "primer");
  });
  reveal("#pcr-out");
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
  if (!needDoc()) return;
  openPanel("panel-annotation");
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
  renderHistory();
}

async function runHarvest() {
  if (!needDoc()) return;
  let result;
  try {
    result = await api("/db/harvest", { doc_id: state.doc.doc_id });
  } catch (err) {
    $("#annotate-out").innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
    return;
  }
  const merged = result.merged.length
    ? `<br>merged ${result.merged.length} duplicate name(s)` : "";
  $("#annotate-out").innerHTML =
    `<div class="flash">${esc(result.message)}${merged}</div>`;
  refreshDbStats();
}

/* ---------- digest ---------- */

const enzymeNames = () => $("#enzymes").value.split(/[\s,;]+/).filter(Boolean);

/* The planning question is nearly always "what cuts this once?", and typing
   names from memory is a poor way to ask it. */
/* Every enzyme cutting the open design once or twice.  Scanned once per
   design and shared by the Cutters panel and the "Unique cutters" toggle:
   it is a sweep of the whole commercial table, not something to repeat. */
async function fetchCutters() {
  if (state.cutters || !state.doc) return state.cutters;
  const docId = state.doc.doc_id;
  const data = await api(
    `/doc/${encodeURIComponent(docId)}/cutters?max_sites=2`);
  if (!state.doc || state.doc.doc_id !== docId) return null;   // moved on
  state.cutters = data.by_count;
  return state.cutters;
}

/* The single cutters, drawn on both maps and in the sequence view, so a
   piece can be picked straight off the map without running a digest first. */
async function toggleCutters() {
  if (!needDoc()) return;
  const button = $("#show-cutters");
  state.showCutters = !state.showCutters;
  prefs.set("cutters", state.showCutters);
  syncCutterButton();
  if (state.showCutters && !state.cutters) {
    button.disabled = true;
    button.textContent = "Scanning\u2026";
    try {
      await fetchCutters();
    } catch (err) {
      state.showCutters = false;
      toast(err.message, "error");
    }
    button.disabled = false;
    syncCutterButton();
  }
  if (sequenceView) sequenceView.setCuts(allCuts());
  renderMap();
  if (state.showCutters) {
    const found = uniqueCutterSites().length;
    toast(found
      ? `${found} enzyme${found === 1 ? "" : "s"} cut${found === 1 ? "s" : ""} `
        + `this once`
      : "nothing cuts this exactly once");
  }
}

function syncCutterButton() {
  const button = $("#show-cutters");
  if (!button) return;
  button.classList.toggle("active", state.showCutters);
  button.setAttribute("aria-pressed", String(state.showCutters));
  button.textContent = "Unique cutters";
}

async function loadCutters() {
  if (!state.doc || !$("#cutters").open) return;
  const host = $("#cutters-out");
  if (!state.cutters) {
    host.innerHTML = `<div class="hint">Scanning for sites\u2026</div>`;
    try {
      if (!await fetchCutters()) return;
    } catch (err) {
      host.innerHTML = `<div class="flash danger">${esc(err.message)}</div>`;
      return;
    }
  }
  const chosen = new Set(enzymeNames().map((n) => n.toLowerCase()));
  const group = (count, label) => {
    const list = state.cutters[String(count)] || [];
    if (!list.length) return "";
    return `<div class="field-label" style="margin-top:6px">${label} (${list.length})</div>
      <div class="chips">${list.map((e) => `<button
        class="chip${chosen.has(e.enzyme.toLowerCase()) ? " on" : ""}${
          e.blocked ? " blocked" : ""}" data-enzyme="${esc(e.enzyme)}"
        title="${esc(e.site)} \u00b7 ${esc(e.overhang)} \u00b7 at ${
          e.positions.map((x) => x.toLocaleString()).join(", ")}${
          e.blocked ? " \u00b7 blocked by methylation" : ""}">${
        esc(e.enzyme)}</button>`).join("")}</div>`;
  };
  host.innerHTML = (group(1, "Cut once") + group(2, "Cut twice"))
    || `<div class="hint">No enzyme cuts this design only once or twice.</div>`;
  host.querySelectorAll(".chip").forEach((chip) => {
    chip.onclick = () => {
      const name = chip.dataset.enzyme;
      const now = enzymeNames();
      const at = now.findIndex((n) => n.toLowerCase() === name.toLowerCase());
      if (at >= 0) now.splice(at, 1); else now.push(name);
      $("#enzymes").value = now.join(", ");
      chip.classList.toggle("on", at < 0);
    };
  });
}

async function runDigest() {
  if (!needDoc()) return;
  const names = enzymeNames();
  if (!names.length) { $("#enzymes").focus(); return; }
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
  setPicked(null, []);
  if (sequenceView) sequenceView.setCuts(allCuts());
  renderMap();

  const blocked = result.blocked.length
    ? `<div class="flash"><b>${result.blocked.length} site${
        result.blocked.length > 1 ? "s" : ""} blocked by methylation.</b><br>` +
      result.blocked.map((b) =>
        `${esc(b.enzyme)} at ${b.position.toLocaleString()} — ${esc(b.reason)}`
      ).join("<br>") + `</div>`
    : "";

  const frags = result.fragments.map((f) => `<tr ${f.circular ? ""
      : `class="span-row" data-start="${f.start}" data-end="${f.end}"`}>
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
  drawGel($("#gelhost"), result.gel, result.fragments);
  linkRows("#digest-out .span-row");
  renderHistory();
}

function drawGel(host, gel, fragments = []) {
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
      const piece = isLadder ? null
        : fragments.find((f) => f.length === b.bp && !f.circular);
      if (piece) linkSpan(r, piece.start, piece.end);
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

/* ---------- enzyme names: suggest, and catch typos early ---------- */

let knownEnzymes = [];
const SEPARATOR = /[\s,;]+/;

/* The native datalist completes a whole value, so each suggestion is what is
   already typed plus one candidate for the name being typed. */
function suggestEnzymes(input) {
  const [, head = "", token = ""] = /^(.*[\s,;])?([^\s,;]*)$/.exec(input.value) || [];
  const want = token.toLowerCase();
  $("#enzyme-list").innerHTML = want
    ? knownEnzymes.filter((n) => n.toLowerCase().startsWith(want)).slice(0, 12)
      .map((n) => `<option value="${esc(head + n)}"></option>`).join("")
    : "";
}

const typoTimers = new WeakMap();
function checkEnzymes(input, settled = false) {
  clearTimeout(typoTimers.get(input));
  const warn = document.getElementById(`${input.id}-warn`);
  const names = input.value.split(SEPARATOR).filter(Boolean);
  /* A name still being typed is not a typo yet. */
  const last = names[names.length - 1] || "";
  if (!settled && last && !SEPARATOR.test(input.value.slice(-1))
      && knownEnzymes.some((n) => n.toLowerCase().startsWith(last.toLowerCase()))) {
    names.pop();
  }
  if (!names.length) { warn.textContent = ""; return; }
  typoTimers.set(input, setTimeout(async () => {
    try {
      const { unknown } = await api(
        `/enzymes/check?names=${encodeURIComponent(names.join(","))}`);
      warn.textContent = unknown.length
        ? `Not an enzyme slothgene knows: ${unknown.join(", ")}` : "";
      input.setAttribute("aria-invalid", String(unknown.length > 0));
    } catch { warn.textContent = ""; }
  }, 300));
}

/* ---------- export ---------- */

function download(href, filename) {
  const link = document.createElement("a");
  link.href = href;
  link.download = filename;
  document.body.appendChild(link);
  link.click();
  link.remove();
}

/* A saved map has no stylesheet to lean on, so it carries the few rules it
   needs -- always the light ones: a figure is for paper and slides. */
const MAP_EXPORT_CSS = `
  text{font-family:-apple-system,"Segoe UI",Helvetica,Arial,sans-serif}
  .backbone{fill:none;stroke:#dededa;stroke-width:1.5}
  .lbl{font-size:10.5px;fill:#1c1c1a}.cutlbl{fill:#9b2c2c;font-weight:600}
  .leader{stroke:#b9b9b2;stroke-width:.75;fill:none}.cut-leader{stroke:#d9a3a3}
  .tick{stroke:#c9c9c2;stroke-width:1}.ticklbl{font-size:9px;fill:#6b6b66}
  .cut{stroke:#9b2c2c;stroke-width:1.3}.variant-pin{stroke:#9b2c2c}
  .map-title{font-size:13px;font-weight:600;fill:#1c1c1a}
  .map-sub{font-size:11px;fill:#6b6b66}`;

function mapSvg() {
  const host = document.createElement("div");
  drawMapInto(host, onMap() ? state.view : "circular");
  const svg = host.querySelector("svg");
  const [, , width, height] = svg.getAttribute("viewBox").split(" ").map(Number);
  svg.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  svg.setAttribute("width", width);
  svg.setAttribute("height", height);
  const style = document.createElementNS("http://www.w3.org/2000/svg", "style");
  style.textContent = MAP_EXPORT_CSS;
  svg.prepend(style);
  return { text: new XMLSerializer().serializeToString(svg), width, height };
}

async function exportMap(kind) {
  const { text, width, height } = mapSvg();
  const name = state.doc.name.replace(/[^A-Za-z0-9._-]+/g, "_");
  const svgUrl = URL.createObjectURL(new Blob([text], { type: "image/svg+xml" }));
  try {
    if (kind === "svg") { download(svgUrl, `${name}.svg`); return; }
    const image = new Image();
    image.src = svgUrl;
    await image.decode();
    const scale = 3;                        // sharp on a slide
    const canvas = document.createElement("canvas");
    canvas.width = width * scale;
    canvas.height = height * scale;
    const ctx = canvas.getContext("2d");
    ctx.fillStyle = "#fff";
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.drawImage(image, 0, 0, canvas.width, canvas.height);
    download(canvas.toDataURL("image/png"), `${name}.png`);
  } catch {
    toast("The browser could not render the map as an image", "error");
  } finally {
    setTimeout(() => URL.revokeObjectURL(svgUrl), 2000);
  }
}

function exportMenu(button) {
  if (!needDoc()) return;
  const file = (format) =>
    download(`/api/doc/${encodeURIComponent(state.doc.doc_id)}/export?format=${format}`, "");
  const box = button.getBoundingClientRect();
  showMenu([
    { header: state.dirtyDocs.has(state.doc.path)
      ? "Includes unsaved edits" : state.doc.name },
    { label: "Sequence as GenBank", action: () => file("genbank") },
    { label: "Sequence as FASTA", action: () => file("fasta") },
    { label: "Map as SVG", action: () => exportMap("svg") },
    { label: "Map as PNG", action: () => exportMap("png") },
  ], box.left, box.bottom + 4);
}

/* ---------- resizable panes ---------- */

const PANES = {
  side: { css: "--side-w", min: 170, max: 480,
          width: (x) => x - 12 },
  tools: { css: "--tools-w", min: 280, max: 720,
           width: (x) => window.innerWidth - x - 12 },
};

function setPane(name, width) {
  const pane = PANES[name];
  const clamped = Math.round(Math.max(pane.min, Math.min(pane.max, width)));
  document.documentElement.style.setProperty(pane.css, `${clamped}px`);
  return clamped;
}

function wireResizer(handle) {
  const name = handle.dataset.pane;
  const saved = prefs.get(`pane:${name}`);
  if (saved) setPane(name, saved);
  handle.addEventListener("pointerdown", (e) => {
    e.preventDefault();
    handle.setPointerCapture(e.pointerId);
    handle.classList.add("dragging");
    const move = (ev) => prefs.set(`pane:${name}`, setPane(name, PANES[name].width(ev.clientX)));
    handle.addEventListener("pointermove", move);
    handle.addEventListener("pointerup", () => {
      handle.removeEventListener("pointermove", move);
      handle.classList.remove("dragging");
    }, { once: true });
  });
  /* The same handle from the keyboard: arrows move the divider. */
  handle.addEventListener("keydown", (e) => {
    if (e.key !== "ArrowLeft" && e.key !== "ArrowRight") return;
    e.preventDefault();
    const box = handle.getBoundingClientRect();
    const x = box.left + box.width / 2 + (e.key === "ArrowLeft" ? -24 : 24);
    prefs.set(`pane:${name}`, setPane(name, PANES[name].width(x)));
  });
}

/* ---------- wiring ---------- */

const onEnter = (selector, run) =>
  $(selector).addEventListener("keydown", (e) => {
    if (e.key === "Enter") { e.preventDefault(); run(); }
  });

const typing = (target) =>
  target instanceof HTMLElement
  && (target.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(target.tagName));

document.addEventListener("DOMContentLoaded", () => {
  const run = (selector, work) => {
    const button = $(selector);
    button.onclick = () => busy(button, work);
    return () => busy(button, work);
  };
  const digest = run("#run-digest", runDigest);
  const pcr = run("#run-pcr", runPcr);
  const assemble = run("#run-assemble", runAssemble);
  const design = run("#run-design", () => runDesign());
  run("#run-annotate", runAnnotate);
  run("#run-harvest", runHarvest);
  run("#save-doc", saveDocument);

  onEnter("#enzymes", digest);
  onEnter("#pcr-f", () => $("#pcr-r").focus());
  onEnter("#pcr-r", pcr);
  onEnter("#design-range", design);
  onEnter("#asm-enzymes", assemble);

  document.querySelectorAll("#asm-methods .opt").forEach((o) => {
    o.onclick = () => setMethod(o.dataset.method);
  });
  $("#asm-hint").textContent = METHOD_HINT[state.method];

  $("#cutters").addEventListener("toggle", loadCutters);
  $("#enzymes").addEventListener("input", () => {
    if ($("#cutters").open && state.cutters) loadCutters();
  });

  $("#show-cutters").onclick = () => toggleCutters();
  syncCutterButton();
  checkVersion();
  document.addEventListener("visibilitychange", () => {
    if (!document.hidden) checkVersion();
  });

  document.querySelectorAll(".tab[data-source]").forEach((tab) => {
    tab.onclick = () => {
      if (!needDoc()) return;
      if (tab.dataset.source === "predicted" && !state.predicted) {
        return busy(tab, runAnnotate);
      }
      state.source = tab.dataset.source;
      setSourceTab(state.source);
      renderMap();
      renderFeatures();
    };
  });
  document.querySelectorAll(".tab[data-view]").forEach((tab) => {
    tab.onclick = () => setView(tab.dataset.view);
  });
  const savedView = prefs.get("view");
  if (!["circular", "linear", "sequence"].includes(savedView)) prefs.set("view", "circular");
  setView(prefs.get("view"), false, false);

  api("/enzymes").then((d) => { knownEnzymes = d.names; }).catch(() => {});
  for (const input of [$("#enzymes"), $("#asm-enzymes")]) {
    input.addEventListener("input", () => { suggestEnzymes(input); checkEnzymes(input); });
    input.addEventListener("blur", () => checkEnzymes(input, true));
  }

  $("#export").onclick = (e) => { e.stopPropagation(); exportMenu(e.currentTarget); };
  document.querySelectorAll(".resizer").forEach(wireResizer);

  /* One card for every feature on either map, instead of a native tooltip
     that takes a second to show up. */
  $("#map").addEventListener("mousemove", (e) => {
    const arc = e.buttons ? null : e.target.closest(".feat-arc");
    const feature = arc && shown()[Number(arc.dataset.i)];
    if (feature) showCard(feature, e.clientX, e.clientY); else hideCard();
  });
  $("#map").addEventListener("mouseleave", hideCard);

  $("#history-copy").onclick = () => copyText(historyText(), "the history");
  $("#file-filter").addEventListener("input", renderFiles);
  $("#feature-filter").addEventListener("input", renderFeatures);

  /* The file list: hidden by choice, and by default where there is no room. */
  const hidden = prefs.get("sidebar-hidden", window.innerWidth < 1180);
  document.body.classList.toggle("no-sidebar", hidden);
  $("#toggle-sidebar").onclick = () => {
    const now = document.body.classList.toggle("no-sidebar");
    prefs.set("sidebar-hidden", now);
  };

  /* Panels remember whether they were open. */
  const panels = prefs.get("panels", {});
  document.querySelectorAll("details.panel").forEach((panel) => {
    if (panel.id in panels) panel.open = panels[panel.id];
    panel.addEventListener("toggle", () => {
      const all = prefs.get("panels", {});
      all[panel.id] = panel.open;
      prefs.set("panels", all);
    });
  });

  $("#open-clone").onclick = openCloneDialog;
  $("#cl-methods").querySelectorAll(".opt").forEach((b) => {
    b.onclick = () => setCloneMethod(b.dataset.method);
  });
  $("#cl-enzyme").addEventListener("input", updateClonePlan);
  for (const when of ["focus", "input"]) {
    $("#cl-enzyme").addEventListener(when, (e) => suggestEnzymes(e.target));
  }
  $("#cl-cip").addEventListener("change", updateClonePlan);
  $("#cl-cancel").onclick = closeCloneDialog;
  $("#cl-run").onclick = runClonePlan;
  $("#cl-save").onclick = saveClonePlan;
  $("#cl-add").onclick = () => {
    const designs = cloneSources();
    clonePieces.push({
      role: "insert",
      path: (designs[0] || {}).path,
      enzymes: clonePieces[clonePieces.length - 1].enzymes,
      data: null, chosen: 0, open: "cut", remove: [1, 600], strand: 1,
    });
    renderClonePieces();
    updateClonePlan();
    loadCloneFragments(clonePieces.length - 1);
  };
  $("#clone-dialog").addEventListener("click", (e) => {
    if (e.target.id === "clone-dialog") closeCloneDialog();
  });
  $("#pd-seq").addEventListener("input", () => { paintPrimerBox(); checkDraft(); });
  $("#pd-seq").addEventListener("scroll", () => paintPrimerBox());
  $("#pd-name").addEventListener("input", checkDraft);
  $("#pd-cancel").onclick = closePrimerDialog;
  $("#pd-rc").onclick = () => {
    $("#pd-seq").value = revcomp($("#pd-seq").value.trim().toUpperCase());
    paintPrimerBox(0);
    checkDraft();
  };
  $("#pd-add").onclick = () => busy($("#pd-add"), async () => {
    try {
      await addPrimerFrom({
        sequence: $("#pd-seq").value.trim(),
        name: $("#pd-name").value.trim() || null,
      });
      closePrimerDialog();
    } catch (err) {
      $("#pd-stats").className = "pd-stats danger";
      $("#pd-stats").textContent = err.message;
    }
  });
  $("#pd-save").onclick = () => busy($("#pd-save"), async () => {
    try {
      const result = await api("/primers/update", {
        doc_id: state.doc.doc_id, name: editingPrimer,
        sequence: $("#pd-seq").value.trim(),
        rename: $("#pd-name").value.trim(),
      });
      markDirty(true);
      await refreshAnnotation();
      toast(`Saved ${result.primer.name}`);
      closePrimerDialog();
    } catch (err) {
      $("#pd-stats").className = "pd-stats danger";
      $("#pd-stats").textContent = err.message;
    }
  });
  $("#primer-dialog").addEventListener("click", (e) => {
    if (e.target.id === "primer-dialog") closePrimerDialog();
  });

  document.addEventListener("keydown", (e) => {
    if (e.key === "Escape") {
      if ($("#ctx")) return closeMenu();
      /* Leaving a field comes before closing the thing it sits in. */
      if (typing(e.target)) return e.target.blur();
      if (!$("#primer-dialog").hidden) return closePrimerDialog();
      if (!$("#clone-dialog").hidden) return closeCloneDialog();
      // Putting down a half-picked pair before clearing what is selected.
      if (state.armedCut) return setPicked(null, []);
      return clearSelection();
    }
    /* A shortcut that fires behind an open dialog acts on the document
       underneath it, which is never what was meant. */
    const dialogOpen = !$("#primer-dialog").hidden || !$("#clone-dialog").hidden;
    /* Save means save the design, not the page.  There is nothing about
       this page worth saving to disk, and a tool with unsaved edits is the
       one place the reflex is strongest. */
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "s" && !dialogOpen) {
      e.preventDefault();
      if (!state.doc) return;
      if (!state.dirtyDocs.has(state.doc.path)) return toast("Nothing to save");
      return saveDocument();
    }
    /* Find means find in the molecule, not in the page: the sequence is
       megabases of text the browser never rendered, so its own find would
       miss almost all of it. */
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "f" && !dialogOpen) {
      e.preventDefault();
      if (state.doc && sequenceView) sequenceView.focusFind();
      return;
    }
    /* Copy means the selected bases.  The sequence view draws its own
       selection, so the browser has nothing of its own to copy there. */
    if ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "c"
        && !typing(e.target) && !dialogOpen && state.selection
        && !String(window.getSelection()).length) {
      e.preventDefault();
      return copySelection();
    }
    if (typing(e.target) || dialogOpen || e.metaKey || e.ctrlKey || e.altKey) return;
    if (e.key === "/") {
      e.preventDefault();
      document.body.classList.remove("no-sidebar");
      $("#file-filter").focus();
      $("#file-filter").select();
    } else if (e.key.toLowerCase() === "g" && state.doc) {
      e.preventDefault();
      if (sequenceView) sequenceView.focusFind();
    }
  });

  /* Edits are held by the server until saved; closing the tab loses them. */
  window.addEventListener("beforeunload", (e) => {
    if (state.dirtyDocs.size) { e.preventDefault(); e.returnValue = ""; }
  });

  loadWorkspace().catch((e) => {
    $("#files").innerHTML = `<div class="flash danger">${esc(e.message)}</div>`;
  });
});
