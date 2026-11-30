/* Residue-level sequence view.
 *
 * Two decisions carry this file.
 *
 * It is built from HTML, not SVG. Browsers lay out monospace text far faster
 * than they lay out thousands of <text> nodes, and selection, caret placement
 * and copy all come for free from the text layout engine.
 *
 * It is virtualized. A 12 kb plasmid shown on both strands is 24,000 glyphs;
 * rendering only the visible rows keeps that to a couple of thousand nodes no
 * matter how large the sequence gets, so scrolling stays smooth on a plasmid
 * or a BAC alike.
 */

import { textColorOn } from "./map.js";

const COMPLEMENT = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const complement = (b) => COMPLEMENT[b] || "N";

const esc = (s) => String(s).replace(/[&<>"]/g,
  (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

/* A read may run past the origin, so it occupies two reference intervals. */
function wrapSpans(start, end, length) {
  if (end <= length) return [[start, end]];
  return [[start, length], [0, end - length]];
}

/* IUPAC codes as character classes, so a search for a recognition site with
   degenerate positions (GGTCTCN, CACNNNNGTG) finds what an enzyme would. */
const IUPAC = {
  A: "A", C: "C", G: "G", T: "T", U: "T", R: "[AG]", Y: "[CT]", S: "[CG]",
  W: "[AT]", K: "[GT]", M: "[AC]", B: "[CGT]", D: "[AGT]", H: "[ACT]",
  V: "[ACG]", N: "[ACGT]",
};
const IUPAC_COMPLEMENT = {
  A: "T", C: "G", G: "C", T: "A", U: "A", R: "Y", Y: "R", S: "S", W: "W",
  K: "M", M: "K", B: "V", V: "B", D: "H", H: "D", N: "N",
};

/* The standard genetic code, in TCAG order. */
const CODONS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
const CODON_DIGIT = { T: 0, C: 1, A: 2, G: 3 };
function translate(cds) {
  let protein = "";
  for (let i = 0; i + 3 <= cds.length; i += 3) {
    const [a, b, c] = [cds[i], cds[i + 1], cds[i + 2]].map((x) => CODON_DIGIT[x]);
    protein += a === undefined || b === undefined || c === undefined
      ? "X" : CODONS[a * 16 + b * 4 + c];
  }
  return protein;
}
console.assert(translate("ATGGCCTGGTAANN") === "MAW*", "codon table is out of order");

const TYPE_COLOR = {
  promoter: "#ffffff", enhancer: "#ffffff", terminator: "#ffffff",
  CDS: "#993366", rep_origin: "#ffff00", protein_bind: "#31849b",
  primer_bind: "#a020f0", LTR: "#ffe4c4", polyA_signal: "#a6acb3",
  misc_feature: "#a6acb3", gene: "#993366",
};

export class SequenceView {
  constructor(host, { onSelect, onReadClick, onAddPrimer, onContextMenu, onCopy,
                      onCutPick, onPrimerOpen, findHost } = {}) {
    this.host = host;
    /* The find box lives outside this view when the app wants it on screen
       in the map views too; searching is about the molecule, not the pane. */
    this.findHost = findHost || host;
    this.onSelect = onSelect || (() => {});
    this.onReadClick = onReadClick || (() => {});
    this.onCutPick = onCutPick || (() => {});
    this.onPrimerOpen = onPrimerOpen || (() => {});
    this.onAddPrimer = onAddPrimer || (() => {});
    this.onContextMenu = onContextMenu || (() => {});
    this.onCopy = onCopy || (() => {});
    this.circular = false;          // set by the caller before load()
    this._hits = [];                // what the find box last matched
    this._hitIndex = -1;
    this._hitQuery = null;
    this._proteins = new WeakMap();   // CDS feature -> its translation
    this.perRow = 60;
    this.rowWidth = "auto";
    this.sequence = "";
    this.features = [];
    this.cuts = [];
    //: Position of the cut a stretch is being measured from, 1-based.
    this.armedCut = null;
    //: Every cut that stays at full strength: one while picking, two after.
    this.pickedCuts = [];
    this.primers = [];              // located oligos, drawn as arrows
    this.primerLanes = 0;
    this.reads = [];                // ReadTrack payloads from /api/reads
    this.readRows = 0;
    this.activeRead = null;
    this.selection = null;          // {start, end} 0-based half-open
    this._anchor = null;
    this._size = 13;
    this._tops = new Float64Array(1);   // where each row starts, plus the total
    this._build();
  }

  _build() {
    this.host.innerHTML = `
      <div class="sv-toolbar">
        <span class="sv-pos muted" title="Position under the pointer">—</span>
        <label class="muted">reads
          <select class="sv-reads"><option value="">none</option></select></label>
        <span style="flex:1"></span>
        <label class="muted">per line
          <select class="sv-width">
            <option value="auto" selected>auto</option>
            <option>30</option><option>60</option>
            <option>90</option><option>120</option>
          </select></label>
      </div>
      <div class="sv-scroll"><div class="sv-spacer"><div class="sv-rows"></div></div></div>
      <div id="trace" style="display:none"></div>
      <div class="sv-status"><span class="sv-sel muted"></span>
        <button class="ghost sm sv-copy" disabled
          title="Copy the selected bases">Copy</button>
        <button class="ghost sm sv-primer-f" disabled
          title="Make the selection a forward primer (select 15-60 bases)">+ primer &rarr;</button>
        <button class="ghost sm sv-primer-r" disabled
          title="Make the reverse complement a primer (select 15-60 bases)">+ primer &larr;</button>
        <button class="ghost sm sv-design" disabled
          title="Design a primer pair around the selection (select at least 60 bases)">Design primers here</button></div>`;
    this.scroll = this.host.querySelector(".sv-scroll");
    this.spacer = this.host.querySelector(".sv-spacer");
    this.rows = this.host.querySelector(".sv-rows");
    this.posLabel = this.host.querySelector(".sv-pos");
    this.selLabel = this.host.querySelector(".sv-sel");
    this.designButton = this.host.querySelector(".sv-design");
    this.readPicker = this.host.querySelector(".sv-reads");
    this.primerF = this.host.querySelector(".sv-primer-f");
    this.primerR = this.host.querySelector(".sv-primer-r");
    this.copyButton = this.host.querySelector(".sv-copy");
    this.findInput = this.findHost.querySelector(".sv-find-input");
    this.findCount = this.findHost.querySelector(".sv-find-count");

    this.copyButton.addEventListener("click", () => {
      if (this.selection) this.onCopy(this.selection);
    });
    this.findInput.addEventListener("keydown", (e) => {
      if (e.key === "Enter") { e.preventDefault(); this.find(e.shiftKey ? -1 : 1); }
      if (e.key === "Escape") this.findInput.blur();
    });
    this.findInput.addEventListener("input", () => {
      this._hitQuery = null;
      this.findCount.textContent = "";
      this.findCount.classList.remove("warn");
    });

    this.scroll.addEventListener("scroll", () => this._paint());
    /* The row must always fit the pane: clipping a sequence view silently
     * hides bases, which is worse than small type. */
    this._resize = new ResizeObserver(() => this._fit());
    this._resize.observe(this.scroll);
    this.host.querySelector(".sv-width").addEventListener("change", (e) => {
      this.rowWidth = e.target.value;
      this._fit();
    });

    /* Selection: anchor on mousedown, extend while dragging. Listening on the
     * container rather than each base keeps this O(1) in the number of bases. */
    this.rows.addEventListener("mousedown", (e) => {
      /* Only the primary button starts a selection.  A right-click (which is
         ctrl-click on a Mac) is on its way to the context menu, and anchoring
         a new selection under it would throw away the very thing the menu is
         about to act on. */
      if (e.button !== 0 || e.ctrlKey) return;
      const index = this._indexFrom(e.target);
      if (index === null) return;
      e.preventDefault();
      this._anchor = index;
      this._setSelection(index, index + 1);
    });
    this.rows.addEventListener("mousemove", (e) => {
      const index = this._indexFrom(e.target);
      if (index === null) return;
      this.posLabel.textContent = `${(index + 1).toLocaleString()}`;
      if (this._anchor === null) return;
      this._setSelection(
        Math.min(this._anchor, index), Math.max(this._anchor, index) + 1);
    });
    window.addEventListener("mouseup", () => {
      if (this._anchor === null) return;
      this._anchor = null;
      if (this.selection) this.onSelect(this.selection);
    });
    this.designButton.addEventListener("click", () => {
      if (this.selection) this.onSelect(this.selection, true);
    });
    this.primerF.addEventListener("click", () => {
      if (this.selection) this.onAddPrimer(this.selection, 1);
    });
    this.primerR.addEventListener("click", () => {
      if (this.selection) this.onAddPrimer(this.selection, -1);
    });
    /* Right-click is where a cloning tool keeps its verbs: what you do next
       depends on what sits under the pointer, not on a toolbar somewhere. */
    this.rows.addEventListener("contextmenu", (e) => {
      const arrow = e.target.closest("[data-primer]");
      const index = this._indexFrom(e.target.closest("span[data-i]"));
      const sel = this.selection;
      let info = null;
      if (arrow) {
        info = { kind: "primer", name: arrow.dataset.primer,
                 start: Number(arrow.dataset.start),
                 end: Number(arrow.dataset.end),
                 /* What the oligo itself reads, and which way round it
                    sits: an arrow that wraps the origin cannot be sliced
                    back off the forward strand at all. */
                 strand: arrow.classList.contains("rev") ? -1 : 1,
                 sequence: arrow.dataset.seq || "" };
      } else if (sel && index !== null && index >= sel.start && index < sel.end) {
        info = { kind: "selection", start: sel.start, end: sel.end };
      }
      if (!info) return;              // nothing of ours: leave the page menu
      e.preventDefault();
      this.onContextMenu(info, e.clientX, e.clientY);
    });

    /* A second click on an oligo opens it: the arrow says where it lands,
       its own window says what it is made of. */
    this.rows.addEventListener("dblclick", (e) => {
      const arrow = e.target.closest("[data-primer]");
      if (!arrow) return;
      e.preventDefault();
      this.onPrimerOpen(arrow.dataset.primer);
    });

    this.rows.addEventListener("click", (e) => {
      const mark = e.target.closest("[data-cut]");
      if (mark) {
        this.onCutPick(Number(mark.dataset.cut));
        return;
      }
      const arrow = e.target.closest("[data-primer]");
      if (arrow) {
        /* Clicking a primer selects what it anneals to, so the stats line
           and the map both move to it. */
        const start = Number(arrow.dataset.start) - 1;
        const end = Number(arrow.dataset.end);
        /* An oligo binding across the origin ends before it starts; the
           selection cannot wrap, so it runs to the end of the molecule. */
        const stop = end <= start ? this.sequence.length : end;
        if (stop > start) {
          this._setSelection(start, stop);
          this.onSelect(this.selection);
        }
        this.selLabel.innerHTML = arrow.title.split("\n")
          .map((line, i) => (i ? `<span class="muted">${line}</span>` : `<b>${line}</b>`))
          .join(" \u00b7 ");
        return;
      }
      const cell = e.target.closest("[data-read]");
      if (!cell) return;
      this.activeRead = cell.dataset.read;
      this.onReadClick(cell.dataset.read, Number(cell.dataset.ref));
    });
  }

  _indexFrom(node) {
    const value = node && node.dataset ? node.dataset.i : null;
    return value === undefined || value === null ? null : Number(value);
  }

  load(sequence, features = [], cuts = []) {
    this.sequence = sequence || "";
    this.features = features;
    this.cuts = cuts;
    this.selection = null;
    this._hitQuery = null;
    this.findCount.textContent = "";
    this._updateStatus();
    this._fit();
  }

  /* The find box: a position, a range, bases or a feature name.  One box
     rather than four, because the question is always "take me there". */
  find(step = 1) {
    const query = this.findInput.value.trim();
    const say = (text, bad = false) => {
      this.findCount.textContent = text;
      this.findCount.classList.toggle("warn", bad);
    };
    if (!query || !this.sequence) { say(""); return; }
    const n = this.sequence.length;

    const range = /^(\d[\d,]*)(?:\s*(?:-|\.\.|:|\u2013)\s*(\d[\d,]*))?$/.exec(query);
    if (range) {
      const from = Number(range[1].replace(/,/g, ""));
      const to = range[2] ? Number(range[2].replace(/,/g, "")) : from;
      if (from < 1 || to > n || to < from) {
        say(`1\u2013${n.toLocaleString()} only`, true);
        return;
      }
      say("");
      this.select(from - 1, to);
      this.onSelect(this.selection);
      return;
    }

    if (query !== this._hitQuery) {
      this._hits = this._search(query);
      this._hitQuery = query;
      this._hitIndex = step > 0 ? -1 : 0;
    }
    if (!this._hits.length) { say("no match", true); return; }
    const count = this._hits.length;
    this._hitIndex = (this._hitIndex + step + count) % count;
    const hit = this._hits[this._hitIndex];
    say(`${this._hitIndex + 1} of ${count}`);
    this.select(hit.start, hit.end);
    this.onSelect(this.selection);
  }

  _search(query) {
    const n = this.sequence.length;
    const letters = query.toUpperCase().replace(/\s+/g, "");
    const hits = [];
    /* Feature names are made of letters too.  CMV, RBS, MCS, CAT and BGH
       all read as degenerate three-base motifs, and the hundreds of places
       those match drown the one thing the person was looking for -- so the
       names are answered first, and the motif hits follow. */
    const needle = query.toLowerCase().trim();
    const named = [];
    for (const f of needle ? [...this.features, ...this.primers] : []) {
      if (!String(f.name || "").toLowerCase().includes(needle)) continue;
      const parts = f.segments && f.segments.length ? f.segments : [f];
      const start = parts[0].start;
      /* A primer that binds across the origin ends before it starts; the
         selection cannot wrap, so it is shown to the end of the molecule. */
      const last = parts[parts.length - 1].end;
      const end = f.wraps || last < start ? n : last;
      if (!start || end < start) continue;
      named.push({ start: start - 1, end });
    }
    if (/^[ACGTURYSWKMBDHVN]+$/.test(letters) && letters.length <= n) {
      /* A circular molecule is searched past its last base, so a site that
         straddles the origin is still found; the selection cannot wrap, so
         such a hit is shown up to the end. */
      const text = this.circular
        ? this.sequence + this.sequence.slice(0, letters.length - 1)
        : this.sequence;
      const pattern = (s) => [...s].map((c) => IUPAC[c]).join("");
      const reverse = [...letters].reverse().map((c) => IUPAC_COMPLEMENT[c]).join("");
      const seen = new Set();
      for (const probe of reverse === letters ? [letters] : [letters, reverse]) {
        const finder = new RegExp(`(?=${pattern(probe)})`, "gi");
        let m;
        while ((m = finder.exec(text)) !== null) {
          if (!seen.has(m.index)) {
            seen.add(m.index);
            hits.push({ start: m.index, end: Math.min(n, m.index + letters.length) });
          }
          finder.lastIndex = m.index + 1;
        }
      }
    }
    hits.sort((a, b) => a.start - b.start);
    named.sort((a, b) => a.start - b.start);
    return named.concat(hits);
  }

  focusFind() {
    this.findInput.focus();
    this.findInput.select();
  }

  /* Primers are drawn above the sequence rather than among the features:
     an oligo is a thing you ordered, not an annotation of the plasmid, and
     SnapGene puts them there for the same reason. */
  setPrimers(primers) {
    this.primers = (primers || []).filter((p) => p.start && p.end);
    this._fit();
  }

  setCuts(cuts) {
    this.cuts = cuts || [];
    this._paint();
  }

  setPicked(armed, picked) {
    this.armedCut = armed || null;
    this.pickedCuts = picked || [];
    this._paint();
  }

  setReads(tracks) {
    this.reads = tracks || [];
    this.readRows = this.reads.length
      ? Math.max(...this.reads.map((t) => t.row)) + 1 : 0;
    this._fit();
  }

  select(start, end) {
    this._setSelection(start, end);
    const row = Math.min(Math.floor(start / this.perRow), this._tops.length - 1);
    /* Leave a little of the previous row showing: a selection jammed against
       the top edge looks like the start of the molecule. */
    this.scroll.scrollTop = Math.max(0, this._tops[row] - 24);
    this._paint();
  }

  clearSelection() {
    this.selection = null;
    this._updateStatus();
    this._applySelection();
  }

  _setSelection(start, end) {
    this.selection = { start, end };
    this._updateStatus();
    /* Toggle classes rather than re-render. Replacing the rows mid-drag
     * detaches the node the browser is tracking the gesture against, so every
     * subsequent mousemove is delivered to an orphan and the selection stays
     * stuck at one base. It is also far cheaper per mouse move. */
    this._applySelection();
  }

  _applySelection() {
    const sel = this.selection;
    for (const span of this.rows.querySelectorAll(".sv-strand span[data-i]")) {
      const index = Number(span.dataset.i);
      const inside = sel && index >= sel.start && index < sel.end;
      span.classList.toggle("sel", Boolean(inside));
    }
  }

  _updateStatus() {
    const sel = this.selection;
    const span = sel ? sel.end - sel.start : 0;
    this.designButton.disabled = !sel || span < 60;
    /* A usable oligo is roughly 15-60 nt; outside that the buttons stay off
     * rather than letting someone make a primer that cannot work. */
    const oligo = Boolean(sel) && span >= 15 && span <= 60;
    this.primerF.disabled = !oligo;
    this.primerR.disabled = !oligo;
    this.copyButton.disabled = !sel;
    if (!sel) {
      this.selLabel.textContent =
        "Drag across the sequence to select \u00b7 right-click a selection or a primer for more.";
      return;
    }
    const slice = this.sequence.slice(sel.start, sel.end);
    const gc = (slice.match(/[GC]/g) || []).length / (slice.length || 1);
    /* A quick Wallace estimate is honest for a label; the server computes the
     * nearest-neighbour Tm when a primer is actually designed. */
    const at = slice.length - (slice.match(/[GC]/g) || []).length;
    const tm = slice.length < 14
      ? 2 * at + 4 * (slice.length - at)
      : 64.9 + 41 * ((slice.match(/[GC]/g) || []).length - 16.4) / slice.length;
    this.selLabel.innerHTML =
      `<b>${(sel.start + 1).toLocaleString()}–${sel.end.toLocaleString()}</b>
       · ${(sel.end - sel.start).toLocaleString()} bp
       · ${Math.round(gc * 100)}% GC
       · Tm ≈ ${tm.toFixed(0)}°`;
  }

  /* Measure one glyph's real advance rather than estimating it. The feature
   * bars, cut ticks and read lanes are positioned as percentages of their
   * container, so that container has to be exactly as wide as the sequence
   * text. Estimating leaves them overhanging the last base -- badly so on a
   * wide window, where the font hits its size cap and the text no longer
   * fills the pane. */
  _measureAdvance(fontSize) {
    if (!this._probe) {
      this._probe = document.createElement("div");
      this._probe.className = "sv-strand";
      this._probe.style.cssText =
        "position:absolute;visibility:hidden;white-space:pre;left:-9999px";
      this.host.appendChild(this._probe);
    }
    this._probe.style.fontSize = `${fontSize}px`;
    this._probe.textContent = "A".repeat(100);
    return this._probe.getBoundingClientRect().width / 100;
  }

  _fit() {
    const body = this.scroll.clientWidth - 120;   // gutters either side
    if (body <= 0) return;

    let size;
    if (this.rowWidth === "auto") {
      // Fill the pane at a comfortable size, in multiples of ten so the
      // position arithmetic stays easy to do in your head.
      size = 13;
      const advance = this._measureAdvance(size);
      this.perRow = Math.max(30, Math.floor(body / advance / 10) * 10);
    } else {
      this.perRow = Number(this.rowWidth);
      size = Math.max(7.5, Math.min(13, body / this.perRow / 0.66));
    }

    const advance = this._measureAdvance(size);
    this.host.style.setProperty("--sv-font", `${size.toFixed(2)}px`);
    this.host.style.setProperty("--sv-ch", `${advance.toFixed(4)}px`);
    this.host.style.setProperty("--sv-per", String(this.perRow));
    this._size = size;
    this._measureRows();
    this._layout();
  }

  /* Each row is as tall as what it carries.  Giving every row the height of
     the busiest one is simpler, but one stretch with four stacked features
     then spreads the whole plasmid out to a few lines per screen.  The tops
     are summed once here so scrolling stays a binary search. */
  _measureRows() {
    const n = this.sequence.length;
    const count = Math.ceil(n / this.perRow);
    const tops = new Float64Array(count + 1);
    const base = this._size * 3.4 + 19 + this.readRows * (this._size * 1.3);
    for (let row = 0; row < count; row++) {
      const from = row * this.perRow;
      const to = Math.min(from + this.perRow, n);
      this._featureSpans(from, to);
      this._primerSpans(from, to);
      tops[row + 1] = tops[row] + Math.round(
        base + this._featureLanes * 15 + this._primerRowLanes * 16);
    }
    this._tops = tops;
  }

  _rowAt(offset) {
    const tops = this._tops;
    let lo = 0, hi = tops.length - 1;
    while (lo < hi - 1) {
      const mid = (lo + hi) >> 1;
      if (tops[mid] <= offset) lo = mid; else hi = mid;
    }
    return lo;
  }

  /* Where each primer falls on one row, packed so overlapping oligos -- a
     forward and a reverse primer sharing a junction -- both stay readable. */
  _primerSpans(from, to) {
    const n = this.sequence.length;
    const out = [];
    for (const p of this.primers) {
      const s0 = p.start - 1;
      const e0 = p.end > s0 ? p.end : p.end + n;
      for (const [a, b] of wrapSpans(s0, e0, n)) {
        if (b <= from || a >= to) continue;
        out.push({
          primer: p, start: Math.max(a, from), end: Math.min(b, to),
          length: b - a, head: p.strand < 0 ? a >= from : b <= to,
        });
      }
    }
    out.sort((a, b) => b.length - a.length);
    const lanes = [];
    for (const item of out) {
      let lane = 0;
      for (; ; lane++) {
        if (!lanes[lane]) { lanes[lane] = []; }
        if (lanes[lane].every((o) => item.start >= o.end || o.start >= item.end)) {
          lanes[lane].push(item);
          break;
        }
      }
      item.lane = lane;
    }
    this._primerRowLanes = lanes.length;
    return out;
  }

  _layout() {
    this.spacer.style.height = `${this._tops[this._tops.length - 1]}px`;
    this._paint();
  }

  /* A CDS read in its own frame: its translated segments joined, and turned
     round for the reverse strand. */
  _protein(f) {
    let hit = this._proteins.get(f);
    if (!hit) {
      /* `translated` is a SnapGene flag.  Every GenBank file, and every
         feature we build ourselves, leaves it false -- so honouring it on
         its own means no file but a .dna ever shows a protein. */
      const explicit = f.segments.some((s) => s.translated === true);
      const offsets = new Map();
      let cds = "";
      for (const seg of f.segments) {
        if (explicit && !seg.translated) continue;
        offsets.set(seg, cds.length);
        cds += this.sequence.slice(seg.start - 1, seg.end).toUpperCase();
      }
      const total = cds.length;
      if (f.strand < 0) cds = [...cds].reverse().map(complement).join("");
      /* A CDS clipped at the start of the file says where its frame picks
         up; ignoring that translates two thirds of them out of frame. */
      const from = Math.max(0, (Number(
        f.qualifiers && f.qualifiers.codon_start) || 1) - 1);
      hit = { aa: translate(cds.slice(from)), total, offsets, from };
      this._proteins.set(f, hit);
    }
    return hit;
  }

  /* Features that overlap need their own sub-lanes. Drawing them all at the
   * same offset means a short feature inside a long one -- a primer inside a
   * promoter, say -- is simply invisible. */
  _featureSpans(from, to) {
    const out = [];
    for (const f of this.features) {
      for (const seg of f.segments) {
        const s = seg.start - 1, e = seg.end;
        if (e <= from || s >= to) continue;
        out.push({
          start: Math.max(s, from), end: Math.min(e, to),
          length: e - s,
          name: f.name, strand: f.strand,
          color: seg.color || f.color || TYPE_COLOR[f.type] || "#c8c8c2",
        });
        /* The translation rides in a lane of its own, the same length as
           its bar so the packing below puts it directly underneath. */
        if (f.type === "CDS" && this._protein(f).offsets.has(seg)) {
          out.push({ start: Math.max(s, from), end: Math.min(e, to),
                     length: e - s, aa: f, seg });
        }
      }
    }
    // Longest first into the lowest free lane: short features end up on top,
    // where they are readable, rather than buried.
    out.sort((a, b) => b.length - a.length);
    const lanes = [];
    for (const item of out) {
      let lane = 0;
      for (; ; lane++) {
        if (!lanes[lane]) { lanes[lane] = []; }
        if (lanes[lane].every((o) => item.start >= o.end || o.start >= item.end)) {
          lanes[lane].push(item);
          break;
        }
      }
      item.lane = lane;
    }
    this._featureLanes = Math.max(1, lanes.length);
    return out;
  }

  _paint() {
    if (!this.sequence) { this.rows.innerHTML = ""; return; }
    const total = this._tops.length - 1;
    const first = Math.max(0, this._rowAt(this.scroll.scrollTop) - 2);
    const last = Math.min(total, this._rowAt(
      this.scroll.scrollTop + this.scroll.clientHeight) + 3);

    /* Enzymes sharing a cut share a label: isoschizomers land on the same
       bond, and two names stacked on each other read as neither. */
    const cutAt = new Map();
    for (const c of this.cuts) {
      const key = c.cut - 1;
      if (!cutAt.has(key)) cutAt.set(key, []);
      cutAt.get(key).push(c.enzyme);
    }
    /* Everything steps back around the piece being measured, and only then:
       until a cut is picked, how each of them cuts is the thing being read,
       and two isoschizomers four bases apart say it best side by side. */
    const dimmed = (cut) =>
      this.pickedCuts.length > 0 && !this.pickedCuts.includes(cut);

    const chunks = [];
    for (let row = first; row < last; row++) {
      const from = row * this.perRow;
      const to = Math.min(from + this.perRow, this.sequence.length);
      const top = this._tops[row];
      const height = this._tops[row + 1] - top;

      let top_ = "", bottom = "";
      for (let i = from; i < to; i++) {
        const base = this.sequence[i];
        top_ += `<span data-i="${i}">${base}</span>`;
        bottom += `<span data-i="${i}">${complement(base)}</span>`;
      }

      /* A cut falls between two bases, not on one, so its name is centred on
         the bond rather than over a letter. */
      const column = (cell) => `calc(${cell - from} * var(--sv-ch))`;
      let ticks = "";
      for (const [cell, names] of cutAt) {
        if (cell < from || cell >= to) continue;
        const picked = this.armedCut === cell + 1;
        ticks += `<span class="cutmark${picked ? " armed" : ""}${
            dimmed(cell + 1) ? " faint" : ""}"
          style="left:${column(cell)}" data-cut="${cell + 1}"
          title="${esc(names.join(", "))} cuts at ${cell + 1} \u2014 ${
            picked ? "picked; click another cut site"
                   : "click to start a piece here"}">${
          esc(names.join("\u00b7"))}</span>`;
      }

      /* The two strands break in different places, and the stagger between
         them is the overhang: drawn as the step it is, between the rows. */
      let breaks = "";
      for (const c of this.cuts) {
        const w = c.cut - 1;
        const k = (c.crick === undefined ? c.cut : c.crick) - 1;
        const here = (x) => x >= from && x <= to;
        if (!here(w) && !here(k)) continue;
        const dim = dimmed(c.cut) ? " faint" : "";
        if (here(w)) breaks += `<i class="sv-cut top${dim}" style="left:${column(w)}"></i>`;
        if (here(k)) breaks += `<i class="sv-cut bot${dim}" style="left:${column(k)}"></i>`;
        if (here(w) && here(k) && w !== k) {
          const [a, b] = w < k ? [w, k] : [k, w];
          breaks += `<i class="sv-cut link${dim}" style="left:${column(a)};width:calc(${
            b - a} * var(--sv-ch))"></i>`;
        }
      }

      const spans = this._featureSpans(from, to);
      const laneHeight = 15;
      const featHeight = (this._featureLanes || 1) * laneHeight;
      const bars = spans.map((f) => {
        const left = (f.start - from) / this.perRow * 100;
        const width = (f.end - f.start) / this.perRow * 100;
        if (f.aa) {
          /* One letter under the middle base of each codon. */
          const { aa, total, offsets, from } = this._protein(f.aa);
          let letters = "";
          for (let i = f.start; i < f.end; i++) {
            const along = offsets.get(f.seg) + i - (f.seg.start - 1);
            const at = (f.aa.strand < 0 ? total - 1 - along : along) - from;
            letters += at >= 0 && at % 3 === 1
              ? (aa[(at - 1) / 3] || " ") : " ";
          }
          return `<div class="sv-aa" style="left:${left}%;top:${
            (f.lane || 0) * laneHeight}px"
            title="${esc(f.aa.name)} translation">${letters}</div>`;
        }
        const arrow = f.strand < 0 ? "\u25c0 " : "";
        const tail = f.strand < 0 ? "" : " \u25b6";
        /* Names and colours come out of the file, which may not be ours. */
        const fill = /^#([0-9a-f]{3}|[0-9a-f]{6}|[0-9a-f]{8})$/i.test(f.color || "")
          ? f.color : "#c8c8c2";
        return `<div class="sv-feat" style="left:${left}%;width:${width}%;
          top:${(f.lane || 0) * laneHeight}px;background:${fill};
          color:${textColorOn(fill)}"
          title="${esc(f.name)}">${arrow}${esc(f.name)}${tail}</div>`;
      }).join("");

      /* Primers: an outlined arrow over the bases it anneals to, pointing
       * the way it extends.  The name rides inside the arrow while it fits,
       * because a label on its own line costs a row of height per primer. */
      const primerSpans = this._primerSpans(from, to);
      const primerHeight = (this._primerRowLanes || 0) * 16;
      const arrows = primerSpans.map((p) => {
        const left = (p.start - from) / this.perRow * 100;
        const width = (p.end - p.start) / this.perRow * 100;
        const forward = p.primer.strand >= 0;
        const span = `${p.primer.start.toLocaleString()}..${p.primer.end.toLocaleString()}`;
        const detail = [
          `${p.primer.name}`,
          p.primer.sequence ? `5'-${p.primer.sequence}-3'` : "",
          p.primer.length ? `${p.primer.length}-mer` : "",
          p.primer.gc !== undefined ? `${Math.round(p.primer.gc * 100)}% GC` : "",
          p.primer.tm ? `Tm ${p.primer.tm}\u00b0C over ${p.primer.annealed} annealed bases` : "",
          p.primer.tail ? `${p.primer.tail.length} nt 5' tail, not on the template` : "",
          p.primer.mismatches ? `${p.primer.mismatches} mismatch(es)` : "",
          p.primer.siteCount > 1 ? `binding site ${p.primer.siteIndex}/${p.primer.siteCount}` : "",
          `${span} ${forward ? "forward" : "reverse"}`,
          "double-click to open it",
        ].filter(Boolean).join("\n");
        return `<div class="sv-primer${forward ? "" : " rev"}"
          style="left:${left}%;width:${width}%;top:${(p.lane || 0) * 16}px"
          data-primer="${esc(p.primer.name)}"
          data-seq="${esc(p.primer.sequence || "")}"
          data-start="${p.primer.start}" data-end="${p.primer.end}"
          title="${esc(detail)}">${esc(p.primer.name)}</div>`;
      }).join("");

      /* Reads are drawn as dots where they agree and letters where they do
       * not. Showing every matching base again just makes a wall of text that
       * the eye cannot scan; differences are the only thing worth reading. */
      let readRows = "";
      if (this.reads.length) {
        const lanes = new Array(this.readRows).fill(null).map(() => []);
        for (const track of this.reads) {
          const s0 = track.start - 1, e0 = track.end;
          for (const [a, b] of wrapSpans(s0, e0, this.sequence.length)) {
            if (b <= from || a >= to) continue;
            lanes[track.row].push({ track, a, b, shift: a - s0 >= 0 ? s0 : s0 - this.sequence.length });
          }
        }
        readRows = lanes.map((lane, laneIndex) => {
          let cells = "";
          for (let i = from; i < to; i++) {
            const hit = lane.find((p) => i >= p.a && i < p.b);
            if (!hit) { cells += `<span> </span>`; continue; }
            const base = hit.track.bases[i - hit.shift];
            if (base === undefined) { cells += `<span> </span>`; continue; }
            const mismatch = base !== "-" && base !== this.sequence[i];
            const cls = base === "-" ? "gapc" : mismatch ? "mm" : "same";
            cells += `<span class="${cls}" data-read="${esc(hit.track.name)}"
              data-ref="${i + 1}">${
              base === "-" ? "\u2013" : mismatch ? base : "\u00b7"}</span>`;
          }
          return `<div class="sv-read" data-lane="${laneIndex}">${cells}</div>`;
        }).join("");
      }

      /* The numbers sit beside the bases, wherever the primers push them. */
      const numPad = `style="padding-top:${15 + primerHeight}px"`;
      chunks.push(`<div class="sv-row" style="top:${top}px;height:${height}px">
        <div class="sv-num" ${numPad}>${(from + 1).toLocaleString()}</div>
        <div class="sv-body">
          <div class="sv-ticks">${ticks}</div>
          <div class="sv-primers" style="height:${primerHeight}px">${arrows}</div>
          <div class="sv-duplex">
            <div class="sv-strand">${top_}</div>
            <div class="sv-strand sv-rev">${bottom}</div>
            ${breaks}
          </div>
          <div class="sv-feats" style="height:${featHeight}px">${bars}</div>
          ${readRows}
        </div>
        <div class="sv-num sv-end" ${numPad}>${to.toLocaleString()}</div>
      </div>`);
    }
    this.rows.innerHTML = chunks.join("");
    this._applySelection();
  }
}
