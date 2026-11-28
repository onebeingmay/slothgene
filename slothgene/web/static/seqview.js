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

const COMPLEMENT = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const complement = (b) => COMPLEMENT[b] || "N";

const esc = (s) => String(s).replace(/[&<>"]/g,
  (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

/* A read may run past the origin, so it occupies two reference intervals. */
function wrapSpans(start, end, length) {
  if (end <= length) return [[start, end]];
  return [[start, length], [0, end - length]];
}

const TYPE_COLOR = {
  promoter: "#ffffff", enhancer: "#ffffff", terminator: "#ffffff",
  CDS: "#993366", rep_origin: "#ffff00", protein_bind: "#31849b",
  primer_bind: "#a020f0", LTR: "#ffe4c4", polyA_signal: "#a6acb3",
  misc_feature: "#a6acb3", gene: "#993366",
};

export class SequenceView {
  constructor(host, { onSelect, onReadClick, onAddPrimer } = {}) {
    this.host = host;
    this.onSelect = onSelect || (() => {});
    this.onReadClick = onReadClick || (() => {});
    this.onAddPrimer = onAddPrimer || (() => {});
    this.perRow = 60;
    this.rowWidth = "auto";
    this.sequence = "";
    this.features = [];
    this.cuts = [];
    this.reads = [];                // ReadTrack payloads from /api/reads
    this.readRows = 0;
    this.activeRead = null;
    this.selection = null;          // {start, end} 0-based half-open
    this._anchor = null;
    this._rowHeight = 86;
    this._build();
  }

  _build() {
    this.host.innerHTML = `
      <div class="sv-toolbar">
        <span class="sv-pos muted">—</span>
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
      <div class="sv-status"><span class="sv-sel muted">Drag across the sequence to select.</span>
        <span style="flex:1"></span>
        <button class="ghost sv-primer-f" disabled
          title="Make the selection a forward primer">+ primer &rarr;</button>
        <button class="ghost sv-primer-r" disabled
          title="Make the reverse complement a primer">+ primer &larr;</button>
        <button class="ghost sv-design" disabled>Design primers here</button></div>`;
    this.scroll = this.host.querySelector(".sv-scroll");
    this.spacer = this.host.querySelector(".sv-spacer");
    this.rows = this.host.querySelector(".sv-rows");
    this.posLabel = this.host.querySelector(".sv-pos");
    this.selLabel = this.host.querySelector(".sv-sel");
    this.designButton = this.host.querySelector(".sv-design");
    this.readPicker = this.host.querySelector(".sv-reads");
    this.primerF = this.host.querySelector(".sv-primer-f");
    this.primerR = this.host.querySelector(".sv-primer-r");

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
    this.rows.addEventListener("click", (e) => {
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
    this._updateStatus();
    this._fit();
  }

  setCuts(cuts) {
    this.cuts = cuts || [];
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
    const row = Math.floor(start / this.perRow);
    this.scroll.scrollTop = row * this._rowHeight;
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
    if (!sel) {
      this.selLabel.textContent = "Drag across the sequence to select.";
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
    const featureLanes = this.sequence ? this._maxFeatureLanes() : 1;
    this._rowHeight = Math.round(
      size * 3.4 + 19 + featureLanes * 15 + this.readRows * (size * 1.3));
    this._layout();
  }

  _maxFeatureLanes() {
    let most = 1;
    for (let from = 0; from < this.sequence.length; from += this.perRow) {
      this._featureSpans(from, Math.min(from + this.perRow, this.sequence.length));
      most = Math.max(most, this._featureLanes || 1);
    }
    return most;
  }

  _layout() {
    const rowCount = Math.ceil(this.sequence.length / this.perRow);
    this.spacer.style.height = `${rowCount * this._rowHeight}px`;
    this._paint();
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
    const total = Math.ceil(this.sequence.length / this.perRow);
    const first = Math.max(0, Math.floor(this.scroll.scrollTop / this._rowHeight) - 2);
    const visible = Math.ceil(this.scroll.clientHeight / this._rowHeight) + 4;
    const last = Math.min(total, first + visible);

    const cutAt = new Map();
    for (const c of this.cuts) {
      const key = c.cut - 1;
      if (!cutAt.has(key)) cutAt.set(key, []);
      cutAt.get(key).push(c.enzyme);
    }

    const chunks = [];
    for (let row = first; row < last; row++) {
      const from = row * this.perRow;
      const to = Math.min(from + this.perRow, this.sequence.length);
      const top = row * this._rowHeight;

      let top_ = "", bottom = "", ticks = "";
      for (let i = from; i < to; i++) {
        const base = this.sequence[i];
        top_ += `<span data-i="${i}">${base}</span>`;
        bottom += `<span data-i="${i}">${complement(base)}</span>`;
        const marks = cutAt.get(i);
        ticks += marks
          ? `<span class="cutmark" title="${marks.join(", ")}">▼</span>`
          : `<span> </span>`;
      }

      const spans = this._featureSpans(from, to);
      const laneHeight = 15;
      const featHeight = (this._featureLanes || 1) * laneHeight;
      const bars = spans.map((f) => {
        const left = (f.start - from) / this.perRow * 100;
        const width = (f.end - f.start) / this.perRow * 100;
        const arrow = f.strand < 0 ? "\u25c0 " : "";
        const tail = f.strand < 0 ? "" : " \u25b6";
        return `<div class="sv-feat" style="left:${left}%;width:${width}%;
          top:${(f.lane || 0) * laneHeight}px;background:${f.color}"
          title="${f.name}">${arrow}${f.name}${tail}</div>`;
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

      chunks.push(`<div class="sv-row" style="top:${top}px;height:${
        this._rowHeight}px">
        <div class="sv-num">${(from + 1).toLocaleString()}</div>
        <div class="sv-body">
          <div class="sv-ticks">${ticks}</div>
          <div class="sv-strand">${top_}</div>
          <div class="sv-strand sv-rev">${bottom}</div>
          <div class="sv-feats" style="height:${featHeight}px">${bars}</div>
          ${readRows}
        </div>
        <div class="sv-num sv-end">${to.toLocaleString()}</div>
      </div>`);
    }
    this.rows.innerHTML = chunks.join("");
    this._applySelection();
  }
}
