/* Plasmid map rendering.
 *
 * Two things here are worth more than the rest put together:
 *
 *  - Origin-wrapping features are drawn as two arcs that share one id, one
 *    label and one hover target, so a feature like `tight TRE promoter`
 *    (10593..284) reads as a single element rather than two fragments.
 *
 *  - Labels are placed by pool-adjacent-violators (isotonic regression).
 *    It minimises total squared displacement from each label's ideal position
 *    subject to not overlapping, and because it preserves order, leader lines
 *    on the same side mathematically cannot cross. That property is what
 *    makes a dense map read as deliberate rather than homemade.
 */
const SVGNS = "http://www.w3.org/2000/svg";

const TYPE_COLOR = {
  promoter: "#ffffff", enhancer: "#ffffff", terminator: "#ffffff",
  CDS: "#993366", rep_origin: "#ffff00", protein_bind: "#31849b",
  primer_bind: "#a020f0", LTR: "#ffe4c4", polyA_signal: "#a6acb3",
  misc_feature: "#a6acb3", gene: "#993366", intron: "#dddddd",
  sig_peptide: "#cc99b2", oriT: "#ffff00", mobile_element: "#ffe4c4",
};

const el = (name, attrs = {}, parent = null) => {
  const node = document.createElementNS(SVGNS, name);
  for (const [k, v] of Object.entries(attrs)) {
    if (v !== null && v !== undefined) node.setAttribute(k, v);
  }
  if (parent) parent.appendChild(node);
  return node;
};

const colorOf = (f) => f.color || TYPE_COLOR[f.type] || "#c8c8c2";

/* White and pale fills need a darker outline or they vanish on paper. */
function strokeOf(fill) {
  const { r, g, b } = hexToRgb(fill);
  return luminance(r, g, b) > 0.72 ? "#9a9a92" : "#00000033";
}
function hexToRgb(hex) {
  const h = (hex || "#cccccc").replace("#", "");
  const n = h.length === 3 ? h.split("").map((c) => c + c).join("") : h;
  return { r: parseInt(n.slice(0, 2), 16), g: parseInt(n.slice(2, 4), 16),
           b: parseInt(n.slice(4, 6), 16) };
}
function luminance(r, g, b) {
  const f = (c) => { c /= 255; return c <= 0.03928 ? c / 12.92
                                                   : Math.pow((c + 0.055) / 1.055, 2.4); };
  return 0.2126 * f(r) + 0.7152 * f(g) + 0.0722 * f(b);
}
export function textColorOn(fill) {
  const { r, g, b } = hexToRgb(fill);
  return luminance(r, g, b) > 0.55 ? "#1c1c1a" : "#ffffff";
}

/* ---- pool adjacent violators -------------------------------------------
 * `wanted` must be ascending. Returns placed centres, same order, spaced at
 * least `h` apart, minimising the sum of squared displacements.
 */
export function pav(wanted, h, lo, hi) {
  const blocks = [];
  for (const y of wanted) {
    let block = { sum: y, n: 1 };
    while (blocks.length) {
      const prev = blocks[blocks.length - 1];
      const prevCentre = prev.sum / prev.n;
      const thisCentre = block.sum / block.n;
      if (prevCentre + (prev.n * h) / 2 > thisCentre - (block.n * h) / 2) {
        block = { sum: prev.sum + block.sum, n: prev.n + block.n };
        blocks.pop();
      } else break;
    }
    blocks.push(block);
  }
  const out = [];
  for (const b of blocks) {
    let top = b.sum / b.n - (b.n * h) / 2;
    top = Math.max(lo, Math.min(top, hi - b.n * h));
    for (let i = 0; i < b.n; i++) out.push(top + h / 2 + i * h);
  }
  return out;
}

/* ---- ring assignment ----------------------------------------------------
 * Nested features need separate rings. Longest first into the innermost free
 * ring is the greedy colouring of a circular interval graph; it is not
 * provably minimal but it is stable and good enough at plasmid densities.
 */
function assignRings(features, length) {
  const rings = [];
  const placed = new Map();
  const ordered = [...features].sort((a, b) => b.length - a.length);
  for (const f of ordered) {
    const spans = spansOf(f, length);
    let r = 0;
    for (;; r++) {
      if (!rings[r]) { rings[r] = []; }
      const clash = rings[r].some((o) =>
        spans.some(([s, e]) => o.some(([s2, e2]) => s < e2 && s2 < e)));
      if (!clash) { rings[r].push(spans); break; }
    }
    placed.set(f, r);
  }
  return placed;
}

/* Normalised, non-wrapping [start,end) pairs in 0-based space. */
function spansOf(f, length) {
  return f.segments.map((s) => [s.start - 1, s.end]);
}

const TAU = Math.PI * 2;
/* A span covering the whole circle has equal start and end angles, which
   SVG draws as nothing at all; stopping a hair short draws the ring. */
const wholeCircle = (a1, a2) => (a2 - a1 >= TAU - 1e-6 ? a1 + TAU - 1e-4 : a2);
/* Enough to tell a backbone from two or three inserts, and no more. */
export const PART_COLORS = ["#6b7280", "#2f6f4e", "#2563c9", "#a8501a", "#7c3aed"];

/* Merge neighbouring anchors that name the same feature, keeping one label at
 * the centre of the run. Returns anchors carrying a `count`. */
function collapseRepeats(anchors) {
  const byAngle = [...anchors].sort((a, b) => a.angle - b.angle);
  const out = [];
  let run = [];
  const flush = () => {
    if (!run.length) return;
    const mid = run[Math.floor(run.length / 2)];
    out.push({ ...mid, count: run.length });
    run = [];
  };
  /* Same name is not enough: two loxP sites on opposite sides of a plasmid
   * are neighbours in angular order whenever nothing lies between them, and
   * merging those puts one label halfway between two real features. */
  const MAX_RUN_GAP = TAU / 24;
  for (const a of byAngle) {
    const last = run[run.length - 1];
    if (last && last.f.name === a.f.name && a.angle - last.angle <= MAX_RUN_GAP) {
      run.push(a);
    } else { flush(); run = [a]; }
  }
  flush();
  return out;
}

/* Drag anywhere on a map to select a stretch of the molecule.
 *
 * `toBp` turns a point in viewBox coordinates into a base, or null where the
 * pointer is nowhere meaningful.  The listeners for the drag itself are added
 * on mousedown and dropped on mouseup, because a map is redrawn on every
 * render and listeners left on `window` would pile up one per redraw.
 */
function rangeDrag(svg, toBp, onRange, preview) {
  if (!onRange) return;
  /* The SVG's own matrix, not the bounding box: a map is scaled to fit its
     column and letterboxed inside it, so dividing by the box width would put
     every pointer position in the wrong place. */
  const at = (e, start) => {
    const ctm = svg.getScreenCTM();
    if (!ctm) return null;
    const point = svg.createSVGPoint();
    point.x = e.clientX;
    point.y = e.clientY;
    const local = point.matrixTransform(ctm.inverse());
    return toBp(local.x, local.y, start);
  };

  svg.addEventListener("mousedown", (e) => {
    if (e.button !== 0 || e.ctrlKey) return;
    const anchor = at(e, true);
    if (anchor === null) return;
    e.preventDefault();
    let moved = false;

    const move = (ev) => {
      const here = at(ev);
      if (here === null) return;
      moved = true;
      const span = orient(anchor, here);
      if (preview) preview(...span);
      onRange(...span, false);
    };
    const up = (ev) => {
      svg.removeEventListener("mousemove", move);
      const here = at(ev);
      if (!moved || here === null) return;      // a click, not a drag
      onRange(...orient(anchor, here), true);
    };
    svg.addEventListener("mousemove", move);
    window.addEventListener("mouseup", up, { once: true });
  });
}

/* A drag may run either way round, and on a circle it may cross the origin;
   the caller's `toBp` already unwrapped the angle, so ordering is enough. */
function orient(a, b) {
  return a <= b ? [a, b] : [b, a];
}

function arcPath(cx, cy, r1, r2, a1, a2, headAngle, pointsForward) {
  const P = (r, a) => [cx + r * Math.sin(a), cy - r * Math.cos(a)];
  const head = Math.min(headAngle, (a2 - a1) * 0.85);
  /* The arc actually drawn stops at the arrow's shoulder, so a feature just
     over half the plasmid flips inside out if the flag is taken from the
     whole span. */
  const large = (a2 - a1) - head > Math.PI ? 1 : 0;
  const rm = (r1 + r2) / 2;
  if (pointsForward) {
    const [x1, y1] = P(r2, a1), [x2, y2] = P(r2, a2 - head);
    const [xt, yt] = P(rm, a2);
    const [x3, y3] = P(r1, a2 - head), [x4, y4] = P(r1, a1);
    return `M${x1},${y1}A${r2},${r2} 0 ${large} 1 ${x2},${y2}L${xt},${yt}` +
           `L${x3},${y3}A${r1},${r1} 0 ${large} 0 ${x4},${y4}Z`;
  }
  const [x1, y1] = P(r2, a1 + head), [x2, y2] = P(r2, a2);
  const [x3, y3] = P(r1, a2), [x4, y4] = P(r1, a1 + head);
  const [xt, yt] = P(rm, a1);
  return `M${x1},${y1}A${r2},${r2} 0 ${large} 1 ${x2},${y2}L${x3},${y3}` +
         `A${r1},${r1} 0 ${large} 0 ${x4},${y4}L${xt},${yt}Z`;
}

/* Ruler labels.  Rounding to whole kilobases turns a short molecule's ticks
   into "1k 1k 1k 2k 2k". */
const rulerLabel = (bp) => (bp >= 1000 ? `${+(bp / 1000).toFixed(2)}k` : String(bp));

function niceStep(length) {
  const target = length / 12;
  const pow = Math.pow(10, Math.floor(Math.log10(target)));
  for (const m of [1, 2, 2.5, 5, 10]) if (pow * m >= target) return pow * m;
  return pow * 10;
}

/* Two clicks pick a stretch of the molecule: the first says where it starts. */
const cutTitle = (c, isArmed) => `${c.enzyme} ${c.cut.toLocaleString()}`
  + (isArmed
    ? " — picked; click another cut site for the piece between them"
    : " — click to start a piece here");

/* By position, as picking is: two enzymes breaking the same bond are one
   cut, whichever of their names you happened to click. */
const isArmed = (opts, c) => Boolean(opts.armedCut)
  && opts.armedCut.cut === c.cut;

/* Once a cut is picked the others step back, so what stands out is the piece
   being measured -- one end while you choose the other, both once the pair
   is made.  Until then they are all equal: which of two isoschizomers cuts
   where is exactly what you would be reading. */
const isDimmed = (opts, c) => Boolean(opts.picked && opts.picked.length)
  && !opts.picked.includes(c.cut);

export function drawCircular(root, doc, features, cuts = [], opts = {}) {
  const W = opts.width || 620, H = opts.height || 620;
  const cx = W / 2, cy = H / 2;
  const R = Math.min(W, H) / 2 - 104;
  const ringW = 15, ringGap = 3;
  const L = doc.length;

  root.innerHTML = "";
  const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H }, root);
  const ang = (bp) => (bp / L) * TAU;
  const armed = (c) => isArmed(opts, c);

  el("circle", { cx, cy, r: R, class: "backbone" }, svg);

  /* Where each part of an assembly ended up.  Lengths alone cannot tell you
     whether the insert went in the way round you meant; an arc can. */
  if (opts.provenance && opts.provenance.length > 1) {
    const rp = R + 5;
    const point = (a) => [cx + rp * Math.sin(a), cy - rp * Math.cos(a)];
    opts.provenance.forEach((span, i) => {
      const a1 = ang(span.start - 1);
      const a2 = wholeCircle(
        a1, ang(span.end) + (span.end < span.start ? TAU : 0));
      const [x1, y1] = point(a1);
      const [x2, y2] = point(a2);
      const arc = el("path", {
        d: `M${x1},${y1}A${rp},${rp} 0 ${a2 - a1 > Math.PI ? 1 : 0} 1 ${x2},${y2}`,
        class: "prov", stroke: PART_COLORS[i % PART_COLORS.length],
      }, svg);
      el("title", {}, arc).textContent =
        `${span.name}${span.strand < 0 ? " (flipped)" : ""} `
        + `${span.start.toLocaleString()}\u2013${span.end.toLocaleString()}`;
    });
  }

  /* History colours: which piece each stretch of the product came from.
     Inside the ruler, not outside it: at the label radius the band painted
     over the position numbers it is there to be read against. */
  for (const band of opts.bands || []) {
    const a1 = ang(band.start - 1);
    const a2 = ang(band.end) + (band.end < band.start ? TAU : 0);
    const r = R + 5;
    const P = (a) => [cx + r * Math.sin(a), cy - r * Math.cos(a)];
    /* A piece that is most of the circle would have coincident ends as one
       arc, so it is drawn as two halves. */
    const mid = (a1 + a2) / 2;
    for (const [from, to] of [[a1, mid], [mid, a2]]) {
      const [x1, y1] = P(from), [x2, y2] = P(to);
      el("path", { d: `M${x1},${y1}A${r},${r} 0 0 1 ${x2},${y2}`, fill: "none",
                   stroke: band.color, "stroke-width": 5, opacity: 0.85 }, svg);
    }
  }

  /* ruler */
  const step = niceStep(L);
  for (let bp = 0; bp < L; bp += step) {
    const a = ang(bp);
    const [x1, y1] = [cx + (R + 2) * Math.sin(a), cy - (R + 2) * Math.cos(a)];
    const [x2, y2] = [cx + (R + 8) * Math.sin(a), cy - (R + 8) * Math.cos(a)];
    el("line", { x1, y1, x2, y2, class: "tick" }, svg);
    const [tx, ty] = [cx + (R + 17) * Math.sin(a), cy - (R + 17) * Math.cos(a)];
    const t = el("text", { x: tx, y: ty + 3, class: "ticklbl",
                           "text-anchor": "middle" }, svg);
    t.textContent = bp === 0 ? "1" : rulerLabel(bp);
  }

  const rings = assignRings(features, L);
  const labelAnchors = [];

  for (const f of features) {
    const ring = rings.get(f);
    const r2 = R - ring * (ringW + ringGap);
    const r1 = r2 - ringW;
    const fill = colorOf(f);
    const group = el("g", {
      class: "feat-arc", "data-name": f.name, "data-i": features.indexOf(f),
      "aria-label": `${f.name}, ${f.type}, ${f.length} bp`,
    }, svg);
    /* Every drawing of a feature gets the same hover label, mini-maps and
       preview maps included. */
    el("title", {}, group).textContent =
      `${f.name} (${f.type}, ${f.start.toLocaleString()}\u2013${
        f.end.toLocaleString()})`;

    let midBp = null, totalDrawn = 0;
    for (const [s, e] of spansOf(f, L)) {
      const a1 = ang(s), a2 = ang(e);
      const headAngle = Math.min(0.09, 10 / r2);
      el("path", {
        d: arcPath(cx, cy, r1, r2, a1, a2, headAngle, f.strand >= 0),
        fill, stroke: strokeOf(fill), "stroke-width": 0.8,
      }, group);
      if (e - s > totalDrawn) { totalDrawn = e - s; midBp = (s + e) / 2; }
    }
    labelAnchors.push({ f, angle: ang(midBp), radius: r2, fill });
    group.addEventListener("click", () => opts.onSelect && opts.onSelect(f));
  }

  /* Dragging round the ring selects a stretch.  The angle is unwrapped as
   * the pointer moves, so a drag that passes 12 o'clock keeps growing in the
   * direction of travel instead of flipping to the rest of the plasmid. */
  let lastAngle = 0, turns = 0, live = null;
  rangeDrag(svg, (x, y, start) => {
    const dx = x - cx, dy = cy - y;
    const radius = Math.hypot(dx, dy);
    if (radius > R + 34 || radius < R - 80) return null;
    let a = Math.atan2(dx, dy);
    if (a < 0) a += TAU;
    if (start) { lastAngle = a; turns = 0; }
    else {
      if (a - lastAngle > Math.PI) turns -= 1;
      else if (lastAngle - a > Math.PI) turns += 1;
      lastAngle = a;
    }
    return Math.round(((a + turns * TAU) / TAU) * L);
  }, opts.onRange, (start, end) => {
    const r = R + 4;
    const P = (rad, angle) => [cx + rad * Math.sin(angle), cy - rad * Math.cos(angle)];
    const a1 = ang(start), a2 = wholeCircle(a1, ang(end));
    const [sx, sy] = P(r, a1), [ex, ey] = P(r, a2);
    if (!live) {
      live = el("path", { fill: "none", stroke: "#2f6f4e", "stroke-width": 9,
                          opacity: 0.45 }, svg);
    }
    live.setAttribute(
      "d", `M${sx},${sy}A${r},${r} 0 ${a2 - a1 > Math.PI ? 1 : 0} 1 ${ex},${ey}`);
  });

  /* the current selection, as a band on the ruler */
  if (opts.selection) {
    const a1 = ang(opts.selection.start);
    const a2 = wholeCircle(a1, ang(opts.selection.end));
    const r = R + 4;
    const P = (rad, angle) => [cx + rad * Math.sin(angle), cy - rad * Math.cos(angle)];
    const [sx, sy] = P(r, a1), [ex, ey] = P(r, a2);
    el("path", {
      d: `M${sx},${sy}A${r},${r} 0 ${a2 - a1 > Math.PI ? 1 : 0} 1 ${ex},${ey}`,
      fill: "none", stroke: "#2f6f4e", "stroke-width": 9, opacity: 0.45,
    }, svg);
  }

  /* amplicon band: a PCR product drawn as an arc just inside the ruler,
   * so a product crossing the origin reads as one span. */
  if (opts.amplicon) {
    const { start, end } = opts.amplicon;
    const a1 = ang(start - 1);
    const a2 = wholeCircle(a1, ang(end) + (end < start ? TAU : 0));
    const r = R + 9;
    const P = (rad, a) => [cx + rad * Math.sin(a), cy - rad * Math.cos(a)];
    const [x1, y1] = P(r, a1), [x2, y2] = P(r, a2);
    el("path", {
      d: `M${x1},${y1}A${r},${r} 0 ${a2 - a1 > Math.PI ? 1 : 0} 1 ${x2},${y2}`,
      fill: "none", stroke: "#2f6f4e", "stroke-width": 3.5,
      "stroke-linecap": "round", opacity: 0.85,
    }, svg);
  }


  /* variant pins: where a sequencing result differs from the design */
  for (const variant of opts.variants || []) {
    const a = ang(variant.start - 1);
    const [x1, y1] = [cx + (R - 4) * Math.sin(a), cy - (R - 4) * Math.cos(a)];
    const [x2, y2] = [cx + (R + 14) * Math.sin(a), cy - (R + 14) * Math.cos(a)];
    const pin = el("line", {
      x1, y1, x2, y2, class: "variant-pin",
      "stroke-width": variant.frameshift ? 2.4 : 1.4,
    }, svg);
    pin.appendChild(el("title")).textContent =
      `${variant.start}-${variant.end}${variant.frameshift ? " (frameshift)" : ""}`;
  }

  /* cut sites: a tick across the backbone.  The label is not drawn here at
   * the cut's own angle, where it would land on top of feature labels; it
   * joins them below so one placement pass keeps every label apart. */
  const cutAnchors = cuts.map((c) => {
    const a = ang(c.cut - 1);
    const [x1, y1] = [cx + (R - 5) * Math.sin(a), cy - (R - 5) * Math.cos(a)];
    const [x2, y2] = [cx + (R + 12) * Math.sin(a), cy - (R + 12) * Math.cos(a)];
    const tick = el("line", { x1, y1, x2, y2, class: "cut" }, svg);
    if (isDimmed(opts, c)) tick.classList.add("faint");
    if (armed(c)) tick.classList.add("armed");
    if (opts.onCut) {
      // A 1.3px line is not something anyone can hit; the click goes to a
      // wide invisible one lying over it.
      const hit = el("line", { x1, y1, x2, y2, class: "cut-hit" }, svg);
      el("title", {}, hit).textContent = cutTitle(c, armed(c));
      hit.addEventListener("click", () => opts.onCut(c));
    }
    return { cut: c, angle: a, radius: R + 10 };
  });

  /* Tandem repeats would otherwise fight over a few degrees of arc: the
   * example plasmid has seven identical tet operators inside ~200 bp. Collapse
   * a run of same-named neighbours into one label that states the count. */
  const grouped = [...collapseRepeats(labelAnchors), ...cutAnchors];

  /* labels: split left/right, then PAV each side independently */
  const labelR = R + 24;
  const lineH = 13;
  for (const side of ["right", "left"]) {
    const picked = grouped.filter((a) => {
      const onRight = Math.sin(a.angle) >= 0;
      return side === "right" ? onRight : !onRight;
    });
    picked.sort((a, b) => (cy - labelR * Math.cos(a.angle))
                        - (cy - labelR * Math.cos(b.angle)));
    const wanted = picked.map((a) => cy - labelR * Math.cos(a.angle));
    const placed = pav(wanted, lineH, 12, H - 12);

    picked.forEach((anchor, i) => {
      const y = placed[i];
      const x = side === "right" ? W - 8 : 8;
      const elbowX = side === "right" ? W - 74 : 74;
      const [sx, sy] = [cx + (anchor.radius + 3) * Math.sin(anchor.angle),
                        cy - (anchor.radius + 3) * Math.cos(anchor.angle)];
      const [mx, my] = [cx + (labelR - 4) * Math.sin(anchor.angle),
                        cy - (labelR - 4) * Math.cos(anchor.angle)];
      const isCut = Boolean(anchor.cut);
      el("path", { d: `M${sx},${sy}L${mx},${my}L${elbowX},${y}`,
                   class: isCut ? "leader cut-leader" : "leader" }, svg);
      const t = el("text", { x, y: y + 3, class: isCut ? "lbl cutlbl" : "lbl",
                             "text-anchor": side === "right" ? "end" : "start" }, svg);
      if (isCut) {
        // The name alone, as an enzyme is read on a map; the position is a
        // number you look up, not one you scan a ring for.
        t.textContent = anchor.cut.enzyme;
        // The label is the target anyone actually aims at.
        if (isDimmed(opts, anchor.cut)) t.classList.add("faint");
        if (armed(anchor.cut)) t.classList.add("armed");
        if (opts.onCut) {
          t.classList.add("pick");
          el("title", {}, t).textContent = cutTitle(anchor.cut, armed(anchor.cut));
          t.addEventListener("click", () => opts.onCut(anchor.cut));
        }
        return;
      }
      const tally = anchor.count > 1 ? ` \u00d7${anchor.count}` : "";
      t.textContent = (anchor.f.name.length > 24
        ? anchor.f.name.slice(0, 23) + "…" : anchor.f.name) + tally;
      t.appendChild(el("title")).textContent = anchor.f.name + tally;
    });
  }

  /* centre caption */
  const name = el("text", { x: cx, y: cy - 4, "text-anchor": "middle",
                            class: "map-title" }, svg);
  name.textContent = doc.name.length > 26 ? doc.name.slice(0, 25) + "…" : doc.name;
  const sub = el("text", { x: cx, y: cy + 14, "text-anchor": "middle",
                           class: "map-sub" }, svg);
  sub.textContent = `${doc.length.toLocaleString()} bp · ` +
    `${doc.circular ? "circular" : "linear"} · ${(doc.gc * 100).toFixed(1)}% GC`;
  return svg;
}

export function drawLinear(root, doc, features, cuts = [], opts = {}) {
  const W = opts.width || 620, padX = 16;
  const L = doc.length;
  const rings = assignRings(features, L);
  const maxRing = Math.max(0, ...rings.values());
  const rowH = 15, top = 34;
  const H = top + (maxRing + 1) * rowH + 18;

  root.innerHTML = "";
  /* Pinned to the top of its pane: a strip floating in the middle of a tall
     column reads as if something above it failed to load. */
  const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, width: W, height: H,
                          preserveAspectRatio: "xMidYMin meet" }, root);
  const X = (bp) => padX + (bp / L) * (W - 2 * padX);

  let live = null;
  rangeDrag(svg, (x) => {
    const bp = Math.round(((x - padX) / (W - 2 * padX)) * L);
    return Math.max(0, Math.min(L, bp));
  }, opts.onRange, (start, end) => {
    if (!live) {
      live = el("rect", { y: top - 16, height: H - top + 8,
                          fill: "#2f6f4e", opacity: 0.12 }, svg);
    }
    live.setAttribute("x", X(start));
    live.setAttribute("width", Math.max(1, X(end) - X(start)));
  });

  if (opts.selection) {
    el("rect", { x: X(opts.selection.start), y: top - 16,
                 width: Math.max(1, X(opts.selection.end) - X(opts.selection.start)),
                 height: H - top + 8, fill: "#2f6f4e", opacity: 0.12 }, svg);
  }
  if (opts.amplicon) {
    const { start, end } = opts.amplicon;
    /* A product that crosses the origin ends before it starts; drawn as one
       line that is a bar across everything it does not cover. */
    const runs = end < start
      ? [[start - 1, L], [0, end]] : [[start - 1, end]];
    for (const [from, to] of runs) {
      el("line", { x1: X(from), y1: top - 10, x2: X(to), y2: top - 10,
                   stroke: "#2f6f4e", "stroke-width": 3.5,
                   "stroke-linecap": "round", opacity: 0.85 }, svg);
    }
  }

  el("line", { x1: padX, y1: top - 10, x2: W - padX, y2: top - 10,
               class: "backbone" }, svg);
  const step = niceStep(L);
  for (let bp = 0; bp <= L; bp += step) {
    el("line", { x1: X(bp), y1: top - 14, x2: X(bp), y2: top - 10, class: "tick" }, svg);
    const t = el("text", { x: X(bp), y: top - 18, class: "ticklbl",
                           "text-anchor": "middle" }, svg);
    t.textContent = rulerLabel(bp);
  }

  for (const f of features) {
    const y = top + rings.get(f) * rowH;
    const fill = colorOf(f);
    const g = el("g", {
      class: "feat-arc", "data-name": f.name, "data-i": features.indexOf(f),
      "aria-label": `${f.name}, ${f.type}, ${f.length} bp`,
    }, svg);
    el("title", {}, g).textContent =
      `${f.name} (${f.type}, ${f.start.toLocaleString()}\u2013${
        f.end.toLocaleString()})`;
    for (const [s, e] of spansOf(f, L)) {
      const x1 = X(s), x2 = Math.max(X(e), X(s) + 1.5);
      const head = Math.min(5, x2 - x1);
      const d = f.strand >= 0
        ? `M${x1},${y}L${x2 - head},${y}L${x2},${y + 5}L${x2 - head},${y + 10}L${x1},${y + 10}Z`
        : `M${x2},${y}L${x1 + head},${y}L${x1},${y + 5}L${x1 + head},${y + 10}L${x2},${y + 10}Z`;
      el("path", { d, fill, stroke: strokeOf(fill), "stroke-width": 0.7 }, g);
      if (x2 - x1 > 46) {
        /* As a style, not attributes: the stylesheet's .lbl rule outranks
           presentation attributes and would paint dark text on dark bars. */
        const t = el("text", { x: (x1 + x2) / 2, y: y + 8, class: "lbl",
                               "text-anchor": "middle",
                               style: `fill:${textColorOn(fill)};font-size:9px` }, g);
        t.textContent = f.name.length > 18 ? f.name.slice(0, 17) + "…" : f.name;
      }
    }
    g.addEventListener("click", () => opts.onSelect && opts.onSelect(f));
  }
  for (const band of opts.bands || []) {
    const spans = band.end >= band.start
      ? [[band.start - 1, band.end]] : [[band.start - 1, L], [0, band.end]];
    for (const [a, b] of spans) {
      el("rect", { x: X(a), y: top - 8, width: Math.max(1, X(b) - X(a)), height: 4,
                   fill: band.color }, svg);
    }
  }
  for (const c of cuts) {
    const x = X(c.cut - 1);
    const tick = el("line", { x1: x, y1: top - 14, x2: x, y2: H - 6,
                              class: "cut" }, svg);
    if (isDimmed(opts, c)) tick.classList.add("faint");
    if (isArmed(opts, c)) tick.classList.add("armed");
    if (opts.onCut) {
      const hit = el("line", { x1: x, y1: top - 16, x2: x, y2: H - 6,
                               class: "cut-hit" }, svg);
      el("title", {}, hit).textContent = cutTitle(c, isArmed(opts, c));
      hit.addEventListener("click", () => opts.onCut(c));
    }
  }
  return svg;
}
