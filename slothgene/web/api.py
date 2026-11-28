"""JSON API consumed by the browser.

Coordinates on the wire are **1-based inclusive**, matching what a biologist
reads in SnapGene and GenBank; the conversion from the internal 0-based
half-open representation happens here and nowhere else.
"""

from __future__ import annotations

from typing import List, Optional

from fastapi import APIRouter, HTTPException, Query, Request
from pydantic import BaseModel

from ..annotate.db import FeatureDB
from ..annotate.harvest import harvest_file
from ..annotate.matcher import TIER_DNA, TIER_FUZZY, TIER_PROTEIN, annotate
from ..align.circular import align_circular
from ..align.reads import align_read, coverage
from ..align.track import build_tracks, pack_rows
from ..align.variants import call_variants, summarise
from ..assembly.gibson import gibson
from ..assembly.goldengate import golden_gate
from ..assembly.ligation import Part, ligate
from ..design import tm as thermo
from ..design.pcr import find_binding_sites, pcr
from ..design.primer import pick_primers
from ..enzymes import gel as gelmod
from ..enzymes import queries
from ..enzymes.digest import digest
from ..seq.feature import Feature
from ..seq.record import Primer
from ..seq.record import Record

router = APIRouter()


def _workspace(request: Request):
    return request.app.state.workspace


# -- serialisation ---------------------------------------------------------

def feature_json(f: Feature, length: int) -> dict:
    start, end = f.span
    return {
        "name": f.name,
        "type": f.type,
        "strand": f.strand,
        "color": f.color,
        "length": len(f),
        "wraps": f.wraps,
        "detection": f.detection,
        "start": start + 1,                 # 1-based inclusive for display
        "end": end,
        "segments": [
            {"start": s.start + 1, "end": s.end, "color": s.color,
             "translated": s.translated}
            for s in f.segments
        ],
        "qualifiers": {
            k: v for k, v in f.qualifiers.items()
            if isinstance(v, (str, int, float)) and k != "translation"
        },
        "translation": f.qualifiers.get("translation"),
    }


def record_json(record: Record, doc_id: str) -> dict:
    return {
        "doc_id": doc_id,
        "name": record.name,
        "length": len(record),
        "circular": record.circular,
        "gc": round(record.gc, 4),
        "description": record.description,
        "dam": bool(record.annotations.get("dam", False)),
        "dcm": bool(record.annotations.get("dcm", False)),
        "feature_count": len(record.features),
        "primer_count": len(record.primers),
        "annotations": {
            k: v for k, v in record.annotations.items()
            if isinstance(v, (str, int, float, bool))
        },
    }


# -- workspace -------------------------------------------------------------

@router.get("/workspace")
def get_workspace(request: Request):
    ws = _workspace(request)
    return {"root": str(ws.root), "files": ws.tree()}


class OpenRequest(BaseModel):
    path: str
    circular: Optional[bool] = None


@router.post("/open")
def open_document(request: Request, body: OpenRequest):
    doc = _workspace(request).open(body.path, circular=body.circular)
    return record_json(doc.record, doc.doc_id)


@router.get("/doc/{doc_id:path}/features")
def get_features(request: Request, doc_id: str):
    doc = _workspace(request).get(doc_id)
    n = len(doc.record)
    return {
        "features": [feature_json(f, n) for f in doc.record.sorted_features()],
        "primers": [
            {"name": p.name, "sequence": p.sequence, "length": len(p),
             "description": p.description}
            for p in doc.record.primers
        ],
    }


@router.get("/doc/{doc_id:path}/sequence")
def get_sequence(
    request: Request, doc_id: str,
    start: int = Query(1, ge=1), end: Optional[int] = None,
):
    """A window of the forward strand, 1-based inclusive."""
    doc = _workspace(request).get(doc_id)
    seq = doc.record.sequence
    end = min(end or len(seq), len(seq))
    if end < start:
        raise HTTPException(400, "end must not precede start")
    return {"start": start, "end": end, "sequence": seq[start - 1 : end]}


# -- digest ----------------------------------------------------------------

class DigestRequest(BaseModel):
    doc_id: str
    enzymes: List[str]
    respect_methylation: bool = True
    agarose_pct: float = 1.0


@router.post("/digest")
def run_digest(request: Request, body: DigestRequest):
    doc = _workspace(request).get(body.doc_id)
    try:
        result = digest(
            doc.record, body.enzymes,
            respect_methylation=body.respect_methylation,
        )
    except KeyError as exc:
        raise HTTPException(400, str(exc))

    n = len(doc.record)
    fragments = []
    for f in result.fragments:
        lk, ls = f.seq.left_end()
        rk, rs = f.seq.right_end()
        fragments.append({
            "length": len(f),
            "start": f.start + 1,
            "end": f.end,
            "wraps": f.wraps_origin,
            "circular": f.is_circular,
            "left": {"kind": lk, "bases": ls,
                     "enzyme": f.left_cut.enzyme.name if f.left_cut else None},
            "right": {"kind": rk, "bases": rs,
                      "enzyme": f.right_cut.enzyme.name if f.right_cut else None},
            "features": [x.name for x in f.features],
        })
    fragments.sort(key=lambda d: -d["length"])

    bands = gelmod.lane(
        [f["length"] for f in fragments], agarose_pct=body.agarose_pct
    )
    return {
        "enzymes": [e.name for e in result.enzymes],
        "sites": [
            {"enzyme": s.enzyme.name, "position": s.site_start + 1,
             "strand": s.site_strand, "cut": s.watson_cut % n + 1,
             "overhang_type": s.overhang_type,
             "overhang": s.overhang(doc.record.sequence)}
            for s in result.sites
        ],
        "blocked": [
            {"enzyme": s.enzyme.name, "position": s.site_start + 1,
             "methylase": v.methylase, "reason": v.explanation}
            for s, v in result.blocked
        ],
        "fragments": fragments,
        "gel": {
            "bands": [
                {"bp": b.bp, "mobility": b.mobility, "intensity": b.intensity,
                 "label": b.label, "resolved": b.resolved, "note": b.note}
                for b in bands
            ],
            "ladder": [
                {"bp": b.bp, "mobility": b.mobility, "label": b.label}
                for b in gelmod.ladder("1kb_plus", agarose_pct=body.agarose_pct)
            ],
        },
    }


@router.get("/doc/{doc_id:path}/cutters")
def get_cutters(
    request: Request, doc_id: str,
    max_sites: int = Query(2, ge=0, le=20),
):
    """Enzymes grouped by how often they cut -- the usual planning question."""
    doc = _workspace(request).get(doc_id)
    reports = queries.site_map(doc.record)
    grouped: dict = {}
    for report in reports.values():
        if report.n > max_sites:
            continue
        grouped.setdefault(report.n, []).append({
            "enzyme": report.enzyme.name,
            "site": report.enzyme.site,
            "positions": report.positions,
            "overhang": report.enzyme.overhang_type,
            "blocked": len(report.blocked),
        })
    for bucket in grouped.values():
        bucket.sort(key=lambda d: d["enzyme"])
    return {"by_count": {str(k): v for k, v in sorted(grouped.items())}}


# -- annotation ------------------------------------------------------------

def _db(request: Request) -> FeatureDB:
    """One database handle per process, opened lazily."""
    existing = getattr(request.app.state, "feature_db", None)
    if existing is None:
        existing = FeatureDB()
        request.app.state.feature_db = existing
    return existing


@router.get("/db/stats")
def db_stats(request: Request):
    return _db(request).stats()


@router.get("/db/search")
def db_search(request: Request, q: str = Query(..., min_length=2)):
    return {
        "entries": [
            {"name": e.name, "type": e.ftype, "length": e.length,
             "pack": e.pack, "accession": e.accession}
            for e in _db(request).search(q)
        ]
    }


class AnnotateRequest(BaseModel):
    doc_id: str
    fuzzy: bool = True
    min_identity: float = 0.90


@router.post("/annotate")
def run_annotate(request: Request, body: AnnotateRequest):
    """Match a document against the feature library."""
    doc = _workspace(request).get(body.doc_id)
    db = _db(request)
    tiers = [TIER_DNA, TIER_PROTEIN] + ([TIER_FUZZY] if body.fuzzy else [])
    found = annotate(
        doc.record, db, tiers=tiers, min_identity=body.min_identity
    )
    n = len(doc.record)
    existing = {(f.name, f.span) for f in doc.record.features}

    payload = []
    for f in found:
        item = feature_json(f, n)
        item["tier"] = (f.detection or "").split(":")[-1]
        item["identity"] = f.identity
        item["pack"] = f.source
        item["is_new"] = (f.name, f.span) not in existing
        payload.append(item)

    by_tier: dict = {}
    for item in payload:
        by_tier[item["tier"]] = by_tier.get(item["tier"], 0) + 1
    return {
        "features": payload,
        "by_tier": by_tier,
        "new_count": sum(1 for p in payload if p["is_new"]),
        "db": db.stats(),
    }


class HarvestRequest(BaseModel):
    doc_id: str


@router.post("/db/harvest")
def run_harvest(request: Request, body: HarvestRequest):
    """Teach the library the features of the open document."""
    doc = _workspace(request).get(body.doc_id)
    added, message = harvest_file(_db(request), doc.path)
    merged = _db(request).consolidate()
    return {"added": added, "message": message,
            "merged": [{"kept": k, "dropped": d} for k, d in merged],
            "db": _db(request).stats()}


# -- PCR and primer design -------------------------------------------------

def _site_json(site) -> dict:
    return {
        "primer": site.primer.name,
        "strand": site.strand,
        "start": site.anneal_start + 1,
        "end": site.anneal_end,
        "annealed": site.annealed,
        "tail": site.tail,
        "tm": round(site.tm, 1),
        "mismatches": site.mismatches,
    }


class PCRRequest(BaseModel):
    doc_id: str
    forward: str
    reverse: str
    max_product: Optional[int] = None


@router.post("/pcr")
def run_pcr(request: Request, body: PCRRequest):
    """Simulate a PCR against the open document."""
    doc = _workspace(request).get(body.doc_id)
    fwd = body.forward.strip().upper()
    rev = body.reverse.strip().upper()
    if not fwd or not rev:
        raise HTTPException(400, "two primer sequences are required")
    result = pcr(doc.record, fwd, rev, max_product=body.max_product)
    return {
        "products": [
            {
                "length": len(p),
                "spans_origin": p.spans_origin,
                "features": [f.name for f in p.features][:8],
                "start": p.forward.anneal_start + 1,
                "end": p.reverse.anneal_end,
                "sequence_head": p.sequence[:60],
            }
            for p in result.products
        ],
        "forward_sites": [_site_json(s) for s in result.forward_sites],
        "reverse_sites": [_site_json(s) for s in result.reverse_sites],
        "warnings": result.warnings,
        "forward_tm": round(thermo.tm(fwd), 1),
        "reverse_tm": round(thermo.tm(rev), 1),
    }


class DesignRequest(BaseModel):
    doc_id: str
    start: int                      # 1-based inclusive, as displayed
    end: int
    min_product: int = 200
    max_product: int = 1500
    tm_target: float = 60.0
    count: int = 4


@router.post("/primers/design")
def design(request: Request, body: DesignRequest):
    """Design primer pairs spanning a region of the open document."""
    doc = _workspace(request).get(body.doc_id)
    try:
        pairs = pick_primers(
            doc.record, body.start - 1, body.end,
            product_range=(body.min_product, body.max_product),
            tm_target=body.tm_target, n=body.count,
        )
    except RuntimeError as exc:
        raise HTTPException(503, str(exc))
    return {
        "pairs": [
            {
                "product_size": pair.product_size,
                "tm_difference": round(pair.tm_difference, 1),
                "warnings": pair.warnings,
                "forward": {
                    "name": pair.forward.name, "sequence": pair.forward.sequence,
                    "tm": round(pair.forward.tm, 1), "gc": round(pair.forward.gc, 3),
                    "start": pair.forward.start + 1, "end": pair.forward.end,
                    "sites": pair.forward.binding_sites,
                    "hairpin_dg": round(pair.forward.hairpin_dg, 2),
                },
                "reverse": {
                    "name": pair.reverse.name, "sequence": pair.reverse.sequence,
                    "tm": round(pair.reverse.tm, 1), "gc": round(pair.reverse.gc, 3),
                    "start": pair.reverse.start + 1, "end": pair.reverse.end,
                    "sites": pair.reverse.binding_sites,
                    "hairpin_dg": round(pair.reverse.hairpin_dg, 2),
                },
            }
            for pair in pairs
        ]
    }


# -- sequencing alignment --------------------------------------------------

READ_SUFFIXES = {".fasta", ".fa", ".fq", ".fastq", ".ab1", ".seq"}


@router.get("/sequencing")
def list_sequencing(request: Request):
    """Sequencing results in the workspace, grouped by the folder they came in."""
    ws = _workspace(request)
    groups: dict = {}
    for item in ws.tree():
        if "." + item["format"] not in READ_SUFFIXES:
            continue
        groups.setdefault(item["folder"] or ".", []).append(item["path"])
    return {
        "groups": [
            {"folder": folder, "files": sorted(paths), "count": len(paths)}
            for folder, paths in sorted(groups.items())
        ]
    }


class AlignRequest(BaseModel):
    doc_id: str                 # the reference design
    paths: List[str]            # sequencing results to compare against it


@router.post("/align")
def run_align(request: Request, body: AlignRequest):
    """Compare sequencing results against the open design."""
    ws = _workspace(request)
    doc = ws.get(body.doc_id)
    record = doc.record
    results = []

    for relative in body.paths[:24]:
        path = ws.resolve(relative)
        suffix = path.suffix.lower()
        try:
            if suffix in (".fasta", ".fa"):
                from ..io.fasta import read_reads
                entries = read_reads(path)
            elif suffix in (".fq", ".fastq"):
                from ..io.fasta import read_reads
                entries = read_reads(path)
            else:
                from ..io import ab1
                entries = [ab1.read(path)]
        except Exception as exc:
            results.append({"file": relative, "error": str(exc)})
            continue

        # Format, not length, decides what this file is. A sequencing vendor
        # ships one whole-plasmid assembly per FASTA, so a single-entry FASTA
        # is an assembly even when it is far shorter than the reference --
        # which is exactly the case worth catching, since a clone that lost
        # three quarters of the plasmid still arrives as a single contig.
        # .ab1 traces are always reads.
        assembly = suffix in (".fasta", ".fa") and len(entries) == 1
        if assembly:
            alignment = align_circular(record.sequence, entries[0].sequence)
            variants = call_variants(alignment, reference_record=record)
            verdict = summarise(alignment, variants, reference_record=record)
            results.append({
                "file": relative,
                "name": entries[0].name,
                "length": len(entries[0]),
                "mode": "assembly",
                "status": verdict.status,
                "identity": round(verdict.identity, 6),
                "headline": verdict.headline,
                "notes": verdict.notes,
                "missing_bp": verdict.missing_bp,
                "strand": alignment.placement.strand,
                "offset": alignment.placement.offset,
                "differences": [
                    {
                        "text": cluster.describe(),
                        "start": cluster.start,
                        "end": cluster.end,
                        "frameshift": cluster.frameshifting,
                        "artifact": cluster.all_artifacts,
                    }
                    for cluster in (verdict.clusters
                                    if verdict.status != "structural" else [])
                ],
            })
        else:
            alignments = [align_read(r, record.sequence, circular=record.circular)
                          for r in entries]
            report = coverage(alignments, record)
            results.append({
                "file": relative,
                "name": path.stem,
                "mode": "reads",
                "status": "reads",
                "reads": len(entries),
                "placed": report.placed,
                "mean_depth": round(report.mean_depth, 2),
                "uncovered_bp": report.uncovered_bp,
                "gaps": [
                    {"start": g.start, "end": g.end, "features": g.features[:4]}
                    for g in report.gaps[:8]
                ],
                "uncovered_junctions": [
                    {"left": j.left, "right": j.right, "position": j.position}
                    for j in report.uncovered_junctions[:8]
                ],
            })
    return {"reference": record.name, "results": results}


# -- assembly --------------------------------------------------------------

class AssembleRequest(BaseModel):
    doc_id: str
    method: str = "ligation"            # ligation | gibson | golden_gate
    enzymes: List[str] = []
    paths: List[str] = []               # other designs to assemble with
    min_homology: int = 25
    dephosphorylate: bool = False       # CIP-treat the first fragment


def _product_json(product) -> dict:
    return {
        "length": len(product),
        "circular": product.circular,
        "layout": product.layout,
        "transforms": product.transforms,
        "junctions": [
            {
                "upstream": j.upstream, "downstream": j.downstream,
                "overhang": f"{j.end.kind}{j.end.bases}",
                "seal": j.seal.value,
                "regenerated": j.regenerated,
            }
            for j in product.junctions
        ],
        "features": sorted({f.name for f in product.features})[:10],
    }


@router.post("/assemble")
def run_assembly(request: Request, body: AssembleRequest):
    """Plan a ligation, Gibson or Golden Gate assembly."""
    ws = _workspace(request)
    doc = ws.get(body.doc_id)

    if body.method == "ligation":
        if not body.enzymes:
            raise HTTPException(400, "ligation needs at least one enzyme")
        try:
            cut = digest(doc.record, body.enzymes, respect_methylation=True)
        except KeyError as exc:
            raise HTTPException(400, str(exc))
        fragments = [f for f in cut.fragments if not f.is_circular]
        if not fragments:
            return {"products": [], "warnings": [
                "nothing was cut, so there is nothing to ligate"
            ], "fragments": []}
        parts = [
            Part(
                name=f"{len(f):,} bp",
                seq=f.seq, features=f.features,
                phosphate_5=False if (body.dephosphorylate and i == 0) else True,
                origin=f.left_cut.enzyme.name if f.left_cut else "",
            )
            for i, f in enumerate(sorted(fragments, key=len, reverse=True))
        ]
        result = ligate(parts)
        return {
            "method": "ligation",
            "fragments": [{"name": p.name, "length": len(p),
                           "left": f"{p.left.kind}{p.left.bases}",
                           "right": f"{p.right.kind}{p.right.bases}"} for p in parts],
            "products": [_product_json(p) for p in result.products[:12]],
            "warnings": result.warnings,
            "risks": [],
        }

    records = [doc.record] + [
        registry_read(ws, path) for path in body.paths[:6]
    ]
    parts = [Part.from_record(r) for r in records]

    if body.method == "gibson":
        result = gibson(parts, min_homology=body.min_homology)
        return {
            "method": "gibson",
            "fragments": [{"name": p.name, "length": len(p)} for p in parts],
            "products": [_product_json(p) for p in result.circular[:12]],
            "warnings": result.warnings,
            "risks": [{"kind": r.kind, "detail": r.detail} for r in result.risks[:8]],
            "overlaps": [
                {"upstream": o.upstream, "downstream": o.downstream,
                 "length": o.length, "tm": round(o.tm, 1)}
                for o in result.overlaps
            ],
        }

    if body.method == "golden_gate":
        enzyme = body.enzymes[0] if body.enzymes else "BsaI"
        try:
            result = golden_gate(records, enzyme)
        except (ValueError, KeyError) as exc:
            raise HTTPException(400, str(exc))
        return {
            "method": "golden_gate",
            "fragments": [{"name": p.name, "length": len(p),
                           "left": f"{p.left.kind}{p.left.bases}",
                           "right": f"{p.right.kind}{p.right.bases}"}
                          for p in result.fragments],
            "products": [_product_json(p) for p in result.circular[:12]],
            "warnings": result.warnings,
            "risks": [
                {"kind": "internal_site",
                 "detail": f"{name} has {len(sites)} internal {enzyme} sites"}
                for name, sites in result.internal_sites.items()
            ],
        }

    raise HTTPException(400, f"unknown method {body.method!r}")


def registry_read(ws, path: str):
    from ..io import registry as _registry
    return _registry.read(ws.resolve(path))


# -- read tracks and chromatograms ----------------------------------------

TRACE_SUFFIXES = {".ab1"}


class ReadsRequest(BaseModel):
    doc_id: str
    paths: List[str]
    trim: bool = True


@router.post("/reads")
def load_reads(request: Request, body: ReadsRequest):
    """Align reads and project them onto reference coordinates for display."""
    ws = _workspace(request)
    doc = ws.get(body.doc_id)
    record = doc.record

    entries = []
    sources = {}
    for relative in body.paths[:16]:
        path = ws.resolve(relative)
        try:
            if path.suffix.lower() in TRACE_SUFFIXES:
                from ..io import ab1
                loaded = [ab1.read(path)]
            else:
                from ..io.fasta import read_reads
                loaded = read_reads(path)
        except Exception as exc:
            sources[relative] = str(exc)
            continue
        for item in loaded:
            entries.append(item)
            sources[item.name] = relative

    alignments = [
        align_read(r, record.sequence, circular=record.circular, trim=body.trim)
        for r in entries
    ]
    tracks = build_tracks(alignments, record.sequence, circular=record.circular)
    rows = pack_rows(tracks, len(record))
    row_of = {index: row for row, members in enumerate(rows) for index in members}

    unplaced = [
        {"name": a.read.name, "reason": a.note or "could not be placed"}
        for a in alignments if not a.placed
    ]

    return {
        "reference": record.name,
        "length": len(record),
        "rows": len(rows),
        "tracks": [
            {
                "name": t.name,
                "source": sources.get(t.name, ""),
                "row": row_of.get(index, 0),
                "strand": t.strand,
                "start": t.start + 1,
                "end": t.end,
                "bases": t.bases,
                "mismatches": [m + 1 for m in t.mismatches],
                "insertions": {str(k + 1): v for k, v in t.insertions.items()},
                "identity": round(t.identity, 6),
                "length": len(t.bases),
                "has_trace": sources.get(t.name, "").lower().endswith(".ab1"),
            }
            for index, t in enumerate(tracks)
        ],
        "unplaced": unplaced,
    }


@router.get("/trace")
def chromatogram(
    request: Request,
    doc_id: str,
    path: str,
    start: int = Query(..., ge=1),
    end: int = Query(..., ge=1),
    max_bases: int = Query(120, ge=10, le=400),
):
    """Chromatogram samples for a window of reference positions.

    The read is re-aligned on demand rather than cached: it costs a few
    milliseconds and keeps the endpoint stateless, which matters more here
    than the saving would.
    """
    ws = _workspace(request)
    doc = ws.get(doc_id)
    file_path = ws.resolve(path)
    if file_path.suffix.lower() not in TRACE_SUFFIXES:
        raise HTTPException(400, "only .ab1 files carry chromatogram data")

    from ..io import ab1
    read = ab1.read(file_path)
    channels = ab1.traces(file_path)
    if not channels or "_peaks" not in channels:
        raise HTTPException(404, "this file carries no trace data")

    alignment = align_read(read, doc.record.sequence, circular=doc.record.circular)
    if not alignment.placed:
        raise HTTPException(422, alignment.note or "read could not be placed")
    track = build_tracks([alignment], doc.record.sequence)[0]

    # Reference column -> index into the read's own base calls.
    offset = track.start
    window_start = max(start - 1, offset)
    window_end = min(end, track.end)
    if window_end <= window_start:
        raise HTTPException(404, "that window is outside this read")
    if window_end - window_start > max_bases:
        window_end = window_start + max_bases

    read_index = 0
    for column in range(offset, window_start):
        if track.bases[column - offset] != "-":
            read_index += 1
    low, high = alignment.trimmed
    flip = alignment.strand < 0
    total = len(read.sequence)

    peaks = channels["_peaks"]
    bases = []
    for column in range(window_start, window_end):
        base = track.bases[column - offset]
        if base == "-":
            bases.append({"ref": column + 1, "base": "-", "peak": None})
            continue
        absolute = low + read_index
        if flip:
            absolute = total - 1 - (low + read_index)
        peak = peaks[absolute] if 0 <= absolute < len(peaks) else None
        bases.append({
            "ref": column + 1, "base": base, "peak": peak,
            "quality": read.quality[absolute]
            if read.quality and 0 <= absolute < len(read.quality) else None,
        })
        read_index += 1

    located = [b["peak"] for b in bases if b["peak"] is not None]
    if not located:
        raise HTTPException(404, "no trace samples cover that window")
    lo, hi = min(located), max(located)
    pad = 6
    lo, hi = max(0, lo - pad), hi + pad

    traces = {}
    for base, samples in channels.items():
        if base == "_peaks":
            continue
        traces[base] = [int(v) for v in samples[lo:hi]]

    return {
        "name": read.name,
        "strand": alignment.strand,
        "reversed": flip,
        "sample_start": lo,
        "bases": bases,
        "traces": traces,
        "max": max((max(v) if v else 0) for v in traces.values()) or 1,
    }


# -- primers held on the design -------------------------------------------

PRIMER_COLOR = "#a020f0"        # the colour SnapGene uses for primer_bind


class AddPrimerRequest(BaseModel):
    doc_id: str
    start: int                  # 1-based inclusive, as displayed
    end: int
    strand: int = 1
    name: Optional[str] = None


@router.post("/primers/add")
def add_primer(request: Request, body: AddPrimerRequest):
    """Turn a stretch of the sequence into a named primer on the design.

    The oligo is stored on the record *and* annotated as a ``primer_bind``
    feature, so it shows up on the map and in the sequence view exactly like
    the primers a SnapGene file already carries.
    """
    doc = _workspace(request).get(body.doc_id)
    record = doc.record
    n = len(record)
    start = body.start - 1
    end = body.end
    if not (0 <= start < n) or not (0 < end <= n) or end - start < 8:
        raise HTTPException(400, "select at least 8 bases")

    sequence = record.subsequence(start, end)
    if body.strand < 0:
        from ..seq.coords import reverse_complement
        sequence = reverse_complement(sequence)

    existing = {p.name for p in record.primers}
    base = body.name or f"{record.name[:16]}_{'F' if body.strand > 0 else 'R'}"
    name = base
    suffix = 1
    while name in existing:
        suffix += 1
        name = f"{base}{suffix}"

    primer = Primer(
        name=name, sequence=sequence,
        description=f"added in slothgene from {body.start}-{body.end}",
    )
    record.primers.append(primer)

    feature = Feature.from_span(
        name, start, end, n, type="primer_bind",
        strand=1 if body.strand > 0 else -1, color=PRIMER_COLOR,
    )
    feature.qualifiers["note"] = primer.description
    record.features.append(feature)

    return {
        "primer": {
            "name": primer.name, "sequence": primer.sequence,
            "length": len(primer), "strand": body.strand,
            "tm": round(thermo.tm(primer.sequence), 1),
            "gc": round(thermo.gc_content(primer.sequence), 3),
        },
        "feature": feature_json(feature, n),
        "primer_count": len(record.primers),
        "dirty": True,
    }


class DeletePrimerRequest(BaseModel):
    doc_id: str
    name: str


@router.post("/primers/remove")
def remove_primer(request: Request, body: DeletePrimerRequest):
    doc = _workspace(request).get(body.doc_id)
    record = doc.record
    record.primers = [p for p in record.primers if p.name != body.name]
    record.features = [
        f for f in record.features
        if not (f.name == body.name and f.type == "primer_bind")
    ]
    return {"primer_count": len(record.primers)}


class SaveRequest(BaseModel):
    doc_id: str


@router.post("/doc/save")
def save_document(request: Request, body: SaveRequest):
    """Write the edited record beside the original, never over it.

    Writing GenBank rather than back into the ``.dna`` is deliberate: the
    original file is the user's, slothgene's `.dna` writer is
    reverse-engineered, and a sidecar costs nothing.
    """
    ws = _workspace(request)
    doc = ws.get(body.doc_id)
    target = doc.path.with_suffix("").with_name(doc.path.stem + ".slothgene.gb")
    try:
        target.relative_to(ws.root)
    except ValueError:
        raise HTTPException(403, "refusing to write outside the workspace")
    from ..io import genbank
    genbank.write(doc.record, target)
    return {"path": str(target.relative_to(ws.root)), "primers": len(doc.record.primers)}
