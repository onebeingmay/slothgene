"""JSON API consumed by the browser.

Coordinates on the wire are **1-based inclusive**, matching what a biologist
reads in SnapGene and GenBank; the conversion from the internal 0-based
half-open representation happens here and nowhere else.
"""

from __future__ import annotations

import re
import time
from pathlib import Path

from typing import List, Optional

from fastapi import APIRouter, HTTPException, Query, Request
from pydantic import BaseModel

from ..annotate.db import FeatureDB
from ..annotate.harvest import harvest_file
from ..annotate.matcher import TIER_DNA, TIER_FUZZY, TIER_PROTEIN, annotate
from ..align.circular import align_circular
from ..align.reads import align_read, coverage, variants_from_reads
from ..align.track import build_tracks, pack_rows
from ..align.variants import call_variants, summarise
from ..assembly.gibson import MIN_HOMOLOGY, gibson
from ..assembly.goldengate import golden_gate
from ..assembly.ligation import Part, ligate
from ..design import tm as thermo
from ..design.pcr import find_binding_sites, pcr
from ..design.primer import pick_primers
from ..enzymes import gel as gelmod
from ..enzymes import queries
from ..enzymes.digest import digest
from ..seq import coords
from ..seq.coords import reverse_complement
from ..seq.feature import Feature
from ..seq.record import Primer
from ..seq.record import Record
from .server import (
    HISTORY_TAG, MARKS_TAG, NOTES_BEGIN, NOTES_END, OLIGO_TAG, PRIMER_TAG,
    _mark_text, _oligo_text, parent_line,
)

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


def fragment_json(f) -> dict:
    """One piece of a digest, with the ends that decide what it can join.

    ``bases`` are the protruding bases as they read on their own strand, which
    is what you would write down; ``key`` is the same end in the top-strand
    frame, where two ends that anneal come out identical.  Comparing the bases
    instead would call every non-palindromic overhang a mismatch.
    """
    from ..assembly.ends import left_end, right_end

    lk, ls = f.seq.left_end()
    rk, rs = f.seq.right_end()
    left_key, right_key = left_end(f.seq), right_end(f.seq)
    return {
        "length": len(f),
        "start": f.start + 1,
        "end": f.end,
        "wraps": f.wraps_origin,
        "circular": f.is_circular,
        "left": {"kind": lk, "bases": ls,
                 "key": f"{left_key.kind}{left_key.bases}",
                 "enzyme": f.left_cut.enzyme.name if f.left_cut else None},
        "right": {"kind": rk, "bases": rs,
                  "key": f"{right_key.kind}{right_key.bases}",
                  "enzyme": f.right_cut.enzyme.name if f.right_cut else None},
        "features": [x.name for x in f.features],
    }


def primer_json(primer, record: Record) -> dict:
    """A stored oligo with the places it anneals, for drawing on the sequence.

    A primer carries no coordinates of its own -- it is an oligo, not an
    annotation -- so where it sits has to be worked out from the template,
    the same way the bench does it.
    """
    from ..design.pcr import find_binding_sites

    sequence = (primer.sequence or "").upper()
    gc = ((sequence.count("G") + sequence.count("C")) / len(sequence)
          if sequence else 0.0)
    try:
        sites = find_binding_sites(primer, record.sequence,
                                   circular=record.circular)
    except Exception:
        sites = []
    return {
        "name": primer.name,
        "sequence": primer.sequence,
        "length": len(primer),
        "description": primer.description,
        "gc": round(gc, 3),
        "sites": [
            {
                "start": s.anneal_start + 1,
                # A site across the origin counts past the end; report it as
                # the wrapping span it is.
                "end": (s.anneal_end - 1) % len(record) + 1,
                "strand": s.strand,
                "tm": round(s.tm, 1),
                "annealed": s.annealed,
                "mismatches": len(s.mismatches),
                "tail": s.tail,
            }
            for s in sorted(sites, key=lambda s: (len(s.mismatches), -s.tm))[:6]
        ],
    }


def record_json(record: Record, doc_id: str) -> dict:
    return {
        "doc_id": doc_id,
        "path": record.path,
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
        "primers": [primer_json(p, doc.record) for p in doc.record.primers],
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


def _cut_marks(result, n: int) -> List[dict]:
    """Where a digest cut, for the history's mini-map."""
    return [{"start": s.watson_cut % n + 1, "end": s.watson_cut % n + 1,
             "label": s.enzyme.name} for s in result.sites]


@router.get("/enzymes")
def list_enzymes():
    """Every enzyme name we can cut with, for the browser to suggest from."""
    from ..enzymes.enzyme import load_enzymes
    return {"names": sorted(load_enzymes())}


@router.get("/enzymes/check")
def check_enzymes(names: str = Query("")):
    """Which of these would be refused -- asked here because the lookup
    tolerates aliases and tube-label spellings the name list does not show."""
    from ..enzymes.enzyme import get
    unknown = []
    for name in filter(None, re.split(r"[\s,;]+", names)):
        try:
            get(name)
        except KeyError:
            unknown.append(name)
    return {"unknown": unknown}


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

    doc.note(
        f"cut with {', '.join(e.name for e in result.enzymes)}",
        f"{len(result.fragments)} fragment(s): "
        + ", ".join(f"{size:,} bp" for size in result.lengths[:6])
        + (f"; {len(result.blocked)} site(s) blocked by methylation"
           if result.blocked else ""),
        marks=_cut_marks(result, len(doc.record)),
    )

    n = len(doc.record)
    fragments = [fragment_json(f) for f in result.fragments]
    fragments.sort(key=lambda d: -d["length"])

    bands = gelmod.lane(
        [f["length"] for f in fragments], agarose_pct=body.agarose_pct
    )
    return {
        "enzymes": [e.name for e in result.enzymes],
        "sites": [
            {"enzyme": s.enzyme.name, "position": s.site_start + 1,
             "strand": s.site_strand, "cut": s.watson_cut % n + 1,
             # The other strand breaks somewhere else, which is the overhang.
             "crick": s.crick_cut % n + 1,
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


#: When this process imported its code.  Python reads a module once, so a
#: server left running is still executing whatever was on disk when it
#: started -- however many times the browser is reloaded.
_STARTED = time.time()


@router.get("/version")
def app_version():
    """What the browser is running, and whether this process is current.

    Two different kinds of stale, which look identical from the outside and
    have different cures.  The page can be old, and a reload fixes it.  Or
    the *server* can be old -- its Python was read at startup -- and then no
    amount of reloading helps, because the new field the page is sending is
    being dropped before anything sees it.
    """
    import hashlib
    from pathlib import Path as _Path

    static = _Path(__file__).parent / "static"
    stamp = hashlib.sha256()
    for name in sorted(p.name for p in static.iterdir() if p.is_file()):
        stat = (static / name).stat()
        stamp.update(f"{name}:{stat.st_mtime_ns}:{stat.st_size}".encode())

    package = _Path(__file__).parent.parent
    newest = max((p.stat().st_mtime for p in package.rglob("*.py")), default=0.0)
    return {
        "static": stamp.hexdigest()[:16],
        # A source file newer than this process means the code on disk is not
        # the code answering you.
        "server_stale": newest > _STARTED,
        "started": _STARTED,
    }


class DeleteFileRequest(BaseModel):
    path: str


@router.post("/file/delete")
def delete_file(request: Request, body: DeleteFileRequest):
    """Remove one file from the workspace.

    There is no undo: the file is gone from disk, not moved aside.  The
    client says so before asking for this, and the checks here are the ones
    that cannot be left to it -- that the path is inside the workspace, and
    that it is a file rather than a folder full of them.
    """
    ws = _workspace(request)
    target = ws.resolve(body.path)          # 404s, and refuses to escape
    if target.is_dir():
        raise HTTPException(400, f"{body.path} is a folder, not a file")
    try:
        target.unlink()
    except OSError as exc:
        raise HTTPException(403, f"cannot delete {target.name}: "
                                 f"{exc.strerror or exc}")
    # Anything held open for it is now a copy of a file that is not there.
    for key in [k for k, d in list(ws._cache.items()) if d.path == target]:
        ws._cache.pop(key, None)
    return {"deleted": body.path}


@router.get("/doc/{doc_id:path}/cutters")
def get_cutters(
    request: Request, doc_id: str,
    max_sites: int = Query(2, ge=0, le=20),
):
    """Enzymes grouped by how often they cut -- the usual planning question."""
    doc = _workspace(request).get(doc_id)
    n = len(doc.record)
    reports = queries.site_map(doc.record)
    grouped: dict = {}
    for report in reports.values():
        if report.n > max_sites:
            continue
        ordered = sorted(report.sites, key=lambda s: s.watson_cut)
        grouped.setdefault(report.n, []).append({
            "enzyme": report.enzyme.name,
            "site": report.enzyme.site,
            "positions": report.positions,
            # Where each strand is actually severed, which is what a map
            # draws.  A Type IIS enzyme cuts well away from the site it reads,
            # and the two strands break in different places.
            "cuts": [s.watson_cut % n + 1 for s in ordered],
            "cricks": [s.crick_cut % n + 1 for s in ordered],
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
    doc.note("annotated against the library",
             f"{len(found)} match(es){' including fuzzy' if body.fuzzy else ''}")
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

def _site_json(site, length: int) -> dict:
    return {
        "primer": site.primer.name,
        "strand": site.strand,
        "start": site.anneal_start + 1,
        # A primer across the origin anneals past the end; report the span
        # it actually occupies, as everything downstream expects.
        "end": (site.anneal_end - 1) % length + 1,
        "annealed": site.annealed,
        "tail": site.tail,
        "tm": round(site.tm, 1),
        "mismatches": site.mismatches,
    }


#: 5'-...-3' marks, spaces between blocks of ten: how primers are written down.
_PRIMER_EDGES = re.compile(r"^5['’]?\s*-|-\s*3['’]?$", re.IGNORECASE)


def _primer_sequence(text: str, label: str) -> str:
    """Clean a pasted primer, or say which one is not DNA."""
    cleaned = re.sub(r"\s+", "", _PRIMER_EDGES.sub("", (text or "").strip())).upper()
    if not cleaned:
        raise HTTPException(400, f"no {label} given")
    if set(cleaned) - set("ACGT"):
        raise HTTPException(
            400, f"the {label} must be plain A/C/G/T; "
                 f"melting point and binding searches cannot use ambiguity codes")
    return cleaned


class PCRRequest(BaseModel):
    doc_id: str
    forward: str
    reverse: str
    max_product: Optional[int] = None


@router.post("/pcr")
def run_pcr(request: Request, body: PCRRequest):
    """Simulate a PCR against the open document."""
    doc = _workspace(request).get(body.doc_id)
    fwd = _primer_sequence(body.forward, "forward primer")
    rev = _primer_sequence(body.reverse, "reverse primer")
    result = pcr(doc.record, fwd, rev, max_product=body.max_product)
    doc.note(
        "simulated a PCR",
        f"{len(result.products)} product(s)"
        + (": " + ", ".join(f"{len(p):,} bp" for p in result.products[:4])
           if result.products else ""),
        # The pair is the half of a PCR you cannot reconstruct from sizes.
        oligos=[{"name": "forward", "sequence": fwd},
                {"name": "reverse", "sequence": rev}],
        # A reverse primer binding across the origin anneals past the end of
        # the molecule; left raw, the mark is thrown away as out of range.
        marks=[{"start": p.forward.anneal_start + 1,
                "end": (p.reverse.anneal_end - 1) % len(doc.record) + 1,
                "label": f"{len(p)}_bp"} for p in result.products[:4]],
    )
    return {
        "products": [
            {
                "length": len(p),
                "spans_origin": p.spans_origin,
                "features": [f.name for f in p.features][:8],
                "start": p.forward.anneal_start + 1,
                "end": (p.reverse.anneal_end - 1) % len(doc.record) + 1,
                "sequence_head": p.sequence[:60],
            }
            for p in result.products
        ],
        "forward_sites": [_site_json(s, len(doc.record)) for s in result.forward_sites],
        "reverse_sites": [_site_json(s, len(doc.record)) for s in result.reverse_sites],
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
    if not 1 <= body.start <= len(doc.record) or not 1 <= body.end <= len(doc.record):
        raise HTTPException(
            400, f"the region must lie inside 1-{len(doc.record):,}")
    # On a circle a region may run past the origin and come back, which is
    # exactly what pick_primers() handles; only a linear molecule cannot.
    if body.end <= body.start and not doc.record.circular:
        raise HTTPException(400, "the region ends before it starts")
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
            # Coverage answers "did we look"; this answers "what did we see".
            called = variants_from_reads(alignments, record)
            results.append({
                "variants": [
                    {"text": v.label, "artifact": v.likely_artifact,
                     "start": v.position, "end": v.position + max(
                         len(v.ref), 1) - 1,
                     "frameshift": any(c.effect == "frameshift"
                                       for c in v.consequences),
                     "effects": [c.description for c in v.consequences][:2]}
                    for v in called[:12]
                ],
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
    min_homology: int = MIN_HOMOLOGY
    dephosphorylate: bool = False       # CIP-treat the first fragment


SEAM_FLANK = 10


#: How much linker may sit between two coding sequences and still be read as
#: one fusion -- a restriction site plus its guard, in practice.
FUSION_GAP = 30


def _seam_frame(product, at: int, homology: int = 0) -> Optional[dict]:
    """Whether two coding sequences across this seam read as one protein.

    This is the mistake a list of fragment sizes will never show you: a tag
    and an ORF joined one base out of step give the wrong residue from the
    seam onwards, and a restriction site between them is linker that either
    keeps the frame or breaks it.  A Gibson seam is a stretch of shared
    sequence rather than a point, so both pieces may reach into it.
    """
    from Bio.Seq import Seq

    from ..align.variants import _cds_map

    n = len(product)
    at %= n
    reach = FUSION_GAP + homology
    ends_at = (at + homology) % n
    coding = [f for f in product.features if f.type == "CDS"]
    # A feature running the whole way through raises no question; only two
    # separate ones can be out of step with each other.
    before = min(
        (f for f in coding
         if not f.covers(ends_at) and (ends_at - f.end) % n <= reach),
        key=lambda f: (ends_at - f.end) % n, default=None)
    after = min(
        (f for f in coding
         if not f.covers((at - 1) % n) and (f.start - at) % n <= reach),
        key=lambda f: (f.start - at) % n, default=None)
    if before is None or after is None or before is after:
        return None
    if before.strand != after.strand:
        return None                     # they read apart; not a fusion

    # Inside a Gibson arm the two pieces share real bases, so the upstream
    # CDS can reach past where the downstream one starts.  Those bases are
    # one stretch of DNA annotated twice, not a negative gap.
    shared = (before.end - after.start) % n
    if homology and 0 < shared <= homology:
        gap, trim = 0, shared
    else:
        gap, trim = (after.start - before.end) % n, 0
        if gap > reach:
            return None                 # they are not joined to each other
    linker = [(before.end + k) % n for k in range(gap)]
    if before.strand > 0:
        first, second, between = before, after, linker
    else:
        first, second, between = after, before, list(reversed(linker))
    def raw_map(feat):
        """Every coding position in reading order, before codon_start."""
        spots = []
        for seg in feat.segments:
            spots.extend(range(seg.start, seg.end))
        if feat.strand < 0:
            spots.reverse()
        return spots

    # Two coding sequences read as one protein when the second one's own
    # first base lands on a codon boundary of the first one's frame -- that
    # is the distance between where each starts coding, nothing else.  The
    # bases they share are counted once, with the piece that reads first.
    cs_first = int(first.qualifiers.get("codon_start", 1) or 1) - 1
    cs_second = int(second.qualifiers.get("codon_start", 1) or 1) - 1
    leading = raw_map(first)[cs_first:]
    lead = len(leading)
    places = leading + between + raw_map(second)[trim:]
    seam = max(0, lead + gap - trim)        # where they physically meet
    shift = (lead + gap - trim + cs_second) % 3

    def codon(c: int) -> Optional[dict]:
        spots = places[c * 3: c * 3 + 3]
        if len(spots) < 3:
            return None
        nt = "".join(product.seq.watson[q] for q in spots)
        if first.strand < 0:
            nt = coords.complement(nt)
        # Reverse-strand codons run right to left, so the box that draws them
        # has to start at the leftmost base, not the first one read.
        return {"aa": str(Seq(nt).translate()), "at": min(spots) + 1,
                "seam": c * 3 <= seam < c * 3 + 3}

    codons = [c for c in (codon(i) for i in
                          range(max(0, seam // 3 - 2),
                                min(len(places) // 3, seam // 3 + 3))) if c]
    status = "in_frame" if not shift else "frameshift"
    if status == "in_frame":
        # The stop the first piece came with is the classic one to forget,
        # and a long linker pushes it outside the few codons on show.
        checked = range(max(0, (lead - trim) // 3 - 1),
                        min(len(places) // 3,
                            (lead + gap + cs_second) // 3 + 1))
        if any((codon(i) or {}).get("aa") == "*" for i in checked):
            status = "stop_codon"
    return {"upstream": first.name, "downstream": second.name,
            "strand": first.strand, "status": status, "shift": shift,
            "linker": gap, "codons": codons}


def _seam_json(product, upstream: str, downstream: str, at: int,
               *, overhang=None, seal: str = "", regenerated=(),
               homology: int = 0, tm: Optional[float] = None) -> dict:
    """One junction drawn as both strands, with the stagger between them.

    ``5'CCGG -> 5'CTAG`` asks the reader to complement bases in their head.
    Showing the duplex, and where each strand is nicked, does not.
    """
    n = len(product)
    sequence = product.seq.watson
    # Where each strand changes hands.  A restriction cut nicks Watson at the
    # seam and Crick a whole overhang away -- right for a 5' overhang, left
    # for a 3' one.  Gibson is the other shape entirely: the exonuclease
    # chews back both 5' ends, so over the shared stretch Watson still
    # belongs to the piece arriving and Crick to the piece leaving.
    if homology:
        stagger = homology
        watson_at, crick_at = homology, 0
    else:
        stagger = 0
        if overhang is not None and overhang.kind != "blunt":
            stagger = len(overhang.bases) * (1 if overhang.kind == "5'" else -1)
        watson_at, crick_at = 0, stagger
    low, high = min(0, stagger) - SEAM_FLANK, max(0, stagger) + SEAM_FLANK
    top, bottom = [], []
    for rel in range(low, high):
        base = sequence[(at + rel) % n]
        place = (at + rel) % n + 1
        top.append({"b": base, "src": "up" if rel < watson_at else "down",
                    "at": place})
        bottom.append({"b": coords.complement(base),
                       "src": "up" if rel < crick_at else "down", "at": place})
    return {
        "upstream": upstream, "downstream": downstream,
        "at": at % n + 1,
        "top": top, "bottom": bottom,
        "watson_col": watson_at - low, "crick_col": crick_at - low,
        "overhang": f"{overhang.kind}{overhang.bases}" if overhang else "",
        "seal": seal,
        "regenerated": list(regenerated),
        "homology": homology,
        "tm": round(tm, 1) if tm else None,
        "frame": _seam_frame(product, at, homology),
    }


def _seams(product) -> List[dict]:
    """Every junction in an assembled product, in order round the circle."""
    starts = list(product.starts) or [0]
    # One seam before each part after the first, then the one that closes it.
    places = starts[1:] + ([0] if product.circular else [])
    if product.junctions:
        return [
            _seam_json(product, j.upstream, j.downstream, where,
                       overhang=j.end, seal=j.seal.value,
                       regenerated=j.regenerated)
            for j, where in zip(product.junctions, places)
        ]
    return [
        _seam_json(product, o.upstream, o.downstream, where,
                   homology=o.length, tm=o.tm)
        for o, where in zip(product.overlaps, places)
    ]


def _product_json(product) -> dict:
    n = len(product)
    bounds = list(product.starts) + [n]
    return {
        "length": n,
        "circular": product.circular,
        "layout": product.layout,
        "transforms": product.transforms,
        "gc": round(thermo.gc_content(product.seq.watson), 3),
        "map": [feature_json(f, n) for f in product.features],
        # Which stretch of the circle each part became, so the preview can
        # colour the backbone apart from what went into it.
        "provenance": [
            {"name": name, "strand": strand, "start": where + 1,
             "end": bounds[i + 1]}
            for i, ((name, strand), where) in enumerate(
                zip(product.parts, product.starts))
            # A part swallowed whole by its neighbours' homology contributes
            # no bases of its own, and an inverted span draws right round.
            if where < bounds[i + 1]
        ],
        "seams": _seams(product),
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
        doc.planned = result.products[:12]
        doc.planned_sources = [_relative(ws, doc)]
        doc.planned_primers = []
        doc.planned_how = f"ligation after {', '.join(body.enzymes)}"
        doc.note(
            f"planned a ligation after {', '.join(body.enzymes)}",
            f"{len(parts)} fragment(s) -> {len(result.products)} product(s)"
            + (f"; {len(result.warnings)} warning(s)" if result.warnings else ""),
            marks=_cut_marks(cut, len(doc.record)),
        )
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
    parts: List[Part] = []
    for record in records:
        # A closed plasmid has no ends to assemble, so cut it first when the
        # user named the enzymes -- the same thing `slothgene assemble` does.
        if body.method == "gibson" and record.circular and body.enzymes:
            try:
                cut = digest(record, body.enzymes, respect_methylation=True)
            except KeyError as exc:
                raise HTTPException(400, str(exc))
            pieces = [f for f in cut.fragments if not f.is_circular]
            if not pieces:
                raise HTTPException(
                    400, f"{record.name} has no site for those enzymes")
            parts.extend(
                Part(name=f"{record.name} {len(f):,} bp", seq=f.seq,
                     features=f.features)
                for f in pieces
            )
        else:
            parts.append(Part.from_record(record))

    if body.method == "gibson":
        result = gibson(parts, min_homology=body.min_homology)
        doc.planned = result.circular[:12]
        doc.planned_sources = [_relative(ws, doc)] + body.paths[:6]
        doc.planned_primers = []
        doc.planned_how = "Gibson assembly"
        doc.note(
            "planned a Gibson assembly",
            f"{len(parts)} fragment(s) -> {len(result.circular)} circular product(s)"
            + (f"; {len(result.warnings)} warning(s)" if result.warnings else ""),
        )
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
        doc.planned = result.circular[:12]
        doc.planned_sources = [_relative(ws, doc)] + body.paths[:6]
        doc.planned_primers = []
        doc.planned_how = f"Golden Gate assembly with {enzyme}"
        doc.note(
            f"planned a Golden Gate assembly with {enzyme}",
            f"{len(result.fragments)} part(s) -> "
            f"{len(result.circular)} circular product(s)",
        )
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


def _relative(ws, doc) -> str:
    return doc.path.relative_to(ws.root).as_posix()


def _write_design(record, target: Path, root: Path) -> Path:
    """Write a design, saying why when the folder will not take it.

    A folder that cannot be written to is an ordinary thing to meet -- a
    synced drive, a copy off a share, a download that came over read-only --
    and it is the one cause the user can actually do something about.  As a
    500 it reads as a bug in the tool; named, it is a chmod.
    """
    from ..io import genbank

    try:
        return genbank.write(record, target)
    except OSError as exc:
        where = target.parent
        try:
            where = where.relative_to(root)
        except ValueError:                  # outside the workspace: show it all
            pass
        folder = where.as_posix() if str(where) != "." else "the workspace"
        if isinstance(exc, PermissionError):
            raise HTTPException(
                403, f"cannot write {target.name}: {folder} is read-only")
        raise HTTPException(
            409, f"cannot write {target.name} to {folder}: "
                 f"{exc.strerror or exc}")


def _origin_marks(product) -> List[dict]:
    """Which stretch of a product came from which piece, for the history's
    colours.  ``starts`` holds where each piece begins; the last one runs to
    the end of the molecule."""
    edges = list(product.starts) + [len(product)]
    return [{"start": a + 1, "end": b, "label": name}
            for (name, _), a, b in zip(product.parts, edges, edges[1:]) if b > a]


class SaveProductRequest(BaseModel):
    doc_id: str
    index: int                          # into the products last planned
    name: str


@router.post("/assemble/save")
def save_product(request: Request, body: SaveProductRequest):
    """Write one planned product into the workspace as a design of its own.

    Never over an existing file: the product is new, so a clash of names is
    a mistake to report, not something to resolve by overwriting.
    """
    ws = _workspace(request)
    doc = ws.get(body.doc_id)
    if not 0 <= body.index < len(doc.planned):
        raise HTTPException(400, "plan the assembly again, then save its product")
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", body.name.strip()).strip("._")
    if not name:
        raise HTTPException(400, "give the new design a name")
    target = doc.path.with_name(f"{name}.gb")
    try:
        target.relative_to(ws.root)
    except ValueError:
        raise HTTPException(403, "refusing to write outside the workspace")
    if target.exists():
        raise HTTPException(409, f"{target.name} already exists")
    from datetime import datetime
    from ..io import genbank
    product = doc.planned[body.index]
    record = product.as_record(name)
    # The oligos that make this construct belong to it: saved without them,
    # you have the plasmid you designed and no way to order the primers.
    record.primers = [
        Primer(name=p["name"], sequence=p["sequence"],
               description="designed in slothgene for this cloning")
        for p in getattr(doc, "planned_primers", [])
    ]
    # Every file that went in, not just the one that happened to be open:
    # a Gibson of three parts named only its vector before.
    sources = list(dict.fromkeys(doc.planned_sources or [_relative(ws, doc)]))
    # The new file opens with its origin as the first line of its history.
    lines = [
        NOTES_BEGIN,
        f"{HISTORY_TAG} {datetime.now().isoformat(timespec='seconds')} "
        f"assembled from {', '.join(Path(s).name for s in sources)}"
        f" -- {doc.planned_how}: {product.layout}"
        + MARKS_TAG + " ".join(_mark_text(m) for m in _origin_marks(product)),
    ]
    if record.primers:
        # On the history line itself, so the step that made the product
        # shows the oligos rather than only the plasmid carrying them.
        lines[-1] += OLIGO_TAG + " ".join(
            _oligo_text({"name": p.name, "sequence": p.sequence})
            for p in record.primers[:8])
    # Parents are linked, not embedded: the workspace keeps the files.
    lines += [parent_line(parent) for parent in sources]
    # An oligo that anneals nowhere on the product still has to survive.
    lines += [f"{PRIMER_TAG} {p.name} = {p.sequence}" for p in record.primers
              if not genbank._primer_sites(p, record)]
    record.annotations["comment"] = "\n".join(lines + [NOTES_END])
    _write_design(record, target, ws.root)
    doc.note("saved an assembly product", target.name,
             oligos=getattr(doc, "planned_primers", None))
    return {"path": target.relative_to(ws.root).as_posix(), "length": len(record)}


def registry_read(ws, path: str):
    from ..io import registry as _registry
    return _registry.read(ws.resolve(path))


# -- read tracks and chromatograms ----------------------------------------

TRACE_SUFFIXES = {".ab1"}

#: Dye channels, for turning a reverse-strand trace the right way round.
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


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
    reference_length = len(doc.record)
    low_bound, high_bound = start - 1, end
    # A read crossing the origin has columns past the end of the reference,
    # while the position clicked is a small number again; lift the request
    # into the read's frame before comparing.
    if track.end > reference_length and high_bound <= track.start:
        low_bound += reference_length
        high_bound += reference_length
    window_start = max(low_bound, offset)
    window_end = min(high_bound, track.end)
    if window_end <= window_start:
        raise HTTPException(404, "that window is outside this read")
    if window_end - window_start > max_bases:
        window_end = window_start + max_bases

    # Inserted bases hold no reference column but do consume base calls, so
    # they have to be counted or every peak downstream of one is off.
    read_index = 0
    for column in range(offset, window_start):
        read_index += len(track.insertions.get(column, ""))
        if track.bases[column - offset] != "-":
            read_index += 1
    low, high = alignment.trimmed
    flip = alignment.strand < 0

    peaks = channels["_peaks"]
    if flip:
        # Show the trace as the reference reads it: samples reversed and dyes
        # swapped, so the peak under a base is the peak for that base.
        width = max((len(v) for k, v in channels.items() if k != "_peaks"),
                    default=0)
        channels = {
            COMPLEMENT.get(name, name): list(reversed(samples))
            for name, samples in channels.items() if name != "_peaks"
        }
        peaks = [width - 1 - p for p in peaks]
    bases = []
    for column in range(window_start, window_end):
        base = track.bases[column - offset]
        at = column % reference_length + 1
        if base == "-":
            bases.append({"ref": at, "base": "-", "peak": None})
            continue
        read_index += len(track.insertions.get(column, ""))
        # The read was oriented first and trimmed second, so on a reverse
        # strand the window is mirrored: counting from `low` lands elsewhere.
        absolute = (high - 1 - read_index) if flip else (low + read_index)
        peak = peaks[absolute] if 0 <= absolute < len(peaks) else None
        bases.append({
            "ref": at, "base": base, "peak": peak,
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
    start: Optional[int] = None     # 1-based inclusive, as displayed
    end: Optional[int] = None
    strand: int = 1
    name: Optional[str] = None
    sequence: Optional[str] = None  # a typed oligo, tail and all


class CheckPrimerRequest(BaseModel):
    doc_id: str
    sequence: str
    name: str = "new primer"


@router.post("/primers/check")
def check_primer(request: Request, body: CheckPrimerRequest):
    """What a typed oligo would do, before it is added to anything.

    The same report a stored primer gets, so the design dialog and the
    sequence view agree about where a primer lands and how warm it runs.
    """
    doc = _workspace(request).get(body.doc_id)
    sequence = _primer_sequence(body.sequence, "primer")
    return primer_json(Primer(name=body.name, sequence=sequence), doc.record)


def _locate_primer(record, sequence: str, strand: int) -> tuple:
    """Where a typed oligo lands on this template, and how to say so.

    A typed oligo may carry a tail that is not on the template, so where it
    sits has to be found rather than assumed.  ``start`` is 0-based and
    ``end`` 1-based inclusive, which is what a Feature span wants.
    """
    n = len(record)
    found = find_binding_sites(Primer(name="probe", sequence=sequence),
                               record.sequence, circular=record.circular)
    best = sorted(found, key=lambda s: (len(s.mismatches), -s.tm))[:1]
    if not best:
        return None, None, strand, "no binding site on this template"
    start = best[0].anneal_start
    end = (best[0].anneal_end - 1) % n + 1      # a site across the origin wraps
    return start, end, best[0].strand, f"{start + 1}-{end}"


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
    strand = 1 if body.strand > 0 else -1

    if body.sequence:
        sequence = _primer_sequence(body.sequence, "primer")
        if len(sequence) < 8:
            raise HTTPException(400, "a primer needs at least 8 bases")
        start, end, strand, where = _locate_primer(record, sequence, strand)
    else:
        if body.start is None or body.end is None:
            raise HTTPException(400, "give a region or a sequence")
        start, end = body.start - 1, body.end
        if not (0 <= start < n) or not (0 < end <= n) or end - start < 8:
            raise HTTPException(400, "select at least 8 bases")
        sequence = record.subsequence(start, end)
        if strand < 0:
            from ..seq.coords import reverse_complement
            sequence = reverse_complement(sequence)
        where = f"{body.start}-{body.end}"

    existing = {p.name for p in record.primers}
    base = body.name or f"{record.name[:16]}_{'F' if strand > 0 else 'R'}"
    name = base
    suffix = 1
    while name in existing:
        suffix += 1
        name = f"{base}{suffix}"

    primer = Primer(
        name=name, sequence=sequence,
        description=f"added in slothgene from {where}",
    )
    record.primers.append(primer)

    feature = None
    if start is not None and end is not None:
        feature = Feature.from_span(
            name, start, end, n, type="primer_bind",
            strand=strand, color=PRIMER_COLOR,
        )
        feature.qualifiers["note"] = primer.description
        record.features.append(feature)

    doc.note(
        f"added primer {name}",
        f"{len(sequence)} nt, {'forward' if strand > 0 else 'reverse'}, {where}",
        # start/end are 0-based half-open here; marks are 1-based inclusive
        marks=([{"start": start + 1, "end": end, "label": name}]
               if start is not None and end is not None else None),
    )
    return {
        "primer": {
            "name": primer.name, "sequence": primer.sequence,
            "length": len(primer), "strand": strand,
            "tm": round(thermo.tm(primer.sequence), 1),
            "gc": round(thermo.gc_content(primer.sequence), 3),
        },
        "feature": feature_json(feature, n) if feature else None,
        "primer_count": len(record.primers),
        "dirty": True,
    }


class EditPrimerRequest(BaseModel):
    doc_id: str
    name: str                           # the oligo as it is called now
    sequence: str = ""                  # empty keeps the bases it has
    rename: str = ""                    # empty keeps the name


@router.post("/primers/update")
def update_primer(request: Request, body: EditPrimerRequest):
    """Change an oligo that is already on the design, in place.

    Editing is not adding: the entry keeps its place in the list and its
    arrow moves with it, instead of leaving a stale twin behind that a later
    plan could still pick by name.
    """
    doc = _workspace(request).get(body.doc_id)
    record = doc.record
    n = len(record)
    at = next((i for i, q in enumerate(record.primers) if q.name == body.name),
              None)
    if at is None:
        raise HTTPException(404, f"{record.name} has no primer {body.name}")
    old = record.primers[at]

    name = (body.rename or body.name).strip() or body.name
    if name != body.name and any(q.name == name for q in record.primers):
        raise HTTPException(409, f"{record.name} already has a primer {name}")
    sequence = _primer_sequence(body.sequence or old.sequence, "primer")
    if len(sequence) < 8:
        raise HTTPException(400, "a primer needs at least 8 bases")

    moved = sequence != (old.sequence or "").upper()
    start, end, strand, where = _locate_primer(record, sequence, 1)
    record.primers[at] = Primer(
        name=name, sequence=sequence, notes=old.notes,
        # Where it used to land is not where it lands now, so a description
        # that names the old coordinates would be a lie.
        description=f"edited in slothgene, {where}" if moved else old.description,
    )
    # Its arrow carries the old name and the old span; both have to go even
    # when only one of them changed, or the map shows the primer twice.
    record.features = [
        f for f in record.features
        if not (f.name == body.name and f.type == "primer_bind")
    ]
    feature = None
    if start is not None and end is not None:
        feature = Feature.from_span(name, start, end, n, type="primer_bind",
                                    strand=strand, color=PRIMER_COLOR)
        feature.qualifiers["note"] = record.primers[at].description
        record.features.append(feature)

    if moved or name != body.name:
        doc.note(
            f"edited primer {body.name}",
            ", ".join(
                ([f"renamed to {name}"] if name != body.name else [])
                + ([f"{len(sequence)} nt, {where}"] if moved else [])),
            marks=([{"start": start + 1, "end": end, "label": name}]
                   if start is not None and end is not None else None),
        )
    return {
        "primer": {
            "name": name, "sequence": sequence, "length": len(sequence),
            "strand": strand, "tm": round(thermo.tm(sequence), 1),
            "gc": round(thermo.gc_content(sequence), 3),
        },
        "feature": feature_json(feature, n) if feature else None,
        "renamed_from": body.name if name != body.name else "",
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
    # An oligo imported as a plain annotation has no Primer entry of its
    # own, so counting only those would record nothing for removing it.
    before = (len(record.primers), len(record.features))
    record.primers = [p for p in record.primers if p.name != body.name]
    record.features = [
        f for f in record.features
        if not (f.name == body.name and f.type == "primer_bind")
    ]
    if (len(record.primers), len(record.features)) != before:
        doc.note(f"removed primer {body.name}")
    return {"primer_count": len(record.primers)}


@router.get("/doc/{doc_id:path}/history")
def get_history(request: Request, doc_id: str):
    """What has been done to this construct, newest last."""
    doc = _workspace(request).get(doc_id)
    return {"history": doc.history, "carries_snapgene_history": _has_snapgene_history(doc)}


@router.get("/doc/{doc_id:path}/lineage")
def get_lineage(request: Request, doc_id: str):
    """The construct and the files it was assembled from, as a tree.

    Ancestors are read fresh rather than opened: looking at where a plasmid
    came from should not write "opened" into its parents' histories.
    """
    from .server import Document
    ws = _workspace(request)

    def node(relative: str, document, seen: frozenset) -> dict:
        record = document.record
        made = next((e for e in document.history
                     if e["action"].startswith("assembled from")), None)
        return {
            "path": relative, "name": record.name, "length": len(record),
            "circular": record.circular, "missing": False,
            "features": [feature_json(f, len(record)) for f in record.features],
            "how": made["detail"] if made else "",
            "at": made["at"] if made else "",
            "origins": made["marks"] if made else [],
            "parents": [ancestor(parent, seen | {relative})
                        for parent in document.parents],
        }

    def ancestor(relative: str, seen: frozenset) -> dict:
        # Named the same whether or not the file is still there: a parent
        # that changes its name when it goes missing reads as a different
        # one, which is the opposite of what the tree is for.
        gone = {"path": relative, "name": Path(relative).stem, "missing": True,
                "parents": []}
        # A file naming itself as an ancestor, or a chain deeper than any
        # real cloning, would otherwise never end.
        if relative in seen or len(seen) > 12:
            return gone
        try:
            path = ws.resolve(relative)     # also refuses paths outside the workspace
            parent = Document(doc_id="", path=path,
                              record=registry_read(ws, relative), mtime=0)
        except Exception:
            return gone
        parent.load_history()
        return node(relative, parent, seen)

    doc = ws.get(doc_id)
    return node(_relative(ws, doc), doc, frozenset())


@router.get("/doc/{doc_id:path}/export")
def export_document(request: Request, doc_id: str,
                    format: str = Query("genbank", pattern="^(genbank|fasta)$")):
    """The open design, edits included, as a download."""
    import tempfile
    from fastapi.responses import Response
    from ..io import fasta, genbank

    doc = _workspace(request).get(doc_id)
    suffix, writer = (".gb", genbank) if format == "genbank" else (".fasta", fasta)
    if format == "genbank":
        _write_notes(doc)
    with tempfile.TemporaryDirectory() as folder:
        text = writer.write(doc.record, Path(folder) / f"export{suffix}").read_text()
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", doc.path.stem) or "design"
    return Response(text, media_type="text/plain", headers={
        "content-disposition": f'attachment; filename="{stem}{suffix}"'})


def _has_snapgene_history(doc) -> bool:
    """SnapGene keeps its own history tree, in a format we do not read.

    Worth saying so plainly: a file that records a lineage we cannot show is
    very different from one that has none.
    """
    if doc.path.suffix.lower() != ".dna":
        return False
    from ..io.snapgene import BLOCK_HISTORY, iter_blocks

    try:
        data = doc.path.read_bytes()
        return any(kind == BLOCK_HISTORY for kind, _ in iter_blocks(data))
    except Exception:
        return False


# -- planning a cloning ----------------------------------------------------

class FragmentsRequest(BaseModel):
    path: str
    enzymes: List[str] = []


@router.post("/fragments")
def cut_a_file(request: Request, body: FragmentsRequest):
    """The pieces one file gives, to choose between when planning a cloning."""
    ws = _workspace(request)
    try:
        record = registry_read(ws, body.path)
    except Exception as exc:
        raise HTTPException(422, f"cannot read {body.path}: {exc}")
    n = len(record)
    described = {
        "name": record.name, "length": n, "circular": record.circular,
        "gc": round(thermo.gc_content(record.sequence), 3),
        "features": [feature_json(f, n) for f in record.features],
        # The enzymes you can linearise with, so a planner can offer them
        # instead of asking people to type names from memory.
        "unique_cutters": [
            {"enzyme": r.enzyme.name,
             "position": r.positions[0],
             "cut": r.sites[0].watson_cut % n + 1,
             "overhang_type": r.enzyme.overhang_type}
            for r in queries.unique_cutters(record)
        ],
        # The oligos the file already carries, with where they land: a pair
        # designed for this construct names a region better than two numbers
        # copied out of another panel do.
        "primers": [primer_json(p, record) for p in record.primers],
    }
    if not record.circular:
        # A linear file can go in whole, and then these are the ends that
        # decide whether it joins anything.
        from ..assembly.ends import left_end, right_end
        left, right = left_end(record.seq), right_end(record.seq)
        described["whole_ends"] = {
            "left": {"kind": left.kind, "bases": left.bases,
                     "key": f"{left.kind}{left.bases}"},
            "right": {"kind": right.kind, "bases": right.bases,
                      "key": f"{right.kind}{right.bases}"},
        }
    if not body.enzymes:
        # Still worth answering: a piece taken whole wants its size shown.
        return {**described, "cuts": 0, "fragments": [], "blocked": []}
    try:
        result = digest(record, body.enzymes, respect_methylation=True)
    except KeyError as exc:
        raise HTTPException(400, str(exc))

    pieces = sorted((f for f in result.fragments if not f.is_circular),
                    key=len, reverse=True)
    return {
        **described,
        "cuts": len(result.sites),
        "fragments": [fragment_json(f) for f in pieces],
        "blocked": [
            {"enzyme": s.enzyme.name, "position": s.site_start + 1,
             "reason": v.explanation}
            for s, v in result.blocked
        ],
    }


class ClonePiece(BaseModel):
    path: str
    enzymes: List[str] = []
    #: Index into the pieces, longest first; None means the whole molecule,
    #: which is what a gBlock or a PCR product is.
    fragment: Optional[int] = 0
    role: str = "insert"                # "vector" is the one CIP treats
    #: 1-based inclusive region to remove, opening the molecule by inverse
    #: PCR instead of cutting it.
    remove: Optional[List[int]] = None
    #: 1-based inclusive region to amplify out of this file, with the tails
    #: the chosen method needs added to the primers.
    amplify: Optional[List[int]] = None
    strand: int = 1                     # which way round the amplified piece goes
    #: Names of oligos already on this file that the region was picked with.
    #: A clean pair -- one priming each way, each landing in one place -- is
    #: what the product is made with, tails and all; anything else is only
    #: reported back beside the pair the planner designs.
    chosen_primers: List[str] = []


class CloneRequest(BaseModel):
    doc_id: str                         # the document the plan belongs to
    method: str = "ligation"            # ligation | gibson | golden_gate
    pieces: List[ClonePiece]
    dephosphorylate: bool = False
    enzyme: str = "BsaI"                # the Type IIS enzyme, Golden Gate
    min_homology: int = MIN_HOMOLOGY    # Gibson


#: How much template each linearizing primer anneals to.
FLANK_MIN, FLANK_MAX, FLANK_TM = 18, 36, 58.0


AMPLIFY_MIN = 30


def _primer_walk(pick, limit: int) -> str:
    """Grow an annealing region from the short end until it is warm enough.

    A fixed length hands back a 42 degree primer in an AT-rich stretch,
    which is a primer nobody would order.
    """
    grown = pick(FLANK_MIN)
    for k in range(FLANK_MIN + 1, limit + 1):
        if thermo.tm(grown) >= FLANK_TM:
            break
        grown = pick(k)
    return grown


def _pick_product(products, head: int, tail: int, n: int, *, longest: bool,
                  notes: List[str], what: str):
    """The product that was asked for, rather than merely the biggest one.

    A primer pair that binds twice gives two amplicons; taking whichever is
    longer quietly hands back the off-target one.  The two 3' ends are what
    identify it: where annealing *starts* moves by a base whenever a tail
    happens to match the template next to it.
    """
    asked = [p for p in products
             if p.forward.three_prime % n == head % n
             and p.reverse.three_prime % n == tail % n]
    if len(products) > 1:
        notes.append(
            f"{len(products)} products from the {what} primers "
            f"({', '.join(f'{len(p):,} bp' for p in products[:4])}); "
            + ("the one spanning the region you chose was used"
               if asked else "none matches the region exactly"))
    pool = asked or list(products)
    return (max if longest else min)(pool, key=len)


def _amplify_insert(record, span, strand, tails, cut_with, notes) -> tuple:
    """Amplify a region out of a donor, with cloning tails on the primers.

    An ORF almost never already sits on the sites, homology arms or Type IIS
    overhangs a cloning needs.  Adding them on the primers is how this is
    actually done at the bench, and the tails are what the two halves of a
    primer order form are for.
    """
    n = len(record)
    start, end = (list(span) + [0, 0])[:2]
    if not (1 <= start <= n and 1 <= end <= n):
        raise HTTPException(400, f"the region to amplify must lie inside 1-{n:,}")
    a, b = start - 1, end
    if not record.circular and a >= b:
        raise HTTPException(
            400, f"{record.name} is linear, so {start}-{end} cannot run "
                 f"round the end of it")
    raw = record.subsequence(a, b % n or n)
    if len(raw) < AMPLIFY_MIN:
        raise HTTPException(400, f"select at least {AMPLIFY_MIN} bp to amplify")

    limit = min(FLANK_MAX, len(raw) // 2)
    head, back = tails
    # pcr() wants its first primer on the forward strand.  To get the piece
    # in the other orientation the tails swap primers and the product is
    # turned over afterwards, rather than the template being flipped.
    front_tail, rear_tail = (head, back) if strand > 0 else (back, head)
    front = _primer_walk(lambda k: raw[:k], limit)
    rear = _primer_walk(lambda k: reverse_complement(raw[-k:]), limit)
    result = pcr(record, front_tail + front, rear_tail + rear, max_product=n)
    if not result.products:
        raise HTTPException(
            400, f"no product: the primers for {start}-{end} do not amplify "
                 f"{record.name}")
    product = _pick_product(result.products, (a + len(front) - 1) % n,
                            (b - len(rear)) % n, n, longest=False,
                            notes=notes, what=f"{record.name} {start}-{end}")

    f_core, r_core = (front, rear) if strand > 0 else (rear, front)
    primers = [
        {"name": f"{record.name[:18]}_F", "tail": head, "anneal": f_core,
         "sequence": head + f_core, "tm": round(thermo.tm(f_core), 1)},
        {"name": f"{record.name[:18]}_R", "tail": back, "anneal": r_core,
         "sequence": back + r_core, "tm": round(thermo.tm(r_core), 1)},
    ]
    # A raw PCR product has no 5' phosphate; a restriction cut below gives it
    # one, which is why an uncut amplicon cannot blunt-ligate.
    piece = Part(name=f"{record.name} PCR ({len(product):,} bp)",
                 seq=product.as_dseq(), features=list(product.features),
                 phosphate_5=False, origin="pcr")
    if strand < 0:
        piece = piece.reverse_complement()
    return _trim_tails(piece, record, cut_with, f"{start}-{end}"), primers


def _trim_tails(piece, record, cut_with, where: str, *,
                required: bool = True, notes: Optional[List[str]] = None):
    """Cut the cloning tails off an amplicon, which is what gives it ends.

    ``required`` is False for oligos the user chose: their tails are
    whatever they are, and an amplicon without the method's sites on it is
    a fact to report rather than a request to reject.
    """
    if not cut_with:
        return piece
    amplicon = Record(seq=piece.seq, name=record.name,
                      features=list(piece.features))
    try:
        cut = digest(amplicon, list(cut_with), respect_methylation=False)
    except KeyError as exc:
        raise HTTPException(400, str(exc))
    middle = [f for f in cut.fragments if f.left_cut and f.right_cut]
    if not middle:
        if not required:
            if notes is not None:
                notes.append(
                    f"{', '.join(cut_with)} does not cut the {record.name} "
                    f"product, so it goes in as it comes off the PCR")
            return piece
        raise HTTPException(
            400, f"{', '.join(cut_with)} does not cut the tails off the "
                 f"{record.name} amplicon")
    if len(middle) > 1:
        # Silently taking the longest piece would hand back a truncated
        # insert that looks right in a size list.
        raise HTTPException(
            400, f"{record.name} carries {len(middle) - 1} internal "
                 f"{'/'.join(cut_with)} site(s) inside {where}; it "
                 f"cannot go in this way until they are removed")
    chosen = middle[0]
    return Part(
        name=f"{record.name} PCR ({len(chosen):,} bp)",
        seq=chosen.seq, features=chosen.features,
        origin=chosen.left_cut.enzyme.name if chosen.left_cut else "pcr",
    )


def _chosen_pair(record, piece):
    """The two stored oligos a piece was named with, as (forward, reverse).

    Which one is which is a property of where each lands, not of the order
    they were picked in, so the strands decide.  Anything less than one
    clean site each is not a pair this can amplify with, and the designed
    pair is used instead.
    """
    if len(piece.chosen_primers) != 2:
        return None
    held = [next((q for q in record.primers if q.name == name), None)
            for name in piece.chosen_primers]
    if not all(held):
        return None
    roles = {}
    for primer in held:
        try:
            sites = find_binding_sites(primer, record.sequence,
                                       circular=record.circular)
        except Exception:
            return None
        clean = [s for s in sites if not s.mismatches]
        if len(clean) != 1:
            return None
        roles[clean[0].strand] = primer
    if set(roles) != {1, -1}:
        return None
    return roles[1], roles[-1]


def _amplify_with_primers(record, pair, *, strand: int = 1,
                          longest: bool = False, cut_with=(), notes) -> tuple:
    """Amplify with the oligos already on the file, exactly as they are.

    A stored primer often already carries the arm or the site this cloning
    needs -- it was ordered for this construct -- so designing a second pair
    around the same region orders oligos the freezer already holds.  Nothing
    is added here: what the primers say is what the product is.
    """
    forward, reverse = pair
    result = pcr(record, forward.sequence, reverse.sequence,
                 max_product=len(record))
    if not result.products:
        raise HTTPException(
            400, f"no product: {forward.name} and {reverse.name} do not "
                 f"amplify {record.name} together")
    if len(result.products) > 1:
        notes.append(
            f"{len(result.products)} products from {forward.name} + "
            f"{reverse.name} ("
            + ", ".join(f"{len(q):,} bp" for q in result.products[:4])
            + f"); the {'longest' if longest else 'shortest'} was used")
    product = (max if longest else min)(result.products, key=len)
    piece = Part(name=f"{record.name} PCR ({len(product):,} bp)",
                 seq=product.as_dseq(), features=list(product.features),
                 # A raw PCR product has no 5' phosphate, which is what stops
                 # an opened vector closing on itself without an insert.
                 phosphate_5=False, origin="pcr")
    if strand < 0:
        piece = piece.reverse_complement()
    piece = _trim_tails(piece, record, cut_with,
                        f"{forward.name} + {reverse.name}",
                        required=False, notes=notes)
    # Nothing to order: both oligos are already in the freezer.
    return piece, []


def _linearise_by_pcr(record, remove, notes) -> tuple:
    """Open a plasmid by amplifying everything outside a region.

    Inverse PCR is how a vector is opened where no enzyme site sits in the
    right place: the primers point outward from the region being replaced,
    so the product is the backbone with that region gone -- and blunt and
    unphosphorylated, which is why it cannot close on itself.
    """
    n = len(record)
    if not record.circular:
        raise HTTPException(
            400, f"{record.name} is already linear; there is nothing to open")
    start, end = (remove + [0, 0])[:2]
    if not (1 <= start <= n and 1 <= end <= n):
        raise HTTPException(400, f"the region must lie inside 1-{n:,}")
    a, b = start - 1, end               # 0-based half-open region to remove
    span = (b - a) % n or n             # ending where it began is the whole circle

    # A fixed length hands back a 42 degree primer in an AT-rich backbone,
    # which is a primer nobody would order; grow each one until it anneals
    # warmly enough, without the two of them meeting round the back.
    limit = min(FLANK_MAX, (n - span) // 2)
    if limit < FLANK_MIN:
        raise HTTPException(
            400, f"removing {start}-{end} leaves too little backbone to "
                 f"design primers against")

    forward = _primer_walk(
        lambda k: record.subsequence(b % n, (b + k) % n or n), limit)
    reverse = _primer_walk(lambda k: reverse_complement(
        record.subsequence((a - k) % n, a or n)), limit)
    result = pcr(record, forward, reverse, max_product=n)
    if not result.products:
        raise HTTPException(
            400, f"no product: the primers either side of {start}-{end} "
                 f"do not amplify {record.name}")
    product = _pick_product(result.products, (b + len(forward) - 1) % n,
                            (a - len(reverse)) % n, n, longest=True,
                            notes=notes, what=f"{record.name} opening")
    primers = [
        {"name": f"{record.name}_FOR", "sequence": forward,
         "tm": round(thermo.tm(forward), 1)},
        {"name": f"{record.name}_REV", "sequence": reverse,
         "tm": round(thermo.tm(reverse), 1)},
    ]
    part = Part(
        name=f"{record.name} opened at {start}-{end} ({len(product):,} bp)",
        seq=product.as_dseq(), features=list(product.features),
        # A raw PCR product has no 5' phosphate, which is exactly why the
        # opened vector cannot close on itself without an insert.
        phosphate_5=False,
    )
    return part, primers


def _watson(item) -> str:
    """The top strand of a resolved piece, whole molecule or cut fragment."""
    return item.seq.watson if hasattr(item, "seq") else item.sequence


#: Four-base overhangs for a junction the destination vector does not
#: define.  Non-palindromic, and far enough apart that a wrong pairing is
#: not one mismatch away.
BRIDGE_OVERHANGS = ("AATG", "GCTT", "CGCT", "TACA", "ACTA", "TTCG",
                    "AGGT", "CCAG")


def _bridge(junction: int, spoken_for: set) -> str:
    """The overhang two amplicons meeting each other should carry.

    Both sides work it out from the same junction number, so they agree
    without being told; what the vector already uses is kept clear, in
    either reading, or the parts would assemble in the wrong order.
    """
    free = [o for o in BRIDGE_OVERHANGS
            if o not in spoken_for and reverse_complement(o) not in spoken_for]
    if junction >= len(free):
        raise HTTPException(
            400, "too many parts meeting each other to design distinct "
                 "overhangs for every junction")
    return free[junction]


def _amplified_core(record, piece) -> str:
    """The bare sequence an amplified piece contributes, before any tails."""
    n = len(record)
    begin, finish = (list(piece.amplify) + [0, 0])[:2]
    if not (1 <= begin <= n and 1 <= finish <= n):
        raise HTTPException(400, f"the region to amplify must lie inside 1-{n:,}")
    if not record.circular and begin > finish:
        raise HTTPException(
            400, f"{record.name} is linear, so {begin}-{finish} cannot run "
                 f"round the end of it")
    core = record.subsequence(begin - 1, finish % n or n)
    return core if piece.strand > 0 else reverse_complement(core)


def _cloning_tails(items, where: int, piece, body, cut_by, amplified) -> tuple:
    """The 5' tails an amplified insert needs, and what then cuts them off.

    Which tails depends entirely on the method: a restriction cloning wants
    sites, Gibson wants the neighbours' own ends, and Golden Gate wants the
    four bases the destination vector will present.
    """
    from ..design.primer import gibson_tails, restriction_tail, typeiis_tails

    if len(items) < 2:
        raise HTTPException(400, "an amplified insert needs something to go into")
    before = (where - 1) % len(items)
    after = (where + 1) % len(items)

    if body.method == "gibson":
        head, back = gibson_tails(_watson(items[before]), _watson(items[after]),
                                  homology=body.min_homology)
        # Where the next piece is amplified too it carries this one's end as
        # its own head; adding it at both ends only doubles the overlap and
        # lengthens two oligos for nothing.
        return (head, "" if after in amplified else back), []

    if body.method == "golden_gate":
        # Read the ends off the actual neighbours.  With a pre-cloned part
        # file in the mix the destination vector is not necessarily either
        # of them, and copying its overhangs puts the parts in the wrong
        # order -- or stops them closing at all.
        spoken = set()
        for i, item in enumerate(items):
            if i in amplified:
                continue
            for ovhg in _part_overhangs(item, body.enzyme):
                spoken.update((ovhg, reverse_complement(ovhg)))
        bridges = sorted(i for i in amplified
                         if (i + 1) % len(items) in amplified)
        head = (_part_overhangs(items[before], body.enzyme)[1]
                if before not in amplified
                else _bridge(bridges.index(before), spoken))
        back = (_part_overhangs(items[after], body.enzyme)[0]
                if after not in amplified
                else _bridge(bridges.index(where), spoken))
        # The insert's left end has to read as the vector's right end does,
        # and its right end as the vector's left -- on the reverse primer
        # that overhang is written the other way round.  Where the neighbour
        # is another amplicon there is no vector end to copy, so the two of
        # them share a designed overhang instead.  Cut here rather than
        # leaving it to the reaction: an already-built Part goes into
        # golden_gate() as it is, tails and all.
        try:
            return (typeiis_tails(body.enzyme, head),
                    typeiis_tails(body.enzyme,
                                  reverse_complement(back))), [body.enzyme]
        except (KeyError, ValueError) as exc:
            raise HTTPException(400, str(exc))

    # The site on each primer is the one that made the end it has to meet.
    # That is a property of the neighbouring cut, not of the order somebody
    # typed two enzyme names in: read it off the box and typing them the
    # other way round puts both sites on the wrong primers.
    head_enzyme = cut_by.get(before, ("", ""))[1]
    back_enzyme = cut_by.get(after, ("", ""))[0]
    if not (head_enzyme and back_enzyme):
        spare = next((q.enzymes for q in body.pieces
                      if q.role == "vector" and q.enzymes and not q.remove),
                     piece.enzymes)
        if not spare:
            return ("", ""), []         # blunt, into a PCR-opened vector
        head_enzyme = head_enzyme or spare[-1]
        back_enzyme = back_enzyme or spare[0]
    try:
        tails = (restriction_tail(head_enzyme), restriction_tail(back_enzyme))
    except KeyError as exc:
        # A name typed into the enzyme box that no table knows: a bad request,
        # not a crash in the planner.
        raise HTTPException(400, str(exc))
    return tails, [head_enzyme, back_enzyme]


def _part_overhangs(item, enzyme: str) -> tuple:
    """The two overhangs a piece will present, read on the top strand.

    A part already cut knows its own ends; a plasmid has to be opened first,
    and the piece that matters is the one without the enzyme's site left in
    it -- the backbone of a destination vector, or the insert released from
    a part plasmid.
    """
    from ..assembly.ends import left_end, right_end
    from ..assembly.goldengate import _carries_site
    from ..enzymes.enzyme import get

    if isinstance(item, Part):
        return item.left.bases, item.right.bases
    try:
        enz = get(enzyme)
    except KeyError:
        raise HTTPException(400, f"no enzyme called {enzyme}")
    if not enz.is_type_iis:
        raise HTTPException(
            400, f"{enz.name} cuts inside its own site, so it cannot leave a "
                 f"designed overhang; Golden Gate needs a Type IIS enzyme")
    try:
        cut = digest(item, [enzyme], respect_methylation=False)
    except KeyError as exc:
        raise HTTPException(400, str(exc))
    usable = [f for f in cut.fragments
              if not f.is_circular and not _carries_site(f.seq.watson, enz)]
    if not usable:
        raise HTTPException(
            400, f"{enzyme} releases nothing usable from {item.name}")
    keep = max(usable, key=len) if item.circular else usable[0]
    return left_end(keep.seq).bases, right_end(keep.seq).bases


def _vector_overhangs(neighbours, enzyme: str) -> tuple:
    """The two overhangs the destination vector presents, top-strand frame."""
    from ..assembly.ends import left_end, right_end
    from ..assembly.goldengate import _carries_site

    for item in neighbours:
        record = item if isinstance(item, Record) else None
        if record is None or not record.circular:
            continue
        try:
            cut = digest(record, [enzyme], respect_methylation=False)
        except KeyError as exc:
            raise HTTPException(400, str(exc))
        from ..enzymes.enzyme import get
        enz = get(enzyme)
        backbone = [f for f in cut.fragments
                    if not f.is_circular and not _carries_site(f.seq.watson, enz)]
        if not backbone:
            continue
        keep = max(backbone, key=len)
        return left_end(keep.seq).bases, right_end(keep.seq).bases
    raise HTTPException(
        400, f"no destination vector here that {enzyme} opens, so there are "
             f"no overhangs to design the insert against")


def _piece_names(items) -> str:
    return " + ".join(
        i.name if hasattr(i, "name") else str(i) for i in items)


def _clone_gibson(doc, items, body) -> dict:
    """Gibson: the pieces have to share their ends, so report the overlaps."""
    result = gibson(items, min_homology=body.min_homology)
    doc.planned = result.circular[:12]
    doc.planned_how = "Gibson assembly of " + _piece_names(items)
    doc.note(
        "planned a Gibson cloning",
        f"{_piece_names(items)} -> {len(result.circular)} circular product(s)"
        + (f"; {len(result.warnings)} warning(s)" if result.warnings else ""),
        oligos=getattr(doc, "planned_primers", None),
    )
    return {
        "method": "gibson",
        "fragments": [{"name": getattr(i, "name", "part"), "length": len(i)}
                      for i in items],
        "products": [_product_json(p) for p in result.circular[:12]],
        "overlaps": [
            {"upstream": o.upstream, "downstream": o.downstream,
             "length": o.length, "tm": round(o.tm, 1)}
            for o in result.overlaps
        ],
        "warnings": result.warnings,
        "risks": [{"kind": r.kind, "detail": r.detail} for r in result.risks[:8]],
    }


def _clone_golden_gate(doc, items, body) -> dict:
    """Golden Gate: one Type IIS enzyme cuts every part the same way."""
    try:
        result = golden_gate(items, body.enzyme)
    except (ValueError, KeyError) as exc:
        raise HTTPException(400, str(exc))
    doc.planned = result.circular[:12]
    doc.planned_how = f"Golden Gate assembly with {body.enzyme} of " + _piece_names(items)
    doc.note(
        f"planned a Golden Gate cloning with {body.enzyme}",
        f"{len(result.fragments)} part(s) -> {len(result.circular)} circular product(s)"
        + (f"; {len(result.warnings)} warning(s)" if result.warnings else ""),
        oligos=getattr(doc, "planned_primers", None),
    )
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
             "detail": f"{name} has {len(sites)} internal {body.enzyme} sites"}
            for name, sites in result.internal_sites.items()
        ],
    }


@router.post("/clone")
def plan_clone(request: Request, body: CloneRequest):
    """Join chosen fragments from several files.

    The assembly panel plans a join inside one design; a real cloning takes a
    backbone from one file and an insert from another, which is what this
    does.  The result is shaped like any other plan, so it saves as a new
    design through the same path.
    """
    ws = _workspace(request)
    doc = ws.get(body.doc_id)
    if len(body.pieces) < 2:
        raise HTTPException(400, "a cloning needs a backbone and an insert")

    items: List = []                    # Part when cut, Record when whole
    primers: List[dict] = []
    chosen_oligos: List[dict] = []      # the ones the user named the region with
    used_names: set = set()             # ...and the ones that made a product
    notes: List[str] = []               # anything the primer design noticed
    pending: List = []                  # pieces amplified out of their donor
    cut_by: dict = {}                   # index -> (left enzyme, right enzyme)
    for piece in body.pieces[:8]:
        try:
            record = registry_read(ws, piece.path)
        except Exception as exc:
            raise HTTPException(422, f"cannot read {piece.path}: {exc}")

        # Whatever the plan ends up ordering, say what was picked and where
        # it lands: it is the pair in the freezer, and worth seeing next to
        # the pair being suggested.
        for name in piece.chosen_primers[:4]:
            held = next((q for q in record.primers if q.name == name), None)
            if held is not None:
                chosen_oligos.append({**primer_json(held, record),
                                      "from": piece.path, "role": piece.role})

        if piece.remove:
            # A pair out of the freezer opens the vector itself; the long way
            # round is the backbone, which is the whole point of inverse PCR.
            pair = _chosen_pair(record, piece)
            if pair:
                part, made = _amplify_with_primers(
                    record, pair, longest=True, notes=notes)
                used_names.update(q.name for q in pair)
            else:
                part, made = _linearise_by_pcr(record, piece.remove, notes)
            items.append(part)
            primers.extend(made)
            continue

        if piece.amplify:
            # Its tails depend on what it sits between, so it waits until the
            # other pieces are resolved.  The bare core stands in meanwhile,
            # so a neighbour that is also amplified has something real to
            # take its homology from.
            where = len(items)
            core = _amplified_core(record, piece)
            items.append(Record.from_string(core, name=record.name))
            pending.append((where, piece, record))
            continue

        # A gBlock, a PCR product or a Golden Gate part goes in whole; only a
        # piece taken out of a larger molecule has to be cut first.
        if piece.fragment is None or not piece.enzymes:
            items.append(record)
            continue

        try:
            cut = digest(record, piece.enzymes, respect_methylation=True)
        except KeyError as exc:
            raise HTTPException(400, str(exc))
        pieces = sorted((f for f in cut.fragments if not f.is_circular),
                        key=len, reverse=True)
        if not pieces:
            raise HTTPException(
                400, f"{', '.join(piece.enzymes)} does not cut {record.name}")
        if not 0 <= piece.fragment < len(pieces):
            raise HTTPException(
                400, f"{record.name} has no fragment {piece.fragment + 1}")
        chosen = pieces[piece.fragment]
        cut_by[len(items)] = (
            chosen.left_cut.enzyme.name if chosen.left_cut else "",
            chosen.right_cut.enzyme.name if chosen.right_cut else "")
        items.append(Part(
            name=f"{record.name} {len(chosen):,} bp",
            seq=chosen.seq, features=chosen.features,
            # CIP goes on the backbone: it is what stops the vector closing
            # on itself without the insert.
            phosphate_5=not (body.dephosphorylate and piece.role == "vector"),
            origin=chosen.left_cut.enzyme.name if chosen.left_cut else "",
        ))

    amplified = {where for where, _, _ in pending}
    built = {}
    for where, piece, record in pending:
        tails, cut_with = _cloning_tails(
            items, where, piece, body, cut_by, amplified)
        pair = _chosen_pair(record, piece)
        if pair:
            # The method's enzymes still trim the product where the chosen
            # oligos happen to carry their sites; no tail is added to them.
            built[where] = _amplify_with_primers(
                record, pair, strand=piece.strand, cut_with=cut_with,
                notes=notes)
            used_names.update(q.name for q in pair)
        else:
            built[where] = _amplify_insert(
                record, piece.amplify, piece.strand, tails, cut_with, notes)
    for where, (part, made) in built.items():
        items[where] = part
        primers.extend(made)

    # Two donors with the same stem would otherwise order two oligos under
    # one name, which is how the wrong tube gets used.
    seen: dict = {}
    for made in primers:
        base = made["name"]
        seen[base] = seen.get(base, 0) + 1
        if seen[base] > 1:
            made["name"] = f"{base}_{seen[base]}"
    for entry in chosen_oligos:
        entry["used"] = entry["name"] in used_names
    doc.planned_primers = primers
    doc.planned_sources = [piece.path for piece in body.pieces[:8]]

    def answered(result: dict) -> dict:
        return {**result, "primers": primers, "chosen_primers": chosen_oligos,
                "warnings": list(result.get("warnings", [])) + notes}

    if body.method == "gibson":
        return answered(_clone_gibson(doc, items, body))
    if body.method == "golden_gate":
        return answered(_clone_golden_gate(doc, items, body))

    parts = [i if isinstance(i, Part) else Part.from_record(i) for i in items]
    result = ligate(parts)
    if not any(len(p.parts) == len(parts) for p in result.circular):
        # An empty vector closing on itself is a product, and it is the one
        # answer a size list cannot tell apart from success.  Say plainly
        # that nothing used every piece, and show the ends that did not meet.
        result.warnings.append(
            "no circular product uses every piece: these ends cannot be "
            "joined all the way round \u2014 " + ", ".join(
                f"{p.name} {p.left.kind}{p.left.bases}\u2192"
                f"{p.right.kind}{p.right.bases}" for p in parts))
    # A cloning is after the closed product; the linear by-products are what
    # you would see on a gel, not what you would transform.
    products = [p for p in result.products if p.circular] or result.products
    doc.planned = products[:12]
    doc.planned_how = "cloning of " + " + ".join(p.name for p in parts)
    doc.note(
        "planned a cloning",
        f"{' + '.join(p.name for p in parts)} -> "
        f"{len(products)} product(s)"
        + (f"; {len(result.warnings)} warning(s)" if result.warnings else ""),
        oligos=primers,
    )
    return {
        "method": "clone",
        "fragments": [{"name": p.name, "length": len(p),
                       "left": f"{p.left.kind}{p.left.bases}",
                       "right": f"{p.right.kind}{p.right.bases}"} for p in parts],
        "products": [_product_json(p) for p in products[:12]],
        "warnings": result.warnings + notes,
        "risks": [],
        "primers": primers,
        "chosen_primers": chosen_oligos,
    }


class SaveRequest(BaseModel):
    doc_id: str


def _write_notes(doc) -> None:
    """Fold the session's history into the record's own comment.

    Re-opening a saved copy then shows how it got here rather than starting
    from nothing.  An oligo that anneals nowhere has no feature to live in
    and rides along here too, instead of being dropped without a word.
    """
    from ..io import genbank

    homeless = [
        p for p in doc.record.primers
        if not genbank._primer_sites(p, doc.record)
    ]
    user_comment = doc.strip_notes(
        str(doc.record.annotations.get("comment", "")))
    doc.record.annotations["comment"] = "\n".join(
        ([user_comment] if user_comment else []) + doc.note_lines(homeless))


@router.post("/doc/save")
def save_document(request: Request, body: SaveRequest):
    """Write the edited record beside the original, never over it.

    Writing GenBank rather than back into the ``.dna`` is deliberate: the
    original file is the user's, slothgene's `.dna` writer is
    reverse-engineered, and a sidecar costs nothing.
    """
    ws = _workspace(request)
    doc = ws.get(body.doc_id)
    stem = doc.path.stem
    if stem.endswith(".slothgene"):         # saving a sidecar again
        stem = stem[: -len(".slothgene")]
    target = doc.path.with_name(stem + ".slothgene.gb")
    try:
        target.relative_to(ws.root)
    except ValueError:
        raise HTTPException(403, "refusing to write outside the workspace")
    doc.note("saved a copy", target.name)
    _write_notes(doc)
    try:
        _write_design(doc.record, target, ws.root)
    except HTTPException:
        del doc.history[-1]             # it did not happen; do not claim it did
        raise
    # Whatever was cached for that path is now a copy of an older file.  The
    # new mtime gives it a new id, so the stale one would otherwise sit in
    # the cache until it was evicted -- and be handed out by the file list.
    for key in [k for k, d in list(ws._cache.items())
                if d.path == target and d is not doc]:
        ws._cache.pop(key, None)
    return {"path": target.relative_to(ws.root).as_posix(),
            "primers": len(doc.record.primers)}
