"""Aligning individual sequencing reads, and asking what they cover.

Whole-plasmid assemblies answer "is my construct right". Reads answer a
different and often more urgent question: **did the sequencing actually look
at the part I care about?** A clean Sanger result that never reached the
insert junction tells you nothing, and that failure is invisible unless
something checks for it.

So coverage here is not a statistic, it is a list of places the reads did not
reach, intersected with the features and -- more usefully -- with the
**junctions between them**, which is exactly where cloning goes wrong.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import edlib

from ..io.fasta import Read
from ..seq import coords
from ..seq.record import Record
from .variants import Variant, call_variants

#: Bases this far inside a trim boundary are too noisy to call variants from.
EDGE_MARGIN = 20

#: Phred floor for believing a difference is real rather than a basecall slip.
MIN_QUALITY = 20

#: Window either side of a feature boundary that counts as "the junction".
JUNCTION_MARGIN = 25


@dataclass
class ReadAlignment:
    """Where one read sits on the reference."""

    read: Read
    strand: int
    start: int                  # 0-based on the reference
    end: int                    # exclusive; may exceed length when wrapping
    identity: float
    cigar: str = ""
    edit_distance: int = 0
    trimmed: Tuple[int, int] = (0, 0)
    placed: bool = True
    note: str = ""
    ambiguous_positions: List[int] = field(default_factory=list)

    @property
    def length(self) -> int:
        return self.end - self.start

    def __repr__(self) -> str:
        if not self.placed:
            return f"<ReadAlignment {self.read.name} unplaced: {self.note}>"
        arrow = "+" if self.strand > 0 else "-"
        return (f"<{self.read.name} {arrow}{self.start + 1}-{self.end} "
                f"{self.identity:.2%}>")


def align_read(
    read: Read,
    reference: str,
    *,
    circular: bool = True,
    trim: bool = True,
    min_identity: float = 0.80,
) -> ReadAlignment:
    """Place one read on the reference.

    edlib's ``HW`` mode is the right tool: it finds the best **infix** match,
    which is precisely "where does this read sit inside this plasmid". Local
    alignment would also allow the read itself to be clipped, which hides
    chimeras and mispriming.
    """
    sequence = read.sequence.upper()
    window = read.annotations.get("trim") if trim else None
    if isinstance(window, tuple) and window[1] > window[0]:
        lo, hi = window
        sequence = sequence[lo:hi]
    else:
        lo, hi = 0, len(sequence)

    if len(sequence) < 20:
        return ReadAlignment(read, 0, 0, 0, 0.0, placed=False,
                             trimmed=(lo, hi), note="too short after trimming")

    n = len(reference)
    # Searching a doubled reference lets a read span the origin; without it
    # every read crossing position 1 would be silently split or dropped.
    target = reference + reference[: min(len(sequence), n)] if circular else reference

    best = None
    for strand, oriented in ((1, sequence), (-1, coords.reverse_complement(sequence))):
        result = edlib.align(oriented, target, mode="HW", task="path")
        if result.get("editDistance", -1) < 0:
            continue
        if best is None or result["editDistance"] < best[1]["editDistance"]:
            best = (strand, result, oriented)

    if best is None:
        return ReadAlignment(read, 0, 0, 0, 0.0, placed=False,
                             trimmed=(lo, hi), note="no alignment found")

    strand, result, oriented = best
    locations = result.get("locations") or []
    if not locations:
        return ReadAlignment(read, strand, 0, 0, 0.0, placed=False,
                             trimmed=(lo, hi), note="no alignment location")

    identity = max(0.0, 1.0 - result["editDistance"] / len(oriented))
    if identity < min_identity:
        return ReadAlignment(
            read, strand, 0, 0, identity, placed=False, trimmed=(lo, hi),
            note=f"best match only {identity:.0%} identical",
        )

    # Several equally good placements mean the read sits in a repeat.
    starts = sorted({loc[0] % n for loc in locations if loc[0] is not None})
    start = locations[0][0] or 0
    end = (locations[0][1] or start) + 1

    return ReadAlignment(
        read=read, strand=strand, start=start % n, end=start % n + (end - start),
        identity=identity, cigar=result.get("cigar") or "",
        edit_distance=int(result["editDistance"]), trimmed=(lo, hi),
        ambiguous_positions=starts if len(starts) > 1 else [],
        note=("sits in a repeat; several equally good placements"
              if len(starts) > 1 else ""),
    )


def oriented_trimmed(alignment: "ReadAlignment") -> Tuple[str, List[int]]:
    """The read's bases and qualities in the frame the CIGAR refers to.

    The read is oriented first and trimmed second, so on a reverse-strand
    read the trim window has to be mirrored.  Getting this wrong shifts every
    called base, which is why it lives here rather than at each call site.
    """
    sequence = alignment.read.sequence.upper()
    quality = list(alignment.read.quality or [])
    if alignment.strand < 0:
        sequence = coords.reverse_complement(sequence)
        quality = list(reversed(quality))

    low, high = alignment.trimmed
    if high > low and (low or high < len(alignment.read.sequence)):
        if alignment.strand < 0:
            total = len(alignment.read.sequence)
            low, high = total - high, total - low
        sequence = sequence[low:high]
        quality = quality[low:high] if quality else []
    return sequence, quality


@dataclass
class CoverageGap:
    start: int                  # 1-based inclusive
    end: int
    features: List[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class JunctionCheck:
    """Whether the reads actually crossed the seam between two features."""

    left: str
    right: str
    position: int               # 1-based reference coordinate of the boundary
    depth: int
    covered: bool

    def __repr__(self) -> str:
        state = "covered" if self.covered else "NOT COVERED"
        return f"<{self.left}|{self.right} @{self.position} {state} ({self.depth}x)>"


@dataclass
class CoverageReport:
    depth: List[int]
    gaps: List[CoverageGap]
    junctions: List[JunctionCheck]
    mean_depth: float
    placed: int
    unplaced: int

    @property
    def uncovered_bp(self) -> int:
        return sum(g.length for g in self.gaps)

    @property
    def uncovered_junctions(self) -> List[JunctionCheck]:
        return [j for j in self.junctions if not j.covered]


def coverage(
    alignments: Sequence[ReadAlignment],
    record: Record,
    *,
    junction_margin: int = JUNCTION_MARGIN,
) -> CoverageReport:
    """Per-base depth, the gaps, and whether each feature junction was read."""
    n = len(record)
    depth = [0] * n
    placed = 0
    for alignment in alignments:
        if not alignment.placed:
            continue
        placed += 1
        for i in range(alignment.start, alignment.end):
            depth[i % n] += 1

    gaps: List[CoverageGap] = []
    i = 0
    while i < n:
        if depth[i] == 0:
            j = i
            while j < n and depth[j] == 0:
                j += 1
            overlapping = sorted({
                f.name for f in record.features_overlapping(i, j)
            })
            gaps.append(CoverageGap(i + 1, j, overlapping))
            i = j
        else:
            i += 1

    # Every feature boundary is a checkpoint: the seam between a vector and an
    # insert is the single most common place for a construct to be wrong, and
    # the easiest place for sequencing to stop short.
    junctions: List[JunctionCheck] = []
    ordered = record.sorted_features()
    for index, feature in enumerate(ordered):
        for boundary, neighbour in (
            (feature.start, "upstream"), (feature.end % n, "downstream")
        ):
            window = [
                depth[(boundary + d) % n]
                for d in range(-junction_margin, junction_margin + 1)
            ]
            others = [
                f.name for f in record.features_at(boundary) if f.name != feature.name
            ]
            junctions.append(
                JunctionCheck(
                    left=feature.name,
                    right=others[0] if others else neighbour,
                    position=boundary + 1,
                    depth=min(window) if window else 0,
                    covered=bool(window) and min(window) > 0,
                )
            )

    return CoverageReport(
        depth=depth, gaps=gaps, junctions=junctions,
        mean_depth=sum(depth) / n if n else 0.0,
        placed=placed, unplaced=len(alignments) - placed,
    )


def variants_from_reads(
    alignments: Sequence[ReadAlignment],
    record: Record,
    *,
    min_quality: int = MIN_QUALITY,
    edge_margin: int = EDGE_MARGIN,
) -> List[Variant]:
    """Call variants from reads, masking low-quality and edge positions.

    Without the quality mask a noisy trace tail produces a stream of confident
    nonsense, which is worse than no result at all.
    """
    from .variants import (CIGAR_RE, DELETION, INSERTION, SNV,
                           _flag_artifact, _left_normalise,
                           annotate_consequences)

    n = len(record)
    reference = record.sequence
    found: Dict[Tuple[str, int, str, str], Variant] = {}

    for alignment in alignments:
        if not alignment.placed or alignment.ambiguous_positions:
            continue
        sequence, quality = oriented_trimmed(alignment)

        ref_i = alignment.start
        query_i = 0
        for count, op in CIGAR_RE.findall(alignment.cigar):
            count = int(count)
            if op in ("=", "M"):
                ref_i += count
                query_i += count
                continue
            usable = _quality_ok(
                quality, query_i, count, min_quality, edge_margin, len(sequence)
            )
            if op == "X" and usable:
                for d in range(count):
                    position = (ref_i + d) % n
                    variant = Variant(
                        SNV, position + 1, reference[position],
                        sequence[query_i + d],
                    )
                    found.setdefault(
                        (variant.kind, variant.position, variant.ref, variant.alt),
                        variant,
                    )
            if op == "X":
                ref_i += count
                query_i += count
            elif op == "D":
                if usable:
                    deleted = "".join(
                        reference[(ref_i + d) % n] for d in range(count))
                    at, deleted, _ = _left_normalise(reference, ref_i % n, deleted, "")
                    variant = Variant(DELETION, at + 1, deleted, "")
                    found.setdefault(
                        (variant.kind, variant.position, variant.ref, variant.alt),
                        variant,
                    )
                ref_i += count
            elif op == "I":
                if usable:
                    at, _, inserted = _left_normalise(
                        reference, ref_i % n, "", sequence[query_i : query_i + count])
                    variant = Variant(INSERTION, at + 1, "", inserted)
                    found.setdefault(
                        (variant.kind, variant.position, variant.ref, variant.alt),
                        variant,
                    )
                query_i += count

    variants = list(found.values())
    for variant in variants:
        _flag_artifact(variant, reference)
        variant.consequences = annotate_consequences(variant, record)
    return sorted(variants, key=lambda v: v.position)


def _quality_ok(
    quality: Sequence[int], offset: int, count: int,
    min_quality: int, edge_margin: int, read_length: int,
) -> bool:
    if not quality:
        return True                 # FASTA carries no quality; trust it
    if offset < edge_margin or offset + count > read_length - edge_margin:
        return False
    window = quality[max(0, offset - 2) : offset + count + 2]
    if not window:
        return False
    return sum(window) / len(window) >= min_quality
