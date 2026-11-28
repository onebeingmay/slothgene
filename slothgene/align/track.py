"""Projecting an aligned read onto reference coordinates.

A CIGAR describes an alignment as a walk over two sequences at once, which is
compact but useless for display: to draw a read beneath a reference you need
to know, for **each reference base**, what the read said there.

That projection is what this module produces. Deletions become a gap
character so the columns stay aligned, and insertions are held aside keyed by
the reference position they sit before -- there is no column for them, which
is exactly why they are easy to lose and worth modelling explicitly.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

from ..seq import coords
from .reads import ReadAlignment
from .variants import CIGAR_RE

GAP = "-"


@dataclass
class ReadTrack:
    """One read laid out against the reference, ready to draw."""

    name: str
    strand: int
    start: int                      # 0-based reference position of the first column
    bases: str                      # one character per reference position
    quality: List[int] = field(default_factory=list)
    insertions: Dict[int, str] = field(default_factory=dict)
    mismatches: List[int] = field(default_factory=list)
    identity: float = 1.0
    trimmed: bool = False
    note: str = ""

    @property
    def end(self) -> int:
        return self.start + len(self.bases)

    def base_at(self, position: int) -> Optional[str]:
        offset = position - self.start
        if 0 <= offset < len(self.bases):
            return self.bases[offset]
        return None

    def __repr__(self) -> str:
        arrow = "+" if self.strand > 0 else "-"
        return (f"<ReadTrack {self.name} {arrow}{self.start + 1}-{self.end} "
                f"{len(self.mismatches)} mismatch(es)>")


def build_track(
    alignment: ReadAlignment, reference: str, *, circular: bool = True
) -> Optional[ReadTrack]:
    """Expand one alignment into reference-coordinate columns."""
    if not alignment.placed or not alignment.cigar:
        return None

    n = len(reference)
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

    columns: List[str] = []
    column_quality: List[int] = []
    insertions: Dict[int, str] = {}
    mismatches: List[int] = []

    ref_i = alignment.start
    query_i = 0
    for count, op in CIGAR_RE.findall(alignment.cigar):
        count = int(count)
        if op in ("=", "M", "X"):
            for d in range(count):
                base = sequence[query_i + d] if query_i + d < len(sequence) else "N"
                columns.append(base)
                column_quality.append(
                    quality[query_i + d] if query_i + d < len(quality) else -1
                )
                if op == "X" or base != reference[(ref_i + d) % n]:
                    mismatches.append(ref_i + d)
            ref_i += count
            query_i += count
        elif op == "D":
            columns.extend(GAP * count)
            column_quality.extend([-1] * count)
            ref_i += count
        elif op == "I":
            # No reference column exists for inserted bases, so they are kept
            # against the position they precede rather than silently dropped.
            inserted = sequence[query_i : query_i + count]
            insertions[ref_i] = insertions.get(ref_i, "") + inserted
            query_i += count

    return ReadTrack(
        name=alignment.read.name,
        strand=alignment.strand,
        start=alignment.start,
        bases="".join(columns),
        quality=column_quality,
        insertions=insertions,
        mismatches=mismatches,
        identity=alignment.identity,
        trimmed=bool(low or high < len(alignment.read.sequence)),
        note=alignment.note,
    )


def build_tracks(
    alignments: Sequence[ReadAlignment], reference: str, *, circular: bool = True
) -> List[ReadTrack]:
    """Expand several alignments, dropping any that could not be placed."""
    out = []
    for alignment in alignments:
        track = build_track(alignment, reference, circular=circular)
        if track is not None:
            out.append(track)
    out.sort(key=lambda t: (t.start, -len(t.bases)))
    return out


def pack_rows(tracks: Sequence[ReadTrack], length: int, gap: int = 6) -> List[List[int]]:
    """Assign tracks to display rows so none overlap.

    Greedy first-fit by start position. Reads that wrap the origin occupy the
    end and the beginning of the same row, so the check is done on normalised
    intervals.
    """
    rows: List[List[int]] = []
    occupied: List[List[tuple]] = []
    for index, track in enumerate(sorted(
        range(len(tracks)), key=lambda i: tracks[i].start
    )):
        item = tracks[track]
        spans = coords.split_at_origin(
            item.start % length, item.end % length if item.end != length else length,
            length,
        ) or [(item.start % length, length)]
        placed = False
        for row_index, used in enumerate(occupied):
            if all(
                not (s < e2 + gap and s2 < e + gap)
                for s, e in spans for s2, e2 in used
            ):
                used.extend(spans)
                rows[row_index].append(track)
                placed = True
                break
        if not placed:
            occupied.append(list(spans))
            rows.append([track])
    return rows
