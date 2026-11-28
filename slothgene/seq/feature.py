"""Sequence features.

A :class:`Feature` is GenBank-shaped (it has a feature *key* like ``CDS`` or
``promoter`` plus free-form qualifiers) but carries the two things GenBank
handles poorly and SnapGene relies on:

* **multiple segments** -- a feature drawn as several joined pieces, each with
  its own colour and its own "is this piece translated" flag;
* **origin crossing** -- on a circular plasmid a feature may start near the end
  of the sequence and continue past position 0.

Segments are always stored **non-wrapping**: a feature that crosses the origin
is held as two segments split at the origin, with :attr:`Feature.wraps` set.
That keeps every consumer (renderers, extractors, digest) free of special
cases, while :attr:`Feature.span` still reports the original wrapping extent.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

from . import coords

FORWARD = 1
REVERSE = -1


@dataclass
class Segment:
    """One contiguous, non-wrapping piece of a feature, on the forward strand."""

    start: int                      # 0-based, inclusive
    end: int                        # 0-based, exclusive
    color: Optional[str] = None     # "#rrggbb" as carried by SnapGene
    translated: bool = False
    name: Optional[str] = None

    def __post_init__(self) -> None:
        if self.end < self.start:
            raise ValueError(
                f"Segment({self.start}, {self.end}) wraps; split it at the origin first"
            )

    def __len__(self) -> int:
        return self.end - self.start

    def as_tuple(self) -> Tuple[int, int]:
        return self.start, self.end


@dataclass
class Feature:
    """An annotated region of a sequence."""

    name: str
    type: str = "misc_feature"
    segments: List[Segment] = field(default_factory=list)
    strand: int = FORWARD
    qualifiers: Dict[str, Any] = field(default_factory=dict)
    wraps: bool = False
    detection: Optional[str] = None   # e.g. "exactProteinMatch"
    source: Optional[str] = None      # provenance, for harvested features
    identity: Optional[float] = None  # set by the annotator for fuzzy hits

    # -- construction ----------------------------------------------------

    @classmethod
    def from_span(
        cls,
        name: str,
        start: int,
        end: int,
        length: int,
        *,
        type: str = "misc_feature",
        strand: int = FORWARD,
        color: Optional[str] = None,
        **kw: Any,
    ) -> "Feature":
        """Build a feature from a possibly-wrapping ``[start, end)`` span."""
        pieces = coords.split_at_origin(start, end, length)
        if not pieces:
            raise ValueError(f"empty span [{start}, {end}) on length {length}")
        return cls(
            name=name,
            type=type,
            segments=[Segment(s, e, color=color) for s, e in pieces],
            strand=strand,
            wraps=coords.wraps(start, end),
            **kw,
        )

    # -- geometry --------------------------------------------------------

    @property
    def start(self) -> int:
        """Forward-strand start of the feature (its 5' end when ``strand == +1``)."""
        return self.segments[0].start

    @property
    def end(self) -> int:
        """Forward-strand end, exclusive. Less than :attr:`start` when wrapping."""
        return self.segments[-1].end

    @property
    def span(self) -> Tuple[int, int]:
        """``(start, end)`` in the original, possibly-wrapping sense."""
        return self.start, self.end

    def __len__(self) -> int:
        return sum(len(s) for s in self.segments)

    @property
    def color(self) -> Optional[str]:
        for s in self.segments:
            if s.color:
                return s.color
        return None

    @property
    def is_multi_segment(self) -> bool:
        """True if genuinely joined, as opposed to merely split by the origin."""
        return len(self.segments) > 1 and not self.wraps

    def covers(self, position: int) -> bool:
        return any(s.start <= position < s.end for s in self.segments)

    def overlaps(self, other: "Feature", length: int) -> bool:
        return coords.overlaps(self.span, other.span, length)

    # -- sequence --------------------------------------------------------

    def extract(self, seq: str, circular: bool = True) -> str:
        """Return the feature's sequence, oriented 5'->3' along its own strand."""
        parts = [seq[s.start : s.end] for s in self.segments]
        out = "".join(parts)
        if self.strand == REVERSE:
            out = coords.reverse_complement(out)
        return out

    def translation(self, seq: str, table: int = 1) -> str:
        """Translate the feature; falls back to the stored qualifier if present."""
        stored = self.qualifiers.get("translation")
        if stored:
            return stored
        from Bio.Seq import Seq

        nt = self.extract(seq)
        codon_start = int(self.qualifiers.get("codon_start", 1) or 1)
        nt = nt[codon_start - 1 :]
        nt = nt[: len(nt) - len(nt) % 3]
        return str(Seq(nt).translate(table=table))

    # -- transforms ------------------------------------------------------

    def shifted(self, delta: int, length: int) -> "Feature":
        """Return a copy translated by ``delta`` around a circle of ``length``."""
        s, e = coords.shift_interval(self.start, self.end, delta, length)
        new = Feature.from_span(
            self.name, s, e, length,
            type=self.type, strand=self.strand,
            qualifiers=dict(self.qualifiers), detection=self.detection,
            source=self.source, identity=self.identity,
        )
        # Preserve per-segment colours where the segment count is unchanged.
        if len(new.segments) == len(self.segments):
            for ns, os_ in zip(new.segments, self.segments):
                ns.color, ns.translated, ns.name = os_.color, os_.translated, os_.name
        else:
            c = self.color
            for ns in new.segments:
                ns.color = c
        return new

    def __repr__(self) -> str:
        arrow = ">" if self.strand == FORWARD else "<"
        wrap = " wrap" if self.wraps else ""
        segs = "+".join(f"{s.start}-{s.end}" for s in self.segments)
        return f"<Feature {self.name!r} {self.type} {arrow}{segs}{wrap}>"


def sort_features(features: List[Feature]) -> List[Feature]:
    """Stable ordering for display: by start, then longest first."""
    return sorted(features, key=lambda f: (f.start, -len(f), f.name))
