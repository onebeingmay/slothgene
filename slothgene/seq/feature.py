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
    #: Drawn as several pieces in its own right, as opposed to one span cut
    #: in two by the origin.  The two cannot share a flag: a joined feature
    #: that rotates across the origin is both at once, and reading it off
    #: the segment count loses every exon on the way back.
    joined: bool = False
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
        """Build a feature from a possibly-wrapping ``[start, end)`` span.

        A caller that counted past the end -- a primer binding across the
        origin reports ``end > length`` -- means the same span as one that
        wrapped it, so the end is brought back before anything is decided
        from it.  Left raw, the span looks non-wrapping and GenBank gets its
        two halves in the wrong order.
        """
        whole = end - start >= length > 0       # covers the circle exactly
        if end > length:
            end = coords.normalize(end, length)
        pieces = coords.split_at_origin(start, end, length)
        if not pieces and whole:
            # Back on its own start: the whole circle, not nothing.
            pieces = [(start, length), (0, start)] if start else [(0, length)]
        if not pieces:
            raise ValueError(f"empty span [{start}, {end}) on length {length}")
        return cls(
            name=name,
            type=type,
            segments=[Segment(s, e, color=color) for s, e in pieces],
            strand=strand,
            wraps=len(pieces) > 1,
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

    def __post_init__(self) -> None:
        if len(self.segments) < 2:
            return
        # Pieces that step backwards have crossed the origin, whoever built
        # them; saying so here keeps every consumer from having to work it
        # out again.
        if any(b.start < a.start
               for a, b in zip(self.segments, self.segments[1:])):
            self.wraps = True
        if self.joined:
            return
        # Two pieces meeting at the origin are one span cut in half; any
        # other arrangement is a feature genuinely drawn in pieces.
        self.joined = not (len(self.segments) == 2 and self.wraps
                           and self.segments[1].start == 0)

    @property
    def is_multi_segment(self) -> bool:
        """True if genuinely joined, as opposed to merely split by the origin."""
        return self.joined or (len(self.segments) > 1 and not self.wraps)

    def covers(self, position: int) -> bool:
        return any(s.start <= position < s.end for s in self.segments)

    def overlaps(self, other: "Feature", length: int) -> bool:
        # Segment against segment, as ``Record.features_overlapping`` does:
        # the outer span of a spliced feature also covers its introns, which
        # it does not, so two genes interleaved on a circle would read as
        # overlapping when they share no base.
        return any(coords.overlaps((a.start, a.end), (b.start, b.end), length)
                   for a in self.segments for b in other.segments)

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
        if self.is_multi_segment:
            # Moving the outer span instead swallows the gaps between the
            # pieces, turning a feature drawn as three exons into one box
            # over everything between the first and the last.
            moved: List[Segment] = []
            for seg in self.segments:
                a, b = coords.shift_interval(seg.start, seg.end, delta, length)
                for x, y in coords.split_at_origin(a, b, length) or [(a, b)]:
                    moved.append(Segment(x, y, color=seg.color,
                                         translated=seg.translated,
                                         name=seg.name))
            # Two pieces that now touch and look alike were one piece
            # before the origin cut them apart; put them back together.
            merged: List[Segment] = []
            for seg in moved:
                last = merged[-1] if merged else None
                if (last and last.end == seg.start
                        and (last.color, last.translated, last.name)
                        == (seg.color, seg.translated, seg.name)):
                    last.end = seg.end
                else:
                    merged.append(seg)
            moved = merged
            # Deliberately not sorted otherwise: the pieces are already in
            # the order they are read, and sorting by position moves
            # whichever exon crossed the origin to the front, which reads as
            # a different protein.
            return Feature(
                name=self.name, type=self.type, segments=moved,
                strand=self.strand, qualifiers=dict(self.qualifiers),
                wraps=any(b.start < a.start for a, b in zip(moved, moved[1:])),
                joined=self.joined,
                detection=self.detection, source=self.source,
                identity=self.identity,
            )
        if len(self) >= length:
            # A whole-circle feature reads as start == end, which
            # ``shift_interval`` cannot tell from an empty one.
            s = coords.normalize(self.start + delta, length)
            e = s + length
        else:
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


def unwrapped_segments(feature: "Feature", length: int):
    """The segments laid out on a line instead of a circle.

    A joined feature that crosses the origin has pieces that step backwards,
    and clipping those against a window compares coordinates from two
    different turns of the circle.  Walking them in reading order and adding
    a lap each time they wrap puts them all in one frame.
    """
    out = []
    add = 0
    previous = -1
    for seg in feature.segments:
        if previous >= 0 and seg.start < previous:
            add += length
        out.append((seg.start + add, seg.end + add, seg))
        previous = seg.start
    return out


def reframe(feature: Feature, lost_5: int) -> None:
    """Mark a feature that lost part of itself as the stub it now is.

    The stored translation is of the whole gene, so left alone a 127 bp
    piece of a CDS still reports all 317 residues.  And whatever was cut
    off the 5' end moves the reading frame, which is what `codon_start` is
    for.
    """
    feature.qualifiers.pop("translation", None)
    feature.qualifiers["slothgene_truncated"] = "true"
    if lost_5 > 0:
        was = int(feature.qualifiers.get("codon_start", 1) or 1) - 1
        feature.qualifiers["codon_start"] = (was - lost_5) % 3 + 1


def sort_features(features: List[Feature]) -> List[Feature]:
    """Stable ordering for display: by start, then longest first."""
    return sorted(features, key=lambda f: (f.start, -len(f), f.name))
