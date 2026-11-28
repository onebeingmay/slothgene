"""A named sequence with its features -- the thing a user calls "a plasmid"."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Optional

from . import coords
from .dseq import Dseq
from .feature import Feature, Segment, sort_features


@dataclass
class Primer:
    """A stored oligo, as SnapGene keeps alongside a construct."""

    name: str
    sequence: str
    description: str = ""
    notes: str = ""

    def __len__(self) -> int:
        return len(self.sequence)


@dataclass
class Record:
    """A DNA molecule plus everything annotated on it."""

    seq: Dseq
    name: str = "unnamed"
    description: str = ""
    features: List[Feature] = field(default_factory=list)
    primers: List[Primer] = field(default_factory=list)
    annotations: Dict[str, Any] = field(default_factory=dict)
    path: Optional[str] = None

    # -- basics ----------------------------------------------------------

    @classmethod
    def from_string(
        cls, seq: str, name: str = "unnamed", circular: bool = False, **kw: Any
    ) -> "Record":
        return cls(seq=Dseq.from_string(seq, circular=circular), name=name, **kw)

    def __len__(self) -> int:
        return len(self.seq.watson)

    @property
    def circular(self) -> bool:
        return self.seq.circular

    @property
    def sequence(self) -> str:
        """The forward strand as a plain string."""
        return self.seq.watson

    def __repr__(self) -> str:
        topology = "circular" if self.circular else "linear"
        return (
            f"<Record {self.name!r} {len(self)} bp {topology} "
            f"{len(self.features)} features>"
        )

    # -- composition -----------------------------------------------------

    @property
    def gc(self) -> float:
        """GC fraction, ignoring ambiguity codes."""
        s = self.sequence.upper()
        gc = s.count("G") + s.count("C")
        at = s.count("A") + s.count("T")
        return gc / (gc + at) if gc + at else 0.0

    # -- feature access --------------------------------------------------

    def sorted_features(self) -> List[Feature]:
        return sort_features(self.features)

    def features_at(self, position: int) -> List[Feature]:
        """Every feature covering a base, outermost first."""
        hits = [f for f in self.features if f.covers(position)]
        return sorted(hits, key=lambda f: -len(f))

    def features_overlapping(self, start: int, end: int) -> List[Feature]:
        # Against the segments rather than the outer span: the span of a
        # spliced CDS also covers its introns, which it does not.
        return [
            f for f in self.features
            if any(coords.overlaps((s.start, s.end), (start, end), len(self))
                   for s in f.segments)
        ]

    def find_feature(self, name: str) -> Optional[Feature]:
        for f in self.features:
            if f.name == name:
                return f
        return None

    def add_feature(self, feature: Feature) -> Feature:
        self.features.append(feature)
        return feature

    # -- sequence access -------------------------------------------------

    def subsequence(self, start: int, end: int) -> str:
        """Extract ``[start, end)``, wrapping the origin when circular."""
        return coords.circular_slice(self.sequence, start, end, self.circular)

    def extract(self, feature: Feature) -> str:
        return feature.extract(self.sequence, self.circular)

    # -- transforms ------------------------------------------------------

    def rotated(self, offset: int) -> "Record":
        """Re-origin a circular record, carrying every feature with it."""
        if not self.circular:
            raise ValueError("only circular records can be rotated")
        n = len(self)
        offset = coords.normalize(offset, n)
        return Record(
            seq=self.seq.rotated(offset),
            name=self.name,
            description=self.description,
            features=[f.shifted(-offset, n) for f in self.features],
            primers=list(self.primers),
            annotations=dict(self.annotations),
            path=self.path,
        )

    def reverse_complement(self) -> "Record":
        """Flip the molecule, re-mapping and re-orienting every feature."""
        n = len(self)
        flipped: List[Feature] = []
        for f in self.features:
            if f.is_multi_segment:
                # Each piece turns over on its own; mapping the outer span
                # would swallow the gaps between them.
                pieces = [Segment(n - seg.end, n - seg.start, color=seg.color,
                                  translated=seg.translated, name=seg.name)
                          for seg in reversed(f.segments)]
                flipped.append(Feature(
                    name=f.name, type=f.type, segments=pieces,
                    strand=-f.strand, qualifiers=dict(f.qualifiers),
                    joined=f.joined,
                    detection=f.detection, source=f.source,
                    identity=f.identity,
                ))
                continue
            start, end = f.span
            new_start = coords.normalize(n - end, n)
            # A feature covering the whole circle flips to the whole circle;
            # one that began on the origin now ends there, which is n, not 0.
            new_end = (new_start + n if len(f) >= n
                       else coords.normalize(n - start, n) or n)
            nf = Feature.from_span(
                f.name, new_start, new_end, n,
                type=f.type, strand=-f.strand,
                qualifiers=dict(f.qualifiers), detection=f.detection,
                source=f.source, identity=f.identity,
            )
            c = f.color
            for s in nf.segments:
                s.color = c
            flipped.append(nf)
        return Record(
            seq=self.seq.rc(),
            name=self.name,
            description=self.description,
            features=flipped,
            primers=list(self.primers),
            annotations=dict(self.annotations),
            path=self.path,
        )

    def copy(self) -> "Record":
        import copy as _copy
        return _copy.deepcopy(self)
