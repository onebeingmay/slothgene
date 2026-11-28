"""Restriction digestion of circular and linear molecules.

The whole correctness story is in one observation: with a staggered cut the
two strands are severed at *different* positions, so a fragment's Watson and
Crick intervals are offset from one another.  Slicing each strand
independently with the same wrap-aware extraction therefore produces correct
overhangs **and** correct behaviour across the origin, with no special cases
for either.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence

from ..seq import coords
from ..seq.dseq import Dseq
from ..seq.feature import (Feature, Segment, reframe,
                           unwrapped_segments)
from ..seq.record import Record
from . import methylation
from .enzyme import CutSite, Enzyme, find_sites, resolve_all


@dataclass
class Fragment:
    """One product of a digest, with real ends."""

    seq: Dseq
    start: int                                  # position in the parent molecule
    end: int
    features: List[Feature] = field(default_factory=list)
    left_cut: Optional[CutSite] = None
    right_cut: Optional[CutSite] = None
    parent: str = ""

    def __len__(self) -> int:
        return len(self.seq.watson)

    @property
    def is_circular(self) -> bool:
        return self.seq.circular

    @property
    def wraps_origin(self) -> bool:
        # A single cut leaves one piece that runs the whole way round, so it
        # crosses the origin unless the cut was sitting on it.
        if len(self) == self.end - self.start:
            return False
        return self.start >= self.end

    def describe_ends(self) -> str:
        lk, ls = self.seq.left_end()
        rk, rs = self.seq.right_end()
        left = f"{self.left_cut.enzyme.name} {lk}{ls}" if self.left_cut else lk
        right = f"{self.right_cut.enzyme.name} {rk}{rs}" if self.right_cut else rk
        return f"{left} .. {right}"

    def __repr__(self) -> str:
        return f"<Fragment {len(self)} bp [{self.describe_ends()}]>"


@dataclass
class Digest:
    """The result of cutting a record with one or more enzymes."""

    record: Record
    enzymes: List[Enzyme]
    sites: List[CutSite]
    fragments: List[Fragment]
    blocked: List[tuple] = field(default_factory=list)   # (CutSite, MethylationCall)

    @property
    def lengths(self) -> List[int]:
        return sorted((len(f) for f in self.fragments), reverse=True)

    @property
    def cut_count(self) -> int:
        return len(self.sites)

    def __repr__(self) -> str:
        names = "+".join(e.name for e in self.enzymes)
        return f"<Digest {names}: {len(self.fragments)} fragments {self.lengths}>"


def _lift_features(
    record: Record, start: int, end: int
) -> List[Feature]:
    """Carry features onto a fragment spanning ``[start, end)`` of the parent.

    Each feature is tested in three translated frames so that a feature
    crossing the origin, an extraction crossing the origin, and both at once
    are all handled by the same comparison.  Partially covered features are
    clipped and marked.
    """
    n = len(record)
    # ``start == end`` on a circle means the whole molecule (one cut), not an
    # empty span, which is what span_length() reports for it.
    length = (coords.span_length(start, end, n) or n) if record.circular else end - start
    out: List[Feature] = []
    frames = (-n, 0, n) if record.circular else (0,)

    for f in record.features:
        # A joined feature that crosses the origin has pieces from two turns
        # of the circle; laid out on a line they clip like anything else.
        unwrapped = unwrapped_segments(f, n) if f.is_multi_segment else None
        if unwrapped:
            f_start, f_end = unwrapped[0][0], unwrapped[-1][1]
        else:
            f_start, f_end = f.span
            if f.wraps:
                f_end += n
        if unwrapped:
            # One emission per frame.  A cut inside an intron leaves the two
            # exons on opposite ends of the linear piece: gathered into one
            # feature they would read as a spliced CDS running 3' to 5'.
            for shift in frames:
                s, e = f_start + shift, f_end + shift
                lo, hi = max(s, start), min(e, start + length)
                if hi <= lo:
                    continue
                kept = []
                for us, ue, seg in unwrapped:
                    a, b = max(us + shift, lo), min(ue + shift, hi)
                    if b > a:
                        kept.append(Segment(a - start, b - start,
                                            color=seg.color,
                                            translated=seg.translated,
                                            name=seg.name))
                if not kept:
                    continue
                lost_5 = (
                    sum(max(0, min(ue + shift, lo) - (us + shift))
                        for us, ue, _ in unwrapped) if f.strand >= 0
                    else sum(max(0, (ue + shift) - max(us + shift, hi))
                             for us, ue, _ in unwrapped))
                moved = Feature(
                    name=f.name, type=f.type, segments=kept,
                    strand=f.strand, qualifiers=dict(f.qualifiers),
                    # One surviving piece is no longer drawn in parts.
                    joined=f.joined and len(kept) > 1,
                    detection=f.detection, source=f.source,
                    identity=f.identity,
                )
                if sum(len(x) for x in kept) < len(f):
                    reframe(moved, lost_5)
                out.append(moved)
            continue
        for shift in frames:
            s, e = f_start + shift, f_end + shift
            lo, hi = max(s, start), min(e, start + length)
            if hi <= lo:
                continue
            clipped = Feature.from_span(
                f.name, lo - start, hi - start, max(length, 1),
                type=f.type, strand=f.strand,
                qualifiers=dict(f.qualifiers), source=f.source,
            )
            if (hi - lo) < (e - s):
                reframe(clipped, max(0, lo - s) if f.strand >= 0
                        else max(0, e - hi))
            for seg in clipped.segments:
                seg.color = f.color
            out.append(clipped)
    return out


def digest(
    record: Record,
    enzymes: Sequence[str | Enzyme],
    *,
    respect_methylation: bool = True,
    lift_features: bool = True,
) -> Digest:
    """Cut ``record`` with ``enzymes``.

    When ``respect_methylation`` is set, sites blocked by the Dam/Dcm state
    recorded on the molecule are reported separately and do not cut.
    """
    # "EcoRI, EcoRI" and "BsmBI, Esp3I" name one enzyme twice; cutting the
    # same bond twice invents a second copy of the whole molecule.
    resolved = list({e.name: e for e in resolve_all(enzymes)}.values())
    sequence = record.sequence
    n = len(sequence)
    circular = record.circular
    dam = bool(record.annotations.get("dam", False))
    dcm = bool(record.annotations.get("dcm", False))

    sites: List[CutSite] = []
    blocked: List[tuple] = []
    for enz in resolved:
        for site in find_sites(enz, sequence, circular):
            if respect_methylation:
                verdict = methylation.call(
                    enz.name, site.site_start, enz.site_length, sequence,
                    circular=circular, dam=dam, dcm=dcm,
                )
                if not verdict.cuts:
                    blocked.append((site, verdict))
                    continue
            sites.append(site)

    sites.sort(key=lambda c: (c.watson_cut, c.enzyme.name))
    # Two enzymes reading the same site cut it in different places, but only
    # the first one to arrive finds a site to cut: afterwards there is no
    # intact site left.  Keeping both pairs a few bases of one strand with
    # most of the other.
    def recognition(cut: CutSite):
        return (cut.site_start,
                coords.normalize(cut.site_start + cut.enzyme.site_length, n))

    def staggered(cut: CutSite):
        """The bases held between the two nicks, walking the circle.

        A Type IIS enzyme reaches outside its own site, so two sites that do
        not touch can still be breaking the same bases -- and whichever goes
        first takes the other's substrate with it.
        """
        start = cut.watson_cut if cut.delta > 0 else cut.crick_cut
        start = coords.normalize(start, n)
        return start, abs(cut.delta)

    def same_bases(a: CutSite, b: CutSite) -> bool:
        """Whether two cuts are breaking the same bases."""
        wide_a, wide_b = abs(a.delta), abs(b.delta)
        if not wide_a and not wide_b:
            # Blunt cuts have no width at all; only the very same bond is a
            # clash, and saying otherwise would make a cut at position 0
            # swallow the whole molecule.
            return a.watson_cut % n == b.watson_cut % n
        if not wide_a or not wide_b:
            blunt, cut = (a, b) if not wide_a else (b, a)
            start, width = staggered(cut)
            return 0 < (blunt.watson_cut % n - start) % n < width
        start_a, width_a = staggered(a)
        start_b, width_b = staggered(b)
        return coords.overlaps(
            (start_a, coords.normalize(start_a + width_a, n) or n),
            (start_b, coords.normalize(start_b + width_b, n) or n), n)

    kept: List[CutSite] = []
    for site in sites:
        clash = any(
            coords.overlaps(recognition(site), recognition(other), n)
            or same_bases(site, other)
            for other in kept
        )
        if not clash:
            kept.append(site)
    sites = kept

    fragments: List[Fragment] = []

    if not sites:
        whole = Dseq.from_string(sequence, circular=circular)
        fragments.append(
            Fragment(
                seq=whole, start=0, end=n, parent=record.name,
                features=list(record.features) if lift_features else [],
            )
        )
        return Digest(record, resolved, sites, fragments, blocked)

    def take(a: int, b: int) -> str:
        """Forward-strand slice that wraps when the molecule is circular."""
        if circular:
            span = coords.span_length(a % n, b % n, n) if (a % n) != (b % n) else n
            return "".join(sequence[(a + i) % n] for i in range(span))
        return sequence[a:b]

    if circular:
        pairs = [(sites[i], sites[(i + 1) % len(sites)]) for i in range(len(sites))]
    else:
        boundaries: List[Optional[CutSite]] = [None] + list(sites) + [None]
        pairs = list(zip(boundaries[:-1], boundaries[1:]))

    for left, right in pairs:
        w_start = left.watson_cut if left else 0
        w_end = right.watson_cut if right else n
        c_start = left.crick_cut if left else 0
        c_end = right.crick_cut if right else n

        watson = take(w_start, w_end)
        crick_fwd = take(c_start, c_end)
        from ..seq.coords import reverse_complement
        crick = reverse_complement(crick_fwd)
        ovhg = (left.delta if left else 0)

        features = (
            _lift_features(record, w_start % n if circular else w_start,
                           w_end % n if circular else w_end)
            if lift_features else []
        )
        fragments.append(
            Fragment(
                seq=Dseq(watson, crick, ovhg),
                start=w_start % n if circular else w_start,
                # A piece finishing on the last base ends at n, not at 0:
                # brought inside the molecule it reads as crossing the
                # origin, which is the one thing it does not do.
                end=(w_end % n or n) if circular else w_end,
                features=features,
                left_cut=left,
                right_cut=right,
                parent=record.name,
            )
        )

    return Digest(record, resolved, sites, fragments, blocked)
