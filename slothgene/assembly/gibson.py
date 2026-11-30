"""Gibson / HiFi assembly, and the ways it goes wrong.

Fragments join where their ends share sequence, so the mechanics are easy:
find the overlap, glue, check the circle closes. The part worth building
carefully is **ambiguity**.

Exonuclease chew-back does not know which copy of a repeat it is looking at.
If a homology arm matches in more than one place, the reaction has more than
one product, and the one you wanted may be the minority. The reference
plasmid here carries seven identical tet operators inside 200 bp, so this is
not a theoretical concern for these constructs.

Honest limits: real Gibson tolerates mismatches, and sometimes works with
arms shorter than the nominal minimum. Exact matching is the right model for
planning, and the risks are *flagged* rather than scored -- this does not
predict success rates.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import permutations, product as combinations_of
from typing import Dict, List, Optional, Sequence, Tuple

from ..design import tm as thermo
from ..seq.coords import reverse_complement
from ..seq.dseq import Dseq
from ..seq.feature import Feature, Segment, reframe
from ..seq.record import Record
from .ligation import MAX_FRAGMENTS, Part, Product

#: NEB HiFi assembles from 15-20 bp of shared end; 20 is the shortest
#: arm worth designing, and the shortest worth accepting.
MIN_HOMOLOGY = 20
MAX_HOMOLOGY = 80
MIN_JUNCTION_TM = 48.0          # HiFi assembly wants the arms to anneal


@dataclass
class Overlap:
    """Shared sequence between the end of one fragment and the start of another."""

    upstream: str               # part name
    downstream: str
    length: int
    sequence: str
    tm: float = 0.0

    def __repr__(self) -> str:
        return (f"<{self.upstream}->{self.downstream} {self.length} bp "
                f"Tm{self.tm:.0f}>")


@dataclass
class MisassemblyRisk:
    """A place the reaction could join fragments the wrong way."""

    kind: str                   # repeat | alternative_junction | self_circularisation
    detail: str
    sequence: str = ""

    def __repr__(self) -> str:
        return f"<risk {self.kind}: {self.detail}>"


@dataclass
class GibsonResult:
    products: List[Product]
    overlaps: List[Overlap]
    risks: List[MisassemblyRisk] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    @property
    def circular(self) -> List[Product]:
        return [p for p in self.products if p.circular]

    @property
    def unambiguous(self) -> bool:
        return len(self.circular) == 1 and not self.risks

    def __repr__(self) -> str:
        return (f"<GibsonResult {len(self.circular)} circular product(s), "
                f"{len(self.risks)} risk(s)>")


def find_overlap(
    upstream: str, downstream: str,
    *, min_homology: int = MIN_HOMOLOGY, max_homology: int = MAX_HOMOLOGY,
) -> int:
    """Longest exact suffix of ``upstream`` that prefixes ``downstream``."""
    limit = min(max_homology, len(upstream), len(downstream))
    for size in range(limit, min_homology - 1, -1):
        if upstream[-size:] == downstream[:size]:
            return size
    return 0


#: How short an overlap is still worth naming when nothing closed.  Below
#: this a match between two random ends is unremarkable.
NEAR_MISS = 10


def _near_misses(parts: Sequence[Part], min_homology: int) -> List[str]:
    """Which ends nearly met, for a set of fragments that would not close.

    "They do not share 25 bp" is true of every pair that failed and names
    none of them.  What you need is which junction fell short and by how
    much: an arm trimmed to an orderable oligo length is short by a few
    bases at one end, not broken at all of them.
    """
    found: List[tuple] = []
    for up in parts:
        for down in parts:
            if up is down:
                continue
            for turned, seq in (
                (False, down.seq.watson),
                (True, reverse_complement(down.seq.watson)),
            ):
                size = find_overlap(up.seq.watson, seq, min_homology=NEAR_MISS,
                                    max_homology=min_homology - 1)
                if size:
                    found.append((size, up.name, down.name, turned))
    found.sort(reverse=True)
    return [
        f"{up} \u2192 {down}{' (reverse)' if turned else ''} share only "
        f"{size} bp; {min_homology} are needed"
        for size, up, down, turned in found[:3]
    ]


def _repeat_risks(
    parts: Sequence[Part], min_homology: int, max_homology: int = MAX_HOMOLOGY
) -> List[MisassemblyRisk]:
    """Flag k-mers shared by more than one place across the whole part set.

    A homology arm is only unambiguous if its sequence occurs once. Indexing
    every part on both strands at the arm length finds the cases where it does
    not -- which, for a plasmid full of tandem operators, is the normal case.
    """
    starts: Dict[str, List[str]] = {}
    ends: Dict[str, List[str]] = {}
    for part in parts:
        for strand_name, seq in (
            (part.name, part.seq.watson),
            (f"{part.name} (reverse)", reverse_complement(part.seq.watson)),
        ):
            for into, probe in (
                (starts, seq[:min_homology]), (ends, seq[-min_homology:]),
            ):
                if len(probe) < min_homology:
                    continue
                into.setdefault(probe, []).append(strand_name)

    risks: List[MisassemblyRisk] = []
    # An arm joins the part that ends with it to the part that starts with
    # it, so of course it is at two ends: that pair IS the junction, and
    # counting ends alone calls every working assembly ambiguous.  What makes
    # it ambiguous is having more than one way to make that join -- another
    # part starting with the same arm, or another ending with it.
    for probe in set(starts) | set(ends):
        after, before = starts.get(probe, []), ends.get(probe, [])
        if len(after) * len(before) <= 1:
            continue
        risks.append(
            MisassemblyRisk(
                "alternative_junction",
                f"the {min_homology} bp arm {probe} can join "
                f"{len(after) * len(before)} different ways: after "
                f"{' or '.join(before[:3])}, before {' or '.join(after[:3])}",
                probe,
            )
        )

    # An arm that also occurs INTERNALLY invites the reaction to skip
    # material. The qualifier matters: every arm necessarily appears at the end
    # of the fragment it is meant to join, so counting occurrences naively
    # flags the intended junction as a hazard. Only a copy that is neither a
    # prefix nor a suffix is a real alternative landing site.
    for part in parts:
        body = part.seq.watson
        for other in parts:
            arm = other.seq.watson[:min_homology]
            if len(arm) < min_homology:
                continue
            if _occurs_internally(body, arm, max_homology) or _occurs_internally(
                body, reverse_complement(arm), max_homology
            ):
                risks.append(
                    MisassemblyRisk(
                        "repeat",
                        f"the arm of {other.name} also occurs inside "
                        f"{part.name}; the reaction may join at the wrong copy",
                        arm,
                    )
                )
                break
    return risks


def _occurs_internally(body: str, probe: str, tolerance: int) -> bool:
    """True if ``probe`` appears away from both ends of ``body``.

    The tolerance matters. An arm is tested at ``min_homology`` but the real
    overlap may be longer, so the arm sits a little short of its fragment's
    end rather than flush against it. Without a terminal window the intended
    junction is reported as a hazard every single time.
    """
    start = body.find(probe)
    while start != -1:
        near_start = start <= tolerance
        near_end = start + len(probe) >= len(body) - tolerance
        if not near_start and not near_end:
            return True
        start = body.find(probe, start + 1)
    return False


#: How many orders to try before giving up on trying each part both ways.
ORIENTATION_BUDGET = 4096


def _search_size(n: int, ways: int) -> int:
    """Orders to try for ``n`` free parts, each placed ``ways`` ways round."""
    total = ways ** n
    for k in range(2, n + 1):
        total *= k
    return total


def _assemble(order: Sequence[Part], min_homology: int, max_homology: int
              ) -> Optional[Tuple[str, List[Overlap], List[Feature], List[int]]]:
    """Glue an ordered set of fragments into a circle, or give up."""
    overlaps: List[Overlap] = []
    starts: List[int] = [0]
    sequence = order[0].seq.watson
    # Copies, never the parts' own features: these get clipped below, and the
    # parts hold the live features of a cached document.
    features: List[Feature] = [_placed(f, 0, len(sequence)) for f in order[0].features]
    offset = len(sequence)

    for previous, current in zip(order, order[1:]):
        size = find_overlap(sequence, current.seq.watson,
                            min_homology=min_homology, max_homology=max_homology)
        if not size:
            return None
        shared = current.seq.watson[:size]
        overlaps.append(
            Overlap(previous.name, current.name, size, shared,
                    thermo.tm(shared) if len(shared) > 5 else 0.0)
        )
        addition = current.seq.watson[size:]
        base = offset - size
        starts.append(base)
        for f in current.features:
            features.append(_placed(f, base, base + len(current) + 1))
        sequence += addition
        offset = len(sequence)

    closing = find_overlap(sequence, order[0].seq.watson,
                           min_homology=min_homology, max_homology=max_homology)
    if not closing:
        return None
    shared = order[0].seq.watson[:closing]
    overlaps.append(
        Overlap(order[-1].name, order[0].name, closing, shared,
                thermo.tm(shared) if len(shared) > 5 else 0.0)
    )
    product = sequence[:-closing]
    size = len(product)
    # The closing homology is trimmed off the end, but those bases are not
    # gone: they are the same bases the circle starts with, which is what
    # made it close.  So anything annotated over the tail continues at the
    # origin rather than being cut short there.
    def moved(seg: Segment, a: int, b: int) -> Segment:
        return Segment(a, b, color=seg.color, translated=seg.translated,
                       name=seg.name)

    kept, seen = [], set()
    for f in features:
        if len(f) > size:
            # Longer than the circle it sits on, so there is no turn of the
            # circle it fits in; this one really is cut short.
            f.segments = [s for s in f.segments if s.start < size]
            if not f.segments:
                continue
            for seg in f.segments:
                seg.end = min(seg.end, size)
            reframe(f, 0)
        else:
            pieces: List[Segment] = []
            for s in f.segments:
                if s.start < size < s.end:
                    pieces += [moved(s, s.start, size), moved(s, 0, s.end - size)]
                elif s.start >= size:
                    pieces.append(moved(s, s.start - size, s.end - size))
                else:
                    pieces.append(s)
            f.segments = pieces
            f.wraps = any(b.start < a.start for a, b in zip(pieces, pieces[1:]))
        # The homology arm belongs to both the first part and the last, so
        # whatever is annotated on it arrives twice and lands on the same
        # bases both times.
        key = (f.name, f.type, f.strand,
               tuple(s.as_tuple() for s in f.segments))
        if key in seen:
            continue
        seen.add(key)
        kept.append(f)
    return product, overlaps, kept, starts


def _placed(f: Feature, base: int, length: int) -> Feature:
    """A copy of ``f`` moved ``base`` bases along a molecule of ``length``."""
    if f.is_multi_segment:
        # Each piece moves on its own; the gaps between them are the point.
        return Feature(
            name=f.name, type=f.type, strand=f.strand,
            qualifiers=dict(f.qualifiers),
            joined=f.joined,
            segments=[Segment(s.start + base, s.end + base, color=s.color,
                              translated=s.translated, name=s.name)
                      for s in f.segments],
        )
    start, end = f.span
    moved = Feature.from_span(
        f.name, start + base, end + base, max(length, 1),
        type=f.type, strand=f.strand, qualifiers=dict(f.qualifiers),
    )
    for seg in moved.segments:
        seg.color = f.color
    return moved


def gibson(
    parts: Sequence[Part | Record],
    *,
    min_homology: int = MIN_HOMOLOGY,
    max_homology: int = MAX_HOMOLOGY,
) -> GibsonResult:
    """Assemble fragments by terminal homology, reporting every product."""
    resolved: List[Part] = [
        p if isinstance(p, Part) else Part.from_record(p) for p in parts
    ]
    warnings: List[str] = []

    # A circle has no ends for the exonuclease to chew back; treating position
    # 0 as a pair of free ends invents a junction that cannot happen.
    closed = [
        p.name for p, original in zip(resolved, parts)
        if getattr(original, "circular", False) or p.seq.circular
    ]
    if closed:
        return GibsonResult(
            [], [], [],
            [f"{name} is circular; cut or amplify it first, because a closed "
             f"plasmid has no ends to assemble" for name in closed],
        )
    if len(resolved) > MAX_FRAGMENTS:
        warnings.append(
            f"{len(resolved)} fragments exceeds the search limit of "
            f"{MAX_FRAGMENTS}; only the first {MAX_FRAGMENTS} were used"
        )
        resolved = resolved[:MAX_FRAGMENTS]

    risks = _repeat_risks(resolved, min_homology, max_homology)
    products: List[Product] = []
    all_overlaps: List[Overlap] = []
    seen: set = set()

    first, *rest = resolved
    turns = (False, True)
    if _search_size(len(rest), 2) > ORIENTATION_BUDGET:
        turns = (False,)
        warnings.append(
            f"{len(resolved)} fragments is too many to try both orientations "
            f"of each; they were assembled as given")
    for tail in permutations(rest):
        for flipped in combinations_of(turns, repeat=len(tail)):
            order = [first] + [p.reverse_complement() if t else p
                               for p, t in zip(tail, flipped)]
            built = _assemble(order, min_homology, max_homology)
            if built is None:
                continue
            sequence, overlaps, features, starts = built
            key = min(sequence, reverse_complement(sequence))
            if key in seen:
                continue
            seen.add(key)
            all_overlaps.extend(overlaps)
            products.append(
                Product(
                    parts=[(first.name, 1)] + [
                        (p.name, -1 if t else 1) for p, t in zip(tail, flipped)],
                    seq=Dseq.from_string(sequence, circular=True),
                    circular=True, starts=starts, overlaps=list(overlaps),
                    features=features,
                )
            )

    for overlap in all_overlaps:
        if overlap.tm and overlap.tm < MIN_JUNCTION_TM:
            warnings.append(
                f"the {overlap.upstream}->{overlap.downstream} junction melts at "
                f"{overlap.tm:.0f}°C; HiFi assembly prefers above "
                f"{MIN_JUNCTION_TM:.0f}°C"
            )

    if not products:
        close = _near_misses(resolved, min_homology)
        warnings.append(
            f"no circular product: the fragments do not share {min_homology} bp "
            f"of terminal homology all the way round"
            + (" \u2014 " + "; ".join(close) if close else "")
        )
    elif len(products) > 1:
        warnings.append(
            f"{len(products)} different circular products are possible; the "
            f"reaction is not specific"
        )

    products.sort(key=len, reverse=True)
    return GibsonResult(products, all_overlaps, risks, warnings)
