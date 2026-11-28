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
from itertools import permutations
from typing import Dict, List, Optional, Sequence, Tuple

from ..design import tm as thermo
from ..seq.coords import reverse_complement
from ..seq.dseq import Dseq
from ..seq.feature import Feature
from ..seq.record import Record
from .ligation import MAX_FRAGMENTS, Part, Product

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


def _repeat_risks(
    parts: Sequence[Part], min_homology: int, max_homology: int = MAX_HOMOLOGY
) -> List[MisassemblyRisk]:
    """Flag k-mers shared by more than one place across the whole part set.

    A homology arm is only unambiguous if its sequence occurs once. Indexing
    every part on both strands at the arm length finds the cases where it does
    not -- which, for a plasmid full of tandem operators, is the normal case.
    """
    index: Dict[str, List[str]] = {}
    for part in parts:
        for strand_name, seq in (
            (part.name, part.seq.watson),
            (f"{part.name} (reverse)", reverse_complement(part.seq.watson)),
        ):
            for end_name, probe in (
                ("start", seq[:min_homology]), ("end", seq[-min_homology:]),
            ):
                if len(probe) < min_homology:
                    continue
                index.setdefault(probe, []).append(f"{strand_name} {end_name}")

    risks: List[MisassemblyRisk] = []
    for probe, places in index.items():
        if len(places) > 1:
            risks.append(
                MisassemblyRisk(
                    "alternative_junction",
                    f"the {min_homology} bp arm {probe} appears at "
                    f"{len(places)} ends: {', '.join(places[:4])}",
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


def _assemble(order: Sequence[Part], min_homology: int, max_homology: int
              ) -> Optional[Tuple[str, List[Overlap], List[Feature]]]:
    """Glue an ordered set of fragments into a circle, or give up."""
    overlaps: List[Overlap] = []
    sequence = order[0].seq.watson
    features: List[Feature] = []
    for f in order[0].features:
        features.append(f)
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
        for f in current.features:
            start, end = f.span
            moved = Feature.from_span(
                f.name, start + base, end + base, base + len(current) + 1,
                type=f.type, strand=f.strand, qualifiers=dict(f.qualifiers),
            )
            for seg in moved.segments:
                seg.color = f.color
            features.append(moved)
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
    return sequence[:-closing], overlaps, features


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
    for tail in permutations(rest):
        order = [first] + list(tail)
        built = _assemble(order, min_homology, max_homology)
        if built is None:
            continue
        sequence, overlaps, features = built
        key = min(sequence, reverse_complement(sequence))
        if key in seen:
            continue
        seen.add(key)
        all_overlaps.extend(overlaps)
        products.append(
            Product(
                parts=[(p.name, 1) for p in order],
                seq=Dseq.from_string(sequence, circular=True),
                circular=True, features=features,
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
        warnings.append(
            f"no circular product: the fragments do not share {min_homology} bp "
            f"of terminal homology all the way round"
        )
    elif len(products) > 1:
        warnings.append(
            f"{len(products)} different circular products are possible; the "
            f"reaction is not specific"
        )

    products.sort(key=len, reverse=True)
    return GibsonResult(products, all_overlaps, risks, warnings)
