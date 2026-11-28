"""Ligation: which fragments can be joined, in what order and orientation.

Each fragment enters the search twice, once per orientation, and an edge runs
from one orientation-node to another when the first one's right end matches
the second one's left end. Because ends are keyed in the top-strand frame
(see :mod:`slothgene.assembly.ends`) that match is a dictionary lookup.

Circular products are simple cycles through that graph, linear products are
simple paths, with the rule that using either orientation of a fragment
consumes the whole fragment.

The search is factorial in the worst case, so it is capped -- and when the cap
bites, that is **reported** rather than quietly returning a short list.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import permutations
from typing import Dict, List, Optional, Sequence, Tuple

from ..enzymes.enzyme import Enzyme, find_sites, load_enzymes
from ..seq.coords import reverse_complement
from ..seq.dseq import Dseq
from ..seq.feature import Feature, Segment
from ..seq.record import Record
from .ends import End, Seal, compatible, left_end, right_end, seal

MAX_FRAGMENTS = 8           # beyond this, exhaustive search is hopeless
MAX_PRODUCTS = 64


@dataclass
class Part:
    """A fragment offered to an assembly."""

    name: str
    seq: Dseq
    phosphate_5: Optional[bool] = True
    features: List[Feature] = field(default_factory=list)
    origin: str = ""

    def __len__(self) -> int:
        return len(self.seq.watson)

    @property
    def left(self) -> End:
        return left_end(self.seq, phosphate=self.phosphate_5, origin=self.origin)

    @property
    def right(self) -> End:
        return right_end(self.seq, phosphate=self.phosphate_5, origin=self.origin)

    def reverse_complement(self) -> "Part":
        """The same molecule read from the other end, annotation and all.

        Turning it over makes Crick the new Watson strand, and on a sticky
        end the two strands are staggered: a feature mapped as though they
        lined up slides by the width of the overhang, which on a coding
        sequence is a frameshift.  Nothing catches it either, because
        flipping twice makes the same error in both directions.
        """
        crick_len, ovhg = len(self.seq.crick), self.seq.ovhg
        flipped: List[Feature] = []
        for f in self.features:
            moved = []
            for s in f.segments:
                low = max(0, min(crick_len, crick_len - s.end + ovhg))
                high = max(0, min(crick_len, crick_len - s.start + ovhg))
                if high > low:
                    moved.append(Segment(low, high, color=s.color,
                                         translated=s.translated, name=s.name))
            if not moved:
                continue            # it lived entirely on an end that is gone
            moved.reverse()         # back into ascending order
            flipped.append(Feature(
                name=f.name, type=f.type, segments=moved, strand=-f.strand,
                qualifiers=dict(f.qualifiers), detection=f.detection,
                joined=f.joined,
                source=f.source, identity=f.identity,
            ))
        return Part(
            name=self.name, seq=self.seq.rc(), phosphate_5=self.phosphate_5,
            features=flipped, origin=self.origin,
        )

    @classmethod
    def from_record(cls, record: Record, **kw) -> "Part":
        return cls(name=record.name, seq=record.seq,
                   features=list(record.features), **kw)

    def __repr__(self) -> str:
        return f"<Part {self.name} {len(self)} bp {self.left}..{self.right}>"


@dataclass
class Junction:
    """One seam in an assembled product."""

    upstream: str
    downstream: str
    end: End
    seal: Seal
    regenerated: List[str] = field(default_factory=list)
    destroyed: List[str] = field(default_factory=list)

    def __repr__(self) -> str:
        sites = f" regenerates {','.join(self.regenerated)}" if self.regenerated else ""
        return (f"<{self.upstream}|{self.downstream} {self.end.kind}"
                f"{self.end.bases} {self.seal.value}{sites}>")


@dataclass
class Product:
    """An assembled molecule."""

    parts: List[Tuple[str, int]]            # (name, orientation)
    seq: Dseq
    circular: bool
    #: Where each part begins in the product, 0-based; the seam before part
    #: ``i`` therefore sits at ``starts[i]``, and the closing seam at 0.
    starts: List[int] = field(default_factory=list)
    junctions: List[Junction] = field(default_factory=list)
    #: Gibson has no junctions to report, only the homology each seam rests
    #: on; it fills these instead, in the same order round the circle.
    overlaps: List = field(default_factory=list)
    features: List[Feature] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.seq.watson)

    @property
    def layout(self) -> str:
        return " + ".join(
            f"{name}{'' if strand > 0 else ' (flipped)'}"
            for name, strand in self.parts
        )

    @property
    def transforms(self) -> bool:
        """A nicked circle still transforms; an unligated one does not."""
        return self.circular and all(
            j.seal is not Seal.NO_LIGATION for j in self.junctions
        )

    def as_record(self, name: str = "assembly") -> Record:
        return Record(seq=self.seq, name=name, features=list(self.features),
                      annotations={"topology": "circular" if self.circular else "linear"})

    def __repr__(self) -> str:
        shape = "circular" if self.circular else "linear"
        return f"<Product {len(self)} bp {shape}: {self.layout}>"


@dataclass
class LigationResult:
    products: List[Product]
    warnings: List[str] = field(default_factory=list)

    @property
    def circular(self) -> List[Product]:
        return [p for p in self.products if p.circular]

    def __repr__(self) -> str:
        return (f"<LigationResult {len(self.circular)} circular, "
                f"{len(self.products) - len(self.circular)} linear>")


# -- junction chemistry ----------------------------------------------------

def _junction_sites(
    upstream: Dseq, downstream: Dseq, enzymes: Sequence[Enzyme], window: int = 12
) -> List[str]:
    """Recognition sites present across a newly made seam."""
    tail = upstream.watson[-window:]
    head = downstream.watson[:window]
    seam = tail + head
    found = []
    for enz in enzymes:
        for site in find_sites(enz, seam, circular=False):
            # Only count a site that actually spans the join.
            if site.site_start < len(tail) < site.site_start + enz.site_length:
                found.append(enz.name)
                break
    return sorted(set(found))


def _watchlist(parts: Sequence[Part]) -> List[Enzyme]:
    """Enzymes worth checking at a junction: those that made these ends."""
    names = {p.origin for p in parts if p.origin}
    table = load_enzymes()
    return [table[n] for n in names if n in table]


# -- assembly search -------------------------------------------------------

def _orientations(part: Part) -> List[Tuple[Part, int]]:
    if part.seq.circular:
        return []
    forward = (part, 1)
    reverse = (part.reverse_complement(), -1)
    return [forward, reverse]


def _join(parts: Sequence[Tuple[Part, int]], circular: bool,
          watch: Sequence[Enzyme]) -> Optional[Product]:
    """Build the molecule for one ordering, or None if it cannot be made."""
    sequence = parts[0][0].seq
    junctions: List[Junction] = []
    features: List[Feature] = []
    starts: List[int] = [0]
    offset = 0
    for f in parts[0][0].features:
        features.append(f.shifted(0, max(1, len(parts[0][0]))))
    offset = len(parts[0][0])

    for (previous, _), (current, strand) in zip(parts, parts[1:]):
        ok, _ = sequence.can_join(current.seq)
        if not ok:
            return None
        right = right_end(sequence, phosphate=previous.phosphate_5)
        left = current.left
        junctions.append(
            Junction(previous.name, current.name, left, seal(right, left),
                     regenerated=_junction_sites(sequence, current.seq, watch))
        )
        for f in current.features:
            if f.is_multi_segment:
                # Each piece slides along on its own; the outer span would
                # take the gaps between them with it.
                features.append(Feature(
                    name=f.name, type=f.type, strand=f.strand,
                    qualifiers=dict(f.qualifiers), joined=f.joined,
                    segments=[Segment(s.start + offset, s.end + offset,
                                      color=s.color, translated=s.translated,
                                      name=s.name)
                              for s in f.segments],
                ))
                continue
            start, end = f.span
            moved = Feature.from_span(
                f.name, start + offset, end + offset, offset + len(current) + 1,
                type=f.type, strand=f.strand, qualifiers=dict(f.qualifiers),
            )
            for seg in moved.segments:
                seg.color = f.color
            features.append(moved)
        sequence = sequence + current.seq
        starts.append(offset)
        offset += len(current)

    if circular:
        last, _ = parts[-1]
        first, _ = parts[0]
        right = right_end(sequence, phosphate=last.phosphate_5)
        left = first.left
        if not compatible(right, left):
            return None
        junctions.append(
            Junction(last.name, first.name, left, seal(right, left),
                     regenerated=_junction_sites(sequence, first.seq, watch))
        )
        try:
            sequence = sequence.looped()
        except ValueError:
            return None

    return Product(
        parts=[(p.name, s) for p, s in parts], seq=sequence,
        circular=circular, starts=starts, junctions=junctions, features=features,
    )


def ligate(
    parts: Sequence[Part | Record],
    *,
    circular_only: bool = False,
    allow_blunt: bool = True,
    allow_self: bool = True,
    max_products: int = MAX_PRODUCTS,
) -> LigationResult:
    """Enumerate the molecules a set of fragments can form.

    Every ordering and orientation is tried, which is factorial -- acceptable
    for the handful of fragments a real ligation involves, and capped so a
    mistake cannot hang the process.
    """
    resolved: List[Part] = [
        p if isinstance(p, Part) else Part.from_record(p) for p in parts
    ]
    warnings: List[str] = []
    if len(resolved) > MAX_FRAGMENTS:
        warnings.append(
            f"{len(resolved)} fragments is too many to search exhaustively; "
            f"only the first {MAX_FRAGMENTS} were used"
        )
        resolved = resolved[:MAX_FRAGMENTS]

    watch = _watchlist(resolved)
    products: List[Product] = []
    truncated = False

    # Self-circularisation of a single fragment.
    if allow_self:
        for part in resolved:
            if part.seq.circular:
                continue
            if compatible(part.right, part.left):
                if not allow_blunt and part.right.is_blunt:
                    continue
                product = _join([(part, 1)], circular=True, watch=watch)
                if product is not None:
                    product.warnings.append(
                        f"{part.name} can circularise on its own"
                    )
                    products.append(product)

    for size in range(2, len(resolved) + 1):
        for chosen in permutations(range(len(resolved)), size):
            if chosen[0] != min(chosen):
                continue            # a cycle has no privileged starting point
            options = [_orientations(resolved[i]) for i in chosen]
            for combo in _product_of(options):
                if not allow_blunt and any(
                    p.right.is_blunt or p.left.is_blunt for p, _ in combo
                ):
                    continue
                for circular in (True, False):
                    if circular_only and not circular:
                        continue
                    built = _join(combo, circular=circular, watch=watch)
                    if built is None:
                        continue
                    products.append(built)
                    if len(products) >= max_products:
                        truncated = True
                        break
                if truncated:
                    break
            if truncated:
                break
        if truncated:
            break

    if truncated:
        warnings.append(
            f"search stopped at {max_products} products; the list is incomplete"
        )

    products = _deduplicate(products)
    products.sort(key=lambda p: (not p.circular, -len(p)))
    return LigationResult(products, warnings)


def _product_of(options: Sequence[Sequence[Tuple[Part, int]]]):
    if not options:
        yield []
        return
    head, *rest = options
    for choice in head:
        for tail in _product_of(rest):
            yield [choice] + list(tail)


def _canonical(product: Product) -> str:
    """A rotation- and strand-independent signature, for deduplication."""
    watson = product.seq.watson
    if product.circular:
        # Generators, not lists: materialising every rotation of a 15 kb
        # product costs half a gigabyte for a string we throw away.
        doubled = watson + watson
        flipped = reverse_complement(watson)
        doubled_rc = flipped + flipped
        length = len(watson)
        return min(
            min(doubled[i : i + length] for i in range(length)),
            min(doubled_rc[i : i + length] for i in range(length)),
        )
    return min(watson, reverse_complement(watson))


def _deduplicate(products: Sequence[Product]) -> List[Product]:
    seen: Dict[Tuple[bool, str], Product] = {}
    for product in products:
        key = (product.circular, _canonical(product))
        if key not in seen:
            seen[key] = product
    return list(seen.values())
