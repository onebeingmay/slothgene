"""PCR simulation.

The search is **3'-anchored**: find exact matches of the primer's 3'-terminal
bases, then walk 5' allowing mismatches. That is not a shortcut, it is the
biology -- a polymerase extends only from a base-paired 3' end, so a mismatch
there kills the primer while a mismatched or entirely unmatched 5' region does
not. Anchoring on the 3' end therefore models real priming, costs one pass per
primer, and hands back the unmatched 5' **tail** for free.

Tails are the normal case, not an edge case: the reference data contains a
44 nt forward primer whose 5' half carries an NheI site and a Kozak sequence.
Tm is always computed on the **annealed** portion alone -- including a tail
inflates it by ten degrees or more and is a classic way to design a primer
that does not work.

Defaults are taken from the hybridisation parameters SnapGene stores inside
the reference `.dna` file, so results line up with the tool users are
migrating from::

    minContinuousMatchLen=10  allowMismatch=1
    minMeltingTemperature=40  minimumFivePrimeAnnealing=15
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from ..seq import coords
from ..seq.dseq import Dseq
from ..seq.feature import (Feature, Segment, reframe,
                           unwrapped_segments)
from ..seq.record import Primer, Record
from . import tm as thermo

ANCHOR_LENGTH = 10          # SnapGene: minContinuousMatchLen
MAX_MISMATCHES = 1          # SnapGene: allowMismatch
MIN_ANNEAL = 15             # SnapGene: minimumFivePrimeAnnealing
MIN_TM = 40.0               # SnapGene: minMeltingTemperature
TERMINAL_GUARD = 3          # a mismatch this close to the 3' end blocks priming


@dataclass
class BindingSite:
    """Where a primer anneals, and how well."""

    primer: Primer
    strand: int                 # +1 primes rightward, -1 primes leftward
    anneal_start: int           # template footprint, 0-based half-open
    anneal_end: int
    three_prime: int            # template position of the 3'-most base
    tail: str                   # unannealed 5' bases, incorporated into the product
    mismatches: List[int] = field(default_factory=list)  # offsets from the 3' end
    tm: float = 0.0             # of the annealed portion only

    @property
    def annealed(self) -> int:
        return self.anneal_end - self.anneal_start

    @property
    def has_tail(self) -> bool:
        return bool(self.tail)

    def __repr__(self) -> str:
        arrow = "->" if self.strand > 0 else "<-"
        tail = f" +{len(self.tail)}nt tail" if self.tail else ""
        mm = f" {len(self.mismatches)}mm" if self.mismatches else ""
        return (f"<{self.primer.name} {arrow} {self.anneal_start + 1}-"
                f"{self.anneal_end} Tm{self.tm:.0f}{tail}{mm}>")


@dataclass
class Amplicon:
    """A predicted PCR product."""

    sequence: str
    forward: BindingSite
    reverse: BindingSite
    template: str = ""
    spans_origin: bool = False
    features: List[Feature] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.sequence)

    def as_dseq(self) -> Dseq:
        """PCR products are blunt and **unphosphorylated**.

        That is not a detail: it is why a raw product will not blunt-ligate
        into a vector without kinase treatment.
        """
        return Dseq.from_string(self.sequence, circular=False)

    def __repr__(self) -> str:
        wrap = " (crosses origin)" if self.spans_origin else ""
        return (f"<Amplicon {len(self)} bp {self.forward.primer.name} x "
                f"{self.reverse.primer.name}{wrap}>")


@dataclass
class PCRResult:
    products: List[Amplicon]
    forward_sites: List[BindingSite]
    reverse_sites: List[BindingSite]
    warnings: List[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return len(self.products) == 1 and not any(
            w.startswith("No ") for w in self.warnings
        )

    def __repr__(self) -> str:
        return f"<PCRResult {len(self.products)} product(s), {len(self.warnings)} warning(s)>"


def _scan(sequence: str, circular: bool, reach: int) -> str:
    return sequence + sequence[: min(reach, len(sequence))] if circular else sequence


def find_binding_sites(
    primer: Primer | str,
    template: str,
    *,
    circular: bool = True,
    anchor: int = ANCHOR_LENGTH,
    max_mismatches: int = MAX_MISMATCHES,
    min_anneal: int = MIN_ANNEAL,
    min_tm: float = MIN_TM,
) -> List[BindingSite]:
    """Every place a primer could prime, on either strand."""
    if isinstance(primer, str):
        primer = Primer(name="primer", sequence=primer)
    seq = primer.sequence.upper()
    n = len(template)
    if len(seq) < anchor or n == 0:
        return []

    scan = _scan(template, circular, len(seq) + anchor)
    sites: List[BindingSite] = []
    seen: set = set()

    for strand in (1, -1):
        probe = seq[-anchor:]
        if strand == -1:
            probe = coords.reverse_complement(probe)
        start = scan.find(probe)
        while start != -1:
            site = _extend(
                primer, seq, scan, start, strand, n, circular,
                anchor, max_mismatches, min_anneal, min_tm,
            )
            if site is not None:
                key = (site.strand, site.anneal_start, site.anneal_end)
                if key not in seen:
                    seen.add(key)
                    sites.append(site)
            start = scan.find(probe, start + 1)

    sites.sort(key=lambda s: (-s.annealed, -s.tm))
    return sites


def _extend(
    primer: Primer, seq: str, scan: str, hit: int, strand: int,
    n: int, circular: bool, anchor: int, max_mismatches: int,
    min_anneal: int, min_tm: float,
) -> Optional[BindingSite]:
    """Walk 5' from an anchored 3' end, tolerating mismatches."""
    length = len(seq)

    # Place the primer's 3'-most base, then project the whole primer onto the
    # template. `offset(i)` is where primer base i would sit.
    if strand == 1:
        three_prime = hit + anchor - 1
        def offset(i: int) -> int:
            return three_prime - (length - 1 - i)
    else:
        three_prime = hit
        def offset(i: int) -> int:
            return three_prime + (length - 1 - i)

    # Walk 3' -> 5' recording, for each primer base, whether it pairs.
    paired: List[bool] = []
    consecutive = 0
    for i in range(length - 1, -1, -1):
        pos = offset(i)
        if pos < 0 or pos >= len(scan):
            break
        expected = seq[i] if strand == 1 else coords.complement(seq[i])
        if scan[pos] == expected:
            paired.append(True)
            consecutive = 0
        else:
            from_three_prime = len(paired)
            if from_three_prime < TERMINAL_GUARD:
                return None          # a 3'-terminal mismatch blocks extension
            consecutive += 1
            if consecutive >= 2:
                break                # two in a row: annealing has clearly ended
            paired.append(False)

    # A mismatch at the 5' boundary is where the TAIL starts, not an internal
    # mismatch -- so trim them off before counting. Without this the search
    # silently eats one base of a 5' tail and reports it as annealed.
    while paired and not paired[-1]:
        paired.pop()

    mismatches = [i for i, ok in enumerate(paired) if not ok]
    # Too many mismatches does not mean there is no site: it means the walk
    # ran past where annealing stopped and into the 5' tail, which is under
    # no obligation to match anything.  Give back the longest 3' stretch that
    # still reads as annealing and call the rest tail.  Rejecting outright
    # loses a tailed primer whose tail happens to match a few bases.
    while len(mismatches) > max_mismatches:
        paired = paired[: mismatches[-1]]
        while paired and not paired[-1]:
            paired.pop()
        mismatches = [i for i, ok in enumerate(paired) if not ok]
    # A base in the tail that happens to pair looks like an internal
    # mismatch holding a two-base island onto the 5' end.  When the
    # outermost mismatch sits right against the boundary, the boundary is
    # really further in, and the island is tail.
    if (mismatches and len(paired) < length
            and len(paired) - 1 - mismatches[-1] <= 2):
        paired = paired[: mismatches[-1]]
        while paired and not paired[-1]:
            paired.pop()
        mismatches = [i for i, ok in enumerate(paired) if not ok]
    annealed_len = len(paired)

    if annealed_len < min_anneal:
        return None

    tail = seq[: length - annealed_len]
    annealed_seq = seq[length - annealed_len :]
    melting = thermo.tm(annealed_seq)
    if melting < min_tm:
        return None

    if strand == 1:
        anneal_start, anneal_end = three_prime - annealed_len + 1, three_prime + 1
    else:
        anneal_start, anneal_end = three_prime, three_prime + annealed_len

    if not circular and (anneal_start < 0 or anneal_end > n):
        return None
    if circular:
        anneal_start %= n
        anneal_end = anneal_start + annealed_len
        three_prime %= n

    return BindingSite(
        primer=primer, strand=strand,
        anneal_start=anneal_start, anneal_end=anneal_end,
        three_prime=three_prime, tail=tail,
        mismatches=mismatches, tm=melting,
    )


def pcr(
    template: Record | str,
    forward: Primer | str,
    reverse: Primer | str,
    *,
    circular: Optional[bool] = None,
    max_product: Optional[int] = None,
    **search,
) -> PCRResult:
    """Simulate a PCR, reporting every plausible product.

    On a circular template **every** forward/reverse pair yields some product,
    because the polymerase can always go the long way round; ``max_product``
    is what keeps that from being nonsense. Products that cross the origin are
    legitimate (inverse PCR for site-directed mutagenesis works exactly that
    way) and are flagged rather than hidden.
    """
    if isinstance(template, Record):
        record, sequence = template, template.sequence
        is_circular = record.circular
    else:
        record, sequence = None, str(template).upper()
        is_circular = bool(circular)
    if circular is not None:
        is_circular = circular
    n = len(sequence)
    limit = max_product or n

    if isinstance(forward, str):
        forward = Primer("forward", forward)
    if isinstance(reverse, str):
        reverse = Primer("reverse", reverse)

    fwd_sites = [
        s for s in find_binding_sites(forward, sequence, circular=is_circular, **search)
        if s.strand == 1
    ]
    rev_sites = [
        s for s in find_binding_sites(reverse, sequence, circular=is_circular, **search)
        if s.strand == -1
    ]

    warnings: List[str] = []
    if not fwd_sites:
        warnings.append(f"No binding site for {forward.name}")
    if not rev_sites:
        warnings.append(f"No binding site for {reverse.name}")
    if len(fwd_sites) > 1:
        warnings.append(
            f"{forward.name} binds {len(fwd_sites)} places: "
            + ", ".join(str(s.anneal_start + 1) for s in fwd_sites[:6])
        )
    if len(rev_sites) > 1:
        warnings.append(
            f"{reverse.name} binds {len(rev_sites)} places: "
            + ", ".join(str(s.anneal_start + 1) for s in rev_sites[:6])
        )

    dimer = thermo.heterodimer(forward.sequence, reverse.sequence)
    if dimer.concerning:
        warnings.append(
            f"primer pair may dimerise (dG {dimer.dg:.1f} kcal/mol)"
        )

    products: List[Amplicon] = []
    for f in fwd_sites:
        for r in rev_sites:
            left = f.anneal_start
            right = r.anneal_end
            if is_circular:
                span = coords.span_length(left % n, right % n, n)
                if span == 0:
                    span = n
            else:
                if right <= left:
                    continue
                span = right - left
            if span > limit:
                continue
            # The polymerase copies the *primers*, not the template they sat
            # on: a mismatched base, a restriction site added on a tail or a
            # mutagenesis primer all end up in the product as written.  Only
            # the stretch between the two annealing regions comes from the
            # template.
            inner_length = span - f.annealed - r.annealed
            if inner_length < 0:
                continue                # the two primers overlap each other
            inner = coords.circular_slice(
                sequence, f.anneal_end % n, (f.anneal_end + inner_length) % n,
                is_circular) if is_circular else sequence[f.anneal_end:r.anneal_start]
            body = (f.primer.sequence + inner
                    + coords.reverse_complement(r.primer.sequence))
            spans_origin = is_circular and (left % n) + span > n
            amplicon = Amplicon(
                sequence=body, forward=f, reverse=r,
                template=record.name if record else "",
                spans_origin=spans_origin,
            )
            if record is not None:
                amplicon.features = _carry_features(record, left % n, span, len(f.tail))
            products.append(amplicon)

    products.sort(key=len)
    if len(products) > 1:
        warnings.append(
            f"{len(products)} possible products: "
            + ", ".join(f"{len(p)} bp" for p in products[:6])
        )
    return PCRResult(products, fwd_sites, rev_sites, warnings)


def _carry_features(
    record: Record, start: int, span: int, tail_offset: int
) -> List[Feature]:
    """Move the template's annotations onto the product, clipping at the edges."""
    n = len(record)
    out: List[Feature] = []
    frames = (-n, 0, n) if record.circular else (0,)
    for f in record.features:
        # A joined feature crossing the origin has pieces from two turns of
        # the circle; laid out on a line they clip like anything else.
        unwrapped = unwrapped_segments(f, n) if f.is_multi_segment else None
        if unwrapped:
            f_start, f_end = unwrapped[0][0], unwrapped[-1][1]
        else:
            f_start, f_end = f.span
            if f.wraps:
                f_end += n
        if unwrapped:
            # One emission per frame: an inverse PCR opening the molecule
            # inside an intron severs the CDS, and the two exons end up at
            # opposite ends of the product rather than spliced together.
            for shift in frames:
                s, e = f_start + shift, f_end + shift
                lo, hi = max(s, start), min(e, start + span)
                if hi <= lo:
                    continue
                kept = []
                for us, ue, seg in unwrapped:
                    a, b = max(us + shift, lo), min(ue + shift, hi)
                    if b > a:
                        kept.append(Segment(
                            a - start + tail_offset, b - start + tail_offset,
                            color=seg.color, translated=seg.translated,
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
                    joined=f.joined and len(kept) > 1,
                )
                if sum(len(x) for x in kept) < len(f):
                    reframe(moved, lost_5)
                out.append(moved)
            continue
        for shift in frames:
            s, e = f_start + shift, f_end + shift
            lo, hi = max(s, start), min(e, start + span)
            if hi <= lo:
                continue
            clipped = Feature.from_span(
                f.name, lo - start + tail_offset, hi - start + tail_offset,
                span + tail_offset, type=f.type, strand=f.strand,
                qualifiers=dict(f.qualifiers),
            )
            if (hi - lo) < (e - s):
                reframe(clipped, max(0, lo - s) if f.strand >= 0
                        else max(0, e - hi))
            for seg in clipped.segments:
                seg.color = f.color
            out.append(clipped)
            # No break: an inverse PCR opening the circle inside a feature
            # leaves one half at each end of the product, and stopping at
            # the first frame threw the 5' half away.
    return out
