"""Aligning a sequencing result to a circular reference.

A whole-plasmid assembly comes back starting at an arbitrary position and
possibly reverse-complemented, because a circle has no canonical beginning.
So before anything can be compared, the rotation and the strand have to be
recovered.

The method is a k-mer vote, with one refinement that does most of the work:
**only k-mers that occur exactly once in the reference are used as anchors.**
That automatically excludes repeats -- the seven tandem tet operators and the
shared LTR arms in these plasmids -- which are precisely the positions that
would otherwise cast confident votes for the wrong offset.

Failure is a first-class outcome. If the vote has no clear winner the answer
is :data:`NO_CONFIDENT_ALIGNMENT`, never a quietly garbage alignment: being
told "this does not look like your plasmid" is useful, and a 40% identity
alignment is not.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import edlib

from ..seq.coords import normalize, reverse_complement, rotate

DEFAULT_K = 16
MIN_SUPPORT = 25            # anchors agreeing before a placement is believed
PEAK_RATIO = 10.0           # winning bin versus the background

#: Fraction of the shorter sequence that must anchor consistently.
#:
#: Absolute support is not enough. Two different plasmids built on the same
#: backbone -- a pair of lentiviral vectors sharing AmpR, ori, the LTRs, WPRE
#: and RRE -- produce thousands of genuinely agreeing anchors at a consistent
#: offset. That homology is real, but the construct is not the same one, and
#: reporting a confident placement would invite a meaningless alignment.
#: Measured on real pairs: a clean sub-fragment anchors 100%, a true match
#: 95%, a rearranged recombinant derived from the reference 50% -- while two
#: *different* plasmids built on the same lentiviral backbone reach 33%, and a
#: more distant relative 20%. The threshold sits in the gap between 33% and
#: 50%, with margin on both sides.
MIN_SUPPORT_FRACTION = 0.40
SMOOTH_WINDOW = 50          # indels smear the true offset across nearby bins


@dataclass
class Placement:
    """Where and how a query sits on a circular reference."""

    strand: int
    offset: int                 # reference position the query's first base maps to
    support: int                # agreeing unique anchors
    confident: bool
    multimer: int = 1           # 2 when the assembly is a head-to-tail dimer
    note: str = ""

    def __repr__(self) -> str:
        if not self.confident:
            return f"<Placement UNCONFIDENT support={self.support} {self.note}>"
        strand = "+" if self.strand > 0 else "-"
        multi = f" x{self.multimer}" if self.multimer > 1 else ""
        return f"<Placement {strand}{self.offset} support={self.support}{multi}>"


NO_CONFIDENT_ALIGNMENT = Placement(
    strand=0, offset=0, support=0, confident=False,
    note="no consistent k-mer support; is this the right reference?",
)


def unique_anchors(reference: str, k: int = DEFAULT_K) -> Dict[str, int]:
    """Reference k-mers that occur exactly once, wrapped around the origin.

    Dropping repeated k-mers is what makes the vote trustworthy. On the
    reference plasmids here roughly 93% of positions survive at k=16, which is
    ample, and the discarded 7% are exactly the repeats.
    """
    n = len(reference)
    if n < k:
        return {}
    doubled = reference + reference[: k - 1]
    counts: Counter = Counter()
    for i in range(n):
        counts[doubled[i : i + k]] += 1
    return {
        doubled[i : i + k]: i
        for i in range(n)
        if counts[doubled[i : i + k]] == 1
    }


def _vote(anchors: Dict[str, int], query: str, k: int, n: int) -> Counter:
    votes: Counter = Counter()
    for j in range(len(query) - k + 1):
        pos = anchors.get(query[j : j + k])
        if pos is not None:
            votes[(pos - j) % n] += 1
    return votes


def _smooth_argmax(votes: Counter, n: int, window: int) -> Tuple[int, int, float]:
    """Best offset after a circular box filter, with its background level."""
    if not votes:
        return 0, 0, 0.0
    totals: Dict[int, int] = {}
    for offset in list(votes):
        total = 0
        for d in range(-window, window + 1):
            total += votes.get((offset + d) % n, 0)
        totals[offset] = total
    # Ties happen when an indel splits the votes; prefer the offset that
    # actually carried votes over a neighbour that only borrowed them.
    best = max(totals, key=lambda o: (totals[o], votes.get(o, 0)))
    # The background must be measured over EVERY offset, not just those that
    # received a vote. A clean match puts nearly all votes on one offset, so a
    # median taken over voted offsets alone equals the peak and the ratio test
    # would reject exactly the alignments it is meant to accept.
    values = sorted(totals.values())
    padded = [0] * max(0, n - len(values)) + values
    background = padded[len(padded) // 2]
    return best, totals[best], float(background)


def _longest_run_midpoint(
    anchors: Dict[str, int], query: str, k: int, n: int, offset: int
) -> int:
    """A query position safely inside a long stretch of agreement.

    Linearising a circle inside an indel splits that indel across both ends of
    the alignment and produces junk at the join. Cutting in the middle of the
    longest agreeing run avoids it.
    """
    agreeing = [
        j for j in range(len(query) - k + 1)
        if anchors.get(query[j : j + k]) is not None
        and (anchors[query[j : j + k]] - j) % n == offset
    ]
    if not agreeing:
        return 0
    best_start = best_len = 0
    run_start = agreeing[0]
    previous = agreeing[0]
    for j in agreeing[1:]:
        if j - previous > k:
            if previous - run_start > best_len:
                best_start, best_len = run_start, previous - run_start
            run_start = j
        previous = j
    if previous - run_start > best_len:
        best_start, best_len = run_start, previous - run_start
    return best_start + best_len // 2


def detect_placement(
    reference: str,
    query: str,
    *,
    k: int = DEFAULT_K,
    min_support: int = MIN_SUPPORT,
) -> Placement:
    """Recover the strand and rotation of a whole-plasmid assembly."""
    n = len(reference)
    if n < k or len(query) < k:
        return NO_CONFIDENT_ALIGNMENT

    anchors = unique_anchors(reference, k)
    if not anchors:
        return NO_CONFIDENT_ALIGNMENT

    best: Optional[Tuple[int, int, int, float]] = None
    for strand, oriented in ((1, query), (-1, reverse_complement(query))):
        votes = _vote(anchors, oriented, k, n)
        offset, support, background = _smooth_argmax(votes, n, SMOOTH_WINDOW)
        if best is None or support > best[2]:
            best = (strand, offset, support, background)

    strand, offset, support, background = best
    expected = max(1, min(n, len(query)) - k + 1)
    fraction = support / expected

    if support < min_support or support < PEAK_RATIO * max(background, 1):
        return Placement(
            strand=strand, offset=offset, support=support, confident=False,
            note=(f"only {support} anchors agree"
                  if support < min_support else "no clear winning offset"),
        )
    if fraction < MIN_SUPPORT_FRACTION:
        return Placement(
            strand=strand, offset=offset, support=support, confident=False,
            note=(f"only {fraction:.0%} of the sequence anchors to this "
                  f"reference — related, but not the same construct"),
        )

    # A dimeric assembly votes equally at two offsets n/2 apart.
    multimer = 1
    ratio = len(query) / n
    if ratio >= 1.8 and abs(ratio - round(ratio)) < 0.15:
        multimer = int(round(ratio))

    return Placement(strand, offset, support, True, multimer=multimer)


@dataclass
class Alignment:
    """A query aligned to a circular reference."""

    reference: str
    query: str
    placement: Placement
    cigar: str = ""
    edit_distance: int = -1
    rotated_reference: str = ""
    oriented_query: str = ""
    ref_rotation: int = 0
    note: str = ""

    @property
    def aligned(self) -> bool:
        return self.placement.confident and self.edit_distance >= 0

    @property
    def identity(self) -> float:
        if not self.aligned:
            return 0.0
        span = max(len(self.rotated_reference), len(self.oriented_query))
        return max(0.0, 1.0 - self.edit_distance / span) if span else 0.0

    def __repr__(self) -> str:
        if not self.aligned:
            return f"<Alignment unaligned: {self.note or self.placement.note}>"
        return (f"<Alignment {self.identity:.4%} identity, "
                f"{self.edit_distance} differences>")


def align_circular(
    reference: str, query: str, *, k: int = DEFAULT_K, **kw
) -> Alignment:
    """Align a whole-plasmid assembly to a circular reference.

    edlib is used rather than a dynamic-programming traceback because it is
    bit-parallel and needs memory linear in the sequence length: a full
    12 kb x 12 kb matrix would be 144 million cells, which is the wrong way to
    answer this question.
    """
    reference = reference.upper()
    query = query.upper()
    n = len(reference)
    placement = detect_placement(reference, query, k=k, **kw)
    if not placement.confident:
        return Alignment(reference, query, placement, note=placement.note)

    oriented = query if placement.strand > 0 else reverse_complement(query)
    if placement.multimer > 1:
        oriented = oriented[: len(oriented) // placement.multimer]

    anchors = unique_anchors(reference, k)
    cut = _longest_run_midpoint(anchors, oriented, k, n, placement.offset)
    oriented = oriented[cut:] + oriented[:cut]
    ref_rotation = normalize(placement.offset + cut, n)
    rotated_reference = rotate(reference, ref_rotation)

    result = edlib.align(
        oriented, rotated_reference, mode="NW", task="path",
        additionalEqualities=[("N", b) for b in "ACGT"],
    )
    return Alignment(
        reference=reference, query=query, placement=placement,
        cigar=result.get("cigar") or "",
        edit_distance=int(result.get("editDistance", -1)),
        rotated_reference=rotated_reference,
        oriented_query=oriented,
        ref_rotation=ref_rotation,
        note=("assembly looks like a head-to-tail multimer; one copy aligned"
              if placement.multimer > 1 else ""),
    )
