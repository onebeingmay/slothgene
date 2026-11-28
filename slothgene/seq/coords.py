"""Circular coordinate arithmetic.

The single coordinate convention used everywhere inside slothgene:

* **0-based, half-open** ``[start, end)`` intervals,
* always expressed **on the forward strand**, with ``strand`` carried separately
  as ``+1`` / ``-1``,
* for a circular sequence of length ``L`` an interval may cross the origin, in
  which case ``start > end`` and the interval means ``[start, L) + [0, end)``.

Only the display / GenBank / SnapGene layers convert to 1-based inclusive.

Every piece of circular arithmetic in the codebase must go through this module.
Ad-hoc ``% length`` at call sites is how naive tools end up mis-reporting
features and digest fragments that cross the origin.
"""

from __future__ import annotations

from typing import Iterable, List, Sequence, Tuple

Interval = Tuple[int, int]


def normalize(pos: int, length: int) -> int:
    """Map any integer position onto ``[0, length)``."""
    if length <= 0:
        raise ValueError("length must be positive")
    return pos % length


def wraps(start: int, end: int) -> bool:
    """True if ``[start, end)`` crosses the origin (stored as ``start > end``)."""
    return start > end


def span_length(start: int, end: int, length: int) -> int:
    """Length of ``[start, end)``, accounting for an origin crossing.

    A full-circle interval is represented by ``start == end``; because that is
    ambiguous with an empty interval, callers that need a full circle should
    say so explicitly rather than relying on this function.
    """
    if start <= end:
        return end - start
    return (length - start) + end


def split_at_origin(start: int, end: int, length: int) -> List[Interval]:
    """Split a possibly-wrapping interval into non-wrapping pieces.

    Returns the pieces in biological 5'->3' order along the forward strand,
    i.e. the piece that starts at ``start`` comes first.
    """
    start = normalize(start, length)
    # An interval finishing on the origin ends at ``length``: read as 0 it
    # would come back as an empty tail piece, which ``span_length`` -- which
    # counts the same interval as running right up to the origin -- does not.
    end_n = (length if end == length or (end == 0 and start > 0)
             else normalize(end, length))
    if start < end_n:
        return [(start, end_n)]
    if start == end_n:
        # Zero-length; callers wanting a whole circle pass (0, length).
        return []
    return [(start, length), (0, end_n)]


def circular_slice(seq: str, start: int, end: int, circular: bool = True) -> str:
    """Extract ``[start, end)`` from ``seq``, wrapping the origin when circular."""
    length = len(seq)
    if not circular:
        if start > end:
            raise ValueError(
                f"interval [{start}, {end}) wraps the origin but the sequence is linear"
            )
        return seq[start:end]
    return "".join(seq[s:e] for s, e in split_at_origin(start, end, length))


def overlaps(a: Interval, b: Interval, length: int) -> bool:
    """True if two (possibly wrapping) intervals share at least one base."""
    aa = split_at_origin(a[0], a[1], length)
    bb = split_at_origin(b[0], b[1], length)
    return any(s1 < e2 and s2 < e1 for s1, e1 in aa for s2, e2 in bb)


def contains(outer: Interval, inner: Interval, length: int) -> bool:
    """True if every base of ``inner`` lies within ``outer``."""
    covered = set()
    for s, e in split_at_origin(outer[0], outer[1], length):
        covered.update(range(s, e))
    for s, e in split_at_origin(inner[0], inner[1], length):
        if not set(range(s, e)) <= covered:
            return False
    return True


def rotate(seq: str, offset: int) -> str:
    """Rotate a circular sequence so that ``offset`` becomes the new origin."""
    if not seq:
        return seq
    offset = normalize(offset, len(seq))
    return seq[offset:] + seq[:offset]


def shift_interval(start: int, end: int, delta: int, length: int) -> Interval:
    """Translate an interval by ``delta`` around the circle.

    The end is carried along as a span rather than normalised on its own:
    an interval finishing exactly at the origin ends at ``length``, and
    normalising that to ``0`` turns it into an empty or wrapping interval.
    """
    span = span_length(start, end, length)
    begin = normalize(start + delta, length)
    finish = begin + span
    # A span covering the whole circle keeps its end: brought back it would
    # land on its own start, which reads as empty.
    return begin, finish - length if finish > length and span < length else finish


def merge_intervals(intervals: Iterable[Interval], length: int) -> List[Interval]:
    """Union of possibly-wrapping intervals, returned sorted and non-overlapping.

    An interval covering the whole circle is returned as ``(0, length)``.
    """
    covered = [False] * length
    for s, e in intervals:
        for a, b in split_at_origin(s, e, length):
            for i in range(a, b):
                covered[i] = True
    if all(covered):
        return [(0, length)]
    out: List[Interval] = []
    i = 0
    while i < length:
        if covered[i]:
            j = i
            while j < length and covered[j]:
                j += 1
            out.append((i, j))
            i = j
        else:
            i += 1
    # Join a run touching the end with one touching the origin.
    if len(out) > 1 and out[0][0] == 0 and out[-1][1] == length:
        first = out.pop(0)
        last = out.pop()
        out.append((last[0], first[1]))
    return out


def gaps(intervals: Sequence[Interval], length: int) -> List[Interval]:
    """Complement of ``intervals`` around the circle (the uncovered stretches)."""
    covered = [False] * length
    for s, e in intervals:
        for a, b in split_at_origin(s, e, length):
            for i in range(a, b):
                covered[i] = True
    if not any(covered):
        return [(0, length)]
    return merge_intervals(
        [(i, i + 1) for i in range(length) if not covered[i]], length
    )


COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)


def reverse_complement(seq: str) -> str:
    """Reverse complement, preserving case and handling IUPAC ambiguity codes."""
    return seq.translate(COMPLEMENT)[::-1]


def complement(seq: str) -> str:
    """Complement without reversing."""
    return seq.translate(COMPLEMENT)
