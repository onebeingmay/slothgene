"""Double-stranded DNA with explicit single-stranded ends.

Cloning is mostly bookkeeping about *ends*: which fragment can be joined to
which, in what orientation, and whether the result is a circle.  A plain string
cannot express that, so :class:`Dseq` carries both strands and the stagger
between them.

Geometry
--------
The duplex is laid out on an axis increasing left to right.  Watson runs 5'->3'
left to right; Crick runs 5'->3' right to left (so Crick's 3' end sits at the
left)::

    5'-W W W W W W-3'      watson
    3'-C C C C C C-5'      crick, stored 5'->3' i.e. reversed on this picture

``ovhg`` is the stagger at the **left** end: the position of Crick's 3' end
minus the position of Watson's 5' end.

* ``ovhg == 0`` -- blunt left end
* ``ovhg > 0``  -- Watson protrudes; the protruding strand ends in 5', so this
  is a **5' overhang** of ``watson[:ovhg]``
* ``ovhg < 0``  -- Crick protrudes; that protruding end is Crick's 3', so this
  is a **3' overhang** of length ``-ovhg``

The right end is derived (:attr:`right_ovhg`) rather than stored, because it is
fixed once both strand lengths and ``ovhg`` are known.

A circular molecule has no ends: ``ovhg`` is 0 and both strands are the same
length.
"""

from __future__ import annotations

from typing import Optional, Tuple

from .coords import reverse_complement, rotate

BLUNT = "blunt"
FIVE_PRIME = "5'"
THREE_PRIME = "3'"

End = Tuple[str, str]   # (kind, protruding sequence 5'->3'); "" when blunt


class Dseq:
    """A double-stranded DNA molecule, linear (with ends) or circular."""

    __slots__ = ("watson", "crick", "ovhg", "circular")

    def __init__(
        self,
        watson: str,
        crick: Optional[str] = None,
        ovhg: Optional[int] = None,
        circular: bool = False,
    ) -> None:
        watson = str(watson)
        if crick is None:
            if ovhg not in (None, 0):
                raise ValueError("ovhg requires an explicit crick strand")
            crick = reverse_complement(watson)
            ovhg = 0
        else:
            crick = str(crick)
            if ovhg is None:
                raise ValueError("ovhg is required when crick is given")
        if circular:
            if ovhg != 0 or len(watson) != len(crick):
                raise ValueError("a circular Dseq must be blunt and balanced")
        self.watson = watson
        self.crick = crick
        self.ovhg = int(ovhg)
        self.circular = bool(circular)

    # -- construction ----------------------------------------------------

    @classmethod
    def from_string(cls, seq: str, circular: bool = False) -> "Dseq":
        """Blunt, fully double-stranded molecule from a single string.

        Upper-cased on the way in: every reader does the same, and a
        lower-case sequence silently matches no enzyme site and no primer.
        """
        seq = seq.upper()
        return cls(seq, reverse_complement(seq), 0, circular=circular)

    # -- geometry --------------------------------------------------------

    @property
    def _w0(self) -> int:
        """Axis position of Watson's 5' end (left edge is 0)."""
        return max(0, -self.ovhg)

    @property
    def _c0(self) -> int:
        """Axis position of Crick's 3' end."""
        return max(0, self.ovhg)

    def __len__(self) -> int:
        """Number of base positions spanned, counting single-stranded ends."""
        if self.circular:
            return len(self.watson)
        return max(self._w0 + len(self.watson), self._c0 + len(self.crick))

    @property
    def right_ovhg(self) -> int:
        """Stagger at the right end: Watson's 3' position minus Crick's 5'.

        Positive means Watson protrudes (a **3' overhang**); negative means
        Crick protrudes (a **5' overhang**).
        """
        if self.circular:
            return 0
        return (self._w0 + len(self.watson)) - (self._c0 + len(self.crick))

    # -- ends ------------------------------------------------------------

    def left_end(self) -> End:
        """Describe the left end as ``(kind, protruding sequence 5'->3')``."""
        if self.circular or self.ovhg == 0:
            return (BLUNT, "")
        if self.ovhg > 0:
            return (FIVE_PRIME, self.watson[: self.ovhg])
        return (THREE_PRIME, self.crick[len(self.crick) + self.ovhg :])

    def right_end(self) -> End:
        """Describe the right end as ``(kind, protruding sequence 5'->3')``."""
        r = self.right_ovhg
        if self.circular or r == 0:
            return (BLUNT, "")
        if r > 0:
            return (THREE_PRIME, self.watson[len(self.watson) - r :])
        return (FIVE_PRIME, self.crick[:-r])

    # -- sequence views --------------------------------------------------

    def forward(self) -> str:
        """The Watson strand as a plain string (what everyone calls 'the sequence')."""
        return self.watson

    def full(self) -> str:
        """Watson padded so index 0 is the duplex's left edge.

        Single-stranded stretches contributed only by Crick appear as the
        complement of Crick, so the string always has length ``len(self)``.
        """
        if self.circular:
            return self.watson
        out = [""] * len(self)
        crick_rev = reverse_complement(self.crick)      # now 5'->3' left to right
        for i, ch in enumerate(crick_rev):
            out[self._c0 + i] = ch
        for i, ch in enumerate(self.watson):
            out[self._w0 + i] = ch
        return "".join(out)

    @property
    def double_stranded_span(self) -> Tuple[int, int]:
        """Axis interval that is genuinely base-paired."""
        if self.circular:
            return (0, len(self.watson))
        lo = max(self._w0, self._c0)
        hi = min(self._w0 + len(self.watson), self._c0 + len(self.crick))
        return (lo, max(lo, hi))

    # -- transforms ------------------------------------------------------

    def reverse_complement(self) -> "Dseq":
        """Flip the molecule; Watson and Crick swap roles."""
        if self.circular:
            return Dseq(reverse_complement(self.watson), self.watson, 0, circular=True)
        return Dseq(self.crick, self.watson, -self.right_ovhg)

    rc = reverse_complement

    def looped(self) -> "Dseq":
        """Circularise by joining the right end to the left end.

        Compatible ends force ``len(watson) == len(crick)`` (the stagger at one
        end is the negative of the other), and in every case -- blunt, 5' or 3'
        overhang -- Watson already spells the circle exactly once.  So the only
        real work here is refusing an incompatible join, which is precisely the
        failure a cloning plan needs to surface.
        """
        if self.circular:
            return self
        ok, why = self.can_join(self)
        if not ok:
            raise ValueError(f"cannot circularise: {why}")
        return Dseq(self.watson, reverse_complement(self.watson), 0, circular=True)

    def rotated(self, offset: int) -> "Dseq":
        """Rotate a circular molecule so ``offset`` becomes the new origin."""
        if not self.circular:
            raise ValueError("only circular molecules can be rotated")
        w = rotate(self.watson, offset)
        return Dseq(w, reverse_complement(w), 0, circular=True)

    def linearized(self, position: int = 0) -> "Dseq":
        """Cut a circle open at ``position`` to give a blunt linear molecule."""
        if not self.circular:
            raise ValueError("already linear")
        w = rotate(self.watson, position)
        return Dseq(w, reverse_complement(w), 0)

    # -- joining ---------------------------------------------------------

    def can_join(self, other: "Dseq") -> Tuple[bool, str]:
        """Can ``self``'s right end be ligated to ``other``'s left end?

        Two protruding single strands anneal when one is the reverse complement
        of the other; two blunt ends always join (blunt ligation).
        """
        if self.circular or other.circular:
            return False, "circular molecules have no ends to ligate"
        rk, rs = self.right_end()
        lk, ls = other.left_end()
        if rk == BLUNT and lk == BLUNT:
            return True, BLUNT
        if rk == BLUNT or lk == BLUNT:
            return False, "one end is blunt and the other is not"
        if rk != lk:
            return False, f"{rk} overhang cannot anneal to {lk} overhang"
        if len(rs) != len(ls):
            return False, "overhang lengths differ"
        if rs != reverse_complement(ls):
            return False, f"overhangs {rs} / {ls} are not complementary"
        return True, rk

    def __add__(self, other: "Dseq") -> "Dseq":
        """Ligate ``other`` onto the right end of ``self``.

        The annealed overhang is physically one piece of DNA contributed by one
        strand of each partner, so concatenating Watson with Watson and Crick
        with Crick counts it exactly once -- no special case per end type.
        """
        ok, why = self.can_join(other)
        if not ok:
            raise ValueError(f"cannot ligate: {why}")
        return Dseq(self.watson + other.watson, other.crick + self.crick, self.ovhg)

    # -- dunder ----------------------------------------------------------

    def __getitem__(self, key) -> "Dseq":
        if isinstance(key, slice):
            if self.circular:
                raise ValueError("slice a circular Dseq via linearized() first")
            s = self.full()[key]
            return Dseq.from_string(s)
        raise TypeError("Dseq supports slicing, not single-index access")

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Dseq):
            return NotImplemented
        return (
            self.watson == other.watson
            and self.crick == other.crick
            and self.ovhg == other.ovhg
            and self.circular == other.circular
        )

    def __repr__(self) -> str:
        kind = "circular" if self.circular else "linear"
        if self.circular:
            return f"Dseq({kind}, {len(self)} bp)"
        return (
            f"Dseq({kind}, {len(self)} bp, "
            f"left={self.left_end()[0]}{self.left_end()[1]}, "
            f"right={self.right_end()[0]}{self.right_end()[1]})"
        )

    def figure(self, width: int = 60) -> str:
        """ASCII picture of the duplex, for debugging and CLI output."""
        if self.circular:
            return f"circular {len(self)} bp\n{self.watson[:width]}..."
        top = [" "] * len(self)
        bot = [" "] * len(self)
        for i, ch in enumerate(self.watson):
            top[self._w0 + i] = ch
        for i, ch in enumerate(reverse_complement(self.crick)):
            bot[self._c0 + i] = ch
        t, b = "".join(top), "".join(bot)
        if len(t) > width:
            t = t[: width // 2] + "..." + t[-(width // 2) :]
            b = b[: width // 2] + "..." + b[-(width // 2) :]
        return f"5'-{t}-3'\n3'-{b}-5'"
