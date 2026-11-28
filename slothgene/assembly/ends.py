"""Fragment ends, and when two of them can be joined.

The whole of assembly rests on one representational choice: **name every
overhang by how it reads on the top strand.**

Do that and two ends that can be ligated have *identical* keys, so finding
compatible partners is a dictionary lookup rather than a pairwise comparison
with a reverse-complement in the middle. It also matches how people already
talk about Golden Gate overhangs -- as a single four-base string -- and it
makes the orientation search fall out, because reverse-complementing a
fragment maps a key to its reverse complement at the opposite end.

The second thing an end carries is its **5' phosphate**. That is not a
detail: it is the difference between a cloning plan that works and ten
thousand empty-vector colonies.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Optional, Tuple

from ..seq.coords import reverse_complement
from ..seq.dseq import BLUNT, FIVE_PRIME, THREE_PRIME, Dseq

LEFT = "left"
RIGHT = "right"


class Seal(str, Enum):
    """How well a junction closes."""

    SEALED = "sealed"            # both strands ligated
    NICKED = "nicked"            # one strand ligated; still transforms
    NO_LIGATION = "no_ligation"  # neither strand can be joined


@dataclass(frozen=True)
class End:
    """One end of a linear fragment."""

    kind: str                       # blunt | 5' | 3'
    bases: str                      # the overhang, read on the top strand
    phosphate: Optional[bool] = None
    side: str = RIGHT
    origin: str = ""                # enzyme name, "pcr", "synthetic"

    @property
    def key(self) -> Tuple[str, str]:
        """Two ends can be joined exactly when their keys are equal."""
        return (self.kind, self.bases)

    @property
    def is_blunt(self) -> bool:
        return self.kind == BLUNT

    def flipped(self) -> "End":
        """The same physical end seen from the other side of the molecule."""
        return End(
            kind=self.kind, bases=reverse_complement(self.bases),
            phosphate=self.phosphate,
            side=LEFT if self.side == RIGHT else RIGHT,
            origin=self.origin,
        )

    def __repr__(self) -> str:
        p = "" if self.phosphate is None else ("-P" if self.phosphate else "-OH")
        return f"<{self.side} {self.kind}{self.bases}{p}>"


def left_end(seq: Dseq, *, phosphate: Optional[bool] = None, origin: str = "") -> End:
    """Describe a molecule's left end in the top-strand frame."""
    kind, bases = seq.left_end()
    if kind == THREE_PRIME:
        # Crick protrudes; read those bases as they appear on the top strand.
        bases = reverse_complement(bases)
    return End(kind, bases, phosphate, LEFT, origin)


def right_end(seq: Dseq, *, phosphate: Optional[bool] = None, origin: str = "") -> End:
    """Describe a molecule's right end in the top-strand frame."""
    kind, bases = seq.right_end()
    if kind == FIVE_PRIME:
        # Crick protrudes; read those bases as they appear on the top strand.
        bases = reverse_complement(bases)
    return End(kind, bases, phosphate, RIGHT, origin)


def compatible(right: End, left: End) -> bool:
    """Can ``right`` be ligated to ``left``?

    Blunt ends always join each other; sticky ends join only an identical key.
    """
    if right.is_blunt and left.is_blunt:
        return True
    if right.is_blunt or left.is_blunt:
        return False
    return right.key == left.key


def seal(right: End, left: End) -> Seal:
    """How well the junction closes, given the 5' phosphates present.

    A junction has two nicks, one per strand. The top-strand nick is sealed
    using the 5' phosphate of the **incoming** fragment; the bottom-strand
    nick uses the 5' phosphate of the **outgoing** one. So:

    * both phosphorylated -> fully sealed
    * one -> a nicked circle, which still transforms perfectly well
    * neither -> nothing joins, which is exactly why a dephosphorylated vector
      cannot self-ligate, and why a raw PCR product (5'-OH) will not
      blunt-ligate without kinase treatment
    """
    present = [p for p in (right.phosphate, left.phosphate) if p is not None]
    if not present:
        return Seal.SEALED              # unknown chemistry; assume it works
    count = sum(1 for p in present if p)
    if count == 2 or (count == 1 and len(present) == 1):
        return Seal.SEALED if count else Seal.NO_LIGATION
    if count == 1:
        return Seal.NICKED
    return Seal.NO_LIGATION


def describe_seal(state: Seal) -> str:
    return {
        Seal.SEALED: "fully ligated",
        Seal.NICKED: "nicked on one strand, but still transforms",
        Seal.NO_LIGATION: "neither strand can ligate: no 5' phosphate",
    }[state]
