"""Restriction enzymes.

Biopython's ``Bio.Restriction`` is used as a **database** -- it carries the
REBASE-derived recognition sites and cut offsets for ~1,100 enzymes, and
regenerating that would be pointless work.  It is deliberately *not* used as
the engine, for one decisive reason: ``catalyse()`` returns top-strand
fragments only, so the overhangs -- the entire point of a digest in a cloning
plan -- are discarded.

Cut geometry is therefore re-derived here, from ``elucidate()``.  That method
returns a human-checkable string such as ``'G^AATT_C'`` or ``'GGTCTCN^NNNN_N'``
where ``^`` marks the top-strand nick and ``_`` the bottom-strand nick, which
makes the offsets auditable rather than a convention we hope is right.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from functools import lru_cache
from typing import Dict, Iterator, List, Optional, Sequence, Tuple

from ..seq.coords import normalize, reverse_complement

IUPAC_CLASSES: Dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
    "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
}

BLUNT = "blunt"
FIVE_PRIME = "5'"
THREE_PRIME = "3'"


def iupac_regex(site: str) -> re.Pattern:
    """Compile an IUPAC recognition site to a lookahead regex.

    The lookahead makes overlapping matches findable, which matters for
    tandem repeats and for short sites.
    """
    body = "".join(IUPAC_CLASSES.get(ch, re.escape(ch)) for ch in site.upper())
    return re.compile(f"(?={body})")


def is_palindromic(site: str) -> bool:
    """True if the site reads the same on both strands.

    Palindromic sites must be searched on one strand only, or every site is
    counted twice.
    """
    return reverse_complement(site.upper()) == site.upper()


@dataclass(frozen=True)
class Enzyme:
    """A restriction enzyme and where it cuts, relative to its site start."""

    name: str
    site: str
    f5: int                 # top-strand nick, bonds from the site start
    f3: int                 # bottom-strand nick, in the same frame
    suppliers: Tuple[str, ...] = ()

    @property
    def site_length(self) -> int:
        return len(self.site)

    @property
    def delta(self) -> int:
        """``f3 - f5``: >0 is a 5' overhang, <0 a 3' overhang, 0 blunt."""
        return self.f3 - self.f5

    @property
    def overhang_type(self) -> str:
        if self.delta > 0:
            return FIVE_PRIME
        if self.delta < 0:
            return THREE_PRIME
        return BLUNT

    @property
    def overhang_length(self) -> int:
        return abs(self.delta)

    @property
    def is_type_iis(self) -> bool:
        """True when the enzyme cuts outside its own recognition site."""
        return self.f5 < 0 or self.f5 > self.site_length

    @property
    def is_palindromic(self) -> bool:
        return is_palindromic(self.site)

    @property
    def is_blunt(self) -> bool:
        return self.delta == 0

    def __str__(self) -> str:
        return self.name


@dataclass(frozen=True)
class CutSite:
    """One cut, with both nicks expressed in forward-strand coordinates."""

    enzyme: Enzyme
    site_start: int         # 0-based start of the recognition site
    site_strand: int        # +1 matched on the forward strand, -1 on the reverse
    watson_cut: int         # bond index: the cut lies before this base
    crick_cut: int

    @property
    def delta(self) -> int:
        """How far apart the two nicks are, signed as the enzyme defines it.

        Taken from the enzyme rather than subtracted from the two stored
        positions: on a circle those are each brought inside the molecule on
        their own, so a four-base overhang lying across position 0 would
        otherwise read as a 3' overhang most of the plasmid wide.  Both
        strand matches preserve ``f3 - f5``.
        """
        return self.enzyme.delta

    @property
    def overhang_type(self) -> str:
        if self.delta > 0:
            return FIVE_PRIME
        if self.delta < 0:
            return THREE_PRIME
        return BLUNT

    def overhang(self, sequence: str) -> str:
        """The overhang bases, read on the forward strand."""
        if self.delta == 0:
            return ""
        n = len(sequence)
        start = self.watson_cut if self.delta > 0 else self.crick_cut
        return "".join(sequence[(start + i) % n]
                       for i in range(abs(self.delta)))

    def __repr__(self) -> str:
        strand = "+" if self.site_strand > 0 else "-"
        return (
            f"<CutSite {self.enzyme.name} {strand}{self.site_start + 1} "
            f"w={self.watson_cut} c={self.crick_cut} {self.overhang_type}>"
        )


def _parse_elucidate(text: str, site: str) -> Optional[Tuple[int, int]]:
    """Derive ``(f5, f3)`` from a Biopython ``elucidate()`` string.

    Returns ``None`` for enzymes whose cut sites are unknown or that cut on
    both sides of their recognition site -- those are refused rather than
    guessed at.
    """
    if "?" in text or text.count("^") != 1 or text.count("_") != 1:
        return None
    top = text.replace("_", "").index("^")
    bottom = text.replace("^", "").index("_")
    stripped = text.replace("^", "").replace("_", "")
    offset = stripped.find(site.upper())
    if offset < 0:
        return None
    return top - offset, bottom - offset


def _concrete(site: str, seed: int = 0) -> str:
    """Instantiate an IUPAC site as a concrete sequence, for self-testing."""
    picks = {"R": "A", "Y": "C", "S": "G", "W": "A", "K": "G", "M": "A",
             "B": "C", "D": "A", "H": "A", "V": "A", "N": "ACGT"[seed % 4]}
    return "".join(picks.get(ch, ch) for i, ch in enumerate(site.upper()))


def _probe_sequence(length: int = 3000, seed: int = 20260101) -> str:
    """A deterministic pseudo-random template for validating enzyme geometry.

    It must be long and varied: a short hand-written probe exercises only one
    instantiation of a degenerate site, and enzymes such as LpnPI (``CCDG``)
    behave consistently on ``CCAG`` while disagreeing on ``CCGG``.
    """
    state = seed
    out = []
    for _ in range(length):
        state = (1103515245 * state + 12345) & 0x7FFFFFFF
        out.append("ACGT"[(state >> 16) & 3])
    return "".join(out)


_FILLER = "ACGTTGCAAGCTTAGCGGCCAATTCGATCGTTAACGGATCCTAGG"


def _reproduces_biopython(enzyme: "Enzyme") -> bool:
    """Check our derived geometry against Biopython on a synthetic template.

    Both implementations see the same sequence, so incidental extra sites in
    the filler appear in both and cancel out.  Any genuine disagreement means
    our offsets are wrong for this enzyme, and it is dropped rather than
    allowed to produce a plausible-looking wrong cut.
    """
    from Bio import Restriction
    from Bio.Seq import Seq

    bio = getattr(Restriction, enzyme.name, None)
    if bio is None:
        return False
    random_probe = _probe_sequence()
    probe = (
        _FILLER
        + "".join(
            _concrete(enzyme.site, i) + _FILLER + random_probe[i * 400 : (i + 1) * 400]
            for i in range(4)
        )
    )
    try:
        expected = sorted(set(bio.search(Seq(probe), linear=True)))
    except Exception:
        return False
    ours = sorted({c.watson_cut + 1 for c in find_sites(enzyme, probe, circular=False)})
    return expected == ours


@lru_cache(maxsize=1)
def load_enzymes() -> Dict[str, Enzyme]:
    """Build our enzyme table from Biopython's REBASE data.

    Cut geometry is derived from ``elucidate()`` and then **verified** against
    ``Bio.Restriction.search`` on a synthetic template.  That second step is
    not belt-and-braces: ``elucidate()`` is lossy for a handful of enzymes
    (``MlyI`` is GAGTC(5/5) but elucidates as ``'GAGTC^_'``, silently dropping
    the five-base offset), and methyl-directed enzymes such as MspJI and
    LpnPI do not follow the usual convention at all.

    Enzymes we cannot reproduce exactly -- including the double-cutters like
    BcgI and BsaXI -- are omitted.  A missing enzyme is a far better outcome
    than a confidently wrong fragment.
    """
    from Bio import Restriction

    table: Dict[str, Enzyme] = {}
    for name in Restriction.AllEnzymes.elements():
        enz = getattr(Restriction, name, None)
        if enz is None:
            continue
        site = str(enz.site).upper()
        if not site or any(c not in IUPAC_CLASSES for c in site):
            continue
        try:
            parsed = _parse_elucidate(enz.elucidate(), site)
        except Exception:
            continue
        if parsed is None:
            continue
        f5, f3 = parsed
        try:
            suppliers = tuple(enz.supplier_list())
        except Exception:
            suppliers = ()
        candidate = Enzyme(name=name, site=site, f5=f5, f3=f3, suppliers=suppliers)
        if _reproduces_biopython(candidate):
            table[name] = candidate
    return table


def get(name: str) -> Enzyme:
    """Look up an enzyme by name, tolerating commercial suffixes."""
    table = load_enzymes()
    if name in table:
        return table[name]
    from .aliases import resolve
    canonical = resolve(name)
    if canonical and canonical in table:
        return table[canonical]
    # People type what is written on the tube, not what REBASE capitalises.
    folded = {key.lower(): key for key in table}
    key = folded.get((canonical or name).strip().lower())
    if key:
        return table[key]
    raise KeyError(f"unknown enzyme {name!r}")


def resolve_all(names: Sequence[str | Enzyme]) -> List[Enzyme]:
    return [n if isinstance(n, Enzyme) else get(str(n)) for n in names]


def find_sites(
    enzyme: Enzyme, sequence: str, circular: bool = True
) -> List[CutSite]:
    """Locate every cut an enzyme makes in a sequence.

    Circular sequences are searched across the origin by scanning a doubled
    string.  Palindromic sites are searched on one strand only, since matching
    both would double-count every site.

    Type IIS geometry: a site matched on the reverse strand is mirrored about
    the site's right edge *and* has its two nicks swapped, which is why the
    reverse formula is ``m + k - f3`` / ``m + k - f5`` rather than a simple
    negation.
    """
    n = len(sequence)
    if n == 0:
        return []
    site = enzyme.site
    k = enzyme.site_length
    reach = max(k, abs(enzyme.f5), abs(enzyme.f3)) + k
    scan = sequence + sequence[: min(reach, n)] if circular else sequence

    out: List[CutSite] = []
    seen: set = set()

    def emit(start: int, strand: int, watson: int, crick: int) -> None:
        if circular:
            start, watson, crick = (
                normalize(start, n), normalize(watson, n), normalize(crick, n)
            )
        else:
            if not (0 <= watson <= n and 0 <= crick <= n):
                return      # the enzyme would cut past the end of a linear molecule
        key = (start, strand, watson, crick)
        if key in seen:
            return
        seen.add(key)
        out.append(CutSite(enzyme, start, strand, watson, crick))

    for match in iupac_regex(site).finditer(scan):
        s = match.start()
        if s >= n and circular:
            continue
        emit(s, 1, s + enzyme.f5, s + enzyme.f3)

    if not enzyme.is_palindromic:
        for match in iupac_regex(reverse_complement(site)).finditer(scan):
            m = match.start()
            if m >= n and circular:
                continue
            emit(m, -1, m + k - enzyme.f3, m + k - enzyme.f5)

    out.sort(key=lambda c: (c.watson_cut, c.enzyme.name))
    return out


def search(
    enzymes: Sequence[str | Enzyme], sequence: str, circular: bool = True
) -> Dict[str, List[CutSite]]:
    """Cut sites for several enzymes at once, keyed by enzyme name."""
    return {
        e.name: find_sites(e, sequence, circular) for e in resolve_all(enzymes)
    }
