"""Golden Gate assembly.

This is digestion and ligation in one pot, so almost all of it is already
built: cut every part with a Type IIS enzyme, ligate the pieces, and keep the
circular products.

The one Golden-Gate-specific rule is the filter. A correct product contains
**no remaining recognition site**, which is not a heuristic -- it is the
thermodynamic sink that makes a one-pot reaction run to completion. Anything
still carrying a site gets recut, so it cannot accumulate.

Two checks belong in front of every design, because each silently ruins the
reaction rather than failing loudly:

* an **internal** recognition site in any part, which gets cut as well
* an overhang set that is not unique, palindromic, or self-complementary
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from ..enzymes.digest import digest
from ..enzymes.enzyme import Enzyme, find_sites, get
from ..seq.coords import reverse_complement
from ..seq.record import Record
from .ends import left_end, right_end
from .ligation import LigationResult, Part, Product, ligate


@dataclass
class OverhangReport:
    """Whether a set of four-base overhangs can assemble unambiguously."""

    overhangs: List[str]
    duplicates: List[str] = field(default_factory=list)
    palindromic: List[str] = field(default_factory=list)
    complementary: List[Tuple[str, str]] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not (self.duplicates or self.palindromic or self.complementary)

    def problems(self) -> List[str]:
        out = []
        for o in self.duplicates:
            out.append(f"overhang {o} is used more than once; parts will swap")
        for o in self.palindromic:
            out.append(f"overhang {o} is palindromic and will ligate to itself")
        for a, b in self.complementary:
            out.append(f"overhangs {a} and {b} are complementary and will cross-ligate")
        return out


def check_overhangs(overhangs: Sequence[str]) -> OverhangReport:
    """Structural checks on a planned overhang set.

    Deliberately limited: this finds the ways an overhang set is definitely
    broken. It does **not** predict ligation fidelity, which needs the
    published ligase mismatch data and is not modelled here.
    """
    cleaned = [o.upper() for o in overhangs if o]
    seen: Dict[str, int] = {}
    for o in cleaned:
        seen[o] = seen.get(o, 0) + 1
    duplicates = sorted(o for o, n in seen.items() if n > 1)
    palindromic = sorted({o for o in cleaned if reverse_complement(o) == o})
    complementary: List[Tuple[str, str]] = []
    for i, a in enumerate(cleaned):
        for b in cleaned[i + 1 :]:
            if reverse_complement(a) == b and a != b:
                pair = tuple(sorted((a, b)))
                if pair not in complementary:
                    complementary.append(pair)
    return OverhangReport(cleaned, duplicates, palindromic, complementary)


@dataclass
class GoldenGateResult:
    products: List[Product]
    fragments: List[Part]
    overhangs: OverhangReport
    internal_sites: Dict[str, List[int]] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)

    @property
    def circular(self) -> List[Product]:
        return [p for p in self.products if p.circular]

    @property
    def clean(self) -> bool:
        return len(self.circular) == 1 and not self.internal_sites \
            and self.overhangs.ok

    def __repr__(self) -> str:
        return (f"<GoldenGateResult {len(self.circular)} product(s), "
                f"{len(self.warnings)} warning(s)>")


def _has_site(sequence: str, enzyme: Enzyme, circular: bool = False) -> List[int]:
    return [s.site_start + 1 for s in find_sites(enzyme, sequence, circular=circular)]


def _carries_site(sequence: str, enzyme: Enzyme) -> bool:
    """Whether the recognition site is present at all.

    Not the same question as "where does it cut": a site near the end of a
    linear fragment reaches past it, so no cut is reported even though the
    enzyme still binds and the piece is still waste.
    """
    from ..enzymes.enzyme import iupac_regex

    return bool(iupac_regex(enzyme.site).search(sequence)
                or iupac_regex(reverse_complement(enzyme.site)).search(sequence))


def golden_gate(
    parts: Sequence[Record | Part],
    enzyme: str | Enzyme = "BsaI",
    *,
    keep_uncut: bool = False,
) -> GoldenGateResult:
    """Cut every part with a Type IIS enzyme and assemble the pieces."""
    enz = enzyme if isinstance(enzyme, Enzyme) else get(str(enzyme))
    if not enz.is_type_iis:
        raise ValueError(f"{enz.name} does not cut outside its recognition site")

    warnings: List[str] = []
    fragments: List[Part] = []
    internal: Dict[str, List[int]] = {}

    for item in parts:
        record = item if isinstance(item, Record) else None
        name = item.name
        if record is not None:
            result = digest(record, [enz], respect_methylation=False)
            pieces = [f for f in result.fragments if not f.is_circular]
            if not pieces:
                warnings.append(f"{name} has no {enz.name} site; it cannot contribute")
                if keep_uncut:
                    fragments.append(Part.from_record(record, origin=enz.name))
                continue
            # A piece that still carries the site is the stuffer of a
            # destination vector or the cap off a tailed PCR product: it gets
            # recut rather than assembled.  Counting its ends would make every
            # designed overhang look as though two junctions competed for it.
            usable = [p for p in pieces if not _carries_site(p.seq.watson, enz)]
            if not usable:
                warnings.append(
                    f"every piece of {name} still carries a {enz.name} site; "
                    f"the sites point the wrong way to release anything"
                )
                usable = pieces
            for index, piece in enumerate(usable):
                fragments.append(
                    Part(
                        name=f"{name}#{index + 1}" if len(usable) > 1 else name,
                        seq=piece.seq, features=piece.features, origin=enz.name,
                    )
                )
        else:
            fragments.append(item)

        sequence = record.sequence if record is not None else item.seq.watson
        sites = _has_site(
            sequence, enz, circular=bool(record is not None and record.circular))
        if record is not None and len(sites) > 2:
            internal[name] = sites
            warnings.append(
                f"{name} carries {len(sites)} {enz.name} sites; the extra ones "
                f"will be cut and the part will not assemble as intended"
            )

    overhang_list = []
    for fragment in fragments:
        for end in (fragment.left, fragment.right):
            if not end.is_blunt:
                overhang_list.append(end.bases)
    # One junction legitimately contributes the same overhang twice, once from
    # each part it joins.  A third copy means two junctions compete for it and
    # the parts can assemble in more than one order.
    contested = sorted(
        bases for bases in set(overhang_list) if overhang_list.count(bases) > 2)
    for bases in contested:
        warnings.append(
            f"the overhang {bases} appears at "
            f"{overhang_list.count(bases)} fragment ends; those parts can "
            f"join in more than one order"
        )
    report = check_overhangs(sorted(set(overhang_list)))
    # The report is built from the distinct overhangs, so it cannot see one
    # that two junctions compete for; say so here or `clean` would lie.
    report.duplicates = contested
    warnings.extend(report.problems())

    ligation: LigationResult = ligate(
        fragments, circular_only=True, allow_blunt=False, allow_self=False
    )
    warnings.extend(ligation.warnings)

    # Only a product with no surviving site escapes re-cutting.
    surviving: List[Product] = []
    for product in ligation.products:
        # Search the circle itself: a site spanning the origin cuts further
        # out than any fixed amount of padding, and padding a linear search
        # drops exactly those sites.
        remaining = _has_site(product.seq.watson, enz, circular=True)
        if remaining:
            warnings.append(
                f"a {len(product)} bp product still carries {len(remaining)} "
                f"{enz.name} site(s) and would be recut"
            )
            continue
        surviving.append(product)

    if not surviving:
        warnings.append("no site-free circular product; the assembly cannot close")
    elif len(surviving) > 1:
        warnings.append(
            f"{len(surviving)} different circular products are possible"
        )

    return GoldenGateResult(surviving, fragments, report, internal, warnings)
