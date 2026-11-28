"""Virtual agarose gel.

Band positions follow the empirical log-linear relation between fragment
length and migration distance.  Intensity is proportional to *mass*, not
molarity, which is why an equimolar digest shows large fragments brightly and
small ones faintly -- and why a 22 bp fragment is effectively invisible.

A caveat worth repeating in any UI built on this: differences under about 5%
are not resolvable on a real gel, and uncut supercoiled plasmid does not
migrate at its true length at all.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import log10
from typing import List, Sequence

#: Commercial ladders, in bp.
LADDERS = {
    "1kb_plus": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000,
                 700, 500, 400, 300, 200, 100],
    "1kb": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500],
    "100bp": [1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
    "lambda_hindiii": [23130, 9416, 6557, 4361, 2322, 2027, 564, 125],
}


@dataclass(frozen=True)
class Band:
    bp: int
    mobility: float          # 0 = well, 1 = run-off
    intensity: float         # 0..1, proportional to mass
    label: str = ""
    resolved: bool = True    # False when co-migrating with a neighbour
    note: str = ""


def _mobility(bp: int, agarose_pct: float, well_bp: int, front_bp: int) -> float:
    """Map length to migration distance, clamped to the resolving window."""
    bp = max(1, bp)
    hi, lo = log10(well_bp), log10(front_bp)
    value = (hi - log10(bp)) / (hi - lo)
    return min(1.0, max(0.0, value))


def lane(
    lengths: Sequence[int],
    *,
    agarose_pct: float = 1.0,
    labels: Sequence[str] | None = None,
    equimolar: bool = True,
) -> List[Band]:
    """Build the bands for one lane.

    Fragments closer than ~5% in length are marked unresolved, because a real
    gel would show them as one band.
    """
    # Resolving window narrows as the gel gets denser.
    well_bp = int(50000 / max(agarose_pct, 0.3))
    front_bp = max(20, int(100 / max(agarose_pct, 0.3)))

    total_mass = sum(lengths) or 1
    bands: List[Band] = []
    for i, bp in enumerate(sorted(lengths, reverse=True)):
        mass = bp if equimolar else 1
        note = ""
        if bp < front_bp:
            note = "runs off the gel at this agarose percentage"
        elif bp > well_bp:
            note = "too large to resolve; near the well"
        bands.append(
            Band(
                bp=bp,
                mobility=_mobility(bp, agarose_pct, well_bp, front_bp),
                intensity=min(1.0, (mass / total_mass) * len(lengths)),
                label=(labels[i] if labels and i < len(labels) else f"{bp:,} bp"),
                note=note,
            )
        )

    resolved: List[Band] = []
    for i, band in enumerate(bands):
        near = any(
            abs(band.bp - other.bp) / max(band.bp, other.bp) < 0.05
            for j, other in enumerate(bands) if i != j
        )
        resolved.append(
            Band(band.bp, band.mobility, band.intensity, band.label,
                 resolved=not near,
                 note=band.note or ("co-migrates with a neighbouring band" if near else ""))
        )
    return resolved


def ladder(name: str = "1kb_plus", *, agarose_pct: float = 1.0) -> List[Band]:
    if name not in LADDERS:
        raise KeyError(f"unknown ladder {name!r}; have {sorted(LADDERS)}")
    sizes = LADDERS[name]
    return lane(sizes, agarose_pct=agarose_pct, equimolar=False)
