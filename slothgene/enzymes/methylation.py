"""Methylation blocking, evaluated per *site instance*.

Whether an enzyme cuts is not a property of the enzyme alone.  Dam methylates
``GATC`` and Dcm methylates ``CCWGG``, so an enzyme is blocked only at those of
its sites that happen to overlap such a sequence.  XbaI cuts ``TCTAGA`` freely
but is blocked inside ``GATCTAGA``; BclI's site ``TGATCA`` *always* contains
``GATC``, so plasmid from a standard dam+ strain never cuts with it.

A naive tool reports two usable BclI sites in the example plasmid.  The useful
answer is "this will not cut -- use a dam- strain".

The per-enzyme sensitivity table is hand-curated and deliberately incomplete:
an enzyme that is not listed returns :data:`UNKNOWN` rather than a guess.
Context alone cannot decide this -- BglII's site ``AGATCT`` contains ``GATC``
yet BglII is genuinely insensitive to Dam.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import Enum
from typing import Dict, List, Optional

from ..seq.coords import normalize

DAM_SITE = "GATC"
DCM_PATTERN = re.compile(r"(?=CC[AT]GG)")


class Blocking(str, Enum):
    NOT_SENSITIVE = "not_sensitive"
    BLOCKED = "blocked"
    IMPAIRED = "impaired"
    REQUIRES = "requires"       # DpnI only cuts when the site IS methylated
    UNKNOWN = "unknown"


#: Enzymes whose activity depends on Dam (``GATC``) methylation.
DAM_SENSITIVE: Dict[str, Blocking] = {
    "BclI": Blocking.BLOCKED,
    "MboI": Blocking.BLOCKED,
    "DpnII": Blocking.BLOCKED,
    "NruI": Blocking.BLOCKED,
    "ClaI": Blocking.BLOCKED,
    "XbaI": Blocking.BLOCKED,
    "TaqI": Blocking.BLOCKED,
    "MboII": Blocking.BLOCKED,
    "HphI": Blocking.BLOCKED,
    "AlwI": Blocking.BLOCKED,
    "BspEI": Blocking.BLOCKED,
    "BspHI": Blocking.BLOCKED,
    "BsaBI": Blocking.BLOCKED,
    "Hpy188I": Blocking.BLOCKED,
    "DpnI": Blocking.REQUIRES,
}

#: Enzymes whose activity depends on Dcm (``CCWGG``) methylation.
DCM_SENSITIVE: Dict[str, Blocking] = {
    "EcoRII": Blocking.BLOCKED,
    "StuI": Blocking.BLOCKED,
    "AvaII": Blocking.BLOCKED,
    "NciI": Blocking.BLOCKED,
    "ScrFI": Blocking.BLOCKED,
    "Sau96I": Blocking.IMPAIRED,
    "EaeI": Blocking.IMPAIRED,
    "ApaI": Blocking.IMPAIRED,
}


@dataclass(frozen=True)
class MethylationCall:
    """Why a particular site is or is not cuttable."""

    blocking: Blocking
    methylase: Optional[str] = None
    overlap: Optional[str] = None       # the methylated motif that overlaps
    explanation: str = ""

    @property
    def cuts(self) -> bool:
        return self.blocking in (
            Blocking.NOT_SENSITIVE, Blocking.UNKNOWN, Blocking.IMPAIRED
        )


#: Offsets within GATC / CCWGG that actually carry a methyl group, counting
#: both strands: Dam marks the adenine of GATC (and the A opposite the T),
#: Dcm the inner cytosine of CCWGG (and the C opposite the second G).
DAM_METHYLATED = (1, 2)
DCM_METHYLATED = (1, 3)


def _motif_overlaps_site(
    sequence: str, site_start: int, site_len: int, motif_positions: List[int],
    methylated: tuple, circular: bool,
) -> Optional[int]:
    """Return the start of a motif whose methylated base lies in the site.

    A motif merely touching the site is not enough: an unmethylated outer base
    shared between CCAGG and an adjacent GGTCC blocks nothing, and testing the
    whole motif reports enzymes as dcm-blocked when they cut perfectly well.
    """
    n = len(sequence)
    site_positions = {
        (site_start + i) % n if circular else site_start + i for i in range(site_len)
    }
    for pos in motif_positions:
        marked = {(pos + i) % n if circular else pos + i for i in methylated}
        if marked & site_positions:
            return pos
    return None


def _find_all(sequence: str, motif: str, circular: bool) -> List[int]:
    n = len(sequence)
    scan = sequence + sequence[: len(motif) - 1] if circular else sequence
    return [m.start() for m in re.finditer(f"(?={motif})", scan) if m.start() < n]


def _find_dcm(sequence: str, circular: bool) -> List[int]:
    n = len(sequence)
    scan = sequence + sequence[:4] if circular else sequence
    return [m.start() for m in DCM_PATTERN.finditer(scan) if m.start() < n]


def call(
    enzyme_name: str,
    site_start: int,
    site_length: int,
    sequence: str,
    *,
    circular: bool = True,
    dam: bool = True,
    dcm: bool = True,
) -> MethylationCall:
    """Decide whether one site instance is blocked by methylation."""
    dam_state = DAM_SENSITIVE.get(enzyme_name)
    dcm_state = DCM_SENSITIVE.get(enzyme_name)

    if dam_state is Blocking.REQUIRES:
        hit = _motif_overlaps_site(
            sequence, site_start, site_length,
            _find_all(sequence, DAM_SITE, circular), DAM_METHYLATED, circular,
        )
        if dam and hit is not None:
            return MethylationCall(
                Blocking.REQUIRES, "dam", DAM_SITE,
                f"{enzyme_name} cuts only Dam-methylated GATC; this site qualifies",
            )
        return MethylationCall(
            Blocking.BLOCKED, "dam", None,
            f"{enzyme_name} requires Dam methylation, which is absent here",
        )

    if dam and dam_state in (Blocking.BLOCKED, Blocking.IMPAIRED):
        hit = _motif_overlaps_site(
            sequence, site_start, site_length,
            _find_all(sequence, DAM_SITE, circular), DAM_METHYLATED, circular,
        )
        if hit is not None:
            return MethylationCall(
                dam_state, "dam", DAM_SITE,
                f"overlapping Dam site GATC at {hit + 1}; "
                f"prepare DNA from a dam- strain to cut here",
            )

    if dcm and dcm_state in (Blocking.BLOCKED, Blocking.IMPAIRED):
        positions = _find_dcm(sequence, circular)
        hit = _motif_overlaps_site(
            sequence, site_start, site_length, positions, DCM_METHYLATED, circular
        )
        if hit is not None:
            motif = "".join(sequence[(hit + i) % len(sequence)] for i in range(5))
            return MethylationCall(
                dcm_state, "dcm", motif,
                f"overlapping Dcm site {motif} at {hit + 1}; "
                f"prepare DNA from a dcm- strain to cut here",
            )

    if dam_state is None and dcm_state is None:
        return MethylationCall(Blocking.UNKNOWN)
    return MethylationCall(Blocking.NOT_SENSITIVE)
