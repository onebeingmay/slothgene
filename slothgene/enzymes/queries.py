"""The questions people actually ask of a plasmid before cloning."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence

from ..seq import coords
from ..seq.record import Record
from . import methylation
from .enzyme import CutSite, Enzyme, find_sites, load_enzymes, resolve_all

#: REBASE records suppliers by full name.
NEB = "New England Biolabs"


def commercial_enzymes(supplier: str = NEB, min_site: int = 6) -> List[Enzyme]:
    """Enzymes a lab can actually buy, with sites long enough to be useful."""
    return [
        e for e in load_enzymes().values()
        if any(supplier in s for s in e.suppliers) and e.site_length >= min_site
    ]


@dataclass
class SiteReport:
    enzyme: Enzyme
    sites: List[CutSite]
    blocked: List[CutSite]

    @property
    def n(self) -> int:
        return len(self.sites)

    @property
    def positions(self) -> List[int]:
        """1-based recognition-site starts, as a user would read them."""
        return sorted(s.site_start + 1 for s in self.sites)


def site_map(
    record: Record,
    enzymes: Optional[Sequence[str | Enzyme]] = None,
    *,
    respect_methylation: bool = True,
) -> Dict[str, SiteReport]:
    """Every cut site for every enzyme, in one pass."""
    pool = resolve_all(enzymes) if enzymes is not None else commercial_enzymes()
    sequence = record.sequence
    dam = bool(record.annotations.get("dam", False))
    dcm = bool(record.annotations.get("dcm", False))

    out: Dict[str, SiteReport] = {}
    for enz in pool:
        usable: List[CutSite] = []
        blocked: List[CutSite] = []
        for site in find_sites(enz, sequence, record.circular):
            if respect_methylation:
                verdict = methylation.call(
                    enz.name, site.site_start, enz.site_length, sequence,
                    circular=record.circular, dam=dam, dcm=dcm,
                )
                if not verdict.cuts:
                    blocked.append(site)
                    continue
            usable.append(site)
        out[enz.name] = SiteReport(enz, usable, blocked)
    return out


def unique_cutters(record: Record, enzymes=None, **kw) -> List[SiteReport]:
    """Enzymes that cut exactly once -- the ones you can linearise with."""
    reports = site_map(record, enzymes, **kw)
    return sorted(
        (r for r in reports.values() if r.n == 1), key=lambda r: r.enzyme.name
    )


def non_cutters(record: Record, enzymes=None, **kw) -> List[SiteReport]:
    """Enzymes absent from the molecule -- candidates for adding a new site."""
    reports = site_map(record, enzymes, **kw)
    return sorted(
        (r for r in reports.values() if r.n == 0), key=lambda r: r.enzyme.name
    )


def cutters_n_times(record: Record, n: int, enzymes=None, **kw) -> List[SiteReport]:
    reports = site_map(record, enzymes, **kw)
    return sorted(
        (r for r in reports.values() if r.n == n), key=lambda r: r.enzyme.name
    )


def cuts_in_region(
    record: Record, start: int, end: int, enzymes=None,
    *, but_not_outside: bool = False, **kw,
) -> List[SiteReport]:
    """Enzymes cutting inside ``[start, end)``.

    With ``but_not_outside`` this finds enzymes that cut *only* there -- the
    query for excising a cassette without touching the backbone.
    """
    n = len(record)
    reports = site_map(record, enzymes, **kw)
    out = []
    for report in reports.values():
        inside = [
            s for s in report.sites
            if coords.overlaps((s.site_start, s.site_start + 1), (start, end), n)
        ]
        if not inside:
            continue
        if but_not_outside and len(inside) != report.n:
            continue
        out.append(SiteReport(report.enzyme, inside, report.blocked))
    return sorted(out, key=lambda r: r.enzyme.name)
