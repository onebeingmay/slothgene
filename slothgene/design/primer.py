"""Primer design.

Primer3 does the hard thermodynamic search; two things are layered on top,
and both exist because Primer3 cannot know about them.

**Circular templates.** Primer3 has no concept of a circle, so a target near
the origin is unreachable. The record is rotated to centre the target, a
linear window is handed to Primer3, and every returned coordinate is mapped
back. That rotation is the whole trick.

**Uniqueness on the real template.** Primer3 only ever sees the window, so it
cannot tell that a candidate also binds six other places in the plasmid. Every
candidate is therefore re-checked against the *whole* circular sequence with
the PCR binding search, and anything that binds more than once is rejected.
On the reference plasmid a primer placed in the TRE promoter matches all seven
tandem tet operators -- this filter is the single most valuable thing the
module adds over calling Primer3 directly.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

from ..seq import coords
from ..seq.record import Primer, Record
from . import pcr
from . import tm as thermo

try:                                    # pragma: no cover
    import primer3
    HAVE_PRIMER3 = True
except ImportError:                     # pragma: no cover
    primer3 = None
    HAVE_PRIMER3 = False


@dataclass
class Candidate:
    """A designed primer with the numbers needed to judge it."""

    name: str
    sequence: str
    strand: int
    start: int                      # 0-based on the original record
    end: int
    tm: float
    gc: float
    hairpin_dg: float = 0.0
    self_dimer_dg: float = 0.0
    binding_sites: int = 1
    tail: str = ""

    @property
    def full_sequence(self) -> str:
        return self.tail + self.sequence

    @property
    def gc_clamp(self) -> int:
        return thermo.gc_clamp(self.sequence)

    def as_primer(self) -> Primer:
        return Primer(name=self.name, sequence=self.full_sequence)

    def __repr__(self) -> str:
        arrow = "->" if self.strand > 0 else "<-"
        return (f"<{self.name} {arrow} {self.start + 1}-{self.end} "
                f"Tm{self.tm:.1f} GC{self.gc:.0%}>")


@dataclass
class PrimerPair:
    forward: Candidate
    reverse: Candidate
    product_size: int
    heterodimer_dg: float = 0.0
    warnings: List[str] = field(default_factory=list)

    @property
    def tm_difference(self) -> float:
        return abs(self.forward.tm - self.reverse.tm)

    def __repr__(self) -> str:
        return (f"<PrimerPair {self.product_size} bp "
                f"Tm {self.forward.tm:.0f}/{self.reverse.tm:.0f}>")


def _window(record: Record, start: int, end: int, margin: int) -> Tuple[str, int]:
    """A linear window containing the target, plus where it starts.

    For a circular record the sequence is rotated so the target is centred,
    which is what makes targets spanning the origin designable at all.
    """
    n = len(record)
    span = coords.span_length(start, end, n) if record.circular else end - start
    if not record.circular:
        lo = max(0, start - margin)
        hi = min(n, end + margin)
        return record.sequence[lo:hi], lo

    want = min(n, span + 2 * margin)
    offset = coords.normalize(start - (want - span) // 2, n)
    rotated = coords.rotate(record.sequence, offset)
    return rotated[:want], offset


def pick_primers(
    record: Record,
    start: int,
    end: int,
    *,
    product_range: Tuple[int, int] = (200, 1200),
    tm_target: float = 60.0,
    size_range: Tuple[int, int] = (18, 27),
    n: int = 5,
    require_unique: bool = True,
    extra: Optional[dict] = None,
) -> List[PrimerPair]:
    """Design primer pairs that amplify ``[start, end)``.

    Coordinates are 0-based half-open on the record and may wrap the origin.
    """
    if not HAVE_PRIMER3:
        raise RuntimeError("primer design needs primer3-py")

    n_total = len(record)
    span = coords.span_length(start, end, n_total) if record.circular else end - start
    margin = max(product_range[1] - span, 200)
    template, offset = _window(record, start, end, margin)
    target_start = coords.normalize(start - offset, n_total) if record.circular \
        else start - offset
    if target_start + span > len(template):
        target_start = max(0, len(template) - span)

    global_args = {
        "PRIMER_OPT_SIZE": (size_range[0] + size_range[1]) // 2,
        "PRIMER_MIN_SIZE": size_range[0],
        "PRIMER_MAX_SIZE": size_range[1],
        "PRIMER_OPT_TM": tm_target,
        "PRIMER_MIN_TM": tm_target - 5,
        "PRIMER_MAX_TM": tm_target + 5,
        "PRIMER_MIN_GC": 35.0,
        "PRIMER_MAX_GC": 70.0,
        "PRIMER_GC_CLAMP": 1,
        "PRIMER_MAX_POLY_X": 4,
        "PRIMER_PRODUCT_SIZE_RANGE": [list(product_range)],
        "PRIMER_NUM_RETURN": max(n * 3, 10),
        "PRIMER_SALT_MONOVALENT": thermo.DEFAULT_NA_MM,
        "PRIMER_SALT_DIVALENT": thermo.DEFAULT_MG_MM,
        "PRIMER_DNTP_CONC": thermo.DEFAULT_DNTP_MM,
        "PRIMER_DNA_CONC": thermo.DEFAULT_PRIMER_NM,
    }
    if extra:
        global_args.update(extra)

    result = primer3.bindings.design_primers(
        {
            "SEQUENCE_ID": record.name[:40] or "target",
            "SEQUENCE_TEMPLATE": template,
            "SEQUENCE_TARGET": [target_start, max(1, span)],
        },
        global_args,
    )

    pairs: List[PrimerPair] = []
    returned = int(result.get("PRIMER_PAIR_NUM_RETURNED", 0) or 0)
    for i in range(returned):
        try:
            f_seq = result[f"PRIMER_LEFT_{i}_SEQUENCE"]
            r_seq = result[f"PRIMER_RIGHT_{i}_SEQUENCE"]
            f_pos, f_len = result[f"PRIMER_LEFT_{i}"]
            r_pos, r_len = result[f"PRIMER_RIGHT_{i}"]
        except KeyError:
            continue

        forward = _candidate(
            f"{record.name[:18]}_F{i + 1}", f_seq, 1,
            coords.normalize(offset + f_pos, n_total),
            coords.normalize(offset + f_pos + f_len, n_total),
            float(result.get(f"PRIMER_LEFT_{i}_TM", 0.0)),
            float(result.get(f"PRIMER_LEFT_{i}_GC_PERCENT", 0.0)) / 100.0,
        )
        reverse = _candidate(
            f"{record.name[:18]}_R{i + 1}", r_seq, -1,
            coords.normalize(offset + r_pos - r_len + 1, n_total),
            coords.normalize(offset + r_pos + 1, n_total),
            float(result.get(f"PRIMER_RIGHT_{i}_TM", 0.0)),
            float(result.get(f"PRIMER_RIGHT_{i}_GC_PERCENT", 0.0)) / 100.0,
        )

        warnings: List[str] = []
        if require_unique:
            for cand in (forward, reverse):
                cand.binding_sites = len(
                    pcr.find_binding_sites(
                        cand.sequence, record.sequence, circular=record.circular)
                )
            if forward.binding_sites != 1 or reverse.binding_sites != 1:
                continue        # binds elsewhere on the real template
        dimer = thermo.heterodimer(forward.sequence, reverse.sequence)
        if dimer.concerning:
            warnings.append(f"primer pair may dimerise ({dimer.dg:.1f} kcal/mol)")

        pairs.append(
            PrimerPair(
                forward=forward, reverse=reverse,
                product_size=int(result.get(f"PRIMER_PAIR_{i}_PRODUCT_SIZE", 0)),
                heterodimer_dg=dimer.dg, warnings=warnings,
            )
        )
        if len(pairs) >= n:
            break
    return pairs


def _candidate(name, seq, strand, start, end, tm_value, gc) -> Candidate:
    hp = thermo.hairpin(seq)
    sd = thermo.homodimer(seq)
    return Candidate(
        name=name, sequence=seq.upper(), strand=strand, start=start, end=end,
        tm=tm_value or thermo.tm(seq), gc=gc or thermo.gc_content(seq),
        hairpin_dg=hp.dg, self_dimer_dg=sd.dg,
    )


# -- tailed primers --------------------------------------------------------

#: Guard bases: most enzymes cut poorly at a blunt end, so a restriction site
#: added by a primer needs flanking sequence. Enzyme-specific in reality;
#: six is a safe default that works for the common cloning enzymes.
DEFAULT_GUARD = 6
GUARD_SEQUENCE = "TTAATT"


def restriction_tail(enzyme, guard: int = DEFAULT_GUARD) -> str:
    """A 5' tail that introduces a restriction site.

    The guard bases are not decoration: a site sitting flush against the end
    of a PCR product is cut inefficiently or not at all.
    """
    from ..enzymes.enzyme import Enzyme, _concrete, get

    enz = enzyme if isinstance(enzyme, Enzyme) else get(str(enzyme))
    # A degenerate site such as AccI's GTMKAC has to be spelled out: nobody
    # can order an oligo with an M in it.
    return (GUARD_SEQUENCE * 2)[:guard] + _concrete(enz.site)


def gibson_tails(
    upstream: str, downstream: str, *, homology: int = 25
) -> Tuple[str, str]:
    """Tails that make two fragments overlap for Gibson assembly.

    Returns ``(forward_tail, reverse_tail)`` where the forward tail carries the
    end of ``upstream`` and the reverse tail carries the start of
    ``downstream``, each already oriented for its primer.
    """
    forward_tail = upstream[-homology:].upper()
    reverse_tail = coords.reverse_complement(downstream[:homology].upper())
    return forward_tail, reverse_tail


def typeiis_tails(
    enzyme, overhang: str, *, spacer: Optional[str] = None, guard: int = 5
) -> str:
    """A Type IIS tail: guard, recognition site, spacer, then the overhang.

    The enzyme cuts outside its own site, so this layout places the designed
    four-base overhang exactly where the cut lands.  How far outside differs
    per enzyme -- BsaI cuts 1 base past its site, BbsI 2 -- so the spacer is
    derived from the enzyme rather than assumed.
    """
    from ..enzymes.enzyme import Enzyme, _concrete, get

    enz = enzyme if isinstance(enzyme, Enzyme) else get(str(enzyme))
    if not enz.is_type_iis:
        raise ValueError(f"{enz.name} is not a Type IIS enzyme")
    # The designed overhang has to start at the *first* cut along the top
    # strand: that is f5 for a 5' overhang but f3 for a 3' one, and 84 of the
    # Type IIS enzymes here cut the bottom strand first.
    reach = min(enz.f5, enz.f3)
    pad = spacer if spacer is not None else "A" * max(0, reach - enz.site_length)
    return (GUARD_SEQUENCE * 2)[:guard] + _concrete(enz.site) + pad + overhang.upper()


def check_internal_sites(sequence: str, enzyme) -> List[int]:
    """Where an assembly enzyme already cuts inside a fragment.

    An internal BsaI or BsmBI site silently destroys a Golden Gate reaction,
    so this check belongs in front of every Type IIS design.
    """
    from ..enzymes.enzyme import Enzyme, find_sites, get

    enz = enzyme if isinstance(enzyme, Enzyme) else get(str(enzyme))
    return [s.site_start + 1 for s in find_sites(enz, sequence.upper(), circular=False)]
