"""Melting temperature and secondary structure.

Two engines, deliberately:

* **primer3** is the default. It shares thermodynamic tables with the hairpin
  and dimer calculations, so every number a primer panel shows is internally
  consistent, and it matches what Primer3 and Benchling report.
* **Biopython** (`Bio.SeqUtils.MeltingTemp`) is the fallback, using
  SantaLucia & Hicks 2004 nearest-neighbour parameters with the Owczarzy 2008
  salt correction -- the right correction for PCR.

Neither is reimplemented here. Both libraries already have the nearest-neighbour
thermodynamics correct, and a third hand-rolled version would only be a new
source of disagreement.

A caveat worth carrying into any UI built on this: different tools use
different models and all of them are defensible, so **always show the method
name next to the number**. A Tm that disagrees with NEB's calculator is not
necessarily wrong, but a user comparing silently across tools will think it is.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

try:                                    # pragma: no cover - import guard
    import primer3
    HAVE_PRIMER3 = True
except ImportError:                     # pragma: no cover
    primer3 = None
    HAVE_PRIMER3 = False

#: Conditions typical of a standard PCR; overridable everywhere.
DEFAULT_NA_MM = 50.0
DEFAULT_MG_MM = 1.5
DEFAULT_DNTP_MM = 0.6
DEFAULT_PRIMER_NM = 250.0


@dataclass(frozen=True)
class Structure:
    """A predicted secondary structure."""

    kind: str                   # hairpin | homodimer | heterodimer | end_stability
    found: bool
    tm: float = 0.0
    dg: float = 0.0             # kcal/mol; more negative is more stable
    structure: str = ""

    @property
    def concerning(self) -> bool:
        """Thresholds expressed as free energy, which predicts artefacts
        better than Tm does."""
        limit = -3.0 if self.kind == "hairpin" else -5.0
        return self.found and self.dg < limit


def tm(
    sequence: str,
    *,
    method: str = "primer3",
    na_mM: float = DEFAULT_NA_MM,
    mg_mM: float = DEFAULT_MG_MM,
    dntp_mM: float = DEFAULT_DNTP_MM,
    primer_nM: float = DEFAULT_PRIMER_NM,
    dmso_pct: float = 0.0,
) -> float:
    """Melting temperature in degrees Celsius.

    Pass only the portion that actually anneals -- a 5' tail does not base-pair
    on the first cycle and including it inflates the number badly.
    """
    sequence = (sequence or "").upper()
    if len(sequence) < 2:
        return 0.0

    if method == "primer3" and HAVE_PRIMER3:
        value = primer3.calc_tm(
            sequence, mv_conc=na_mM, dv_conc=mg_mM,
            dntp_conc=dntp_mM, dna_conc=primer_nM,
        )
        return value - 0.75 * dmso_pct if dmso_pct else value

    from Bio.SeqUtils import MeltingTemp as mt

    if method == "wallace":
        return float(mt.Tm_Wallace(sequence))
    value = float(
        mt.Tm_NN(
            sequence, nn_table=mt.DNA_NN4, Na=na_mM, Mg=mg_mM,
            dNTPs=dntp_mM, dnac1=primer_nM, dnac2=0, saltcorr=7,
        )
    )
    if dmso_pct:
        value = mt.chem_correction(value, DMSO=dmso_pct)
    return value


def _structure(kind: str, result) -> Structure:
    if result is None:
        return Structure(kind, False)
    return Structure(
        kind=kind,
        found=bool(getattr(result, "structure_found", False)),
        tm=float(getattr(result, "tm", 0.0) or 0.0),
        dg=float(getattr(result, "dg", 0.0) or 0.0) / 1000.0,   # cal -> kcal
        structure=str(getattr(result, "ascii_structure", "") or ""),
    )


#: primer3 refuses a thermodynamic alignment where every sequence is longer
#: than this.  A cloning primer carrying a homology arm routinely is, and a
#: structure check is advice -- it must not be what stops a PCR being run.
THERMO_MAX = 60


def _fit(sequence: str) -> str:
    """The end of an oligo a structure check can still be run on.

    The 3' end is the end that has to be free for the polymerase, so that is
    the end kept.

    shortcut: a tail longer than 60 nt is not examined, so a dimer formed
    entirely between two long Gibson arms is missed; upgrade when a folding
    library without primer3's length limit is worth the dependency.
    """
    return sequence.upper()[-THERMO_MAX:]


def hairpin(sequence: str, **kw) -> Structure:
    if not HAVE_PRIMER3:
        return Structure("hairpin", False)
    return _structure("hairpin", primer3.calc_hairpin(_fit(sequence), **kw))


def homodimer(sequence: str, **kw) -> Structure:
    if not HAVE_PRIMER3:
        return Structure("homodimer", False)
    return _structure("homodimer", primer3.calc_homodimer(_fit(sequence), **kw))


def heterodimer(a: str, b: str, **kw) -> Structure:
    if not HAVE_PRIMER3:
        return Structure("heterodimer", False)
    return _structure("heterodimer", primer3.calc_heterodimer(_fit(a), _fit(b), **kw))


def end_stability(a: str, b: str, **kw) -> Structure:
    """3'-end stability -- the metric that actually predicts primer-dimer."""
    if not HAVE_PRIMER3:
        return Structure("end_stability", False)
    return _structure(
        "end_stability", primer3.calc_end_stability(_fit(a), _fit(b), **kw)
    )


def gc_content(sequence: str) -> float:
    s = (sequence or "").upper()
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    return gc / (gc + at) if gc + at else 0.0


def gc_clamp(sequence: str) -> int:
    """How many of the last five bases are G or C.

    One or two is good; three or more over-stabilises the 3' end and
    encourages mispriming.
    """
    return sum(1 for ch in (sequence or "").upper()[-5:] if ch in "GC")


def longest_homopolymer(sequence: str) -> int:
    best = run = 1
    s = (sequence or "").upper()
    for i in range(1, len(s)):
        run = run + 1 if s[i] == s[i - 1] else 1
        best = max(best, run)
    return best if s else 0
