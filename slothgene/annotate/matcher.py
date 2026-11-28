"""Finding known elements in an unknown sequence.

Three tiers, cheapest first, mirroring what SnapGene demonstrably does -- five
of the forty-two features in the reference plasmid are tagged
``detectionMode="exactProteinMatch"``, which only a protein-level tier can
reproduce:

1. **exact DNA**, both strands
2. **exact protein**, all six frames -- catches codon-optimised tags and CDSs
   that a DNA matcher misses entirely
3. **fuzzy**, seed-and-extend above an identity threshold

Circularity is handled once, by scanning a doubled sequence and keeping hits
that start before the origin.  Every tier inherits origin-wrapping for free.

One rule is deliberately *not* implemented: blanket suppression of contained
hits.  Real annotation is nested -- the reference plasmid keeps
``3' LTR (ΔU3)`` containing ``5' LTR (truncated)``, ``WPRE`` containing
``Factor Xa site``, and ``SV40 promoter`` containing ``SV40 ori``.  Dropping a
feature merely because something longer covers it would delete correct biology.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from ..seq.coords import normalize, reverse_complement
from ..seq.feature import Feature
from ..seq.record import Record
from .db import Entry, FeatureDB

TIER_DNA = "dna"
TIER_PROTEIN = "protein"
TIER_FUZZY = "fuzzy"
_TIER_RANK = {TIER_DNA: 3, TIER_PROTEIN: 2, TIER_FUZZY: 1}

STOP = "*"


@dataclass
class Hit:
    entry: Entry
    start: int              # 0-based, forward strand
    end: int                # exclusive; may exceed length before normalising
    strand: int
    tier: str
    identity: float = 1.0
    aliases: List[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def score(self) -> tuple:
        return (_TIER_RANK[self.tier], self.identity, self.length)


def _scan_region(sequence: str, circular: bool, longest: int) -> str:
    """Return the string to search: doubled far enough to span the origin."""
    if not circular:
        return sequence
    overhang = min(max(longest - 1, 0), len(sequence))
    return sequence + sequence[:overhang]


def _find_all(haystack: str, needle: str) -> List[int]:
    """Every occurrence, including overlapping ones.

    ``str.find`` in a loop stepping by one keeps tandem repeats intact; this is
    what returns all seven tet operators rather than the first.
    """
    out: List[int] = []
    if not needle:
        return out
    start = haystack.find(needle)
    while start != -1:
        out.append(start)
        start = haystack.find(needle, start + 1)
    return out


def match_dna(
    sequence: str, entries: Sequence[Entry], circular: bool = True
) -> List[Hit]:
    """Tier 1: exact matches of an entry's DNA, on either strand."""
    if not entries:
        return []
    n = len(sequence)
    longest = max(len(e.dna or "") for e in entries)
    scan = _scan_region(sequence, circular, longest)
    hits: List[Hit] = []
    for entry in entries:
        dna = (entry.dna or "").upper()
        if not dna or len(dna) > n:
            continue
        for strand, probe in ((1, dna), (-1, reverse_complement(dna))):
            if strand == -1 and probe == dna:
                continue        # palindrome: do not report it twice
            for start in _find_all(scan, probe):
                if start >= n:
                    continue
                hits.append(Hit(entry, start, start + len(probe), strand, TIER_DNA))
    return hits


def _translate(dna: str) -> str:
    from Bio.Seq import Seq

    usable = dna[: len(dna) - len(dna) % 3]
    return str(Seq(usable).translate())


def match_protein(
    sequence: str, entries: Sequence[Entry], circular: bool = True
) -> List[Hit]:
    """Tier 2: exact protein matches across all six reading frames.

    This is what finds a codon-optimised 3xFLAG or a resynthesised CDS whose
    DNA shares no long exact stretch with the reference.
    """
    proteins = [e for e in entries if e.protein and len(e.protein) >= 5]
    if not proteins:
        return []
    n = len(sequence)
    longest_nt = max(len(e.protein) * 3 for e in proteins)
    scan = _scan_region(sequence, circular, longest_nt + 3)
    rc_scan = reverse_complement(scan)
    hits: List[Hit] = []

    frames: List[Tuple[int, int, str]] = []
    for frame in range(3):
        frames.append((1, frame, _translate(scan[frame:])))
        frames.append((-1, frame, _translate(rc_scan[frame:])))

    for entry in proteins:
        protein = entry.protein.rstrip(STOP)
        if not protein or STOP in protein:
            continue
        for strand, frame, translated in frames:
            for aa_start in _find_all(translated, protein):
                nt_len = len(protein) * 3
                if strand == 1:
                    start = frame + aa_start * 3
                else:
                    # Map back out of the reverse-complement frame.
                    rc_start = frame + aa_start * 3
                    start = len(scan) - (rc_start + nt_len)
                if start < 0 or start >= n:
                    continue
                hits.append(
                    Hit(entry, start, start + nt_len, strand, TIER_PROTEIN)
                )
    return hits


def _identity(a: str, b: str) -> float:
    if not a or not b:
        return 0.0
    same = sum(1 for x, y in zip(a, b) if x == y)
    return same / max(len(a), len(b))


def match_fuzzy(
    sequence: str, entries: Sequence[Entry], circular: bool = True,
    *, min_identity: float = 0.90, seed: int = 14,
) -> List[Hit]:
    """Tier 3: ungapped seed-and-extend for near-identical elements.

    Deliberately conservative -- it only considers entries that share an exact
    seed, and compares at a fixed offset.  It is meant to catch a handful of
    point differences, not to stand in for a real aligner.
    """
    candidates = [
        e for e in entries if e.dna and len(e.dna) >= max(seed * 2, 40)
    ]
    if not candidates:
        return []
    n = len(sequence)
    longest = max(len(e.dna) for e in candidates)
    scan = _scan_region(sequence, circular, longest)
    hits: List[Hit] = []
    for entry in candidates:
        for strand in (1, -1):
            dna = entry.dna if strand == 1 else reverse_complement(entry.dna)
            placed = set()
            for offset in (0, len(dna) // 2, max(0, len(dna) - seed)):
                probe = dna[offset : offset + seed]
                if len(probe) < seed:
                    continue
                for found in _find_all(scan, probe):
                    start = found - offset
                    if start < 0 or start >= n or start in placed:
                        continue
                    window = scan[start : start + len(dna)]
                    if len(window) < len(dna):
                        continue
                    score = _identity(window, dna)
                    if score >= min_identity:
                        placed.add(start)
                        hits.append(
                            Hit(entry, start, start + len(dna), strand,
                                TIER_FUZZY, score)
                        )
    return hits


def resolve(hits: Iterable[Hit], length: int) -> List[Hit]:
    """Pick the best hit where several describe the same thing.

    Two kinds of redundancy are dropped:

    * repeated hits of the **same entry** over the same ground, and
    * two **different labels for the same span** -- ``3' LTR (ΔU3)`` and
      ``3' LTR (Delta-U3)`` are one feature spelled two ways, and reporting
      both just clutters the map.

    The test for the second case is **reciprocal** overlap, measured against
    the *longer* hit.  That distinction carries the whole rule: in the
    reference plasmid ``5' LTR (truncated)`` (3740-3920) sits entirely inside
    ``3' LTR (ΔU3)`` (3687-3920), so a containment test would delete it, while
    reciprocal overlap is only 77% and both survive.  Nesting is normal
    biology; identical spans are duplicates.
    """
    ordered = sorted(hits, key=lambda h: h.score, reverse=True)
    kept: List[Hit] = []
    for hit in ordered:
        redundant = False
        for other in kept:
            if hit.strand != other.strand:
                continue
            # A hit running past the origin is stored with ``end > length``,
            # so one that starts just after the origin has to be lifted into
            # the same frame before the two can be compared at all.
            overlap = max(
                min(hit.end, other.end + shift) - max(hit.start, other.start + shift)
                for shift in (-length, 0, length)
            )
            if overlap <= 0:
                continue
            same_entry = (
                hit.entry.name == other.entry.name
                and hit.entry.ftype == other.entry.ftype
            )
            if same_entry and overlap > 0.5 * min(hit.length, other.length):
                redundant = True
                break
            reciprocal = overlap / max(hit.length, other.length)
            if (not same_entry and hit.entry.ftype == other.entry.ftype
                    and reciprocal >= 0.9):
                other.aliases.append(hit.entry.name)
                redundant = True
                break
        if not redundant:
            kept.append(hit)
    return sorted(kept, key=lambda h: (h.start, -h.length))


def annotate(
    record: Record,
    db: FeatureDB,
    *,
    packs: Optional[Sequence[str]] = None,
    tiers: Sequence[str] = (TIER_DNA, TIER_PROTEIN, TIER_FUZZY),
    min_identity: float = 0.90,
) -> List[Feature]:
    """Annotate a record against the database, returning new features."""
    sequence = record.sequence
    circular = record.circular
    n = len(record)

    entries = db.entries(packs)
    hits: List[Hit] = []
    if TIER_DNA in tiers:
        hits += match_dna(sequence, entries, circular)
    if TIER_PROTEIN in tiers:
        hits += match_protein(sequence, db.proteins(packs), circular)
    if TIER_FUZZY in tiers:
        found = {(h.entry.name, h.start) for h in hits}
        hits += [
            h for h in match_fuzzy(
                sequence, entries, circular, min_identity=min_identity)
            if (h.entry.name, h.start) not in found
        ]

    features: List[Feature] = []
    for hit in resolve(hits, n):
        start = normalize(hit.start, n)
        end = hit.end if hit.end <= n else normalize(hit.end, n)
        if not circular and hit.end > n:
            continue
        feature = Feature.from_span(
            hit.entry.name, start, end if end != start else n, n,
            type=hit.entry.ftype, strand=hit.strand,
            color=hit.entry.color, detection=f"slothgene:{hit.tier}",
            source=hit.entry.pack,
        )
        feature.identity = hit.identity
        if hit.entry.accession:
            feature.qualifiers["db_xref"] = hit.entry.accession
        if hit.entry.id is not None or hit.aliases:
            others = list(hit.aliases)
            if hit.entry.id is not None:
                others += db.aliases_for(hit.entry.id)
            if others:
                # Surfaced so a consensus merge the user disagrees with is
                # visible rather than silently applied.
                feature.qualifiers["also_known_as"] = ", ".join(dict.fromkeys(others))
        features.append(feature)
    return features
