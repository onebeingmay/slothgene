"""Turning an alignment into a list of differences a biologist can act on.

Three things here are not optional if the output is to be trusted:

* **Left normalisation.** An indel in a homopolymer can be written at several
  positions with identical meaning. The VCF convention is to shift it as far
  left as possible; without it two tools never agree on a coordinate.
* **Homopolymer artefact flagging.** Nanopore whole-plasmid sequencing has a
  systematic weakness in homopolymer runs, so even a perfect clone shows the
  occasional 1 bp indel in a run of A's. Reporting those as ``FRAMESHIFT``
  without a caveat is the fastest way to make a tool untrustworthy.
* **Spliced CDS coordinates.** A coding sequence with several segments must be
  translated along its joined segments, not as one interval, or every variant
  in a multi-segment CDS gets the wrong codon.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from ..seq import coords
from ..seq.feature import Feature
from ..seq.record import Record
from .circular import Alignment

CIGAR_RE = re.compile(r"(\d+)([=XIDM])")

SNV = "snv"
INSERTION = "insertion"
DELETION = "deletion"

#: A run of at least this many identical bases is where long-read basecallers
#: miscount, so short indels inside one are suspect.
HOMOPOLYMER_RUN = 4


@dataclass
class Consequence:
    feature: str
    feature_type: str
    effect: str                 # synonymous | missense | nonsense | frameshift | ...
    codon: Optional[int] = None
    ref_aa: str = ""
    alt_aa: str = ""
    description: str = ""


@dataclass
class Variant:
    kind: str
    position: int               # 1-based on the reference
    ref: str
    alt: str
    likely_artifact: bool = False
    artifact_reason: str = ""
    consequences: List[Consequence] = field(default_factory=list)

    @property
    def label(self) -> str:
        if self.kind == SNV:
            return f"{self.position} {self.ref}>{self.alt}"
        if self.kind == DELETION:
            return f"{self.position} del{self.ref}"
        return f"{self.position} ins{self.alt}"

    def __repr__(self) -> str:
        mark = " (likely artefact)" if self.likely_artifact else ""
        effects = ", ".join(c.description for c in self.consequences)
        return f"<{self.label}{mark}{' ' + effects if effects else ''}>"


def parse_cigar(cigar: str) -> List[Tuple[int, str]]:
    return [(int(n), op) for n, op in CIGAR_RE.findall(cigar or "")]


def _homopolymer_run(sequence: str, position: int) -> int:
    """Length of the run of identical bases covering ``position``."""
    n = len(sequence)
    if not n:
        return 0
    position = max(0, min(position, n - 1))
    base = sequence[position]
    left = position
    while left > 0 and sequence[left - 1] == base:
        left -= 1
    right = position
    while right + 1 < n and sequence[right + 1] == base:
        right += 1
    return right - left + 1


def _left_normalise(
    reference: str, position: int, ref_allele: str, alt_allele: str
) -> Tuple[int, str, str]:
    """Shift an indel as far left as it can go without changing its meaning."""
    if ref_allele and alt_allele:
        return position, ref_allele, alt_allele      # substitutions do not shift
    allele = ref_allele or alt_allele
    while position > 0 and allele and reference[position - 1] == allele[-1]:
        position -= 1
        allele = reference[position] + allele[:-1]
    if ref_allele:
        return position, allele, ""
    return position, "", allele


def call_variants(alignment: Alignment, *, reference_record: Optional[Record] = None
                  ) -> List[Variant]:
    """Walk the alignment and report every difference."""
    if not alignment.aligned:
        return []

    reference = alignment.reference
    n = len(reference)
    rotated = alignment.rotated_reference
    query = alignment.oriented_query
    rotation = alignment.ref_rotation

    variants: List[Variant] = []
    ref_i = query_i = 0
    for count, op in parse_cigar(alignment.cigar):
        if op in ("=", "M"):
            ref_i += count
            query_i += count
        elif op == "X":
            for d in range(count):
                pos = ref_i + d
                variants.append(
                    Variant(SNV, coords.normalize(rotation + pos, n) + 1,
                            rotated[pos], query[query_i + d])
                )
            ref_i += count
            query_i += count
        elif op == "D":
            deleted = rotated[ref_i : ref_i + count]
            pos, ref_allele, _ = _left_normalise(rotated, ref_i, deleted, "")
            variants.append(
                Variant(DELETION, coords.normalize(rotation + pos, n) + 1,
                        ref_allele, "")
            )
            ref_i += count
        elif op == "I":
            inserted = query[query_i : query_i + count]
            pos, _, alt_allele = _left_normalise(rotated, ref_i, "", inserted)
            variants.append(
                Variant(INSERTION, coords.normalize(rotation + pos, n) + 1,
                        "", alt_allele)
            )
            query_i += count

    for variant in variants:
        _flag_artifact(variant, reference)
        if reference_record is not None:
            variant.consequences = annotate_consequences(variant, reference_record)
    return variants


def _flag_artifact(variant: Variant, reference: str) -> None:
    """Mark short indels inside homopolymer runs as probable basecall noise."""
    if variant.kind == SNV:
        return
    size = len(variant.ref or variant.alt)
    if size > 2:
        return
    run = _homopolymer_run(reference, variant.position - 1)
    if run >= HOMOPOLYMER_RUN:
        base = reference[min(variant.position - 1, len(reference) - 1)]
        variant.likely_artifact = True
        variant.artifact_reason = (
            f"{size} bp indel inside a {run} bp {base}-homopolymer; long-read "
            f"basecallers systematically miscount these"
        )


# -- consequences ----------------------------------------------------------

def _cds_map(feature: Feature, length: int) -> List[int]:
    """Reference positions in coding order, honouring segments and strand."""
    positions: List[int] = []
    for segment in feature.segments:
        positions.extend(range(segment.start, segment.end))
    if feature.strand < 0:
        positions.reverse()
    codon_start = int(feature.qualifiers.get("codon_start", 1) or 1)
    return positions[codon_start - 1 :]


def annotate_consequences(variant: Variant, record: Record) -> List[Consequence]:
    """Describe what a variant does to each feature it touches."""
    from Bio.Seq import Seq

    n = len(record)
    pos0 = variant.position - 1
    out: List[Consequence] = []
    # An insertion sits between two reference bases and covers neither, so
    # its span is one position wide however long the inserted run is.
    # Two different numbers: how many bases the variant changes, and how much
    # reference it sits on.  An insertion is between two bases and covers
    # neither, however long it is.
    indel = len(variant.ref or variant.alt)
    size = len(variant.ref) if variant.ref else 1
    span = (pos0, coords.normalize(pos0 + max(size, 1), n))

    for feature in record.features:
        # A whole-circle feature reads as start == end, which is also how an
        # empty one reads; taken at face value it covers nothing.
        outer = ((0, n) if feature.start == feature.end and len(feature)
                 else feature.span)
        if not coords.overlaps(outer, span, n):
            continue
        # A multi-segment feature only covers its segments; the bounding span
        # also covers the introns between them.
        if feature.is_multi_segment and not any(
            coords.overlaps((s.start, s.end), span, n) for s in feature.segments
        ):
            out.append(
                Consequence(feature.name, feature.type, "intronic",
                            description=f"between segments of {feature.name}")
            )
            continue
        if feature.type not in ("CDS", "gene"):
            offset = _offset_within(feature, pos0, n)
            out.append(
                Consequence(
                    feature.name, feature.type, "in_feature",
                    description=(f"position {offset + 1} of {len(feature)} "
                                 f"in {feature.name}"),
                )
            )
            continue

        mapping = _cds_map(feature, n)
        try:
            index = mapping.index(pos0)
        except ValueError:
            out.append(
                Consequence(feature.name, feature.type, "complex",
                            description=f"affects {feature.name} at a segment edge")
            )
            continue

        if variant.kind == SNV:
            codon_index = index // 3
            frame = index % 3
            codon_positions = mapping[codon_index * 3 : codon_index * 3 + 3]
            if len(codon_positions) < 3:
                continue
            # ``codon_positions`` are forward-strand indices in coding order,
            # so a reverse-strand codon is already reversed and only needs each
            # base complemented to read 5'->3' along the feature.
            bases = [record.sequence[p] for p in codon_positions]
            if feature.strand < 0:
                bases = [coords.complement(b) for b in bases]
            ref_codon = "".join(bases)
            alt_base = variant.alt if feature.strand > 0 else coords.complement(variant.alt)
            alt_codon = ref_codon[:frame] + alt_base + ref_codon[frame + 1 :]
            ref_aa = str(Seq(ref_codon).translate())
            alt_aa = str(Seq(alt_codon).translate())
            if ref_aa == alt_aa:
                effect, text = "synonymous", (
                    f"silent at codon {codon_index + 1} of {feature.name}")
            elif alt_aa == "*":
                effect, text = "nonsense", (
                    f"PREMATURE STOP at codon {codon_index + 1} of {feature.name}")
            elif codon_index == 0:
                effect, text = "start_lost", f"START LOST in {feature.name}"
            else:
                effect, text = "missense", (
                    f"{ref_aa}{codon_index + 1}{alt_aa} in {feature.name}")
            out.append(
                Consequence(feature.name, feature.type, effect,
                            codon=codon_index + 1, ref_aa=ref_aa, alt_aa=alt_aa,
                            description=text)
            )
        else:
            codon_index = index // 3
            if indel % 3:
                out.append(
                    Consequence(
                        feature.name, feature.type, "frameshift",
                        codon=codon_index + 1,
                        description=(f"FRAMESHIFT at codon {codon_index + 1} "
                                     f"of {feature.name} ({indel} bp "
                                     f"{'deletion' if variant.kind == DELETION else 'insertion'})"),
                    )
                )
            else:
                kind = ("in-frame deletion" if variant.kind == DELETION
                        else "in-frame insertion")
                out.append(
                    Consequence(
                        feature.name, feature.type,
                        f"inframe_{'deletion' if variant.kind == DELETION else 'insertion'}",
                        codon=codon_index + 1,
                        description=(f"{kind} of {indel // 3} residue(s) at codon "
                                     f"{codon_index + 1} of {feature.name}"),
                    )
                )
    return out


def _offset_within(feature: Feature, position: int, length: int) -> int:
    seen = 0
    for segment in feature.segments:
        if segment.start <= position < segment.end:
            return seen + (position - segment.start)
        seen += len(segment)
    return 0


# -- clustering and verdict ------------------------------------------------

#: Differences closer together than this are almost certainly one event that
#: the aligner has split, not independent mutations.
CLUSTER_WINDOW = 12

#: An indel at least this long is a structural change, not a point mutation.
STRUCTURAL_SIZE = 50


@dataclass
class VariantCluster:
    """Neighbouring differences treated as the single event they probably are."""

    variants: List[Variant]

    @property
    def start(self) -> int:
        return min(v.position for v in self.variants)

    @property
    def end(self) -> int:
        return max(v.position + len(v.ref or v.alt) for v in self.variants)

    @property
    def net_length_change(self) -> int:
        """Bases gained minus bases lost across the whole cluster."""
        return sum(
            len(v.alt) - len(v.ref) for v in self.variants if v.kind != SNV
        )

    @property
    def is_complex(self) -> bool:
        return len(self.variants) > 1

    @property
    def coding_features(self) -> List[str]:
        """Coding sequences this cluster actually lands in."""
        return sorted({
            c.feature for v in self.variants for c in v.consequences
            if c.feature_type in ("CDS", "gene")
        })

    @property
    def frameshifting(self) -> bool:
        """A frameshift needs a reading frame to shift.

        An indel of non-multiple-of-three length in an intergenic spacer is
        just an indel; calling it a frameshift overstates it and sends people
        chasing a problem that is not there.
        """
        return bool(self.coding_features) and self.net_length_change % 3 != 0

    @property
    def all_artifacts(self) -> bool:
        return bool(self.variants) and all(v.likely_artifact for v in self.variants)

    def describe(self) -> str:
        if not self.is_complex:
            variant = self.variants[0]
            effects = "; ".join(c.description for c in variant.consequences)
            return f"{variant.label}{' — ' + effects if effects else ''}"
        change = self.net_length_change
        delta = (f"net {change:+d} bp" if change else "net length unchanged")
        features = sorted({
            c.feature for v in self.variants for c in v.consequences
        })
        where = f" in {', '.join(features)}" if features else ""
        frame = ""
        if change and self.coding_features:
            frame = (" — FRAMESHIFT" if self.frameshifting
                     else " — in frame, no frameshift")
        elif change:
            frame = " — non-coding"
        return (f"{self.start}–{self.end}: {len(self.variants)} changes within "
                f"{self.end - self.start} bp, {delta}{where}{frame}")


def cluster_variants(
    variants: Sequence[Variant], window: int = CLUSTER_WINDOW
) -> List[VariantCluster]:
    """Group differences that are too close together to be independent.

    The aligner minimises edit distance, not biological plausibility, so one
    real event often comes back as several adjacent indels and substitutions.
    Reporting each as its own frameshift overstates the damage badly: three
    deletions of 1, 2 and 1 bp are one 4 bp event, not three frameshifts.
    """
    ordered = sorted(variants, key=lambda v: v.position)
    clusters: List[VariantCluster] = []
    current: List[Variant] = []
    for variant in ordered:
        if current and variant.position - current[-1].position <= window:
            current.append(variant)
        else:
            if current:
                clusters.append(VariantCluster(current))
            current = [variant]
    if current:
        clusters.append(VariantCluster(current))
    return clusters


PERFECT = "perfect"
MINOR = "minor"
STRUCTURAL = "structural"
UNALIGNED = "unaligned"


@dataclass
class Verdict:
    """The answer to "did my cloning work?"."""

    status: str
    identity: float
    clusters: List[VariantCluster] = field(default_factory=list)
    reference_covered: float = 1.0
    missing_bp: int = 0
    headline: str = ""
    notes: List[str] = field(default_factory=list)

    @property
    def real_clusters(self) -> List[VariantCluster]:
        """Clusters that are not wholly explained by basecalling noise."""
        return [c for c in self.clusters if not c.all_artifacts]

    def __repr__(self) -> str:
        return f"<Verdict {self.status}: {self.headline}>"


def summarise(
    alignment: Alignment,
    variants: Sequence[Variant],
    *,
    reference_record: Optional[Record] = None,
) -> Verdict:
    """Turn an alignment and its variants into a plain-language verdict."""
    if not alignment.aligned:
        return Verdict(
            UNALIGNED, 0.0,
            headline=alignment.note or alignment.placement.note or
            "could not be placed on this reference",
        )

    reference_length = len(alignment.reference)
    clusters = cluster_variants(variants)
    notes: List[str] = []
    if alignment.placement.multimer > 1:
        notes.append(
            f"assembly is about {alignment.placement.multimer}x the reference "
            f"length; one copy was compared"
        )

    deleted = sum(
        len(v.ref) for v in variants if v.kind == DELETION
    )
    covered = max(0.0, 1.0 - deleted / reference_length)
    structural = [
        v for v in variants
        if v.kind in (DELETION, INSERTION) and len(v.ref or v.alt) >= STRUCTURAL_SIZE
    ]

    real = [c for c in clusters if not c.all_artifacts]
    artifacts = len(clusters) - len(real)
    if artifacts:
        notes.append(
            f"{artifacts} difference(s) sit in homopolymer runs and are most "
            f"likely basecalling noise rather than real mutations"
        )

    if structural or covered < 0.9:
        biggest = max((len(v.ref or v.alt) for v in structural), default=deleted)
        return Verdict(
            STRUCTURAL, alignment.identity, clusters, covered, deleted,
            headline=(
                f"{deleted:,} bp of the {reference_length:,} bp reference is "
                f"missing ({covered:.0%} present) — this is not the intended "
                f"construct"
            ),
            notes=notes + [
                "the per-difference list below comes from forcing a global "
                "alignment onto a largely absent reference and is not "
                "meaningful; the missing length is the finding"
            ],
        )

    if not real:
        return Verdict(
            PERFECT, alignment.identity, clusters, covered, 0,
            headline=(
                "matches the reference exactly" if not clusters
                else "matches the reference apart from likely basecalling noise"
            ),
            notes=notes,
        )

    frameshifts = [c for c in real if c.frameshifting]
    headline = (
        f"{len(real)} difference(s) from the reference"
        + (f", including {len(frameshifts)} frameshift(s)" if frameshifts else "")
    )
    return Verdict(MINOR, alignment.identity, clusters, covered, deleted,
                   headline=headline, notes=notes)
