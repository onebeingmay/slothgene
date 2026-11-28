"""GenBank import/export, the lingua franca between cloning tools.

Biopython does the parsing; this module's job is the two things it does not do
for us:

* recognising that ``join(10593..10623,1..284)`` on a circular record is one
  feature **crossing the origin**, not two separate pieces, and
* carrying feature **colours** through, using the ``/ApEinfo_fwdcolor``
  convention that ApE, Benchling and SnapGene all understand.
"""

from __future__ import annotations

import re

from pathlib import Path
from typing import Any, Dict, List

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from ..seq.dseq import Dseq
from ..seq.feature import Feature, Segment
from ..seq.record import Primer, Record

COLOR_QUALIFIERS = ("ApEinfo_fwdcolor", "ApEinfo_revcolor", "color", "Color")
_SKIP_QUALIFIERS = set(COLOR_QUALIFIERS) | {"ApEinfo_graphicformat", "ApEinfo_label"}

#: Marks a ``primer_bind`` feature that is really one of our stored oligos, so
#: reading our own file back gives primers again rather than 30 new features.
PRIMER_QUALIFIER = "slothgene_primer"


def _first(value: Any) -> Any:
    if isinstance(value, (list, tuple)):
        return value[0] if value else ""
    return value


def _feature_name(feat: SeqFeature) -> str:
    for key in ("label", "gene", "product", "note", "standard_name", "locus_tag"):
        if key in feat.qualifiers:
            return str(_first(feat.qualifiers[key]))
    return feat.type or "feature"


def _is_origin_crossing(parts: List[SimpleLocation], length: int) -> bool:
    """True when a compound location is one feature wrapping position 0."""
    if len(parts) != 2:
        return False
    # Biopython hands back the parts of a reverse-strand join in
    # transcriptional order, so which one comes first says nothing.
    bounds = sorted((int(p.start), int(p.end)) for p in parts)
    return bounds[0][0] == 0 and bounds[1][1] == length


def from_seqrecord(sr: SeqRecord, name: str | None = None) -> Record:
    sequence = str(sr.seq).upper()
    length = len(sequence)
    circular = str(sr.annotations.get("topology", "")).lower() == "circular"

    features: List[Feature] = []
    primers: List[Primer] = []
    for feat in sr.features:
        if feat.type == "source":
            continue
        if feat.type == "primer_bind" and PRIMER_QUALIFIER in feat.qualifiers:
            primers.append(Primer(
                name=_feature_name(feat),
                # Biopython breaks a long qualifier across lines and the
                # parser rejoins it with a space; an oligo has none.
                sequence=re.sub(
                    r"\s+", "", str(_first(feat.qualifiers[PRIMER_QUALIFIER]))),
                description=str(_first(feat.qualifiers.get("note", [""]))),
            ))
            continue
        loc = feat.location
        if loc is None:
            continue
        parts = list(loc.parts) if isinstance(loc, CompoundLocation) else [loc]
        color = None
        for key in COLOR_QUALIFIERS:
            if key in feat.qualifiers:
                color = str(_first(feat.qualifiers[key]))
                break
        # Biopython hands back the parts of a minus-strand join reversed, so
        # putting them back in the order they were written is all that is
        # needed -- sorting by position instead reorders the exons of a
        # spliced feature, and of any feature that crosses the origin.
        ordered = list(reversed(parts)) if loc.strand == -1 else list(parts)
        # Only two pieces meeting at the origin are one span cut in half.
        # `join(1..200,801..1000)` is two exons that happen to sit at either
        # end, and reading it as a wrapping span loses the intron.
        origin_split = (
            circular and len(ordered) == 2
            and int(ordered[0].end) == length and int(ordered[1].start) == 0
            and int(ordered[0].start) > int(ordered[1].end)
        )
        segments = [
            Segment(int(p.start), int(p.end), color=color) for p in ordered
        ]
        qualifiers: Dict[str, Any] = {
            k: _first(v) for k, v in feat.qualifiers.items() if k not in _SKIP_QUALIFIERS
        }
        features.append(
            Feature(
                name=_feature_name(feat),
                type=feat.type,
                segments=segments,
                strand=-1 if loc.strand == -1 else 1,
                qualifiers=qualifiers,
                wraps=origin_split,
                joined=len(ordered) > 1 and not origin_split,
            )
        )

    annotations = {
        k: v for k, v in sr.annotations.items()
        if isinstance(v, (str, int, float))
    }
    annotations["topology"] = "circular" if circular else "linear"
    return Record(
        seq=Dseq.from_string(sequence, circular=circular),
        name=name or sr.name or sr.id or "unnamed",
        description=sr.description or "",
        features=features,
        primers=primers,
        annotations=annotations,
    )


def read(path: str | Path) -> Record:
    path = Path(path)
    sr = next(SeqIO.parse(str(path), "genbank"), None)
    if sr is None:
        raise ValueError(f"{path} holds no GenBank record")
    rec = from_seqrecord(sr, name=path.stem)
    rec.path = str(path)
    return rec


def read_all(path: str | Path) -> List[Record]:
    """Every record in a multi-entry GenBank file."""
    path = Path(path)
    out = []
    for sr in SeqIO.parse(str(path), "genbank"):
        rec = from_seqrecord(sr)
        rec.path = str(path)
        out.append(rec)
    return out


def to_seqrecord(record: Record) -> SeqRecord:
    # A LOCUS name cannot carry whitespace, and plasmid names routinely do;
    # left alone, Biopython refuses to write the file at all.
    locus = re.sub(r"\s+", "_", record.name or "").strip("_")[:16] or "unnamed"
    sr = SeqRecord(
        Seq(record.sequence),
        id=locus,
        name=locus,
        description=record.description or record.name or "",
    )
    sr.annotations["molecule_type"] = "ds-DNA"
    sr.annotations["topology"] = "circular" if record.circular else "linear"
    for key in ("organism", "source", "date", "accession", "comment"):
        if key in record.annotations:
            sr.annotations[key] = record.annotations[key]

    # Stored primers are written where they anneal: a `primer_bind` feature is
    # how every other tool keeps them, and leaving them out loses the oligos a
    # user just designed.  One oligo, one annotation -- so the plain feature is
    # dropped in favour of the marked one, but only for an oligo that actually
    # anneals: a mutagenic or too-short one keeps the feature it arrived with
    # rather than vanishing off the map.
    placed = {}
    for primer in record.primers:
        for site in _primer_sites(primer, record):
            f = Feature.from_span(
                primer.name, site.anneal_start, site.anneal_end, len(record),
                type="primer_bind", strand=site.strand,
                qualifiers={
                    PRIMER_QUALIFIER: primer.sequence,
                    **({"note": primer.description} if primer.description else {}),
                },
            )
            placed[primer.name] = f

    written = [f for f in record.features
               if not (f.type == "primer_bind" and f.name in placed)]
    for f in written + list(placed.values()):
        parts = [
            SimpleLocation(s.start, s.end, strand=f.strand) for s in f.segments
        ]
        # Biopython reverses the parts of every minus-strand join when it
        # extracts one, not only a wrapping one, so they are handed over the
        # other way round.  Written in our own order, Biopython -- and every
        # tool that reads the file -- gets the pieces back to front.
        if f.strand < 0 and len(parts) > 1:
            parts.reverse()
        location = parts[0] if len(parts) == 1 else CompoundLocation(parts)
        qualifiers: Dict[str, List[str]] = {"label": [f.name]}
        for key, value in f.qualifiers.items():
            if value == "" or value is None:
                continue
            qualifiers[key] = [str(value)]
        if f.color:
            qualifiers["ApEinfo_fwdcolor"] = [f.color]
            qualifiers["ApEinfo_revcolor"] = [f.color]
        sr.features.append(SeqFeature(location, type=f.type, qualifiers=qualifiers))

    return sr


def _primer_sites(primer, record: Record) -> list:
    """Where one stored primer anneals, best site first, at most one."""
    from ..design.pcr import find_binding_sites

    try:
        sites = find_binding_sites(primer, record.sequence,
                                   circular=record.circular)
    except Exception:                       # a primer that cannot be scanned
        return []
    return sorted(sites, key=lambda s: (len(s.mismatches), -s.tm))[:1]


def write(record: Record, path: str | Path) -> Path:
    path = Path(path)
    SeqIO.write(to_seqrecord(record), str(path), "genbank")
    return path
