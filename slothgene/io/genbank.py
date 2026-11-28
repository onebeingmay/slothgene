"""GenBank import/export, the lingua franca between cloning tools.

Biopython does the parsing; this module's job is the two things it does not do
for us:

* recognising that ``join(10593..10623,1..284)`` on a circular record is one
  feature **crossing the origin**, not two separate pieces, and
* carrying feature **colours** through, using the ``/ApEinfo_fwdcolor``
  convention that ApE, Benchling and SnapGene all understand.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from ..seq.dseq import Dseq
from ..seq.feature import Feature, Segment
from ..seq.record import Record

COLOR_QUALIFIERS = ("ApEinfo_fwdcolor", "ApEinfo_revcolor", "color", "Color")
_SKIP_QUALIFIERS = set(COLOR_QUALIFIERS) | {"ApEinfo_graphicformat", "ApEinfo_label"}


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
    a, b = parts
    return int(a.end) == length and int(b.start) == 0


def from_seqrecord(sr: SeqRecord, name: str | None = None) -> Record:
    sequence = str(sr.seq).upper()
    length = len(sequence)
    circular = str(sr.annotations.get("topology", "")).lower() == "circular"

    features: List[Feature] = []
    for feat in sr.features:
        if feat.type == "source":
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
        wraps = circular and _is_origin_crossing(parts, length)
        segments = [
            Segment(int(p.start), int(p.end), color=color) for p in parts
        ]
        segments.sort(key=lambda s: s.start)
        if wraps:
            # Store the piece that runs up to the origin first.
            segments.sort(key=lambda s: s.start, reverse=True)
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
                wraps=wraps,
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
        annotations=annotations,
    )


def read(path: str | Path) -> Record:
    path = Path(path)
    sr = next(SeqIO.parse(str(path), "genbank"))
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
    sr = SeqRecord(
        Seq(record.sequence),
        id=record.name[:16] or "unnamed",
        name=record.name[:16] or "unnamed",
        description=record.description or "",
    )
    sr.annotations["molecule_type"] = "ds-DNA"
    sr.annotations["topology"] = "circular" if record.circular else "linear"
    for key in ("organism", "source", "date", "accession"):
        if key in record.annotations:
            sr.annotations[key] = record.annotations[key]

    for f in record.features:
        parts = [
            SimpleLocation(s.start, s.end, strand=f.strand) for s in f.segments
        ]
        if f.wraps:
            # GenBank wants the piece ending at the origin written first.
            parts.sort(key=lambda p: int(p.start), reverse=True)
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


def write(record: Record, path: str | Path) -> Path:
    path = Path(path)
    SeqIO.write(to_seqrecord(record), str(path), "genbank")
    return path
