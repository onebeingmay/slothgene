"""FASTA / FASTQ import and export.

Sequencing results arrive here as often as designs do, so reads carry their
quality scores when the file has them.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

from Bio import SeqIO

from ..seq.dseq import Dseq
from ..seq.record import Record


@dataclass
class Read:
    """One sequencing read, with Phred qualities when the format supplies them."""

    name: str
    sequence: str
    quality: Optional[List[int]] = None
    path: Optional[str] = None
    annotations: dict = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.sequence)

    @property
    def mean_quality(self) -> Optional[float]:
        if not self.quality:
            return None
        return sum(self.quality) / len(self.quality)


def read(path: str | Path, circular: bool = False) -> Record:
    """Read the first FASTA entry as a :class:`Record`."""
    path = Path(path)
    sr = next(SeqIO.parse(str(path), "fasta"), None)
    if sr is None:
        raise ValueError(f"{path} holds no FASTA record")
    rec = Record(
        seq=Dseq.from_string(str(sr.seq).upper(), circular=circular),
        name=sr.id or path.stem,
        description=sr.description or "",
        annotations={"topology": "circular" if circular else "linear"},
        path=str(path),
    )
    return rec


def read_reads(path: str | Path) -> List[Read]:
    """Read every entry of a FASTA or FASTQ file as sequencing reads."""
    path = Path(path)
    fmt = "fastq" if path.suffix.lower() in (".fq", ".fastq") else "fasta"
    out: List[Read] = []
    for sr in SeqIO.parse(str(path), fmt):
        quality = sr.letter_annotations.get("phred_quality") if fmt == "fastq" else None
        out.append(
            Read(
                name=sr.id or path.stem,
                sequence=str(sr.seq).upper(),
                quality=list(quality) if quality else None,
                path=str(path),
                annotations={"description": sr.description or ""},
            )
        )
    return out


def write(record: Record, path: str | Path, width: int = 80) -> Path:
    path = Path(path)
    seq = record.sequence
    header = f">{record.name}"
    if record.description:
        header += f" {record.description}"
    lines = [header] + [seq[i : i + width] for i in range(0, len(seq), width)]
    path.write_text("\n".join(lines) + "\n")
    return path
