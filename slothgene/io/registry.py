"""Format detection and a single front door for reading and writing."""

from __future__ import annotations

from pathlib import Path
from typing import List

from ..seq.record import Record
from . import ab1, fasta, genbank, snapgene

SNAPGENE_SUFFIXES = {".dna"}
GENBANK_SUFFIXES = {".gb", ".gbk", ".genbank", ".ape"}
FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".seq", ".txt"}
FASTQ_SUFFIXES = {".fq", ".fastq"}
AB1_SUFFIXES = {".ab1"}

READABLE = (
    SNAPGENE_SUFFIXES | GENBANK_SUFFIXES | FASTA_SUFFIXES | FASTQ_SUFFIXES | AB1_SUFFIXES
)


def detect(path: str | Path) -> str:
    """Identify a file's format from its magic bytes, falling back to suffix."""
    path = Path(path)
    try:
        head = path.open("rb").read(16)
    except OSError:
        head = b""
    if head[:1] == b"\x09" and b"SnapGene" in head:
        return "snapgene"
    if head[:4] == b"ABIF":
        return "ab1"
    if head[:5] == b"LOCUS":
        return "genbank"
    if head[:1] == b">":
        return "fasta"
    if head[:1] == b"@":
        return "fastq"

    suffix = path.suffix.lower()
    if suffix in SNAPGENE_SUFFIXES:
        return "snapgene"
    if suffix in GENBANK_SUFFIXES:
        return "genbank"
    if suffix in FASTQ_SUFFIXES:
        return "fastq"
    if suffix in AB1_SUFFIXES:
        return "ab1"
    if suffix in FASTA_SUFFIXES:
        return "fasta"
    raise ValueError(f"cannot determine the format of {path}")


def read(path: str | Path, circular: bool | None = None) -> Record:
    """Read any supported design format into a :class:`Record`.

    ``circular`` overrides the topology, which matters for FASTA: a
    whole-plasmid assembly is circular but the file cannot say so.
    """
    path = Path(path)
    fmt = detect(path)
    if fmt == "snapgene":
        record = snapgene.read(path)
    elif fmt == "genbank":
        record = genbank.read(path)
    elif fmt == "fasta":
        record = fasta.read(path, circular=bool(circular))
    else:
        raise ValueError(
            f"{path.name} is a {fmt} file; read it with read_reads() instead"
        )
    if circular is not None and record.circular != circular:
        record.seq.circular = circular
        record.annotations["topology"] = "circular" if circular else "linear"
    return record


def read_reads(path: str | Path) -> List:
    """Read sequencing results (FASTA, FASTQ or ``.ab1``) as reads."""
    path = Path(path)
    fmt = detect(path)
    if fmt == "ab1":
        return [ab1.read(path)]
    return fasta.read_reads(path)


def write(record: Record, path: str | Path) -> Path:
    """Write a record, choosing the format from the file suffix."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in GENBANK_SUFFIXES:
        return genbank.write(record, path)
    if suffix in FASTA_SUFFIXES:
        return fasta.write(record, path)
    if suffix in SNAPGENE_SUFFIXES:
        return snapgene.write(record, path)
    raise ValueError(f"cannot write {suffix} files")
