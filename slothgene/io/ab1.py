"""Sanger / ABIF trace files.

Biopython reads the container; what it does not give us is a usable trim, so
Mott's algorithm is implemented here.

Note on what actually turns up in practice: whole-plasmid sequencing vendors
emit ``.ab1`` files that are **not** 800 bp Sanger reads.  The example data in
this repository contains 6,007 bp nanopore pseudo-traces, two per plasmid, at a
uniform Q48.  Both shapes must parse, and nothing here may assume a read is
short or that quality decays towards the 3' end.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Optional

from Bio import SeqIO

from .fasta import Read

#: Biopython exposes the four dye channels under these ABIF tags.
TRACE_TAGS = ("DATA9", "DATA10", "DATA11", "DATA12")

#: Peak locations. ABIF stores an instrument copy (``*1``) and an edited copy
#: (``*2``); vendor-generated traces frequently ship only the first, so both
#: must be accepted or the chromatogram silently goes missing.
PEAK_TAGS = ("PLOC2", "PLOC1")


def mott_trim(
    quality: List[int], cutoff: float = 0.05, min_length: int = 20
) -> tuple[int, int]:
    """Mott's trimming algorithm: the highest-scoring contiguous window.

    Each base scores ``cutoff - P(error)``; the trim window is the contiguous
    run with the greatest total score (Kadane's algorithm).  Returns a
    half-open ``[start, end)``; an empty window is returned as ``(0, 0)``.

    Unlike Biopython's ``"abi-trim"`` format this keeps the untrimmed
    coordinates, so a viewer can grey out the flanks instead of losing them.
    """
    if not quality:
        return (0, 0)
    best_sum = 0.0
    best = (0, 0)
    run_sum = 0.0
    run_start = 0
    for i, q in enumerate(quality):
        score = cutoff - 10 ** (-q / 10.0)
        if run_sum + score <= 0:
            run_sum = 0.0
            run_start = i + 1
        else:
            run_sum += score
            if run_sum > best_sum:
                best_sum = run_sum
                best = (run_start, i + 1)
    if best[1] - best[0] < min_length:
        return (0, 0)
    return best


def read(path: str | Path, trim: bool = False) -> Read:
    """Read one ``.ab1`` file.

    The returned :class:`~slothgene.io.fasta.Read` always holds the *full*
    sequence; the Mott window is recorded in ``annotations['trim']`` so callers
    can mask rather than discard.
    """
    path = Path(path)
    sr = next(SeqIO.parse(str(path), "abi"), None)
    if sr is None:
        raise ValueError(f"{path} holds no trace record")
    sequence = str(sr.seq).upper()
    quality = list(sr.letter_annotations.get("phred_quality", []))
    window = mott_trim(quality) if quality else (0, len(sequence))

    annotations: Dict[str, object] = {"trim": window, "format": "ab1"}
    raw = sr.annotations.get("abif_raw", {})
    if isinstance(raw, dict):
        for key in ("SMPL1", "RUND1", "MCHN1", "MODL1"):
            if key in raw:
                value = raw[key]
                annotations[key] = (
                    value.decode("latin1", "replace").strip()
                    if isinstance(value, bytes) else value
                )
        annotations["has_traces"] = any(t in raw for t in TRACE_TAGS)

    # Biopython falls back to "<unknown id>" when the file carries no SMPL
    # tag, which these vendor-generated traces often do not. The filename is
    # what the user recognises, so prefer it.
    name = str(sr.id or "")
    if not name or name.startswith("<"):
        name = path.stem
    out = Read(
        name=name,
        sequence=sequence,
        quality=quality or None,
        path=str(path),
        annotations=annotations,
    )
    if trim:
        start, end = window
        out.sequence = sequence[start:end]
        out.quality = quality[start:end] if quality else None
    return out


def traces(path: str | Path) -> Optional[Dict[str, List[int]]]:
    """Raw chromatogram channels, keyed by base, for drawing.

    Returns ``None`` when the file carries no trace data.
    """
    sr = next(SeqIO.parse(str(Path(path)), "abi"), None)
    if sr is None:
        raise ValueError(f"{path} holds no trace record")
    raw = sr.annotations.get("abif_raw", {})
    if not isinstance(raw, dict):
        return None
    # FWO_ gives the dye order, so which DATA channel is which base. Never
    # assume ACGT: instruments differ, and these files say GATC.
    order = raw.get("FWO_1", b"GATC")
    if isinstance(order, str):
        order = order.encode("latin1")
    channels: Dict[str, List[int]] = {}
    for base, tag in zip(order.decode("latin1"), TRACE_TAGS):
        if tag in raw:
            channels[base] = list(raw[tag])
    for tag in PEAK_TAGS:
        if tag in raw:
            channels["_peaks"] = list(raw[tag])
            break
    if "_peaks" not in channels:
        return None
    return channels or None


def read_many(paths) -> List[Read]:
    return [read(p) for p in paths]
