"""Learn features from files the user already has.

Every annotated plasmid a lab owns is a small, hand-checked feature library.
Harvesting turns that into a database that improves each time a file is
opened, and it is the one source of annotations that needs no permission from
anybody.

Two filters keep the library from silting up:

* **junk names** -- ``misc_feature``, ``insert``, ``gene_block_ordered`` and
  friends mean nothing outside the file they came from;
* **a length floor** -- a 6 bp Kozak occurs by chance every few kilobases, so
  short entries would paint any plasmid with confetti.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

from ..io import registry
from ..seq.record import Record
from .db import JUNK_NAMES, MIN_HARVEST_LENGTH, Entry, FeatureDB

#: Names that are clearly per-project bookkeeping rather than biology.
_JUNK_RE = re.compile(
    r"^(feature|fragment|insert|part|seq|frag|pcr)[\s_-]*\d*$", re.IGNORECASE
)

#: Feature types worth keeping; everything else is usually file-specific.
MEANINGFUL_TYPES = {
    "CDS", "gene", "promoter", "enhancer", "terminator", "rep_origin",
    "protein_bind", "polyA_signal", "LTR", "sig_peptide", "misc_RNA",
    "ncRNA", "regulatory", "mobile_element", "oriT", "RBS", "intron",
    "primer_bind", "misc_feature",
}


def is_junk(name: str, ftype: str) -> bool:
    cleaned = (name or "").strip()
    if not cleaned or len(cleaned) < 3:
        return True
    if cleaned.lower() in JUNK_NAMES:
        return True
    if _JUNK_RE.match(cleaned):
        return True
    # A misc_feature with a bespoke name is nearly always project bookkeeping.
    if ftype == "misc_feature" and "_" in cleaned and cleaned.islower():
        return True
    return False


def file_hash(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:32]


def entries_from(record: Record, *, pack: str = "harvest") -> List[Entry]:
    """Turn a record's annotations into database entries."""
    out: List[Entry] = []
    seen: set = set()
    for f in record.features:
        if is_junk(f.name, f.type) or f.type not in MEANINGFUL_TYPES:
            continue
        dna = record.extract(f)
        if len(dna) < MIN_HARVEST_LENGTH:
            continue
        protein: Optional[str] = None
        if f.type in ("CDS", "gene"):
            stored = f.qualifiers.get("translation")
            if isinstance(stored, str) and len(stored) >= 5:
                protein = stored
        entry = Entry(
            name=f.name, ftype=f.type, dna=dna.upper(), protein=protein,
            color=f.color, strand=1, pack=pack,
            note=str(f.qualifiers.get("note", ""))[:400],
        )
        key = (entry.name, entry.checksum)
        if key in seen:
            continue        # tandem repeats contribute one entry, not seven
        seen.add(key)
        out.append(entry)
    return out


def harvest_file(
    db: FeatureDB, path: str | Path, *, force: bool = False
) -> Tuple[int, str]:
    """Add one file's features to the database.

    Returns ``(entries_added, message)``.  Re-importing an unchanged file is a
    no-op, so this is safe to call on every file open.
    """
    path = Path(path)
    digest = file_hash(path)
    if not force and db.already_imported(digest):
        return 0, f"{path.name}: already harvested"
    try:
        record = registry.read(path)
    except Exception as exc:
        return 0, f"{path.name}: {exc}"
    entries = entries_from(record)
    added = db.add_many(entries, source=str(path), source_hash=digest)
    return added, f"{path.name}: {added} features"


def harvest_paths(
    db: FeatureDB, paths: Iterable[str | Path], *, force: bool = False
) -> List[str]:
    messages = []
    for path in paths:
        _, message = harvest_file(db, path, force=force)
        messages.append(message)
    return messages
