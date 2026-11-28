"""The feature database.

SnapGene's real moat is not its algorithms, it is a large curated library of
annotated elements.  That library is proprietary, and the copies floating
around open repositories carry no licence grant, so slothgene does not vendor
one.  Instead the database is **assembled on the user's machine** from three
sources, none of which requires redistributing anyone else's data:

1. **Harvest** -- features extracted from the user's own ``.dna``/``.gb`` files.
   Legally unimpeachable, immediately relevant, and it grows every time a file
   is opened.
2. **Fetch** -- public reference sets pulled at run time (Addgene's plasmid
   features table, FPbase's protein API), the way a package manager downloads
   dependencies rather than bundling them.
3. **Seed** -- a small hand-curated set shipped with the project, each entry
   carrying the GenBank accession it came from.

Storage is SQLite: stdlib, atomic, indexable, and safe for the web process to
read while the CLI writes.
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
import threading
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

from ..seq.coords import reverse_complement

DEFAULT_PATH = Path.home() / ".slothgene" / "features.sqlite"

SCHEMA = """
CREATE TABLE IF NOT EXISTS feature (
    id          INTEGER PRIMARY KEY,
    pack        TEXT NOT NULL,          -- seed | harvest | addgene | fpbase
    name        TEXT NOT NULL,
    ftype       TEXT NOT NULL,          -- GenBank key
    dna         TEXT,                   -- forward orientation, uppercase
    protein     TEXT,                   -- for CDS-like entries
    length      INTEGER NOT NULL,
    color       TEXT,
    strand      INTEGER DEFAULT 1,
    note        TEXT,
    accession   TEXT,                   -- provenance, where known
    checksum    TEXT NOT NULL,          -- orientation-independent sequence hash
    enabled     INTEGER DEFAULT 1,
    UNIQUE(pack, name, checksum)
);
CREATE INDEX IF NOT EXISTS ix_feature_checksum ON feature(checksum);
CREATE INDEX IF NOT EXISTS ix_feature_length   ON feature(length);
CREATE INDEX IF NOT EXISTS ix_feature_pack     ON feature(pack);

CREATE TABLE IF NOT EXISTS observation (
    id          INTEGER PRIMARY KEY,
    feature_id  INTEGER NOT NULL REFERENCES feature(id) ON DELETE CASCADE,
    source      TEXT NOT NULL,          -- file path or URL
    source_hash TEXT,                   -- makes re-importing a file idempotent
    observed    TEXT,                   -- the name used in that source
    seen_at     TEXT DEFAULT CURRENT_TIMESTAMP
);
CREATE INDEX IF NOT EXISTS ix_obs_feature ON observation(feature_id);
CREATE INDEX IF NOT EXISTS ix_obs_source  ON observation(source);

CREATE TABLE IF NOT EXISTS alias (
    id          INTEGER PRIMARY KEY,
    feature_id  INTEGER NOT NULL REFERENCES feature(id) ON DELETE CASCADE,
    name        TEXT NOT NULL,
    votes       INTEGER DEFAULT 1,
    UNIQUE(feature_id, name)
);
CREATE INDEX IF NOT EXISTS ix_alias_feature ON alias(feature_id);

CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""

#: Names that carry no meaning outside the file they came from.
JUNK_NAMES = {
    "feature", "insert", "fragment", "region", "misc_feature", "unnamed",
    "gene_block_ordered", "pcr product", "backbone", "vector", "sequence",
}

#: Below this a match is noise: a 6 bp Kozak occurs by chance every ~4 kb.
MIN_HARVEST_LENGTH = 15


def checksum(dna: str) -> str:
    """Orientation-independent hash, so a feature and its reverse complement
    are recognised as the same entry."""
    seq = dna.upper()
    canonical = min(seq, reverse_complement(seq))
    return hashlib.sha256(canonical.encode()).hexdigest()[:32]


@dataclass
class Entry:
    """One database record."""

    name: str
    ftype: str
    dna: Optional[str] = None
    protein: Optional[str] = None
    color: Optional[str] = None
    strand: int = 1
    note: str = ""
    accession: str = ""
    pack: str = "harvest"
    id: Optional[int] = None

    @property
    def length(self) -> int:
        if self.dna:
            return len(self.dna)
        return len(self.protein or "") * 3

    @property
    def checksum(self) -> str:
        if self.dna:
            return checksum(self.dna)
        if not self.protein:
            return checksum("")
        # Reverse-complementing amino acids is meaningless, and hashing them
        # in the same namespace as DNA lets a short peptide of A/C/G/T letters
        # collide with a real oligo.
        return hashlib.sha256(
            f"aa:{self.protein.upper()}".encode()).hexdigest()[:32]


class FeatureDB:
    """A SQLite-backed library of annotatable elements."""

    def __init__(self, path: str | Path = DEFAULT_PATH) -> None:
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        # The web process serves synchronous handlers from a thread pool, so a
        # connection opened on one request is used from another thread on the
        # next. SQLite refuses that by default; allowing it is safe here
        # because every statement goes through `self._lock`.
        self.conn = sqlite3.connect(str(self.path), check_same_thread=False)
        self.conn.row_factory = sqlite3.Row
        # SQLite ignores ON DELETE CASCADE unless this is set per connection,
        # and the schema leans on it to clean up aliases and sightings.
        self.conn.execute("PRAGMA foreign_keys = ON")
        self._lock = threading.RLock()
        with self._lock:
            self.conn.executescript(SCHEMA)
            self.conn.commit()

    def close(self) -> None:
        with self._lock:
            self.conn.close()

    def _execute(self, sql: str, args: Sequence = ()):
        with self._lock:
            return self.conn.execute(sql, args)

    def __enter__(self) -> "FeatureDB":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    # -- writing ---------------------------------------------------------

    def add(
        self, entry: Entry, *, source: str = "", source_hash: str = "",
        observed: str = "", commit: bool = True,
    ) -> int:
        """Insert an entry, or record another sighting of one already held."""
        cur = self._execute(
            "SELECT id FROM feature WHERE pack=? AND name=? AND checksum=?",
            (entry.pack, entry.name, entry.checksum),
        )
        row = cur.fetchone()
        if row:
            feature_id = row["id"]
        else:
            cur = self._execute(
                """INSERT INTO feature
                   (pack,name,ftype,dna,protein,length,color,strand,note,
                    accession,checksum)
                   VALUES (?,?,?,?,?,?,?,?,?,?,?)""",
                (entry.pack, entry.name, entry.ftype, entry.dna, entry.protein,
                 entry.length, entry.color, entry.strand, entry.note,
                 entry.accession, entry.checksum),
            )
            feature_id = int(cur.lastrowid)
        if source:
            self._execute(
                """INSERT INTO observation
                   (feature_id,source,source_hash,observed) VALUES (?,?,?,?)""",
                (feature_id, source, source_hash, observed or entry.name),
            )
        if commit:
            with self._lock:
                self.conn.commit()
        return feature_id

    def add_many(self, entries: Iterable[Entry], **kw) -> int:
        count = 0
        for entry in entries:
            self.add(entry, commit=False, **kw)
            count += 1
        with self._lock:
            self.conn.commit()
        return count

    def forget_source(self, source: str) -> int:
        """Undo a harvest: drop its sightings and any entry left unreferenced."""
        self._execute("DELETE FROM observation WHERE source=?", (source,))
        cur = self._execute(
            """DELETE FROM feature WHERE pack='harvest' AND id NOT IN
               (SELECT feature_id FROM observation)"""
        )
        with self._lock:
            self.conn.commit()
        return cur.rowcount

    def already_imported(self, source_hash: str) -> bool:
        cur = self._execute(
            "SELECT 1 FROM observation WHERE source_hash=? LIMIT 1", (source_hash,)
        )
        return cur.fetchone() is not None

    # -- reading ---------------------------------------------------------

    def entries(
        self, packs: Optional[Sequence[str]] = None, *, with_dna: bool = True
    ) -> List[Entry]:
        sql = "SELECT * FROM feature WHERE enabled=1"
        args: list = []
        if packs:
            sql += f" AND pack IN ({','.join('?' * len(packs))})"
            args += list(packs)
        if with_dna:
            sql += " AND dna IS NOT NULL AND length(dna) > 0"
        sql += " ORDER BY length DESC"
        return [self._row_to_entry(r) for r in self._execute(sql, args)]

    def proteins(self, packs: Optional[Sequence[str]] = None) -> List[Entry]:
        sql = "SELECT * FROM feature WHERE enabled=1 AND protein IS NOT NULL"
        args: list = []
        if packs:
            sql += f" AND pack IN ({','.join('?' * len(packs))})"
            args += list(packs)
        sql += " ORDER BY length(protein) DESC"
        return [self._row_to_entry(r) for r in self._execute(sql, args)]

    @staticmethod
    def _row_to_entry(row: sqlite3.Row) -> Entry:
        return Entry(
            id=row["id"], pack=row["pack"], name=row["name"], ftype=row["ftype"],
            dna=row["dna"], protein=row["protein"], color=row["color"],
            strand=row["strand"], note=row["note"] or "",
            accession=row["accession"] or "",
        )

    def stats(self) -> Dict[str, object]:
        packs = {
            r["pack"]: r["n"] for r in self._execute(
                "SELECT pack, COUNT(*) n FROM feature WHERE enabled=1 GROUP BY pack")
        }
        total = sum(packs.values())
        sources = self._execute(
            "SELECT COUNT(DISTINCT source) n FROM observation").fetchone()["n"]
        return {"path": str(self.path), "total": total, "packs": packs,
                "sources": sources}

    def consolidate(self) -> List[tuple]:
        """Merge entries whose sequences are identical but whose names differ.

        Different labs label the same element differently -- ``HIV-1 Psi`` and
        ``HIV-1 \u03a8``, ``BleoR`` and ``BleomycinR``, ``cPPT/CTS`` and
        ``CPPT``.  Left alone, the matcher reports whichever spelling happened
        to be harvested, which looks like a miss.

        The canonical name is chosen by label-count consensus, but votes alone
        are not enough: a generic auto-annotation appears in more files than a
        depositor's precise one.  In the reference data, Addgene 188777
        annotates the same 4,104 bp twice -- as ``dCas9`` and as ``Cas9`` --
        and picking the popular name would quietly relabel a catalytically
        dead enzyme as an active nuclease.  So where one name contains
        another, the **more specific** name wins.

        Losing spellings are kept as aliases, never discarded: they are how a
        user may search for the element, and they are reported alongside the
        match so a questionable merge stays visible.

        Returns the merges performed, as ``(kept, [dropped, ...])``.
        """
        merges: List[tuple] = []
        rows = self._execute(
            """SELECT checksum FROM feature WHERE enabled=1
               GROUP BY checksum HAVING COUNT(DISTINCT name) > 1"""
        ).fetchall()
        for row in rows:
            group = self._execute(
                """SELECT f.id, f.name, f.ftype, f.protein, COUNT(o.id) AS votes
                   FROM feature f LEFT JOIN observation o ON o.feature_id = f.id
                   WHERE f.checksum=? AND f.enabled=1
                   GROUP BY f.id""",
                (row["checksum"],),
            ).fetchall()
            if len(group) < 2:
                continue
            names = [r["name"] for r in group]

            def specificity(name: str) -> int:
                """How many sibling names this one strictly contains."""
                bare = name.lower()
                return sum(
                    1 for other in names
                    if other != name and other.lower() in bare
                )

            # The same region is routinely annotated twice, as a `gene` with
            # the short locus name and as a `CDS` carrying the protein.  Losing
            # the CDS would throw away the protein that tier 2 matches on, so
            # it wins however the names compare.
            group = sorted(
                group,
                key=lambda r: (bool(r["protein"]), r["ftype"] == "CDS",
                               specificity(r["name"]), r["votes"], -len(r["name"])),
                reverse=True,
            )
            winner, *losers = group
            for loser in losers:
                self._execute(
                    "INSERT OR IGNORE INTO alias (feature_id,name,votes) VALUES (?,?,?)",
                    (winner["id"], loser["name"], loser["votes"]),
                )
                self._execute(
                    "UPDATE OR IGNORE alias SET feature_id=? WHERE feature_id=?",
                    (winner["id"], loser["id"]),
                )
                self._execute(
                    "UPDATE observation SET feature_id=? WHERE feature_id=?",
                    (winner["id"], loser["id"]),
                )
                self._execute("DELETE FROM feature WHERE id=?", (loser["id"],))
            merges.append((winner["name"], [l["name"] for l in losers]))
        with self._lock:
            self.conn.commit()
        return merges

    def aliases_for(self, feature_id: int) -> List[str]:
        return [
            r["name"] for r in self._execute(
                "SELECT name FROM alias WHERE feature_id=? ORDER BY votes DESC",
                (feature_id,))
        ]

    def search(self, text: str, limit: int = 50) -> List[Entry]:
        rows = self._execute(
            """SELECT DISTINCT f.* FROM feature f
               LEFT JOIN alias a ON a.feature_id = f.id
               WHERE f.enabled=1 AND (f.name LIKE ? OR a.name LIKE ?)
               ORDER BY f.length DESC LIMIT ?""",
            (f"%{text}%", f"%{text}%", limit),
        )
        return [self._row_to_entry(r) for r in rows]
