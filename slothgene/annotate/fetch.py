"""Pull public reference sets into the local database.

slothgene does not ship other people's sequence libraries.  It downloads them
on request, the way a package manager fetches dependencies, which keeps the
distribution free of data whose licensing is unclear and lets the user refresh
a set whenever upstream changes.

Currently available:

* **fpbase** -- 992 fluorescent protein sequences from FPbase.  The data is
  published "free of all copyright restrictions ... for both non-commercial
  and commercial use", with attribution requested; each entry keeps its DOI.
  These are *protein* sequences, which is exactly right: they feed the
  six-frame protein tier and so match codon-optimised variants that a
  DNA-only matcher would miss entirely.

Addgene's plasmid-features page used to publish sequences and was the source
behind PlasMapper's feature set.  It no longer does -- the page is now a
prose glossary -- so there is no Addgene fetcher here.
"""

from __future__ import annotations

import json
import urllib.request
from typing import Callable, Dict, List, Optional

from .db import Entry, FeatureDB

FPBASE_URL = "https://www.fpbase.org/api/proteins/?format=json"
USER_AGENT = "slothgene/0.1 (+https://github.com/onebeingmay/slothgene)"
TIMEOUT = 90

#: FPbase entries shorter than this are fragments rather than usable proteins.
MIN_FP_LENGTH = 180


def _get_json(url: str) -> object:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=TIMEOUT) as response:
        return json.loads(response.read().decode("utf-8"))


def fpbase_entries(payload: Optional[object] = None) -> List[Entry]:
    """Convert the FPbase protein list into database entries."""
    if payload is None:
        payload = _get_json(FPBASE_URL)
    rows = payload if isinstance(payload, list) else payload.get("results", [])
    out: List[Entry] = []
    for row in rows:
        protein = (row.get("seq") or "").strip().upper()
        name = (row.get("name") or "").strip()
        if not protein or not name or len(protein) < MIN_FP_LENGTH:
            continue
        reference = row.get("doi") or row.get("genbank") or row.get("uniprot") or ""
        out.append(
            Entry(
                name=name,
                ftype="CDS",
                dna=None,
                protein=protein,
                color="#38b449",
                pack="fpbase",
                accession=str(reference),
                note="fluorescent protein (FPbase)",
            )
        )
    return out


SOURCES: Dict[str, Callable[[], List[Entry]]] = {
    "fpbase": fpbase_entries,
}


def fetch(db: FeatureDB, source: str) -> int:
    """Download a reference set and merge it into the database."""
    if source not in SOURCES:
        raise KeyError(f"unknown source {source!r}; have {sorted(SOURCES)}")
    entries = SOURCES[source]()
    return db.add_many(entries, source=f"fetch:{source}")
