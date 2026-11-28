"""Commercial enzyme names mapped to their REBASE canonical form.

People order and type the catalogue name -- ``BsmBI-v2``, ``BsaI-HFv2``,
``Esp3I`` -- while REBASE knows one prototype.  High-fidelity and versioned
variants have identical recognition and cut geometry, so they resolve to the
same entry.
"""

from __future__ import annotations

import re
from typing import Optional

#: Isoschizomers that share site and cut position but not name.
EXPLICIT = {
    "ESP3I": "BsmBI",
    "BPII": "BbsI",
    "BPIL": "BbsI",
    "PAQCI": "AarI",
    "ECO31I": "BsaI",
    "LGUI": "SapI",
    "BSPQI": "SapI",
    "BSTZ17I": "Bst1107I",
    "DPNII": "MboI",
    "SAU3AI": "MboI",
    "BSHTI": "AgeI",
    "PINAI": "AgeI",
    "BSRGI": "BsrGI",
    "ECORI": "EcoRI",
}

#: Suffixes used for engineered variants that cut identically.
_VARIANT = re.compile(r"-?(HF|HFv2|v2|v3|HF®|®)+$", re.IGNORECASE)


def resolve(name: str) -> Optional[str]:
    """Return the canonical enzyme name, or ``None`` if unrecognised."""
    cleaned = name.strip().replace("®", "")
    base = _VARIANT.sub("", cleaned)
    if EXPLICIT.get(base.upper()):
        return EXPLICIT[base.upper()]
    return base or None
