"""Reader (and minimal writer) for SnapGene ``.dna`` files.

The format is an undocumented but regular stream of length-prefixed blocks::

    [1-byte type][4-byte big-endian length][payload]

Only a handful of blocks carry information we need:

===== =========================================================
type  contents
===== =========================================================
0     sequence; first payload byte is flags, **bit 0 = circular**
5     primers, XML
6     notes, XML
9     file descriptor (magic ``SnapGene``)
10    features, XML
11    edit history -- large, and safely discarded
===== =========================================================

Features are 1-based inclusive and may cross the origin (``range="10593-284"``
on a 10,623 bp plasmid is a real example).  Qualifier text is frequently
wrapped in escaped HTML, which is unwrapped here so callers see plain text.
"""

from __future__ import annotations

import html
import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from ..seq.dseq import Dseq
from ..seq.feature import Feature, Segment
from ..seq.record import Primer, Record

MAGIC = b"SnapGene"

BLOCK_SEQUENCE = 0
BLOCK_PRIMERS = 5
BLOCK_NOTES = 6
BLOCK_DESCRIPTOR = 9
BLOCK_FEATURES = 10
BLOCK_HISTORY = 11

_TAG_RE = re.compile(r"<[^>]+>")


def _strip_html(text: str) -> str:
    """SnapGene stores rich text as escaped HTML; return readable plain text."""
    if not text:
        return ""
    unescaped = html.unescape(text)
    if "<" in unescaped:
        unescaped = _TAG_RE.sub("", unescaped)
    return html.unescape(unescaped).strip()


def iter_blocks(data: bytes):
    """Yield ``(type, payload)`` for each block in a ``.dna`` byte stream."""
    offset = 0
    n = len(data)
    while offset + 5 <= n:
        btype = data[offset]
        (length,) = struct.unpack(">I", data[offset + 1 : offset + 5])
        payload = data[offset + 5 : offset + 5 + length]
        if len(payload) != length:
            break       # truncated file; return what parsed cleanly
        yield btype, payload
        offset += 5 + length


def _qualifier_value(q: ET.Element) -> Any:
    """Decode a ``<Q><V .../></Q>`` qualifier into a Python value."""
    values: List[Any] = []
    for v in q.findall("V"):
        if v.get("text") is not None:
            values.append(_strip_html(v.get("text", "")))
        elif v.get("int") is not None:
            try:
                values.append(int(v.get("int", "0")))
            except ValueError:
                values.append(v.get("int"))
        elif v.get("predef") is not None:
            values.append(v.get("predef"))
        else:
            values.append("".join(v.itertext()).strip())
    if not values:
        return ""
    return values[0] if len(values) == 1 else values


def _parse_range(text: str) -> Tuple[int, int]:
    """``"316-1266"`` (1-based inclusive) -> ``(315, 1266)`` (0-based half-open)."""
    a, _, b = text.partition("-")
    return int(a) - 1, int(b)


def parse_features(xml_bytes: bytes, length: int) -> List[Feature]:
    """Parse the features XML block into :class:`Feature` objects."""
    root = ET.fromstring(xml_bytes.decode("utf-8", "replace"))
    features: List[Feature] = []
    for node in root.findall("Feature"):
        segments: List[Segment] = []
        wraps = False
        for seg in node.findall("Segment"):
            rng = seg.get("range")
            if not rng:
                continue
            start, end = _parse_range(rng)
            color = seg.get("color")
            translated = seg.get("translated") == "1"
            name = seg.get("name")
            if start >= end:
                # Crosses the origin: store as two non-wrapping pieces.
                wraps = True
                segments.append(Segment(start, length, color, translated, name))
                segments.append(Segment(0, end, color, translated, name))
            else:
                segments.append(Segment(start, end, color, translated, name))
        if not segments:
            continue
        qualifiers: Dict[str, Any] = {}
        for q in node.findall("Q"):
            qname = q.get("name")
            if qname:
                qualifiers[qname] = _qualifier_value(q)
        strand = -1 if node.get("directionality") == "2" else 1
        features.append(
            Feature(
                name=_strip_html(node.get("name") or "feature"),
                type=node.get("type") or "misc_feature",
                segments=segments,
                strand=strand,
                qualifiers=qualifiers,
                wraps=wraps,
                # SnapGene writes a wrapping span as one <Segment>, so more
                # than one is always a feature drawn in pieces.
                joined=len(node.findall("Segment")) > 1,
                detection=node.get("detectionMode"),
            )
        )
    return features


def parse_primers(xml_bytes: bytes) -> List[Primer]:
    root = ET.fromstring(xml_bytes.decode("utf-8", "replace"))
    out: List[Primer] = []
    for node in root.findall("Primer"):
        seq = node.get("sequence") or ""
        if not seq:
            continue
        out.append(
            Primer(
                name=_strip_html(node.get("name") or "primer"),
                sequence=seq.upper(),
                description=_strip_html(node.get("description") or ""),
            )
        )
    return out


def parse_notes(xml_bytes: bytes) -> Dict[str, Any]:
    root = ET.fromstring(xml_bytes.decode("utf-8", "replace"))
    notes: Dict[str, Any] = {}
    for child in root:
        text = "".join(child.itertext()).strip()
        if text:
            notes[child.tag] = _strip_html(text)
    return notes


def read(path: str | Path) -> Record:
    """Read a ``.dna`` file into a :class:`Record`."""
    path = Path(path)
    data = path.read_bytes()
    blocks: Dict[int, List[bytes]] = {}
    for btype, payload in iter_blocks(data):
        blocks.setdefault(btype, []).append(payload)

    if BLOCK_DESCRIPTOR in blocks and not blocks[BLOCK_DESCRIPTOR][0].startswith(MAGIC):
        raise ValueError(f"{path} is not a SnapGene file")
    if BLOCK_SEQUENCE not in blocks:
        raise ValueError(f"{path} contains no sequence block")

    raw = blocks[BLOCK_SEQUENCE][0]
    flags = raw[0]
    circular = bool(flags & 0b00001)
    sequence = raw[1:].decode("ascii", "replace").upper()

    features: List[Feature] = []
    if BLOCK_FEATURES in blocks:
        features = parse_features(blocks[BLOCK_FEATURES][0], len(sequence))

    primers: List[Primer] = []
    if BLOCK_PRIMERS in blocks:
        try:
            primers = parse_primers(blocks[BLOCK_PRIMERS][0])
        except ET.ParseError:
            primers = []

    annotations: Dict[str, Any] = {
        "topology": "circular" if circular else "linear",
        "double_stranded": bool(flags & 0b00010),
        # SnapGene records which methylases the plasmid was exposed to.  This is
        # exactly what decides whether a dam/dcm-blocked enzyme will actually
        # cut, so the digest engine reads it rather than asking the user.
        "dam": bool(flags & 0b00100),
        "dcm": bool(flags & 0b01000),
        "ecoki": bool(flags & 0b10000),
        "snapgene_flags": flags,
    }
    if BLOCK_NOTES in blocks:
        try:
            annotations.update(parse_notes(blocks[BLOCK_NOTES][0]))
        except ET.ParseError:
            pass

    return Record(
        seq=Dseq.from_string(sequence, circular=circular),
        name=path.stem,
        description=annotations.get("Description", ""),
        features=features,
        primers=primers,
        annotations=annotations,
        path=str(path),
    )


# -- writing ---------------------------------------------------------------

def _block(btype: int, payload: bytes) -> bytes:
    return bytes([btype]) + struct.pack(">I", len(payload)) + payload


def _features_xml(record: Record) -> bytes:
    root = ET.Element("Features", {"nextValidID": str(len(record.features))})
    for i, f in enumerate(record.features):
        attrs = {"recentID": str(i), "name": f.name, "type": f.type}
        if f.strand == -1:
            attrs["directionality"] = "2"
        elif f.strand == 1:
            attrs["directionality"] = "1"
        if f.detection:
            attrs["detectionMode"] = f.detection
        node = ET.SubElement(root, "Feature", attrs)
        a, b = (f.segments + [None, None])[:2]
        rejoin = (
            record.circular and len(f.segments) == 2 and b is not None
            and a.end == len(record) and b.start == 0
            and (a.color, a.translated, a.name) == (b.color, b.translated, b.name)
        )
        if rejoin:
            # One span cut by the origin goes back together as SnapGene's
            # wrapping range.  Two exons that merely sit at either end do
            # not, or the intron between them disappears.
            seg_attrs = {"range": f"{a.start + 1}-{b.end}", "type": "standard"}
            if a.color:
                seg_attrs["color"] = a.color
            if a.translated:
                seg_attrs["translated"] = "1"
            ET.SubElement(node, "Segment", seg_attrs)
        else:
            for s in f.segments:
                seg_attrs = {"range": f"{s.start + 1}-{s.end}", "type": "standard"}
                if s.color:
                    seg_attrs["color"] = s.color
                if s.translated:
                    seg_attrs["translated"] = "1"
                ET.SubElement(node, "Segment", seg_attrs)
        for key, value in f.qualifiers.items():
            q = ET.SubElement(node, "Q", {"name": str(key)})
            if isinstance(value, int) and not isinstance(value, bool):
                ET.SubElement(q, "V", {"int": str(value)})
            else:
                ET.SubElement(q, "V", {"text": html.escape(str(value))})
    return b'<?xml version="1.0"?>' + ET.tostring(root, encoding="utf-8")


def _primers_xml(record: Record) -> bytes:
    root = ET.Element("Primers", {"nextValidID": str(len(record.primers))})
    for i, p in enumerate(record.primers):
        ET.SubElement(
            root, "Primer",
            {"recentID": str(i), "name": p.name, "sequence": p.sequence,
             "description": html.escape(p.description or "")},
        )
    return b'<?xml version="1.0"?>' + ET.tostring(root, encoding="utf-8")


def write(record: Record, path: str | Path) -> Path:
    """Write a minimal but valid ``.dna`` file.

    Only the blocks that carry meaning are emitted.  The edit-history block is
    79% of a typical SnapGene file and is deliberately dropped.
    """
    path = Path(path)
    flags = 1 if record.circular else 0
    # Bit 1 marks the sequence as double-stranded, which SnapGene expects.
    flags |= 0b10
    # The methylation bits decide whether a dam/dcm-blocked enzyme cuts, so
    # dropping them on write silently changes the next digest's answer.
    for bit, key in ((0b00100, "dam"), (0b01000, "dcm"), (0b10000, "ecoki")):
        if record.annotations.get(key):
            flags |= bit
    chunks = [
        _block(BLOCK_DESCRIPTOR, MAGIC + bytes([0, 1, 0, 0x0F, 0, 0x14])),
        _block(BLOCK_SEQUENCE, bytes([flags]) + record.sequence.lower().encode("ascii")),
        _block(BLOCK_FEATURES, _features_xml(record)),
        _block(BLOCK_PRIMERS, _primers_xml(record)),
        _block(BLOCK_NOTES, b"<Notes><Type>Synthetic</Type></Notes>"),
    ]
    path.write_bytes(b"".join(chunks))
    return path
