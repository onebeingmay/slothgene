"""The local web application.

Design notes that matter:

* **Workspace, not upload silo.** The user's own ``.dna``/``.gb``/``.fa`` files
  stay where they are and remain the source of truth.  slothgene invents no
  proprietary container.
* **Documents are cached, not re-parsed.** Re-reading and re-annotating a
  plasmid on every map redraw would make the UI feel broken, so parsed records
  are held in a small LRU keyed by ``(path, mtime)``.
* **Local means local.** The server binds to the loopback interface, checks the
  ``Host`` header to defeat DNS rebinding, and refuses any path that resolves
  outside the workspace.  A tool that serves files from disk gets this right or
  it is a liability.
"""

from __future__ import annotations

import os
import re
from collections import OrderedDict
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from urllib.parse import quote, unquote
from typing import Dict, List, Optional, Sequence

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

from ..io import registry
from ..seq.record import Record

STATIC = Path(__file__).parent / "static"

#: Files that describe a construct, as opposed to sequencing output.
DESIGN_SUFFIXES = registry.SNAPGENE_SUFFIXES | registry.GENBANK_SUFFIXES
#: Files that open as a document.  A FASTA is usually a sequencing result, so
#: it is not listed as a design, but it may still be the plasmid itself.
OPENABLE_SUFFIXES = DESIGN_SUFFIXES | {".fa", ".fasta", ".fna", ".seq"}
ALLOWED_HOSTS = {"127.0.0.1", "localhost", "[::1]", "::1"}


#: Marks a comment line that is one of our own history entries.
HISTORY_TAG = "slothgene:"
#: Separates an entry's text from where on the molecule it acted.
MARKS_TAG = " @@ "
#: And from the oligos it used.  An operation you cannot order the primers
#: for again is half a record.
OLIGO_TAG = " ## "
#: Our notes sit between these markers.  GenBank wraps long comment lines, so
#: a re-save that removed only the lines it recognised would leave every
#: wrapped tail behind as a permanent comment, growing with each save.
NOTES_BEGIN = "slothgene-notes-begin"
NOTES_END = "slothgene-notes-end"
#: An oligo that anneals nowhere has no `primer_bind` feature to live in, so
#: it is kept here instead of being dropped on save.
PRIMER_TAG = "slothgene-primer:"
#: A file this construct was assembled from, as a path under the workspace.
#: Percent-encoded: a path may hold spaces, and GenBank may wrap it anywhere.
PARENT_TAG = "slothgene-parent:"


def parent_line(relative: str) -> str:
    return f"{PARENT_TAG} {quote(relative)}"


def _mark_text(mark: dict) -> str:
    """``start[-end][:label]``, space-free so GenBank can wrap between marks."""
    text = str(mark["start"])
    if mark.get("end", mark["start"]) != mark["start"]:
        text += f"-{mark['end']}"
    label = re.sub(r"[\s:]+", "_", str(mark.get("label") or ""))
    return f"{text}:{label}" if label else text


def _oligo_text(oligo: dict) -> str:
    """``name:SEQUENCE``, space-free so GenBank can wrap between oligos."""
    name = re.sub(r"[\s:]+", "_", str(oligo.get("name") or "oligo"))
    return f"{name}:{oligo.get('sequence', '')}"


def _parse_oligos(text: str) -> List[dict]:
    out = []
    for token in text.split():
        name, _, sequence = token.partition(":")
        sequence = sequence.upper()
        if name and sequence and not set(sequence) - set("ACGTRYSWKMBDHVN"):
            out.append({"name": name, "sequence": sequence})
    return out


def _parse_marks(text: str) -> List[dict]:
    marks = []
    for token in text.split():
        span, _, label = token.partition(":")
        start, _, end = span.partition("-")
        if start.isdigit() and (not end or end.isdigit()):
            marks.append({"start": int(start), "end": int(end or start),
                          "label": label})
    return marks


@dataclass
class Document:
    """A parsed file held in memory for the browser to work against."""

    doc_id: str
    path: Path
    record: Record
    mtime: float
    #: What has been done to this construct, oldest first.
    history: List[dict] = field(default_factory=list)
    #: Products of the last assembly planned here, so one can be saved.
    planned: list = field(default_factory=list)
    planned_how: str = ""
    #: The files that plan drew on, which become the product's parents.
    planned_sources: List[str] = field(default_factory=list)
    #: The files this construct was itself assembled from.
    parents: List[str] = field(default_factory=list)

    def note(self, action: str, detail: str = "",
             marks: Optional[List[dict]] = None,
             oligos: Optional[Sequence[dict]] = None) -> None:
        """Record a step in the cloning history.

        A plan is only half the story; six months later the question is what
        was actually done, in what order, to the thing in your freezer.
        """
        entry = {
            "at": datetime.now().isoformat(timespec="seconds"),
            "action": action,
            "detail": detail,
            # 1-based inclusive spans (a cut is start == end), capped so one
            # frequent cutter cannot bloat the file's comment.
            "marks": list(marks or [])[:40],
            # The oligos the step used, so the pair can be ordered again --
            # or put straight back into the PCR panel -- from the record.
            "oligos": [
                {"name": o.get("name") or "oligo", "sequence": o["sequence"]}
                for o in (oligos or []) if o.get("sequence")
            ][:8],
        }
        self.history.append(entry)
        del self.history[:-200]

    def note_lines(self, primers: Sequence = ()) -> List[str]:
        """The block written into a saved file's comment."""
        lines = [NOTES_BEGIN]
        lines += [
            f"{HISTORY_TAG} {e['at']} {e['action']}"
            # Marks ride at the end of the detail, so an entry that has them
            # always gets the separator, detail or not.
            + (f" -- {e['detail']}"
               if e["detail"] or e.get("marks") or e.get("oligos") else "")
            + (MARKS_TAG + " ".join(_mark_text(m) for m in e["marks"])
               if e.get("marks") else "")
            + (OLIGO_TAG + " ".join(_oligo_text(o) for o in e["oligos"])
               if e.get("oligos") else "")
            for e in self.history
        ]
        # Name and sequence are split on "=", not on whitespace: GenBank wraps
        # a long oligo across lines, and a name may hold spaces.
        lines += [f"{PRIMER_TAG} {p.name} = {p.sequence}" for p in primers]
        lines += [parent_line(parent) for parent in self.parents]
        lines.append(NOTES_END)
        return lines

    def strip_notes(self, comment: str) -> str:
        """The user's own comment, with our whole block taken out."""
        kept, inside = [], False
        for line in comment.splitlines():
            text = line.strip()
            if text == NOTES_BEGIN:
                inside = True
            elif text == NOTES_END:
                inside = False
            elif not inside and text:
                kept.append(text)
        return "\n".join(kept)

    def load_history(self) -> None:
        """Read our own block back: what was done, and any homeless oligos."""
        from ..seq.record import Primer

        comment = str(self.record.annotations.get("comment", ""))
        inside = False
        records: List[str] = []
        for line in comment.splitlines():
            line = line.strip()
            if line == NOTES_BEGIN:
                inside = True
                continue
            if line == NOTES_END:
                inside = False
                continue
            if not inside or not line:
                continue
            # GenBank wraps a comment at ~67 columns, so a record arrives in
            # pieces.  Put it back together before reading any field out of
            # it: the wrap lands anywhere, including mid-sequence.
            if line.startswith((HISTORY_TAG, PRIMER_TAG, PARENT_TAG)):
                records.append(line)
            elif records:
                records[-1] += " " + line

        primers: List[Primer] = []
        for line in records:
            if line.startswith(PARENT_TAG):
                parent = unquote("".join(line[len(PARENT_TAG):].split()))
                if parent and parent not in self.parents:
                    self.parents.append(parent)
                continue
            if line.startswith(PRIMER_TAG):
                body = line[len(PRIMER_TAG):]
                name, sep, seq = body.rpartition("=")
                if not sep:                 # files written before the "=" form
                    parts = body.split()
                    name, seq = parts[0], "".join(parts[1:]) if parts else ""
                name, seq = name.strip(), "".join(seq.split())
                if name and seq:
                    primers.append(Primer(name=name, sequence=seq))
                continue
            rest = line[len(HISTORY_TAG):].strip()
            at, _, text = rest.partition(" ")
            action, _, detail = text.partition(" -- ")
            self.history.append(
                {"at": at, "action": action.strip(), "detail": detail.strip()})
        for entry in self.history:
            # Oligos first: they sit after the marks, which sit after the
            # detail, so each is split off from the end inwards.
            text, _, oligos = entry["detail"].partition(OLIGO_TAG.strip())
            entry["oligos"] = _parse_oligos(oligos)
            text, _, marks = text.partition(MARKS_TAG.strip())
            entry["detail"] = text.strip()
            entry["marks"] = _parse_marks(marks)
        held = {p.name for p in self.record.primers}
        self.record.primers.extend(p for p in primers if p.name not in held)


class Workspace:
    """The folder of designs the app is pointed at."""

    def __init__(self, root: Path, cache_size: int = 24) -> None:
        self.root = Path(root).expanduser().resolve()
        if not self.root.is_dir():
            raise ValueError(f"workspace {self.root} is not a directory")
        self._cache: "OrderedDict[str, Document]" = OrderedDict()
        self._cache_size = cache_size

    # -- safety ----------------------------------------------------------

    def resolve(self, relative: str) -> Path:
        """Resolve a client-supplied path, refusing anything outside the root."""
        candidate = (self.root / relative).resolve()
        try:
            candidate.relative_to(self.root)
        except ValueError:
            raise HTTPException(403, f"path escapes the workspace: {relative}")
        if not candidate.exists():
            raise HTTPException(404, f"no such file: {relative}")
        return candidate

    # -- listing ---------------------------------------------------------

    def tree(self) -> List[dict]:
        """Every readable design file under the workspace, newest first."""
        out = []
        for path in sorted(self.root.rglob("*")):
            if not path.is_file() or path.suffix.lower() not in registry.READABLE:
                continue
            if any(part.startswith(".") for part in path.parts):
                continue
            stat = path.stat()
            relative = path.relative_to(self.root)
            out.append({
                "path": relative.as_posix(),
                "name": path.name,
                "stem": path.stem,
                "folder": (relative.parent.as_posix()
                           if relative.parent != Path(".") else ""),
                "format": path.suffix.lower().lstrip("."),
                "kind": ("design" if path.suffix.lower() in DESIGN_SUFFIXES
                         else "reads"),
                "openable": path.suffix.lower() in OPENABLE_SUFFIXES,
                "size": stat.st_size,
                "modified": stat.st_mtime,
            })
        # Designs first: a workspace holding a cloning project contains far more
        # sequencing results than plasmids, and the plasmids are what you open.
        out.sort(key=lambda d: (d["kind"] != "design", -d["modified"]))
        return out

    # -- documents -------------------------------------------------------

    def open(self, relative: str, circular: Optional[bool] = None) -> Document:
        path = self.resolve(relative)
        stat = path.stat()
        mtime = stat.st_mtime
        # Nanoseconds and size, not whole seconds: saving a design and
        # reopening it takes well under a second, and at that resolution the
        # new file reads as the one already in the cache.
        #
        # Topology is part of the identity too: the same FASTA opened as a
        # plasmid and as a linear fragment are two different documents, and
        # the flag has to survive eviction or the plasmid reopens linear.
        doc_id = (f"{relative}@{stat.st_mtime_ns}:{stat.st_size}"
                  + ("#circular" if circular else ""))
        cached = self._cache.get(doc_id)
        if cached is not None:
            self._cache.move_to_end(doc_id)
            return cached
        try:
            record = registry.read(path, circular=circular)
        except Exception as exc:
            raise HTTPException(422, f"cannot read {relative}: {exc}")
        doc = Document(doc_id=doc_id, path=path, record=record, mtime=mtime)
        doc.load_history()
        doc.note("opened", f"{path.name} ({len(record):,} bp "
                           f"{'circular' if record.circular else 'linear'}, "
                           f"{len(record.features)} features)")
        self._cache[doc_id] = doc
        self._cache.move_to_end(doc_id)
        while len(self._cache) > self._cache_size:
            self._cache.popitem(last=False)
        return doc

    def get(self, doc_id: str) -> Document:
        doc = self._cache.get(doc_id)
        if doc is None:
            # Split the path off from the right: the "@" is ours, but a "#"
            # may well be the user's, in the middle of a file name.
            rel, _, meta = doc_id.rpartition("@")
            _, _, flag = meta.partition("#")
            return self.open(rel, circular=(flag == "circular") or None)
        self._cache.move_to_end(doc_id)
        return doc


class _FreshStatic(StaticFiles):
    """Serve what is on disk now, not what the tab loaded an hour ago.

    With no cache header a browser is free to decide for itself how long a
    script stays fresh, and a page left open keeps running the copy it first
    fetched.  For a tool whose own files change while you use it that means
    testing yesterday's code and believing it is today's.  ``no-cache`` still
    allows a revalidation, which is a 304 over loopback.
    """

    def file_response(self, *args, **kwargs):
        response = super().file_response(*args, **kwargs)
        response.headers["cache-control"] = "no-cache"
        return response


def _host_only(value: str) -> str:
    """The host part of a Host header, bracketed IPv6 included."""
    value = value.strip()
    if value.startswith("["):
        return value.partition("]")[0] + "]"
    return value.rsplit(":", 1)[0] if value.count(":") == 1 else value


def create_app(workspace_root: Path, bind: Optional[str] = None) -> FastAPI:
    workspace = Workspace(workspace_root)
    app = FastAPI(title="slothgene", docs_url="/api/docs", redoc_url=None)
    app.state.workspace = workspace

    # Loopback plus whatever the user explicitly bound to: refusing the
    # address they asked for would just look broken.
    allowed = set(ALLOWED_HOSTS) | ({bind} if bind else set())

    @app.middleware("http")
    async def guard_host(request: Request, call_next):
        host = _host_only(request.headers.get("host") or "")
        if host and host not in allowed:
            return JSONResponse(
                {"detail": "slothgene only serves the local machine"}, status_code=421
            )
        return await call_next(request)

    from .api import router
    app.include_router(router, prefix="/api")

    if STATIC.is_dir():
        app.mount("/static", _FreshStatic(directory=STATIC), name="static")

        @app.get("/")
        def index():
            # Same reason as _FreshStatic: a cached page against fresh
            # scripts is worse than either, because the two disagree.
            return FileResponse(STATIC / "index.html",
                                headers={"cache-control": "no-cache"})

    return app


def serve(workspace: str | Path, host: str = "127.0.0.1", port: int = 8737) -> None:
    import uvicorn

    app = create_app(Path(workspace), bind=host)
    uvicorn.run(app, host=host, port=port, log_level="warning")
