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
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

from ..io import registry
from ..seq.record import Record

STATIC = Path(__file__).parent / "static"

#: Files that describe a construct, as opposed to sequencing output.
DESIGN_SUFFIXES = registry.SNAPGENE_SUFFIXES | registry.GENBANK_SUFFIXES
ALLOWED_HOSTS = {"127.0.0.1", "localhost", "[::1]", "::1"}


@dataclass
class Document:
    """A parsed file held in memory for the browser to work against."""

    doc_id: str
    path: Path
    record: Record
    mtime: float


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
                "path": str(relative),
                "name": path.name,
                "stem": path.stem,
                "folder": str(relative.parent) if relative.parent != Path(".") else "",
                "format": path.suffix.lower().lstrip("."),
                "kind": ("design" if path.suffix.lower() in DESIGN_SUFFIXES
                         else "reads"),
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
        mtime = path.stat().st_mtime
        doc_id = f"{relative}@{mtime:.0f}"
        cached = self._cache.get(doc_id)
        if cached is not None:
            self._cache.move_to_end(doc_id)
            return cached
        try:
            record = registry.read(path, circular=circular)
        except Exception as exc:
            raise HTTPException(422, f"cannot read {relative}: {exc}")
        doc = Document(doc_id=doc_id, path=path, record=record, mtime=mtime)
        self._cache[doc_id] = doc
        self._cache.move_to_end(doc_id)
        while len(self._cache) > self._cache_size:
            self._cache.popitem(last=False)
        return doc

    def get(self, doc_id: str) -> Document:
        doc = self._cache.get(doc_id)
        if doc is None:
            relative = doc_id.rsplit("@", 1)[0]
            return self.open(relative)
        self._cache.move_to_end(doc_id)
        return doc


def create_app(workspace_root: Path) -> FastAPI:
    workspace = Workspace(workspace_root)
    app = FastAPI(title="slothgene", docs_url="/api/docs", redoc_url=None)
    app.state.workspace = workspace

    @app.middleware("http")
    async def guard_host(request: Request, call_next):
        host = (request.headers.get("host") or "").rsplit(":", 1)[0]
        if host and host not in ALLOWED_HOSTS:
            return JSONResponse(
                {"detail": "slothgene only serves the local machine"}, status_code=421
            )
        return await call_next(request)

    from .api import router
    app.include_router(router, prefix="/api")

    if STATIC.is_dir():
        app.mount("/static", StaticFiles(directory=STATIC), name="static")

        @app.get("/")
        def index():
            return FileResponse(STATIC / "index.html")

    return app


def serve(workspace: str | Path, host: str = "127.0.0.1", port: int = 8737) -> None:
    import uvicorn

    app = create_app(Path(workspace))
    uvicorn.run(app, host=host, port=port, log_level="warning")
