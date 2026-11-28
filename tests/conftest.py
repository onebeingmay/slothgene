"""Shared fixtures.

The project was developed against unpublished constructs and their sequencing,
which are not distributed. Those paths live in ``tests/local_data.py``; when
that file is absent, the tests that reach for them skip and the rest -- the
synthetic unit tests and the two Addgene plasmids in ``examples/`` -- still
run, so a fresh clone gets a real suite rather than a wall of skips.
"""

import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent

#: Public fixtures, committed with the project.
EXAMPLES_DIR = ROOT / "examples"
ADDGENE_83481 = EXAMPLES_DIR / "addgene-83481-pCW-Cas9.dna"
ADDGENE_188777 = EXAMPLES_DIR / "addgene-188777-dCas9-Zim3-BFP.dna"

try:                                    # local development data, untracked
    from .local_data import DATA, PROJECT, REFERENCE, REFERENCE_FASTA, RUNS
    HAVE_PRIVATE = REFERENCE.exists() and PROJECT.is_dir()
except ImportError:                     # pragma: no cover - the public case
    DATA = ROOT / "_absent"
    PROJECT = DATA
    REFERENCE = DATA / "reference.dna"
    REFERENCE_FASTA = DATA / "reference.fa"
    RUNS = []
    HAVE_PRIVATE = False

ALL_DNA = (
    sorted(DATA.glob("*.dna")) + sorted(PROJECT.glob("*.dna"))
    if HAVE_PRIVATE else []
)


def require_private():
    """Skip the calling test unless the unpublished development data is here."""
    if not HAVE_PRIVATE:
        pytest.skip("needs local development data; see tests/test_public.py")


def design(index: int):
    """The design a sequencing run was compared against."""
    require_private()
    return PROJECT / f"{RUNS[index]['design']}.dna"


def clones(index: int):
    """Assembly FASTAs for one sequencing run, in file order."""
    require_private()
    folder = PROJECT / RUNS[index]["folder"]
    return sorted(folder.glob("*fasta-files/*.fasta"))


def traces(index: int, clone: int = 1):
    """Trace files for one clone of a sequencing run."""
    require_private()
    folder = PROJECT / RUNS[index]["folder"]
    return sorted(folder.glob(f"*ab1-files/*_{clone}_*.ab1"))


def genbanks(index: int):
    require_private()
    folder = PROJECT / RUNS[index]["folder"]
    return sorted(folder.glob("*genbank-files/*.gbk"))


@pytest.fixture(scope="session")
def plasmid():
    """The primary development fixture: an annotated circular plasmid."""
    from slothgene.io import registry
    if not HAVE_PRIVATE:
        pytest.skip("development data not present")
    return registry.read(REFERENCE)


@pytest.fixture(scope="session")
def all_plasmids():
    require_private()
    from slothgene.io import registry
    return [registry.read(p) for p in ALL_DNA]


@pytest.fixture(scope="session")
def addgene_83481():
    from slothgene.io import registry
    return registry.read(ADDGENE_83481)


@pytest.fixture(scope="session")
def addgene_188777():
    from slothgene.io import registry
    return registry.read(ADDGENE_188777)
