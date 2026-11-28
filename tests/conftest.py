import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent

#: Public fixtures, committed with the project.
EXAMPLES_DIR = ROOT / "examples"
ADDGENE_83481 = EXAMPLES_DIR / "addgene-83481-pCW-Cas9.dna"
ADDGENE_188777 = EXAMPLES_DIR / "addgene-188777-dCas9-Zim3-BFP.dna"

#: Private development data: unpublished constructs and their sequencing.
#: Not distributed, so everything that depends on it skips when absent.
EXAMPLES = ROOT / "example_input"
CLONING = EXAMPLES / "tet_dCas9_zim3 cloning"
TLCV2 = EXAMPLES / "TLCV2_TetOn_APOE4-3xFLAG.dna"
ALL_DNA = (sorted(EXAMPLES.glob("*.dna")) + sorted(CLONING.glob("*.dna"))) \
    if EXAMPLES.is_dir() else []

HAVE_PRIVATE = TLCV2.exists() and CLONING.is_dir()
needs_private = pytest.mark.skipif(
    not HAVE_PRIVATE,
    reason="needs the unpublished development data, which is not distributed",
)


def pytest_collection_modifyitems(config, items):
    """Skip the development-data tests when those files are not present.

    Everything outside ``test_public.py`` was written against unpublished
    constructs and their sequencing, which are not distributed. Rather than
    guess which individual tests can cope, the whole legacy suite steps aside
    and ``test_public.py`` carries coverage for a fresh clone.
    """
    if HAVE_PRIVATE:
        return
    skip = pytest.mark.skip(
        reason="needs the unpublished development data; see tests/test_public.py")
    for item in items:
        if "test_public" not in item.nodeid:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def tlcv2():
    from slothgene.io import registry
    if not TLCV2.exists():
        pytest.skip("development data not present")
    return registry.read(TLCV2)


@pytest.fixture(scope="session")
def all_plasmids():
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
