"""File I/O, validated against the real SnapGene and sequencing files."""
import pytest

from slothgene.io import ab1, genbank, registry
from slothgene.seq import coords
from .conftest import ALL_DNA, REFERENCE, REFERENCE_FASTA, genbanks, traces


def test_detects_every_example_format():
    assert registry.detect(REFERENCE) == "snapgene"
    assert registry.detect(REFERENCE_FASTA) == "fasta"
    assert registry.detect(genbanks(0)[0]) == "genbank"
    assert registry.detect(traces(0)[0]) == "ab1"


def test_reference_plasmid_parses_exactly(plasmid):
    assert len(plasmid) == 10623
    assert plasmid.circular
    assert len(plasmid.features) == 42


def test_snapgene_flag_byte_carries_methylation(plasmid):
    """The file states the plasmid came from a dam+/dcm+ strain."""
    assert plasmid.annotations["dam"] is True
    assert plasmid.annotations["dcm"] is True
    assert plasmid.annotations["double_stranded"] is True



def test_origin_wrapping_feature(plasmid):
    f = plasmid.find_feature("tight TRE promoter")
    assert f.wraps and len(f) == 315
    assert [s.as_tuple() for s in f.segments] == [(10592, 10623), (0, 284)]
    seq = plasmid.extract(f)
    assert seq == plasmid.sequence[10592:] + plasmid.sequence[:284]


def test_all_seven_tet_operators_present(plasmid):
    tetos = [f for f in plasmid.features if f.name == "tet operator"]
    assert len(tetos) == 7
    assert len({plasmid.extract(f) for f in tetos}) == 1, "repeats must be identical"


def test_multi_segment_features(plasmid):
    names = {f.name for f in plasmid.features if f.is_multi_segment}
    assert names == {"rtTA-Advanced", "lac promoter", "AmpR"}


def test_translation_matches_stored_qualifier(plasmid):
    """Our own translation must agree with what SnapGene recorded."""
    for name in ("APOE4", "3xFLAG", "P2A"):
        f = plasmid.find_feature(name)
        stored = f.qualifiers["translation"]
        computed = f.translation(plasmid.sequence)
        assert computed.rstrip("*") == stored, name


def test_detection_mode_preserved(plasmid):
    assert plasmid.find_feature("3xFLAG").detection == "exactProteinMatch"


def test_fasta_export_matches_snapgene_fasta(plasmid):
    exported = registry.read(REFERENCE_FASTA)
    assert exported.sequence == plasmid.sequence


@pytest.mark.parametrize("path", ALL_DNA, ids=lambda p: p.stem[:28])
def test_every_plasmid_reads(path):
    rec = registry.read(path)
    assert len(rec) > 1000 and rec.circular
    assert rec.features


@pytest.mark.parametrize("path", ALL_DNA, ids=lambda p: p.stem[:28])
def test_genbank_roundtrip_preserves_features(path, tmp_path):
    """A .dna -> GenBank -> read cycle must not lose or move anything."""
    original = registry.read(path)
    out = genbank.write(original, tmp_path / "rt.gb")
    back = genbank.read(out)

    assert back.sequence == original.sequence
    assert back.circular == original.circular
    assert len(back.features) == len(original.features)

    def key(f):
        return (f.name, f.type, f.strand, len(f), f.span)

    assert sorted(map(key, back.features)) == sorted(map(key, original.features))


def test_genbank_roundtrip_preserves_wrapping_and_color(plasmid, tmp_path):
    back = genbank.read(genbank.write(plasmid, tmp_path / "w.gb"))
    f = back.find_feature("tight TRE promoter")
    assert f.wraps and len(f) == 315
    assert back.find_feature("APOE4").color == "#993366"


def test_plasmidsaurus_genbank_reads():
    rec = genbank.read(genbanks(1)[0])
    assert len(rec) == 12317 and rec.circular


def test_ab1_reads_long_nanopore_pseudotrace():
    read = ab1.read(traces(0, clone=1)[0])
    assert len(read) == 6007
    assert read.quality and read.mean_quality > 40
    start, end = read.annotations["trim"]
    assert end - start > 5000, "a uniformly high-quality read must barely trim"


def test_mott_trim_removes_bad_flanks():
    quality = [5] * 30 + [40] * 200 + [5] * 30
    start, end = ab1.mott_trim(quality)
    assert start >= 25 and end <= 235 and end - start >= 195


def test_snapgene_write_roundtrip(plasmid, tmp_path):
    from slothgene.io import snapgene
    out = snapgene.write(plasmid, tmp_path / "out.dna")
    back = snapgene.read(out)
    assert back.sequence == plasmid.sequence
    assert back.circular
    assert len(back.features) == len(plasmid.features)
    assert back.find_feature("tight TRE promoter").wraps
