"""File I/O, validated against the real SnapGene and sequencing files."""
import pytest

from slothgene.io import ab1, genbank, registry
from slothgene.seq import coords
from .conftest import ALL_DNA, CLONING, EXAMPLES, TLCV2


def test_detects_every_example_format():
    assert registry.detect(TLCV2) == "snapgene"
    assert registry.detect(EXAMPLES / "TLCV2_TetOn_APOE4-3xFLAG.fa") == "fasta"
    gbk = next(CLONING.glob("*/*genbank-files/*.gbk"))
    assert registry.detect(gbk) == "genbank"
    trace = next(CLONING.glob("*/*ab1-files/*.ab1"))
    assert registry.detect(trace) == "ab1"


def test_tlcv2_parses_exactly(tlcv2):
    assert len(tlcv2) == 10623
    assert tlcv2.circular
    assert len(tlcv2.features) == 42


def test_snapgene_flag_byte_carries_methylation(tlcv2):
    """The file states the plasmid came from a dam+/dcm+ strain."""
    assert tlcv2.annotations["dam"] is True
    assert tlcv2.annotations["dcm"] is True
    assert tlcv2.annotations["double_stranded"] is True


def test_addgene_downloads_carry_no_methylation_flags():
    rec = registry.read(CLONING / "addgene-plasmid-83481-sequence-335118.dna")
    assert rec.annotations["dam"] is False
    assert rec.annotations["dcm"] is False


def test_origin_wrapping_feature(tlcv2):
    f = tlcv2.find_feature("tight TRE promoter")
    assert f.wraps and len(f) == 315
    assert [s.as_tuple() for s in f.segments] == [(10592, 10623), (0, 284)]
    seq = tlcv2.extract(f)
    assert seq == tlcv2.sequence[10592:] + tlcv2.sequence[:284]


def test_all_seven_tet_operators_present(tlcv2):
    tetos = [f for f in tlcv2.features if f.name == "tet operator"]
    assert len(tetos) == 7
    assert len({tlcv2.extract(f) for f in tetos}) == 1, "repeats must be identical"


def test_multi_segment_features(tlcv2):
    names = {f.name for f in tlcv2.features if f.is_multi_segment}
    assert names == {"rtTA-Advanced", "lac promoter", "AmpR"}


def test_translation_matches_stored_qualifier(tlcv2):
    """Our own translation must agree with what SnapGene recorded."""
    for name in ("APOE4", "3xFLAG", "P2A"):
        f = tlcv2.find_feature(name)
        stored = f.qualifiers["translation"]
        computed = f.translation(tlcv2.sequence)
        assert computed.rstrip("*") == stored, name


def test_detection_mode_preserved(tlcv2):
    assert tlcv2.find_feature("3xFLAG").detection == "exactProteinMatch"


def test_fasta_export_matches_snapgene_fasta(tlcv2):
    exported = registry.read(EXAMPLES / "TLCV2_TetOn_APOE4-3xFLAG.fa")
    assert exported.sequence == tlcv2.sequence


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


def test_genbank_roundtrip_preserves_wrapping_and_color(tlcv2, tmp_path):
    back = genbank.read(genbank.write(tlcv2, tmp_path / "w.gb"))
    f = back.find_feature("tight TRE promoter")
    assert f.wraps and len(f) == 315
    assert back.find_feature("APOE4").color == "#993366"


def test_plasmidsaurus_genbank_reads():
    gbk = CLONING / "RKX847_results/RKX847_genbank-files/RKX847_1_pcw_dCas9_BFP_1.gbk"
    rec = genbank.read(gbk)
    assert len(rec) == 12317 and rec.circular


def test_ab1_reads_long_nanopore_pseudotrace():
    trace = CLONING / "QP8QGB_results/QP8QGB_ab1-files/QP8QGB_1_pcw-dCas9_1.1-of-2.ab1"
    read = ab1.read(trace)
    assert len(read) == 6007
    assert read.quality and read.mean_quality > 40
    start, end = read.annotations["trim"]
    assert end - start > 5000, "a uniformly high-quality read must barely trim"


def test_mott_trim_removes_bad_flanks():
    quality = [5] * 30 + [40] * 200 + [5] * 30
    start, end = ab1.mott_trim(quality)
    assert start >= 25 and end <= 235 and end - start >= 195


def test_snapgene_write_roundtrip(tlcv2, tmp_path):
    from slothgene.io import snapgene
    out = snapgene.write(tlcv2, tmp_path / "out.dna")
    back = snapgene.read(out)
    assert back.sequence == tlcv2.sequence
    assert back.circular
    assert len(back.features) == len(tlcv2.features)
    assert back.find_feature("tight TRE promoter").wraps
