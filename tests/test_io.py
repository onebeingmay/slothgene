"""File I/O, validated against the real SnapGene and sequencing files."""
import pytest

from slothgene.io import ab1, genbank, registry
from slothgene.seq import coords
from .conftest import (ALL_DNA, REFERENCE, REFERENCE_FASTA, genbanks,
                       require_private, traces)


def test_detects_every_example_format():
    require_private()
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


# -- regressions -----------------------------------------------------------

@pytest.mark.parametrize("strand", [1, -1])
def test_origin_crossing_features_round_trip_on_both_strands(tmp_path, strand):
    """Biopython hands back a reverse-strand join in transcriptional order.

    Deciding that a location wraps from the order of its parts therefore
    misreads every reverse-strand feature that crosses the origin, turning a
    70 bp promoter into one that covers the whole plasmid.
    """
    import random

    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    random.seed(3)
    sequence = "".join(random.choice("ACGT") for _ in range(600))
    record = Record.from_string(sequence, name="wrap test", circular=True)
    record.features.append(
        Feature.from_span("promoter", 570, 40, len(sequence),
                          type="promoter", strand=strand))

    path = genbank.write(record, tmp_path / "wrap.gb")
    back = genbank.read(path).features[0]
    assert back.wraps and back.span == (570, 40) and len(back) == 70
    assert back.extract(sequence) == record.features[0].extract(sequence)


def test_a_name_with_spaces_still_writes(tmp_path):
    """A LOCUS line cannot hold whitespace, and plasmid names routinely do."""
    from slothgene.seq.record import Record

    path = genbank.write(
        Record.from_string("ACGT" * 30, name="my plasmid v2"), tmp_path / "s.gb")
    assert "my plasmid v2" in path.read_text()      # kept in the description
    assert genbank.read(path).name == "s"


def test_snapgene_write_keeps_the_methylation_state(tmp_path):
    """Those flag bits decide whether a dam-blocked enzyme cuts."""
    from slothgene.io import snapgene
    from slothgene.seq.record import Record

    record = Record.from_string("ACGTAGGATCCTA" * 10, name="m", circular=True)
    record.annotations.update(dam=True, dcm=False, ecoki=True)
    back = snapgene.read(snapgene.write(record, tmp_path / "m.dna"))
    assert (back.annotations["dam"], back.annotations["dcm"],
            back.annotations["ecoki"]) == (True, False, True)
    assert back.circular and back.sequence == record.sequence


def test_an_origin_spanning_primer_writes_a_wrapping_location(tmp_path):
    """A primer binding across the origin anneals past the end of the molecule.

    Written as a plain span that is where it stops being GenBank: `389..410`
    on a 400 bp plasmid is out of bounds, and every reader drops it.
    """
    import random

    from slothgene.seq.record import Primer, Record

    random.seed(7)
    sequence = "".join(random.choice("ACGT") for _ in range(400))
    record = Record.from_string(sequence, name="p", circular=True)
    record.primers.append(
        Primer(name="origin_F", sequence=sequence[-12:] + sequence[:10]))

    path = genbank.write(record, tmp_path / "o.gb")
    assert "join(389..400,1..10)" in path.read_text()
    back = genbank.read(path)
    assert [(p.name, p.sequence) for p in back.primers] == [
        ("origin_F", sequence[-12:] + sequence[:10])]


def test_an_oligo_that_binds_nowhere_keeps_its_feature(tmp_path):
    """A mutagenic or too-short oligo has no binding site to be written at.

    Dropping the feature it arrived with in favour of one that is never
    written loses it from the map, and from SnapGene entirely.
    """
    import random

    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Primer, Record

    random.seed(8)
    sequence = "".join(random.choice("ACGT") for _ in range(400))
    record = Record.from_string(sequence, name="p", circular=True)
    record.primers.append(Primer(name="mut_F", sequence="T" * 22))
    record.features.append(
        Feature.from_span("mut_F", 50, 72, 400, type="primer_bind"))

    back = genbank.read(genbank.write(record, tmp_path / "m.gb"))
    assert [(f.name, f.type, f.span) for f in back.features] == [
        ("mut_F", "primer_bind", (50, 72))]


def test_rotating_keeps_a_feature_that_covers_the_whole_plasmid(tmp_path):
    """A full-length annotation shifts to a span that ends on its own start.

    Read as an ordinary interval that is empty, so setting a new origin on
    such a construct used to fail outright.
    """
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    record = Record.from_string("ACGT" * 100, name="p", circular=True)
    record.features.append(
        Feature.from_span("whole insert", 0, 400, 400, type="misc_feature"))

    rotated = record.rotated(50)
    moved = rotated.features[0]
    assert len(moved) == 400 and moved.wraps
    assert rotated.extract(moved) == record.extract(record.features[0])


def test_biopython_reads_our_minus_strand_joins_the_way_we_meant(addgene_83481):
    """Biopython reverses the parts of every minus-strand join, not only a
    wrapping one.

    Handed our own order, it -- and every tool that reads the file -- gets
    a spliced reverse-strand feature back to front.  Its own extractor is
    the oracle here, since that is what the rest of the world uses.
    """
    for record in (addgene_83481,):
        sr = genbank.to_seqrecord(record)
        joined = [f for f in record.features if len(f.segments) > 1]
        assert joined, "nothing multi-segment to check"
        for f in joined:
            written = [x for x in sr.features
                       if x.qualifiers.get("label", [None])[0] == f.name]
            assert written, f.name
            assert str(written[0].extract(sr.seq)) == record.extract(f), f.name


@pytest.mark.parametrize("path", ALL_DNA, ids=lambda p: p.stem[:28])
def test_every_feature_reads_the_same_after_a_genbank_round_trip(path, tmp_path):
    """Not just the same spans: the same sequence, for every feature."""
    from collections import Counter

    original = registry.read(path)
    back = genbank.read(genbank.write(original, tmp_path / "rt.gb"))

    def shape(record):
        return Counter((f.name, f.type, f.strand, record.extract(f))
                       for f in record.features)

    assert shape(back) == shape(original)


def test_two_exons_at_either_end_are_not_an_origin_crossing(tmp_path):
    """`join(1..200,801..1000)` is a spliced feature, not one wrapping span.

    Read as a wrap, the intron between the exons disappears -- and written
    back as a single range, so does the evidence.
    """
    from slothgene.io import snapgene
    from slothgene.seq.feature import Feature, Segment
    from slothgene.seq.record import Record

    sequence = "".join("ACGT"[(i * 7) % 4] for i in range(1000))
    record = Record.from_string(sequence, name="p", circular=True)
    record.features.append(Feature(
        name="twoExon", type="CDS", strand=1, joined=True,
        segments=[Segment(0, 200, color="#1"), Segment(800, 1000, color="#1")]))
    coding = record.extract(record.features[0])
    assert coding == sequence[:200] + sequence[800:]

    for write, read, suffix in ((genbank.write, genbank.read, "gb"),
                                (snapgene.write, snapgene.read, "dna")):
        back = read(write(record, tmp_path / f"two.{suffix}"))
        f = back.features[0]
        assert len(f.segments) == 2, suffix
        assert not f.wraps and f.is_multi_segment, suffix
        assert back.extract(f) == coding, suffix


def test_a_span_cut_by_the_origin_still_rejoins(tmp_path):
    """The other half of the same rule: one span in two pieces is one span."""
    from slothgene.io import snapgene
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    sequence = "".join("ACGT"[(i * 7) % 4] for i in range(1000))
    record = Record.from_string(sequence, name="p", circular=True)
    record.features.append(
        Feature.from_span("wrapper", 900, 100, 1000, type="misc_feature"))
    span = record.extract(record.features[0])

    for write, read, suffix in ((genbank.write, genbank.read, "gb"),
                                (snapgene.write, snapgene.read, "dna")):
        back = read(write(record, tmp_path / f"w.{suffix}"))
        f = back.features[0]
        assert f.wraps and not f.is_multi_segment, suffix
        assert back.extract(f) == span, suffix


def test_a_feature_on_the_origin_survives_rotating_and_flipping(tmp_path):
    """Two features the circle has no good linear reading for.

    A whole-plasmid annotation shifts to a span that ends on its own start,
    and one beginning on the origin flips to a span that *ends* there.  Both
    read as empty intervals, so rotating back or reverse-complementing the
    molecule raised rather than returning the feature where it belongs.
    """
    from slothgene.seq.coords import reverse_complement as rc
    from slothgene.io import snapgene
    from slothgene.seq.feature import Feature, Segment
    from slothgene.seq.record import Record

    record = Record.from_string("ACGTTGCA" * 50, name="p", circular=True)
    n = len(record)
    record.features.append(
        Feature.from_span("whole insert", 0, n, n, type="misc_feature"))
    record.features.append(Feature(
        name="at the origin", type="CDS", strand=1,
        segments=[Segment(0, 50)], qualifiers={"codon_start": "1"}))

    there_and_back = record.rotated(50).rotated(-50)
    assert [[s.as_tuple() for s in f.segments] for f in there_and_back.features] \
        == [[(0, n)], [(0, 50)]]

    flipped = record.reverse_complement()
    whole, origin = flipped.features
    assert len(whole) == n and [s.as_tuple() for s in whole.segments] == [(0, n)]
    # It began on the origin, so flipped it runs up to the origin -- which is
    # n, not 0, and it does not wrap to get there.
    assert [s.as_tuple() for s in origin.segments] == [(n - 50, n)]
    assert not origin.wraps
    # Flipped onto the other strand it still reads the same way round.
    assert origin.strand == -1
    assert flipped.extract(origin) == record.extract(record.features[1])
    assert flipped.subsequence(n - 50, n) == rc(record.subsequence(0, 50))

    for write, read in ((genbank.write, genbank.read),
                        (snapgene.write, snapgene.read)):
        for sample in (there_and_back, flipped):
            back = read(write(sample, tmp_path / "rt"))
            assert [f.name for f in back.features] == [f.name for f in sample.features]
            assert [back.extract(f) for f in back.features] \
                == [sample.extract(f) for f in sample.features]


def test_a_variant_inside_a_whole_plasmid_feature_is_reported():
    """``start == end`` is how a full circle reads, and also how empty reads.

    Taken as empty, a feature covering the whole construct overlapped
    nothing, so every variant on such a design came back unannotated.
    """
    from slothgene.align.variants import Variant, annotate_consequences
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    record = Record.from_string("ACGTTGCA" * 50, name="p", circular=True)
    n = len(record)
    record.features.append(
        Feature.from_span("whole insert", 0, n, n, type="misc_feature"))
    record.features = [record.features[0].shifted(50, n)]      # now start == end
    assert record.features[0].start == record.features[0].end

    hits = annotate_consequences(
        Variant(position=120, ref="A", alt="G", kind="snv"), record)
    assert [c.feature for c in hits] == ["whole insert"]
