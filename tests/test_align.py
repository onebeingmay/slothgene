"""Sequencing alignment, measured against real sequenced clones.

The development data holds three rounds of whole-plasmid sequencing with
known outcomes: a round where every clone is correct, a round where most
clones collapsed to a fraction of the plasmid, and a clone that is a single
base short. That makes it an unusually honest regression set -- the tool has
to report success *and* the different ways a cloning round can fail.

Which files those are lives in ``tests/local_data.py``, which is not
distributed; everything here refers to them by index.
"""
import pytest

from slothgene.align.circular import (MIN_SUPPORT, align_circular,
                                      detect_placement, unique_anchors)
from slothgene.align.reads import align_read, coverage, variants_from_reads
from slothgene.align.variants import (MINOR, PERFECT, STRUCTURAL,
                                      _homopolymer_run, _left_normalise,
                                      call_variants, cluster_variants,
                                      summarise)
from slothgene.io import ab1, registry
from slothgene.io.fasta import Read
from slothgene.seq.coords import reverse_complement as rc
from .conftest import RUNS, clones, design, require_private, traces

#: Index into RUNS for the rounds used below, named by what they demonstrate.
ALL_CORRECT = 1            # every clone matches the design
MOSTLY_FAILED = 2          # most clones collapsed; one carries a small indel
ONE_SHORT = 0              # one clone is a single base shorter than its siblings


def _assembly(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


@pytest.fixture(scope="module")
def references():
    """The design each sequencing round was compared against, by run index."""
    require_private()
    return {i: registry.read(design(i)) for i in range(len(RUNS))}


# -- rotation and strand ---------------------------------------------------

def test_unique_anchors_exclude_repeats(plasmid):
    """Anchors must skip the seven tet operators, or they vote for nonsense."""
    anchors = unique_anchors(plasmid.sequence, k=16)
    assert 0.85 < len(anchors) / len(plasmid) < 1.0
    tet = next(f for f in plasmid.features if f.name == "tet operator")
    repeat = plasmid.extract(tet)[:16]
    assert repeat not in anchors


def test_placement_recovers_rotation_and_strand(references):
    record = references[ALL_CORRECT]
    query = _assembly(clones(ALL_CORRECT)[0])
    placement = detect_placement(record.sequence, query)
    assert placement.confident
    assert placement.strand == -1 and placement.offset == 8431


def test_placement_is_invariant_to_how_the_query_was_rotated(references):
    record = references[ALL_CORRECT]
    query = _assembly(clones(ALL_CORRECT)[0])
    for shift in (0, 137, 6000, len(query) - 1):
        rotated = query[shift:] + query[:shift]
        result = align_circular(record.sequence, rotated)
        assert result.aligned and result.edit_distance == 0


def test_unrelated_sequence_is_refused(references, plasmid):
    """Being told 'this is not your plasmid' beats a 24% alignment."""
    record = references[ALL_CORRECT]
    placement = detect_placement(record.sequence, plasmid.sequence)
    assert not placement.confident


# -- the twelve clones -----------------------------------------------------

@pytest.mark.parametrize("run,clone", [
    (ONE_SHORT, 2), (ONE_SHORT, 3), (ONE_SHORT, 4),
    (ALL_CORRECT, 1), (ALL_CORRECT, 2), (ALL_CORRECT, 3), (ALL_CORRECT, 4),
])
def test_good_clones_are_perfect(references, run, clone):
    """Seven clones that really are correct must report zero differences."""
    record = references[run]
    result = align_circular(record.sequence, _assembly(clones(run)[clone - 1]))
    assert result.aligned
    assert result.edit_distance == 0
    assert result.identity == 1.0
    verdict = summarise(result, call_variants(result, reference_record=record),
                        reference_record=record)
    assert verdict.status == PERFECT


def test_single_base_deletion_clone(references):
    """One clone is a single base shorter than its siblings."""
    record = references[ONE_SHORT]
    result = align_circular(record.sequence, _assembly(clones(ONE_SHORT)[0]))
    variants = call_variants(result, reference_record=record)
    assert len(variants) == 1
    assert variants[0].kind == "deletion" and variants[0].ref == "A"
    assert variants[0].position == 5137


def test_a_non_coding_indel_is_not_called_a_frameshift(references):
    """That deletion lands between features; a frameshift needs a frame."""
    record = references[ONE_SHORT]
    result = align_circular(record.sequence, _assembly(clones(ONE_SHORT)[0]))
    verdict = summarise(result, call_variants(result, reference_record=record),
                        reference_record=record)
    assert verdict.status == MINOR
    assert not any(c.frameshifting for c in verdict.real_clusters)


@pytest.mark.parametrize("clone", [1, 2, 3])
def test_collapsed_clones_are_called_structural(references, clone):
    """Three clones in one round kept only ~2.9 kb of a 12.3 kb plasmid."""
    record = references[MOSTLY_FAILED]
    result = align_circular(
        record.sequence, _assembly(clones(MOSTLY_FAILED)[clone - 1]))
    verdict = summarise(result, call_variants(result, reference_record=record),
                        reference_record=record)
    assert verdict.status == STRUCTURAL
    assert verdict.missing_bp > 9000
    assert "not the intended construct" in verdict.headline


def test_clustered_indels_are_one_event_not_three(references):
    """One clone has five differences inside 19 bp -- a single event."""
    record = references[MOSTLY_FAILED]
    result = align_circular(record.sequence, _assembly(clones(MOSTLY_FAILED)[3]))
    variants = call_variants(result, reference_record=record)
    assert len(variants) == 5
    clusters = cluster_variants(variants)
    assert len(clusters) == 1
    cluster = clusters[0]
    assert cluster.is_complex
    assert cluster.net_length_change == -4
    assert cluster.frameshifting          # 4 bp in a CDS really does shift
    assert "dCas9" in " ".join(cluster.coding_features)


# -- variant mechanics -----------------------------------------------------

def test_left_normalisation_shifts_into_a_homopolymer():
    reference = "GGAAAAATTT"
    position, ref_allele, _ = _left_normalise(reference, 5, "A", "")
    assert position == 2 and ref_allele == "A"


def test_homopolymer_run_measurement():
    assert _homopolymer_run("ACGAAAAACGT", 5) == 5
    assert _homopolymer_run("ACGTACGT", 2) == 1


def test_homopolymer_indels_are_flagged_as_likely_artifacts():
    """Long-read basecallers miscount homopolymers; saying so keeps trust."""
    from slothgene.align.variants import DELETION, Variant, _flag_artifact

    reference = "GGCC" + "A" * 8 + "GGCC"
    variant = Variant(DELETION, 7, "A", "")
    _flag_artifact(variant, reference)
    assert variant.likely_artifact and "homopolymer" in variant.artifact_reason


def test_substitutions_are_never_called_artifacts():
    from slothgene.align.variants import SNV, Variant, _flag_artifact

    reference = "GGCC" + "A" * 8 + "GGCC"
    variant = Variant(SNV, 7, "A", "G")
    _flag_artifact(variant, reference)
    assert not variant.likely_artifact


def test_consequences_use_spliced_cds_coordinates(plasmid):
    """A multi-segment CDS must be translated along its joined segments."""
    from slothgene.align.variants import SNV, Variant, annotate_consequences

    ampr = plasmid.find_feature("AmpR")
    assert len(ampr.segments) > 1
    position = ampr.segments[0].start + 10
    reference_base = plasmid.sequence[position]
    alt = "A" if reference_base != "A" else "C"
    consequences = annotate_consequences(
        Variant(SNV, position + 1, reference_base, alt), plasmid
    )
    coding = [c for c in consequences if c.feature == "AmpR"]
    assert coding and coding[0].codon is not None


# -- reads and coverage ----------------------------------------------------

def test_long_pseudotraces_tile_the_plasmid(references):
    """The vendor ships two 6 kb .ab1 traces that together cover 12 kb."""
    record = references[ONE_SHORT]
    files = traces(ONE_SHORT, clone=1)
    alignments = [align_read(ab1.read(t), record.sequence) for t in files]
    assert all(a.placed and a.identity > 0.99 for a in alignments)
    report = coverage(alignments, record)
    assert report.uncovered_bp == 0
    assert not report.uncovered_junctions


def test_read_names_fall_back_to_the_filename():
    assert not ab1.read(traces(ONE_SHORT, clone=1)[0]).name.startswith("<")


def test_partial_coverage_reports_the_gap(references):
    record = references[ONE_SHORT]
    one = [align_read(ab1.read(traces(ONE_SHORT, clone=1)[0]), record.sequence)]
    report = coverage(one, record)
    assert report.uncovered_bp > 5000
    assert report.gaps and report.gaps[0].features
    assert report.uncovered_junctions


def test_uncovered_insert_junction_is_surfaced(references):
    """The classic failure: reads flank the insert but never cross its seam."""
    record = references[ONE_SHORT]
    sequence = record.sequence
    reads = [Read("seqF", sequence[100:800]), Read("seqR", sequence[5200:5900])]
    report = coverage([align_read(r, sequence) for r in reads], record)
    touching = [
        j for j in report.uncovered_junctions
        if "dCas9" in j.left or "dCas9" in j.right
    ]
    assert touching


def test_read_in_a_repeat_is_reported_as_ambiguous(plasmid):
    """A read inside the tet operator array genuinely cannot be placed."""
    tet = next(f for f in plasmid.features if f.name == "tet operator")
    probe = plasmid.extract(tet)
    result = align_read(Read("tetO", probe * 2), plasmid.sequence, trim=False)
    assert result.ambiguous_positions or not result.placed


def test_reads_spanning_the_origin_are_placed(plasmid):
    sequence = plasmid.sequence
    spanning = sequence[-400:] + sequence[:400]
    result = align_read(Read("origin", spanning), sequence)
    assert result.placed and result.identity > 0.99


def test_reverse_strand_reads_are_placed(plasmid):
    result = align_read(Read("rev", rc(plasmid.sequence[2000:2600])), plasmid.sequence)
    assert result.placed and result.strand == -1


def test_low_quality_differences_are_not_called(plasmid):
    """Trace noise must not become a confident variant."""
    sequence = plasmid.sequence
    mutated = list(sequence[1000:1600])
    mutated[300] = "A" if mutated[300] != "A" else "C"
    read = Read("noisy", "".join(mutated), quality=[5] * 600)
    alignment = align_read(read, sequence, trim=False)
    assert not variants_from_reads([alignment], plasmid)


def test_high_quality_difference_is_called(plasmid):
    sequence = plasmid.sequence
    mutated = list(sequence[1000:1600])
    mutated[300] = "A" if mutated[300] != "A" else "C"
    read = Read("clean", "".join(mutated), quality=[40] * 600)
    alignment = align_read(read, sequence, trim=False)
    variants = variants_from_reads([alignment], plasmid)
    assert len(variants) == 1 and variants[0].position == 1301


# -- read tracks -----------------------------------------------------------

def test_track_projects_a_deletion_as_a_gap_column(references):
    """A gap keeps the columns aligned under the reference."""
    from slothgene.align.track import GAP, build_track

    record = references[ONE_SHORT]
    trace = traces(ONE_SHORT, clone=1)[1]
    track = build_track(align_read(ab1.read(trace), record.sequence),
                        record.sequence)
    gaps = [i for i, base in enumerate(track.bases) if base == GAP]
    assert len(gaps) == 1
    assert track.start + gaps[0] + 1 == 5138          # the known 1 bp deletion
    assert len(track.bases) - len(gaps) == 6006       # every read base placed


def test_track_columns_match_the_reference_span(references):
    from slothgene.align.track import build_track

    record = references[ONE_SHORT]
    alignment = align_read(
        ab1.read(traces(ONE_SHORT, clone=1)[0]), record.sequence)
    track = build_track(alignment, record.sequence)
    assert len(track.bases) == alignment.end - alignment.start
    assert track.end == track.start + len(track.bases)


def test_track_records_mismatches_and_insertions(plasmid):
    """Insertions have no reference column, so they are kept separately."""
    from slothgene.align.track import build_track

    sequence = plasmid.sequence
    mutated = list(sequence[2000:2300])
    mutated[100] = "A" if mutated[100] != "A" else "C"
    mutated.insert(200, "GGG")
    read = Read("synthetic", "".join(mutated), quality=[40] * len(mutated))
    track = build_track(align_read(read, sequence, trim=False), sequence)
    assert 2100 in track.mismatches               # 0-based reference position
    assert any(v == "GGG" for v in track.insertions.values())


def test_track_marks_reverse_strand_reads(plasmid):
    from slothgene.align.track import build_track

    probe = rc(plasmid.sequence[3000:3400])
    track = build_track(
        align_read(Read("rev", probe), plasmid.sequence, trim=False), plasmid.sequence)
    assert track.strand == -1
    assert track.bases == plasmid.sequence[3000:3400]


def test_unplaced_reads_produce_no_track(plasmid):
    from slothgene.align.track import build_track

    junk = Read("junk", "ACGT" * 60)
    assert build_track(align_read(junk, plasmid.sequence, trim=False),
                       plasmid.sequence) is None


def test_overlapping_reads_get_separate_rows(references):
    """Four whole-plasmid assemblies all overlap, so each needs its own row."""
    from slothgene.align.track import build_tracks, pack_rows

    record = references[ONE_SHORT]
    reads = [
        Read(f"clone{i}", _assembly(path))
        for i, path in enumerate(clones(ONE_SHORT))
    ]
    tracks = build_tracks(
        [align_read(r, record.sequence, trim=False) for r in reads],
        record.sequence,
    )
    assert len(pack_rows(tracks, len(record))) == len(tracks)


def test_abutting_reads_can_share_a_row(references):
    """The two pseudo-traces tile the plasmid, so they need not stack."""
    from slothgene.align.track import build_tracks

    record = references[ONE_SHORT]
    tracks = build_tracks(
        [align_read(ab1.read(t), record.sequence)
         for t in traces(ONE_SHORT, clone=1)],
        record.sequence,
    )
    assert len(tracks) == 2
    assert all(len(t.bases) > 5000 for t in tracks)


def test_ab1_traces_accept_the_instrument_peak_tag():
    """Some vendor traces carry PLOC1 only; requiring PLOC2 loses them."""
    channels = ab1.traces(traces(ONE_SHORT, clone=1)[1])
    assert channels is not None
    assert "_peaks" in channels
    assert set("GATC") <= set(channels) - {"_peaks"}
    assert len(channels["_peaks"]) == 6006


def test_trace_channels_follow_the_files_own_dye_order():
    """The dye order comes from FWO_; assuming ACGT mislabels every channel."""
    channels = ab1.traces(traces(ONE_SHORT, clone=1)[1])
    lengths = {len(v) for k, v in channels.items() if k != "_peaks"}
    assert len(lengths) == 1 and lengths.pop() == 24024


# -- regressions -----------------------------------------------------------

def _reverse_cds_record():
    """A record whose only CDS reads ATG CAT TAA on the reverse strand."""
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    sequence = "GGGG" + "TTAATGCAT" + "GGGG"
    record = Record.from_string(sequence, name="rev")
    record.features.append(
        Feature.from_span("orf", 4, 13, len(sequence), type="CDS", strand=-1))
    return record


def test_reverse_strand_codons_are_complemented():
    """A codon on the reverse strand is read off the reverse strand.

    Taking the forward bases in coding order reverses the codon without
    complementing it, which turns His into Val and reports the wrong
    consequence for every variant in every reverse-strand CDS.
    """
    from slothgene.align.variants import SNV, Variant, annotate_consequences

    record = _reverse_cds_record()
    assert record.features[0].extract(record.sequence, circular=False) == "ATGCATTAA"

    # Position 8 is the third base of codon 2 (His). On the reverse strand
    # A->C makes CAT into CAG: Gln, a missense change.
    missense = annotate_consequences(
        Variant(SNV, 8, "A", "C"), record)
    assert [c.effect for c in missense] == ["missense"]
    assert "H2Q" in missense[0].description

    # A->G leaves CAT as CAC, which is still His.
    silent = annotate_consequences(Variant(SNV, 8, "A", "G"), record)
    assert [c.effect for c in silent] == ["synonymous"]


def test_variants_from_a_trimmed_reverse_read_use_the_right_base():
    """Trimming is applied after orientation, so the window is mirrored.

    Indexing the untrimmed read with a trimmed offset reports whichever base
    happens to sit there, which on a reverse-strand read is neither the right
    base nor the right position.
    """
    import random

    from slothgene.io.fasta import Read
    from slothgene.seq import coords
    from slothgene.seq.record import Record
    from slothgene.align.reads import align_read, variants_from_reads

    random.seed(11)
    reference = "".join(random.choice("ACGT") for _ in range(900))
    record = Record.from_string(reference, name="ref", circular=True)

    at = 400                                    # a substitution the read sees
    was = reference[at]
    now = {"A": "C", "C": "A", "G": "T", "T": "G"}[was]
    insert = reference[300:600]
    insert = insert[: at - 300] + now + insert[at - 300 + 1 :]

    # Junk at both ends, so Mott trimming has something to remove, and the
    # whole read reverse-complemented so the trim window has to be mirrored.
    junk = "".join(random.choice("ACGT") for _ in range(40))
    oriented = junk + insert + junk[:25]
    read = Read(
        name="r", sequence=coords.reverse_complement(oriented),
        quality=[40] * len(oriented),
        annotations={"trim": (25, 25 + len(insert))},
    )
    alignment = align_read(read, reference)
    assert alignment.placed and alignment.strand < 0

    called = variants_from_reads([alignment], record)
    assert [(v.position, v.ref, v.alt) for v in called] == [(at + 1, was, now)]


@pytest.mark.parametrize("inserted, effect, text", [
    ("A", "frameshift", "1 bp"),
    ("AAA", "inframe_insertion", "1 residue"),
    ("AAAAAA", "inframe_insertion", "2 residue"),
])
def test_an_insertion_is_judged_by_its_own_length(inserted, effect, text):
    """How much is inserted and how much reference it covers are different
    numbers: an insertion sits between two bases and covers neither."""
    from slothgene.align.variants import INSERTION, Variant, annotate_consequences
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    sequence = "GGGG" + "ATGAAACCCGGGTTTTAA" + "GGGG"
    record = Record.from_string(sequence, name="t")
    record.features.append(
        Feature.from_span("orf", 4, 22, len(sequence), type="CDS", strand=1))

    called = annotate_consequences(Variant(INSERTION, 10, "", inserted), record)
    assert [c.effect for c in called] == [effect]
    assert text in called[0].description
