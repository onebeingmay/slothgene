"""Sequencing alignment, measured against twelve real sequenced clones.

The example data contains three rounds of whole-plasmid sequencing with known
outcomes: one round where every clone is perfect, one where three of four
clones collapsed to a quarter of the plasmid, and one clone that is a single
base short. That makes it an unusually honest regression set -- the tool has
to report success AND the two different ways these clones failed.
"""
import glob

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
from .conftest import CLONING

RUNS = {
    "QP8QGB": "pCW_dCas9_blast",
    "RKX847": "pCW_dCas9_BFP",
    "WTD2KX": "pCW_dCas9_BFP",
}


def _assembly(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()


def _clones(run):
    return sorted(glob.glob(str(CLONING / f"{run}_results" / "*fasta-files" / "*.fasta")))


@pytest.fixture(scope="module")
def references():
    return {
        name: registry.read(CLONING / f"{name}.dna")
        for name in set(RUNS.values())
    }


# -- rotation and strand ---------------------------------------------------

def test_unique_anchors_exclude_repeats(tlcv2):
    """Anchors must skip the seven tet operators, or they vote for nonsense."""
    anchors = unique_anchors(tlcv2.sequence, k=16)
    assert 0.85 < len(anchors) / len(tlcv2) < 1.0
    tet = next(f for f in tlcv2.features if f.name == "tet operator")
    repeat = tlcv2.extract(tet)[:16]
    assert repeat not in anchors


def test_placement_recovers_rotation_and_strand(references):
    record = references["pCW_dCas9_BFP"]
    query = _assembly(_clones("RKX847")[0])
    placement = detect_placement(record.sequence, query)
    assert placement.confident
    assert placement.strand == -1 and placement.offset == 8431


def test_placement_is_invariant_to_how_the_query_was_rotated(references):
    record = references["pCW_dCas9_BFP"]
    query = _assembly(_clones("RKX847")[0])
    for shift in (0, 137, 6000, len(query) - 1):
        rotated = query[shift:] + query[:shift]
        result = align_circular(record.sequence, rotated)
        assert result.aligned and result.edit_distance == 0


def test_unrelated_sequence_is_refused(references, tlcv2):
    """Being told 'this is not your plasmid' beats a 24% alignment."""
    record = references["pCW_dCas9_BFP"]
    placement = detect_placement(record.sequence, tlcv2.sequence)
    assert not placement.confident


# -- the twelve clones -----------------------------------------------------

@pytest.mark.parametrize("run,clone", [
    ("QP8QGB", 2), ("QP8QGB", 3), ("QP8QGB", 4),
    ("RKX847", 1), ("RKX847", 2), ("RKX847", 3), ("RKX847", 4),
])
def test_good_clones_are_perfect(references, run, clone):
    """Seven clones that really are correct must report zero differences."""
    record = references[RUNS[run]]
    result = align_circular(record.sequence, _assembly(_clones(run)[clone - 1]))
    assert result.aligned
    assert result.edit_distance == 0
    assert result.identity == 1.0
    verdict = summarise(result, call_variants(result, reference_record=record),
                        reference_record=record)
    assert verdict.status == PERFECT


def test_single_base_deletion_clone(references):
    """QP8QGB clone 1 is one base short of its siblings."""
    record = references["pCW_dCas9_blast"]
    result = align_circular(record.sequence, _assembly(_clones("QP8QGB")[0]))
    variants = call_variants(result, reference_record=record)
    assert len(variants) == 1
    assert variants[0].kind == "deletion" and variants[0].ref == "A"
    assert variants[0].position == 5137


def test_a_non_coding_indel_is_not_called_a_frameshift(references):
    """That deletion lands between features; a frameshift needs a frame."""
    record = references["pCW_dCas9_blast"]
    result = align_circular(record.sequence, _assembly(_clones("QP8QGB")[0]))
    verdict = summarise(result, call_variants(result, reference_record=record),
                        reference_record=record)
    assert verdict.status == MINOR
    assert not any(c.frameshifting for c in verdict.real_clusters)


@pytest.mark.parametrize("clone", [1, 2, 3])
def test_collapsed_clones_are_called_structural(references, clone):
    """Three WTD2KX clones kept only ~2.9 kb of a 12.3 kb plasmid."""
    record = references["pCW_dCas9_BFP"]
    result = align_circular(record.sequence, _assembly(_clones("WTD2KX")[clone - 1]))
    verdict = summarise(result, call_variants(result, reference_record=record),
                        reference_record=record)
    assert verdict.status == STRUCTURAL
    assert verdict.missing_bp > 9000
    assert "not the intended construct" in verdict.headline


def test_clustered_indels_are_one_event_not_three(references):
    """WTD2KX clone 4 has five differences inside 19 bp -- one event."""
    record = references["pCW_dCas9_BFP"]
    result = align_circular(record.sequence, _assembly(_clones("WTD2KX")[3]))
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


def test_consequences_use_spliced_cds_coordinates(tlcv2):
    """A multi-segment CDS must be translated along its joined segments."""
    from slothgene.align.variants import SNV, Variant, annotate_consequences

    ampr = tlcv2.find_feature("AmpR")
    assert len(ampr.segments) > 1
    position = ampr.segments[0].start + 10
    reference_base = tlcv2.sequence[position]
    alt = "A" if reference_base != "A" else "C"
    consequences = annotate_consequences(
        Variant(SNV, position + 1, reference_base, alt), tlcv2
    )
    coding = [c for c in consequences if c.feature == "AmpR"]
    assert coding and coding[0].codon is not None


# -- reads and coverage ----------------------------------------------------

def test_long_pseudotraces_tile_the_plasmid(references):
    """The vendor ships two 6 kb .ab1 traces that together cover 12 kb."""
    record = references["pCW_dCas9_blast"]
    traces = sorted(glob.glob(
        str(CLONING / "QP8QGB_results" / "*ab1-files" / "QP8QGB_1_*.ab1")))
    alignments = [align_read(ab1.read(t), record.sequence) for t in traces]
    assert all(a.placed and a.identity > 0.99 for a in alignments)
    report = coverage(alignments, record)
    assert report.uncovered_bp == 0
    assert not report.uncovered_junctions


def test_read_names_fall_back_to_the_filename():
    trace = next(iter(sorted(glob.glob(
        str(CLONING / "QP8QGB_results" / "*ab1-files" / "*.ab1")))))
    assert not ab1.read(trace).name.startswith("<")


def test_partial_coverage_reports_the_gap(references):
    record = references["pCW_dCas9_blast"]
    traces = sorted(glob.glob(
        str(CLONING / "QP8QGB_results" / "*ab1-files" / "QP8QGB_1_*.ab1")))
    one = [align_read(ab1.read(traces[0]), record.sequence)]
    report = coverage(one, record)
    assert report.uncovered_bp > 5000
    assert report.gaps and report.gaps[0].features
    assert report.uncovered_junctions


def test_uncovered_insert_junction_is_surfaced(references):
    """The classic failure: reads flank the insert but never cross its seam."""
    record = references["pCW_dCas9_blast"]
    sequence = record.sequence
    reads = [Read("seqF", sequence[100:800]), Read("seqR", sequence[5200:5900])]
    report = coverage([align_read(r, sequence) for r in reads], record)
    touching = [
        j for j in report.uncovered_junctions
        if "dCas9" in j.left or "dCas9" in j.right
    ]
    assert touching


def test_read_in_a_repeat_is_reported_as_ambiguous(tlcv2):
    """A read inside the tet operator array genuinely cannot be placed."""
    tet = next(f for f in tlcv2.features if f.name == "tet operator")
    probe = tlcv2.extract(tet)
    result = align_read(Read("tetO", probe * 2), tlcv2.sequence, trim=False)
    assert result.ambiguous_positions or not result.placed


def test_reads_spanning_the_origin_are_placed(tlcv2):
    sequence = tlcv2.sequence
    spanning = sequence[-400:] + sequence[:400]
    result = align_read(Read("origin", spanning), sequence)
    assert result.placed and result.identity > 0.99


def test_reverse_strand_reads_are_placed(tlcv2):
    result = align_read(Read("rev", rc(tlcv2.sequence[2000:2600])), tlcv2.sequence)
    assert result.placed and result.strand == -1


def test_low_quality_differences_are_not_called(tlcv2):
    """Trace noise must not become a confident variant."""
    sequence = tlcv2.sequence
    mutated = list(sequence[1000:1600])
    mutated[300] = "A" if mutated[300] != "A" else "C"
    read = Read("noisy", "".join(mutated), quality=[5] * 600)
    alignment = align_read(read, sequence, trim=False)
    assert not variants_from_reads([alignment], tlcv2)


def test_high_quality_difference_is_called(tlcv2):
    sequence = tlcv2.sequence
    mutated = list(sequence[1000:1600])
    mutated[300] = "A" if mutated[300] != "A" else "C"
    read = Read("clean", "".join(mutated), quality=[40] * 600)
    alignment = align_read(read, sequence, trim=False)
    variants = variants_from_reads([alignment], tlcv2)
    assert len(variants) == 1 and variants[0].position == 1301


# -- read tracks -----------------------------------------------------------

def test_track_projects_a_deletion_as_a_gap_column(references):
    """A gap keeps the columns aligned under the reference."""
    from slothgene.align.track import GAP, build_track

    record = references["pCW_dCas9_blast"]
    trace = CLONING / ("QP8QGB_results/QP8QGB_ab1-files/"
                       "QP8QGB_1_pcw-dCas9_1.2-of-2.ab1")
    track = build_track(align_read(ab1.read(trace), record.sequence),
                        record.sequence)
    gaps = [i for i, base in enumerate(track.bases) if base == GAP]
    assert len(gaps) == 1
    assert track.start + gaps[0] + 1 == 5138          # the known 1 bp deletion
    assert len(track.bases) - len(gaps) == 6006       # every read base placed


def test_track_columns_match_the_reference_span(references):
    from slothgene.align.track import build_track

    record = references["pCW_dCas9_blast"]
    trace = CLONING / ("QP8QGB_results/QP8QGB_ab1-files/"
                       "QP8QGB_1_pcw-dCas9_1.1-of-2.ab1")
    alignment = align_read(ab1.read(trace), record.sequence)
    track = build_track(alignment, record.sequence)
    assert len(track.bases) == alignment.end - alignment.start
    assert track.end == track.start + len(track.bases)


def test_track_records_mismatches_and_insertions(tlcv2):
    """Insertions have no reference column, so they are kept separately."""
    from slothgene.align.track import build_track

    sequence = tlcv2.sequence
    mutated = list(sequence[2000:2300])
    mutated[100] = "A" if mutated[100] != "A" else "C"
    mutated.insert(200, "GGG")
    read = Read("synthetic", "".join(mutated), quality=[40] * len(mutated))
    track = build_track(align_read(read, sequence, trim=False), sequence)
    assert 2100 in track.mismatches               # 0-based reference position
    assert any(v == "GGG" for v in track.insertions.values())


def test_track_marks_reverse_strand_reads(tlcv2):
    from slothgene.align.track import build_track

    probe = rc(tlcv2.sequence[3000:3400])
    track = build_track(
        align_read(Read("rev", probe), tlcv2.sequence, trim=False), tlcv2.sequence)
    assert track.strand == -1
    assert track.bases == tlcv2.sequence[3000:3400]


def test_unplaced_reads_produce_no_track(tlcv2):
    from slothgene.align.track import build_track

    junk = Read("junk", "ACGT" * 60)
    assert build_track(align_read(junk, tlcv2.sequence, trim=False),
                       tlcv2.sequence) is None


def test_overlapping_reads_get_separate_rows(references):
    """Four whole-plasmid assemblies all overlap, so each needs its own row."""
    from slothgene.align.track import build_tracks, pack_rows

    record = references["pCW_dCas9_blast"]
    reads = [
        Read(f"clone{i}", _assembly(path))
        for i, path in enumerate(_clones("QP8QGB"))
    ]
    tracks = build_tracks(
        [align_read(r, record.sequence, trim=False) for r in reads],
        record.sequence,
    )
    assert len(pack_rows(tracks, len(record))) == len(tracks)


def test_abutting_reads_can_share_a_row(references):
    """The two pseudo-traces tile the plasmid, so they need not stack."""
    from slothgene.align.track import build_tracks, pack_rows
    import glob as _glob

    record = references["pCW_dCas9_blast"]
    traces = sorted(_glob.glob(
        str(CLONING / "QP8QGB_results" / "*ab1-files" / "QP8QGB_1_*.ab1")))
    tracks = build_tracks(
        [align_read(ab1.read(t), record.sequence) for t in traces],
        record.sequence,
    )
    assert len(tracks) == 2
    assert all(len(t.bases) > 5000 for t in tracks)


def test_ab1_traces_accept_the_instrument_peak_tag():
    """These vendor files carry PLOC1 only; requiring PLOC2 loses the trace."""
    trace = CLONING / ("QP8QGB_results/QP8QGB_ab1-files/"
                       "QP8QGB_1_pcw-dCas9_1.2-of-2.ab1")
    channels = ab1.traces(trace)
    assert channels is not None
    assert "_peaks" in channels
    assert set("GATC") <= set(channels) - {"_peaks"}
    assert len(channels["_peaks"]) == 6006


def test_trace_channels_follow_the_files_own_dye_order():
    """FWO_ says GATC here; assuming ACGT would mislabel every channel."""
    trace = CLONING / ("QP8QGB_results/QP8QGB_ab1-files/"
                       "QP8QGB_1_pcw-dCas9_1.2-of-2.ab1")
    channels = ab1.traces(trace)
    lengths = {len(v) for k, v in channels.items() if k != "_peaks"}
    assert len(lengths) == 1 and lengths.pop() == 24024
