"""End-to-end coverage that runs on the two public Addgene plasmids.

Most of this project was developed against unpublished constructs that are not
distributed, so this module exists to keep a fresh clone honestly tested: it
exercises every subsystem using only the files in ``examples/``.
"""
import pytest

from slothgene.align.circular import align_circular, detect_placement
from slothgene.align.reads import align_read, coverage
from slothgene.align.track import build_track
from slothgene.align.variants import call_variants, summarise
from slothgene.annotate.db import FeatureDB
from slothgene.annotate.harvest import harvest_paths
from slothgene.annotate.matcher import annotate
from slothgene.assembly.gibson import gibson
from slothgene.assembly.goldengate import check_overhangs
from slothgene.assembly.ligation import Part, ligate
from slothgene.design.pcr import find_binding_sites, pcr
from slothgene.design.primer import pick_primers
from slothgene.enzymes.digest import digest
from slothgene.enzymes.enzyme import find_sites, get
from slothgene.io import genbank, registry
from slothgene.io.fasta import Read
from slothgene.seq.coords import reverse_complement as rc
from slothgene.seq.dseq import Dseq
from .conftest import ADDGENE_83481, ADDGENE_188777


# -- file I/O --------------------------------------------------------------

def test_both_examples_parse(addgene_83481, addgene_188777):
    assert len(addgene_83481) == 11684 and addgene_83481.circular
    assert len(addgene_188777) == 15713 and addgene_188777.circular
    assert len(addgene_83481.features) == 36
    assert len(addgene_188777.features) == 32


def test_examples_carry_stored_primers(addgene_83481, addgene_188777):
    assert len(addgene_83481.primers) == 11
    assert len(addgene_188777.primers) == 16


def test_addgene_downloads_carry_no_methylation_flags(addgene_83481, addgene_188777):
    """The `.dna` flag byte records which methylases the DNA saw.

    A plasmid prepared in a lab carries dam/dcm; a sequence downloaded from a
    repository has not been through a strain at all, so these read false —
    and the digest engine is right not to block anything on them.
    """
    for record in (addgene_83481, addgene_188777):
        assert record.annotations["dam"] is False
        assert record.annotations["dcm"] is False
        assert record.annotations["double_stranded"] is True


def test_multi_segment_features_survive(addgene_83481):
    names = {f.name for f in addgene_83481.features if f.is_multi_segment}
    assert {"rtTA-Advanced", "AmpR"} <= names


def test_genbank_roundtrip(addgene_188777, tmp_path):
    back = genbank.read(genbank.write(addgene_188777, tmp_path / "rt.gb"))
    assert back.sequence == addgene_188777.sequence
    assert back.circular
    assert len(back.features) == len(addgene_188777.features)


def test_translations_match_the_stored_qualifier(addgene_188777):
    """Where the annotation is self-consistent, our translation must agree.

    Features whose stored peptide does not match their own span are skipped:
    this file's `AmpR` is 861 nt (287 codons) but carries a 288-residue
    translation, and `dCas9` is 4,104 nt against a 1,372-residue peptide.
    Those are upstream annotation quirks, not something this project should
    reproduce. Three features here are self-consistent, and all three must
    translate exactly.
    """
    checked = 0
    for feature in addgene_188777.features:
        stored = feature.qualifiers.get("translation")
        if not isinstance(stored, str) or len(stored) <= 20:
            continue
        if len(stored) * 3 not in (len(feature), len(feature) - 3):
            continue
        assert feature.translation(addgene_188777.sequence).rstrip("*") == stored
        checked += 1
    assert checked >= 3


# -- origin handling -------------------------------------------------------

def test_rotation_preserves_everything(addgene_83481):
    rotated = addgene_83481.rotated(5000)
    assert len(rotated) == len(addgene_83481)
    assert len(rotated.features) == len(addgene_83481.features)
    assert rotated.rotated(-5000).sequence == addgene_83481.sequence


def test_rotation_creates_a_wrapping_feature(addgene_83481):
    """Re-origining inside a feature must leave it spanning position 1."""
    target = max(addgene_83481.features, key=len)
    rotated = addgene_83481.rotated(target.start + len(target) // 2)
    assert any(f.wraps for f in rotated.features)
    wrapped = next(f for f in rotated.features if f.wraps)
    assert len(wrapped) == len(rotated.find_feature(wrapped.name))


def test_digest_is_invariant_to_the_origin(addgene_83481):
    baseline = sorted(digest(addgene_83481, ["BsaI", "SacI"]).lengths)
    for offset in (1, 2500, 9000, len(addgene_83481) - 1):
        rotated = addgene_83481.rotated(offset)
        assert sorted(digest(rotated, ["BsaI", "SacI"]).lengths) == baseline


# -- digestion -------------------------------------------------------------

@pytest.mark.parametrize("name,expected", [
    ("BamHI", [4821]), ("XbaI", [5800]), ("NheI", [537]),
    ("BsaI", [4925, 7271, 8605, 10206]),
])
def test_known_sites_83481(addgene_83481, name, expected):
    found = sorted(s.site_start + 1 for s in find_sites(get(name), addgene_83481.sequence))
    assert found == expected


@pytest.mark.parametrize("name,expected", [
    ("EcoRI", [4693, 6548]), ("AgeI", [871, 5448]), ("NheI", [13242]),
])
def test_known_sites_188777(addgene_188777, name, expected):
    found = sorted(
        s.site_start + 1 for s in find_sites(get(name), addgene_188777.sequence))
    assert found == expected


def test_single_cutter_linearises(addgene_83481):
    result = digest(addgene_83481, ["BamHI"])
    assert len(result.fragments) == 1
    assert not result.fragments[0].is_circular
    assert len(result.fragments[0]) == len(addgene_83481)


def test_fragment_lengths_sum_to_the_plasmid(addgene_188777):
    result = digest(addgene_188777, ["EcoRI", "AgeI"])
    assert sum(result.lengths) == len(addgene_188777)


def test_methylation_blocks_bcli_on_a_dam_plus_prep(addgene_83481):
    """BclI's site always contains GATC, so dam+ DNA never cuts."""
    dam_plus = addgene_83481.copy()
    dam_plus.annotations["dam"] = True
    blocked = digest(dam_plus, ["BclI"])
    assert len(blocked.sites) == 0 and len(blocked.blocked) == 7
    assert blocked.fragments[0].is_circular

    dam_minus = addgene_83481.copy()
    dam_minus.annotations["dam"] = False
    assert len(digest(dam_minus, ["BclI"]).fragments) == 7


# -- PCR and primers -------------------------------------------------------

def test_stored_primers_bind_their_plasmid(addgene_188777):
    unbound = [
        p.name for p in addgene_188777.primers
        if not find_binding_sites(p, addgene_188777.sequence)
    ]
    assert not unbound


def test_amplicon_is_exact(addgene_83481):
    sequence = addgene_83481.sequence
    result = pcr(addgene_83481, sequence[1000:1024], rc(sequence[2000:2024]))
    assert len(result.products) == 1
    assert result.products[0].sequence == sequence[1000:2024]


def test_tailed_primer_keeps_its_tail(addgene_83481):
    """The tail is reported; its exact boundary depends on the template.

    The search tolerates one internal mismatch, so if the template happens to
    agree with the tail's last bases the annealed region legitimately reaches
    a little further than the nominal 24. What matters is that the tail is
    recognised as unannealed rather than silently counted as template.
    """
    tail = "GCTAGCGCCACCATGGCTAG"
    sequence = addgene_83481.sequence
    site = find_binding_sites(tail + sequence[1000:1024], sequence)[0]
    assert site.annealed >= 24
    assert tail.startswith(site.tail) and len(site.tail) >= 15


def test_designed_primers_amplify_their_target(addgene_83481):
    pairs = pick_primers(addgene_83481, 1000, 1600, product_range=(650, 1200), n=3)
    assert pairs
    verified = pcr(addgene_83481, pairs[0].forward.as_primer(),
                   pairs[0].reverse.as_primer())
    assert len(verified.products) == 1
    assert len(verified.products[0]) == pairs[0].product_size


# -- assembly --------------------------------------------------------------

def test_cut_and_religate_restores_the_plasmid(addgene_188777):
    fragments = digest(addgene_188777, ["EcoRI", "AgeI"]).fragments
    parts = [Part(f"f{i}", f.seq, origin="EcoRI") for i, f in enumerate(fragments)]
    circular = ligate(parts).circular
    assert any(len(p) == len(addgene_188777) for p in circular)


def test_gibson_reassembles_a_split_plasmid(addgene_83481):
    sequence, arm = addgene_83481.sequence, 30
    cuts = [1000, 5000, 9000]
    pieces = []
    for i, start in enumerate(cuts):
        stop = cuts[i + 1] + arm if i < len(cuts) - 1 else cuts[0] + arm
        chunk = sequence[start:stop] if i < len(cuts) - 1 \
            else sequence[start:] + sequence[:stop]
        pieces.append(Part(f"frag{i + 1}", Dseq.from_string(chunk)))
    result = gibson(pieces, min_homology=25)
    assert len(result.circular) == 1
    assert len(result.circular[0]) == len(addgene_83481)


def test_overhang_checks():
    assert check_overhangs(["AATG", "GCTT", "CGCT"]).ok
    assert not check_overhangs(["AATG", "AATG"]).ok
    assert not check_overhangs(["AATT"]).ok            # palindromic


# -- annotation ------------------------------------------------------------

def test_harvest_then_reannotate_across_the_two_plasmids(tmp_path):
    """Learn from one plasmid, recognise the shared backbone in the other."""
    db = FeatureDB(tmp_path / "features.sqlite")
    harvest_paths(db, [ADDGENE_83481])
    db.consolidate()
    assert db.stats()["total"] > 15

    other = registry.read(ADDGENE_188777)
    found = annotate(other, db)
    names = {f.name for f in found}
    assert "AmpR" in names
    truth = {f.name for f in other.features}
    assert len(names & truth) >= 8


def test_annotation_finds_repeats_everywhere(addgene_83481, tmp_path):
    db = FeatureDB(tmp_path / "f.sqlite")
    harvest_paths(db, [ADDGENE_83481])
    found = annotate(addgene_83481, db)
    operators = [f for f in found if f.name == "tet operator"]
    original = [f for f in addgene_83481.features if f.name == "tet operator"]
    assert len(operators) == len(original)


# -- alignment -------------------------------------------------------------

def test_rotated_reverse_complemented_assembly_aligns(addgene_83481):
    """The real-world case: an assembly starts anywhere, on either strand."""
    sequence = addgene_83481.sequence
    query = rc(sequence[7000:] + sequence[:7000])
    placement = detect_placement(sequence, query)
    assert placement.confident and placement.strand == -1

    result = align_circular(sequence, query)
    assert result.aligned and result.edit_distance == 0
    assert result.identity == 1.0


def test_injected_variants_are_recovered(addgene_83481):
    sequence = addgene_83481.sequence
    mutated = list(sequence)
    mutated[3000] = "A" if mutated[3000] != "A" else "C"
    mutated[6000] = "G" if mutated[6000] != "G" else "T"
    query = "".join(mutated)
    result = align_circular(sequence, query)
    variants = call_variants(result, reference_record=addgene_83481)
    positions = {v.position for v in variants}
    assert positions == {3001, 6001}


def test_a_deletion_is_called_and_summarised(addgene_83481):
    sequence = addgene_83481.sequence
    query = sequence[:4000] + sequence[4030:]          # drop 30 bases
    result = align_circular(sequence, query)
    variants = call_variants(result, reference_record=addgene_83481)
    verdict = summarise(result, variants, reference_record=addgene_83481)
    assert verdict.status in ("minor", "structural")
    assert sum(len(v.ref) for v in variants if v.kind == "deletion") == 30


def test_a_different_plasmid_on_the_same_backbone_is_refused(
        addgene_83481, addgene_188777):
    """Both are pCW lentiviral vectors, so they share real backbone homology.

    Measured, that reaches 33% of anchors at a consistent offset -- enough to
    look convincing on raw counts, which is exactly why support is judged as a
    fraction. A sequencing result is not "this plasmid" just because it shares
    an origin and a resistance marker.
    """
    placement = detect_placement(addgene_83481.sequence, addgene_188777.sequence)
    assert not placement.confident
    assert "not the same construct" in placement.note


def test_a_clean_sub_fragment_is_still_accepted(addgene_83481):
    """The flip side: a real piece of the plasmid must not be refused."""
    piece = addgene_83481.sequence[3000:7000]
    assert detect_placement(addgene_83481.sequence, piece).confident


def test_reads_place_and_report_coverage(addgene_83481):
    sequence = addgene_83481.sequence
    reads = [Read("a", sequence[0:4000]), Read("b", sequence[4000:8000])]
    alignments = [align_read(r, sequence, trim=False) for r in reads]
    assert all(a.placed for a in alignments)
    report = coverage(alignments, addgene_83481)
    assert report.uncovered_bp == len(addgene_83481) - 8000
    assert report.gaps


def test_read_track_projects_onto_the_reference(addgene_83481):
    sequence = addgene_83481.sequence
    read = Read("r", sequence[2000:2600])
    track = build_track(align_read(read, sequence, trim=False), sequence)
    assert track.bases == sequence[2000:2600]
    assert not track.mismatches
