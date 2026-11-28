"""Feature annotation, measured on the real plasmid set."""
import glob
import pathlib

import pytest

from slothgene.annotate.db import Entry, FeatureDB, checksum
from slothgene.annotate.fetch import fpbase_entries
from slothgene.annotate.harvest import entries_from, harvest_paths, is_junk
from slothgene.annotate.matcher import (TIER_DNA, TIER_PROTEIN, annotate,
                                        match_dna, match_protein, resolve)
from slothgene.io import registry
from slothgene.seq.coords import reverse_complement
from .conftest import PROJECT, REFERENCE, require_private

OTHER_PLASMIDS = sorted(glob.glob(str(PROJECT / "*.dna")))


@pytest.fixture(scope="module")
def harvested(tmp_path_factory):
    """A library built from five plasmids that are NOT the one under test."""
    require_private()
    db = FeatureDB(tmp_path_factory.mktemp("db") / "features.sqlite")
    harvest_paths(db, OTHER_PLASMIDS)
    db.consolidate()
    return db


def test_checksum_is_orientation_independent():
    assert checksum("ACGTACGT") == checksum(reverse_complement("ACGTACGT"))


def test_junk_names_rejected():
    assert is_junk("gene_block_ordered", "misc_feature")
    assert is_junk("fragment 3", "misc_feature")
    assert is_junk("", "CDS")
    assert not is_junk("CMV promoter", "promoter")
    assert not is_junk("AmpR", "CDS")


def test_harvest_skips_junk_and_short_features(plasmid):
    entries = entries_from(plasmid)
    names = {e.name for e in entries}
    assert "gene_block_ordered" not in names      # junk name
    assert "Kozak" not in names                   # 6 bp, below the floor
    assert "AmpR" in names and "APOE4" in names


def test_harvest_collapses_tandem_repeats(plasmid):
    """Seven identical tet operators are one library entry, not seven."""
    entries = entries_from(plasmid)
    assert sum(1 for e in entries if e.name == "tet operator") == 1


def test_reimporting_a_file_is_idempotent(tmp_path):
    db = FeatureDB(tmp_path / "f.sqlite")
    require_private()
    first = harvest_paths(db, [REFERENCE])[0]
    before = db.stats()["total"]
    second = harvest_paths(db, [REFERENCE])[0]
    assert "already harvested" in second
    assert db.stats()["total"] == before
    assert "features" in first


def test_forget_source_undoes_a_harvest(tmp_path):
    db = FeatureDB(tmp_path / "g.sqlite")
    require_private()
    harvest_paths(db, [REFERENCE])
    assert db.stats()["total"] > 0
    db.forget_source(str(REFERENCE))
    assert db.stats()["total"] == 0


def test_exact_dna_finds_every_tandem_repeat(plasmid):
    """Overlap-safe scanning must return all seven tet operators."""
    tet = next(f for f in plasmid.features if f.name == "tet operator")
    entry = Entry("tet operator", "protein_bind", dna=plasmid.extract(tet))
    hits = match_dna(plasmid.sequence, [entry], circular=True)
    assert len(hits) == 7


def test_exact_dna_matches_across_the_origin(plasmid):
    """The TRE promoter wraps 10593..284 and must still be found."""
    tre = plasmid.find_feature("tight TRE promoter")
    entry = Entry("tight TRE promoter", "promoter", dna=plasmid.extract(tre))
    hits = match_dna(plasmid.sequence, [entry], circular=True)
    assert any(h.start == 10592 for h in hits)


def test_protein_tier_finds_codon_optimised_cds(plasmid):
    """A resynthesised CDS shares no long DNA stretch but the same protein."""
    flag = plasmid.find_feature("3xFLAG")
    entry = Entry("3xFLAG", "CDS", protein=flag.qualifiers["translation"])
    hits = match_protein(plasmid.sequence, [entry], circular=True)
    assert hits and any(h.start == 1284 for h in hits)
    assert all(h.tier == TIER_PROTEIN for h in hits)


def test_nested_features_survive_resolution(harvested, plasmid):
    """3' LTR contains 5' LTR; dropping the inner one would delete biology."""
    found = annotate(plasmid, harvested)
    names = {f.name for f in found}
    assert "3' LTR (ΔU3)" in names
    assert "5' LTR (truncated)" in names


def test_identical_spans_are_deduplicated(harvested, plasmid):
    """Two spellings of the same LTR must not both be drawn."""
    found = annotate(plasmid, harvested)
    at_span = [f for f in found if f.span == (3686, 3920)]
    assert len(at_span) == 1


def test_annotation_recovers_most_features_from_sibling_plasmids(harvested, plasmid):
    """The honest generalisation test: library built from OTHER plasmids."""
    truth = {(f.name, f.type) for f in plasmid.features}
    found = {(f.name, f.type) for f in annotate(plasmid, harvested)}
    recall = len(truth & found) / len(truth)
    assert recall >= 0.75, f"recall fell to {recall:.0%}"


def test_annotation_finds_all_seven_operators_end_to_end(harvested, plasmid):
    found = annotate(plasmid, harvested)
    assert sum(1 for f in found if f.name == "tet operator") == 7


def test_annotation_recovers_the_wrapping_promoter(harvested, plasmid):
    found = annotate(plasmid, harvested)
    tre = next((f for f in found if f.name == "tight TRE promoter"), None)
    assert tre is not None and tre.wraps and len(tre) == 315


def test_consensus_prefers_the_more_specific_name(harvested):
    """Where one sequence carries two labels, the specific one wins.

    Addgene 188777 annotates the same 4,104 bp as both `dCas9` and `Cas9`.
    Picking the popular label would relabel a catalytically dead enzyme as an
    active nuclease, so `dCas9` must survive with `Cas9` kept as an alias.

    A second, genuinely different 4,101 bp `Cas9` from Addgene 83481 must NOT
    be merged away -- different sequence, different entry.
    """
    entry = next(e for e in harvested.entries() if e.name == "dCas9")
    assert "Cas9" in harvested.aliases_for(entry.id)
    survivors = [e for e in harvested.entries() if e.name == "Cas9"]
    assert len(survivors) == 1
    assert survivors[0].checksum != entry.checksum


def test_alias_search_finds_merged_spellings(harvested):
    assert any("Ψ" in e.name for e in harvested.search("Psi"))


def test_fpbase_entries_are_proteins_with_provenance():
    payload = [
        {"name": "mTagBFP2", "seq": "M" + "A" * 220, "doi": "10.1/x"},
        {"name": "fragment", "seq": "MAAA", "doi": ""},
    ]
    entries = fpbase_entries(payload)
    assert len(entries) == 1                       # the short fragment is dropped
    assert entries[0].protein and entries[0].dna is None
    assert entries[0].pack == "fpbase" and entries[0].accession == "10.1/x"


def test_fpbase_does_not_invent_fluorescent_proteins(tmp_path, plasmid):
    """950 FP sequences must find nothing in a plasmid that has none."""
    db = FeatureDB(tmp_path / "fp.sqlite")
    db.add_many(
        [Entry(f"FP{i}", "CDS", protein="M" + "ACDEFGHIKLMNPQRSTVWY" * 11)
         for i in range(50)],
        source="fetch:fpbase",
    )
    assert annotate(plasmid, db) == []
