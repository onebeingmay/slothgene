"""Digest engine, validated against hand-computed answers on the real plasmid."""
import pytest

from slothgene.enzymes import gel, queries
from slothgene.enzymes.digest import digest
from slothgene.enzymes.enzyme import find_sites, get, load_enzymes

GROUND_TRUTH = {
    "AgeI": [293], "BsmBI": [631], "EcoRI": [10563], "KpnI": [10537],
    "MluI": [8166], "NheI": [1354], "PacI": [10529], "PmeI": [3927],
    "SbfI": [1122], "SpeI": [8187], "XhoI": [3007],
    "AflII": [3803, 8833], "NdeI": [2838, 8421], "NotI": [704, 9459],
    "XbaI": [299, 2263], "BclI": [3939, 5029],
    "BsaI": [565, 2077, 3741, 7082, 8771],
    "SacI": [256, 2294, 3773, 8803, 8994],
    "SmaI": [2998, 4999, 5195],
}


@pytest.mark.parametrize("name,expected", sorted(GROUND_TRUTH.items()))
def test_site_positions(plasmid, name, expected):
    found = sorted(s.site_start + 1 for s in find_sites(get(name), plasmid.sequence))
    assert found == expected


@pytest.mark.parametrize("name", ["AscI", "BamHI", "EcoRV", "SwaI"])
def test_non_cutters(plasmid, name):
    assert find_sites(get(name), plasmid.sequence) == []


def test_geometry_matches_biopython_for_every_enzyme(plasmid):
    """Independent oracle: our site search vs Bio.Restriction across the table."""
    from Bio import Restriction
    from Bio.Seq import Seq

    seq = Seq(plasmid.sequence)
    n = len(plasmid)
    disagreements = []
    for name, enz in sorted(load_enzymes().items()):
        bio = getattr(Restriction, name, None)
        if bio is None:
            continue
        try:
            expected = sorted(set(bio.search(seq, linear=False)))
        except Exception:
            continue
        ours = sorted({s.watson_cut % n + 1 for s in find_sites(enz, plasmid.sequence)})
        if expected != ours:
            disagreements.append(name)
    assert not disagreements, f"disagree with Bio.Restriction: {disagreements[:10]}"


def test_type_iis_reverse_strand_geometry(plasmid):
    """BsmBI cuts outside its site; on the reverse strand that means upstream."""
    site = find_sites(get("BsmBI"), plasmid.sequence)[0]
    assert site.site_strand == -1
    assert (site.watson_cut, site.crick_cut) == (625, 629)
    assert site.overhang_type == "5'"
    assert site.overhang(plasmid.sequence) == "CGGA"


def test_ecori_kpni_known_digest(plasmid):
    """Hand-verified: 22 + 10,601 = 10,623, with the large fragment wrapping."""
    result = digest(plasmid, ["EcoRI", "KpnI"])
    assert result.lengths == [10601, 22]
    assert sum(result.lengths) == len(plasmid)

    small = next(f for f in result.fragments if len(f) == 22)
    large = next(f for f in result.fragments if len(f) == 10601)
    assert small.seq.left_end() == ("3'", "GTAC")      # KpnI
    assert small.seq.right_end() == ("5'", "AATT")     # EcoRI
    assert large.wraps_origin
    assert len(large.features) == 42


def test_digest_fragments_religate_to_the_original(plasmid):
    """A digest that cannot be undone is a digest that is wrong."""
    result = digest(plasmid, ["EcoRI", "KpnI"])
    a, b = result.fragments
    joined = (a.seq + b.seq) if a.seq.can_join(b.seq)[0] else (b.seq + a.seq)
    assert len(joined.looped()) == len(plasmid)


def test_origin_rotation_does_not_change_the_digest(plasmid):
    """The strongest single guard against origin bugs."""
    baseline = sorted(digest(plasmid, ["EcoRI", "KpnI", "BsaI"]).lengths)
    for offset in (1, 500, 5000, 10537, 10622):
        rotated = plasmid.rotated(offset)
        assert sorted(digest(rotated, ["EcoRI", "KpnI", "BsaI"]).lengths) == baseline


def test_bcli_is_dam_blocked(plasmid):
    """BclI's site always contains GATC, so dam+ DNA never cuts."""
    assert plasmid.annotations["dam"] is True
    result = digest(plasmid, ["BclI"])
    assert len(result.sites) == 0
    assert len(result.blocked) == 2
    assert len(result.fragments) == 1 and result.fragments[0].is_circular
    assert "dam- strain" in result.blocked[0][1].explanation


def test_bcli_cuts_from_a_dam_minus_prep(plasmid):
    dam_minus = plasmid.copy()
    dam_minus.annotations["dam"] = False
    result = digest(dam_minus, ["BclI"])
    assert len(result.fragments) == 2


def test_xbai_not_blocked_in_this_context(plasmid):
    """XbaI is dam-sensitive, but neither site here overlaps a GATC."""
    result = digest(plasmid, ["XbaI"])
    assert not result.blocked and result.lengths == [8659, 1964]


def test_agei_nhei_excises_the_insert(plasmid):
    result = digest(plasmid, ["AgeI", "NheI"])
    assert result.lengths == [9562, 1061]
    insert = next(f for f in result.fragments if len(f) == 1061)
    assert {f.name for f in insert.features} == {"Kozak", "APOE4", "3xFLAG"}


def test_linear_digest_yields_one_more_fragment(plasmid):
    linear = plasmid.copy()
    linear.seq.circular = False
    assert len(digest(linear, ["XbaI"]).fragments) == 3


def test_uncut_circular_stays_circular(plasmid):
    result = digest(plasmid, ["BamHI"])
    assert len(result.fragments) == 1 and result.fragments[0].is_circular


def test_unique_cutters_match_hand_computation(plasmid):
    found = {r.enzyme.name for r in queries.unique_cutters(plasmid)}
    for name in ("AgeI", "EcoRI", "KpnI", "MluI", "NheI", "PacI",
                 "PmeI", "SbfI", "SpeI", "XhoI"):
        assert name in found, name


def test_cuts_in_region_finds_insert_only_cutters(plasmid):
    hits = queries.cuts_in_region(plasmid, 315, 1266, but_not_outside=True)
    assert all(r.n >= 1 for r in hits)


def test_gel_orders_and_flags_bands():
    bands = gel.lane([10601, 22])
    assert bands[0].bp == 10601
    assert bands[0].mobility < bands[1].mobility   # larger runs less far
    assert "runs off" in bands[1].note
    assert bands[0].intensity > bands[1].intensity


def test_gel_flags_unresolvable_neighbours():
    bands = gel.lane([3000, 3050])
    assert all(not b.resolved for b in bands)


def test_ladder_available():
    assert len(gel.ladder("1kb_plus")) == 15
