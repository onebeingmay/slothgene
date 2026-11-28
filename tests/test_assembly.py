"""Ligation, Gibson and Golden Gate."""
import pytest

from slothgene.assembly.ends import (LEFT, RIGHT, End, Seal, compatible,
                                     left_end, right_end, seal)
from slothgene.assembly.gibson import find_overlap, gibson
from slothgene.assembly.goldengate import check_overhangs, golden_gate
from slothgene.assembly.ligation import Part, ligate
from slothgene.enzymes.digest import digest
from slothgene.seq.dseq import Dseq


@pytest.fixture
def cut_plasmid(plasmid):
    """REFERENCE opened with AgeI and NheI: a vector and its 1,061 bp insert."""
    fragments = sorted(digest(plasmid, ["AgeI", "NheI"]).fragments, key=len)
    insert, vector = fragments
    return (
        Part("insert", insert.seq, features=insert.features, origin="NheI"),
        Part("vector", vector.seq, features=vector.features, origin="AgeI"),
    )


# -- ends ------------------------------------------------------------------

def test_compatible_ends_share_a_key(cut_plasmid):
    """Naming overhangs on the top strand makes joinable ends equal."""
    insert, vector = cut_plasmid
    assert vector.right.key == insert.left.key
    assert insert.right.key == vector.left.key
    assert compatible(vector.right, insert.left)


def test_agei_and_nhei_overhangs_are_read_on_the_top_strand(cut_plasmid):
    insert, vector = cut_plasmid
    assert insert.left.key == ("5'", "CCGG")      # AgeI  A^CCGGT
    assert insert.right.key == ("5'", "CTAG")     # NheI  G^CTAGC


def test_incompatible_overhangs_do_not_join(cut_plasmid):
    insert, vector = cut_plasmid
    assert not compatible(vector.right, vector.left)


def test_blunt_joins_only_blunt():
    blunt = End("blunt", "", True, RIGHT)
    sticky = End("5'", "AATT", True, LEFT)
    assert compatible(blunt, End("blunt", "", True, LEFT))
    assert not compatible(blunt, sticky)


def test_phosphate_model_matches_the_bench():
    sticky_r = End("5'", "AATT", True, RIGHT)
    sticky_l = End("5'", "AATT", True, LEFT)
    assert seal(sticky_r, sticky_l) is Seal.SEALED

    dephosphorylated = End("5'", "AATT", False, RIGHT)
    assert seal(dephosphorylated, sticky_l) is Seal.NICKED

    both_off = End("5'", "AATT", False, LEFT)
    assert seal(dephosphorylated, both_off) is Seal.NO_LIGATION


def test_flipping_an_end_reverse_complements_it():
    end = End("5'", "AATG", True, RIGHT)
    assert end.flipped().bases == "CATT"
    assert end.flipped().side == LEFT


# -- ligation --------------------------------------------------------------

def test_directional_cloning_gives_one_circle(cut_plasmid, plasmid):
    insert, vector = cut_plasmid
    result = ligate([vector, insert])
    assert len(result.circular) == 1
    product = result.circular[0]
    assert len(product) == len(plasmid)
    assert product.transforms


def test_directional_cloning_reconstructs_the_original(cut_plasmid, plasmid):
    """Cutting then religating must return the plasmid you started with."""
    insert, vector = cut_plasmid
    product = ligate([vector, insert]).circular[0]
    doubled = plasmid.sequence + plasmid.sequence
    assert product.seq.watson in doubled


def test_both_junctions_regenerate_their_sites(cut_plasmid):
    insert, vector = cut_plasmid
    product = ligate([vector, insert]).circular[0]
    regenerated = {site for j in product.junctions for site in j.regenerated}
    assert {"AgeI", "NheI"} <= regenerated


def test_a_two_enzyme_vector_cannot_self_ligate(cut_plasmid):
    """The point of directional cloning: no empty-vector background."""
    insert, vector = cut_plasmid
    assert not ligate([vector]).circular


def test_single_enzyme_vector_does_self_ligate(plasmid):
    fragments = digest(plasmid, ["XbaI"]).fragments
    part = Part("linear", fragments[0].seq, origin="XbaI")
    assert ligate([part]).circular


def test_dephosphorylated_vector_is_rescued_by_the_insert(cut_plasmid):
    insert, vector = cut_plasmid
    treated = Part("vector", vector.seq, phosphate_5=False, origin="AgeI")
    product = ligate([treated, insert]).circular[0]
    assert all(j.seal is Seal.NICKED for j in product.junctions)
    assert product.transforms, "a nicked circle still transforms"


def test_dephosphorylated_vector_cannot_self_ligate(plasmid):
    fragments = digest(plasmid, ["XbaI"]).fragments
    treated = Part("v", fragments[0].seq, phosphate_5=False, origin="XbaI")
    products = ligate([treated]).circular
    assert all(not p.transforms for p in products)


def test_raw_pcr_product_will_not_blunt_ligate():
    """5'-OH ends are why a PCR product needs kinase treatment first."""
    blunt = Dseq.from_string("ACGT" * 30)
    part = Part("amplicon", blunt, phosphate_5=False)
    for product in ligate([part]).circular:
        assert not product.transforms


def test_same_enzyme_cloning_allows_both_orientations(plasmid):
    """One enzyme both ends means the insert can go in either way round."""
    fragments = sorted(digest(plasmid, ["SacI"]).fragments, key=len)
    parts = [Part(f"f{i}", f.seq, origin="SacI") for i, f in enumerate(fragments[:2])]
    orientations = {
        tuple(s for _, s in p.parts) for p in ligate(parts).circular
    }
    assert len(orientations) >= 2


# -- Gibson ----------------------------------------------------------------

def _split(sequence, cuts, arm):
    pieces = []
    for i, start in enumerate(cuts):
        stop = cuts[i + 1] + arm if i < len(cuts) - 1 else cuts[0] + arm
        chunk = sequence[start:stop] if i < len(cuts) - 1 \
            else sequence[start:] + sequence[:stop]
        pieces.append(Part(f"frag{i + 1}", Dseq.from_string(chunk)))
    return pieces


def test_find_overlap_measures_terminal_homology():
    assert find_overlap("AAAAGATTACA", "GATTACATTTT", min_homology=5) == 7
    assert find_overlap("AAAACCCC", "GGGGTTTT", min_homology=4) == 0


def test_three_piece_gibson_reconstructs_the_plasmid(plasmid):
    pieces = _split(plasmid.sequence, [1500, 5000, 8500], 30)
    result = gibson(pieces, min_homology=25)
    assert len(result.circular) == 1
    assert len(result.circular[0]) == len(plasmid)
    assert not result.risks


def test_gibson_reports_every_junction(plasmid):
    pieces = _split(plasmid.sequence, [1500, 5000, 8500], 30)
    result = gibson(pieces, min_homology=25)
    assert len(result.overlaps) == 3
    assert all(o.length == 30 for o in result.overlaps)
    assert all(o.tm > 40 for o in result.overlaps)


def test_gibson_flags_arms_inside_a_repeat(plasmid):
    """Arms placed in the seven tandem tet operators are ambiguous."""
    pieces = _split(plasmid.sequence, [0, 3500, 7000], 30)
    result = gibson(pieces, min_homology=25)
    assert result.risks
    assert any(r.kind == "repeat" for r in result.risks)
    assert not result.unambiguous


def test_gibson_does_not_flag_the_intended_junction(plasmid):
    """Every arm necessarily appears at its partner's end; that is not a risk."""
    pieces = _split(plasmid.sequence, [1500, 5000, 8500], 30)
    assert gibson(pieces, min_homology=25).risks == []


def test_gibson_fails_loudly_when_arms_are_too_short(plasmid):
    pieces = _split(plasmid.sequence, [1500, 5000, 8500], 30)
    result = gibson(pieces, min_homology=40)
    assert not result.circular
    assert any("terminal homology" in w for w in result.warnings)


# -- Golden Gate -----------------------------------------------------------

def test_overhang_set_accepts_a_good_design():
    assert check_overhangs(["AATG", "GCTT", "CGCT", "TACA"]).ok


def test_overhang_set_rejects_duplicates():
    report = check_overhangs(["AATG", "AATG", "CGCT"])
    assert not report.ok and report.duplicates == ["AATG"]


def test_overhang_set_rejects_palindromes():
    """A palindromic overhang ligates to itself."""
    report = check_overhangs(["AATT", "GCTT"])
    assert not report.ok and "AATT" in report.palindromic


def test_overhang_set_rejects_complementary_pairs():
    report = check_overhangs(["AATG", "CATT"])
    assert not report.ok and report.complementary


def test_golden_gate_rejects_a_non_type_iis_enzyme(plasmid):
    with pytest.raises(ValueError):
        golden_gate([plasmid], "EcoRI")


def test_golden_gate_flags_internal_sites(plasmid):
    """REFERENCE carries five BsaI sites, so BsaI assembly cannot work."""
    result = golden_gate([plasmid], "BsaI")
    assert result.internal_sites
    assert result.internal_sites[plasmid.name] == [565, 2077, 3741, 7082, 8771]
    assert not result.clean


def test_golden_gate_discards_products_that_keep_a_site(plasmid):
    """A product still carrying a site would be recut, so it cannot accumulate."""
    result = golden_gate([plasmid], "BsaI")
    assert any("recut" in w for w in result.warnings)
    for product in result.circular:
        from slothgene.enzymes.enzyme import find_sites, get
        assert not find_sites(get("BsaI"), product.seq.watson, circular=True)
