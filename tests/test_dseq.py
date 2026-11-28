"""Dseq overhang algebra, checked against real enzyme geometry."""
import pytest
from slothgene.seq.dseq import Dseq, BLUNT, FIVE_PRIME, THREE_PRIME
from slothgene.seq.coords import reverse_complement as rc


def test_blunt_roundtrip():
    d = Dseq.from_string("GAATTCAAAA")
    assert len(d) == 10
    assert d.left_end() == (BLUNT, "") and d.right_end() == (BLUNT, "")
    assert d.looped().circular


def test_ecori_five_prime_overhangs():
    """A 10 bp circle 'GAATTCAAAA' cut once by EcoRI (G^AATTC)."""
    watson = "AATTCAAAAG"          # starts at the top-strand cut
    crick = "AATTCTTTTG"           # bottom strand, 5'->3'
    d = Dseq(watson, crick, 4)
    assert d.left_end() == (FIVE_PRIME, "AATT")
    assert d.right_end() == (FIVE_PRIME, "AATT")
    assert len(d) == 14            # 10 bp duplex core + two 4 nt overhangs
    circle = d.looped()
    assert circle.circular and len(circle) == 10
    assert circle.watson == "AATTCAAAAG"


def test_psti_three_prime_overhangs():
    """A 10 bp circle 'CTGCAGAAAA' cut once by PstI (CTGCA^G)."""
    watson = "GAAAACTGCA"
    crick = "GTTTTCTGCA"
    d = Dseq(watson, crick, -4)
    assert d.left_end() == (THREE_PRIME, "TGCA")
    assert d.right_end() == (THREE_PRIME, "TGCA")
    assert len(d) == 14
    circle = d.looped()
    assert circle.circular and len(circle) == 10


def test_incompatible_ends_refused():
    five = Dseq("AATTCAAAAG", "AATTCTTTTG", 4)
    three = Dseq("GAAAACTGCA", "GTTTTCTGCA", -4)
    ok, why = five.can_join(three)
    assert not ok and "anneal" in why
    with pytest.raises(ValueError):
        _ = five + three


def test_noncomplementary_overhangs_refused():
    """Type IIS overhangs are not palindromic, so mismatches must be caught."""
    a = Dseq("AGGTxxxxxxxx".replace("x", "A"), "ACCT" + "T" * 8, 4)
    b = Dseq("CCCCAAAAAAAA", "TTTTTTTTGGGG", 4)
    ok, why = a.can_join(b)
    assert not ok and "complementary" in why


def test_ligation_is_associative_in_length():
    a = Dseq("AATTCAAAAG", "AATTCTTTTG", 4)
    joined = a + a
    assert joined.left_end() == (FIVE_PRIME, "AATT")
    assert joined.right_end() == (FIVE_PRIME, "AATT")
    assert len(joined) == 24       # two 10 bp units plus the flanking overhangs
    assert len(joined.looped()) == 20


def test_reverse_complement_preserves_end_types():
    d = Dseq("AATTCAAAAG", "AATTCTTTTG", 4)
    r = d.rc()
    assert r.left_end()[0] == FIVE_PRIME and r.right_end()[0] == FIVE_PRIME
    assert r.rc() == d


def test_circular_rotation_preserves_length():
    c = Dseq.from_string("GAATTCAAAA", circular=True)
    assert c.rotated(3).watson == "TTCAAAAGAA"
    assert len(c.rotated(3)) == 10
    assert c.rotated(3).rotated(7).watson == c.watson


def test_full_pads_single_stranded_regions():
    d = Dseq("AATTCAAAAG", "AATTCTTTTG", 4)
    assert len(d.full()) == len(d) == 14


def test_a_span_counted_past_the_end_still_wraps():
    """A primer binding across the origin reports an end beyond the molecule;
    read raw, the span looks as though it does not wrap at all."""
    from slothgene.seq.feature import Feature

    past = Feature.from_span("spanner", 9990, 10010, 10000, type="primer_bind")
    wrapped = Feature.from_span("spanner", 9990, 10, 10000, type="primer_bind")
    assert past.span == wrapped.span == (9990, 10)
    assert past.wraps is wrapped.wraps is True
    assert len(past) == len(wrapped) == 20
