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
    """A product still carrying a site would be recut, so it cannot accumulate.

    Pieces that keep a site are now dropped as waste before ligation, so a
    plasmid full of internal sites fails to close rather than producing a
    product that is then rejected.
    """
    result = golden_gate([plasmid], "BsaI")
    assert not result.clean
    assert any(("recut" in w or "cannot close" in w) for w in result.warnings)
    for product in result.circular:
        from slothgene.enzymes.enzyme import find_sites, get
        assert not find_sites(get("BsaI"), product.seq.watson, circular=True)



def test_a_standard_golden_gate_reaction_warns_about_nothing():
    """One vector plus one tailed insert is unambiguous, and must read as such.

    Cutting a destination vector releases a stuffer that carries the sites and
    the very same sticky ends; counting those waste ends makes every designed
    overhang look as though two junctions competed for it.
    """
    import random

    from slothgene.enzymes.enzyme import get
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.record import Record

    random.seed(5)
    junk = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    site = get("BsaI").site
    left, right = "AATG", "GCTT"

    # The stuffer carries both sites, pointing outward, so cutting leaves the
    # backbone with the designed overhangs -- a destination vector.
    vector = Record.from_string(
        junk(600) + left + "A" + reverse_complement(site) + junk(200)
        + site + "A" + right + junk(300),
        name="vector", circular=True)
    # A PCR product with Type IIS tails: the caps carry the sites.
    insert = Record.from_string(
        junk(12) + site + "A" + left + junk(400) + right + "A"
        + reverse_complement(site) + junk(12),
        name="insert")

    result = golden_gate([vector, insert], "BsaI")
    assert [p.name for p in result.fragments] == ["vector", "insert"]
    assert len(result.circular) == 1
    assert result.warnings == []


def test_gibson_tries_each_fragment_both_ways_round():
    """A gBlock is as likely to arrive reverse-complemented as not.

    Gibson joins by terminal homology, which does not care which strand the
    fragment was written on, so refusing to turn one over is our limitation
    rather than the chemistry's.
    """
    import random

    from slothgene.assembly.gibson import gibson
    from slothgene.assembly.ligation import Part
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.dseq import Dseq

    random.seed(4)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    arms = [j(30) for _ in range(3)]
    bodies = [j(600), j(500), j(400)]
    pieces = [arms[i] + bodies[i] + arms[(i + 1) % 3] for i in range(3)]
    part = lambda name, s: Part(name=name, seq=Dseq.from_string(s))

    forward = gibson([part(f"p{i}", s) for i, s in enumerate(pieces)])
    flipped = gibson([part("p0", pieces[0]),
                      part("p1", reverse_complement(pieces[1])),
                      part("p2", pieces[2])])

    assert [len(p) for p in forward.products] == [len(p) for p in flipped.products]
    assert flipped.products, "a fragment written backwards still assembles"
    assert dict(flipped.products[0].parts)["p1"] == -1
    assert not flipped.warnings


@pytest.mark.parametrize("enzyme,site", [
    ("EcoRI", "GAATTC"),        # 5' overhang
    ("PstI", "CTGCAG"),         # 3' overhang
    ("SmaI", "CCCGGG"),         # blunt
    ("BsaI", "GGTCTC"),         # Type IIS, cuts outside its site
])
def test_turning_a_sticky_fragment_over_keeps_its_annotation_in_place(
        enzyme, site):
    """Flipping makes Crick the new Watson, and on a sticky end the strands
    are staggered.

    Mapped as though they lined up, every feature slides by the width of the
    overhang -- four bases on most of these, which in a CDS is a frameshift.
    Flipping twice hides it, because the same error is made both ways.
    """
    import random

    from slothgene.assembly.ligation import Part
    from slothgene.enzymes.digest import digest
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    random.seed(3)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    sequence = j(200) + site + j(300) + site + j(200)
    record = Record.from_string(sequence, name="p", circular=True)
    record.features.append(
        Feature.from_span("CDS1", 230, 290, len(sequence), type="CDS"))

    cut = digest(record, [enzyme])
    carrying = next(f for f in cut.fragments
                    if any(x.name == "CDS1" for x in f.features))
    part = Part(name="f", seq=carrying.seq, features=list(carrying.features))
    before = next(x for x in part.features if x.name == "CDS1")
    coding = before.extract(part.seq.watson)

    flipped = part.reverse_complement()
    after = next(x for x in flipped.features if x.name == "CDS1")

    assert after.strand == -before.strand
    assert len(after) == len(before)
    assert after.extract(flipped.seq.watson) == coding
    # and the round trip, which is what made this invisible
    again = next(x for x in flipped.reverse_complement().features
                 if x.name == "CDS1")
    assert again.span == before.span


def test_rotating_keeps_a_joined_feature_joined():
    """A feature drawn as several pieces is not the same as one long box.

    Moving the outer span instead of each piece swallows the gaps, and the
    per-piece colours SnapGene carries go with them.
    """
    from slothgene.seq.feature import Feature, Segment
    from slothgene.seq.record import Record

    sequence = "ACGT" * 250
    record = Record.from_string(sequence, name="p", circular=True)
    record.features.append(Feature(
        name="spliced", type="CDS", strand=1,
        segments=[Segment(100, 200, color="#993366"),
                  Segment(400, 500, color="#cc99b2"),
                  Segment(700, 800, color="#993366")],
    ))
    original = record.features[0]
    assert original.is_multi_segment

    # Offsets that do not push a piece past the origin, so the order of the
    # pieces -- and therefore the reading -- is unchanged.
    for offset in (1, 50, 99):
        turned = record.rotated(offset)
        moved = turned.features[0]
        assert len(moved.segments) == 3, offset
        assert len(moved) == 300, offset
        assert [s.color for s in moved.segments] == [
            s.color for s in original.segments], offset
        assert turned.extract(moved) == record.extract(original), offset

    # Further round, the pieces cross the origin.  Sorting them back into
    # position order there puts whichever exon wrapped at the front, which
    # reads as a different protein; the order they are read in is the one
    # that has to survive.
    for offset in (250, 500, 750):
        turned = record.rotated(offset)
        far = turned.features[0]
        assert len(far) == 300, offset
        # An exon that straddles the origin is held as two pieces, so the
        # count can grow; the colours and the reading may not change.
        assert {s.color for s in far.segments} == {
            s.color for s in original.segments}, offset
        assert turned.extract(far) == record.extract(original), offset


def test_joined_features_survive_every_transform(plasmid):
    """A feature SnapGene draws in several pieces has to stay several pieces.

    Collapsing it to its outer span loses the per-piece colours, and on a
    genuinely spliced feature it would swallow the gaps as well.
    """
    from slothgene.design.pcr import pcr
    from slothgene.enzymes.digest import digest
    from slothgene.seq.coords import reverse_complement

    original = plasmid.find_feature("rtTA-Advanced")
    shape = (len(original.segments), len(original),
             sorted({s.color for s in original.segments}))
    assert shape[0] > 1

    def same(f):
        return (len(f.segments), len(f),
                sorted({s.color for s in f.segments})) == shape

    cut = digest(plasmid, ["PacI"])             # one cut, nothing lost
    carried = [x for frag in cut.fragments for x in frag.features
               if x.name == "rtTA-Advanced"]
    assert carried and same(carried[0])

    start, end = original.span
    product = pcr(plasmid, plasmid.sequence[start - 60:start - 38],
                  reverse_complement(plasmid.sequence[end + 38:end + 60]))
    amplified = next(x for x in product.products[0].features
                     if x.name == "rtTA-Advanced")
    assert same(amplified)

    flipped = plasmid.reverse_complement()
    turned = flipped.find_feature("rtTA-Advanced")
    assert len(turned.segments) == shape[0] and len(turned) == shape[1]
    assert flipped.extract(turned) == plasmid.extract(original)


def test_a_spliced_feature_rotates_there_and_back():
    """Rotating a plasmid twice has to leave its annotation where it was.

    A joined feature that crosses the origin is both joined and wrapping,
    and one flag cannot say both: read as merely wrapping, the next move
    collapses every exon into one span over the gaps.
    """
    from slothgene.seq.feature import Feature, Segment
    from slothgene.seq.record import Record

    record = Record.from_string("ACGT" * 250, name="p", circular=True)
    record.features.append(Feature(
        name="spliced", type="CDS", strand=1,
        segments=[Segment(100, 200, color="#993366"),
                  Segment(400, 500, color="#cc99b2"),
                  Segment(700, 800, color="#993366")]))
    original = record.features[0]
    assert original.joined and original.is_multi_segment

    for offset in (250, 500, 750, 999):
        there = record.rotated(offset)
        assert there.features[0].is_multi_segment, offset
        assert there.extract(there.features[0]) == record.extract(original)

        back = there.rotated(-offset).features[0]
        assert [s.as_tuple() for s in back.segments] == [
            s.as_tuple() for s in original.segments], offset
        assert [s.color for s in back.segments] == [
            s.color for s in original.segments], offset


def test_ligate_keeps_the_pieces_of_a_feature_on_a_later_part():
    """The first part's features are shifted; the rest are placed, and both
    paths used to flatten anything drawn in pieces."""
    from slothgene.assembly.ligation import Part, ligate
    from slothgene.seq.dseq import Dseq
    from slothgene.seq.feature import Feature, Segment

    first = Part(name="one", seq=Dseq.from_string("AAAA" * 50))
    second = Part(name="two", seq=Dseq.from_string("CCCC" * 50), features=[
        Feature(name="spliced", type="CDS", strand=1,
                segments=[Segment(10, 40, color="#1"),
                          Segment(80, 120, color="#2")])])

    product = next(p for p in ligate([first, second]).circular
                   if len(p.parts) == 2)
    moved = next(f for f in product.features if f.name == "spliced")
    assert len(moved.segments) == 2 and moved.is_multi_segment
    assert len(moved) == 70
    assert [s.color for s in moved.segments] == ["#1", "#2"]
    # 200 bases of the first part, then the feature's own offsets.
    assert [s.as_tuple() for s in moved.segments] == [(210, 240), (280, 320)]


@pytest.mark.parametrize("offset", [0, 250, 500, 750])
def test_a_spliced_feature_that_crosses_the_origin_survives_a_cut(offset):
    """Its pieces then come from two turns of the circle.

    Clipped against the extraction window as they stand, the coordinates
    being compared are a lap apart, and half the feature disappears without
    even being marked truncated.
    """
    import random

    from slothgene.design.pcr import pcr
    from slothgene.enzymes.digest import digest
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.feature import Feature, Segment
    from slothgene.seq.record import Record

    random.seed(5)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    sequence = j(300) + "GAATTC" + j(694)
    record = Record.from_string(sequence, name="p", circular=True)
    record.features.append(Feature(
        name="spliced", type="CDS", strand=1, joined=True,
        segments=[Segment(600, 700, color="#1"), Segment(800, 900, color="#2")]))
    coding = record.extract(record.features[0])
    assert len(coding) == 200

    turned = record.rotated(offset)
    moved = turned.features[0]
    assert turned.extract(moved) == coding

    carried = [
        (f, frag) for frag in digest(turned, ["EcoRI"]).fragments
        for f in frag.features if f.name == "spliced"
    ]
    assert carried, offset
    whole = [(f, frag) for f, frag in carried if len(f) == 200]
    assert whole, f"both exons must land together at offset {offset}"
    f, frag = whole[0]
    assert len(f.segments) == 2 and f.is_multi_segment
    assert f.extract(frag.seq.watson) == coding

    # and the same through a PCR across the whole thing
    start = moved.segments[0].start
    forward = turned.sequence[(start - 40) % len(turned):][:22]
    reverse = reverse_complement(
        turned.sequence[(moved.segments[-1].end + 18) % len(turned):][:22])
    product = pcr(turned, forward, reverse, max_product=len(turned))
    amplified = [f for p in product.products for f in p.features
                 if f.name == "spliced" and len(f) == 200]
    if amplified:
        held = next(p for p in product.products
                    if any(f.name == "spliced" and len(f) == 200
                           for f in p.features))
        assert amplified[0].extract(held.sequence) == coding


def test_a_feature_running_into_the_closing_homology_wraps_the_origin():
    """The closing arm is trimmed off the end, but those bases are not gone.

    They are the bases the circle starts with -- that is what made it close.
    A CDS annotated over the arm therefore continues at the origin, and
    cutting it short there loses real coding sequence from the product.
    """
    import random

    from slothgene.assembly.ligation import Part
    from slothgene.seq.dseq import Dseq
    from slothgene.seq.feature import Feature

    random.seed(4)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    arm = j(25)
    first = arm + j(400)
    second = first[-25:] + j(300)
    last = second[-25:] + j(260) + arm          # closes back onto the first

    parts = [Part(name=name, seq=Dseq.from_string(seq))
             for name, seq in (("a", first), ("b", second), ("c", last))]
    # 60 bp, the last 25 of which are the closing arm
    parts[2].features.append(Feature.from_span(
        "tail CDS", len(last) - 60, len(last), len(last),
        type="CDS", strand=1, qualifiers={"codon_start": "1"}))

    product, = gibson(parts).products
    assert product.circular
    carried = [f for f in product.features if f.name == "tail CDS"]
    assert len(carried) == 1, "the arm belongs to two parts, the feature to one"
    moved, = carried
    assert len(moved) == 60 and moved.wraps
    assert [s.as_tuple() for s in moved.segments] \
        == [(len(product) - 35, len(product)), (0, 25)]
    assert "slothgene_truncated" not in moved.qualifiers
    assert product.as_record("p").extract(moved) == last[-60:]


def test_a_clean_gibson_is_not_reported_as_ambiguous():
    """An arm sits at two ends because that pair is the junction.

    Counting ends alone called every working assembly a hazard: a two-part
    Gibson came back with four "alternative junction" risks, which were its
    two junctions seen once per strand.  Warnings that fire on correct plans
    are worse than none -- they teach you to skip reading them.
    """
    import random

    from slothgene.assembly.ligation import Part
    from slothgene.seq.coords import reverse_complement as rc
    from slothgene.seq.dseq import Dseq

    random.seed(3)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    a, b, c = j(25), j(25), j(25)
    part = lambda name, seq: Part(name=name, seq=Dseq.from_string(seq))

    clean = gibson([part("vector", b + j(4000) + a),
                    part("insert", a + j(600) + b)], min_homology=25)
    assert [p.circular for p in clean.products] == [True]
    assert clean.risks == [], [r.detail for r in clean.risks]

    # ...but two inserts competing for the same arm still is one.
    contested = gibson([part("vector", b + j(4000) + a),
                        part("insert1", a + j(600) + b),
                        part("insert2", a + j(700) + c)], min_homology=25)
    assert contested.risks, "two parts starting with the same arm must be flagged"
    said = " ".join(r.detail for r in contested.risks)
    assert "insert1" in said and "insert2" in said, said

    # ...and so is a part that fits either way round.
    flippable = gibson([part("vector", a + j(4000) + a),
                        part("insert", a + j(600) + rc(a))], min_homology=25)
    assert flippable.risks, "an insert that can go in backwards must be flagged"


def test_a_gibson_that_will_not_close_names_the_junction_that_fell_short():
    """"They do not share 25 bp" is true of every pair and names none.

    Trimming a primer to an orderable 60 nt takes the bases off the 5' tail,
    which is the homology arm -- so one junction ends up a few bases short
    while every other one is fine, and the plan has to say which.
    """
    import random

    from slothgene.assembly.gibson import gibson
    from slothgene.assembly.ligation import Part
    from slothgene.seq.dseq import Dseq

    random.seed(3)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    good, short = j(30), j(22)          # one arm is fine, the other is not
    backbone = good + j(900) + short
    insert = short + j(400) + good

    result = gibson([Part(name="backbone", seq=Dseq.from_string(backbone)),
                     Part(name="insert", seq=Dseq.from_string(insert))],
                    min_homology=25)
    assert not result.products
    said = " | ".join(result.warnings)
    assert "share only 22 bp; 25 are needed" in said, said
    assert "backbone" in said and "insert" in said

    # ...and with the threshold the arm actually meets, it closes.
    assert gibson([Part(name="backbone", seq=Dseq.from_string(backbone)),
                   Part(name="insert", seq=Dseq.from_string(insert))],
                  min_homology=20).products
