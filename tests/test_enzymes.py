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


# -- regressions -----------------------------------------------------------

def test_one_cut_on_a_circle_keeps_the_features():
    """Linearising a plasmid with a single cut must carry its annotation.

    A single cut makes a fragment whose start and end are the same position,
    which reads as an empty span unless the full circle is spelled out.
    """
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    sequence = "AAAA" + "GAATTC" + "T" * 40 + "CCCC"
    record = Record.from_string(sequence, name="p", circular=True)
    record.features.append(
        Feature.from_span("marker", 20, 40, len(sequence), type="CDS"))
    record.features.append(
        Feature.from_span("spans origin", 50, 6, len(sequence), type="misc"))

    cut = digest(record, ["EcoRI"])
    assert cut.lengths == [len(sequence)]
    names = [f.name for f in cut.fragments[0].features]
    assert "marker" in names
    # The origin-spanning feature survives as both of its halves.
    assert names.count("spans origin") == 2


@pytest.mark.parametrize("sequence, blocked", [
    ("TTTTCCAGGGTCCTTTT", False),   # shares one unmethylated outer base
    ("TTTTCCAGGTCCTTTT", True),     # the methylated C sits inside GGTCC
])
def test_dcm_blocks_only_when_the_methyl_group_is_in_the_site(sequence, blocked):
    """Touching a Dcm site is not the same as carrying its methyl group."""
    from slothgene.enzymes import methylation

    call = methylation.call(
        "AvaII", sequence.index("GGTCC"), 5, sequence,
        circular=False, dam=False, dcm=True,
    )
    assert call.cuts is not blocked


def test_sau3ai_is_not_dam_blocked():
    """Sau3AI shares MboI's site but not its sensitivity, whatever the casing."""
    from slothgene.enzymes import methylation

    for name in ("Sau3AI", "sau3ai"):
        assert get(name).name == "Sau3AI"
    sequence = "AAAGATCAAA"
    assert methylation.call("Sau3AI", 3, 4, sequence,
                            circular=False, dam=True, dcm=False).cuts
    assert not methylation.call("MboI", 3, 4, sequence,
                                circular=False, dam=True, dcm=False).cuts


def test_enzymes_resolve_however_they_are_typed():
    assert get("kpni").name == "KpnI" and get("ECORI").name == "EcoRI"
    with pytest.raises(KeyError):
        get("NotAnEnzymeI")


def test_two_sites_cutting_the_same_bases_are_one_cut():
    """A Type IIS enzyme reaches outside its own site.

    Two sites that do not touch can still be breaking the same few bases,
    and whichever goes first takes the other's substrate with it.  Counted
    twice, the fragments add up to more than the molecule they came from.
    """
    import random

    from slothgene.enzymes.enzyme import find_sites, get
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.record import Record

    random.seed(7)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    seen = {}
    for gap in range(0, 12):
        sequence = (j(300) + "GGTCTCA" + j(gap)
                    + reverse_complement("GGTCTCA") + j(300))
        record = Record.from_string(sequence, name="p", circular=True)
        if len(find_sites(get("BsaI"), sequence)) != 2:
            continue
        result = digest(record, ["BsaI"])
        assert sum(result.lengths) == len(sequence), gap
        seen[gap] = len(result.sites)

    # Facing sites four bases apart cut at exactly the same place.
    assert seen[4] == 1
    # Far enough apart and both cuts are real.
    assert seen[11] == 2


def test_no_rotation_changes_the_digest(plasmid):
    """Every rotation, not a handful of them.

    A cut's two nicks are each brought inside the molecule on their own, so
    an overhang lying across position 0 reads as a 3' overhang most of the
    plasmid wide -- and the cut is thrown away as clashing with its
    neighbour.  Eight offsets out of ten thousand did that, and the five
    this suite used to try missed them all by a base.
    """
    n = len(plasmid)
    for enzymes in (["EcoRI", "KpnI"], ["EcoRI", "KpnI", "SmaI"], ["BsaI"]):
        want = sorted(digest(plasmid, enzymes).lengths)
        # Every offset that puts the origin on or beside a cut, plus a
        # stride over the rest: the failure is a few bases wide.
        near = {(c.watson_cut + k) % n
                for c in digest(plasmid, enzymes).sites
                for k in range(-8, 9)}
        for offset in sorted(near | set(range(0, n, 211))):
            result = digest(plasmid.rotated(offset), enzymes)
            assert sorted(result.lengths) == want, (enzymes, offset)
            assert sum(result.lengths) == n, (enzymes, offset)


def test_a_cut_on_the_origin_keeps_its_overhang(plasmid):
    """The bases between the nicks have to be read round the circle."""
    for offset in (10564, 10565, 10566, 10540, 10541):
        result = digest(plasmid.rotated(offset), ["EcoRI", "KpnI"])
        assert len(result.sites) == 2, offset
        kinds = {s.enzyme.name: (s.overhang_type,
                                 s.overhang(plasmid.rotated(offset).sequence))
                 for s in result.sites}
        assert kinds["EcoRI"] == ("5'", "AATT"), (offset, kinds)
        assert kinds["KpnI"][0] == "3'" and len(kinds["KpnI"][1]) == 4


def test_a_fragment_ending_on_the_last_base_does_not_wrap(plasmid):
    """Brought inside the molecule, an end at n reads as 0 -- the origin."""
    cut = digest(plasmid.rotated(10563), ["EcoRI", "KpnI"])
    ends = sorted((f.start, f.end, f.wraps_origin) for f in cut.fragments)
    assert ends == [(0, 10601, False), (10601, 10623, False)]
    assert sum(f.end - f.start for f in cut.fragments) == len(plasmid)


def test_a_cut_inside_an_intron_severs_the_coding_sequence():
    """A joined CDS cut between its exons is two pieces, not one feature.

    Linearised at the cut, the downstream exon comes *first* and the upstream
    one last.  Carried across as a single joined feature they read as a
    spliced CDS running the wrong way round -- a protein that does not exist,
    annotated with no sign that anything was cut.
    """
    import random

    from slothgene.seq.feature import Feature, Segment
    from slothgene.seq.record import Record

    random.seed(5)
    for _ in range(200):
        sequence = "".join(random.choice("ACGT") for _ in range(1000))
        sequence = sequence[:300] + "GAATTC" + sequence[306:]
        if sequence.count("GAATTC") == 1:
            break
    assert sequence.count("GAATTC") == 1

    record = Record.from_string(sequence, name="introncut", circular=True)
    record.features.append(Feature(
        name="split CDS", type="CDS", strand=1, joined=True,
        segments=[Segment(100, 200), Segment(400, 500)],
        qualifiers={"codon_start": "1", "translation": "MKVL"}))

    fragment, = digest(record, ["EcoRI"], respect_methylation=False).fragments
    pieces = [f for f in fragment.features if f.name == "split CDS"]
    assert len(pieces) == 2, [
        [(s.start, s.end) for s in f.segments] for f in pieces]
    # In the order they lie on the opened molecule: exon 2 first, since the
    # cut at 301 is upstream of it.
    assert [(f.segments[0].start, f.segments[0].end) for f in pieces] \
        == [(99, 199), (799, 899)]
    for piece in pieces:
        assert len(piece.segments) == 1 and not piece.joined
        assert piece.qualifiers["slothgene_truncated"] == "true"
        assert "translation" not in piece.qualifiers
    # 100 coding bases precede the downstream exon, so its first whole codon
    # starts two bases in; the upstream one still starts in frame.
    assert [p.qualifiers["codon_start"] for p in pieces] == [3, "1"]
