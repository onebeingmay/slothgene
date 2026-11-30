"""PCR, thermodynamics and primer design."""
import random

import pytest

from slothgene.design import tm as thermo
from slothgene.design.pcr import find_binding_sites, pcr
from slothgene.design.primer import (check_internal_sites, gibson_tails,
                                     pick_primers, restriction_tail,
                                     typeiis_tails)
from slothgene.io import registry
from slothgene.seq.coords import reverse_complement as rc
from .conftest import design


@pytest.fixture(scope="module")
def template():
    """A random template: homopolymer runs would make every anchor ambiguous."""
    random.seed(7)
    return "".join(random.choice("ACGT") for _ in range(2000))


# -- thermodynamics --------------------------------------------------------

def test_tm_is_sane_for_a_real_primer():
    """hPGK-F, a primer the user actually ordered, should land near 60 C."""
    value = thermo.tm("GTGTTCCGCATTCTGCAAG")
    assert 55 < value < 65


def test_tm_methods_broadly_agree():
    seq = "GTGTTCCGCATTCTGCAAG"
    p3 = thermo.tm(seq, method="primer3")
    nn = thermo.tm(seq, method="santalucia")
    assert abs(p3 - nn) < 4, "nearest-neighbour models should be close"


def test_tm_falls_with_salt():
    seq = "GTGTTCCGCATTCTGCAAG"
    assert thermo.tm(seq, na_mM=10) < thermo.tm(seq, na_mM=200)


def test_gc_helpers():
    assert thermo.gc_content("GGCC") == 1.0
    assert thermo.gc_clamp("AAAAAGGCCC") == 5
    assert thermo.longest_homopolymer("ACGTTTTACG") == 4


# -- binding sites ---------------------------------------------------------

def test_forward_and_reverse_orientation(template):
    fwd = find_binding_sites(template[300:322], template, circular=False)
    rev = find_binding_sites(rc(template[800:822]), template, circular=False)
    assert len(fwd) == 1 and len(rev) == 1
    assert (fwd[0].strand, fwd[0].anneal_start, fwd[0].anneal_end) == (1, 300, 322)
    assert (rev[0].strand, rev[0].anneal_start, rev[0].anneal_end) == (-1, 800, 822)
    assert fwd[0].three_prime == 321      # points into the amplicon
    assert rev[0].three_prime == 800      # also points into the amplicon


def test_five_prime_tail_is_not_eaten(template):
    """A mismatch at the 5' boundary is where the tail starts."""
    tail = "GCTAGCGCCACCATGGCTAG"
    site = find_binding_sites(tail + template[300:322], template, circular=False)[0]
    assert site.tail == tail
    assert site.annealed == 22


def test_tm_uses_only_the_annealed_portion(template):
    tail = "GCTAGCGCCACCATGGCTAG"
    tailed = tail + template[300:322]
    site = find_binding_sites(tailed, template, circular=False)[0]
    assert site.tm == pytest.approx(thermo.tm(template[300:322]), abs=0.6)
    assert site.tm < thermo.tm(tailed) - 5, "the full primer would read much hotter"


def test_internal_mismatch_tolerated(template):
    mutated = list(template[300:322])
    mutated[8] = "A" if mutated[8] != "A" else "C"
    site = find_binding_sites("".join(mutated), template, circular=False)[0]
    assert site.mismatches and not site.tail and site.annealed == 22


def test_three_prime_mismatch_blocks_priming(template):
    bad = template[300:321] + ("A" if template[321] != "A" else "C")
    assert find_binding_sites(bad, template, circular=False) == []


# -- amplicons -------------------------------------------------------------

def test_simple_amplicon_is_exact(template):
    result = pcr(template, template[300:322], rc(template[800:822]), circular=False)
    assert len(result.products) == 1
    assert result.products[0].sequence == template[300:822]
    assert not result.warnings


def test_tails_are_incorporated(template):
    tail = "GCTAGCGCCACCATGGCTAG"
    result = pcr(template, tail + template[300:322], rc(template[800:822]),
                 circular=False)
    product = result.products[0]
    assert product.sequence == tail + template[300:822]
    assert len(product) == 542


def test_pcr_product_is_blunt_and_unphosphorylated(template):
    """Why a raw PCR product will not blunt-ligate without kinase."""
    product = pcr(template, template[300:322], rc(template[800:822]),
                  circular=False).products[0]
    dseq = product.as_dseq()
    assert dseq.left_end()[0] == "blunt" and dseq.right_end()[0] == "blunt"


def test_amplification_across_the_origin(template):
    """Inverse PCR is legitimate, not an error -- but must be flagged."""
    result = pcr(template, template[1900:1922], rc(template[100:122]), circular=True)
    assert len(result.products) == 1
    product = result.products[0]
    assert len(product) == 222 and product.spans_origin


def test_linear_template_refuses_to_wrap(template):
    result = pcr(template, template[1900:1922], rc(template[100:122]), circular=False)
    assert result.products == []


def test_missing_binding_site_is_reported(template):
    result = pcr(template, "ACGTACGTACGTACGTACGTAC", rc(template[800:822]),
                 circular=False)
    assert any("No binding site" in w for w in result.warnings)


def test_repeat_primer_reports_every_site(plasmid):
    """A primer in a tet operator matches all seven tandem repeats."""
    tet = next(f for f in plasmid.features if f.name == "tet operator")
    probe = plasmid.extract(tet)
    sites = find_binding_sites(probe, plasmid.sequence, min_anneal=12, min_tm=30)
    assert len([s for s in sites if s.strand == 1]) == 7


def test_features_carry_onto_the_product(plasmid):
    """Amplifying the insert should carry its annotations across."""
    result = pcr(plasmid, plasmid.sequence[300:325], rc(plasmid.sequence[1340:1365]))
    product = result.products[0]
    assert "APOE4" in {f.name for f in product.features}


# -- design ----------------------------------------------------------------

def test_designed_primers_amplify_their_target(plasmid):
    """The strongest check: design, then verify with our own simulator."""
    pairs = pick_primers(plasmid, 315, 1266, product_range=(1000, 1600), n=3)
    assert pairs
    pair = pairs[0]
    assert pair.tm_difference < 3
    result = pcr(plasmid, pair.forward.as_primer(), pair.reverse.as_primer())
    assert len(result.products) == 1
    assert len(result.products[0]) == pair.product_size


def test_design_rejects_primers_that_bind_twice(plasmid):
    """Primer3 only sees a window; the plasmid has seven tet operators."""
    pairs = pick_primers(plasmid, 315, 1266, product_range=(1000, 1600), n=5)
    for pair in pairs:
        assert pair.forward.binding_sites == 1
        assert pair.reverse.binding_sites == 1


def test_design_works_for_a_target_crossing_the_origin(plasmid):
    """Rotating the template is what makes this possible at all."""
    pairs = pick_primers(plasmid, 10592, 284, product_range=(400, 1500), n=2)
    assert pairs, "a target spanning the origin must still be designable"
    for pair in pairs:
        assert 0 <= pair.forward.start < len(plasmid)


# -- tails -----------------------------------------------------------------

def test_restriction_tail_carries_guard_bases():
    tail = restriction_tail("AgeI", guard=6)
    assert tail.endswith("ACCGGT") and len(tail) == 12


def test_typeiis_tail_layout():
    tail = typeiis_tails("BsaI", "AATG", guard=5)
    assert "GGTCTC" in tail and tail.endswith("AATG")
    with pytest.raises(ValueError):
        typeiis_tails("EcoRI", "AATG")        # not a Type IIS enzyme


def test_gibson_tails_create_real_overlap():
    upstream = "A" * 60 + "GATTACAGATTACAGATTACAG"
    downstream = "CCGGAATTCCGGAATTCCGGAA" + "T" * 60
    fwd, rev = gibson_tails(upstream, downstream, homology=22)
    assert upstream.endswith(fwd)
    assert downstream.startswith(rc(rev))


def test_internal_type_iis_sites_are_flagged(plasmid):
    """REFERENCE has five internal BsaI sites, so BsaI Golden Gate would fail."""
    assert check_internal_sites(plasmid.sequence, "BsaI") == [565, 2077, 3741, 7082, 8771]


# -- against the user's own primers ---------------------------------------

def test_stored_primers_bind_their_own_plasmid():
    """Every primer SnapGene stores with a construct should find it."""
    record = registry.read(design(1))
    unbound = [
        p.name for p in record.primers
        if not find_binding_sites(p, record.sequence, circular=True)
    ]
    assert not unbound, f"primers that failed to bind: {unbound}"


def test_typeiis_spacer_comes_from_the_enzyme():
    """BsaI cuts one base past its site, BbsI two: a fixed spacer misplaces one."""
    from slothgene.enzymes.enzyme import get

    for name in ("BsaI", "BsmBI", "BbsI", "SapI"):
        enz = get(name)
        tail = typeiis_tails(name, "AATG")
        assert tail.endswith("AATG") and enz.site in tail
        gap = len(tail) - len(tail[: tail.index(enz.site)]) - len(enz.site) - 4
        assert gap == enz.f5 - enz.site_length


def test_the_product_carries_the_primer_not_the_template():
    """PCR copies the primer, whatever it happened to anneal to.

    A mutagenesis primer that did not put its own base in the product is a
    mutagenesis that silently did not happen; the same arithmetic decides
    whether a restriction site added on a 5' tail survives.
    """
    import random

    from slothgene.design.pcr import pcr
    from slothgene.design.primer import restriction_tail
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.record import Record

    random.seed(2)
    sequence = "".join(random.choice("ACGT") for _ in range(2000))
    record = Record.from_string(sequence, name="donor", circular=True)

    # a point mutation 10 bases into the forward primer
    forward = list(sequence[700:722])
    forward[10] = "A" if forward[10] != "A" else "C"
    forward = "".join(forward)
    product = pcr(record, forward,
                  reverse_complement(sequence[900:922])).products[0]
    assert product.sequence[:22] == forward
    assert product.sequence[10] != sequence[710]

    # a tail whose own bases happen to match the template just upstream
    head, back = restriction_tail("EcoRI"), restriction_tail("BamHI")
    tailed = pcr(record, head + sequence[500:522],
                 back + reverse_complement(sequence[1078:1100])).products[0]
    assert tailed.sequence.startswith(head)
    assert tailed.sequence.endswith(reverse_complement(back))
    assert "GAATTC" in tailed.sequence and "GGATCC" in tailed.sequence


def test_a_tail_that_happens_to_match_does_not_lose_the_binding_site():
    """A 5' tail is under no obligation to match anything.

    Counting its chance matches as mismatches threw the whole site away, so
    a tailed primer looked as though it did not prime at all -- and which
    tail you used decided whether your PCR worked.
    """
    import random

    from slothgene.design.pcr import pcr
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.record import Record

    random.seed(17)
    sequence = "".join(random.choice("ACGT") for _ in range(2000))
    record = Record.from_string(sequence, name="t", circular=True)
    core_f, core_r = sequence[500:522], reverse_complement(sequence[1000:1022])

    lengths = set()
    for tail in ("TTAATTGAATTC", "TTAATTGGATCC", "", "ACGTACGTACGTACGT"):
        result = pcr(record, tail + core_f, tail + core_r, max_product=2000)
        assert result.products, f"no product with tail {tail!r}"
        product = result.products[0]
        assert product.sequence.startswith(tail)
        lengths.add(len(product) - 2 * len(tail))
    assert lengths == {522}, "the tails must not move the amplified region"


def test_a_chance_match_in_a_tail_is_still_tail():
    """A 5' tail does not anneal, whatever its bases happen to be.

    One base in it that pairs by chance holds a two-base island onto the
    end, which reads as an internal mismatch the primer does not have -- and
    moves the boundary the amplicon is measured from.
    """
    import random

    from slothgene.design.pcr import find_binding_sites

    random.seed(5)
    template = "".join(random.choice("ACGT") for _ in range(1000))
    core = template[500:522]
    upstream = template[496:500]
    other = lambda b: next(x for x in "ACGT" if x != b)
    # read 5'->3' the tail is: mismatch, mismatch, chance match, mismatch
    tail = (other(upstream[0]) + other(upstream[1])
            + upstream[2] + other(upstream[3]))

    site = find_binding_sites(tail + core, template, circular=True)[0]
    assert site.mismatches == []
    assert site.annealed == len(core)
    assert site.tail == tail


def test_inverse_pcr_keeps_both_halves_of_what_it_opens():
    """Opening a circle inside a feature leaves half of it at each end.

    Linearising a vector by PCR is a normal move in the cloning planner, and
    the feature the primers sit in is usually the one being replaced.  Only
    the downstream half used to survive: the 5' half fell off the product
    without a word.
    """
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    random.seed(11)
    template = "".join(random.choice("ACGT") for _ in range(1000))
    record = Record.from_string(template, name="inv", circular=True)
    record.features.append(Feature.from_span(
        "whole CDS", 250, 350, 1000, type="CDS", strand=1,
        qualifiers={"codon_start": "1"}))

    product, = pcr(record, template[300:325], rc(template[275:300])).products
    halves = sorted(((f.span, f.qualifiers) for f in product.features
                     if f.name == "whole CDS"))
    assert [span for span, _ in halves] == [(0, 50), (950, 1000)]
    assert all(q["slothgene_truncated"] == "true" for _, q in halves)
    # The 3' half starts 50 bases into the reading frame; 50 % 3 == 2, so its
    # first whole codon is one base in.
    assert [q["codon_start"] for _, q in halves] == [2, "1"]


def test_a_pcr_runs_with_primers_too_long_for_a_structure_check():
    """A Gibson primer is routinely longer than primer3 will fold.

    Its thermodynamic alignment refuses a pair where both oligos are over
    60 nt, and the dimer check sits in the middle of pcr() -- so a pair of
    real cloning primers made the whole simulation raise rather than warn.
    """
    from slothgene.design import tm as thermo
    from slothgene.design.pcr import pcr
    from slothgene.seq.coords import reverse_complement as rc

    import random

    random.seed(7)
    template = "".join(random.choice("ACGT") for _ in range(2000))
    forward = "A" * 40 + template[300:330]
    reverse = "T" * 40 + rc(template[900:930])
    assert len(forward) > 60 and len(reverse) > 60

    for probe in (thermo.hairpin(forward), thermo.homodimer(forward),
                  thermo.heterodimer(forward, reverse),
                  thermo.end_stability(forward, reverse)):
        assert probe.kind                       # it answered rather than raised

    result = pcr(template, forward, reverse, circular=False)
    assert [len(p) for p in result.products] == [40 + 630 + 40]
