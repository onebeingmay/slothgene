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
