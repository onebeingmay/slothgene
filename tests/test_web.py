"""The HTTP surface, against the two Addgene plasmids that ship with the repo.

These are smoke tests with a purpose: every bug they cover was one where the
engine was right and the route around it was wrong, which no amount of unit
testing below this layer would have caught.
"""
import pytest

from .conftest import ADDGENE_83481, EXAMPLES_DIR

pytest.importorskip("httpx", reason="the TestClient needs httpx")
from fastapi.testclient import TestClient            # noqa: E402

from slothgene.web.server import create_app          # noqa: E402


@pytest.fixture(scope="module")
def client():
    # The server only answers to the local machine, so the client has to
    # look like it: TestClient's default Host header is "testserver".
    with TestClient(create_app(EXAMPLES_DIR), base_url="http://127.0.0.1") as c:
        yield c


@pytest.fixture(scope="module")
def doc_id(client):
    response = client.post("/api/open", json={"path": ADDGENE_83481.name})
    assert response.status_code == 200
    return response.json()["doc_id"]


def test_workspace_lists_what_can_be_opened(client):
    files = client.get("/api/workspace").json()["files"]
    assert files, "the examples folder should not be empty"
    for entry in files:
        assert entry["openable"] is (entry["format"] in ("dna", "gb", "gbk"))
        assert "\\" not in entry["path"]


def test_open_reports_the_path_it_was_given(client, doc_id):
    doc = client.post("/api/open", json={"path": ADDGENE_83481.name}).json()
    assert doc["path"] and doc["path"].endswith(ADDGENE_83481.name)
    assert doc["circular"] and doc["length"] > 1000


def test_a_fasta_opens_as_a_plasmid(tmp_path):
    """A FASTA is usually a sequencing result, but it may be the design."""
    from slothgene.io import registry

    record = registry.read(ADDGENE_83481)
    (tmp_path / "plasmid.fa").write_text(f">{record.name}\n{record.sequence}\n")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        listed = {f["path"]: f for f in client.get("/api/workspace").json()["files"]}
        assert listed["plasmid.fa"]["openable"] is True
        opened = client.post(
            "/api/open", json={"path": "plasmid.fa", "circular": True}).json()
        assert opened["length"] == len(record) and opened["circular"]
        # Topology is part of the document's identity, not a passing option.
        linear = client.post("/api/open", json={"path": "plasmid.fa"}).json()
        assert not linear["circular"] and linear["doc_id"] != opened["doc_id"]


def test_digest_accepts_enzyme_names_as_typed(client, doc_id):
    cut = client.post(
        "/api/digest", json={"doc_id": doc_id, "enzymes": ["ecori", "KpnI"]}).json()
    assert cut["fragments"] and cut["sites"]


def test_gibson_can_linearise_a_circular_vector(client, doc_id):
    """A closed plasmid has no ends, so the route has to cut it first."""
    refused = client.post("/api/assemble", json={
        "doc_id": doc_id, "method": "gibson", "enzymes": []}).json()
    assert any("is circular" in w for w in refused["warnings"])

    response = client.post("/api/assemble", json={
        "doc_id": doc_id, "method": "gibson", "enzymes": ["BamHI"]})
    assert response.status_code == 200
    cut = response.json()
    # It is linear now, so the only complaint left is about homology.
    assert not any("is circular" in w for w in cut["warnings"])
    assert cut["fragments"][0]["length"] == 11684

    # An enzyme that does not cut says so rather than failing as "circular".
    missing = client.post("/api/assemble", json={
        "doc_id": doc_id, "method": "gibson", "enzymes": ["PmeI"]})
    assert missing.status_code == 400 and "no site" in missing.json()["detail"]


def test_pasted_primers_are_cleaned_or_refused(client, doc_id):
    ok = client.post("/api/pcr", json={
        "doc_id": doc_id,
        "forward": "5'-GGA TCC AAA GGA TCC-3'",
        "reverse": "ggatccaaaggatcc",
    })
    assert ok.status_code == 200
    bad = client.post("/api/pcr", json={
        "doc_id": doc_id, "forward": "not a sequence", "reverse": "ACGT"})
    assert bad.status_code == 400


def test_design_refuses_a_region_off_the_end(client, doc_id):
    length = client.post(
        "/api/open", json={"path": ADDGENE_83481.name}).json()["length"]
    off = client.post("/api/primers/design", json={
        "doc_id": doc_id, "start": length + 10, "end": length + 400})
    assert off.status_code == 400


def test_trace_refuses_a_file_that_is_not_a_trace(client, doc_id):
    response = client.get("/api/trace", params={
        "doc_id": doc_id, "path": ADDGENE_83481.name, "start": 1, "end": 30})
    assert response.status_code == 400


def test_primers_come_back_with_somewhere_to_draw_them(client, doc_id):
    """A primer is an oligo, not an annotation: it has no coordinates of its
    own, so the view can only draw it once the server says where it anneals.
    """
    payload = client.get(f"/api/doc/{doc_id}/features").json()
    primers = payload["primers"]
    assert len(primers) >= 10, "the example plasmid carries stored primers"

    located = [p for p in primers if p["sites"]]
    assert len(located) == len(primers), "every stored primer should be placed"

    one = located[0]
    assert one["length"] == len(one["sequence"])
    assert 0 < one["gc"] < 1
    site = one["sites"][0]
    assert site["strand"] in (1, -1)
    assert 0 < site["start"] <= site["end"]
    assert 30 < site["tm"] < 95
    assert site["annealed"] <= one["length"]


def test_an_added_primer_is_placed_straight_away(client, doc_id):
    """Adding one from a selection has to come back locatable, or it would
    land in the file without appearing over the sequence."""
    added = client.post("/api/primers/add", json={
        "doc_id": doc_id, "start": 2001, "end": 2024, "strand": 1}).json()
    name = added["primer"]["name"]

    payload = client.get(f"/api/doc/{doc_id}/features").json()
    mine = next(p for p in payload["primers"] if p["name"] == name)
    assert mine["sites"], "a primer taken from the template must bind it"
    assert mine["sites"][0]["start"] == 2001
    assert mine["sites"][0]["strand"] == 1


def test_checking_an_oligo_reports_what_it_would_do(client, doc_id):
    """The design dialog needs the same answer the sequence view draws."""
    from slothgene.io import registry

    template = registry.read(ADDGENE_83481).sequence
    probe = template[1000:1022]

    plain = client.post("/api/primers/check", json={
        "doc_id": doc_id, "sequence": probe}).json()
    assert plain["length"] == 22 and plain["sites"][0]["start"] == 1001
    assert plain["sites"][0]["tail"] == ""

    # A tail is not annealed, so it lengthens the oligo without warming it.
    tailed = client.post("/api/primers/check", json={
        "doc_id": doc_id, "sequence": "TTAATTGGATCC" + probe}).json()
    assert tailed["length"] == 34
    assert tailed["sites"][0]["start"] == 1001
    assert tailed["sites"][0]["annealed"] <= 22
    assert tailed["sites"][0]["tail"].startswith("TTAATT")

    refused = client.post("/api/primers/check", json={
        "doc_id": doc_id, "sequence": "not a sequence"})
    assert refused.status_code == 400


def test_a_typed_primer_is_placed_where_it_binds(client, doc_id):
    """Added by sequence, not by region: the tail is not on the template."""
    from slothgene.io import registry

    probe = registry.read(ADDGENE_83481).sequence[3000:3024]
    added = client.post("/api/primers/add", json={
        "doc_id": doc_id, "sequence": "TTAATTGAATTC" + probe,
        "name": "typed_in"}).json()
    assert added["primer"]["length"] == 36
    # The annotation sits over the annealed part, not the whole oligo.
    assert added["feature"]["start"] == 3001 and added["feature"]["end"] == 3024

    payload = client.get(f"/api/doc/{doc_id}/features").json()
    assert any(p["name"] == "typed_in" for p in payload["primers"])

    client.post("/api/primers/remove", json={"doc_id": doc_id, "name": "typed_in"})
    after = client.get(f"/api/doc/{doc_id}/features").json()
    assert not any(p["name"] == "typed_in" for p in after["primers"])
    assert not any(f["name"] == "typed_in" for f in after["features"])


def test_history_records_what_was_done_and_survives_a_save(tmp_path):
    """Six months on, the question is what was actually done to the construct."""
    import shutil

    shutil.copy(ADDGENE_83481, tmp_path / "demo.dna")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "demo.dna"}).json()["doc_id"]
        client.post("/api/digest", json={"doc_id": doc_id, "enzymes": ["BamHI"]})
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "start": 500, "end": 523, "strand": -1,
            "name": "walk_R"})

        live = client.get(f"/api/doc/{doc_id}/history").json()
        actions = [e["action"] for e in live["history"]]
        assert actions[0] == "opened"
        assert "cut with BamHI" in actions
        assert "added primer walk_R" in actions
        # An Addgene download carries no history tree; a file edited in
        # SnapGene does, and we say so rather than implying it has no past.
        assert live["carries_snapgene_history"] is False

        # The record travels with the file, not just with the session.
        saved = client.post("/api/doc/save", json={"doc_id": doc_id}).json()
        reopened = client.post(
            "/api/open", json={"path": saved["path"]}).json()["doc_id"]
        after = [e["action"] for e in
                 client.get(f"/api/doc/{reopened}/history").json()["history"]]
        assert "cut with BamHI" in after and "added primer walk_R" in after
        assert after[-1] == "opened"                      # this reopening


def test_history_marks_where_each_step_acted_and_keeps_them_in_the_file(tmp_path):
    """The timeline draws from these; they must round-trip through GenBank."""
    import shutil

    shutil.copy(ADDGENE_83481, tmp_path / "demo.dna")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "demo.dna"}).json()["doc_id"]
        cut = client.post(
            "/api/digest", json={"doc_id": doc_id, "enzymes": ["BamHI"]}).json()
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "start": 500, "end": 523, "strand": 1,
            "name": "walk F"})

        def marks(doc):
            history = client.get(f"/api/doc/{doc}/history").json()["history"]
            return {e["action"]: e["marks"] for e in history}

        live = marks(doc_id)
        assert live["opened"] == []
        assert [m["start"] for m in live["cut with BamHI"]] == [
            s["cut"] for s in cut["sites"]]
        assert live["cut with BamHI"][0]["label"] == "BamHI"
        assert live["added primer walk F"] == [
            {"start": 500, "end": 523, "label": "walk F"}]

        saved = client.post("/api/doc/save", json={"doc_id": doc_id}).json()
        reopened = client.post(
            "/api/open", json={"path": saved["path"]}).json()["doc_id"]
        again = marks(reopened)
        assert again["cut with BamHI"] == live["cut with BamHI"]
        # a label cannot hold a space in the file, so it comes back joined
        assert again["added primer walk F"] == [
            {"start": 500, "end": 523, "label": "walk_F"}]
        history = client.get(f"/api/doc/{reopened}/history").json()["history"]
        assert not any("@@" in e["detail"] or "@@" in e["action"] for e in history)


def test_enzyme_names_are_listed_and_typos_are_caught(client):
    names = client.get("/api/enzymes").json()["names"]
    assert "EcoRI" in names and len(names) > 500
    checked = client.get(
        "/api/enzymes/check", params={"names": "ecori, KpnI, Ecor1"}).json()
    assert checked["unknown"] == ["Ecor1"]


def test_export_downloads_the_open_design(client, doc_id):
    gb = client.get(f"/api/doc/{doc_id}/export")
    assert gb.status_code == 200 and gb.text.startswith("LOCUS")
    assert "attachment" in gb.headers["content-disposition"]
    fa = client.get(f"/api/doc/{doc_id}/export", params={"format": "fasta"})
    assert fa.text.startswith(">")
    assert client.get(
        f"/api/doc/{doc_id}/export", params={"format": "exe"}).status_code == 422


def test_an_assembly_product_is_saved_as_a_design_and_never_overwrites(tmp_path):
    import shutil

    shutil.copy(ADDGENE_83481, tmp_path / "demo.dna")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "demo.dna"}).json()["doc_id"]
        body = {"doc_id": doc_id, "index": 0, "name": "my product"}
        assert client.post("/api/assemble/save", json=body).status_code == 400
        plan = client.post("/api/assemble", json={
            "doc_id": doc_id, "method": "ligation", "enzymes": ["BamHI"]}).json()
        assert plan["products"]
        saved = client.post("/api/assemble/save", json=body)
        assert saved.status_code == 200 and saved.json()["path"] == "my_product.gb"
        assert saved.json()["length"] == plan["products"][0]["length"]
        assert client.post("/api/assemble/save", json=body).status_code == 409
        escape = dict(body, name="../../outside")
        assert client.post("/api/assemble/save", json=escape).json()["path"] == "outside.gb"

        product = client.post("/api/open", json={"path": "my_product.gb"}).json()
        history = client.get(
            f"/api/doc/{product['doc_id']}/history").json()["history"]
        assert history[0]["action"] == "assembled from demo.dna"


def test_fragments_offers_the_pieces_a_file_gives(client):
    """Planning a cloning starts with choosing a piece, so the ends matter."""
    cut = client.post("/api/fragments", json={
        "path": ADDGENE_83481.name, "enzymes": ["NheI", "BamHI"]}).json()
    assert cut["cuts"] == 2 and len(cut["fragments"]) == 2
    sizes = [f["length"] for f in cut["fragments"]]
    assert sizes == sorted(sizes, reverse=True)
    assert sum(sizes) == cut["length"]
    ends = {f"{f[side]['kind']}{f[side]['bases']}"
            for f in cut["fragments"] for side in ("left", "right")}
    assert ends == {"5'CTAG", "5'GATC"}         # NheI and BamHI overhangs

    refused = client.post("/api/fragments", json={
        "path": ADDGENE_83481.name, "enzymes": ["PmeI"]}).json()
    assert refused["fragments"] == []           # PmeI does not cut it


def test_cloning_joins_pieces_from_separate_files(tmp_path):
    """A backbone from one file and an insert from another is the real job."""
    import shutil

    shutil.copy(ADDGENE_83481, tmp_path / "vector.dna")
    shutil.copy(ADDGENE_83481, tmp_path / "donor.dna")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vector.dna"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id,
            "dephosphorylate": True,
            "pieces": [
                {"path": "vector.dna", "enzymes": ["NheI", "BamHI"],
                 "fragment": 0, "role": "vector"},
                {"path": "donor.dna", "enzymes": ["NheI", "BamHI"],
                 "fragment": 1, "role": "insert"},
            ],
        })
        assert plan.status_code == 200
        body = plan.json()
        # Only the closed product: the linear by-products are gel bands.
        assert [p["circular"] for p in body["products"]] == [True]
        assert body["products"][0]["length"] == 11684

        # and it saves as a design of its own, features and all
        saved = client.post("/api/assemble/save", json={
            "doc_id": doc_id, "index": 0, "name": "rebuilt"}).json()
        reopened = client.post("/api/open", json={"path": saved["path"]}).json()
        assert reopened["circular"] and reopened["length"] == 11684
        assert reopened["feature_count"] > 20


def test_cloning_says_what_is_wrong_with_a_plan(client, doc_id):
    one = client.post("/api/clone", json={
        "doc_id": doc_id,
        "pieces": [{"path": ADDGENE_83481.name, "enzymes": ["NheI"],
                    "fragment": 0, "role": "vector"}]})
    assert one.status_code == 400 and "insert" in one.json()["detail"]

    uncut = client.post("/api/clone", json={
        "doc_id": doc_id,
        "pieces": [
            {"path": ADDGENE_83481.name, "enzymes": ["PmeI"], "role": "vector"},
            {"path": ADDGENE_83481.name, "enzymes": ["NheI"], "role": "insert"},
        ]})
    assert uncut.status_code == 400 and "does not cut" in uncut.json()["detail"]


def _write(path, name, sequence, circular=False):
    from slothgene.io import genbank
    from slothgene.seq.record import Record

    genbank.write(Record.from_string(sequence, name=name, circular=circular), path)


def test_planning_a_gibson_reports_the_overlaps(tmp_path):
    """Gibson joins through shared ends, so those are what you check."""
    import random

    random.seed(7)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    arm_a, arm_b = j(30), j(30)
    _write(tmp_path / "vector.gb", "vector", arm_a + j(3000) + arm_b)
    _write(tmp_path / "gblock.gb", "gblock", arm_b + j(900) + arm_a)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vector.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson",
            "pieces": [
                {"path": "vector.gb", "fragment": None, "role": "vector"},
                {"path": "gblock.gb", "fragment": None, "role": "insert"},
            ],
        }).json()

    assert [p["circular"] for p in plan["products"]] == [True]
    assert plan["products"][0]["length"] == 3060 + 960 - 60
    assert [o["length"] for o in plan["overlaps"]] == [30, 30]
    assert all(o["tm"] > 40 for o in plan["overlaps"])
    assert plan["warnings"] == []


def test_planning_a_golden_gate_takes_parts_whole(tmp_path):
    """One Type IIS enzyme cuts every part, so the parts go in uncut."""
    import random

    from slothgene.enzymes.enzyme import get
    from slothgene.seq.coords import reverse_complement

    random.seed(11)
    site = get("BsaI").site

    def filler(n):
        """Random sequence carrying no BsaI site on either strand."""
        while True:
            s = "".join(random.choice("ACGT") for _ in range(n))
            if site not in s and reverse_complement(site) not in s:
                return s

    left, right = "AATG", "GCTT"
    # The stuffer carries both sites pointing outward: a destination vector.
    _write(tmp_path / "vector.gb", "gg_vector",
           filler(2000) + left + "A" + reverse_complement(site) + filler(200)
           + site + "A" + right + filler(900), circular=True)
    # A part with Type IIS tails: the caps carry the sites.
    _write(tmp_path / "part.gb", "gg_part",
           filler(12) + site + "A" + left + filler(600) + right + "A"
           + reverse_complement(site) + filler(12))

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vector.gb", "circular": True}
        ).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "golden_gate", "enzyme": "BsaI",
            "pieces": [
                {"path": "vector.gb", "fragment": None, "role": "vector"},
                {"path": "part.gb", "fragment": None, "role": "insert"},
            ],
        }).json()

    # The stuffer and the end caps are waste: only the two real parts remain,
    # named after their files the way everything else in the workspace is.
    assert [f["name"] for f in plan["fragments"]] == ["vector", "part"]
    assert [p["circular"] for p in plan["products"]] == [True]
    assert plan["products"][0]["length"] == 2904 + 604
    assert plan["warnings"] == []


def test_a_vector_can_be_opened_by_inverse_pcr(tmp_path):
    """Where no site sits in the right place, you amplify the backbone instead.

    The product is blunt and unphosphorylated, which is why it cannot close on
    itself, and the primers that make it have to come back with the plan.
    """
    import random

    random.seed(3)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    plasmid = j(4000)
    _write(tmp_path / "vector.gb", "vector", plasmid, circular=True)
    # a gBlock carrying the 30 bp either side of the region being replaced
    _write(tmp_path / "gblock.gb", "gblock",
           plasmid[969:999] + j(700) + plasmid[1500:1530])

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vector.gb", "circular": True}
        ).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson",
            "pieces": [
                {"path": "vector.gb", "remove": [1000, 1500], "role": "vector"},
                {"path": "gblock.gb", "fragment": None, "role": "insert"},
            ],
        }).json()

    assert plan["fragments"][0]["length"] == 4000 - 501
    assert [p["name"] for p in plan["primers"]] == ["vector_FOR", "vector_REV"]
    # Each primer is grown until it anneals warmly enough to order, so the
    # lengths follow the sequence rather than a fixed slice.
    assert all(18 <= len(p["sequence"]) <= 36 and p["tm"] >= 58
               for p in plan["primers"])
    # the forward primer reads outward from the far side of the removed region
    forward = plan["primers"][0]["sequence"]
    assert forward == plasmid[1500:1500 + len(forward)]
    assert [o["length"] for o in plan["overlaps"]] == [30, 30]
    assert [p["circular"] for p in plan["products"]] == [True]
    assert plan["products"][0]["length"] == 3499 + 760 - 60


def test_opening_a_linear_molecule_is_refused(client, doc_id, tmp_path):
    _write(tmp_path / "linear.gb", "linear", "ACGT" * 500)
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as c:
        doc = c.post("/api/open", json={"path": "linear.gb"}).json()["doc_id"]
        refused = c.post("/api/clone", json={
            "doc_id": doc, "method": "gibson",
            "pieces": [
                {"path": "linear.gb", "remove": [10, 20], "role": "vector"},
                {"path": "linear.gb", "fragment": None, "role": "insert"},
            ]})
    assert refused.status_code == 400
    assert "already linear" in refused.json()["detail"]


def test_fragment_ends_carry_both_a_reading_and_a_key(client, tmp_path):
    """What is written on an end is not what decides whether it joins.

    BglI leaves a three-base 3' overhang that is not palindromic, so the two
    ends of a cut read differently on their own strands while still being the
    pair that anneals.
    """
    probe = ("TTTT" + "GCCAAAATGGC" + "T" * 12 + "GCCCCCCTGGC" + "TTTT")
    _write(tmp_path / "probe.gb", "probe", probe)
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as c:
        cut = c.post("/api/fragments", json={
            "path": "probe.gb", "enzymes": ["BglI"]}).json()

    middle = max(cut["fragments"], key=lambda f: f["length"])
    left, right = middle["left"], middle["right"]
    assert left["bases"] != left["key"][1:]      # read one way, matched another
    # The ends that anneal share a key, which is what the planner compares.
    others = [f for f in cut["fragments"] if f is not middle]
    keys = {f[side]["key"] for f in others for side in ("left", "right")}
    assert left["key"] in keys and right["key"] in keys


def test_a_pcr_opened_vector_cannot_close_on_itself(tmp_path):
    """That is the whole reason to open one by PCR rather than cut it."""
    import random

    random.seed(5)
    plasmid = "".join(random.choice("ACGT") for _ in range(3000))
    _write(tmp_path / "vector.gb", "vector", plasmid, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vector.gb", "circular": True}
        ).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vector.gb", "remove": [100, 300], "role": "vector"},
                {"path": "vector.gb", "remove": [100, 300], "role": "insert"},
            ],
        }).json()

    # Two blunt, unphosphorylated ends have nothing to seal with.
    assert all(not p["transforms"] for p in plan["products"]) or not plan["products"]


def test_notes_survive_repeated_saves_without_accumulating(tmp_path):
    """GenBank wraps long comment lines; a save that removed only the lines it
    recognised would leave every tail behind, growing the file each time."""
    import shutil

    shutil.copy(ADDGENE_83481, tmp_path / "v.dna")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "v.dna"}).json()["doc_id"]
        client.post("/api/digest", json={
            "doc_id": doc_id, "enzymes": ["NheI", "BamHI"]})
        # an oligo that anneals nowhere: it has no feature to live in
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": "ACGTACGTACGTACGTACGTAC",
            "name": "orphan"})

        shapes = []
        for _ in range(3):
            saved = client.post(
                "/api/doc/save", json={"doc_id": doc_id}).json()["path"]
            doc_id = client.post(
                "/api/open", json={"path": saved}).json()["doc_id"]
            text = (tmp_path / saved).read_text()
            comment = text.split("COMMENT")[1].split("FEATURES")[0]
            shapes.append((
                comment.count("slothgene-notes-begin"),
                comment.count("slothgene-notes-end"),
                text.count("primer_bind"),
            ))
            names = [p["name"] for p in client.get(
                f"/api/doc/{doc_id}/features").json()["primers"]]
            assert "orphan" in names        # kept although it binds nowhere

    # exactly one block each time, and the annotation count never drifts
    assert shapes[0] == shapes[1] == shapes[2]
    assert shapes[0][0] == shapes[0][1] == 1


def test_a_tailed_oligo_survives_genbank_line_wrapping(tmp_path):
    """GenBank wraps a COMMENT at ~67 columns, wherever that happens to land.

    A Gibson-tailed primer is longer than that, so reading fields out of the
    raw lines loses the 3' end of the oligo -- or the whole oligo -- and
    glues the leftovers onto the history entry above it.
    """
    import random

    random.seed(21)
    plasmid = "".join(random.choice("ACGT") for _ in range(2000))
    _write(tmp_path / "v.gb", "v", plasmid, circular=True)
    # long, and annealing nowhere, so it rides in the comment rather than in
    # a feature -- which is exactly where the wrapping bites
    homeless = "TTAATTAAGGCGCGCCGGATCC" + "".join(
        random.choice("AT") for _ in range(70))

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "v.gb"}).json()["doc_id"]
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": homeless, "name": "mutagenic_long_F"})
        saved = client.post(
            "/api/doc/save", json={"doc_id": doc_id}).json()["path"]
        text = (tmp_path / saved).read_text()
        comment = text.split("COMMENT")[1].split("FEATURES")[0]
        assert f"mutagenic_long_F = {homeless}" not in comment, \
            "the oligo line has to wrap for this test to mean anything"
        assert "mutagenic_long_F" in comment
        back = client.post("/api/open", json={"path": saved}).json()["doc_id"]
        state = client.get(f"/api/doc/{back}/features").json()
        oligos = {p["name"]: p["sequence"] for p in state["primers"]}
        history = client.get(f"/api/doc/{back}/history").json()["history"]

    assert oligos["mutagenic_long_F"] == homeless    # not cut off at the wrap
    assert not any("TTAATTAA" in e["detail"] for e in history)


def test_an_export_carries_the_history_a_save_would(tmp_path):
    """Downloading the design must not quietly drop what was done to it."""
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        _write(tmp_path / "v.gb", "v", "ACGT" * 500, circular=True)
        doc_id = client.post(
            "/api/open", json={"path": "v.gb"}).json()["doc_id"]
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": "TTTTTTTTTTTTTTTTTTTT",
            "name": "orphan"})
        text = client.get(f"/api/doc/{doc_id}/export?format=genbank").text

    assert "slothgene-notes-begin" in text
    assert "orphan" in text


def test_inverse_pcr_primers_are_warm_enough_to_order(tmp_path):
    """A fixed 22 nt flank in an AT-rich backbone is a 42 degree primer."""
    import random

    random.seed(5)
    core = "".join(random.choice("ACGT") for _ in range(1500))
    at_rich = "".join(random.choice("AT") for _ in range(300))
    _write(tmp_path / "at.gb", "at", core[:700] + at_rich + core[700:],
           circular=True)
    _write(tmp_path / "part.gb", "part", "".join(
        random.choice("ACGT") for _ in range(400)))

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "at.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson",
            "pieces": [
                {"path": "at.gb", "remove": [801, 900], "role": "vector"},
                {"path": "part.gb", "fragment": None, "role": "insert"},
            ],
        }).json()
        # nothing left to amplify: a clear refusal, not a zero-length product
        empty = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson",
            "pieces": [
                {"path": "at.gb", "remove": [1, 1800], "role": "vector"},
                {"path": "part.gb", "fragment": None, "role": "insert"},
            ],
        })

    grown = [p for p in plan["primers"] if len(p["sequence"]) > 22]
    assert grown, "an AT-rich flank must be walked out, not cut at 22 nt"
    assert all(p["tm"] > 48 for p in plan["primers"])
    assert empty.status_code == 400 and "backbone" in empty.json()["detail"]


def _clean(n, random, avoid=("GGTCTC", "GAGACC", "GAATTC", "GGATCC")):
    """Random sequence with no site we are about to rely on being unique."""
    while True:
        s = "".join(random.choice("ACGT") for _ in range(n))
        if not any(a in s for a in avoid):
            return s


def _cloning_workspace(tmp_path):
    """A donor with an ORF, a tagged vector, and a Golden Gate destination."""
    import random

    from slothgene.io import genbank
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    random.seed(17)
    j = lambda n: _clean(n, random)
    donor = j(400) + "ATG" + j(597) + j(600)
    d = Record.from_string(donor, name="donor", circular=True)
    d.features.append(
        Feature.from_span("myORF", 400, 1000, len(donor), type="CDS"))
    genbank.write(d, tmp_path / "donor.gb")

    tag = "ATG" + j(57)                  # 60 bp, so it ends on a codon
    vec = j(800) + tag + "GAATTC" + j(60) + "GGATCC" + j(900)
    v = Record.from_string(vec, name="vec", circular=True)
    v.features.append(
        Feature.from_span("tag", 800, 800 + len(tag) + 1, len(vec), type="CDS"))
    genbank.write(v, tmp_path / "vec.gb")

    dest = j(700) + "AATG" + "AGAGACC" + j(300) + "GGTCTC" + "A" + "TTCT" + j(900)
    genbank.write(Record.from_string(dest, name="dest", circular=True),
                  tmp_path / "dest.gb")
    return tmp_path


def test_fragments_carries_what_a_planner_needs(tmp_path):
    """Typing enzyme names from memory is the worst part of planning."""
    _cloning_workspace(tmp_path)
    _write(tmp_path / "part.gb", "part", "ACGT" * 100)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        plasmid = client.post(
            "/api/fragments", json={"path": "vec.gb", "enzymes": []}).json()
        linear = client.post(
            "/api/fragments", json={"path": "part.gb", "enzymes": []}).json()

    names = {c["enzyme"] for c in plasmid["unique_cutters"]}
    assert {"EcoRI", "BamHI"} <= names
    assert all(1 <= c["cut"] <= plasmid["length"]
               for c in plasmid["unique_cutters"])
    assert "tag" in {f["name"] for f in plasmid["features"]}
    assert 0 < plasmid["gc"] < 1
    # A linear file can go in whole, so its ends decide what it can join.
    assert linear["whole_ends"]["left"]["key"] == "blunt"
    assert "whole_ends" not in plasmid


@pytest.mark.parametrize("method,enzyme,vector", [
    ("ligation", None, "vec.gb"),
    ("gibson", None, "vec.gb"),
    ("golden_gate", "BsaI", "dest.gb"),
])
def test_an_insert_can_be_amplified_with_the_tails_its_method_needs(
        tmp_path, method, enzyme, vector):
    """An ORF never already sits on the sites, arms or overhangs you need.

    Adding them on the primers is how this is done at the bench, and the
    proof that the tails are right is that the thing closes.
    """
    _cloning_workspace(tmp_path)
    piece = {"path": vector, "role": "vector"}
    if method != "golden_gate":
        piece.update(enzymes=["EcoRI", "BamHI"], fragment=0)
    else:
        piece.update(fragment=None)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": vector}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": method, "enzyme": enzyme or "BsaI",
            "min_homology": 25,
            "pieces": [piece, {"path": "donor.gb", "role": "insert",
                               "amplify": [401, 1000], "strand": 1}],
        }).json()

    assert [p["circular"] for p in plan["products"]] == [True], plan.get("warnings")
    assert len(plan["primers"]) == 2
    assert all(p["tail"] and p["anneal"] and p["tm"] > 50 for p in plan["primers"])
    if method == "ligation":
        assert "GAATTC" in plan["primers"][0]["tail"]
        assert "GGATCC" in plan["primers"][1]["tail"]
    elif method == "gibson":
        assert all(len(p["tail"]) == 25 for p in plan["primers"])
    else:
        assert all("GGTCTC" in p["tail"] for p in plan["primers"])
        assert plan["primers"][0]["tail"].endswith("AATG")


def test_a_junction_shows_both_strands_and_the_frame_it_leaves(tmp_path):
    """`5'CCGG -> 5'CTAG` makes the reader complement bases in their head.

    And neither string answers the question that decides whether a fusion
    construct works: does the protein still read through the seam?
    """
    _cloning_workspace(tmp_path)

    def plan(client, doc_id, start):
        return client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [start, 1000], "strand": 1},
            ],
        }).json()

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        in_frame = plan(client, doc_id, 401)
        shifted = plan(client, doc_id, 400)

    from slothgene.seq import coords

    seam = in_frame["products"][0]["seams"][0]
    top = "".join(c["b"] for c in seam["top"])
    bottom = "".join(c["b"] for c in seam["bottom"])
    # The site has to read intact across the seam, on both strands.
    assert "GAATTC" in top and bottom == coords.complement(top)
    assert seam["regenerated"] == ["EcoRI"]
    # A 5' overhang nicks the Crick strand four bases along from the Watson one.
    assert seam["crick_col"] - seam["watson_col"] == 4
    assert all(c["src"] == "up" for c in seam["top"][:seam["watson_col"]])

    assert seam["frame"]["status"] == "in_frame"
    assert seam["frame"]["upstream"] == "tag"
    assert seam["frame"]["downstream"] == "myORF"
    # One base further into the donor and every residue after the seam is wrong.
    assert shifted["products"][0]["seams"][0]["frame"]["status"] == "frameshift"


def test_a_product_says_which_part_each_stretch_came_from(tmp_path):
    """Lengths alone cannot tell you the insert went in the way round you meant."""
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        }).json()

    product = plan["products"][0]
    spans = product["provenance"]
    assert len(spans) == 2
    assert spans[0]["start"] == 1
    assert spans[-1]["end"] == product["length"]
    assert spans[0]["end"] + 1 == spans[1]["start"]     # they tile the circle
    assert {f["name"] for f in product["map"]} >= {"tag", "myORF"}


def test_a_ligation_that_cannot_close_says_so(tmp_path):
    """Silence is the worst answer: say which ends were on the bench."""
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI"], "fragment": 0},
                {"path": "vec.gb", "role": "insert",
                 "enzymes": ["BamHI"], "fragment": 0},
            ],
        }).json()

    # The vector closing on itself is a product; it is just not the one you
    # wanted, and that is exactly what a list of sizes hides.
    assert all(len(p["provenance"]) == 1 for p in plan["products"])
    assert any("uses every piece" in w for w in plan["warnings"])
    assert any("5'AATT" in w for w in plan["warnings"])


def _reverse_donor(tmp_path):
    """A donor whose ORF sits on the reverse strand, as half of them do."""
    import random

    from slothgene.io import genbank
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    random.seed(23)
    j = lambda n: _clean(n, random)
    orf = "ATG" + j(594) + "TAA"
    sequence = j(400) + reverse_complement(orf) + j(600)
    record = Record.from_string(sequence, name="rev", circular=True)
    record.features.append(Feature.from_span(
        "revORF", 400, 1000, len(sequence), type="CDS", strand=-1))
    genbank.write(record, tmp_path / "rev.gb")


@pytest.mark.parametrize("method,enzyme,vector", [
    ("ligation", None, "vec.gb"),
    ("gibson", None, "vec.gb"),
    ("golden_gate", "BsaI", "dest.gb"),
])
def test_a_reverse_strand_orf_can_be_pulled_out_in_sense(
        tmp_path, method, enzyme, vector):
    """Half of all ORFs are annotated on the reverse strand.

    Amplifying one has to turn it over, and the product has to carry the
    gene the right way round -- an antisense insert is a month lost.
    """
    _cloning_workspace(tmp_path)
    _reverse_donor(tmp_path)
    piece = {"path": vector, "role": "vector"}
    if method != "golden_gate":
        piece.update(enzymes=["EcoRI", "BamHI"], fragment=0)
    else:
        piece.update(fragment=None)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": vector}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": method, "enzyme": enzyme or "BsaI",
            "min_homology": 25,
            "pieces": [piece, {"path": "rev.gb", "role": "insert",
                               "amplify": [401, 1000], "strand": -1}],
        }).json()

    assert plan["products"], plan.get("warnings")
    product = plan["products"][0]
    orf = next(f for f in product["map"] if f["name"] == "revORF")
    assert orf["strand"] == 1, "turned over, the gene has to read forwards"
    assert orf["length"] == 600


def test_the_order_enzymes_are_typed_in_does_not_decide_the_insert(tmp_path):
    """Each site has to go on the primer that meets the end it belongs to.

    Reading them off the box in the order they were typed puts both sites on
    the wrong primers, and the cloning either fails or comes out backwards.
    """
    _cloning_workspace(tmp_path)

    def plan(client, doc_id, enzymes):
        return client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": enzymes, "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        }).json()

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        forwards = plan(client, doc_id, ["EcoRI", "BamHI"])
        backwards = plan(client, doc_id, ["BamHI", "EcoRI"])

    for answer in (forwards, backwards):
        assert answer["products"], answer.get("warnings")
        orf = next(f for f in answer["products"][0]["map"]
                   if f["name"] == "myORF")
        assert orf["strand"] == 1
    assert ([p["tail"] for p in forwards["primers"]]
            == [p["tail"] for p in backwards["primers"]])
    assert (forwards["products"][0]["length"]
            == backwards["products"][0]["length"])


def test_two_amplified_inserts_take_their_homology_from_each_other(tmp_path):
    """Three-part Gibson, where the middle junction joins two amplicons.

    Each junction needs the overlap once.  Adding it at both ends of both
    pieces assembles too, but it lengthens two oligos for nothing.
    """
    import random

    from slothgene.io import genbank
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    _cloning_workspace(tmp_path)
    random.seed(29)
    j = lambda n: _clean(n, random)
    second = j(300) + "ATG" + j(294) + "TAA" + j(400)
    record = Record.from_string(second, name="donor2", circular=True)
    record.features.append(
        Feature.from_span("ORF2", 300, 600, len(second), type="CDS"))
    genbank.write(record, tmp_path / "donor2.gb")

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson", "min_homology": 25,
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
                {"path": "donor2.gb", "role": "insert",
                 "amplify": [301, 600], "strand": 1},
            ],
        }).json()

    assert plan["products"], plan.get("warnings")
    product = plan["products"][0]
    assert len(product["provenance"]) == 3
    assert [s["homology"] for s in product["seams"]] == [25, 25, 25]
    # One tail per junction: the oligo facing another amplicon carries none.
    assert sorted(len(p["tail"]) for p in plan["primers"]) == [0, 25, 25, 25]


def test_a_linear_donor_cannot_be_amplified_round_its_own_end(tmp_path):
    """A wrapping range on a linear file used to raise straight out of the
    coordinate helpers, so the browser got a 500 and no explanation."""
    _cloning_workspace(tmp_path)
    _write(tmp_path / "part.gb", "part", "ACGT" * 150)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        answer = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "part.gb", "role": "insert",
                 "amplify": [400, 100], "strand": 1},
            ],
        })

    assert answer.status_code == 400
    assert "linear" in answer.json()["detail"]


def test_a_fusion_that_keeps_its_first_stop_codon_is_not_in_frame(tmp_path):
    """Forgetting to drop the tag's stop codon is the classic way to build a
    construct that is in frame on paper and makes half a protein."""
    import random

    from slothgene.assembly.ligation import Part, ligate
    from slothgene.seq.dseq import Dseq
    from slothgene.seq.feature import Feature
    from slothgene.web.api import _seam_frame

    random.seed(5)
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
             if a + b + c not in ("TAA", "TAG", "TGA")]
    codons = lambda k: "".join(random.choice(sense) for _ in range(k))

    for keeps_stop, expected in ((True, "stop_codon"), (False, "in_frame")):
        head = "ATG" + codons(29) + ("TAA" if keeps_stop else codons(1))
        linker = codons(4)                      # 12 bp, so the frame holds
        tail = "ATG" + codons(30)
        sequence = head + linker + tail
        part = Part(name="one", seq=Dseq.from_string(sequence), features=[
            Feature.from_span("tag", 0, len(head), len(sequence), type="CDS"),
            Feature.from_span("orf", len(head) + len(linker), len(sequence),
                              len(sequence), type="CDS"),
        ])
        product = ligate([part]).circular[0]
        frame = _seam_frame(product, len(head))
        assert frame["status"] == expected, keeps_stop
        assert frame["linker"] == 12


def test_reverse_strand_codons_are_placed_at_their_leftmost_base(tmp_path):
    """Codons read right to left, but they are drawn left to right.

    Reporting the first base read puts every box two columns off.
    """
    import random

    from slothgene.assembly.ligation import Part, ligate
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.dseq import Dseq
    from slothgene.seq.feature import Feature
    from slothgene.web.api import _seam_frame

    random.seed(5)
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
             if a + b + c not in ("TAA", "TAG", "TGA")]
    codons = lambda k: "".join(random.choice(sense) for _ in range(k))

    forward = ("ATG" + codons(29) + codons(1)) + codons(4) + ("ATG" + codons(30))
    sequence = reverse_complement(forward)
    n = len(sequence)
    head_len, linker_len = 93, 12
    part = Part(name="one", seq=Dseq.from_string(sequence), features=[
        Feature.from_span("tag", n - head_len, n, n, type="CDS", strand=-1),
        Feature.from_span("orf", 0, n - head_len - linker_len, n,
                          type="CDS", strand=-1),
    ])
    product = ligate([part]).circular[0]
    frame = _seam_frame(product, n - head_len - linker_len)

    assert frame["strand"] == -1 and frame["upstream"] == "tag"
    places = [c["at"] for c in frame["codons"]]
    assert places == sorted(places, reverse=True)
    # Each box spans [at, at + 3): the leftmost base, not the first one read.
    assert all(a - b == 3 for a, b in zip(places, places[1:]))
    assert min(places) >= 1


def test_a_gibson_seam_shows_the_shared_stretch_and_its_codons(tmp_path):
    """A Gibson junction is not a cut: the exonuclease chews both 5' ends
    back, so over the shared stretch Watson belongs to one piece and Crick
    to the other.

    Drawn as a point, the fusion codons fall outside the window and the
    reading-frame boxes cannot be placed at all.
    """
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson", "min_homology": 25,
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        }).json()

    seam = next(s for s in plan["products"][0]["seams"] if s["frame"])
    assert seam["homology"] == 25
    # The shared stretch is the step between the two strands.
    assert seam["watson_col"] - seam["crick_col"] == 25
    assert len(seam["top"]) == 25 + 2 * 10
    assert all(c["src"] == "up" for c in seam["top"][:seam["watson_col"]])
    assert all(c["src"] == "down" for c in seam["bottom"][seam["crick_col"]:])
    # Every codon the frame check reports has to be somewhere on show.
    columns = {c["at"] for c in seam["top"]}
    assert seam["frame"]["codons"]
    assert all(c["at"] in columns for c in seam["frame"]["codons"])


def test_golden_gate_takes_two_amplified_inserts(tmp_path):
    """With three parts, the middle junction has no vector end to copy.

    Both amplicons have to agree on an overhang of their own, and it must
    not collide with either of the vector's -- in either reading, or the
    parts assemble in the wrong order.
    """
    import random

    from slothgene.io import genbank
    from slothgene.seq.feature import Feature
    from slothgene.seq.record import Record

    _cloning_workspace(tmp_path)
    random.seed(31)
    j = lambda n: _clean(n, random)
    second = j(300) + "ATG" + j(294) + "TAA" + j(400)
    record = Record.from_string(second, name="donor2", circular=True)
    record.features.append(
        Feature.from_span("ORF2", 300, 600, len(second), type="CDS"))
    genbank.write(record, tmp_path / "donor2.gb")

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "dest.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "golden_gate", "enzyme": "BsaI",
            "pieces": [
                {"path": "dest.gb", "role": "vector", "fragment": None},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
                {"path": "donor2.gb", "role": "insert",
                 "amplify": [301, 600], "strand": 1},
            ],
        }).json()

    assert plan["products"], plan.get("warnings")
    product = plan["products"][0]
    assert len(product["provenance"]) == 3
    assert [s["seal"] for s in product["seams"]] == ["sealed"] * 3
    overhangs = [s["overhang"] for s in product["seams"]]
    assert len(set(overhangs)) == 3, "every junction needs its own overhang"
    assert all("GGTCTC" in p["tail"] for p in plan["primers"])
    # The two facing primers carry the same designed overhang, each way round.
    from slothgene.seq.coords import reverse_complement
    facing = [p["tail"][-4:] for p in plan["primers"]]
    assert reverse_complement(facing[1]) == facing[2]


def test_golden_gate_mixes_a_precloned_part_with_an_amplified_one(tmp_path):
    """Three parts, and the destination vector is not either neighbour of
    the amplicon.

    Copying the vector's overhangs onto both its primers puts the parts in
    the wrong order, or stops them closing at all: each tail has to carry
    the end it is actually going to meet.
    """
    import random

    from slothgene.io import genbank
    from slothgene.seq.coords import reverse_complement
    from slothgene.seq.record import Record

    _cloning_workspace(tmp_path)
    random.seed(37)
    j = lambda n: _clean(n, random)
    # dest presents AATG on its right and TTCT on its left, so the chain is
    # dest -> part (AATG..GGCA) -> amplicon (GGCA..TTCT) -> dest
    part = (j(600) + "GGTCTC" + "A" + "AATG" + j(400) + "GGCA" + "A"
            + reverse_complement("GGTCTC") + j(500))
    genbank.write(Record.from_string(part, name="part", circular=True),
                  tmp_path / "part.gb")

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "dest.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "golden_gate", "enzyme": "BsaI",
            "pieces": [
                {"path": "dest.gb", "role": "vector", "fragment": None},
                {"path": "part.gb", "role": "insert", "fragment": None},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        }).json()

    assert plan["warnings"] == []
    product = plan["products"][0]
    assert len(product["provenance"]) == 3
    assert [s["seal"] for s in product["seams"]] == ["sealed"] * 3
    assert sorted(s["overhang"] for s in product["seams"]) == [
        "5'AATG", "5'GGCA", "5'TTCT"]
    # The amplicon's tails carry its own neighbours' ends, not the vector's.
    tails = [p["tail"][-4:] for p in plan["primers"]]
    assert tails[0] == "GGCA"
    assert reverse_complement(tails[1]) == "TTCT"


@pytest.mark.parametrize("enzyme,says", [
    ("NotAnEnzyme", "no enzyme"),
    ("EcoRI", "Type IIS"),
])
def test_golden_gate_refuses_a_wrong_enzyme_with_a_reason(
        tmp_path, enzyme, says):
    """A name nobody recognises, or one that cuts inside its own site, used
    to come back as a 500 with a stack trace."""
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1",
                    raise_server_exceptions=False) as client:
        doc_id = client.post(
            "/api/open", json={"path": "dest.gb"}).json()["doc_id"]
        answer = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "golden_gate", "enzyme": enzyme,
            "pieces": [
                {"path": "dest.gb", "role": "vector", "fragment": None},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        })

    assert answer.status_code == 400
    assert says in answer.json()["detail"]


@pytest.mark.parametrize("pad,expected", [
    (0, "in_frame"), (1, "frameshift"), (2, "frameshift"),
])
def test_two_cds_overlapping_inside_a_gibson_arm_are_still_checked(
        pad, expected):
    """The shared stretch belongs to both pieces, so the upstream CDS can
    reach past where the downstream one starts.

    Read as a gap that number is negative, which wraps to most of the
    molecule and the frame was simply never checked.
    """
    import random

    from slothgene.assembly.gibson import Overlap
    from slothgene.assembly.ligation import Part, ligate
    from slothgene.seq.dseq import Dseq
    from slothgene.seq.feature import Feature
    from slothgene.web.api import _seam_frame

    random.seed(9)
    sense = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
             if a + b + c not in ("TAA", "TAG", "TGA")]
    codons = lambda k: "".join(random.choice(sense) for _ in range(k))

    # A real Gibson arm is 25 bp -- not a multiple of three, which is what
    # makes the shared bases impossible to ignore in the arithmetic.
    head = "ATG" + codons(20) + "A" * pad
    arm = codons(8) + "A"                # 25 bp, shared by both pieces
    tail = codons(30)
    sequence = head + arm + tail
    assert len(arm) == 25
    part = Part(name="one", seq=Dseq.from_string(sequence), features=[
        Feature.from_span("tag", 0, len(head) + len(arm), len(sequence),
                          type="CDS"),
        Feature.from_span("orf", len(head), len(sequence), len(sequence),
                          type="CDS"),
    ])
    product = ligate([part]).circular[0]
    product.overlaps = [Overlap("a", "b", len(arm), arm, 60.0)]

    frame = _seam_frame(product, len(head), homology=len(arm))
    assert frame is not None, "an overlap is not a negative gap"
    assert frame["status"] == expected
    assert frame["shift"] == pad


def test_a_saved_construct_carries_the_oligos_that_make_it(tmp_path):
    """Designing primers and then saving the plasmid used to lose them.

    The construct and the two tubes you have to order are one answer; the
    file is no use without them.
    """
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        }).json()
        designed = {p["name"]: p["sequence"] for p in plan["primers"]}
        saved = client.post("/api/assemble/save", json={
            "doc_id": doc_id, "index": 0, "name": "fusion"}).json()
        reopened = client.post(
            "/api/open", json={"path": saved["path"]}).json()["doc_id"]
        state = client.get(f"/api/doc/{reopened}/features").json()

    assert len(designed) == 2
    carried = {p["name"]: p for p in state["primers"]}
    assert set(carried) == set(designed)
    for name, oligo in designed.items():
        assert carried[name]["sequence"] == oligo
        # and each one is placed, so it draws on the map and the sequence
        assert carried[name]["sites"], name


def test_a_clipped_cds_says_where_its_frame_picks_up(plasmid):
    """A piece of a gene is not the gene.

    Left with the stored translation, a 127 bp fragment of a CDS reports
    all 317 residues of the protein it came from -- and without a new
    codon_start, whatever survived reads in the wrong frame.
    """
    from slothgene.enzymes.digest import digest

    # The longest CDS carrying a stored protein, whatever it happens to be.
    whole = max((f for f in plasmid.features
                 if f.type == "CDS" and f.qualifiers.get("translation")),
                key=len)

    pieces = []
    for fragment in digest(plasmid, ["AfeI"]).fragments:
        part = next((f for f in fragment.features if f.name == whole.name), None)
        if part is None or len(part) == len(whole):
            continue
        pieces.append((part, fragment))

    assert len(pieces) == 2, "the cut should leave two pieces of it"
    for part, fragment in pieces:
        assert "translation" not in part.qualifiers
        assert part.qualifiers["slothgene_truncated"] == "true"
        residues = part.translation(fragment.seq.watson)
        start = int(part.qualifiers.get("codon_start", 1) or 1)
        assert len(residues) == (len(part) - start + 1) // 3
    # The piece that lost its 5' end carries the frame it now starts in.
    lost_start = max(pieces, key=lambda p: len(p[0]))[0]
    assert lost_start.qualifiers["codon_start"] == 3


def test_saving_keeps_an_oligo_that_binds_nothing_on_the_product(tmp_path):
    """A tailed or mutagenic primer need not anneal to the thing it built.

    That branch was never taken by the happy path, so the name it needed
    was never imported and saving raised rather than answering.
    """
    _cloning_workspace(tmp_path)
    app = create_app(tmp_path)

    with TestClient(app, base_url="http://127.0.0.1",
                    raise_server_exceptions=False) as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ],
        })
        app.state.workspace.get(doc_id).planned_primers.append(
            {"name": "binds_nothing", "sequence": "T" * 22})
        answer = client.post("/api/assemble/save", json={
            "doc_id": doc_id, "index": 0, "name": "fusion"})
        assert answer.status_code == 200, answer.text
        reopened = client.post(
            "/api/open", json={"path": answer.json()["path"]}).json()["doc_id"]
        carried = client.get(f"/api/doc/{reopened}/features").json()["primers"]

    names = {p["name"]: p for p in carried}
    assert "binds_nothing" in names
    assert names["binds_nothing"]["sequence"] == "T" * 22
    assert names["binds_nothing"]["sites"] == []
    assert {"donor_F", "donor_R"} <= set(names)


def test_a_product_knows_its_parents_and_which_stretch_came_from_which(tmp_path):
    """History View rests on this: lineage and origins travel in the file."""
    import shutil

    folder = tmp_path / "my plasmids"          # a space, to prove the encoding
    folder.mkdir()
    shutil.copy(ADDGENE_83481, folder / "demo.dna")
    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        parent = "my plasmids/demo.dna"
        doc_id = client.post("/api/open", json={"path": parent}).json()["doc_id"]
        plan = client.post("/api/assemble", json={
            "doc_id": doc_id, "method": "ligation", "enzymes": ["BamHI"]}).json()
        client.post("/api/assemble/save", json={
            "doc_id": doc_id, "index": 0, "name": "child"})

        def lineage(path):
            opened = client.post("/api/open", json={"path": path}).json()["doc_id"]
            return opened, client.get(f"/api/doc/{opened}/lineage").json()

        child_id, tree = lineage("my plasmids/child.gb")
        assert [p["path"] for p in tree["parents"]] == [parent]
        assert tree["parents"][0]["missing"] is False
        assert tree["parents"][0]["parents"] == []        # a root: no ancestors
        assert tree["how"].startswith("ligation after BamHI")
        # the pieces tile the product end to end
        origins = tree["origins"]
        assert origins[0]["start"] == 1
        assert origins[-1]["end"] == plan["products"][0]["length"]
        assert all(b["start"] == a["end"] + 1 for a, b in zip(origins, origins[1:]))

        # looking up the family tree must not write into the parent's history
        actions = [e["action"] for e in
                   client.get(f"/api/doc/{doc_id}/history").json()["history"]]
        assert actions.count("opened") == 1

        # parents survive the product being edited and saved again...
        client.post("/api/primers/add", json={
            "doc_id": child_id, "start": 100, "end": 123, "strand": 1, "name": "p1"})
        resaved = client.post("/api/doc/save", json={"doc_id": child_id}).json()
        assert [p["path"] for p in lineage(resaved["path"])[1]["parents"]] == [parent]

        # ...and a parent that has gone is reported, not an error, under the
        # same name it had while it was there -- the path says which file to
        # put back.
        (folder / "demo.dna").unlink()
        gone = lineage("my plasmids/child.gb")[1]["parents"][0]
        assert gone["missing"] is True
        assert gone["name"] == "demo"
        assert gone["path"] == "my plasmids/demo.dna"


def test_a_pcr_step_keeps_its_primers(client, doc_id):
    design = client.post("/api/primers/design", json={
        "doc_id": doc_id, "start": 2000, "end": 2600}).json()
    pair = design["pairs"][0]
    fwd, rev = pair["forward"]["sequence"], pair["reverse"]["sequence"]
    client.post("/api/pcr", json={"doc_id": doc_id, "forward": fwd, "reverse": rev})
    history = client.get(f"/api/doc/{doc_id}/history").json()["history"]
    step = [e for e in history if e["action"] == "simulated a PCR"][-1]
    # Structured, not buried in the prose: the pair is the half of a PCR a
    # list of product sizes cannot give you back.
    assert [o["sequence"] for o in step["oligos"]] == [fwd, rev]
    assert [o["name"] for o in step["oligos"]] == ["forward", "reverse"]

    # and it survives the round trip through the file's own comment
    saved = client.post("/api/doc/save", json={"doc_id": doc_id}).json()["path"]
    back = client.post("/api/open", json={"path": saved}).json()["doc_id"]
    again = client.get(f"/api/doc/{back}/history").json()["history"]
    kept = [e for e in again if e["action"] == "simulated a PCR"][-1]
    assert [o["sequence"] for o in kept["oligos"]] == [fwd, rev]


def test_a_product_remembers_every_file_it_was_made_from(tmp_path):
    """Lineage, not one line of prose.

    A construct two cloning steps deep has to name both of its parents and
    their parents, so the tree can be walked back to the files it started
    from -- and say plainly when one of them is no longer there.
    """
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        def clone_and_save(doc_id, vector, name, method="ligation", **extra):
            plan = client.post("/api/clone", json={
                "doc_id": doc_id, "method": method,
                "pieces": [
                    {"path": vector, "role": "vector",
                     "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                    {"path": "donor.gb", "role": "insert",
                     "amplify": [401, 1000], "strand": 1},
                ], **extra}).json()
            assert plan.get("products"), plan.get("warnings")
            return client.post("/api/assemble/save", json={
                "doc_id": doc_id, "index": 0, "name": name}).json()["path"]

        first = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        gen1 = clone_and_save(first, "vec.gb", "gen1")

        second = client.post("/api/open", json={"path": gen1}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": second, "method": "gibson", "min_homology": 25,
            "pieces": [
                {"path": gen1, "role": "vector",
                 "enzymes": ["EcoRI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 900], "strand": 1},
            ]}).json()
        assert plan.get("products"), plan.get("warnings")
        gen2 = client.post("/api/assemble/save", json={
            "doc_id": second, "index": 0, "name": "gen2"}).json()["path"]

        doc_id = client.post("/api/open", json={"path": gen2}).json()["doc_id"]
        tree = client.get(f"/api/doc/{doc_id}/lineage").json()

        assert tree["name"] == "gen2" and not tree["missing"]
        assert tree["how"].startswith("Gibson assembly")
        assert tree["origins"], "which stretch came from which piece"
        parents = {p["name"]: p for p in tree["parents"]}
        assert set(parents) == {"gen1", "donor"}
        assert {g["name"] for g in parents["gen1"]["parents"]} == {"vec", "donor"}
        assert parents["gen1"]["how"].startswith("cloning of")
        # the oldest files have no parents of their own, and are not missing
        assert parents["donor"]["parents"] == []
        assert not parents["donor"]["missing"]

        # A parent that has been moved away is named, and marked gone.
        (tmp_path / "donor.gb").unlink()
        again = client.get(f"/api/doc/{doc_id}/lineage").json()

    gone = {p["name"]: p for p in again["parents"]}["donor"]
    assert gone["missing"] and gone["parents"] == []
    assert again["name"] == "gen2"


def test_a_saved_product_records_the_oligos_and_pieces_that_made_it(tmp_path):
    """The step that made a construct is the one worth asking about.

    Its first history line has to carry both the oligos to order again and
    which stretch of the product came from which piece -- without disturbing
    the parent links that sit beside it.
    """
    _cloning_workspace(tmp_path)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "vec.gb"}).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "ligation",
            "pieces": [
                {"path": "vec.gb", "role": "vector",
                 "enzymes": ["EcoRI", "BamHI"], "fragment": 0},
                {"path": "donor.gb", "role": "insert",
                 "amplify": [401, 1000], "strand": 1},
            ]}).json()
        designed = {p["name"]: p["sequence"] for p in plan["primers"]}
        saved = client.post("/api/assemble/save", json={
            "doc_id": doc_id, "index": 0, "name": "product"}).json()["path"]

        back = client.post("/api/open", json={"path": saved}).json()["doc_id"]
        history = client.get(f"/api/doc/{back}/history").json()["history"]
        tree = client.get(f"/api/doc/{back}/lineage").json()

    made = next(e for e in history if e["action"].startswith("assembled from"))
    assert {o["name"]: o["sequence"] for o in made["oligos"]} == designed

    # the pieces, in the product's own coordinates, tiling it end to end
    spans = sorted((m["start"], m["end"]) for m in made["marks"])
    assert spans[0][0] == 1
    assert spans[-1][1] == tree["length"]
    assert all(a[1] + 1 == b[0] for a, b in zip(spans, spans[1:]))
    # Labels are written without spaces so GenBank can wrap between marks;
    # the legend puts them back.
    assert {m["label"].split("_")[0] for m in made["marks"]} == {"vec", "donor"}

    # and the oligos riding on that line did not disturb the parent links
    assert {p["name"] for p in tree["parents"]} == {"vec", "donor"}
    assert not any(p["missing"] for p in tree["parents"])


def test_a_saved_products_oligos_and_pieces_survive_genbank_wrapping(tmp_path):
    """The record of how a construct was made has to reopen unharmed.

    Biopython wraps a COMMENT at ~67 columns.  Tailed Gibson primers are
    longer than that on their own, and so are the part labels once a file
    name with hyphens is in them, so both land on lines of their own and the
    wrap falls between them -- or inside what should still be one record.
    """
    import random

    random.seed(13)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    plasmid = j(4000)
    # hyphenated, like anything downloaded from Addgene
    _write(tmp_path / "addgene-83481-pCW-Cas9.gb",
           "addgene-83481-pCW-Cas9", plasmid, circular=True)
    _write(tmp_path / "zim3-donor.gb", "zim3-donor", j(1500), circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "addgene-83481-pCW-Cas9.gb"}
        ).json()["doc_id"]
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson", "min_homology": 40,
            "pieces": [
                {"path": "addgene-83481-pCW-Cas9.gb",
                 "remove": [1000, 1500], "role": "vector"},
                {"path": "zim3-donor.gb", "amplify": [200, 800],
                 "role": "insert"},
            ],
        }).json()
        designed = {p["name"]: p["sequence"] for p in plan["primers"]}
        saved = client.post("/api/assemble/save", json={
            "doc_id": doc_id, "index": 0, "name": "zim3-in-pCW",
        }).json()["path"]

        comment = [line.strip() for line in (tmp_path / saved).read_text()
                   .split("COMMENT")[1].split("FEATURES")[0].splitlines()
                   if line.strip()]
        first = next(i for i, l in enumerate(comment)
                     if l.startswith("slothgene:"))
        assert not comment[first + 1].startswith("slothgene"), \
            "the entry has to wrap for this test to mean anything"
        assert max(len(f"{n}:{s}") for n, s in designed.items()) > 67

        back = client.post("/api/open", json={"path": saved}).json()["doc_id"]
        history = client.get(f"/api/doc/{back}/history").json()["history"]

    made, = [e for e in history if e["action"].startswith("assembled from")]
    # Both parents named in the step itself, not only in the links below it.
    assert "addgene-83481-pCW-Cas9.gb" in made["action"]
    assert "zim3-donor.gb" in made["action"]
    assert {o["name"]: o["sequence"] for o in made["oligos"]} == designed
    # The pieces tile the product end to end, hyphens in their labels intact.
    assert [m["start"] for m in made["marks"]] == \
        [1] + [m["end"] + 1 for m in made["marks"][:-1]]
    assert max(m["end"] for m in made["marks"]) == plan["products"][0]["length"]
    assert any("addgene-83481-pCW-Cas9" in m["label"] for m in made["marks"])


def test_a_step_that_only_used_oligos_keeps_them_through_a_save(tmp_path):
    """An entry with no prose of its own still has to keep its primers.

    The oligos ride after the detail, which was written only when there was
    a detail to separate -- so a step recorded as nothing but its pair came
    back with the whole oligo block read as part of its name.
    """
    from slothgene.io import genbank
    from slothgene.seq.record import Record
    from slothgene.web.server import Document

    record = Record.from_string("ATGC" * 50, name="bare", circular=True)
    doc = Document(doc_id="x", path=tmp_path / "bare.gb", record=record, mtime=0.0)
    doc.note("simulated a PCR", oligos=[
        {"name": "zim3-donor_F", "sequence": "TTAATT" + "ACGT" * 18},
        {"name": "zim3-donor_R", "sequence": "GGCCGG" + "TTGC" * 18},
    ])
    designed = [dict(o) for o in doc.history[0]["oligos"]]
    record.annotations["comment"] = "\n".join(doc.note_lines())
    genbank.write(record, tmp_path / "bare.gb")

    reopened = Document(doc_id="y", path=tmp_path / "bare.gb",
                        record=genbank.read(tmp_path / "bare.gb"), mtime=0.0)
    reopened.load_history()
    entry, = reopened.history
    assert entry["action"] == "simulated a PCR"
    assert entry["oligos"] == designed


def test_two_long_oligos_in_a_row_do_not_bleed_into_each_other(tmp_path):
    """Each oligo is one space-free token, so the wrap falls between them.

    Written as ``name:SEQUENCE`` a tailed Gibson primer is longer than a
    GenBank comment line on its own, and two of them land one after the
    other -- which is where a reader that stitched loose words back together
    would read the first one's 3' tail as the second one's name.
    """
    from slothgene.io import genbank
    from slothgene.seq.record import Record
    from slothgene.web.server import Document

    forward = "TTAATTGAATTCGGTACCGCTAGCGGATCC" + "ACGTTGCA" * 6     # 78 nt
    reverse = "TTAATTGGATCCAAGCGCGATATACGTAAT" + "TTGCAACG" * 6     # 78 nt
    label = "addgene-83481-pCW-Cas9"

    record = Record.from_string("ATGC" * 50, name="h", circular=True)
    doc = Document(doc_id="x", path=tmp_path / "h.gb", record=record, mtime=0.0)
    doc.note("assembled from addgene-83481-pCW-Cas9.gb, zim3-donor.gb",
             "Gibson assembly",
             marks=[{"start": 1, "end": 11684, "label": label},
                    {"start": 11685, "end": 12000, "label": "zim3-donor_PCR"}],
             oligos=[{"name": "addgene-83481-pCW_F", "sequence": forward},
                     {"name": "addgene-83481-pCW_R", "sequence": reverse}])
    record.annotations["comment"] = "\n".join(doc.note_lines())
    genbank.write(record, tmp_path / "h.gb")

    lines = [l.strip() for l in (tmp_path / "h.gb").read_text()
             .split("COMMENT")[1].split("FEATURES")[0].splitlines() if l.strip()]
    first = next(i for i, l in enumerate(lines) if l.startswith("slothgene:"))
    assert not lines[first + 1].startswith("slothgene"), \
        "the entry has to wrap for this test to mean anything"

    back = Document(doc_id="y", path=tmp_path / "h.gb",
                    record=genbank.read(tmp_path / "h.gb"), mtime=0.0)
    back.load_history()
    entry, = back.history
    assert entry["action"] == \
        "assembled from addgene-83481-pCW-Cas9.gb, zim3-donor.gb"
    assert entry["detail"] == "Gibson assembly"
    assert entry["oligos"] == [
        {"name": "addgene-83481-pCW_F", "sequence": forward},
        {"name": "addgene-83481-pCW_R", "sequence": reverse}]
    assert entry["marks"] == [
        {"start": 1, "end": 11684, "label": label},
        {"start": 11685, "end": 12000, "label": "zim3-donor_PCR"}]


def test_a_hash_in_a_file_name_survives_being_dropped_from_the_cache(tmp_path):
    """A document id carries its topology after a ``#``, and so can a name.

    Split at the first one, ``clone#1.gb`` reopened as the file ``clone`` --
    which does not exist -- so the design simply vanished once the cache had
    moved on to two dozen other files.
    """
    from urllib.parse import quote

    _write(tmp_path / "clone#1.gb", "clone#1", "ACGT" * 60, circular=True)

    app = create_app(tmp_path)
    with TestClient(app, base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "clone#1.gb", "circular": True}
        ).json()["doc_id"]
        app.state.workspace._cache.clear()           # as eviction would
        # Percent-encoded, as the browser encodes it: a bare "#" in a URL is
        # the start of a fragment and never reaches the server at all.
        quoted = quote(doc_id, safe="")
        again = client.get(f"/api/doc/{quoted}/features")
        assert again.status_code == 200, again.text
        sequence = client.get(f"/api/doc/{quoted}/sequence")
        assert sequence.json()["sequence"] == "ACGT" * 60
        # Reopened, not quietly turned into a linear molecule by the flag
        # that rides after the same "#".
        assert client.post("/api/open", json={"path": "clone#1.gb"}
                           ).json()["circular"]
        digest = client.post("/api/digest", json={
            "doc_id": doc_id, "enzymes": ["EcoRI"]})
        assert digest.status_code == 200, digest.text


def test_saving_twice_in_one_second_does_not_reopen_the_older_file(tmp_path):
    """Second-resolution ids made two saves of a file the same document.

    Writing a design and opening it again takes a few milliseconds, so the
    second save and the first shared an id -- and what came back was the
    file as it had been before the edit, with no sign anything was wrong.
    """
    _write(tmp_path / "v.gb", "v", "ACGT" * 60, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "v.gb"}).json()["doc_id"]
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": "ACGTACGTACGTACGTACGT", "name": "p1"})
        saved = client.post(
            "/api/doc/save", json={"doc_id": doc_id}).json()["path"]
        first = client.post("/api/open", json={"path": saved}).json()["doc_id"]
        assert [p["name"] for p in client.get(
            f"/api/doc/{first}/features").json()["primers"]] == ["p1"]

        # Edit the original again and save over the same sidecar, all well
        # inside one second: this is the pair that used to collide.
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": "TTGCTTGCTTGCTTGCTTGC", "name": "p2"})
        client.post("/api/doc/save", json={"doc_id": doc_id})
        again = client.post("/api/open", json={"path": saved}).json()["doc_id"]
        held = client.get(f"/api/doc/{again}/features").json()

    assert sorted(p["name"] for p in held["primers"]) == ["p1", "p2"]


def test_a_fragment_runs_from_one_cut_up_to_the_base_before_the_next(tmp_path):
    """What the map lets you pick between two cut sites has to be a fragment.

    A cut is reported by the base it falls in front of, so the piece between
    two of them ends one base short of the second.  Off by one here and
    picking an AgeI-NheI piece off the map gives a sequence the digest it
    was read from never produces.
    """
    import random

    random.seed(17)
    for _ in range(200):
        plasmid = "".join(random.choice("ACGT") for _ in range(3000))
        plasmid = (plasmid[:400] + "GCTAGC" + plasmid[406:1500]
                   + "TCTAGA" + plasmid[1506:])
        if plasmid.count("GCTAGC") == 1 and plasmid.count("TCTAGA") == 1:
            break
    _write(tmp_path / "v.gb", "v", plasmid, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "v.gb"}).json()["doc_id"]
        cut = client.post("/api/digest", json={
            "doc_id": doc_id, "enzymes": ["NheI", "XbaI"]}).json()

    n = len(plasmid)
    cuts = sorted(s["cut"] for s in cut["sites"])
    assert len(cuts) == 2, cut["sites"]
    spans = sorted((f["start"], f["end"]) for f in cut["fragments"])
    # Each piece starts on a cut and stops one base before the next one round.
    for i, here in enumerate(cuts):
        following = cuts[(i + 1) % len(cuts)]
        assert (here, (following - 2) % n + 1) in spans, (here, following, spans)
    assert sum(f["length"] for f in cut["fragments"]) == n


def test_the_cutter_list_reports_where_each_enzyme_actually_cuts(tmp_path):
    """The map draws cuts, not recognition sites.

    For most enzymes the two are a base or two apart and the difference
    hides; a Type IIS enzyme reads one place and cuts another, so a site
    position drawn as a cut lands somewhere the molecule is not severed.
    """
    import random
    from urllib.parse import quote

    random.seed(23)
    for _ in range(200):
        plasmid = "".join(random.choice("ACGT") for _ in range(2500))
        # BsaI reads GGTCTC and cuts one base further on, then four beyond
        plasmid = plasmid[:800] + "GGTCTC" + plasmid[806:]
        if plasmid.count("GGTCTC") == 1 and plasmid.count("GAGACC") == 0:
            break
    _write(tmp_path / "v.gb", "v", plasmid, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "v.gb"}).json()["doc_id"]
        quoted = quote(doc_id, safe="")
        single = {e["enzyme"]: e for e in client.get(
            f"/api/doc/{quoted}/cutters?max_sites=2").json()["by_count"]["1"]}
        cut = client.post("/api/digest", json={
            "doc_id": doc_id, "enzymes": ["BsaI"]}).json()

    assert "BsaI" in single, sorted(single)
    listed = single["BsaI"]
    assert listed["positions"] == [801]                  # where it reads
    assert listed["cuts"] == [s["cut"] for s in cut["sites"]]
    # ...which is not the same base, and that is the whole point.
    assert listed["cuts"] != listed["positions"]
    # Every single cutter the list names gives exactly one cut position.
    assert all(len(e["cuts"]) == 1 for e in single.values())


def test_a_digest_reports_where_each_strand_breaks(tmp_path):
    """The sequence view draws the step between the two breaks.

    One position cannot show it: an overhang *is* the distance between where
    the top strand is severed and where the bottom one is, and its sign is
    what makes it 5' rather than 3'.
    """
    # NheI G^CTAGC (5', 4), SacI GAGCT^C (3', 4), HincII GTY^RAC (blunt)
    plasmid = ("TTACGTTAGCTTGCAGTCAG" + "GCTAGC" + "ATCGGATTCCAAGTGCACTT"
               + "GAGCTC" + "TTGACCAATGCTGTACAGGT" + "GTCGAC"
               + "AACGTTCCAGGTTACGATCA")
    _write(tmp_path / "v.gb", "v", plasmid, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "v.gb"}).json()["doc_id"]
        sites = {s["enzyme"]: s for s in client.post("/api/digest", json={
            "doc_id": doc_id, "enzymes": ["NheI", "SacI", "HincII"],
        }).json()["sites"]}

    assert set(sites) == {"NheI", "SacI", "HincII"}, sorted(sites)
    for name, site in sites.items():
        # A 5' overhang leaves the bottom strand cut further along, a 3' one
        # the other way about, and that sign is the whole difference between
        # them -- which is why one cut position cannot say what happened.
        width = len(site["overhang"])
        expected = {"5'": width, "3'": -width, "blunt": 0}[site["overhang_type"]]
        assert site["crick"] - site["cut"] == expected, (name, site)
    assert sites["NheI"]["overhang_type"] == "5'"
    assert sites["SacI"]["overhang_type"] == "3'"
    assert sites["HincII"]["overhang_type"] == "blunt"


def test_a_primers_tail_is_the_front_of_what_was_typed(tmp_path):
    """The primer window splits an oligo at its tail, so the tail has to be
    the front of it.

    A Gibson overlap or a restriction site is added to the 5' end, where it
    anneals to nothing and is carried into the product anyway.  Reported
    from the other end -- or measured against the template rather than the
    oligo -- the window would colour the wrong half, and the half it got
    wrong is the half that decides where the product starts.
    """
    import random

    from slothgene.seq.coords import reverse_complement as rc

    random.seed(29)
    plasmid = "".join(random.choice("ACGT") for _ in range(2400))
    _write(tmp_path / "v.gb", "v", plasmid, circular=True)
    overlap = "GGATCCGGAGGAGGA"                  # BamHI plus a Gly-Gly linker
    forward = overlap + plasmid[600:624]
    reverse = overlap + rc(plasmid[1200:1224])

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "v.gb"}).json()["doc_id"]
        for name, sequence in (("tail_F", forward), ("tail_R", reverse)):
            client.post("/api/primers/add", json={
                "doc_id": doc_id, "sequence": sequence, "name": name})
        held = {p["name"]: p for p in client.get(
            f"/api/doc/{doc_id}/features").json()["primers"]}

    for name, sequence in (("tail_F", forward), ("tail_R", reverse)):
        primer = held[name]
        assert primer["sequence"] == sequence
        site = primer["sites"][0]
        # Whichever way round it primes, the tail is the start of the oligo.
        assert sequence.startswith(site["tail"]), (name, site)
        # ...and the rest of it is what anneals, with nothing unaccounted for.
        assert len(site["tail"]) + site["annealed"] == len(sequence), (name, site)
        # It never runs past the overlap, though it can stop short of it: a
        # tail whose last bases happen to match the template anneals there,
        # and the window should say so rather than call them unaligned.
        assert overlap.startswith(site["tail"]), (name, site)
        assert len(site["tail"]) >= len(overlap) - 2, (name, site)
    assert held["tail_F"]["sites"][0]["strand"] == 1
    assert held["tail_R"]["sites"][0]["strand"] == -1


def test_saving_into_a_read_only_folder_says_so(tmp_path):
    """A folder that will not take a file is not a bug in the tool.

    Plenty of real workspaces are read-only in places -- a synced drive, a
    copy off a share -- and the save came back as a bare 500, which reads
    as "slothgene is broken" rather than "chmod the folder".
    """
    import os
    import stat
    from urllib.parse import quote

    folder = tmp_path / "from a share"
    folder.mkdir()
    _write(folder / "v.gb", "v", "ACGT" * 60, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post(
            "/api/open", json={"path": "from a share/v.gb"}).json()["doc_id"]
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": "ACGTACGTACGTACGTACGT", "name": "p1"})
        os.chmod(folder, stat.S_IRUSR | stat.S_IXUSR)       # r-x, as it arrives
        try:
            refused = client.post("/api/doc/save", json={"doc_id": doc_id})
            history = client.get(
                f"/api/doc/{quote(doc_id, safe='')}/history").json()["history"]
        finally:
            os.chmod(folder, stat.S_IRWXU)                  # so tmp_path cleans up

    assert refused.status_code == 403, refused.text
    detail = refused.json()["detail"]
    assert "v.slothgene.gb" in detail and "from a share" in detail, detail
    assert "read-only" in detail, detail
    # And it does not claim to have saved something it could not write.
    assert not any(e["action"] == "saved a copy" for e in history), history


def test_deleting_a_file_removes_it_and_refuses_to_leave_the_workspace(tmp_path):
    """Delete is the one action in here with no undo, so its guards matter.

    A path from the client is a request, not an instruction: it has to stay
    inside the folder the app was pointed at, and a folder full of designs
    is not something to unlink because a right-click landed on it.
    """
    from urllib.parse import quote

    _write(tmp_path / "keep.gb", "keep", "ACGT" * 60, circular=True)
    _write(tmp_path / "scrap.gb", "scrap", "TTGC" * 60, circular=True)
    (tmp_path / "subfolder").mkdir()
    outside = tmp_path.parent / "not-in-the-workspace.gb"
    _write(outside, "outside", "AACC" * 60)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "scrap.gb"}).json()["doc_id"]
        escaping = client.post(
            "/api/file/delete", json={"path": "../not-in-the-workspace.gb"})
        folder = client.post("/api/file/delete", json={"path": "subfolder"})
        missing = client.post("/api/file/delete", json={"path": "never.gb"})
        gone = client.post("/api/file/delete", json={"path": "scrap.gb"})
        listed = [f["path"] for f in client.get("/api/workspace").json()["files"]]
        # The id of a file that is no longer there must not resurrect it.
        reopened = client.get(f"/api/doc/{quote(doc_id, safe='')}/features")

    assert escaping.status_code == 403, escaping.text
    assert folder.status_code == 400, folder.text
    assert missing.status_code == 404, missing.text
    assert gone.status_code == 200, gone.text
    assert outside.exists(), "a path outside the workspace was deleted"
    assert (tmp_path / "subfolder").is_dir()
    assert not (tmp_path / "scrap.gb").exists()
    assert (tmp_path / "keep.gb").exists()
    assert listed == ["keep.gb"], listed
    assert reopened.status_code == 404, reopened.text

def test_a_chosen_pair_makes_the_product_instead_of_a_designed_one(tmp_path):
    """Oligos already in the freezer are usually there for this construct.

    They were ordered with the arms this very join needs, so designing a
    second pair around the same region orders tubes that are already in the
    box -- and quietly builds a different product, 23 bp shorter in the case
    this came from, with the flanking enzyme sites gone.
    """
    import random

    from slothgene.seq.coords import reverse_complement as rc

    random.seed(31)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    vector = j(3000)
    donor = j(4000)
    _write(tmp_path / "vector.gb", "vector", vector, circular=True)
    _write(tmp_path / "donor.gb", "donor", donor, circular=True)

    # Opening the vector over 100-400 leaves it running vector[400:] +
    # vector[:99], so those are the two ends the insert has to reach.
    forward = vector[74:99] + donor[600:624]
    reverse = rc(vector[400:425]) + rc(donor[1200:1224])

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        donor_id = client.post("/api/open", json={"path": "donor.gb"}).json()["doc_id"]
        for name, seq in (("mine_F", forward), ("mine_R", reverse)):
            client.post("/api/primers/add", json={
                "doc_id": donor_id, "sequence": seq, "name": name})
        saved = client.post(
            "/api/doc/save", json={"doc_id": donor_id}).json()["path"]

        doc_id = client.post("/api/open", json={"path": "vector.gb"}).json()["doc_id"]
        body = {
            "doc_id": doc_id, "method": "gibson", "min_homology": 25,
            "pieces": [
                {"path": "vector.gb", "role": "vector", "remove": [100, 400]},
                {"path": saved, "role": "insert", "fragment": None,
                 "amplify": [601, 1224], "chosen_primers": ["mine_F", "mine_R"]},
            ]}
        plan = client.post("/api/clone", json=body).json()

        # Nothing was ordered for the insert: both its oligos already exist.
        designed = {q["name"] for q in plan["primers"]}
        assert designed == {"vector_FOR", "vector_REV"}, designed
        assert all(q["used"] for q in plan["chosen_primers"])
        # 25 + 624 + 25 of insert joined to 2,699 bp of opened vector, over
        # the two 25 bp arms the chosen oligos carry.
        assert [q["length"] for q in plan["products"]] == [3323], plan["products"]

        # Half a pair is not a pair: the planner designs one, with the arms.
        body["pieces"][1]["chosen_primers"] = ["mine_F"]
        fallback = client.post("/api/clone", json=body).json()
        assert any(q.get("tail") for q in fallback["primers"]), fallback["primers"]
        assert not any(q["used"] for q in fallback["chosen_primers"])


def test_the_app_reports_a_fingerprint_of_what_the_browser_runs(tmp_path):
    """A tab open since yesterday looks exactly like one opened just now.

    This tool rewrites its own static files while it is running, so the page
    needs some way to notice that what it loaded is no longer what the
    server has -- otherwise a feature that is there "does not work".
    """
    import time

    from pathlib import Path as _Path

    app = create_app(tmp_path)
    with TestClient(app, base_url="http://127.0.0.1") as client:
        first = client.get("/api/version").json()["static"]
        assert first and client.get("/api/version").json()["static"] == first

        static = _Path(__file__).resolve().parent.parent / "slothgene/web/static"
        marker = static / "app.js"
        was = marker.stat().st_mtime_ns
        try:
            # a rebuild in place, as editing the file is
            import os
            os.utime(marker, ns=(was + 1_000_000_000, was + 1_000_000_000))
            changed = client.get("/api/version").json()["static"]
        finally:
            os.utime(marker, ns=(was, was))

    assert changed != first, "touching a served file must change the fingerprint"


def test_a_server_running_older_code_than_the_disk_says_so(tmp_path, monkeypatch):
    """Reloading the page cannot fix a server, and looks identical to a cure.

    Python reads a module once, so a server left running keeps answering
    with whatever was on disk when it started -- and a field added since is
    dropped from the request before anything sees it, with no error.  That
    is indistinguishable from "the feature does not work" unless the app
    says which of the two is stale.
    """
    from slothgene.web import api as api_module

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        monkeypatch.setattr(api_module, "_STARTED", 0.0)        # started long ago
        assert client.get("/api/version").json()["server_stale"] is True
        monkeypatch.setattr(api_module, "_STARTED", 1e12)       # started just now
        assert client.get("/api/version").json()["server_stale"] is False


def test_an_unknown_field_from_a_newer_page_is_dropped_not_refused(tmp_path):
    """Which is why the page has to ask, rather than wait to be told.

    Pydantic ignores what it does not know, so a request from a newer page
    is answered as if the field had never been sent.  Pinning it here says
    the quiet failure is the framework's behaviour and not a bug to hunt.
    """
    from slothgene.web.api import ClonePiece

    piece = ClonePiece(path="v.gb", a_field_added_next_year=["x"])
    assert not hasattr(piece, "a_field_added_next_year")


def test_the_page_and_its_scripts_are_both_served_no_cache(client):
    """A cached page against fresh scripts disagree, and the page wins.

    The scripts said ``no-cache`` and the page that loads them did not, so a
    reload fetched new JavaScript into yesterday's HTML -- and the new code
    went looking for elements that were not there.
    """
    for path in ("/", "/static/app.js"):
        assert client.get(path).headers["cache-control"] == "no-cache", path


def test_an_oligo_can_be_edited_in_place_rather_than_cloned(tmp_path):
    """A typo in a primer should not leave two primers behind.

    Re-adding a corrected oligo keeps the wrong one on the design under its
    own name, where a cloning plan can still pick it; editing replaces the
    entry, and moves its arrow with it.
    """
    import random

    random.seed(11)
    plasmid = "".join(random.choice("ACGT") for _ in range(2000))
    _write(tmp_path / "p.gb", "p", plasmid, circular=True)

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        doc_id = client.post("/api/open", json={"path": "p.gb"}).json()["doc_id"]
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": plasmid[100:130], "name": "typo"})

        done = client.post("/api/primers/update", json={
            "doc_id": doc_id, "name": "typo", "rename": "fixed",
            "sequence": plasmid[700:730]})
        assert done.status_code == 200, done.text
        assert done.json()["renamed_from"] == "typo"

        listed = client.get(f"/api/doc/{doc_id}/features").json()
        assert [q["name"] for q in listed["primers"]] == ["fixed"]
        assert listed["primers"][0]["sequence"] == plasmid[700:730]
        assert listed["primers"][0]["sites"][0]["start"] == 701
        # The arrow moved with it: no stale one left under the old name.
        arrows = [f for f in listed["features"] if f["type"] == "primer_bind"]
        assert [(f["name"], f["start"]) for f in arrows] == [("fixed", 701)]

        # A name already taken, and a name that is not there at all.
        client.post("/api/primers/add", json={
            "doc_id": doc_id, "sequence": plasmid[300:330], "name": "other"})
        clash = client.post("/api/primers/update", json={
            "doc_id": doc_id, "name": "other", "rename": "fixed"})
        assert clash.status_code == 409
        missing = client.post("/api/primers/update", json={
            "doc_id": doc_id, "name": "nobody", "rename": "x"})
        assert missing.status_code == 404


def test_a_plan_closes_on_the_20_bp_arm_hifi_actually_needs(tmp_path):
    """The planner used to insist on 25 bp while the engine asked for 20.

    An oligo trimmed to an orderable length loses the bases off its 5' tail,
    which is the arm -- so a perfectly good assembly was refused over three
    bases that NEB HiFi does not need.
    """
    import random

    from slothgene.seq.coords import reverse_complement as rc

    random.seed(31)
    j = lambda n: "".join(random.choice("ACGT") for _ in range(n))
    vector = j(3000)
    donor = j(4000)
    _write(tmp_path / "vector.gb", "vector", vector, circular=True)
    _write(tmp_path / "donor.gb", "donor", donor, circular=True)

    # 22 bp arms: under the old 25, over the 20 HiFi is specified for.
    forward = vector[77:99] + donor[600:624]
    reverse = rc(vector[400:422]) + rc(donor[1200:1224])

    with TestClient(create_app(tmp_path), base_url="http://127.0.0.1") as client:
        donor_id = client.post("/api/open", json={"path": "donor.gb"}).json()["doc_id"]
        for name, seq in (("mine_F", forward), ("mine_R", reverse)):
            client.post("/api/primers/add", json={
                "doc_id": donor_id, "sequence": seq, "name": name})
        saved = client.post(
            "/api/doc/save", json={"doc_id": donor_id}).json()["path"]

        doc_id = client.post("/api/open", json={"path": "vector.gb"}).json()["doc_id"]
        pieces = [
            {"path": "vector.gb", "role": "vector", "remove": [100, 400]},
            {"path": saved, "role": "insert", "fragment": None,
             "amplify": [601, 1224], "chosen_primers": ["mine_F", "mine_R"]},
        ]
        # No min_homology given: whatever the planner defaults to is the test.
        plan = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson", "pieces": pieces}).json()
        assert [q["length"] for q in plan["products"]] == [3323], plan["warnings"]

        # ...and asking for 25 still refuses it, saying which junction and why.
        strict = client.post("/api/clone", json={
            "doc_id": doc_id, "method": "gibson", "min_homology": 25,
            "pieces": pieces}).json()
        assert not strict["products"]
        assert "share only 22 bp; 25 are needed" in " | ".join(strict["warnings"])
