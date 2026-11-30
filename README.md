# slothgene

A lightweight tool for molecular cloning planning. Runs locally as a web app
and a CLI; your files stay on your machine.

```bash
python -m venv .venv && ./.venv/bin/pip install -e .
slothgene serve examples        # web app at http://127.0.0.1:8737
```

**GPL-3.0.** Python 3.10+.

## What it does

| | |
|---|---|
| **Files** | reads SnapGene `.dna`, GenBank, FASTA/FASTQ and `.ab1`; writes GenBank, FASTA and a minimal `.dna` |
| **Maps** | circular and linear SVG, plus a residue-level sequence view |
| **Digest** | 717 enzymes, Type IIS included, with a virtual gel |
| **Annotation** | three-tier matcher over a library built from your own files |
| **PCR** | binding-site search, amplicon prediction, Primer3-backed design |
| **Assembly** | ligation, Gibson and Golden Gate, planned across several files |
| **History** | what was done to a construct, and the lineage it was built from |
| **Sequencing** | align assemblies, reads or traces to a design and call variants |

Everything is circular-correct: features crossing the origin, digest fragments,
amplicons and alignments all behave across position 1.

## Using it

```bash
slothgene info      plasmid.dna
slothgene digest    plasmid.dna EcoRI KpnI
slothgene assemble  vector.dna --enzymes AgeI NheI
slothgene align     plasmid.dna results/*.fasta
slothgene db harvest ~/plasmids/*.dna      # build the feature library
slothgene db fetch   fpbase                # + 950 fluorescent proteins
```

In the sequence view, drag across bases to select, then **+ primer** to store an
oligo on the design or **Design primers here** to run Primer3 on that range.
Double-clicking an oligo opens its own window, which writes it out as the two
things it usually is: a 5' tail that is not on the template -- a Gibson
overlap, a restriction site, a tag -- and the 3' stretch that anneals and
sets the Tm. The split follows the box as you edit, so an overlap can be
designed and read at the same time. **Save changes** writes the name and the
bases back to that oligo, keeping its place in the list and moving its arrow
with it; **Add as a new primer** keeps the original and stores a variant
beside it.
Pick a results folder from the **reads** menu to draw sequencing beneath the
reference; click a base to see its chromatogram.

The find box in the toolbar works in all three views and takes a position
(`1200`), a range (`300-420`), bases (`GAATTC`, IUPAC codes allowed, both
strands) or a feature name; Enter steps through the matches, Shift+Enter goes
back. A hit is selected, so the circular and linear maps highlight it too.
Clicking a feature on a map or in the table selects what it covers in every
view. Shortcuts: find opens the box, `/` filters the file list, `g` also jumps
to the find box, `Esc` clears the selection, copy copies the selected bases,
and save writes the copy.
Edits such as new primers stay in memory until **Save a copy** writes a
`.slothgene.gb` beside the original. Right-clicking a file in the list
offers to delete it, which names the file and says there is no undo first.

**Plan a cloning…** opens a workbench that takes its parts from several files
at once: cut a backbone and an insert with restriction enzymes, join them by
Gibson, or release them with a Type IIS enzyme for Golden Gate. A backbone with
no site where you need one can be opened by inverse PCR instead, and the
primers for any amplified piece come back with the tails that method needs
already on them. A region can be named by two numbers or by the oligos the
file already carries: pick a forward and a reverse and the range fills
itself, read as what they amplify for an insert and as what they leave out
for a backbone. Which list an oligo appears in follows where it binds, not
what it was named. A complete pair is then what the product is made with --
tails and all, so a primer already carrying its homology arm is used rather
than reordered, and nothing is added to it. Pick only one of the two and a
pair is designed instead, with the tails the method needs; either way both
are listed, with where each lands. Clicking a feature on a part's map is how
you say which piece you mean. The preview draws every junction as a duplex with its overhangs, says
whether two coding sequences meet in one reading frame, and colours which
stretch of the product came from which part. A planned product can be saved as
a design of its own, carrying its primers and its parentage with it.

**History** is a timeline of what was done to the construct: each step shows
where on the molecule it acted and the oligos it used, and a step can be put
back on the map or its pair loaded into the PCR panel. Beside it a lineage tree
draws the files the design was assembled from, generation by generation, and
**Show origins on the map** bands the construct in the colours of the parts
that made it. **Copy as text** takes the whole record, primers included.

**Unique cutters** puts every enzyme that cuts the molecule exactly once on
both maps and in the sequence, labelled where it actually cuts rather than
where it reads. In the sequence view each one is named above the bond it
breaks and drawn as the step it makes between the two strands, so a 5' and a
3' overhang read apart at a glance. Cut sites are click targets: click one and
then another, and the stretch between them becomes the selection, ready to
copy, design primers against or take into the cloning planner. The rest fade
back while a piece is being picked and stay back once it is, so the two ends
of the selection are the two you can see -- which is what tells isoschizomers
apart, since NheI and BmtI read the same six bases and cut four apart. Esc
lets the pair go. Rows in the digest and PCR tables select the same way.

Coding sequences are translated beneath their bars. **Export** downloads the
sequence as GenBank or FASTA and the map as SVG or PNG. Enzyme boxes suggest
names as you type; the dividers between panes drag; dark mode follows the
system.

## Notes on correctness

A few places where the obvious implementation gives the wrong answer:

- **Methylation is evaluated per site, not per enzyme.** BclI's site always
  contains `GATC`, so a plasmid from a dam+ strain reports *no usable sites*
  rather than two. The `.dna` flag byte says which methylases the DNA saw.
- **Enzyme geometry is verified at load.** Cut offsets are derived from
  `elucidate()` and checked against `Bio.Restriction`; the handful that
  disagree are dropped rather than allowed to produce a plausible wrong cut.
- **Primer Tm uses the annealed portion only.** A 5' tail does not base-pair on
  the first cycle, and including it inflates Tm by ten degrees or more.
- **Candidates are re-checked against the whole template.** Primer3 only sees a
  window, so it cannot know a primer also binds six other places.
- **Alignment is rotation- and strand-invariant**, and support is judged as a
  *fraction*: two plasmids sharing a backbone produce thousands of genuinely
  agreeing anchors, so "not this construct" is a real answer.
- **Nearby differences are reported as one event.** Aligners minimise edit
  distance, not biological plausibility, so a single indel often returns
  shattered. Homopolymer indels are flagged as probable basecalling noise.

## Feature annotation

No sequence library is bundled — there is no openly licensed equivalent of
SnapGene's, and the copies in circulation carry no licence grant. The database
is assembled on your machine instead, from files you already have
(`db harvest`) and public sets fetched on request (`db fetch fpbase`). Entries
sharing a sequence are merged by label consensus, preferring the more specific
name.

Built from five plasmids, the matcher recovers 79% of a sixth, unseen one.

## Licensing

Enzyme parameters come from REBASE via Biopython — cite Roberts *et al.*,
NAR 2023. **No NEB buffer or temperature data is redistributed**; their terms
forbid it, and none of it is needed. FPbase data is published free of copyright
restrictions.

## Development

```bash
./.venv/bin/pip install -e ".[dev]"
./.venv/bin/python -m pytest -q
```

`tests/test_public.py` runs on the two Addgene plasmids in `examples/` and
needs nothing else. The rest was written against unpublished constructs that
are not distributed; it reaches them through `tests/local_data.py`, which is
untracked, and skips when that file is absent.

<details>
<summary>Running the full suite against your own data</summary>

```python
# tests/local_data.py
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "my_plasmids"
REFERENCE = DATA / "annotated-plasmid.dna"       # primary fixture
REFERENCE_FASTA = DATA / "annotated-plasmid.fa"  # same sequence as FASTA
PROJECT = DATA / "a-cloning-project"             # designs + sequencing
RUNS = [{"design": "...", "folder": "..._results", "expect": [...]}]
```
</details>
