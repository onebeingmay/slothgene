# slothgene

A lightweight tool for molecular cloning planning.

```bash
slothgene serve examples           # local web app: plasmid maps + digests
slothgene info   plasmid.dna       # summarise a construct
slothgene digest plasmid.dna EcoRI KpnI
```

**License: GPL-3.0-or-later.**

## Working today

- **File I/O** — reads SnapGene `.dna` (including features, primers, notes and the
  methylation flag byte), GenBank, FASTA, FASTQ and `.ab1`; writes GenBank, FASTA
  and a minimal `.dna`.
- **Circular-correct core** — features that cross the origin, multi-segment
  features and overhang algebra are first-class, not special cases.
- **Restriction digest** — 717 enzymes, every one's cut geometry cross-validated
  against Biopython at load time; Type IIS supported; **methylation blocking is
  evaluated per site instance**, so a dam+ plasmid correctly reports that BclI
  will not cut it.
- **Feature annotation** — a three-tier matcher: exact DNA, exact protein across
  all six frames (which catches codon-optimised tags a DNA matcher misses), then
  fuzzy. Nested features survive; duplicate spellings of one span do not.
- **PCR and primer design** — a 3'-anchored binding search that models real
  priming: a mismatch at the 3' end kills a site, an unmatched 5' **tail** does
  not. Tm is always computed on the annealed portion alone. Amplicons may cross
  the origin (inverse PCR works). Primer3 does the thermodynamic search; every
  candidate is then re-checked against the *whole* circular template and
  rejected if it binds more than once.
- **Web app** — circular and linear SVG maps with SnapGene colours and
  non-crossing leader lines, a residue-level **sequence view** where you drag
  across bases to design primers, and panels for annotation, digestion (with a
  virtual gel), PCR, assembly and sequencing.

## Designing a primer from the sequence

Open the **Sequence** tab, drag across the bases you care about, and click
*Design primers here*. The selection shows its length, GC content and a rough
Tm as you drag, and feeds straight into Primer3.

The view is built from HTML rather than SVG, because browsers lay out
monospace text far faster than thousands of `<text>` nodes, and it is
virtualized — only the visible rows exist in the DOM, so a 12 kb plasmid shown
on both strands costs a couple of thousand nodes instead of 24,000.

Line width defaults to **auto**, filling the pane in multiples of ten so the
position arithmetic stays easy to do in your head; 30/60/90/120 are also
available. Feature bars, cut ticks and read lanes are positioned as
percentages, so the track container is sized from a **measured** glyph advance
rather than an estimate — otherwise the bars overhang the last base, badly so
on a wide window where the font hits its size cap and the text no longer fills
the pane.

One detail worth knowing: Primer3 places primers *outside* the target, so a
product always exceeds the selection. The product range is therefore derived
from what you selected rather than left at a generic default — selecting
240 bp asks for a ~280–840 bp product, not whatever fits 200–1500.

## Reading sequencing against the design

Pick a results folder from the **reads** menu in the sequence view and the
reads are aligned and drawn beneath the reference, each on its own lane.

Reads render as dots where they agree and letters where they do not, which is
the only part worth reading — a wall of matching bases hides the differences
it is supposed to reveal. Deletions show as gap characters so the columns stay
in register, and insertions are kept against the position they precede, since
no reference column exists for them.

Click any read base to open its chromatogram. Channels are keyed by the file's
own `FWO_` dye order rather than assumed to be ACGT — the traces here are
`GATC`, and assuming otherwise mislabels every peak.

- **Sequencing alignment** — compare whole-plasmid assemblies, Sanger reads or
  `.ab1` traces against a design. Rotation- and strand-invariant, so it does not
  matter where the assembly starts. Reports a verdict, not just a percentage.

- **Assembly** — ligation, Gibson and Golden Gate, each reporting every product
  it can make rather than only the one you hoped for.

## Planning a join

```bash
slothgene assemble vector.dna --enzymes AgeI NheI
slothgene assemble part1.gb part2.gb part3.gb --gibson --homology 25
```

Overhangs are named by how they read on the **top strand**, which makes two
joinable ends carry identical keys — so finding partners is a lookup, and
reverse-complementing a fragment maps a key to its complement at the opposite
end, which is what makes the orientation search fall out.

Ends also carry their **5' phosphate**, and that is what lets the planner model
the bench rather than just the sequence:

- a two-enzyme vector cannot self-ligate, so directional cloning reports no
  empty-vector background
- a CIP-treated backbone plus a phosphorylated insert gives a **nicked** circle,
  which still transforms
- a raw PCR product is 5'-OH, so it will not blunt-ligate without kinase

Gibson flags **mis-assembly risk**: an arm that also occurs internally means the
reaction can join at the wrong copy. The qualifier matters — every arm appears
at its partner's end by construction, so only a genuinely internal copy counts.
Golden Gate keeps only products carrying **no remaining recognition site**,
which is not a heuristic but the thermodynamic sink that makes one-pot
assembly work.

## Checking a clone

```bash
slothgene align my-plasmid.dna results/*.fasta
```

A circular assembly arrives at an arbitrary rotation and may be reverse
complemented, so the strand and offset are recovered first by a k-mer vote.
Only k-mers that occur **once** in the reference are used, which excludes
repeats — the seven tandem tet operators and the shared LTR arms are exactly
the positions that would otherwise vote confidently for the wrong answer.

Three judgements make the output trustworthy:

- **A frameshift needs a reading frame.** An indel of non-multiple-of-three
  length in an intergenic spacer is just an indel.
- **Nearby differences are one event.** Aligners minimise edit distance, not
  biological plausibility, so a single event comes back shattered into
  adjacent indels. Deletions of 1, 2 and 1 bp within 19 bp are one 4 bp event,
  not three frameshifts.
- **Homopolymer indels are flagged as probable basecalling noise.** Long-read
  whole-plasmid sequencing systematically miscounts homopolymer runs, and
  reporting those as FRAMESHIFT without a caveat is how a tool loses trust.

"Not your plasmid" is a real answer. Support is judged as a *fraction*:
two different vectors sharing a backbone produce thousands of genuinely
agreeing anchors, so absolute counts are not enough. A true match anchors
~95% of positions, a shared-backbone relative ~20%, and a genuine
sub-fragment of the plasmid still ~50%.

## Where feature annotations come from

slothgene ships no sequence library. There is no openly-licensed copy of
SnapGene's feature database — the copies circulating in open repositories carry
no licence grant — so the database is built on your machine from three sources:

```bash
slothgene db harvest ~/plasmids/*.dna   # learn from files you already have
slothgene db fetch fpbase               # 992 fluorescent proteins, free to use
slothgene db stats
```

**Harvesting is the main source and the most reliable one**: every annotated
plasmid a lab owns is a small hand-checked library. Built from five plasmids,
the matcher recovers 79% of a sixth, unseen plasmid's features; the remainder
are either unique to that construct or below the length floor that keeps short
motifs from painting the map with noise.

Entries that share a sequence but carry different labels are merged by
label-count consensus, preferring the **more specific** name — Addgene 188777
annotates one 4,104 bp region as both `dCas9` and `Cas9`, and picking the
popular label would relabel a dead enzyme as an active nuclease. Losing
spellings are kept as searchable aliases and reported alongside the match.

Addgene's plasmid-features page no longer publishes sequences, so the scraper
approach other tools use against it no longer works.

## Licensing

Enzyme data comes from REBASE via Biopython (cite Roberts *et al.*, NAR 2023).
Nothing here redistributes NEB's buffer/temperature chart, whose terms of use
forbid it — and none of that data is needed. FPbase data is published free of
copyright restrictions; each entry keeps its DOI.

## Development

```bash
python -m venv .venv && ./.venv/bin/pip install -e ".[dev]"
./.venv/bin/python -m pytest -q
```

The suite in `tests/test_public.py` runs against the two Addgene plasmids in
`examples/` and needs nothing else.

The rest was written against unpublished constructs and their sequencing,
which are not distributed. Those tests reach their data through
`tests/local_data.py` — an untracked file holding the paths and the known
outcome of each sequencing round. Without it they skip, so a fresh clone sees
`35 passed, 175 skipped`. To run them against your own data, create that file:

```python
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "my_plasmids"
REFERENCE = DATA / "annotated-plasmid.dna"      # primary fixture
REFERENCE_FASTA = DATA / "annotated-plasmid.fa"  # same sequence as FASTA
PROJECT = DATA / "a-cloning-project"             # designs + sequencing
RUNS = [{"design": "...", "folder": "..._results", "expect": [...]}]
```
