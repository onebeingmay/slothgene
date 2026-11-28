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
| **Assembly** | ligation, Gibson and Golden Gate |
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
Pick a results folder from the **reads** menu to draw sequencing beneath the
reference; click a base to see its chromatogram.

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
(`db harvest`), public sets fetched on request (`db fetch fpbase`), and a small
curated seed. Entries sharing a sequence are merged by label consensus,
preferring the more specific name.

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
