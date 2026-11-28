# Example plasmids

Two public plasmids from [Addgene](https://www.addgene.org/), included so the
test suite and the web app have something real to work on out of the box.

| File | Addgene | Size |
|---|---|---|
| `addgene-83481-pCW-Cas9.dna` | [#83481](https://www.addgene.org/83481/) | 11,684 bp |
| `addgene-188777-dCas9-Zim3-BFP.dna` | [#188777](https://www.addgene.org/188777/) | 15,713 bp |

Both are SnapGene `.dna` files as distributed by Addgene, and both are
circular, annotated, and carry stored primers — between them they exercise
multi-segment features, translations, Type IIS sites and methylation-sensitive
enzymes.

```bash
slothgene serve examples
```
