# Example 5: nine fungi, three families, from alignments to figures

Real data, cut from the nine-fungus study (`bench/V6_orthology_nine_species`, tier A): three single-copy families, nine species, funannotate
annotations. `./run.sh` runs `analyze` and then `plot`; the output (about 1 MB) goes to `out/`. The walkthrough, with the figures it
produces and how to read them, is [`docs/WALKTHROUGH.md`](../../docs/WALKTHROUGH.md).

| Path | What |
|---|---|
| `gff/<taxon>.gff3` | gene, mRNA, exon and CDS lines of the family members only |
| `proteins/<taxon>.faa` | their proteins |
| `alignments/<family>.aln.fasta` | the three alignments (MAFFT, untrimmed) |
| `taxon_map.tsv`, `species.nwk` | protein to species; species tree (root on `Spunctatus`) |
| `expected/summary_score.tsv` | the pooled scores, to compare with your run: 192 sites, 192 gains, 66 losses, 202 parsimony steps |
| `make_example.py` | how the subset was cut (`make_example.py V6_DIR OUT_DIR FAMILY...`) |

Figures drawn by `run.sh` are in `../../docs/img/` (`OG0003209_gene.svg`, `OG0003209_matrix.svg`, and the other two families).
