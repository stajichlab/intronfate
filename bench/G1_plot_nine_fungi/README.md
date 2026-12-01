# G1: `intronfate plot` on real nine-fungi gene families

Purpose: check that the gene and matrix figures read well on real data (9 taxa, 56 to 70 intron positions per family), using the
`A_strict` matrices and `species.nwk` of [V6](../V6_orthology_nine_species/README.md). **Purgeable** on the HPCC: `repo/ logs/ results/`.

| File | What |
|---|---|
| `run_plot.sbatch` | builds the branch in `repo/`, then writes `results/<family>_gene.svg` and `_matrix.svg` for OG0003209, OG0002751, OG0003147 (the three families with the most positions) |

```sh
rsync -a --delete --exclude target --exclude .git --exclude bench ./ hpcc:projects/intron_projector/bench/G1_plot_nine_fungi/repo/   # from the laptop
cd ~/projects/intron_projector/bench/G1_plot_nine_fungi && mkdir -p logs && sbatch run_plot.sbatch
```

Result (2026-11-30, job 32601307): six SVGs, 47 to 67 KB each, in under a minute. OG0003209 reads as expected: Mmucedo carries many
introns the other taxa lack (Dollo `-` marks on the branches to *Smaydis*, *Cinerea*/*Cneoformans* and the Ascomycota stem). Most
cells of the other species are `?` (grey dots), which is why observed absences and unobserved cells are drawn differently.
