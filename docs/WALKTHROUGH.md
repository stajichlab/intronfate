# Walkthrough: from alignments to figures

Two worked examples with real data and the figures they produce. Part 1 starts from annotations and alignments and ends at figures. Part 2
starts from a published MALIN table (no alignments exist for it) and ends at scores. Every command here was run as written; the
numbers and the figures are the actual output.

For the pipeline *before* the alignments (genomes, proteins, orthology, MAFFT) see [`TUTORIAL.md`](TUTORIAL.md) and [`HOWTO.md`](HOWTO.md).
Every option is in [`USAGE.md`](USAGE.md).

## Part 1: nine fungi, three single-copy families

[`examples/05_nine_fungi/`](../examples/05_nine_fungi/README.md) holds everything needed: for each of nine fungi the gene, mRNA, exon and
CDS lines of the three family members (`gff/`), their proteins (`proteins/`), the three alignments (`alignments/`), the map from protein
to species (`taxon_map.tsv`) and the species tree (`species.nwk`, rooted on *Spizellomyces punctatus*, a chytrid). It was cut out of the
1,106-family study by `make_example.py`.

### 1. Project, build the matrix and score, in one command

```sh
ls gff/*.gff3 > gffs.txt
intronfate analyze --gff-list gffs.txt --proteins-dir proteins --proteins-ext faa \
    --msa-dir alignments --msa-ext aln.fasta --taxon-map taxon_map.tsv \
    -t species.nwk --outgroup Spunctatus -m dollo,mp,counts --reconstructions \
    --combine -o out
```

`analyze` does three things per family, then once for all families together (`--combine`):

1. **Projection.** Each intron in the annotation is placed on the protein by its coding offset (`cds_offset`: coding bases before the intron,
   in transcript order), converted to a (codon, phase) pair, and carried to a column of that species' row in the alignment.
2. **Matrix.** Each distinct intron position becomes a *site*; each species gets `1` (an intron there), `0` (the position is covered and has
   none) or `?` (the alignment has a gap or no annotation there, so absence cannot be told from missing data).
3. **Scoring.** Dollo parsimony (every site gained once, at the common ancestor of the species that have it, then lost as needed), Fitch
   parsimony, and counts.

The run prints one line per family:

```text
OG0002751.aln: dollo 65g/11l, mp 65 steps
OG0003147.aln: dollo 57g/38l, mp 64 steps
OG0003209.aln: dollo 70g/17l, mp 73 steps
combined: dollo 192g/66l, mp 202 steps
```

Read `OG0003209`: 70 intron positions, 70 gains by construction of Dollo (each site is gained once), 17 losses. Both figures below are from
this family.

### 2. The matrix behind the numbers

`out/OG0003209.aln/matrix.tsv` has a header line and one row per site:

```text
site    column phase n_taxa n_observable pattern   Anidulans Ccinerea Cneoformans Mmucedo Ncrassa Scerevisiae Smaydis Spombe Spunctatus
105:0   105    0     1      5            ??01?00?0 ?         ?        0           1       ?       0           0       ?      0
```

This site is at alignment column 105, phase 0, and only *Mucor mucedo* has an intron there. Five of the nine species could be observed at
all (the others are `?`), and the four with data and no intron are real absences. The rest of `out/` is documented in
[`OUTPUTS.md`](OUTPUTS.md): `sites.tsv` (which genome coordinate each cell came from), `dollo_branches.tsv`, `dollo_sites.tsv`,
`reconstructions.tsv`, `tree_gains.nwk` and `combined/` for the three families pooled.

### 3. Gains and losses per lineage

`out/combined/dollo_branches.tsv` (first columns, the three families pooled):

```text
branch                                           n_tips gains losses
Spunctatus                                       1      32    0
Mmucedo                                          1      37    6
Smaydis                                          1      0     20
Ccinerea,Cneoformans                             2      15    0
Ccinerea                                         1      29    5
Cneoformans                                      1      31    3
Spombe,Scerevisiae,Ncrassa,Anidulans             4      0     12
Spombe                                           1      3     6
Scerevisiae                                      1      0     5
```

Read the table by branch: gains placed on a tip are introns found only in that species (*Mucor* 37, the chytrid 32); losses on a tip are
introns present in a relative and absent here (*Smaydis* 20, *S. pombe* 6); the branch above *Ccinerea* and *Cneoformans* carries 15 gains
that only those two share. The root's 22 gains are sites whose carriers lie on both sides of the root, so Dollo puts their single origin there.

### 4. Figures

```sh
intronfate plot --matrix out/OG0003209.aln/matrix.tsv -t species.nwk --outgroup Spunctatus --style gene   -o OG0003209_gene.svg
intronfate plot --matrix out/OG0003209.aln/matrix.tsv -t species.nwk --outgroup Spunctatus --style matrix -o OG0003209_matrix.svg
```

**Gene view** (`--style gene`): x is the alignment column, so every row lines up with the others. Each intron is a tick with a dot, coloured by
phase; a short faint tick is a species that was observed and has no intron there; a small grey dot is `?`. The tree on the left carries
`+n` (Dollo gains placed on that branch) and `-n` (losses), summed over the drawn sites.

![Gene view of OG0003209: 70 intron positions along 4,655 alignment columns for nine fungi](img/OG0003209_gene.svg)

**Matrix view** (`--style matrix`): the same sites as equally spaced columns, which is easier to read when the introns are clustered.
Filled is present, hollow is observed absent.

![Matrix view of OG0003209: 70 sites by nine fungi](img/OG0003209_matrix.svg)

How to read them:

- A full column of filled circles in the matrix view is an intron shared by every species with data there: a candidate for the oldest
  introns. *Mucor* (second row) carries many positions that appear nowhere else; the Dollo marks put them on its own branch (`+37`).
- A column filled only in *Ccinerea* and *Cneoformans* is a shared gain on their ancestor's branch (the `+` mark on the branch above the pair).
- Hollow circles in a species that holds filled circles in its neighbours are the losses. Many grey dots in one row (for example *Spombe*)
  mean the alignment or annotation does not cover those positions; they are not counted as losses.
- `--site 105:0` draws one site and shows only its own gain and loss branches; `--family NAME` picks a family from `combined/matrix.tsv`;
  `--no-dollo` removes the tree marks.

More families: `intronfate plot` writes one SVG per call, so loop over `out/*/matrix.tsv`. `examples/05_nine_fungi/run.sh` does exactly
this and is the reference for the commands above.

## Part 2: the Rogozin et al. 2003 table, from MALIN's own data

Rogozin et al. (2003) published a matrix of 7,221 intron positions in seven species, with no alignments or annotations behind it. The table
and the tree `Rogozin-ecdysozoa.tre` are in the `test/` folder of the MALIN distribution
([Csűrös's page](https://www.iro.umontreal.ca/~csuros/introns/malin/)); take them from your own download, they are not copied into this repository.
This part checks `intronfate` against numbers MALIN printed, and shows the commands for any matrix that starts as a MALIN table.

```sh
MALIN_TEST=path/to/Malin/test
intronfate convert --from-malin $MALIN_TEST/rogozin_introns_table -o matrices
intronfate score --matrix matrices/*/matrix.tsv -t $MALIN_TEST/Rogozin-ecdysozoa.tre -m dollo,mp,counts -o score
```

`convert` reads the table (`0`/`1` only, no `#MAP` lines, so the matrix has no phase and no alignment columns; see
[USAGE §7](USAGE.md#7-using-malin)). `score` gives:

| | intronfate | published |
|---|---|---|
| sites | 7,221 | 7,221 |
| Dollo losses | 2,770 | 2,770 |
| sites needing a loss | 1,619 | 1,619 |
| Fitch parsimony steps | 9,007 | 9,007 |

and per-branch losses equal the MALIN guide (p. 27) wherever it prints a branch: `Sp` 796, Ecdysozoa 568, Diptera 436, `Ce` 411, `Ag` 194, `Dm` 156, `Hs` 112, `At` 46 (the table's own species codes). The whole comparison is in
[`bench/V1_malin_validation`](../bench/V1_malin_validation/README.md).

`dollo_branches.tsv` (below) is the per-lineage table. This matrix has no alignment columns, so the gene view has nothing to place; the figures
of Part 1 need a matrix from `analyze` or `matrix`. `plot --style matrix --site 1:0` works on it and draws one site with its own gain and loss branches.

```text
branch       n_tips  gains  losses
root         7       143    0
Crown        6       835    0
Opisthokont  5       92     24
Bilatera     4       594    27
Ecdysozoa    3       36     568
Diptera      2       87     436
Dm Ag Ce Hs Sp At Pf (tips)  gains 147 137 798 1844 200 2001 307, losses 156 194 411 112 796 46 0
```

### Running MALIN itself on the same table

If you run MALIN's command-line programs on a table of your own, **rename the taxa first**: they pair rows with tree tips by position after
sorting names, and an unsuitable naming gives wrong numbers with no error ([USAGE §7](USAGE.md#7-using-malin)).
`intronfate convert --to-malin matrices/*/matrix.tsv --cli-safe-tree tree.nwk -o safe.table` writes a table and tree that are safe. After
renaming, MALIN's Dollo losses and likelihood equal `intronfate`'s ([`bench/C1_branch_methods`](../bench/C1_branch_methods/README.md),
[`bench/C3_rogozin_renamed`](../bench/C3_rogozin_renamed/README.md)); MALIN counts `?` as absent, so compare on columns without `?`
([`bench/C4_malin_missing_ties`](../bench/C4_malin_missing_ties/README.md)).

## Where to go next

- Your own genomes: [`TUTORIAL.md`](TUTORIAL.md), then run the commands of Part 1 with your files.
- Rates instead of parsimony: `-m likelihood` ([USAGE](USAGE.md), likelihood options); allow roughly an hour for thousands of sites.
- RNA-seq support for the introns you project: `intronfate junctions` ([USAGE](USAGE.md)).
