# intronfate — user guide

How to run the tool, what it needs, how to read what it writes, and what to do when something looks
wrong. For *why* it is designed this way see [`SPEC.md`](SPEC.md); for every output column see
[`OUTPUTS.md`](OUTPUTS.md); for worked, runnable examples see [`../examples/`](../examples/).

## 1. The idea in one paragraph

Genome annotation tells you where each intron is on a chromosome. To ask "do these orthologs have an
intron at the *same place*?" you need the position **in the protein**, and you need to compare it
across species **through a multiple alignment**. For every intron the tool computes `cds_offset` (how
many coding bases lie 5' of it), splits that into a codon and a phase (0, 1 or 2 bases into the
codon), looks up the alignment column of that codon in each ortholog, and builds a table of
`site × taxon`: `1` intron present, `0` absent, `?` cannot tell. It then scores the table on a tree.

## 2. Install

See [Install](../README.md#install) in the README (one `cargo build --release`; Rust 1.85 or newer; no runtime dependencies).

## 3. What you must provide

| Input | Flag | Requirements |
|---|---|---|
| Annotation | `--gff` (repeatable; also `--gff-list`, `--gff-dir`) | GFF3 or GTF, optionally gzip. Needs `CDS` features grouped by transcript. `exon` features are used to find UTR introns. |
| Proteins | `-p` / `--proteins` (repeatable; also `--proteins-list`, `--proteins-dir`) | FASTA of the proteins those transcripts encode. |
| Alignment | `--msa` (repeatable; also `--msa-list`, `--msa-dir`) | Aligned FASTA or Stockholm of the orthologs. Row ids must equal the protein ids (a Pfam-style `name/start-end` id is not read as a source range; see SPEC §3). |
| Tree (to score) | `-t` / `--tree` | Newick. Tip names must equal the matrix taxon names exactly: the alignment row ids, or the names `--taxon-map` gives them (§9). |

### Many input files: lists and folders

A run over thousands of alignments or genomes does not need thousands of flags. Every multi-file input (`--gff`, `-p/--proteins`,
`--msa`, and `--matrix` for `score`) takes the same three forms, which can be mixed:

| Form | Example | Meaning |
|---|---|---|
| files | `--msa a.aln --msa b.aln` | exactly these files |
| list | `--msa-list families.txt` | one path per line; blank lines and `#` comments are skipped; a relative path is relative to the folder of the list file, not the working directory, so a list can travel with its data; a path that does not exist is an error naming the list and line |
| folder | `--msa-dir alignments/ --msa-ext aln.fasta` | the files directly inside the folder whose names match, sorted by name |

An extension (`--gff-ext`, `--proteins-ext`, `--msa-ext`, `--matrix-ext`; comma-separated or repeated) matches a file name that **is** it or
**ends in `.<ext>`**, ignoring case and a trailing `.gz`/`.bgz`: `aln` matches `OG1.aln` and `OG1.ALN.gz`, but not `OGaln` or `OG1.aln.bak`;
`aln.fasta` matches `OG1.aln.fasta`. Defaults when no extension is given: GFF `gff3, gff, gtf`; proteins `faa, fa, fasta, pep`;
alignments `aln, aln.fasta, aln.fa, aln.faa, afa, msa, sto, stockholm` (plain `.fasta` is deliberately not an alignment default,
because proteins use it too; a folder that mixes proteins and alignments needs an explicit `--msa-ext`). Folders are not searched recursively,
except `--matrix-dir` (below).

The result keeps the order *files, then each list's lines, then each folder's sorted matches*, and a path that occurs twice is used once.
Naming a list or folder that yields nothing is an error that says what was looked for (nothing named at all falls through to the usual
"`--msa` is required").

`convert --to-malin` takes the same matrix forms (`--matrix-list`, `--matrix-dir`, `--matrix-ext`) instead of a long list of paths. `score` also accepts many matrices: `--matrix-dir out/` searches the folder and its immediate sub-folders for `matrix.tsv` (or
`X.matrix.tsv`), so the output folder of `analyze` or `matrix` can be passed as it is. A single `--matrix FILE` writes its results into `-o`
as before; several matrices (or any list or folder form) are each scored into `<-o>/<family>/`, where `<family>` is the folder holding
`matrix.tsv` or the file name without `.matrix.tsv`; two matrices that would share a folder are an error.

Three requirements that cause most problems:

1. **The alignment row must *be* the protein.** The row's residues (gaps removed) must equal the
   sequence in the protein FASTA. A trimmed row (trimAl, Gblocks), a different isoform, or an edited
   sequence is reported as `row_sequence_mismatch` and the taxon is treated as **missing data**,
   because projecting through it would put every intron in the wrong column.
2. **Annotation and protein must correspond.** The transcript's protein id (`protein_id=` attribute,
   a `polypeptide` child feature, or `--id-map`) must name a sequence in the FASTA. Failures are listed
   in `unmatched.tsv`. The CDS length must be about `3 × protein length` (±3 residues by default,
   `--length-slack`); a larger gap is the signature of joining to the wrong paralog.
3. **Names must match exactly** between alignment rows and protein ids, and between taxon names (row ids, or the
   `--taxon-map` names) and tree tips. Nothing is fuzzily matched, because a wrong match would place introns on the
   wrong species.

### Compressed input

Every input file may be gzip-compressed: GFF, proteins, alignments, MALIN FASTA, `matrix.tsv`, `sites.tsv`, `introns.tsv`, junction tables,
MALIN tables, and the `--*-list` files themselves. Gzip is recognised by the name (`.gz`, `.bgz`) or, failing that, by the first two bytes.

### Reading from a pipe

Any single-file input can be `-`, meaning standard input: `--gff`, `-p`, `--msa`, `-t`, `score --matrix`, `convert --from-malin`,
`--error-rates`, `--ml-soft-evidence`, `--id-map`. Gzip is recognised from the first two bytes, whatever the stream is called.

```sh
curl -s https://example.org/genome.gff3.gz | intronfate analyze --gff - -p proteins.faa --msa family.aln.fasta -t tree.nwk -o out
mafft --auto family.faa | intronfate analyze --gff genome.gff3 -p family.faa --msa - -t tree.nwk -o out   # the family is named `stdin`
```

Standard input can be read **once**: two inputs given as `-`, or one that the run needs twice, is refused with a message that says so. A
file that is a folder, a list (`--gff-list`) or a `--*-dir` cannot be `-`.

### Writing one table to a pipe

`--stdout TABLE` (project, matrix, score, analyze) prints one output table to standard output as plain TSV, the same bytes as
`TABLE.tsv` in the output directory. `TABLE` is the file name without `.tsv`: `introns`, `summary_score`, `matrix`, `pairwise`, ... An
unknown name lists the ones that command can write. A table that depends on options (`likelihood_sites` without `-m likelihood`) is
refused after the run, and nothing is printed.

```sh
intronfate project --gff genome.gff3 -p proteins.faa --stdout introns | cut -f1-6 | head
intronfate matrix --gff g.gff3 -p p.faa --msa family.aln --stdout matrix | intronfate score --matrix - -t tree.nwk -m dollo --stdout summary_score
intronfate convert --to-malin family/matrix.tsv -o - | gzip > family.malin.gz   # the MALIN alignment
```

- **No output directory.** `--stdout` alone writes nothing into the working directory (the tables are built in a scratch folder under
  `$TMPDIR` that is removed at exit). With `-o DIR` the directory is written in full first, then the table is printed.
- **One set of tables.** `matrix` and `analyze` need exactly one alignment and `score` exactly one matrix, and `--combine` is refused,
  all before any work starts; otherwise there would be several tables of that name. For many families, write `-o DIR`.
- **Stdout is only data.** Summary lines move to stderr (dropped when no `-o` was given, since they would name the scratch folder);
  diagnostics and `-v` output were already on stderr.
- **A reader that stops early** (`| head`) ends the run quietly with exit 0; no file is left half-written. Any other write error is an
  error (exit 1).
- `convert --to-malin -o -` writes the alignment to stdout; `convert --from-malin -o -` is an error (it writes a directory).

### GFF conventions that are handled

`Parent=` is tried first, then `transcript_id` (so NCBI RefSeq, Ensembl, MAKER, Augustus/BRAKER and
protein2genome layouts all group correctly; change the order with `--transcript-attrs`). Multi-valued
`Parent=t1,t2` feeds every parent. 5'-partial gene models (first CDS with phase 1 or 2) are projected from
the first complete codon. Both strands, gzip, CRLF and stray Latin-1 bytes are fine. Use
`--derive-cds-from-exons` only for GFFs that carry exons but no CDS.

The names it looks for are options, not constants, and each takes a comma-separated list tried in order: `--transcript-attrs`
(default `Parent,transcript_id,transcript,rna_id`), `--protein-attrs` (`protein_id,protein`), `--gene-attrs`
(`gene_id,gene,locus_tag`) and `--cds-types` (`cds`). Transcript features are recognised as `mrna`, `transcript`, `cdna` and
`pseudogenic_transcript`; a transcript with no CDS is dropped and counted as `no_cds` unless you ask for `--keep-noncoding` (§4).

## 4. Commands

```sh
intronfate project  --gff a.gff3 -p a.faa -o out                    # introns -> protein space
intronfate matrix   --gff a.gff3 -p a.faa --msa fam.aln -o out      # -> alignment columns, site x taxon
intronfate score    --matrix out/fam/matrix.tsv -t fam.nwk          # -> scores (methods: -m, below)
intronfate analyze  --gff ... -p ... --msa ... -t ...               # all of the above in one pass
intronfate convert  --from-malin t.table -o dir | --to-malin m.tsv... [--cli-safe-tree tree.nwk] -o t.table
intronfate junctions --introns out/introns.tsv --sites out/fam/sites.tsv --matrix out/fam/matrix.tsv --junctions Ncrassa=SJ.out.tab -o soft.tsv   # RNA-seq support -> soft cells
intronfate demo     -o intron_demo                                  # built-in worked example
```

`intronfate --version` prints the build's version (`intronfate 0.1.0`); `--help` and `help <command>` give the short and long help,
and `intronfate <command> --help` the options of one command.

`project` does not need an alignment. `matrix` writes everything up to the matrix; `score` re-reads a
`matrix.tsv`, so you can re-score under other rootings, filters and methods without re-parsing the
annotation. Give several `--gff`, `-p` and `--msa` for multi-species runs; ids must be unique across
files (collisions are reported).

**Each `--gff` file is treated as an independent annotation** (normally one species) and files are read in
parallel. A transcript id that appears in two files is therefore two records — never one chimera built from both —
and is reported as `transcript_id_collision`; ids should be unique across species (funannotate's locus-tag prefix
makes them so). Likewise each `-p` file is read in parallel and merged in the order given.

**What the per-alignment folder is called.** `matrix` and `analyze` write each alignment into `<-o>/<alignment>/`, where
`<alignment>` is the alignment file's name **without its last extension** and without a trailing `.gz`: `fam.aln.fasta` gives
`fam.aln/`, `fam.aln` gives `fam/`, `fam.sto` gives `fam/`, and an alignment piped from standard input is named `stdin`. With one
alignment, `score -o DIR` writes its tables straight into `DIR`; several matrices score into `<DIR>/<family>/` (§3).

### Scoring methods (`-m`)

These names are used throughout the documentation. `-m` takes a comma-separated list; the default is `dollo,mp,counts`.

| `-m` | Method | Needs a tree | Writes |
|---|---|---|---|
| `dollo` | Dollo parsimony (classic): one gain per site at the common ancestor of its carriers, then the fewest losses | yes | `dollo_sites.tsv`, `dollo_branches.tsv`, `tree_gains.nwk` |
| `mp` | Fitch parsimony (maximum parsimony with gain and loss at equal cost; Hartigan's rule at polytomies) | yes | `mp_sites.tsv` |
| `dollo_weighted` | Weighted Dollo: the cheapest history at each gain:loss cost in `--gain-loss-weights`, a lost site never coming back | yes | `dollo_weighted.tsv`, `dollo_weighted_sites.tsv` |
| `counts` | Tree-free counts: frequency among observed taxa, and the carriers | no | `counts_sites.tsv` |
| `likelihood` | Gain/loss likelihood model with per-genome annotation error and optional rate classes (§11) | yes | `likelihood_*.tsv` |

Every column of these files is in [`OUTPUTS.md`](OUTPUTS.md); the models and their assumptions are in [`SPEC.md`](SPEC.md) §5.

### Figures: `plot`

`plot` draws one alignment's intron positions as an SVG, from a `matrix.tsv` and the species tree (nothing is recomputed except Dollo
for the tree marks):

```sh
intronfate plot --matrix out/family/matrix.tsv -t tree.nwk --outgroup outgroup --style gene   -o family_gene.svg
intronfate plot --matrix out/family/matrix.tsv -t tree.nwk --outgroup outgroup --style matrix -o family_matrix.svg
```

- `--style gene` (default): x is the alignment column, so rows line up; one tick per intron, coloured by phase (blue 0, orange 1,
  green 2). A short faint tick is an observed absence, a grey dot is "not observed" (`?`), an italic grey name is an unannotated taxon.
- `--style matrix`: sites are equally spaced columns (filled = present, hollow = observed absent).
- The tree (left) carries `+n` (Dollo origins placed on the branch) and `-n` (losses), summed over the drawn sites. `--no-dollo`
  removes them; `--site 128:1` draws one site and shows only its own gain and loss branches.
- A combined matrix needs `--family NAME`. `-o -` writes to standard output.

### RNA-seq support for introns: `junctions`

An annotated intron that RNA-seq reads span with the same splice coordinates is probably real; one without reads may be real but
unexpressed, or a gene-model error. `junctions` writes the table that `-m likelihood --ml-soft-evidence` reads, using the introns that
`matrix`/`analyze` already wrote:

```sh
intronfate analyze --gff ... -p ... --msa fam.aln -t tree.nwk -o out
intronfate junctions --introns out/introns.tsv --sites out/fam.aln/sites.tsv \
    --junctions Ncrassa=Ncrassa.SJ.out.tab --junctions Anidulans=Anidulans.SJ.out.tab -o soft.tsv
intronfate score --matrix out/fam.aln/matrix.tsv -t tree.nwk -m likelihood --ml-soft-evidence soft.tsv -o out_soft
```

- `--junctions TAXON=FILE` (repeat per taxon) gives that genome's junction read counts: STAR `SJ.out.tab` (default; `--count-multi` adds
  multi-mapping reads) or BED with the read count in the score column (`--junction-format bed`). The chromosome names must be those of the
  GFF. Taxa without a table keep their hard cells; the table covers one alignment (`sites.tsv` is per alignment).
- `--matrix` is required: soft evidence goes only to cells that matrix calls present. An intron the flank rule masked as unobservable is a
  missing cell (`?`), and a soft cell would turn it into an observation; those introns are left alone and counted in the summary line.
- **Many alignments.** `--combined-labels` labels sites `<alignment>:<column>:<phase>`, the labels of a combined matrix, and accepts a
  repeatable `--sites` or `--sites-dir OUT` (every `<alignment>/sites.tsv`); give it `--matrix OUT/combined/matrix.tsv` and score that
  matrix: `score --matrix OUT/combined/matrix.tsv -t tree.nwk -m likelihood --ml-soft-evidence soft.tsv`. A combined run cannot take
  soft evidence through `analyze` (its per-alignment scoring would not know the combined labels), so score the combined matrix with
  `score`.
- **Guards.** A junction table on none of a taxon's sequence names is an error that names both sides (another genome build or naming).
  A warning appears when many introns have reads one base off their coordinates but few match exactly (a 0/1-based or end-exclusive
  mismatch), or when under 1% of at least 20 introns have exact support.
- An intron with `n` reads gets `p = 1 − (1 − p0)·k/(n + k)`: `--unsupported-p` is `p0` (default 0.8, the probability with no reads) and
  `--half-reads` is `k` (default 3). `p` rises from `p0` towards 1, so reads only raise confidence; **no reads is not evidence of absence**.
  Only exact coordinates and strand count as support. These two numbers are priors, not fitted values; try other settings and see whether
  the likelihood conclusions move (SPEC §5.6b).
- `-o -` writes the table to standard output. The output has the extra columns `reads` and `introns`, which the likelihood ignores.

### Verbosity and threads

- `-v` prints, on stderr, one `[time] <stage>\t<seconds>` line per stage (and `[mem]` resident memory where the system reports it), the
  total run time, and up to 25 individual diagnostic records. `-vv` adds, for `-m likelihood`, one line per EM cycle (E-steps,
  log-likelihood, gamma shape, change in log-likelihood and parameters).
- The tool uses every core. Set `RAYON_NUM_THREADS=N` to use fewer, for example to match a batch job's CPU request. Results do not
  depend on the thread count (tested).

### Options that change the result

| Option | Default | Effect |
|---|---|---|
| `--ignore-phase` | off | Treat `codon 5 phase 0` and `codon 5 phase 1` as the same site. Off by default: they are one base apart but different sites, and merging them manufactures "conserved" positions. |
| `--flank N` | 1 | Residues a taxon must have on each side of a site before its *absence* counts. Fewer ⇒ more `0`s (and more losses); more ⇒ more `?`s. See §6. |
| `--clamp-tail` | off | Place an intron anchored past the end of a row on the row's last column instead of dropping it. Piles unrelated C-terminal sites together and is approximate by construction (the codon is not in the row); a clamped intron is exempt from the `--flank` window and counted in `clamped_sites`. Leave off unless your alignment was trimmed. |
| `--tolerance N` | 0 | Pairwise statistics only: match sites within ±N columns. The matrix itself always keeps exact columns. |
| `--length-slack N\|none` | 3 | Allowed difference between protein length and CDS/3 before warning. |
| `--strip-version` | off | Match `ENSP1.2` to `ENSP1`. Refuses a key shared by several sequences. |
| `--id-map FILE` | – | Two-column `annotation_id → protein_id` for stubborn joins. |
| `--taxon-map FILE` | – | Two-column `alignment_row_id → taxon`. **Needed for one-alignment-per-gene-family runs**, where each species' row carries its own protein id but the tree's tips are species. Rows not listed keep their id; two rows of one alignment may not map to one taxon. See §9. |
| `--strict` | off | Abort on a malformed annotation line instead of counting it. |
| `--keep-noncoding` | off | Keep transcripts with no CDS in the record instead of dropping them as `no_cds`. It raises `transcripts_read` in `summary_project.tsv` and removes the `no_cds` count; `introns.tsv` is unchanged (a transcript with no CDS has no coding offset to project from), so no score moves. Use it to inventory noncoding models, e.g. against an ncRNA annotation. |
| `--outgroup NAME` | – | Root the tree on a tip (or a set that forms a split). **Dollo results depend on rooting**; a tree that looks unrooted triggers a warning. |
| `-m LIST` | `dollo,mp,counts` | Which scoring methods to run (table above). `dollo_weighted` and `likelihood` run only when asked for. |
| `--gain-loss-weights G:L,...` | `1:1,2:1,5:1,10:1` | The gain:loss costs swept by `-m dollo_weighted` (a gain costs G, a loss L; G ≥ 1). Per site, the cheapest history in which a lost position never comes back. |
| `--min-taxa N` | 1 | Skip sites carried by fewer than N scored taxa (`2` drops lineage-specific singletons). |
| `--min-observed N` | 0 | Skip sites observed (`1` or `0`, not `?`) in fewer than N taxa. |
| `--reconstructions` | off | Also write per-node ancestral states. |
| `--error-rates FILE` | – | `-m likelihood`: per-taxon annotation error (§11). |
| `--ml-bootstrap N` | 0 | `-m likelihood`: bootstrap replicates for intervals on gains, losses and presence. |
| `--ml-max-iter N` | 50,000 | `-m likelihood`: exact limit on E-steps (at least 1). Near the limit the fit switches from accelerated to plain EM steps so the count never exceeds N. |
| `--ml-seed N` | 1 | `-m likelihood`: random seed of `--ml-bootstrap`. |
| `--ml-rate-categories K` | 1 | `-m likelihood`: rate classes across positions (discrete gamma; 4 is usual, 1 = none). |
| `--ml-gamma-shape A` | estimated | `-m likelihood`: fix the gamma shape instead of estimating it. |
| `--ml-gain-categories K`, `--ml-loss-categories K` | 1 | `-m likelihood`: separate rate classes for the gain rate and the loss rate (each a discrete gamma with mean 1), combined as a grid of at most 16 classes. Not combined with `--ml-rate-categories`. |
| `--ml-gain-shape A`, `--ml-loss-shape A` | estimated | `-m likelihood`: fix the gamma shape of the gain or the loss factor. |
| `--ml-gain-levels K`, `--ml-loss-levels K` | 1 | `-m likelihood`: free levels, MALIN-style: each level has its own probability and rate multiplier (the first fitted level is the reference, multiplier 1), as a grid of at most 16 classes. MALIN's published runs use `--ml-loss-levels 2`. Not combined with the gamma options. Several starting points are tried. |
| `--ml-soft-evidence FILE` | – | `-m likelihood`: a TSV (`site`, `taxon`, `p_present`) of cells whose presence is only probable; the model treats each as "present" with that probability instead of a hard 0, 1 or `?` (SPEC §5.6b). The other methods do not see them. |
| `--ml-origins` | off | `-m likelihood`: add per-position evidence for convergent insertion to `likelihood_sites.tsv` (SPEC §5.6): posterior probability of no, one, or two or more independent origins, and the log likelihood ratio of two or more against one. |
| `--ml-never-seen per-pattern\|global` | `per-pattern` | `-m likelihood`: how never-seen positions are modelled. `per-pattern` conditions each position on being seen given its own pattern of missing cells; `global` is MALIN's correction (one probability that a position has no intron at any genome) and reproduces MALIN's printed log-likelihood. Identical when no cell is missing. |
| `--ml-optimizer em\|bfgs` | `em` | `-m likelihood`: the optimiser. `em` is accelerated EM and handles every option. `bfgs` is a quasi-Newton fit on the logit scale with the exact gradient (it costs nothing beyond the E-step: Fisher's identity gives it from the expected counts); it needs a model without rate classes and is meant for large matrices where EM takes thousands of steps (SPEC §5.5e; measured in `bench/B4_bfgs_bound_carriers`). `ml_iterations` counts E-steps for both. |
| `--ml-gain-le-loss` | off | `-m likelihood`: keep every branch's gain probability at or below its loss probability (as Csűrös 2026 bounds gain by loss). On a terminal branch a lone intron is a real gain or a false intron and one genome cannot tell which; the bound stops an unbounded gain rate from absorbing annotation noise. It costs likelihood only where the data ask for gain above loss (`bench/B4`). |
| `--ml-min-carriers 1\|2` | `1` | `-m likelihood`: condition each position on at least this many genomes showing an intron. `2` goes with `--min-taxa 2`: sites seen in one genome only are then not observed and the likelihood divides by the probability of two or more carriers, instead of modelling the filtered data as if singletons had never existed. Positions with fewer carriers are refused. One extra pass per observable genome for the unseen part; not combined with `--ml-soft-evidence` or `--ml-origins`. |
| `--ml-free-root-branch` | off | With rate classes, do not fix the larger root branch (as MALIN does not). Slower; the root branches are then poorly determined. |
| `--ml-tol X`, `--ml-param-tol Y` | 1e-6, 1e-7; **1e-5, 1e-6 with gamma rate classes** (`--ml-rate-categories`, `--ml-gain-categories` or `--ml-loss-categories` above 1) | `-m likelihood`: stop when an EM cycle gains less than X in log-likelihood and moves no parameter by more than Y. With rate classes EM creeps for a long time near the optimum along directions the data barely constrain; on the J3b data the looser pair stops in 10,895 instead of 25,292 iterations with ln L within 1e-4, gains and losses within 0.1% and the same top 100 origin sites. Give both options to override. Below about 1e-4 / 1e-5 the fit stops too early. **Large matrices, constant rates:** the default can take thousands of iterations (on simulated data, 104 s for 30 taxa x 10,000 sites, almost all of it E-steps). `--ml-tol 1e-4 --ml-param-tol 1e-5` took 12.8 s there; branch gain and loss probabilities moved by at most 0.0013, expected gains and losses by at most 0.3 %, and ln L by 0.02 to 0.43 over five matrices from 10 to 300 taxa and 1,000 to 10,000 sites ([B3](../bench/B3_likelihood_iterations/README.md)). Use 1e-2 / 1e-3 only for a quick look (loss probabilities move by up to 0.0035). This was measured with constant rates only; with rate classes keep the defaults above. A constant-rate fit that is still at the default tolerances and takes more than 5,000 iterations prints a one-line `note:` on stderr suggesting this pair. |

## 5. Reading the results

Start with `out/<alignment>/summary_score.tsv`, then `dollo_sites.tsv`.

- **`matrix.tsv`** — the heart of it. `pattern` is one character per taxon in file order.
- **Dollo** assumes an intron at an exact position and phase arises **once** (at the common ancestor of
  the taxa that carry it) and is then lost independently any number of times. So `gains` is always 1 per
  site and the informative column is **`losses`**: the minimum number of independent losses. A site with
  `dollo_compatible = yes` needs none. Many losses means either that the intron really was ancestral and
  lost repeatedly, or that it arose more than once (parallel gain), or that the tree is wrong. Dollo is
  known to under-estimate ancestral intron density; treat it as one model among several.
- **Fitch parsimony** (`mp`, `mp_sites.tsv`) allows gain and loss at equal cost. Compare it with Dollo on
  the same matrix: where they disagree, the Dollo assumption is doing the work.
- **Weighted Dollo** (`dollo_weighted.tsv`) shows how the totals move as a second origin of a site gets cheaper; where they stop
  changing, the loss counts do not depend on the weighting.
- **Likelihood** (`likelihood_branches.tsv`) gives expected gains and losses per branch, with annotation error modelled (§11).
- **Counts** (`counts_sites.tsv`) need no tree: per-site frequency among *observed* taxa, and the carriers.
- **`pairwise.tsv`** — shared sites, Jaccard and shared/min per taxon pair. Compare pairs only when
  `n_both_observable` is similar: a pair with little overlap looks dissimilar for the wrong reason.

Every column of every file: [`OUTPUTS.md`](OUTPUTS.md).

## 6. Missing data: `?` is not `0`

A cell is **observed** only when the taxon is annotated *and* its alignment row has residues around the
site. Otherwise it is `?`, and scoring gives it no cost: **a gap never counts as an intron loss.**

- Phase 1/2 introns sit inside a residue: the taxon needs residues in columns `c-flank … c+flank`.
- Phase 0 introns sit between residues: the taxon needs residues on *both* sides, in adjacent
  columns (`c-m … c+m-1`, `m = max(flank,1)`). An intron beside an indel is therefore `?`, not placed on
  a different column in each species.
- An annotated intron whose taxon is not aligned around it becomes `?` too (counted in
  `masked_present` and reported as `present_not_observable`) — keeping only the presences in poorly
  aligned regions would bias the table towards gains.
- A taxon with no annotation for the gene is `?` at every site.

[`examples/02_missing_data`](../examples/02_missing_data/README.md) shows the difference: the same taxon
scores 0 losses when gapped and 1 when aligned straight through.

`--flank 1` is a sensible default, not a validated one. If your conclusions change between `--flank 0`,
`1` and `3`, they depend on how gappy the alignment is — say so when reporting them.

## 7. Using MALIN

[MALIN](https://www.iro.umontreal.ca/~csuros/introns/malin/) (Csűrös 2008) reads and writes tables of
one character per intron site. `convert` moves between the two:

```sh
intronfate convert --from-malin Chromo23.table -o matrices      # one matrices/<aln>/matrix.tsv each
intronfate score   --matrix matrices/KOG0004/matrix.tsv -t tree.nwk
intronfate convert --to-malin matrices/*/matrix.tsv -o ours.table  # taxa must be identical; or out/*/matrix.tsv after an analyze run
```

A MALIN site is `(column, phase) = (alipos / 3, alipos % 3)`; phase digits are `3`=phase 0, `1`, `2`.
Export refuses matrices built with `--ignore-phase` (no phase to write), and import of a 0/1 table
without `#MAP` lines produces a phase-less matrix (`phase_mode=ignore`). A 0/1 table *with* `#MAP` lines is read too (MALIN treats `1`, `2`
and `3` alike): the phase then comes from `alipos`. A table that uses `2` or `3` is phase-coded, and a digit that contradicts its `alipos` is an error. See
[`../examples/03_malin`](../examples/03_malin/README.md) for a lossless round trip.

> **Warning: name the taxa so their alphabetical order is the tree's leaf order before running MALIN's command-line programs.**
> `DolloParsimony`, `calculateRASRates` and `computeRASPosteriors` pair table rows with tree tips *by position after sorting the table's
> taxon names*, not by name (checked in `bench/C2_malin_cli_order` with shuffled, renamed and rotated tables). A table whose names do not
> sort in leaf order is silently scored against the wrong tips: no error, plausible numbers, wrong losses and likelihoods. With such names
> a run on the nine-fungi table gave 21,914 losses against 12,371 from the same columns scored correctly (`bench/C1_branch_methods`).
> The fix is to rename the taxa in both files, for example `t01-Spunctatus`, `t02-Mmucedo`, ... in leaf order. `convert` does it on export:
>
> ```sh
> intronfate convert --to-malin matrices/*/matrix.tsv --cli-safe-tree tree.nwk -o safe.table
> # writes safe.table, safe.table.tree.nwk (the renamed tree) and safe.table.names.tsv (new name, old name); not with -o -
> ```
>
> For a table you already have, `python3 scripts/malin_safe_names.py --table T --tree TREE --out-table T2 --out-tree TREE2 --map MAP` does the same.
>
> Use `-`, not `_`, as the separator (MALIN's Newick reader turns `_` into a space). After renaming, MALIN's Dollo counts equal `intronfate score -m dollo`
> branch by branch on complete columns, and its likelihood equals `-m likelihood` at the same parameters (`bench/C3_rogozin_renamed`).
> MALIN does not print the root branch, so leave the root's gains out of a comparison.

### MALIN's own FASTA input: `--malin-fasta`

MALIN reads one aligned protein FASTA per gene family, with the organism and the intron positions in each header.
`matrix` and `analyze` take that input directly, with no GFF, protein FASTA or taxon map, so both tools can run on the same files:

```sh
intronfate analyze --malin-fasta fam1.aln --malin-fasta fam2.aln -t tree.nwk -o out
intronfate matrix  --malin-fasta-dir families/ -o out          # --malin-fasta-list FILE and --malin-fasta-ext EXT work as for --msa; `-` reads one file from a pipe
```

```
>gene1 /organism=Hs {i 23,48 i}
MKV-LLA...
```

* `{i p1,p2 i}` lists, for each intron, the number of coding bases before it (1 = after the first nucleotide). That is this tool's `cds_offset`, so phase is `p mod 3`. The two tags may come in either order and the identifier is the first word of the header. Write `{i i}` for a gene with no introns.
* The organism becomes the taxon name (match it to the tree's tips). An organism with no row in an alignment is missing data (`?`).
* Refused with a message naming the row: no `/organism=`, no `{i … i}`, a position that is 0 or not a whole number, and two rows of one organism in one alignment. Repeated positions in one row are counted once.
* Not allowed together with `--gff`, `--proteins`, `--msa` or `--taxon-map`.
* There are no genomic coordinates: `introns.tsv` shows start and end as 0 and the sequence name as `.`.
* Each file is joined only to its own rows, so identifiers may repeat across families. The alignment name is the file name without its last extension (and `.gz`).

## 8. Troubleshooting

`diagnostics.tsv` counts every kind of problem; `diagnostics_detail.tsv` lists examples (`-v` prints up to 25). Annotation-reader
records first, then the join and the alignment step:

| Diagnostic | Meaning | What to do |
|---|---|---|
| `source_summary` | Informational: transcripts kept, feature rows, lines, malformed lines and directives per annotation file. | Nothing; check the counts look right. |
| `empty_file` | No feature lines were parsed from an annotation file. | Wrong file or format. |
| `no_transcript_key` | A feature has none of the `--transcript-attrs` attributes (default `Parent`, `transcript_id`, ...), so it cannot be grouped. | Usually harmless (stray rows); otherwise set `--transcript-attrs`. |
| `transcript_id_collision` | A transcript id also appears in an earlier annotation file; both records are kept. | Make ids unique across species (e.g. a locus-tag prefix). |
| `strand_unknown` | A transcript had no strand; one was inferred. | Check the GFF. |
| `cds_from_exons` | No CDS features: exons were treated as coding (`--derive-cds-from-exons`). | Expected with that flag; translation is assumed to start at the first exon base. |
| `overlapping_cds` | Two CDS features of a transcript overlap; they were merged. | Usually a malformed model; its offsets may be unreliable. |
| `overlapping_exons` | Overlapping or touching exon features were merged. | Usually harmless (duplicated exon rows). |
| `cds_gap_not_exon_gap` | A gap between CDS features is not a gap between exons: CDS and exon features disagree. The CDS gap is still used as an intron. | Inspect the model. |
| `intron_feature_mismatch` | A coding gap has no matching explicit `intron` feature. | Explicit introns are only a cross-check; inspect the model. |
| `zero_length_cds` | A joined protein has a transcript with no coding length. | Inspect the model. |
| `protein_without_annotation` | Proteins in the FASTA that no transcript names (listed in `unmatched.tsv`). | Normal when the FASTA has more than the annotation; otherwise check ids. |
| `protein_not_in_fasta` | A transcript names a protein that is not in the FASTA. | Check ids; try `--strip-version` or `--id-map`. |
| `no_protein_id` | A transcript carries no protein identifier at all, so nothing can be joined to it (it is also listed in `unmatched.tsv`, with an empty `attempted_protein_id`). | Add `protein_id=` to the CDS rows or a `polypeptide` child feature, or map it with `--id-map`. GTF-style files that name the protein by transcript id are covered by `protein_id_fallback_transcript` instead. |
| `protein_id_fallback_transcript` | Transcripts with no protein id were joined on their transcript id (one informational record per annotation file, with the count). | Normal for funannotate and most GTF, whose protein FASTA ids are transcript ids; otherwise add `protein_id` or use `--id-map`. |
| `length_mismatch` | Protein length ≠ CDS/3 beyond the slack. | Wrong paralog or isoform? Check the join; raise `--length-slack` only if the annotation really omits stops/UTR. |
| `frame_mismatch` | CDS `phase` values disagree with the derived reading frame. | The CDS set is incomplete or inconsistent; offsets may be unreliable for that transcript. |
| `no_cds` | A transcript has no CDS and was dropped. | `--derive-cds-from-exons` if it is protein2genome-style. |
| `intron_before_first_codon` | An intron lies inside a 5' partial codon. | Informational; it is not projectable. |
| `isoform_intron_conflict` | Transcripts of one protein id differ in intron set. | Give isoforms distinct protein ids. |
| `site_beyond_protein_end` | An intron anchors past the protein's last residue. | Often a boundary intron before the stop codon. |
| `row_sequence_mismatch` | Alignment row ≠ protein sequence. | Use the untrimmed protein for the alignment, or rebuild it. |
| `proteins_not_in_alignment` | Some annotated proteins have no row in this alignment (one informational record per alignment: the count and the first few ids). | Expected when several species and families are run together; otherwise check row ids. |
| `unannotated_taxon` / `protein_not_annotated` | An alignment row has no annotation. | Its cells are `?`. |
| `protein_not_in_sequence_set` | An alignment row names a protein that is not among the `-p` / `--proteins*` files given, so no annotation could be joined for it. This is the row's `reason_if_not` in `taxa.tsv`; its cells are `?`. | Pass every genome's proteins (a whole folder: `--proteins-dir`, §3), and check that the row ids are protein ids from that FASTA rather than gene or locus tags — nothing is matched fuzzily, on purpose (§3, requirement 3). |
| `tail_sites_dropped` | Introns anchor past the aligned part of a row. | Expected for trimmed alignments; `--clamp-tail` is the (blunt) alternative. |
| `present_not_observable` | Annotated introns where the taxon isn't aligned around the site. | Reported as `?`; inspect the alignment there. |
| `invalid_utf8` | Non-UTF-8 bytes in an input. | Read lossily; fix the file if the field matters. |

Exit status: `0` success, `1` the run failed *or a required input was missing* (message on stderr), `2` the command line itself could
not be parsed — an unknown flag, or an option clap marks as required (`score` given nothing, since it needs `--matrix`; `analyze`
given nothing is exit `1`, because its inputs are checked once the run starts). So "no `--msa` was given" and "`--tree` is required
to score with dollo" are exit `1`, not `2`.

## 9. Several species, many gene families

The usual real-data layout is one alignment per ortholog family, with each species' protein in it:

```text
fam0001.aln.fasta   >Smaydis_g123-T1  >Scerevisiae_g88-T1  ...     (row ids = protein ids)
species.nwk         ((Smaydis,...),Scerevisiae)...                  (tips = species)
taxon_map.tsv       Smaydis_g123-T1<TAB>Smaydis   Scerevisiae_g88-T1<TAB>Scerevisiae ...
```

```sh
intronfate analyze --gff sp1.gff3.gz --gff sp2.gff3.gz ... -p sp1.faa.gz -p sp2.faa.gz ... \
    --msa-dir alignments/ --msa-ext aln.fasta \
    --taxon-map taxon_map.tsv -t species.nwk -o out
```

One process handles every alignment and writes `out/<alignment>/…`; alignments are processed one at a time and
released, so per-family memory does not grow with the number of families. A family that lacks a species simply has no row
for it, and that tip is scored as missing.

### One matrix for all families: `--combine`

Add `--combine` (to `matrix` or `analyze`) and the tool also stacks every family into one matrix and, for `analyze`, scores it, so the
totals per lineage need no summing afterwards:

```sh
intronfate analyze ... --msa-dir alignments/ --msa-ext aln.fasta -t species.nwk --combine -o out
#   out/<family>/...       as before
#   out/combined/matrix.tsv, dollo_branches.tsv, dollo_sites.tsv, mp_*.tsv, counts_*.tsv, pairwise.tsv, sharing_matrix.tsv, ...
```

or afterwards from per-family matrices, with any of the input forms: `intronfate score --matrix-dir out/ --combine -t species.nwk -o combined/`
(`--matrix-dir` skips a sub-folder named `combined`, so pointing it at the output folder of a `--combine` run does not count the combined matrix twice).

- **Rows.** Every site of every family is one row, labelled `<family>:<column>:<phase>`; the same column in two families is two sites.
  `matrix.tsv` gains `family` and `family_column` columns; `column` is the *shifted* column (each family's columns are offset by its
  alignment length plus 10,000), which is what keeps sites of different families from ever being matched to each other.
  `dollo_sites.tsv`, `mp_sites.tsv`, `counts_sites.tsv` and `presence.tsv` show the family-local column.
- **Taxa** are the union over families, in first-seen order. A taxon that a family lacks is `?` at all of that family's sites: missing data,
  never an absence.
- **Totals.** Dollo, MP and counts are computed per site, so the combined `dollo_branches.tsv` equals the per-family tables summed (the
  tests check this, and so does `bench/V6_orthology_nine_species/check_combined.py` on real data). Pairwise sharing is summed over families
  likewise. Sites keep their family label, so a per-family breakdown is a group-by on the label's first field.
- **Limits.** All families must share phase mode and flank and have distinct names; `--tolerance` must be below 10,000; the combined matrix
  is held in memory (sites × taxa bits), unlike the per-family streaming.
- **`--combined-only`** (with `--combine`) skips the per-family folders and writes just `combined/` plus the run-level `introns.tsv`, `unmatched.tsv` and
  (when there is anything to report) diagnostics. Use it for thousands of families, where the per-family folders are most of the output; the `combined/` files are byte-identical either way
  (tested). Per-family detail stays recoverable from the family prefix of each site label.
[`bench/V2_gff_projection`](../bench/V2_gff_projection/README.md) builds exactly this from BUSCO orthologs.

## 10. Limits

**The result is only as good as the annotation's introns.** A real intron the gene model missed looks exactly like a
loss, and a spurious predicted intron looks like a gain, so per-genome intron sensitivity and precision (for example from
`gffcompare` against a reference annotation) bound how far to trust per-branch loss and gain counts — most of all on the terminal
branches of the least accurate genomes, since internal branches need several species to agree. Report the accuracy of the
annotations you analyse alongside the results. Measure accuracy over just the genes analysed, which can differ a lot from the
genome-wide rate; [`bench/V4_annotation_accuracy`](../bench/V4_annotation_accuracy/README.md) shows how, and
[`bench/V7_annotation_error_sensitivity`](../bench/V7_annotation_error_sensitivity/README.md) how far the measured error moves the Dollo counts.

CDS features define protein space; UTR introns are reported but never projected. One protein per id
(isoforms are unioned and flagged). The likelihood model (`-m likelihood`, §11) allows rate variation across positions with `--ml-rate-categories`.
Time and memory at genome scale (up to 1,000 genomes in one process) are measured in [`bench/V3_gff_scale`](../bench/V3_gff_scale/README.md).

## 11. Likelihood with annotation error (`-m likelihood`)

Dollo and parsimony take every annotated `0` at face value, so a missed intron is counted as a loss. `-m likelihood` fits a
probabilistic gain/loss model in which each genome sees the truth through its own annotation error, and reports *expected* gains,
losses and ancestral presence (model: SPEC §5.5).

```sh
intronfate score --matrix out/combined/matrix.tsv -t species.nwk -m dollo,likelihood \
    --error-rates errors.tsv --ml-bootstrap 100 -o out/ml
```

`errors.tsv` (tab-separated, one row per taxon; taxa not listed are error-free):

```text
taxon        sensitivity  precision
Ncrassa      0.99         0.99
Anidulans    0.89         0.91
```

- `sensitivity`: the fraction of real introns the annotation finds (e.g. gffcompare intron Sn against a reference).
- `precision` (fraction of annotated introns that are real), or `false_rate` directly: the probability that a genome shows an intron
  at a position where it has none. Precision fixes the number of false introns, `carried·(1 − precision)`; the rate divides that by
  every position the genome truly lacks, including the positions nobody shows (estimated by the fit), so it is iterated together
  with the fit until it settles. (Dividing by the matrix columns alone would roughly double the rate.)
- Error rates must be supplied: from the matrix alone a miss and a loss on the genome's own branch cannot be told apart. To see how
  much they matter, rerun with a range of values.
- **Where the numbers come from.** Compare each annotation with a reference annotation of the same assembly (for example `gffcompare`,
  intron level) and restrict the comparison to the genes in your alignments, which are usually modelled much better than the genome
  average. [`bench/V4_annotation_accuracy`](../bench/V4_annotation_accuracy/README.md) does exactly this (`busco_gene_accuracy.py`). A genome
  with no reference cannot be scored; give it a plausible range and compare fits.

Outputs (OUTPUTS.md): `likelihood_branches.tsv` (per branch: gain/loss probability, expected gains, losses and positions present at
the node below, with bootstrap intervals), `likelihood_tips.tsv` (expected misses and false introns per genome),
`likelihood_sites.tsv` (log-likelihood per position, for comparing trees), and `ml_*` lines in `summary_score.tsv`.

Read with care:
- **Losses are well estimated; gains much less** once error is modelled. The number of gains trades off against the number of
  positions never seen and the root probability. Use `--ml-bootstrap` and quote the interval.
- **The root**: the branch from the root to its larger child is fixed to "no change" (`ml_fixed_root_branch`), so `root` means the
  ingroup ancestor and all change between outgroup and ingroup is on the outgroup's branch.
- **Branches with no data**: a genome (or clade) with only `?` cells has a branch the data say nothing about. It is fixed at
  no change (`fixed` = `no_data`) and left out of the totals; a note says how many there are. Its parent may then have a single
  informative child; the parent's branch is fixed too (`unary`) and the change is put on the child's branch.
- At least 4 genomes must have data: conditioning on positions being seen costs one degree of freedom.
- `--min-taxa` must be 1 (each position is conditioned on being seen at least once).
- **Rate variation across positions** (`--ml-rate-categories 4`): positions get one of 4 rate classes from a gamma with shape `α`
  (`ml_gamma_shape`; small means very heterogeneous). Without it, a few fast positions and many slow ones are averaged into one rate;
  slowly changing positions then look like recent gains, so ancestors usually come out poorer and losses fewer than with classes.
  Compare the two fits' `ml_log_likelihood`: the classes
  add one parameter. Branch probabilities in `likelihood_branches.tsv` are then those at the mean rate, and
  `likelihood_sites.tsv` gets each position's posterior rate (`rate`, above 1 = changes more readily). A fit with classes takes
  several times longer; `-vv` prints one line per EM cycle.
- **Separate factors for gain and loss** (`--ml-loss-categories 3`, `--ml-gain-categories 2`, ...): the gain rate and the loss rate of a
  position get their own gamma factors (`ml_gain_shape`, `ml_loss_shape`). Losses often vary much more between positions than gains do, and
  this is the form of MALIN's rate-variation runs (two loss classes, one gain class); a shared factor forces a position that is lost often
  to also be gained often. Compare `ml_log_likelihood` with the shared-class fit using the same number of classes. `likelihood_sites.tsv`
  then has `gain_rate` and `loss_rate` columns (`rate` is their mean).
- **Free levels** (`--ml-loss-levels 2`): instead of gamma slices each level has its own probability and multiplier, reported as
  `ml_loss_level_prob_at_mult` (`probability@multiplier`, the reference level first, multiplier 1). Branch probabilities are those of the
  reference level. This is the model of MALIN's rate-variation output, and with it the fit can be compared with a `.rates` file (SPEC §6b).
- `--ml-bootstrap` resamples whole families when the matrix is combined (`<family>:<column>:<phase>` labels), single positions
  otherwise. Each replicate is a full EM fit, so 100 replicates take about 100 times as long as one fit.

