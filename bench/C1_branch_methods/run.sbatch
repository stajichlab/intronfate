#!/bin/bash
#SBATCH -J c1_branches
#SBATCH -p epyc
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o logs/c1.%j.out
# C1: per-branch gains and losses, intronfate Dollo vs likelihood vs MALIN DolloParsimony, on the V6 nine-fungi tier A matrix.
# Dollo is run on all sites and on subsets (no singletons, complete columns) to find which MALIN filter explains any difference.
# Purgeable: repo/ logs/ results/
set -eu
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
H=$HOME/projects/intron_projector
V6=$H/bench/V6_orthology_nine_species
MATRIX=$V6/results_projection/A_strict/combined/matrix.tsv
TREE=$V6/species.nwk
JAR=$H/Malin/Malin.jar; P=ca.umontreal.iro.evolution.introns
(cd repo && cargo build --release -q)
BIN=$HERE/repo/target/release/intronfate
R=results; rm -rf $R; mkdir -p $R
python3 -I test_compare_branches.py
python3 -I repo/bench/B1_malin_timing/label_internal_nodes.py $TREE $R/tree.labelled.nwk

OG=Spunctatus
$BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m dollo -o $R/d_all
$BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m dollo --min-taxa 2 -o $R/d_min2
$BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m dollo --min-observed 9 -o $R/d_complete
$BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m dollo --min-taxa 2 --min-observed 9 -o $R/d_min2_complete
$BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m likelihood --ml-tol 1e-4 --ml-param-tol 1e-5 -o $R/ml_const
$BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m likelihood --ml-tol 1e-4 --ml-param-tol 1e-5 --ml-min-carriers 2 --min-taxa 2 -o $R/ml_min2 || true

$BIN convert --to-malin $MATRIX -o $R/matrix.malin.table
java -Xmx8g -cp $JAR $P.DolloParsimony $R/matrix.malin.table $R/tree.labelled.nwk > $R/malin_dollo.out 2> $R/malin_dollo.err
grep -c . $R/malin_dollo.out

python3 -I compare_branches.py --tree $R/tree.labelled.nwk --malin $R/malin_dollo.out \
  --dollo all=$R/d_all --dollo min2=$R/d_min2 --dollo complete=$R/d_complete --dollo min2_complete=$R/d_min2_complete \
  --lik const=$R/ml_const > $R/branches.tsv 2> $R/branches.summary.txt
cat $R/branches.summary.txt
column -t -s$'\t' $R/branches.tsv | cut -c1-230
