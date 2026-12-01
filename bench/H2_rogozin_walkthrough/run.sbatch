#!/bin/bash
#SBATCH -J h2_rog
#SBATCH -p epyc
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 00:20:00
#SBATCH -o logs/h2.%j.out
# H2: the Rogozin commands of docs/WALKTHROUGH.md, run as written (scores, likelihood, one-site plot). Purgeable: results/ logs/
set -eu
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
BIN=$HOME/projects/intron_projector/bench/C1_branch_methods/repo/target/release/intronfate
M=$HOME/projects/intron_projector/Malin/test
rm -rf results; mkdir -p results; cd results
$BIN convert --from-malin $M/rogozin_introns_table -o matrices
MAT=$(ls matrices/*/matrix.tsv)
$BIN score --matrix $MAT -t $M/Rogozin-ecdysozoa.tre -m dollo,mp,counts -o score
cat score/summary_score.tsv
column -t -s$'\t' score/dollo_branches.tsv | head -20
S=$(awk 'NR>2{print $1; exit}' $MAT); echo "site $S"
$BIN plot --matrix $MAT -t $M/Rogozin-ecdysozoa.tre --style matrix --site "$S" -o one_site.svg 2>&1 | tail -2 || true
ls -l
