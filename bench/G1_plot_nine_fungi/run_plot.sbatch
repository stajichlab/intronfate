#!/bin/bash
#SBATCH -J plot_g1
#SBATCH -p batch
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 00:20:00
#SBATCH -o logs/plot_g1.%j.out
# G1: draw real nine-fungi gene families with `intronfate plot` (matrices from V6 A_strict). Purgeable: repo/ logs/
set -eu
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
V6=$HOME/projects/intron_projector/bench/V6_orthology_nine_species
(cd repo && cargo build --release -q)
BIN=$HERE/repo/target/release/intronfate
mkdir -p results
for f in OG0003209 OG0002751 OG0003147; do
  m=$V6/results_projection/A_strict/$f.aln/matrix.tsv
  for st in gene matrix; do
    $BIN plot --matrix "$m" -t $V6/species.nwk --style $st --title "$f ($st)" -o results/${f}_$st.svg
  done
done
ls -l results
