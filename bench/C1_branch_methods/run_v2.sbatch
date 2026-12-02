#!/bin/bash
#SBATCH -J c1_v2
#SBATCH -p epyc
#SBATCH -c 4
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o logs/c1v2.%j.out
# C1 v2: the nine-fungi comparison redone with MALIN-safe names (taxa renamed t01-.. in leaf order, scripts/malin_safe_names.py), because
# MALIN's CLI pairs table rows with tips by sorted-name position (bench/C2). MALIN default keeps sites with at most one '?' (9 taxa x 0.2),
# so it is compared with intronfate --min-observed 8; MALIN -ambiguous 0 with --min-observed 9. The root is not printed by MALIN.
# Needs repo/ (built by run.sbatch). Purgeable: results_v2/
set -eu
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
H=$HOME/projects/intron_projector
V6=$H/bench/V6_orthology_nine_species
MATRIX=$V6/results_projection/A_strict/combined/matrix.tsv
TREE=$V6/species.nwk
JAR=$H/Malin/Malin.jar; P=ca.umontreal.iro.evolution.introns
BIN=$HERE/repo/target/release/intronfate
R=results_v2; rm -rf $R; mkdir -p $R
python3 -I repo/scripts/test_malin_safe_names.py 2>&1 | tail -1
python3 -I test_compare_branches.py 2>&1 | tail -1
python3 -I repo/bench/B1_malin_timing/label_internal_nodes.py $TREE $R/tree.labelled.nwk
$BIN convert --to-malin $MATRIX -o $R/matrix.malin.table
python3 -I repo/scripts/malin_safe_names.py --table $R/matrix.malin.table --tree $R/tree.labelled.nwk \
  --out-table $R/safe.table --out-tree $R/safe.nwk --map $R/map.tsv
OG=Spunctatus
for v in "default 8 " "amb0 9 -ambiguous 0"; do
  set -- $v; name=$1; obs=$2; shift 2
  echo "=================== MALIN [$*]  vs  intronfate --min-observed $obs"
  java -Xmx8g -cp $JAR $P.DolloParsimony "$@" $R/safe.table $R/safe.nwk > $R/malin_$name.out 2> $R/malin_$name.err
  $BIN score --matrix $MATRIX -t $TREE --outgroup $OG -m dollo --min-observed $obs -o $R/d_$name 2>&1 | tail -2
  python3 -I compare_branches.py --tree $R/safe.nwk --rename-map $R/map.tsv --malin $R/malin_$name.out \
    --dollo mo$obs=$R/d_$name > $R/branches_$name.tsv 2> $R/branches_$name.summary.txt
  cat $R/branches_$name.summary.txt
  column -t -s$'\t' $R/branches_$name.tsv | cut -c1-200
  # tip presence: MALIN's '# Node present' for tips against intronfate's tips on the same sites
  grep -A12 '^# Node' $R/malin_$name.out | head -12
done
