#!/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 16gb --time 01:00:00 -p epyc
#SBATCH --job-name=c3_rog_renamed
#SBATCH --output=logs/c3.%j.log
# C3: unpark B1's likelihood comparison. B1 fitted MALIN's calculateRASRates on the Rogozin table and got parameters intronfate scored at
# -30,984 (its own maximum is -17,817.36), because the CLI paired table rows with tips by sorted-name position (bench/C2). Here the taxa
# are renamed t1_.. in leaf order (scripts/malin_safe_names.py) and the same fits are repeated. If the diagnosis is right, intronfate's
# lnL at MALIN's parameters is about -17,817 (constant rates). Inputs: B1's results_rog/{matrix.malin.table,tree.labelled.nwk}.
# Needs ../C1_branch_methods/repo (this repo's branch, rsynced). Purgeable: results/ logs/
set -euo pipefail
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
REPO=$HERE/../C1_branch_methods/repo
IN=~/projects/intronfate_main/bench/B1_malin_timing/results_rog
JAR=~/projects/intron_projector/Malin/Malin.jar; P=ca.umontreal.iro.evolution.introns
module load rust >/dev/null 2>&1 || true; module load java >/dev/null 2>&1 || true
export CARGO_TARGET_DIR=$SCRATCH/target
R=results; rm -rf $R; mkdir -p $R
python3 -I $REPO/scripts/malin_safe_names.py --table $IN/matrix.malin.table --tree $IN/tree.labelled.nwk \
  --out-table $R/safe.table --out-tree $R/safe.nwk --map $R/map.tsv
echo "leaf order and new names:"; cat $R/map.tsv
evalrates() {  # <rates file> -> "max<TAB>at_malin"
  (cd $REPO && INTRONFATE_MALIN_TABLE=$HERE/$R/safe.table INTRONFATE_MALIN_RATES=$1 INTRONFATE_MALIN_NEVER_SEEN=global \
    cargo test --release --locked -p intronfate-core --test malin_rates -- --ignored --nocapture 2>&1 \
    | sed -n "s/.*maximum \(-[0-9.]*\).*MALIN's parameters \(-[0-9.]*\).*/\1\t\2/p" | head -1)
}
printf 'variant\tswitches\tintronfate_max\tlnL_at_malin\tmalin_own_lnl\n' > $R/summary.tsv
run() {  # run <name> <switches...>
  local name=$1; shift
  java -Xmx8g -cp $JAR $P.calculateRASRates "$@" $R/safe.table $R/safe.nwk > $R/rates.$name.out 2> $R/rates.$name.err || echo "variant $name exited non-zero" >&2
  local own; own=$(java -Xmx8g -cp $JAR $P.computeRASPosteriors $R/safe.table $R/safe.nwk $R/rates.$name.out 2>&1 | grep -i -m2 'likelihood\|lnL' | tr '\n' ' ' | tr '\t' ' ')
  printf '%s\t%s\t%s\t%s\n' "$name" "$*" "$(evalrates $HERE/$R/rates.$name.out)" "$own" >> $R/summary.tsv
}
run default
run eps_round -opt-eps 1e-10 -opt-round 1000
run lowloss1 -low-loss-levels 1
cat $R/summary.tsv
