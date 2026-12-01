#!/bin/bash
#SBATCH -J c4_missing
#SBATCH -p epyc
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 00:40:00
#SBATCH -o logs/c4.%j.out
# C4: what does MALIN DolloParsimony do with a '?' cell? All 0/1 columns with <=1 '?' on a 6-tip tree, one run each (about 250 JVM starts),
# against an independent reference (ref_dollo.py) and against intronfate. Purgeable: results/ logs/. Needs ../C1_branch_methods/repo.
set -u
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
JAR=$HOME/projects/intron_projector/Malin/Malin.jar
BIN=$HERE/../C1_branch_methods/repo/target/release/intronfate
rm -rf results; mkdir -p results
python3 -I test_ref_dollo.py 2>&1 | tail -1
python3 -I build_table.py results/if
$BIN convert --from-malin results/if/all.table -o results/if/m 2>&1 | tail -2
M=$(ls results/if/m/*/matrix.tsv | head -1)
$BIN score --matrix $M -t results/if/tree.nwk -m dollo --min-observed 5 -o results/if/score 2>&1 | tail -2
python3 -I check_intronfate.py results/if/score/dollo_sites.tsv
for v in "default" "amb0 -ambiguous 0" "amb1 -ambiguous 1"; do
  set -- $v; name=$1; shift
  echo "=== MALIN [$*]"
  python3 -I run_patterns.py $JAR results/run_$name "$@" > results/patterns_$name.tsv
  python3 -I summarize.py < results/patterns_$name.tsv
done
