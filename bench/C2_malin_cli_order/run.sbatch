#!/bin/bash
#SBATCH -J c2_malin_order
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=2G
#SBATCH -t 00:10:00
#SBATCH -o logs/c2.%j.out
# C2: does MALIN's DolloParsimony pair table rows with tree tips by name or by position? Seconds. Purgeable: logs/ results/
set -u
HERE=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; cd "$HERE"
JAR=$HOME/projects/intron_projector/Malin/Malin.jar; P=ca.umontreal.iro.evolution.introns
rm -rf results; mkdir -p results
python3 -I test_check_c2.py 2>&1 | tail -2
for c in base renamed shuffled rotated phase; do
  echo "=== $c"
  java -Xmx1g -cp $JAR $P.DolloParsimony cases/$c.table cases/$c.nwk > results/$c.out 2> results/$c.err || echo "MALIN exit $?"
  head -3 results/$c.err
  python3 -I check_c2.py cases/$c.nwk cases/$c.table results/$c.out
done
echo "=== tie (E0 D1 C1 B? A0): raw MALIN output, default and -ambiguous variants"
for amb in "" "-ambiguous 0" "-ambiguous 0.25"; do
  echo "--- options: [$amb]"
  java -Xmx1g -cp $JAR $P.DolloParsimony $amb cases/tie.table cases/tie.nwk 2>&1 | grep -v '^#|' | sed -n 1,40p
done
