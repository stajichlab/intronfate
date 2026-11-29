#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 2 --mem 16gb --time 01:00:00 -p batch
#SBATCH --job-name=B3_hint
#SBATCH --output=/rhome/jstajich/projects/intronfate_main/bench/B3_likelihood_iterations/logs/B3_hint.%j.log
# Build, lint, test, and check the slow-fit hint end to end: 30 taxa x 10,000 sites (11,458 iterations at the default tolerance in B3)
# must print the note; the same fit with --ml-tol 1e-4 --ml-param-tol 1e-5 must not. Run from the fresh clone with this branch's files.
set -uo pipefail
module load rust >/dev/null 2>&1 || true
cd ~/projects/intronfate_main
cargo fmt --check 2>&1 | head -5; echo "fmt rc=$?"
cargo build --release --locked 2>&1 | tail -1
cargo clippy --workspace --release -- -D warnings 2>&1 | tail -2
cargo test --workspace --release --no-fail-fast 2>&1 | grep -E "^test result|FAILED|panicked"
INTRONFATE=$PWD/target/release/intronfate python3 -I scripts/test_doc_samples.py 2>&1 | tail -3
B=$PWD/target/release/intronfate; D=${SCRATCH:-/tmp}/b3hint; rm -rf "$D"; mkdir -p "$D"
python3 -I bench/B2_scaling/make_scaling_data.py "$D/d" 30 10000
$B convert --from-malin "$D/d.table" -o "$D/m" >/dev/null; M=$(ls "$D"/m/*/matrix.tsv | head -1)
echo "--- default tolerance (expect the note)"; $B score --matrix "$M" -t "$D/d.nwk" -m likelihood -o "$D/o1" 2>&1 >/dev/null | grep -c "note: likelihood"
echo "--- looser tolerance (expect 0)"; $B score --matrix "$M" -t "$D/d.nwk" -m likelihood --ml-tol 1e-4 --ml-param-tol 1e-5 -o "$D/o2" 2>&1 >/dev/null | grep -c "note: likelihood"
