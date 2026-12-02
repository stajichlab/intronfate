#!/usr/bin/env bash
# B4: BFGS vs EM, the gain <= loss bound, and the two-carrier condition, on the B2 simulated data (same cells as B3).
# Modes per cell (one run each; wall time, peak RSS, E-steps, lnL, convergence):
#   em           default accelerated EM                       bfgs        --ml-optimizer bfgs
#   em_bound     EM with --ml-gain-le-loss                    bfgs_bound  BFGS with --ml-gain-le-loss
#   k1_min2      --min-taxa 2 (singletons removed), 1-carrier likelihood    k2_min2   --min-taxa 2 --ml-min-carriers 2
# Purgeable: everything is under $OUT. Compare with: python3 -I compare.py $OUT
#   SMOKE=1 ./run.sh      tiny cells, seconds
# Environment: INTRONFATE, CELLS ("taxa:sites ..."), MODES, OUT, CELL_TIMEOUT (1800).
set -euo pipefail
cd "$(dirname "$0")"
HERE=$PWD; REPO=$(cd ../.. && pwd)
BIN=${INTRONFATE:-$REPO/target/release/intronfate}
OUT=${OUT:-$HERE/results}
CELLS=${CELLS:-"10:10000 30:1000 30:10000 100:1000 300:1000"}
MODES=${MODES:-"em bfgs em_bound bfgs_bound k1_min2 k2_min2"}
if [ "${SMOKE:-0}" = 1 ]; then CELLS="6:30 12:60"; fi
CELL_TIMEOUT=${CELL_TIMEOUT:-1800}
[ -x "$BIN" ] || { echo "missing binary: $BIN" >&2; exit 1; }
rm -rf "$OUT"; mkdir -p "$OUT"
TSV=$OUT/runs.tsv
printf 'taxa\tsites\tmode\twall_s\tmax_rss_kb\texit\te_steps\tlnl\tconverged\n' > "$TSV"
echo "intronfate: $("$BIN" --version)  node: $(hostname)"
flags() {
  case "$1" in
    em) echo "" ;;
    bfgs) echo "--ml-optimizer bfgs" ;;
    em_bound) echo "--ml-gain-le-loss" ;;
    bfgs_bound) echo "--ml-optimizer bfgs --ml-gain-le-loss" ;;
    k1_min2) echo "--min-taxa 2" ;;
    k2_min2) echo "--min-taxa 2 --ml-min-carriers 2" ;;
    *) echo "unknown mode $1" >&2; exit 1 ;;
  esac
}
for c in $CELLS; do
  T=${c%%:*}; S=${c##*:}; D=$OUT/data_${T}_${S}; mkdir -p "$D"
  python3 -I "$HERE/../B2_scaling/make_scaling_data.py" "$D/d" "$T" "$S"
  "$BIN" convert --from-malin "$D/d.table" -o "$D/m" > /dev/null
  M=$(ls "$D"/m/*/matrix.tsv | head -1)
  for mode in $MODES; do
    o=$D/o_$mode; rc=0; tf=$(mktemp)
    # shellcheck disable=SC2046
    /usr/bin/time -f '%e\t%M' -o "$tf" timeout "$CELL_TIMEOUT" "$BIN" score --matrix "$M" -t "$D/d.nwk" -m likelihood \
        $(flags "$mode") -vv -o "$o" > "$o.out" 2> "$o.err" || rc=$?
    it=$(python3 -I "$HERE/../B3_likelihood_iterations/read_summary.py" "$o" ml_iterations 2>/dev/null || echo NA)
    ll=$(python3 -I "$HERE/../B3_likelihood_iterations/read_summary.py" "$o" ml_log_likelihood 2>/dev/null || echo NA)
    conv=$(python3 -I "$HERE/../B3_likelihood_iterations/read_summary.py" "$o" ml_converged 2>/dev/null || echo NA)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$T" "$S" "$mode" "$(tail -1 "$tf")" "$rc" "$it" "$ll" "$conv" >> "$TSV"
    rm -f "$tf"
  done
  rm -rf "$D"/m "$D"/d.table
done
cat "$TSV"
