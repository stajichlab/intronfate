#!/bin/sh
# Example 5: nine fungi, three single-copy families, from alignments and GFFs to scores and figures.
# Usage: run.sh [output-dir]      (set INTRONFATE to the binary if it is not on PATH)
set -eu
cd "$(dirname "$0")"
BIN="${INTRONFATE:-intronfate}"
OUT="${1:-out}"
rm -rf "$OUT"
ls gff/*.gff3 > "$OUT.gffs.txt"
"$BIN" analyze --gff-list "$OUT.gffs.txt" --proteins-dir proteins --proteins-ext faa \
    --msa-dir alignments --msa-ext aln.fasta --taxon-map taxon_map.tsv \
    -t species.nwk --outgroup Spunctatus -m dollo,mp,counts --reconstructions \
    --combine -o "$OUT" > "$OUT.log"
rm -f "$OUT.gffs.txt"
# figures: one gene view and one matrix view per family, and the matrix view of all three families together
mkdir -p "$OUT/figures"
for fam in OG0002751 OG0003147 OG0003209; do
    for style in gene matrix; do
        "$BIN" plot --matrix "$OUT/$fam.aln/matrix.tsv" -t species.nwk --outgroup Spunctatus \
            --style "$style" --title "$fam ($style view)" -o "$OUT/figures/${fam}_$style.svg"
    done
done
"$BIN" plot --matrix "$OUT/combined/matrix.tsv" --family OG0003209.aln -t species.nwk --outgroup Spunctatus \
    --style gene -o "$OUT/figures/combined_OG0003209_gene.svg"
cat "$OUT/combined/summary_score.tsv"
