# https://github.com/crux-toolkit/crux-toolkit/issues/396
# Reported: make-pin fills deltLCn, deltCn and Sp with zeroes for tide-search
# input. Evidence: for each of those pin columns, how many rows are 0 versus
# the matching tide-search column (delta_lcn, delta_cn, sp score). --compute-sp
# no longer exists on master (no command accepts it), so Tide has no Sp.
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --top-match 5 \
  --output-dir tide "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
echo "tide-search exit=$?"
"$CRUX" make-pin --no-analytics T --output-dir pin tide/tide-search.txt > pin.log 2>&1
echo "make-pin exit=$?"
zeros() {  # $1 file, $2 column name: "column: rows=..., zero=..."
  [[ -f "$1" ]] || { echo "  missing file: $1"; return; }
  awk -F'\t' -v col="$2" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == col) c = i
                                    if (!c) { print "  " col ": (no such column)"; exit } next }
    $1 == "DefaultDirection" { next } { n++; z += ($c + 0 == 0) }
    END { if (c) printf "  %-12s rows=%d zero=%d\n", col, n, z }' "$1"
}
echo "tide-search.txt:"
for c in delta_lcn delta_cn "sp score"; do zeros tide/tide-search.txt "$c"; done
pin=$(ls pin/*.pin | head -1)
echo "$(basename "$pin"):"
for c in deltLCn deltCn Sp lnrSp; do zeros "$pin" "$c"; done
