# https://github.com/crux-toolkit/crux-toolkit/issues/282
# Request: assign-confidence should accept a generic tab-delimited file: the
# user names the score column, targets/decoys come from the protein column,
# and the output is the input plus a q-value column. Evidence: a file with
# its own column names (id, myscore, prot, extra; values from the smoke
# assign-concat-tide-search.txt) run with --score myscore, and the same
# file with the score column renamed to "xcorr score".
awk -F'\t' 'BEGIN { OFS = "\t" } NR == 1 { print "id", "myscore", "prot", "extra"; next }
  { print "psm" NR, $10, $21, "keepme" }' "$SMOKE_DATA/assign-concat-tide-search.txt" > generic.txt
sed '1s/myscore/xcorr score/' generic.txt > generic-xcorr.txt
"$CRUX" assign-confidence --no-analytics T --score myscore --output-dir a1 generic.txt > a1.log 2>&1
echo "--score myscore: exit=$? $(grep -m1 FATAL a1.log)"
"$CRUX" assign-confidence --no-analytics T --output-dir a2 generic-xcorr.txt > a2.log 2>&1
status=$?
echo "score column renamed to 'xcorr score': exit=$status$([[ $status -eq 139 ]] && echo ' (segmentation fault)') $(grep -m1 FATAL a2.log)"
[[ -s a2/assign-confidence.target.txt ]] && echo "  output columns: $(head -1 a2/assign-confidence.target.txt | tr '\t' '|')"
echo "  output rows: $(tail -n +2 a2/assign-confidence.target.txt 2>/dev/null | wc -l)"
