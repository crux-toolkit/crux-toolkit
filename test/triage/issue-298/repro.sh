# https://github.com/crux-toolkit/crux-toolkit/issues/298
# Evidence: tide-search with exact p-values refused every non-tsv format
# ("FATAL: Exact p-value with pin-output, pepxml-output, mzid-output or
# sqt-output file formats is not allowed yet"). On master the old
# --exact-p-value option is gone; p-values come from
# --score-function combined-p-values (needs --mz-bin-width >= 1), and that
# runs with all four formats on.
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
echo "tide-index exit=$?"

"$CRUX" tide-search --no-analytics T --exact-p-value T --pepxml-output T \
  --output-dir old "$SMOKE_DATA/demo.ms2" yeast.idx > old.log 2>&1
echo "--- tide-search --exact-p-value T --pepxml-output T: exit=$?"
grep -A1 FATAL old.log | sed 's/^/  /'

"$CRUX" tide-search --no-analytics T --score-function combined-p-values \
  --mz-bin-width 1.0005079 --pin-output T --pepxml-output T --mzid-output T \
  --sqt-output T --output-dir new "$SMOKE_DATA/demo.ms2" yeast.idx > new.log 2>&1
echo "--- tide-search --score-function combined-p-values, all formats: exit=$?"
grep -c "not allowed" new.log | sed 's/^/  "not allowed" lines in log: /'
for f in new/tide-search.target.*; do printf '  %s %s bytes\n' "$(basename "$f")" "$(wc -c < "$f")"; done
