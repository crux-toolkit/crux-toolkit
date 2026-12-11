# https://github.com/crux-toolkit/crux-toolkit/issues/353
# Request: smoke tests for cascade-search (a plain and a threaded run, two
# indexes), with results that actually contain PSMs. Evidence: the active
# (uncommented) Examples rows in features/cascade-search.feature, whether
# any uses --num-threads, and the line count of each expected-results file.
f="$SMOKE_DATA/features/cascade-search.feature"
rows=$(sed -n '/Examples:/,$p' "$f" | grep -E '^ *\|' | tail -n +2)
echo "active example rows: $(printf '%s' "$rows" | grep -c .)  (commented-out rows: $(grep -cE '^ *#+ *\|' "$f"))"
echo "rows using --num-threads: $(printf '%s' "$rows" | grep -c 'num-threads')"
for g in "$SMOKE_DATA"/good_results/cascade-*.txt; do echo "  ${g##*/}: $(wc -l < "$g") lines"; done
