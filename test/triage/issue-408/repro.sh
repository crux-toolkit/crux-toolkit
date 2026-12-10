# https://github.com/crux-toolkit/crux-toolkit/issues/408
# Reported: with several threads and --top-match > 1, tide-search's pepXML
# splits one spectrum's search_hits over several <spectrum_query> elements.
# Evidence: the number of <spectrum_query> elements vs distinct spectrum
# attributes (equal = no split), and the hits-per-query histogram, for three
# 8-thread runs and one 1-thread run on a human K562 file.
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/lfq-pipeline-human.fasta" human.idx > index.log 2>&1
echo "tide-index exit=$?"
for run in t8-a t8-b t8-c t1; do
  threads=8; [[ $run == t1 ]] && threads=1
  "$CRUX" tide-search --no-analytics T --num-threads $threads --top-match 5 --concat T \
    --pepxml-output T --output-dir $run \
    "$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML" human.idx > $run.log 2>&1
  status=$?
  x=$run/tide-search.pep.xml
  printf '%s (num-threads %d): exit=%d spectrum_query=%d distinct spectra=%d search_hit=%d txt rows=%d hits/query=' \
    $run $threads $status "$(grep -c '<spectrum_query' $x)" \
    "$(grep -o '<spectrum_query spectrum="[^"]*"' $x | sort -u | wc -l)" \
    "$(grep -c '<search_hit ' $x)" "$(( $(wc -l < $run/tide-search.txt) - 1 ))"
  awk '/<spectrum_query/ { if (q) c[n]++; q = 1; n = 0 } /<search_hit / { n++ }
       END { if (q) c[n]++; for (k in c) printf "%s:%d ", k, c[k]; print "" }' $x
done
for run in t8-a t8-b t8-c; do
  cmp -s <(grep -o '<spectrum_query spectrum="[^"]*"' $run/tide-search.pep.xml) \
         <(grep -o '<spectrum_query spectrum="[^"]*"' t1/tide-search.pep.xml) &&
    echo "$run: same spectrum_query order as t1" || echo "$run: spectrum_query order differs from t1"
done
