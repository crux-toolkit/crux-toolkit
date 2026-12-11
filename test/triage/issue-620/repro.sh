# https://github.com/crux-toolkit/crux-toolkit/issues/620
# Request: allow DIAmeter to use several threads. Evidence: DIAmeter forces
# num-threads to 1 in its source, and rejects --num-threads.
grep -n 'Params::Set("num-threads"' "$ISSUE_DIR/../../../src/app/DIAmeterApplication.cpp" | sed 's/^/DIAmeterApplication.cpp:/'
"$CRUX" tide-index --no-analytics T --seed 7 --decoy-format peptide-reverse --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" diameter --no-analytics T --num-threads 4 --top-match 5 --prec-ppm 10 --frag-ppm 10 --output-dir dm \
  "$SMOKE_DATA/diameter_test.mzXML" yeast.idx > out.txt 2>&1
echo "diameter --num-threads 4: exit=$? $(grep -A1 FATAL out.txt | tr '\n' ' ' | tr -s '\t ' ' ')"
echo "  threads used (log): $(grep -m1 -i 'thread' out.txt)"
