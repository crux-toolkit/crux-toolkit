# https://github.com/crux-toolkit/crux-toolkit/issues/432
# Reported: cascade-search core-dumps at "Starting search." with
# --num-threads 8 (and 24); 1, 2 and 4 threads worked. Evidence: exit codes
# and output row counts of a two-database cascade (all of
# lfq-pipeline-human.fasta, then its first 50 proteins) on the K562 mzML,
# three times each with 1, 8 and 24 threads. (--compute-sp from the issue no
# longer exists.)
awk '/^>/ { n++ } n <= 50' "$SMOKE_DATA/lfq-pipeline-human.fasta" > first50.fasta
"$CRUX" tide-index --no-analytics T --output-dir i1 "$SMOKE_DATA/lfq-pipeline-human.fasta" db1 > i1.log 2>&1
"$CRUX" tide-index --no-analytics T --output-dir i2 first50.fasta db2 > i2.log 2>&1
echo "tide-index exit=$?"
for t in 1 8 24; do
  for r in a b c; do
    "$CRUX" cascade-search --no-analytics T --num-threads $t --output-dir cs-$t-$r \
      "$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML" db1,db2 > cs-$t-$r.log 2>&1
    status=$?
    echo "num-threads $t run $r: exit=$status, cascade-search.target.txt rows=$(( $(wc -l < cs-$t-$r/cascade-search.target.txt) - 1 )) $(grep -m1 FATAL cs-$t-$r.log)"
  done
done
