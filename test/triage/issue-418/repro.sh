# https://github.com/crux-toolkit/crux-toolkit/issues/418
# Reported: with param-medic turned on (--auto-precursor-window), cascade-
# search keeps the default precursor-window instead of the estimated one, and
# its log has no param-medic output. Evidence: param-medic lines in the log
# and the precursor-window value used, for tide-search and cascade-search
# on the same K562 mzML with --auto-precursor-window warn.
awk '/^>/ { n++ } n <= 50' "$SMOKE_DATA/lfq-pipeline-human.fasta" > first50.fasta
"$CRUX" tide-index --no-analytics T --output-dir i1 "$SMOKE_DATA/lfq-pipeline-human.fasta" db1 > i1.log 2>&1
"$CRUX" tide-index --no-analytics T --output-dir i2 first50.fasta db2 > i2.log 2>&1
mzml="$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML"
"$CRUX" tide-search --no-analytics T --auto-precursor-window warn --output-dir ts "$mzml" db1 > ts.log 2>&1
echo "tide-search exit=$?"
"$CRUX" cascade-search --no-analytics T --auto-precursor-window warn --output-dir cs "$mzml" db1,db2 > cs.log 2>&1
echo "cascade-search exit=$?"
for d in ts cs; do
  echo "--- $d: param-medic lines in log: $(grep -ciE 'param-medic|precursor.*(estimat|window)' $d.log)"
  grep -iE 'param-medic|estimat' $d.log | head -3 | cut -c1-160 | sed 's/^/  /'
  echo "  precursor-window in params file: $(grep -E '^precursor-window=' $d/*.params.txt)"
done
