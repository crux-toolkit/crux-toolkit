# https://github.com/crux-toolkit/crux-toolkit/issues/442
# Reported (Windows 10): --overwrite T gives an error when a run has to
# replace existing output files. Evidence: the same tide-index and
# tide-search run twice into the same --output-dir with --overwrite T; the
# second runs must exit 0 and replace the files (log timestamps change).
# Meant for a windows-2022 runner; on Linux it is the baseline.
for i in 1 2; do
  "$CRUX" tide-index --no-analytics T --overwrite T --output-dir out \
    "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index$i.log 2>&1
  s1=$?
  "$CRUX" tide-search --no-analytics T --overwrite T --output-dir out \
    "$SMOKE_DATA/demo.ms2" yeast.idx > search$i.log 2>&1
  s2=$?
  echo "pass $i: tide-index exit=$s1 tide-search exit=$s2 $(grep -h -m1 -E 'FATAL|rror' index$i.log search$i.log | head -1)"
  echo "  out/: $(ls out | tr '\n' ' ')"
  grep -m1 -oE '[A-Z][a-z]{2} [A-Z][a-z]{2} +[0-9]+ [0-9:]+' out/tide-search.log.txt | sed 's/^/  tide-search.log.txt written at: /'
  sleep 1
done
