# https://github.com/crux-toolkit/crux-toolkit/issues/478
# Reported: Spectrum::Deisotope loops `fragCharge < maxCharge`, so fragment
# charges equal to the precursor charge are never checked, although the
# comment says "from one to the charge state of the precursor".
# Evidence: scan 17 of demo.ms2 (precursor 2+ only) plus two synthetic
# isotope pairs, each a monoisotopic peak (1000) with a weaker +1 isotope
# (500): pair A spaced for a 1+ fragment (300.0 / 301.00336), pair B for a 2+
# fragment (400.0 / 400.50168). The "isotope ... peaks" count in tide-search's
# log, with --deisotope 10, against the same scan without the pairs.
grep -n 'fragCharge < maxCharge' "$ISSUE_DIR/../../../src/app/tide/spectrum_collection.cc" 2>/dev/null | sed 's/^/source: /'
awk '$1 == "S" { p = ($2 == 17) } p' "$SMOKE_DATA/demo.ms2" > plain.ms2
awk 'BEGIN { split("300.0 1000|301.00336 500|400.0 1000|400.50168 500", add, "|"); k = 1 }
     $1 ~ /^[0-9.]+$/ { while (k <= 4) { split(add[k], a, " "); if (a[1] + 0 >= $1 + 0) break
                                         print a[1], a[2]; k++ } }
     { print } END { while (k <= 4) { split(add[k], a, " "); print a[1], a[2]; k++ } }' plain.ms2 > pairs.ms2
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
for f in plain pairs; do
  "$CRUX" tide-search --no-analytics T --deisotope 10 --precursor-window 1000 \
    --output-dir ts-$f $f.ms2 yeast.idx > ts-$f.log 2>&1
  status=$?
  echo "$f.ms2 (precursor charges: $(awk '$1 == "Z" { printf "%s+ ", $2 }' $f.ms2)): exit=$status $(grep -o 'Deleted .* peaks' ts-$f.log)"
done
echo "pairs.ms2 should delete 2 more isotope peaks than plain.ms2 (one per pair); 1 more means the 2+ pair was not checked."
