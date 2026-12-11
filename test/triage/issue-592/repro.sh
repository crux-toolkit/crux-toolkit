# https://github.com/crux-toolkit/crux-toolkit/issues/592
# Reported: besides its documented outputs, DIAmeter leaves spectrumrecords
# files (ms1, ms2) and diameter.tmp.txt, and puts Percolator's output in a
# nested subdirectory. Evidence: the files diameter leaves in --output-dir.
# Index and search arguments as in test/smoke-tests/features/diameter.feature.
"$CRUX" tide-index --no-analytics T --seed 7 --decoy-format peptide-reverse --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" diameter --no-analytics T --top-match 5 --prec-ppm 10 --frag-ppm 10 --output-dir dm "$SMOKE_DATA/diameter_test.mzXML" yeast.idx > dm.log 2>&1
echo "diameter exit=$? $(grep -m1 FATAL dm.log)"
( cd dm && find . -type f -o -type d | sort | sed 's|^\./||' | grep -v '^\.$' | sed 's/^/  /' )
