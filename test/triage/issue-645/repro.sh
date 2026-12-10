# https://github.com/crux-toolkit/crux-toolkit/issues/645
# Request: drop one of DIAmeter's two redundant fragment p-values. Evidence
# that both are still there: both columns in diameter.psm-features.txt, both
# features in the Percolator pin, and both computed in computeMS2Pval().
# (diameter exits 1 on this tiny input, in its final Percolator step, "Fewer
# than 4 bins available for PEP estimation"; the feature files are already
# written by then.)
grep -n 'double ms2pval[12] = ' "$ISSUE_DIR/../../../src/app/DIAmeterApplication.cpp" | sed 's/^/source: /'
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" diameter --no-analytics T --output-dir dm "$SMOKE_DATA/diameter_test.mzXML" yeast.idx > dm.log 2>&1
echo "diameter exit=$? $(grep -m1 FATAL dm.log)"
echo "diameter.psm-features.txt p-value columns: $(head -1 dm/diameter.psm-features.txt | tr '\t' '\n' | grep 'fragment p-value' | tr '\n' ';')"
echo "diameter.features.pin: $(head -1 dm/diameter.features.pin | tr '\t' '\n' | grep -E 'FragPVal' | tr '\n' ' ')"
