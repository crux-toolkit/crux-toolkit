# https://github.com/crux-toolkit/crux-toolkit/issues/467
# Request: spectral-counts should treat each input file as a sample and
# write a protein x sample matrix. Evidence: two PSM files (two copies of
# one Percolator result) given together give one quantity column.
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --output-dir tide "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
"$CRUX" percolator --no-analytics T --output-dir perc tide/tide-search.txt > perc.log 2>&1
cp perc/percolator.target.psms.txt sampleA.txt; cp perc/percolator.target.psms.txt sampleB.txt
"$CRUX" spectral-counts --no-analytics T --threshold 0.99 --protein-database "$SMOKE_DATA/small-yeast.fasta" \
  --output-dir sc sampleA.txt sampleB.txt > sc.log 2>&1
echo "spectral-counts with 2 input files: exit=$?; output columns: $(head -1 sc/spectral-counts.target.txt | tr '\t' '|')"
"$CRUX" spectral-counts 2>&1 | grep -E '^ +\[--' | grep -ciE 'sample|matrix' | sed 's/^/options mentioning sample or matrix: /'
