# https://github.com/crux-toolkit/crux-toolkit/issues/491
# Reported: temporary file names don't include the process ID, so processes
# run in the same directory compete for them. Named places: Database.cpp
# (the "-binary-fasta" parsed database) and tide's peptide_mods3.cc.
# Evidence: the two places in the source, and 8 concurrent spectral-counts
# runs (which use Database) in one directory. Full experiment: issue-409.
src="$ISSUE_DIR/../../../src"
grep -n 'binary_suffix = ' "$src/model/Database.cpp" | sed 's/^/source: /'
grep -n 'modified_peptides_partial_' "$src/app/tide/peptide_mods3.cc" | sed 's/^/source: /'
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --output-dir tide "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
"$CRUX" percolator --no-analytics T --output-dir perc tide/tide-search.txt > perc.log 2>&1
cp "$SMOKE_DATA/small-yeast.fasta" yeast.fasta
for i in 1 2 3 4 5 6 7 8; do
  ( "$CRUX" spectral-counts --no-analytics T --threshold 0.99 --protein-database yeast.fasta \
      --output-dir sc$i perc/percolator.target.psms.txt > sc$i.log 2>&1; echo $? > sc$i.status ) &
done
wait
echo "concurrent spectral-counts exit codes: $(cat sc*.status | sort | uniq -c | tr -s ' ' | tr '\n' ';')"
