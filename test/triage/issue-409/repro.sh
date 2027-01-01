# https://github.com/crux-toolkit/crux-toolkit/issues/409
# Reported: spectral-counts writes a parsed database "<fasta>-binary-fasta"
# into the current directory, not the output dir and with no process ID, so
# parallel runs from one directory collide ("Failed to open file to parse
# database"); the file isn't always cleaned up. Evidence: 8 concurrent runs
# from the same directory (each with its own --output-dir), and the files
# left in the directory after a run that fails.
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --output-dir tide "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
"$CRUX" percolator --no-analytics T --output-dir perc tide/tide-search.txt > perc.log 2>&1
echo "setup (tide-index, tide-search, percolator) exit=$?"
psms=perc/percolator.target.psms.txt
mkdir db && cp "$SMOKE_DATA/small-yeast.fasta" db/yeast.fasta
mkdir run && cd run
for i in 1 2 3 4 5 6 7 8; do
  ( "$CRUX" spectral-counts --no-analytics T --threshold 0.99 --protein-database ../db/yeast.fasta \
      --output-dir sc$i ../$psms > sc$i.log 2>&1; echo "run $i exit=$?" > sc$i.status ) &
done
wait
cat sc*.status | sort | awk '{ print } $3 != "exit=0" { bad++ } END { printf "%d of 8 concurrent runs failed\n", bad }'
grep -h -m1 FATAL sc*.log | sort | uniq -c | sed 's/^/  /'
rm -rf sc*
"$CRUX" spectral-counts --no-analytics T --threshold 0.00001 --protein-database ../db/yeast.fasta \
  --output-dir fail ../$psms > fail.log 2>&1
echo "run with no PSM passing --threshold: exit=$? $(grep -m1 FATAL fail.log)"
echo "left in the working directory: $(ls | grep -v -e '^fail' | tr '\n' ' ')"
