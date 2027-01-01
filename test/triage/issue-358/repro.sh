# https://github.com/crux-toolkit/crux-toolkit/issues/358
# Reported: cascade-search --file-column F still prints the file column, and
# its value is the output location rather than the spectrum file. Evidence:
# whether cascade-search accepts --file-column, and the first columns of its
# output with and without it.
# Two-step cascade: all of lfq-pipeline-human.fasta, then its first 50 proteins.
awk '/^>/ { n++ } n <= 50' "$SMOKE_DATA/lfq-pipeline-human.fasta" > first50.fasta
"$CRUX" tide-index --no-analytics T --output-dir i1 "$SMOKE_DATA/lfq-pipeline-human.fasta" db1 > i1.log 2>&1
"$CRUX" tide-index --no-analytics T --output-dir i2 first50.fasta db2 > i2.log 2>&1
echo "tide-index exit=$?"
for opt in "" "--file-column F"; do
  d=cs${opt:+-nofile}
  "$CRUX" cascade-search --no-analytics T $opt --output-dir $d \
    "$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML" db1,db2 > $d.log 2>&1
  echo "--- cascade-search ${opt:-(default)}: exit=$?"
  grep -m2 -E 'FATAL|->' $d.log | sed 's/^/  log: /'
  grep -E 'Accepted [0-9]+ PSMs' $d.log | sed 's/^/  log: /'
  for f in $(ls $d/*.txt 2>/dev/null); do
    case $f in *log.txt|*params.txt) continue;; esac
    echo "  $(basename "$f"): $(head -1 "$f" | cut -f1-4 | tr '\t' '|') / row 1: $(sed -n 2p "$f" | cut -f1-4 | tr '\t' '|' | sed 's|^.*/||')"
    echo "  distinct values of column 1: $(tail -n +2 "$f" | cut -f1 | sort -u | sed 's|^.*/||' | tr '\n' ' ')"
  done
done
