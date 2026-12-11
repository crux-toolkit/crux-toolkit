# https://github.com/crux-toolkit/crux-toolkit/issues/272
# Request: tide-index should treat "*" as a stop codon (a cleavage point).
# Evidence: tide-index --peptide-list on one protein with a "*" after a K,
# and on the same protein without it.
printf '>p1\nMAAAGGGK*LLLLPPPRSSSSCAAAK\n' > star.fasta
printf '>p1\nMAAAGGGKLLLLPPPRSSSSCAAAK\n' > nostar.fasta
for f in star nostar; do
  "$CRUX" tide-index --no-analytics T --peptide-list T --output-dir $f $f.fasta $f.idx > $f.log 2>&1
  status=$?
  echo "$f.fasta ($(sed -n 2p $f.fasta)): exit=$status; target peptides: $(tail -n +2 $f/tide-index.peptides.txt | cut -f1 | tr '\n' ' ')"
  grep -o 'Ignoring .*' $f.log | sed 's/^/  log: /'
done
