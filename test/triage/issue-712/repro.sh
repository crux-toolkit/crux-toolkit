# https://github.com/crux-toolkit/crux-toolkit/issues/712
# Reported: subtract-index writes an empty peptide list. By construction the
# result should hold exactly the peptide(s) of short.fa missing from
# shorter.fa. Evidence: the peptide lists of both indexes and of the result.
printf '>short_protein\nACACACACKDEDEDEDEDEDERFGFGFGFGFGF\n' > short.fa
printf '>short_protein\nACACACACKDEDEDEDEDEDE\n' > shorter.fa
"$CRUX" tide-index --no-analytics T --peptide-list T --output-dir short short.fa short > short.log 2>&1
echo "tide-index short exit=$?"
"$CRUX" tide-index --no-analytics T --peptide-list T --output-dir shorter shorter.fa shorter > shorter.log 2>&1
echo "tide-index shorter exit=$?"
"$CRUX" subtract-index --no-analytics T --peptide-list T --output-dir subtract short shorter subtract > subtract.log 2>&1
echo "subtract-index exit=$?"
grep -m2 -E 'FATAL|WARN' subtract.log
for d in short shorter subtract; do
  for f in $(ls $d/*peptides*.txt $d/*/*peptides*.txt 2>/dev/null); do
    echo "$f: $(wc -l < "$f") lines: $(cut -f1 "$f" | tr '\n' ' ' | cut -c1-150)"
  done
done
