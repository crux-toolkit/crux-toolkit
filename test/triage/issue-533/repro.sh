# https://github.com/crux-toolkit/crux-toolkit/issues/533
# Request: let crux comet search Comet's indexed databases. Evidence: crux now
# has comet-index; index a copy of small-yeast.fasta (comet-index writes
# <fasta>.idx next to the FASTA, not in --output-dir), search demo.ms2 with
# crux comet against the FASTA and against the index, and compare.
cp "$SMOKE_DATA/small-yeast.fasta" yeast.fasta
"$CRUX" comet-index --no-analytics T --output-dir ci yeast.fasta > ci.log 2>&1
echo "comet-index exit=$?; --output-dir has: $(ls ci | tr '\n' ' '); next to the FASTA: $(ls yeast.fasta.* | tr '\n' ' ')"
for db in yeast.fasta yeast.fasta.idx; do
  d=c-${db##*.}
  "$CRUX" comet --no-analytics T --output-dir $d "$SMOKE_DATA/demo.ms2" $db > $d.log 2>&1
  status=$?
  echo "comet on $db: exit=$status $(grep -m1 FATAL $d.log); comet.txt rows: $(( $(grep -vc '^#' $d/comet.txt) - 1 )), spectra: $(awk -F'\t' 'NR > 1 { s[$1] = 1 } END { print length(s) }' $d/comet.txt)"
done
