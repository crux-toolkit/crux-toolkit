# https://github.com/crux-toolkit/crux-toolkit/issues/742
# Question: can comet-index's .idx file name be changed (to keep several
# indexes of one FASTA)? --fileroot "should" do it. Evidence: comet-index of
# the same FASTA with --fileroot A and with --output-dir/--fileroot B, and
# the .idx files that exist afterwards.
cp "$SMOKE_DATA/small-yeast.fasta" yeast.fasta
"$CRUX" comet-index --no-analytics T --fileroot A --output-dir outA yeast.fasta > a.log 2>&1
echo "comet-index --fileroot A exit=$?"
"$CRUX" comet-index --no-analytics T --overwrite T --fileroot B --output-dir outB yeast.fasta > b.log 2>&1
echo "comet-index --fileroot B exit=$?"
echo "idx files: $(find . -name '*.idx' | sort | tr '\n' ' ')"
echo "outA: $(ls outA | tr '\n' ' ')"
