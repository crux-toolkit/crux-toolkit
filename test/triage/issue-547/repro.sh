# https://github.com/crux-toolkit/crux-toolkit/issues/547
# Request: when Percolator reads Comet results, add -log(E-value) as a
# feature. Evidence: comet.txt has an e-value column; the features in the
# pin make-pin writes from it.
"$CRUX" comet --no-analytics T --decoy_search 1 --output-dir comet \
  "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > comet.log 2>&1
echo "comet exit=$?; comet.txt e-value column: $(head -1 comet/comet.txt | tr '\t' '\n' | grep -c '^e-value$')"
"$CRUX" make-pin --no-analytics T --output-dir pin comet/comet.txt > pin.log 2>&1
echo "make-pin exit=$?; pin columns: $(head -1 pin/*.pin | tr '\t' ' ')"
echo "  E-value-like features: $(head -1 pin/*.pin | tr '\t' '\n' | grep -ciE 'eval|expect')"
