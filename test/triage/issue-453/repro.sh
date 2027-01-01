# https://github.com/crux-toolkit/crux-toolkit/issues/453
# Bug as reported: crux percolator on a Comet .pin reports a `spectrum neutral
# mass` one proton below Comet's (it read ExpMass as M+H while Comet wrote the
# neutral mass). Evidence of the fix: compare Comet's .pin ExpMass with
# comet.txt's spectrum neutral mass for the same scan, and list the columns
# percolator.target.psms.txt has now.
"$CRUX" comet --no-analytics T --decoy_search 1 --output_percolatorfile 1 \
  --output-dir comet "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > comet.log 2>&1
echo "comet exit=$?"
awk -F'\t' 'FNR == NR { if (FNR > 1 && !($1 in m)) m[$1] = $4; next }
  FNR == 1 { next } $1 == "DefaultDirection" { next }
  n < 3 && !seen[$3]++ { n++; printf "scan %s: comet.txt spectrum neutral mass %s, comet.pin ExpMass %s (difference %.5f)\n",
                          $3, m[$3], $4, $4 - m[$3] }' comet/comet.txt comet/comet.pin
"$CRUX" percolator --no-analytics T --output-dir perc comet/comet.pin > perc.log 2>&1
echo "percolator exit=$?"
echo "percolator.target.psms.txt columns: $(head -1 perc/percolator.target.psms.txt | tr '\t' ' ')"
echo "first row: $(sed -n 2p perc/percolator.target.psms.txt | tr '\t' ' ')"
