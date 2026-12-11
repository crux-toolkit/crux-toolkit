# https://github.com/crux-toolkit/crux-toolkit/issues/439
# Request: a command converting spectrum files to Tide's spectrumrecords
# format. Evidence: crux spectrum-converter on demo.ms2, and tide-search
# reading its output gives the same PSMs as searching demo.ms2 directly.
"$CRUX" spectrum-converter --no-analytics T --output-dir sc "$SMOKE_DATA/demo.ms2" > sc.log 2>&1
echo "spectrum-converter exit=$?; files: $(ls sc | tr '\n' ' ')"
rec=$(ls sc/*spectrumrecords* | head -1)
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --output-dir ts-ms2 "$SMOKE_DATA/demo.ms2" yeast.idx > a.log 2>&1
"$CRUX" tide-search --no-analytics T --output-dir ts-rec "$rec" yeast.idx > b.log 2>&1
echo "tide-search on $(basename "$rec"): exit=$?"
cmp -s <(cut -f2,3,10- ts-ms2/tide-search.target.txt | sort) <(cut -f2,3,10- ts-rec/tide-search.target.txt | sort) &&
  echo "same target PSMs ($(( $(wc -l < ts-rec/tide-search.target.txt) - 1 )))" || echo "target PSMs differ"
