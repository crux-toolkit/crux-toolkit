# https://github.com/crux-toolkit/crux-toolkit/issues/110
# Request: Tide should be driven by digestion rules rather than enzyme names.
# Evidence: tide-index has --custom-enzyme (a rule string); whether a rule
# equal to trypsin's gives the same peptides as --enzyme trypsin; and how
# the source maps names to rules.
"$CRUX" tide-index --no-analytics T --peptide-list T --output-dir byname \
  "$SMOKE_DATA/small-yeast.fasta" a.idx > a.log 2>&1
echo "--enzyme trypsin: exit=$? targets=$(( $(wc -l < byname/tide-index.peptides.txt) - 1 ))"
"$CRUX" tide-index --no-analytics T --peptide-list T --enzyme custom-enzyme --custom-enzyme '[RK]|{P}' \
  --output-dir byrule "$SMOKE_DATA/small-yeast.fasta" b.idx > b.log 2>&1
echo "--custom-enzyme '[RK]|{P}': exit=$? targets=$(( $(wc -l < byrule/tide-index.peptides.txt) - 1 ))"
cmp -s <(tail -n +2 byname/tide-index.peptides.txt | cut -f1 | sort) <(tail -n +2 byrule/tide-index.peptides.txt | cut -f1 | sort) &&
  echo "same target peptides" || echo "target peptides differ"
