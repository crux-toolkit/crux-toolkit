# https://github.com/crux-toolkit/crux-toolkit/issues/335
# Reported: if assign-confidence's tab-delimited input lacks some columns, the
# output still has them, filled with junk. Evidence: input with only scan,
# charge, xcorr score, sequence and protein id (cut from the smoke
# assign-concat-tide-search.txt); the output header and first row.
cut -f2,3,10,18,21 "$SMOKE_DATA/assign-concat-tide-search.txt" > min.txt
echo "input columns: $(head -1 min.txt | tr '\t' '|')"
"$CRUX" assign-confidence --no-analytics T --output-dir ac min.txt > ac.log 2>&1
echo "assign-confidence exit=$?"
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[i] = $i; next }
  NR == 2 { for (i = 1; i <= NF; i++) printf "  %-26s %s\n", h[i], $i; exit }' ac/assign-confidence.target.txt
