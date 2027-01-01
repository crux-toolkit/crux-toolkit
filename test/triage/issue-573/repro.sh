# https://github.com/crux-toolkit/crux-toolkit/issues/573
# Evidence: lnNumDSP differs between target and decoy rows of the pin file
# (expected ln(523) = 6.2596 for all ten PSMs). Inputs are the issue's
# own attachments.
cp "$ISSUE_DIR"/sample.target.txt "$ISSUE_DIR"/sample.decoy.txt .
cut -f12 sample.target.txt | sort | uniq -c | sed 's/^/target distinct matches: /'
cut -f12 sample.decoy.txt  | sort | uniq -c | sed 's/^/decoy distinct matches: /'

"$CRUX" percolator --no-analytics T --output-dir out sample.target.txt > log.txt 2>&1
echo "percolator exit=$?"
pin="$(ls out/*pin* 2>/dev/null | head -1)"
[[ -z "$pin" ]] && { tail -5 log.txt; exit 1; }
echo "pin file: $(basename "$pin")"
awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "Label") l = i; if ($i == "lnNumDSP") d = i }; next }
  $l == "1" || $l == "-1" { print "Label=" $l " lnNumDSP=" $d }
' "$pin" | sort | uniq -c
