# https://github.com/crux-toolkit/crux-toolkit/issues/716
# Evidence: the input spectra carry RT (ms2 "I RTime" lines), but the
# retention-time column of the percolator output is NaN, -1 or 0 instead.
grep -m3 "RTime" "$SMOKE_DATA/demo.ms2" | sed 's/^/input: /'

rt_summary() {  # file: count each distinct value of the RT-like column(s)
  awk -F'\t' '
    NR == 1 { for (i = 1; i <= NF; i++) if (tolower($i) ~ /^rt$|retention/) c[i] = $i; next }
    { for (i in c) v[c[i] "=" $i]++ }
    END { n = 0; for (k in v) if (n++ < 8) print "  " k " x" v[k]; if (length(c) == 0) print "  (no RT column)" }
  ' "$1"
}

"$CRUX" comet --no-analytics T --decoy_search 1 --output-dir comet \
  "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > comet.log 2>&1
echo "comet exit=$?"

for input in comet/comet.txt comet/comet.pep.xml; do
  [[ -f "$input" ]] || { echo "missing $input"; continue; }
  out="perc-$(basename "$input" | tr . -)"
  "$CRUX" percolator --no-analytics T --output-dir "$out" "$input" > "$out.log" 2>&1
  status=$?
  echo "--- percolator on $(basename "$input"): exit=$status"
  for f in "$out"/make-pin.pin "$out"/percolator.target.psms.txt; do
    [[ -f "$f" ]] && { echo " $(basename "$f"):"; rt_summary "$f"; }
  done
done
