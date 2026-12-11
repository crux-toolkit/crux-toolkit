# https://github.com/crux-toolkit/crux-toolkit/issues/752
# Evidence: in percolator.target.psms.txt, a PSM whose scan has no retention
# time gets the same rt value (0, or -1 before #740) as a PSM whose scan has a
# real RT that the search output dropped, so "unknown" can't be told apart
# from a measured value. demo.ms2 is a natural test: 76 of its 150 scans have
# an "I RTime" line and 74 have none.
awk '$1 == "S" { if (s && !r) none++; else if (s) some++; s = 1; r = 0 }
     $1 == "I" && $2 == "RTime" { r = 1 }
     END { if (s && !r) none++; else if (s) some++
           printf "demo.ms2 scans: %d with I RTime, %d without\n", some, none }' \
  "$SMOKE_DATA/demo.ms2"
# Scan number -> RT in the input ("none" if the scan has no RTime line).
awk '$1 == "S" { scan = $2; rt[scan] = "none" } $1 == "I" && $2 == "RTime" { rt[scan] = $3 }
     END { for (s in rt) print s "\t" rt[s] }' "$SMOKE_DATA/demo.ms2" > input-rt.tsv

# For each PSM file: group rows by (input has RT?, reported rt) and count.
rt_by_input() {  # $1 = percolator.target.psms.txt (scan is field 3 of PSMId)
  awk -F'\t' '
    FNR == NR { rt[$1] = $2; next }
    FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "PSMId") pc = i
                                           if (tolower($i) ~ /^rt$|retention/) rc = i }
               if (!rc) { print "  (no rt column)"; exit } next }
    { split($pc, id, "_"); scan = id[3]; inp = (scan in rt) ? rt[scan] : "?"
      kind = (inp == "none") ? "scan has no RT" : "scan has RT"
      v = ($rc == 0 || $rc == -1 || tolower($rc) ~ /nan|^$/) ? "rt=" $rc : "a measured rt (>0)"
      n[kind " -> " v]++
      if (!(kind in ex)) ex[kind] = "scan " scan ": input RTime " inp ", reported " $rc }
    END { m = 0; for (k in n) if (m++ < 6) printf "  %-36s x%d\n", k, n[k]
          for (k in ex) print "  e.g. " ex[k] }
  ' input-rt.tsv "$1"
}

"$CRUX" comet --no-analytics T --decoy_search 1 --output-dir comet \
  "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > comet.log 2>&1
echo "comet exit=$?"
echo "comet.txt has an RT column: $(head -1 comet/comet.txt | tr '\t' '\n' | grep -ciE '^rt$|retention')"

"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --output-dir tide \
  "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
echo "tide-search exit=$?"

for input in comet/comet.txt comet/comet.pep.xml tide/tide-search.txt; do
  [[ -f "$input" ]] || { echo "missing $input"; continue; }
  out="perc-$(basename "$input" | tr . -)"
  "$CRUX" percolator --no-analytics T --output-dir "$out" "$input" > "$out.log" 2>&1
  status=$?
  echo "--- percolator on $(basename "$input"): exit=$status"
  [[ -f "$out/percolator.target.psms.txt" ]] && rt_by_input "$out/percolator.target.psms.txt"
done
