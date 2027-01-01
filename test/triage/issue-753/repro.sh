# https://github.com/crux-toolkit/crux-toolkit/issues/753
# Evidence: tide-search's "retention time" column is in minutes for an mzML
# input (copied from scan start time, unitName="minute"), in seconds for an
# mzXML input and in seconds (minutes x 60) for an ms2 input, so the same
# column has different units depending on the input format.
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
echo "tide-index exit=$?"

# $1 = spectrum file, $2 = awk program printing "scan<TAB>input RT (unit)"
compare() {
  local f="$1"
  "$CRUX" tide-search --no-analytics T --output-dir "ts-$f" \
    "$SMOKE_DATA/$f" yeast.idx > "ts-$f.log" 2>&1
  echo "--- tide-search $f: exit=$?"
  awk "$2" "$SMOKE_DATA/$f" > input-rt.tsv
  awk -F'\t' 'FNR == NR { rt[$1] = $2; next }
    FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "scan") sc = i; if ($i == "retention time") rc = i } next }
    !seen[$sc]++ && n < 3 && ($sc in rt) { n++; printf "  scan %s: input %s -> reported retention time %s\n", $sc, rt[$sc], $rc }' \
    input-rt.tsv "ts-$f/tide-search.target.txt"
}

compare sliced-mzml.mzML '
  /<spectrum / { match($0, /scan=[0-9]+/); scan = substr($0, RSTART + 5, RLENGTH - 5) }
  /scan start time/ { match($0, /value="[^"]*"/); v = substr($0, RSTART + 7, RLENGTH - 8)
                      match($0, /unitName="[^"]*"/); u = substr($0, RSTART + 10, RLENGTH - 11)
                      print scan "\t" v " (" u ")" }'
compare small.raw2xml.mzXML '
  /<scan num=/ { match($0, /num="[0-9]+"/); scan = substr($0, RSTART + 5, RLENGTH - 6) }
  /retentionTime=/ { match($0, /"PT[0-9.]+S"/); print scan "\t" substr($0, RSTART + 3, RLENGTH - 5) " (seconds, PT..S)" }'
compare demo.ms2 '
  $1 == "S" { scan = $2 } $1 == "I" && $2 == "RTime" { print scan "\t" $3 " (I RTime, minutes)" }'
