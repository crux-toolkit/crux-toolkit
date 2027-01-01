# https://github.com/crux-toolkit/crux-toolkit/issues/501
# Request: spectral-counts smoke tests for every input format: Comet (tsv,
# pepXML, mzIdentML), Tide (tsv, pepXML, mzIdentML) and Percolator (tsv,
# pepXML). Evidence: the input file of each active Examples row in
# features/spectral-counts.feature, and what produced it (pepXML
# search_engine, or the tab file's first columns).
f="$SMOKE_DATA/features/spectral-counts.feature"
sed -n '/Examples:/,$p' "$f" | grep -E '^ *\|' | tail -n +2 | awk -F'|' '{ gsub(/ /, "", $4); print $4 }' | sort | uniq -c |
while read -r n in; do
  p="$SMOKE_DATA/$in"
  case $in in
    *.xml) kind="pepXML, $(grep -m1 -o 'search_engine="[^"]*"' "$p")" ;;
    *.mzid) kind="mzIdentML" ;;
    *) kind="tab: $(head -1 "$p" | cut -f1-3 | tr '\t' ' ')..." ;;
  esac
  echo "  $in used by $n rows ($kind)"
done
echo "commented-out rows: $(grep -E '^ *#+ *\|' "$f" | awk -F'|' '{ gsub(/ /, "", $2); print $2 }' | tr '\n' ' ')"
