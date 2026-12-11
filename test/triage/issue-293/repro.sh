# https://github.com/crux-toolkit/crux-toolkit/issues/293
# Request: write the Crux version into XML and SQT outputs, and add
# --output-version T|F for tab-delimited files (first line "# <version>").
# Evidence: whether the option exists, and whether the version string
# appears in tide-search's txt, pep.xml, mzid and sqt outputs.
v=$("$CRUX" version 2>/dev/null | grep -o '[0-9]\.[0-9.]*-[0-9a-f]\{9\}')
echo "version string: $v"
"$CRUX" tide-search 2>&1 | grep -c -- '--output-version' | sed 's/^/tide-search --output-version in usage: /'
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --pepxml-output T --mzid-output T --sqt-output T \
  --output-dir ts "$SMOKE_DATA/demo.ms2" yeast.idx > ts.log 2>&1
echo "tide-search exit=$?"
for f in ts/*; do
  case $f in *.log.txt|*.params.txt) continue;; esac
  echo "  ${f#ts/}: version string present: $(grep -c -F "$v" "$f"); Crux version mentions: $(grep -o -m2 -iE '(crux[^"<]{0,20}version|version="[^"]*")' "$f" | tr '\n' ' ')"
done
