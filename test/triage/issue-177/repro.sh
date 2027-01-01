# https://github.com/crux-toolkit/crux-toolkit/issues/177
# Reported: bullseye (1) writes hardklor.mono.txt and ISOTOPE.DAT, which are
# not documented, (2) does not copy its stderr messages into the log file,
# and (3) its documentation does not say what format it writes. Evidence: the
# files written, the stderr lines missing from bullseye.log.txt, and the
# documented outputs, read from getOutputs() in the source (the HTML page is
# generated from it at build time).
"$CRUX" bullseye --no-analytics T --output-dir be \
  "$SMOKE_DATA/hardklor.test.ms1" "$SMOKE_DATA/bullseye.test.ms2" > stdout.txt 2> stderr.txt
echo "bullseye exit=$?"
echo "files written: $(ls be | tr '\n' ' ')$(ls ISOTOPE.DAT be/ISOTOPE.DAT 2>/dev/null)"
missing=$(grep -vxF -f <(sed 's/^INFO: //' be/bullseye.log.txt) <(sed 's/^INFO: //' stderr.txt))
echo "stderr lines: $(wc -l < stderr.txt); not in bullseye.log.txt: $(printf '%s\n' "$missing" | grep -c .)"
printf '%s\n' "$missing" | sed 's/^/  missing: /' | cut -c1-120
src="$ISSUE_DIR/../../../src/app/bullseye/CruxBullseyeApplication.cpp"
grep -oE 'make_pair\("[^"]+"' "$src" | sed 's/make_pair("/  documented output: /; s/"$//'
grep -m1 -o 'Unless otherwise specified[^"]*' "$src" | sed 's/^/  documented format: /'
