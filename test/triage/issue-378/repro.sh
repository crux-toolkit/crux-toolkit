# https://github.com/crux-toolkit/crux-toolkit/issues/378
# Reported: on a pin with a non-standard feature set (OpenSWATH features, no
# charge or mass columns), crux percolator reports columns such as charge and
# precursor m/z that the input never had. Evidence: the input header and the
# output header and first row. sample.pin is the first 400 targets and 400
# decoys of the issue's attachment (sample.pin.txt, 4.3 MB).
echo "input columns: $(head -1 "$ISSUE_DIR/sample.pin" | tr '\t' ' ' | cut -c1-160)..."
"$CRUX" percolator --no-analytics T --output-dir perc "$ISSUE_DIR/sample.pin" > perc.log 2>&1
echo "percolator exit=$?"
grep -m3 -iE 'error|warn|fatal' perc.log | cut -c1-200
for f in perc/percolator.target.psms.txt perc/percolator.target.peptides.txt; do
  [[ -f $f ]] || { echo "missing $f"; continue; }
  echo "$(basename "$f") columns: $(head -1 "$f" | tr '\t' ' ')"
  echo "  row 1: $(sed -n 2p "$f" | tr '\t' ' ' | cut -c1-240)"
done
