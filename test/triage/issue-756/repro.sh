# https://github.com/crux-toolkit/crux-toolkit/issues/756
# Evidence: the committed mzML files are CRLF in git, and crux comet can't
# parse them (MSToolkit parseOffset error, exit 249).
# Controls on sliced-mzml.mzML, to separate the two possible causes:
#   lf-stale    LF endings, original index (offsets now point elsewhere)
#   crlf-reidx  CRLF endings, index recomputed for those bytes
#   lf-reidx    LF endings, index recomputed (what the issue proposes)
cd "$SMOKE_DATA" && git ls-files --eol '*.mzML'; cd - > /dev/null

orig="$SMOKE_DATA/sliced-mzml.mzML"
python3 -I - "$SMOKE_DATA"/*.mzML <<'PY'
import os, re, sys
for p in sys.argv[1:]:
  d = open(p, "rb").read()
  offs = [int(o) for o in re.findall(rb'<offset idRef="[^"]*">(\d+)<', d)]
  ok = sum(d[o:o + 1] == b"<" for o in offs)
  print(f"{os.path.basename(p)}: {ok}/{len(offs)} index offsets point at an element")
PY
tr -d '\r' < "$orig" > lf-stale.mzML
python3 -I "$ISSUE_DIR/reindex.py" "$orig" crlf-reidx.mzML
python3 -I "$ISSUE_DIR/reindex.py" --lf "$orig" lf-reidx.mzML

for f in "$orig" lf-stale.mzML crlf-reidx.mzML lf-reidx.mzML; do
  out="out-$(basename "$f" .mzML)"
  "$CRUX" comet --no-analytics T --output-dir "$out" \
    "$f" "$SMOKE_DATA/small-yeast.fasta" > log.txt 2>&1
  status=$?
  echo "--- $(basename "$f"): exit=$status"
  grep -iE "error|fatal|parse" log.txt | head -3
  [[ $status -eq 0 && -f "$out/comet.txt" ]] &&
    echo "PSM rows: $(($(wc -l < "$out/comet.txt") - 2))"
done
