# https://github.com/crux-toolkit/crux-toolkit/issues/731
# Evidence: standalone Comet requires exactly 8 fields in variable_modNN
# (mass residues binary min,max distance terminus force neutral-loss) and
# exits with "expected parameter 8 values" otherwise. crux comet reads only
# the first 7 (CometApplication::setVarMod): the neutral loss is silently
# dropped (output byte-identical with and without it), 6 or 10 fields are
# accepted without a word, and the "min,max" form of field 4 kills the run.
run() {  # name, variable_mod01 value
  "$CRUX" comet --no-analytics T --output-dir "$1" --variable_mod01 "$2" \
    "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > "$1.log" 2>&1
  local s=$?
  printf '%-8s "%s": exit=%s' "$1" "$2" "$s"
  if [[ -f "$1/comet.txt" ]]; then
    printf ' rows=%s phospho-rows=%s' "$(($(wc -l < "$1/comet.txt") - 1))" "$(grep -c '\[79\.9663\]' "$1/comet.txt")"
  fi
  grep -m1 -E 'FATAL|[Ee]rror|[Ww]arning' "$1.log" | sed 's/^/ | /'
  echo
}
run seven  "79.966331 STY 0 3 -1 0 0"
run eight  "79.966331 STY 0 3 -1 0 0 97.976896"
run six    "79.966331 STY 0 3 -1 0"
run ten    "79.966331 STY 0 3 -1 0 0 0.0 junk extra"
run minmax "79.966331 STY 0 2,3 -1 0 0 0.0"

for v in eight six ten; do
  cmp -s seven/comet.txt "$v/comet.txt" && echo "comet.txt for $v is byte-identical to seven" \
    || echo "comet.txt for $v differs from seven"
done
