# https://github.com/crux-toolkit/crux-toolkit/issues/452
# Request: label-free MS1 (intensity-based) quantification. Evidence: crux
# lfq on the smoke-test inputs (same arguments as features/lfq.feature).
"$CRUX" lfq --no-analytics T --output-dir lfq --psm-file-format assign-confidence --is-psm-filtered T \
  "$SMOKE_DATA/lfq-psms-no-norm.tsv" "$SMOKE_DATA/sliced-mzml.mzML" > lfq.log 2>&1
echo "crux lfq exit=$?; files: $(ls lfq | tr '\n' ' ')"
for f in lfq/*.txt; do case $f in *log.txt|*params.txt) continue;; esac
  echo "  ${f#lfq/}: $(( $(wc -l < "$f") - 1 )) rows; columns: $(head -1 "$f" | tr '\t' '|' | cut -c1-120)"; done
