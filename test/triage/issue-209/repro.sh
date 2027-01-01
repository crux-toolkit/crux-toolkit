# https://github.com/crux-toolkit/crux-toolkit/issues/209
# Evidence: the report is that Tide with exact p-values followed by
# Percolator finds far fewer PSMs than Tide with exact p-values alone. The
# suggested cause was an untransformed p-value feature; the pin now has
# -log10 features (1dc7df419). This counts target PSMs at q <= 0.01 for
# Tide alone (TDC on its own score) and for Tide + Percolator, with p-value
# scoring (--score-function combined-p-values; --exact-p-value is gone, see
# #298) and with plain XCorr as the control.
# Input: K562_3.mzML (smoke tests) against lfq-pipeline-human.fasta.
ms="$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML"
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/lfq-pipeline-human.fasta" h.idx > index.log 2>&1
echo "tide-index exit=$?"

run() {  # name, tide score column, better, tide-search options...
  local name=$1 col=$2 better=$3; shift 3
  "$CRUX" tide-search --no-analytics T --concat T "$@" --output-dir "$name" "$ms" h.idx > "$name.log" 2>&1
  local s=$?
  "$CRUX" percolator --no-analytics T --output-dir "$name-perc" "$name/tide-search.txt" > "$name-perc.log" 2>&1
  local p=$?
  local alone perc feats
  alone=$(python3 -I "$ISSUE_DIR/tdc.py" "$name/tide-search.txt" "$col" "$better")
  perc=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "q-value") c = i; next } $c <= 0.01 { n++ } END { print n + 0 }' "$name-perc/percolator.target.psms.txt")
  feats=$(head -1 "$name-perc/make-pin.pin" | tr '\t' '\n' | grep -E 'PValue|XCorr' | paste -sd, -)
  printf '%-9s tide exit=%s percolator exit=%s | q<=0.01 targets: tide alone (%s) %s, + percolator %s | pin: %s\n' \
    "$name" "$s" "$p" "$col" "$alone" "$perc" "$feats"
}
run xcorr "xcorr score" high
run pvalue "combined p-value" low --score-function combined-p-values --mz-bin-width 1.0005079
