# https://github.com/crux-toolkit/crux-toolkit/issues/303
# Reported: crux percolator --top-match N is not applied to tab-delimited
# input. Percolator itself keeps one PSM per spectrum in its output, so the
# filter can only be seen in the .pin crux writes for it. Evidence: on a tide-search.txt with up to 5 PSMs per spectrum, the
# number of PSMs make-pin passes on and the maximum number of PSMs per
# spectrum in percolator.target.psms.txt, for --top-match 1, 2 and 5.
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/lfq-pipeline-human.fasta" human.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --top-match 5 --output-dir tide \
  "$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML" human.idx > tide.log 2>&1
echo "tide-search exit=$?"
per_spec() {  # $1 file, $2 awk expression for the spectrum key
  awk -F'\t' "NR > 1 && \$1 != \"DefaultDirection\" { n[$2]++; r++ }
    END { for (k in n) if (n[k] > m) m = n[k]; printf \"rows=%d spectra=%d max PSMs/spectrum=%d\", r, length(n), m }" "$1"
}
echo "tide-search.txt: $(per_spec tide/tide-search.txt '$2 "_" $3')"
for k in 1 2 5; do
  "$CRUX" percolator --no-analytics T --top-match $k --output-dir perc$k \
    tide/tide-search.txt > perc$k.log 2>&1
  status=$?
  pin=$(ls perc$k/*.pin 2>/dev/null | head -1)
  # PSMId is <target|decoy>_<file>_<scan>_<charge>_<rank>
  echo "--top-match $k: exit=$status"
  [[ -n $pin ]] && echo "  pin: $(per_spec "$pin" 'gensub(/_[0-9]+$/, "", 1, $1)')"
  echo "  percolator.target.psms.txt: $(per_spec perc$k/percolator.target.psms.txt 'gensub(/_[0-9]+$/, "", 1, $1)')"
done
