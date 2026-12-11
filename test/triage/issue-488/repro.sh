# https://github.com/crux-toolkit/crux-toolkit/issues/488
# Reported (Windows): spectral-counts --find-peptides F with a large human
# FASTA stops after "Reached protein 30000" with no error. The reporter's
# data are not attached. Evidence: the same options on the K562 search
# results against lfq-pipeline-human.fasta, exit code and last log lines.
# Meant for a windows-2022 runner; on Linux it is the baseline.
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/lfq-pipeline-human.fasta" human.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --output-dir tide \
  "$SMOKE_DATA/20100614_Velos1_TaGe_SA_K562_3.mzML" human.idx > tide.log 2>&1
"$CRUX" percolator --no-analytics T --output-dir perc tide/tide-search.txt > perc.log 2>&1
echo "setup exit=$?"
"$CRUX" spectral-counts --no-analytics T --find-peptides F \
  --protein-database "$SMOKE_DATA/lfq-pipeline-human.fasta" --output-dir sc \
  perc/percolator.target.psms.txt > sc.log 2>&1
status=$?
echo "spectral-counts --find-peptides F exit=$status"
tail -3 sc.log | sed 's/^/  log: /'
echo "  proteins quantified: $(( $(wc -l < sc/spectral-counts.target.txt) - 1 ))"
