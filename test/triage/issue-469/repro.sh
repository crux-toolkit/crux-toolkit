# https://github.com/crux-toolkit/crux-toolkit/issues/469
# Reported: crux percolator --pepxml-output T on a Comet .pin with a variable
# N-terminal acetylation (n[42.0106]) fails: "'n' is not a valid amino acid".
# A 2026-11-05 comment says the same error is now in psm-convert. Evidence:
# exit codes and FATAL lines for percolator (with and without pepXML) and for
# psm-convert of comet.txt and of percolator.target.psms.txt, plus how the
# N-terminal mod comes through.
"$CRUX" comet --no-analytics T --decoy_search 1 --output_percolatorfile 1 \
  --variable_mod01 "42.010565 n 0 3 -1 0 0 0.0" --output-dir comet \
  "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > comet.log 2>&1
echo "comet exit=$?; comet.pin peptides with n[: $(grep -c 'n\[' comet/comet.pin)"
"$CRUX" percolator --no-analytics T --output-dir perc comet/comet.pin > perc.log 2>&1
echo "percolator exit=$? $(grep -m1 FATAL perc.log)"
"$CRUX" percolator --no-analytics T --pepxml-output T --output-dir perc-xml comet/comet.pin > perc-xml.log 2>&1
echo "percolator --pepxml-output T exit=$? $(grep -m1 FATAL perc-xml.log) ($(ls perc-xml/*.pep.xml 2>/dev/null | wc -l) pep.xml)"
echo "percolator.target.psms.txt rows with n[: $(grep -c 'n\[' perc/percolator.target.psms.txt), e.g. $(grep -m1 -o '[A-Z-]\.n\[[^	]*' perc/percolator.target.psms.txt)"
for f in comet/comet.txt perc/percolator.target.psms.txt; do
  d=pc-$(basename $f .txt)
  "$CRUX" psm-convert --no-analytics T --output-dir $d $f tsv > $d.log 2>&1
  echo "psm-convert $f exit=$? $(grep -m1 FATAL $d.log)"
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "modifications") m = i; if ($i == "scan") s = i; if ($i == "sequence") q = i } next }
    { n++; if ($m ~ /_n$|_n,/) nt++; sc[$s] = 1 }
    END { printf "  %d rows, %d with an n-terminal mod in modifications, %d distinct scans\n", n, nt, length(sc) }' $d/psm-convert.txt
done
