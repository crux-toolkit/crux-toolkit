# https://github.com/crux-toolkit/crux-toolkit/issues/471
# Evidence: the bug is `mass="-nan"` on a static-mod <mod_aminoacid_mass> in
# a pepXML written by Crux. This counts nan values and static C+57 entries in
# every pepXML Crux can write today: tide-search, psm-convert, and
# percolator (whose pepXML has come from Percolator's own writer since
# bc4562efe, Jul 2023). That writer prints only PSMs under --train-fdr
# (default 0.01; 1 makes training fail on this input), so 0.5 is used.
# It takes mods only from [..] in the pin peptide, so the pin is checked too.
pepxml_summary() {  # file
  local f=$1
  printf '  spectrum_query=%s mod_aminoacid_mass=%s nan=%s static-C-mods=%s\n' \
    "$(grep -c '<spectrum_query' "$f")" \
    "$(grep -c '<mod_aminoacid_mass' "$f")" \
    "$(grep -ci 'nan' "$f")" \
    "$(grep -c '<mod_aminoacid_mass[^>]*mass="160.03' "$f")"
  grep -m2 '<mod_aminoacid_mass' "$f" | sed 's/^ */  e.g. /'
  grep -m1 -i 'nan' "$f" | sed 's/^ */  nan line: /'
}

"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
echo "tide-index exit=$? (default static mod C+57.02146)"
"$CRUX" tide-search --no-analytics T --pepxml-output T --concat T \
  --output-dir tide "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
echo "--- tide-search --pepxml-output T: exit=$?"
pepxml_summary tide/tide-search.pep.xml

"$CRUX" psm-convert --no-analytics T --output-dir conv \
  tide/tide-search.txt pepxml > conv.log 2>&1
echo "--- psm-convert tide-search.txt pepxml: exit=$?"
pepxml_summary conv/psm-convert.pep.xml

"$CRUX" percolator --no-analytics T --pepxml-output T --train-fdr 0.5 --test-fdr 0.5 \
  --output-dir perc tide/tide-search.txt > perc.log 2>&1
echo "--- percolator --pepxml-output T on tide-search.txt: exit=$?"
pepxml_summary perc/percolator.pep.xml
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "Peptide") c = i; next }
  $c ~ /C/ { n++; if ($c ~ /C\[/) m++; if (n <= 2) e = e "  e.g. pin peptide: " $c "\n" }
  END { printf "  pin peptides with C: %d, with a C[...] mass: %d\n%s", n, m, e }' perc/make-pin.pin
