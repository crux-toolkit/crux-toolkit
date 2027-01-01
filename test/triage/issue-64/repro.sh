# https://github.com/crux-toolkit/crux-toolkit/issues/64
# Reported: Tide's theoretical spectra contain only 1+ and 2+ fragments,
# whatever the precursor charge. Evidence: the peak vectors and AddIons
# blocks in src/app/tide/peptide.{h,cc}, and no tide-search option for a
# maximum fragment charge (Comet's max_fragment_charge is Comet-only).
src="$ISSUE_DIR/../../../src/app/tide"
grep -n 'vector<unsigned int> peaks_' "$src/peptide.h" | sed 's/^/peptide.h:/'
grep -n '// Add all charge' "$src/peptide.cc" | sed 's/^/peptide.cc:/'
echo "tide-search options mentioning fragment charge: $("$CRUX" tide-search 2>&1 | grep -cE '^ +\[--.*(frag|ion)-charge')"
"$CRUX" tide-search --no-analytics T --max_fragment_charge 4 x y 2>&1 | grep -A1 FATAL | sed 's/^/tide-search --max_fragment_charge: /'
