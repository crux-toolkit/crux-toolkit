# https://github.com/crux-toolkit/crux-toolkit/issues/165
# Request: ECD/ETD support in Tide: c and z(+H, +2H) fragment ions, like
# Comet's use_c_ions/use_z_ions. Evidence: Tide builds only b and y ions
# (peptide.h peak vectors, B/Y constants in AddIons) and tide-search has no
# ion-type option, while comet does.
src="$ISSUE_DIR/../../../src/app/tide"
grep -n 'vector<unsigned int> peaks_' "$src/peptide.h" | sed 's/^/peptide.h:/'
echo "MassConstants used for fragment ions in peptide.cc: $(grep -o 'MassConstants::[BYCZ]\b' "$src/peptide.cc" | sort | uniq -c | tr -s ' ' | tr '\n' ';')"
echo "tide-search ion-type options: $("$CRUX" tide-search 2>&1 | grep -cE '^ +\[--use_[A-Za-z]_ions|^ +\[--use-[a-z]-ions')"
echo "comet ion-type options: $("$CRUX" comet 2>&1 | grep -oE '^ +\[--use_[A-Za-z]_ions' | tr -d ' [' | tr '\n' ' ')"
