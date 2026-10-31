# https://github.com/crux-toolkit/crux-toolkit/issues/435
# Evidence: on Comet pepXML from a TMT search, make-pin's CalcMass is low by
# the static N-terminal TMT mass (229.16) whenever the peptide has no
# variable N-terminal mod. Expected: CalcMass = Comet's calc_neutral_pep_mass
# + one proton (1.007), i.e. a difference of -1.01 for every PSM.
# Input: 50 target + 20 decoy spectrum_queries (in file order) cut from the
# issue's UWPROFL0263.pep.xml, keeping its full search_summary.
in="$ISSUE_DIR/UWPROFL0263-subset.pep.xml"
grep -E "terminal_modification|aminoacid_modification" "$in" | sed 's/^ */search_summary: /'

"$CRUX" make-pin --no-analytics T --decoy-prefix DECOY_ --output-dir out "$in" > log.txt 2>&1
echo "make-pin exit=$?"
python3 -I "$ISSUE_DIR/compare_masses.py" "$in" out/make-pin.pin
