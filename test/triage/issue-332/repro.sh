# https://github.com/crux-toolkit/crux-toolkit/issues/332
# Request: PEFF support in tide-index (variants and mods in the header).
# Evidence: a PEFF entry whose header declares a variant (\VariantSimple)
# and a phospho mod (\ModResPsi); tide-index's peptide list shows whether
# either is used, and the source has no PEFF reader for Tide.
cat > t.peff <<'P'
# PEFF 1.0
# //
>nxp:P1 \PName=Test \VariantSimple=(9|A) \ModResPsi=(13|MOD:00046|O-phospho-L-serine)
MAAAGGGKLLLLPPPRSSSSCAAAK
P
"$CRUX" tide-index --no-analytics T --peptide-list T --output-dir ti t.peff t.idx > ti.log 2>&1
echo "tide-index on .peff: exit=$? $(grep -m1 FATAL ti.log)"
[[ -f ti/tide-index.peptides.txt ]] && echo "  targets: $(tail -n +2 ti/tide-index.peptides.txt | cut -f1 | tr '\n' ' ')"
echo "tide sources mentioning PEFF: $(grep -rli peff "$ISSUE_DIR/../../../src/app/tide" "$ISSUE_DIR/../../../src/app/TideIndexApplication.cpp" | wc -l)"
