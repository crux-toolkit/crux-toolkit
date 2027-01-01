# https://github.com/crux-toolkit/crux-toolkit/issues/333
# Request: tide-index should give selenocysteine (U) the same +57.02146
# thiol-blocking static mod as C. Evidence: tide-index masses of SSSSUAAAK
# and SSSSCAAAK (default C+57.02146), compared with the expected neutral
# masses: U residue C3H5NOSe = 150.95364, C residue 103.00919.
printf '>p1\nMAAAGGGKSSSSUAAAKCCCCAAAR\n>p2\nSSSSCAAAK\n' > u.fasta
"$CRUX" tide-index --no-analytics T --peptide-list T --output-dir ti u.fasta u.idx > ti.log 2>&1
echo "tide-index exit=$?"
awk -F'\t' 'NR > 1 && $1 ~ /^SSSS/ { print $1, $3 }' ti/tide-index.peptides.txt | while read -r p m; do
  awk -v p=$p -v m=$m 'BEGIN { S = 87.03203; A = 71.03711; K = 128.09496; W = 18.01056
    base = 4 * S + 3 * A + K + W
    if (p ~ /U/) printf "  %s: tide-index %s; expected %.4f (U residue), %.4f (U+57.02146)\n", p, m, base + 150.95364, base + 150.95364 + 57.02146
    else printf "  %s: tide-index %s; expected %.4f (C+57.02146)\n", p, m, base + 103.00919 + 57.02146 }'
done
grep -n "table\['U'\]" "$ISSUE_DIR/../../../src/app/tide/mass_constants.cc" | sed 's/^/  mass_constants.cc:/'
grep -n "amino_masses\['U'" "$ISSUE_DIR/../../../src/util/mass.cpp" | sed 's/^/  mass.cpp:/'
