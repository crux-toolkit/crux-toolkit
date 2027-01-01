# https://github.com/crux-toolkit/crux-toolkit/issues/4
# Reported: Crux gives the ambiguity codes B, X and Z a mass of 7000 instead
# of marking them as unknown (NaN). Evidence: the mass table in mass.cpp and
# generate-peptides masses for peptides from ambiguous.fasta that contain an
# ambiguity code (with --max-mass raised so they are not filtered out).
grep -n '7000' "$ISSUE_DIR/../../../src/util/mass.cpp" | sed 's/^/source: /'
"$CRUX" generate-peptides --no-analytics T --max-mass 20000 --max-length 50 \
  --output-dir gp "$SMOKE_DATA/ambiguous.fasta" > gp.log 2>&1
echo "generate-peptides exit=$?"
awk -F'\t' '$1 ~ /[BJOUXZ]/ { printf "  %-28s mass %s\n", $1, $2 }' gp/generate-peptides.target.txt
"$CRUX" generate-peptides --no-analytics T --output-dir gp-default \
  "$SMOKE_DATA/ambiguous.fasta" > gp-default.log 2>&1
echo "with the default --max-mass: $(grep -cE '^[A-Z]*[BXZ]' gp-default/generate-peptides.target.txt) target peptides contain B, X or Z"
