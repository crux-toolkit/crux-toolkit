# https://github.com/crux-toolkit/crux-toolkit/issues/389
# Request: predict-peptide-ions should accept modifications in brackets.
# Evidence: the same peptide with and without a bracketed mod.
for p in PEPTIDE 'PEPT[79.966]IDE'; do
  "$CRUX" predict-peptide-ions --no-analytics T "$p" 2 > out.txt 2>&1
  echo "$p: exit=$? $(grep -m1 FATAL out.txt)"
done
