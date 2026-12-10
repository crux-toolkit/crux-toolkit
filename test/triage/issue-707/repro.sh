# https://github.com/crux-toolkit/crux-toolkit/issues/707
# Evidence: make-pin writes a shared peptide's proteins tab-separated in the
# Proteins column (PinWriter.cpp joins with '\t'), while crux percolator tells
# Percolator --protein-name-separator ",". Every peptide here is shared: the
# FASTA is small-yeast.fasta plus a copy of each protein named COPY_<id>.
awk '/^>/ { print; next } { print }' "$SMOKE_DATA/small-yeast.fasta" > shared.fasta
awk '/^>/ { sub(/^>/, ">COPY_") } { print }' "$SMOKE_DATA/small-yeast.fasta" >> shared.fasta
"$CRUX" tide-index --no-analytics T --output-dir idx shared.fasta shared.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --concat T --output-dir tide \
  "$SMOKE_DATA/demo.ms2" shared.idx > tide.log 2>&1
echo "tide-search exit=$?"
echo "tide-search.txt protein id (row 1): $(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "protein id") c = i; next } { print $c; exit }' tide/tide-search.txt)"
"$CRUX" make-pin --no-analytics T --output-dir pin tide/tide-search.txt > pin.log 2>&1
echo "make-pin exit=$?"
pin=$(ls pin/*.pin | head -1)
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "Proteins") c = i; print "pin header: Proteins is column " c " of " NF; next }
  $1 != "DefaultDirection" && n++ < 2 { printf "pin row: %d fields; Proteins..end = ", NF
                                        for (i = c; i <= NF; i++) printf "[%s]", $i; print "" }' "$pin"
grep -m1 -o 'protein-name-separator[^ ]* *[^ ]*' pin.log 2>/dev/null
"$CRUX" percolator --no-analytics T --output-dir perc "$pin" > perc.log 2>&1
echo "percolator exit=$?"
grep -m1 -- '--protein-name-separator' perc.log | sed 's/^/percolator call: /' | cut -c1-200
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "proteinIds") c = i; next }
  { k = split($c, p, ","); n[k]++; if (k == 1 && !ex) ex = $c }
  END { for (k in n) printf "percolator target PSMs whose proteinIds has %d protein(s): %d\n", k, n[k]
        print "e.g. proteinIds [" ex "] (every peptide here is in 2 proteins)" }' perc/percolator.target.psms.txt
