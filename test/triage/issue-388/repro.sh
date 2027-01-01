# https://github.com/crux-toolkit/crux-toolkit/issues/388
# Evidence: two peptides with exactly the same score for one spectrum get
# different xcorr ranks (1 and 2), and --top-match 1 reports only one of them.
# Ties are made on purpose: every protein of small-yeast.fasta is added a
# second time with L replaced by I. I and L have the same mass, so each
# peptide containing L has a twin with identical fragment masses, and the
# two must get the same XCorr. --peptide-list T keeps both twins in the
# index's peptide list for checking.
cp "$SMOKE_DATA/small-yeast.fasta" il.fasta
awk '/^>/ { sub(/^>/, ">IL_"); print; next } { gsub(/L/, "I"); print }' \
  "$SMOKE_DATA/small-yeast.fasta" >> il.fasta
echo "proteins: $(grep -c '^>' "$SMOKE_DATA/small-yeast.fasta") + $(grep -c '^>IL_' il.fasta) I/L twins"

"$CRUX" tide-index --no-analytics T --output-dir idx il.fasta il.idx > index.log 2>&1
echo "tide-index exit=$?"

for k in 5 1; do
  "$CRUX" tide-search --no-analytics T --concat T --top-match $k \
    --output-dir top$k "$SMOKE_DATA/demo.ms2" il.idx > top$k.log 2>&1
  echo "--- tide-search --top-match $k: exit=$?"
  # Group rows by (scan, charge, xcorr). A tie is a group of >1 rows.
  awk -F'\t' -v k=$k '
    NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
    { key = $h["scan"] SUBSEP $h["charge"] SUBSEP $h["xcorr score"]
      n[key]++; r[key] = r[key] " " $h["xcorr rank"]; s[key] = s[key] " " $h["sequence"] }
    END {
      ties = 0; diffrank = 0
      for (key in n) if (n[key] > 1) { ties++; split(r[key], a, " "); if (a[1] != a[2]) diffrank++
        if (ties <= 3) { split(key, f, SUBSEP)
          printf "  scan %s z=%s xcorr=%s ranks:%s peptides:%s\n", f[1], f[2], f[3], r[key], s[key] } }
      printf "  tied groups (same scan, charge and xcorr): %d, with unequal ranks: %d\n", ties, diffrank
    }' top$k/tide-search.txt
done

# Spectra whose rank-1 and rank-2 PSMs (top-match 5) have the same xcorr:
# both should be rank 1 and both reported under --top-match 1.
awk -F'\t' '
  FNR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  FILENAME ~ /top5/ { k = $h["scan"] "/" $h["charge"]; x[k, $h["xcorr rank"]] = $h["xcorr score"]; p[k, $h["xcorr rank"]] = $h["sequence"]; ks[k]; next }
  { one[$h["scan"] "/" $h["charge"]]++ }
  END { for (k in ks) if ((k, 1) in x && (k, 2) in x && x[k, 1] == x[k, 2]) { m++
          if (one[k] == 1) single++
          if (m <= 3) printf "  %s: ranks 1 and 2 both xcorr=%s (%s, %s); rows under --top-match 1: %d\n", k, x[k, 1], p[k, 1], p[k, 2], one[k] }
        printf "spectra tied at the top xcorr: %d; reported with a single row under --top-match 1: %d\n", m, single }
' top5/tide-search.txt top1/tide-search.txt
