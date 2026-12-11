# https://github.com/crux-toolkit/crux-toolkit/issues/225
# Evidence: with p-value scoring, the tsv is right, but the other formats do
# not carry the p-value ranking: SQT has no p-value and every rank is -1;
# mzid gives rank="-1" and the XCorr exact p-value, not the combined p-value
# that orders the PSMs; pepXML has xcorr_rank -1. On master p-values come
# from --score-function combined-p-values (--exact-p-value is gone, #298).
# A 5 Da precursor window gives several candidates per spectrum, so the
# p-value order and the XCorr order differ.
"$CRUX" tide-index --no-analytics T --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
echo "tide-index exit=$?"
common=(--no-analytics T --score-function combined-p-values --mz-bin-width 1.0005079
        --top-match 5 --precursor-window 5 --precursor-window-type mass)
"$CRUX" tide-search "${common[@]}" --output-dir tsv \
  "$SMOKE_DATA/demo.ms2" yeast.idx > tsv.log 2>&1
echo "tide-search tsv only: exit=$?"
"$CRUX" tide-search "${common[@]}" --pin-output T --pepxml-output T \
  --mzid-output T --sqt-output T --output-dir all \
  "$SMOKE_DATA/demo.ms2" yeast.idx > all.log 2>&1
echo "tide-search all formats: exit=$?"
cmp -s tsv/tide-search.target.txt all/tide-search.target.txt \
  && echo "tsv identical with and without the other formats: yes" \
  || echo "tsv identical with and without the other formats: NO"

awk -F'\t' '
  NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  { k = $h["scan"] "/" $h["charge"]; n[k]++
    if ($h["combined p-value rank"] == 1) x1[k] = $h["xcorr score"]
    else if (!(k in mx) || $h["xcorr score"] > mx[k]) mx[k] = $h["xcorr score"] }
  END { for (k in n) if (n[k] > 1) { m++; if (mx[k] > x1[k]) d++ }
        printf "spectra with >1 PSM: %d; rank-1 PSM (by combined p-value) is not the top XCorr: %d\n", m, d }
' all/tide-search.target.txt

echo "--- scan 81, charge 2"
echo " tsv (combined p-value rank, sequence, xcorr, exact p-value, combined p-value):"
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  $h["scan"] == 81 && $h["charge"] == 2 { print "  " $h["combined p-value rank"], $h["sequence"], $h["xcorr score"], $h["exact p-value"], $h["combined p-value"] }' \
  all/tide-search.target.txt
echo " sqt (M lines: xcorr rank, sp rank, xcorr, sp, sequence):"
awk '/^S\t81\t81\t2\t/ { f = 1; next } /^S/ { f = 0 } f && /^M/ { print "  " $2, $3, $6, $7, $10 }' all/tide-search.target.sqt
echo " mzid (rank, sequence, scores):"
python3 -I - all/tide-search.target.mzid <<'PY'
import re, sys
x = open(sys.argv[1]).read()
peps = {m[1]: m[2] for m in re.finditer(r'<Peptide id="([^"]+)"[^>]*>\s*<PeptideSequence>([A-Z]+)<', x)}
r = re.search(r'<SpectrumIdentificationResult [^>]*spectrumID="81-81"[^>]*>(.*?)</SpectrumIdentificationResult>', x, re.S)
for a, b in re.findall(r'<SpectrumIdentificationItem ([^>]*)>(.*?)</SpectrumIdentificationItem>', r[1], re.S):
    if re.search(r'chargeState="2"', a):
        print("  rank=" + re.search(r'rank="([^"]*)"', a)[1], peps[re.search(r'peptide_ref="([^"]*)"', a)[1]],
              " ".join(f"{n}={v}" for n, v in re.findall(r'name="([^"]+)" value="([^"]*)"', b) if n in ("SEQUEST:xcorr", "p-value")))
PY
echo " pepXML (hit_rank, peptide, xcorr_rank, combined p-value):"
awk '/start_scan="81"/ && /assumed_charge="2"/, /<\/spectrum_query>/' all/tide-search.target.pep.xml |
  grep -oE 'hit_rank="[^"]*" peptide="[^"]*"|name="(xcorr_rank|combined p-value)" value="[^"]*"' | paste -d' ' - - - | sed 's/^/  /'
echo " pin (SpecId, XCorr, NegLog10CombinePValue, Peptide):"
awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
  $h["ScanNr"] == 81 && $h["Charge2"] == 1 { print "  " $h["SpecId"], $h["XCorr"], $h["NegLog10CombinePValue"], $h["Peptide"] }' all/tide-search.target.pin
