# https://github.com/crux-toolkit/crux-toolkit/issues/457
# Reported (MS Amanda mzid): (1) modifications that carry a UNIMOD cvParam are
# rejected; (2) --decoy-prefix REV_ finds no decoys, whether the prefix is on
# the protein accession or the id. The reporter's files (filebox.fhooecloud.at)
# no longer resolve, so the smoke Sequest_example_ver1.1.mzid is used: its
# mods carry UNIMOD cvParams (Oxidation UNIMOD:35, Carbamidomethyl UNIMOD:4),
# and every second DBSequence is made a decoy by prefixing REV_ to its
# accession (variant acc), its id (variant id), or both plus
# isDecoy="true" on its PeptideEvidence (variant both).
# Evidence: make-pin's errors and its target/decoy Label counts.
src="$SMOKE_DATA/Sequest_example_ver1.1.mzid"
echo "mods in the input: $(grep -o 'accession="UNIMOD:[0-9]*" name="[^"]*"' "$src" | sort | uniq -c | tr -s ' ' | tr '\n' ';')"
for v in acc id both; do
  awk -v v=$v '
    /<DBSequence / { match($0, /id="DBSeq[0-9]+"/); n = substr($0, RSTART + 9, RLENGTH - 10) + 0
                     if (n % 2 == 0) { if (v != "id") sub(/accession="/, "accession=\"REV_")
                                       if (v != "acc") sub(/id="DBSeq/, "id=\"REV_DBSeq") } }
    /<PeptideEvidence / { match($0, /dBSequence_ref="DBSeq[0-9]+"/); n = substr($0, RSTART + 21, RLENGTH - 22) + 0
                          if (n % 2 == 0) { if (v != "acc") sub(/dBSequence_ref="DBSeq/, "dBSequence_ref=\"REV_DBSeq")
                                            if (v == "both") sub(/<PeptideEvidence /, "<PeptideEvidence isDecoy=\"true\" ") } }
    { print }' "$src" > rev-$v.mzid
  "$CRUX" make-pin --no-analytics T --decoy-prefix REV_ --output-dir pin-$v rev-$v.mzid > pin-$v.log 2>&1
  status=$?
  echo "--- variant $v: $(grep -c 'REV_' rev-$v.mzid) REV_ lines; make-pin exit=$status $(grep -m1 FATAL pin-$v.log)"
  grep -E '^ERROR' pin-$v.log | sed -E 's/[0-9]+$/N/; s/DTA[0-9]+/DTA<n>/' | sort | uniq -c | sed 's/^/  /' | head -4
  pin=$(ls pin-$v/*.pin 2>/dev/null | head -1)
  [[ -n $pin ]] && echo "  pin rows by Label: $(awk -F'\t' 'NR > 1 && $1 != "DefaultDirection" { c[$2]++ } END { for (k in c) printf "%s=%d ", k, c[k] }' "$pin")"
done
