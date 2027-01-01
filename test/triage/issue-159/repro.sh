# https://github.com/crux-toolkit/crux-toolkit/issues/159
# Reported: MatchCollectionParser makes a plain Protein (not a
# PostProcessProtein) for target proteins it hasn't seen, so target PSMs read
# from mzIdentML get wrong peptide sequences. Evidence: the source lines, and
# psm-convert of the smoke-test mzid: every output sequence must be one of
# the mzid's <PeptideSequence> values.
grep -n 'protein = new' "$ISSUE_DIR/../../../src/io/MatchCollectionParser.cpp" | sed 's/^/source: /'
mzid="$SMOKE_DATA/Sequest_example_ver1.1.mzid"
"$CRUX" psm-convert --no-analytics T --output-dir pc "$mzid" tsv > pc.log 2>&1
echo "psm-convert exit=$?"
grep -o '<PeptideSequence>[A-Z]*' "$mzid" | sed 's/<PeptideSequence>//' | sort -u > mzid-seqs.txt
awk -F'\t' 'FNR == NR { ok[$1] = 1; next }
  FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "sequence") c = i; next }
  { n++; if ($c in ok) good++; else if (bad++ < 3) print "  not in mzid: " $c }
  END { printf "psm-convert.txt: %d PSMs, %d with a sequence from the mzid (%d distinct mzid sequences)\n", n, good, length(ok) }' \
  mzid-seqs.txt pc/psm-convert.txt
