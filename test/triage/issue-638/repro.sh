# https://github.com/crux-toolkit/crux-toolkit/issues/638
# Reported: spectral-counts fails with "Protein ... doesn't have the full
# sequence" on a PSM file with Windows (CRLF) line endings: the ^M stays on
# the last field (proteinIds), and NSAF comes out nan. Evidence: exit code,
# error text and NSAF nan count for the issue's score2.txt (CRLF, kept
# byte-for-byte via .gitattributes) in four variants: as attached, with LF
# endings, and both again with PSMId rewritten to Percolator's
# target_<file>_<scan>_<charge>_<rank> form (the attached PSMId is a raw file
# name, e.g. SuperNS_200818_1.raw).
db="$ISSUE_DIR/Belangkas2.fasta"
for v in crlf lf crlf-psmid lf-psmid; do
  in=score2-$v.txt
  case $v in
    crlf) cp "$ISSUE_DIR/score2.txt" $in ;;
    lf) tr -d '\r' < "$ISSUE_DIR/score2.txt" > $in ;;
    crlf-psmid) awk -F'\t' 'BEGIN { OFS = "\t" } NR > 1 { $1 = "target_0_" NR "_2_1" } 1' "$ISSUE_DIR/score2.txt" > $in ;;
    lf-psmid) tr -d '\r' < "$ISSUE_DIR/score2.txt" |
                awk -F'\t' 'BEGIN { OFS = "\t" } NR > 1 { $1 = "target_0_" NR "_2_1" } 1' > $in ;;
  esac
  "$CRUX" spectral-counts --no-analytics T --threshold 0.99 --protein-database "$db" \
    --output-dir sc-$v $in > sc-$v.log 2>&1
  status=$?
  echo "--- score2.txt, $v: exit=$status$([[ $status -eq 139 ]] && echo ' (segmentation fault)')"
  grep -m1 -E 'FATAL|full sequence' sc-$v.log | cat -A | sed 's/\$$//; s/^/  log: /' | cut -c1-120
  echo "  ERROR lines (peptide not found in protein): $(grep -c '^ERROR: could not find' sc-$v.log)"
  t=sc-$v/spectral-counts.target.txt
  [[ -s $t ]] && awk -F'\t' 'NR > 1 { n++; if (tolower($2) ~ /nan/) bad++ } END { printf "  %d proteins, NSAF nan on %d\n", n, bad }' "$t"
done
