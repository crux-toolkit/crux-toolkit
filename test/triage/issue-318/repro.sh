# https://github.com/crux-toolkit/crux-toolkit/issues/318
# Reported (macOS only): psm-convert tide-search.target.txt sqt fails with
# "Could not convert string '162)'": PeptideSrc.cpp took
# substr(left_paren + 1, length - 1) of "PROT(162)", which keeps the ")"
# (libc++ and libstdc++ clamp the overlong count the same way, so the parsed
# text is the same on both; the error depends on how the integer conversion
# treats the trailing ")"). Evidence: the substring code now in the source
# (start, end - start), and psm-convert sqt on a tide-search.target.txt
# whose protein ids carry "(offset)".
grep -n 'substr(idx_left, idx_right - idx_left)' "$ISSUE_DIR/../../../src/model/PeptideSrc.cpp" | sed 's/^/source: /'
"$CRUX" tide-index --no-analytics T --output-dir idx "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" tide-search --no-analytics T --output-dir tide "$SMOKE_DATA/demo.ms2" yeast.idx > tide.log 2>&1
echo "tide-search exit=$?; protein id example: $(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "protein id") c = i; next } { print $c; exit }' tide/tide-search.target.txt)"
"$CRUX" psm-convert --no-analytics T --output-dir pc tide/tide-search.target.txt sqt > pc.log 2>&1
status=$?
echo "psm-convert sqt exit=$status $(grep -m1 FATAL pc.log)"
echo "  M lines: $(grep -c '^M' pc/psm-convert.sqt), L lines: $(grep -c '^L' pc/psm-convert.sqt), first L: $(grep -m1 '^L' pc/psm-convert.sqt | tr '\t' ' ')"
