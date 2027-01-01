# https://github.com/crux-toolkit/crux-toolkit/issues/548
# Request: DIAmeter should reuse Tide's unique theoretical peaks (peaks_[0],
# peaks_[1]) for XCorr instead of its own redundant b/y peak lists.
# Evidence: which peak accessors DIAmeterApplication.cpp calls.
f="$ISSUE_DIR/../../../src/app/DIAmeterApplication.cpp"
grep -oE 'peptide\.[A-Za-z]*Mzbins\(\)|peaks_\[[01]\]|peaks_[0-9a-z]+' "$f" | sort | uniq -c | sed 's/^/  /'
