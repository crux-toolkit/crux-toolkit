# https://github.com/crux-toolkit/crux-toolkit/issues/735
# Question: is -fpermissive in the Comet patch's CMakeLists.txt obsolete?
# Evidence: where the flag still is. (Whether Comet builds without it, on
# Windows in particular, is not tested here.)
grep -n 'fpermissive' "$ISSUE_DIR/../../../ext/patches/comet/CMakeLists.txt" | cut -c1-60 | sed 's/^/ext\/patches\/comet\/CMakeLists.txt:/'
