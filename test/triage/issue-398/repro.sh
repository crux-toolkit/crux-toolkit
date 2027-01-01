# https://github.com/crux-toolkit/crux-toolkit/issues/398
# Reported: build fails with GCC 7 at AssignConfidenceApplication.cpp:858,
# `ptr_fun<double, bool, pair<double, bool> >(make_pair)` (no matching
# overload). Evidence: that construct is gone from the source; what remains
# of the removed-in-C++17 adaptors (ptr_fun/bind1st/bind2nd); and the binary
# under test, built from source with the compiler shown, runs.
src="$ISSUE_DIR/../../../src"
echo "ptr_fun(make_pair) in AssignConfidenceApplication.cpp: $(grep -c 'ptr_fun.*make_pair' "$src/app/AssignConfidenceApplication.cpp")"
grep -rn 'ptr_fun\|bind1st\|bind2nd' "$src" | sed "s|^$src/|  still in src/|"
"$CRUX" version 2>/dev/null | grep '^Crux version'
cache="$(dirname "$CRUX")/../CMakeCache.txt"
[[ -f $cache ]] && grep -m1 'CMAKE_CXX_COMPILER_AR' "$cache" | sed 's/^/  built with: /'
