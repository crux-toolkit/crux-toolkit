# https://github.com/crux-toolkit/crux-toolkit/issues/417
# Reported: build fails with GCC 4.8 in pwiz's BinaryData.hpp:
# "'unique_ptr' in namespace 'std' does not name a type" (C++11 not on).
# Evidence: the C++ standard the build now sets, and the binary under test,
# built from source with the compiler shown, runs.
root="$ISSUE_DIR/../../.."
grep -n 'CMAKE_CXX_STANDARD' "$root/CMakeLists.txt" | sed 's/^/CMakeLists.txt:/'
"$CRUX" version 2>/dev/null | grep '^Crux version'
cache="$(dirname "$CRUX")/../CMakeCache.txt"
[[ -f $cache ]] && grep -m1 'CMAKE_CXX_COMPILER_AR' "$cache" | sed 's/^/  built with: /'
