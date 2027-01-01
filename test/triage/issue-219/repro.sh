# https://github.com/crux-toolkit/crux-toolkit/issues/219
# Request: CMake packaging should make installers for macOS and Windows, not
# only zip archives. Evidence: the CPack generators set in CMakeLists.txt.
grep -n 'CPACK_GENERATOR\|CPACK_SOURCE_GENERATOR' "$ISSUE_DIR/../../../CMakeLists.txt" | sed 's/^/CMakeLists.txt:/'
