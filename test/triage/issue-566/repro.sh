# https://github.com/crux-toolkit/crux-toolkit/issues/566
# Request: move Crux's Google Analytics from Universal Analytics (UA-...,
# stopped 2023-07-01) to GA4 (G-...). Evidence: which tracking IDs the
# binary, the static doc pages and the generated command pages use.
# SRC_ROOT: the master checkout under test.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
cd "$root"
echo "binary (src/util/crux-utils.cpp): $(grep -o 'measurement_id=G-[A-Z0-9]*' src/util/crux-utils.cpp)"
echo "tracked files with a GA4 id: $(git ls-files | xargs grep -l 'G-V7XKGGFPYX' 2>/dev/null | wc -l)"
echo "tracked files with the UA id: $(git ls-files | xargs grep -l 'UA-26136956' 2>/dev/null | tr '\n' ' ')"
grep -n "UA-26136956" src/app/CreateDocs.cpp | sed 's/^/  CreateDocs.cpp:/'
echo "generated command pages using UA (if built): $(grep -l 'UA-26136956' doc/user/commands/*.html 2>/dev/null | wc -l)"
