# https://github.com/crux-toolkit/crux-toolkit/issues/346
# Request: a developer page on how to track Crux usage, linked from
# doc/developer/crux-developer.html. Evidence: the "Google Analytics"
# section of doc/developer/crux-website.html and its link from the
# developer index. SRC_ROOT: the master checkout under test.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
echo "crux-developer.html links crux-website.html: $(grep -c 'crux-website.html' "$root/doc/developer/crux-developer.html")"
sed 's/<[^>]*>//g' "$root/doc/developer/crux-website.html" | grep -A10 '^Google Analytics' | grep -v '^\s*$' | sed 's/^/  /'
