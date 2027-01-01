# https://github.com/crux-toolkit/crux-toolkit/issues/711
# Request: list crux-lfq on the main page next to spectral-counts, and say in
# the release notes when it was added. Evidence: links to commands/lfq.html
# in doc/user/index.html and on the live https://crux.ms/, and the release
# notes entry. SRC_ROOT: the master checkout under test.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
echo "doc/user/index.html: $(grep -c 'commands/lfq.html' "$root/doc/user/index.html") lfq link(s), $(grep -c 'commands/spectral-counts.html' "$root/doc/user/index.html") spectral-counts link(s)"
echo "https://crux.ms/: $(curl -sSL -m 30 https://crux.ms/ | grep -c 'commands/lfq.html') lfq link(s)"
grep -n 'Added new command <code>crux lfq' "$root/doc/user/release-notes.html" | sed 's/^/release-notes.html:/; s/<[^>]*>//g' | cut -c1-120
