# https://github.com/crux-toolkit/crux-toolkit/issues/722
# Reported: spectrum-converter is missing from the crux.ms home page.
# Evidence: crux lists spectrum-converter as a command, but neither
# doc/user/index.html nor the live https://crux.ms/ mentions it.
# SRC_ROOT: the master checkout under test.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
echo "crux usage lists spectrum-converter: $("$CRUX" 2>&1 | grep -c '^  spectrum-converter')"
echo "doc/user/index.html mentions: $(grep -c -i 'spectrum-convert' "$root/doc/user/index.html")"
echo "https://crux.ms/ mentions: $(curl -sSL -m 30 https://crux.ms/ | grep -c -i 'spectrum-convert')"
