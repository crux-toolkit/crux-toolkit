# https://github.com/crux-toolkit/crux-toolkit/issues/609
# Request: a tutorial for crux pipeline, including its use with Bullseye.
# Evidence: the tutorials in doc/user/tutorials, and which of them mention
# pipeline. SRC_ROOT: the master checkout under test.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
echo "tutorials: $(ls "$root/doc/user/tutorials" | tr '\n' ' ')"
echo "tutorials mentioning 'crux pipeline': $(grep -li 'crux pipeline' "$root"/doc/user/tutorials/*.html | xargs -r -n1 basename | tr '\n' ' ')"
