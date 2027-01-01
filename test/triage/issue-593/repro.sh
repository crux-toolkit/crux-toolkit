# https://github.com/crux-toolkit/crux-toolkit/issues/593
# Request: a tutorial for DeepRT retention-time prediction. Evidence: the
# tutorials in doc/user/tutorials and any mention of DeepRT in doc/user.
# SRC_ROOT: the master checkout under test.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
echo "tutorials: $(ls "$root/doc/user/tutorials" | tr '\n' ' ')"
echo "files in doc/user mentioning DeepRT: $(grep -rli 'deeprt\|deep-rt' "$root/doc/user" | wc -l)"
