# https://github.com/crux-toolkit/crux-toolkit/issues/736
# Request: faster CI builds (Ninja, caching). Closed upstream on 2026-11-13:
# Ninja for Ubuntu and macOS, Windows not done. Evidence: the generator each
# CI job uses in .github/workflows, and whether any build cache is set up.
# SRC_ROOT: the master checkout under test (this branch's workflows are older).
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="workflows from %h" 2>/dev/null )
for w in "$root"/.github/workflows/*.yml; do
  echo "${w##*/}: $(grep -o 'cmake [^|]*-G [A-Za-z"][^-]*' "$w" | sed 's/  */ /g' | sort -u | tr '\n' ';')"
  echo "  cache steps: $(grep -c -E 'actions/cache|ccache|sccache' "$w")"
done
