# https://github.com/crux-toolkit/crux-toolkit/issues/164
# Request: a Proteome Discoverer node for Crux. Evidence: no file in the
# repository mentions Proteome Discoverer or its node SDK.
root="$ISSUE_DIR/../../.."
echo "files mentioning ProteomeDiscoverer / Proteome Discoverer (excluding specs and test/triage): $(cd "$root" && git grep -liE 'proteome ?discoverer' -- . ':!specs' ':!test/triage' | wc -l)"
