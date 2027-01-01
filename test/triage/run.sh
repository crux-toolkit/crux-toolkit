#!/usr/bin/env bash
# Run one triage repro and record its output. See README.md.
# Usage: CRUX=/path/to/crux test/triage/run.sh <issue-number>
set -u

if [[ $# -ne 1 || -z "${CRUX:-}" ]]; then
  echo "usage: CRUX=/path/to/crux $0 <issue-number>" >&2
  exit 2
fi

triage_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
issue_dir="$triage_dir/issue-$1"
if [[ ! -f "$issue_dir/repro.sh" ]]; then
  echo "no repro: $issue_dir/repro.sh" >&2
  exit 2
fi

CRUX="$(command -v "$CRUX" || true)"
if [[ -z "$CRUX" || ! -x "$CRUX" ]]; then
  echo "CRUX is not an executable" >&2
  exit 2
fi

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

{
  echo "# issue: #$1"
  echo "# date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "# platform: $(uname -sm)"
  echo "# $("$CRUX" version 2>/dev/null | grep -m1 '^Crux version')"
  echo
  cd "$work" &&
    CRUX="$CRUX" ISSUE_DIR="$issue_dir" \
      SMOKE_DATA="$(cd "$triage_dir/../smoke-tests" && pwd)" \
      bash "$issue_dir/repro.sh" 2>&1
  status=$?
  echo
  echo "# repro.sh exit=$status"
} | tee "$issue_dir/output.txt"
