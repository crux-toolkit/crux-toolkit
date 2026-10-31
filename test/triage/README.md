# Triage repros

Evidence for the Phase 1 triage
(`specs/2026-10-31-triage-open-issues/triage.md`). Each
`issue-<N>/repro.sh` shows the behaviour reported in issue #N on a given
Crux binary. These scripts are **not** part of CI and are not tests. When a
fix phase starts, it turns the repro into a real failing test.

## Running

```sh
CRUX=/path/to/crux test/triage/run.sh <N>
```

`run.sh` runs `issue-<N>/repro.sh` in a fresh temporary directory and
writes everything it prints to `issue-<N>/output.txt`, after a header with
the `crux version`, the date and the platform. `output.txt` is committed
as the evidence.

## Writing a repro.sh

A `repro.sh` is a short bash script. `run.sh` gives it these variables:

| Variable | Meaning |
|---|---|
| `CRUX` | The crux binary under test |
| `ISSUE_DIR` | This issue's directory (for committed inputs) |
| `SMOKE_DATA` | `test/smoke-tests`, for inputs already in the repo |

It must:

- start with a comment that links the issue and says, in one line, what
  output shows the bug (e.g. "`retention time` column is `nan`");
- run the exact crux command line, with every non-default parameter on it;
- print the evidence: the wrong value, the error text or the exit status
  (`echo "exit=$?"`). For a silent wrong result, print the bad value itself;
  a run that finishes cleanly isn't evidence;
- use the smallest input that shows the behaviour. Reuse files from
  `$SMOKE_DATA` where possible. New inputs go next to the script. A file
  over 1 MB needs a note in `triage.md` saying why.

Exit status of `repro.sh` doesn't encode the triage result; the status is
decided by reading `output.txt` and recorded in `triage.md`.
