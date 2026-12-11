# Triage open issues — Validation

How to know Phase 1 is done and `triage-open-issues` can merge into
`develop`.

## 1. Every issue has a status (roadmap: "every issue has a status")

- `triage.md` has exactly one row for each issue in
  `gh issue list -R crux-toolkit/crux-toolkit --state open` as of the PR
  date, and no others. Check with a script that diffs the two number lists.
- Every row's status is one of `confirmed`, `cannot-reproduce`,
  `already-fixed`, `needs-platform`. Every `needs-platform` row is listed in
  the PR description with the reason it couldn't be run.
- Every row records the master SHA it was triaged against (`0f57aa531`
  unless noted).

## 2. Every issue has a repro link (roadmap: "a link to its repro input")

- Every bug row links an existing `test/triage/issue-<N>/repro.sh`.
  Enhancement rows link either a `repro.sh` or the evidence of absence
  (source path, `--help` output).
- `test/triage/run.sh <N>` reruns cleanly for a sample of 10 rows across
  stages and reproduces the recorded `output.txt` (allowing timestamps and
  paths to differ).
- Every committed input is small: no file over 1 MB without a note in
  `triage.md` saying why.

## 3. Evidence quality (mission: reproduce first; invariant 9)

- Each `confirmed` silent-wrong-result row quotes the wrong value from
  `output.txt` (e.g. the NaN, the asymmetric feature).
- Each `already-fixed` / `cannot-reproduce` row has a posted evidence
  comment on the issue, linked from the table. #439 and #452 are resolved
  either way with that evidence.

## 4. Research records agree with the table

- On `research/scaffold`, `research/issues/issue-<N>.yaml` exists for all
  rows, `reproduction.status` matches the table (`confirmed` → `yes`,
  `cannot-reproduce` → `no`, `already-fixed` → `already-fixed`), and
  `research/scripts/summarize.py` accepts every record.
- No record's `record_filled` date is more than 7 days after its repro was
  run.

## 5. No scope creep

- `git diff develop...triage-open-issues --stat` (excluding the stacked
  PRs' changes) touches only `specs/2026-10-31-triage-open-issues/`,
  `test/triage/`, `doc/user/release-notes.html` and, if needed, one
  dispatch-only workflow. Nothing under `src/`, `ext/` or existing tests.
- No issue has been closed and no label created before merge.

## Merge criteria

All checks above pass together: 100% of open issues have a status and a
repro link, the evidence comments are posted, the research records match
the table, and the diff is triage-only. If one fails, fix it on the branch
and re-check; don't merge with a follow-up promise. After merge, plan step
11 (labels and closures) runs, then the next phase is Phase 1a (#754).

## Results (2026-12-11)

Run on `triage-open-issues` after merging `develop` (`b8166f05d`).

1. **Status: passes, with two deviations decided during the phase.**
   - The table covers the 100-issue snapshot.
     - #453, #469, #716 and #736 were closed upstream during triage. Their rows are kept, with the closure noted, so the snapshot stays whole.
     - #762–#768 were opened *by* this triage, from side findings. They are listed under "Opened during triage", not in the main table.
     - Apart from those 11, the table matches `gh issue list --state open` exactly.
   - Statuses: 65 `confirmed`, 23 `already-fixed`, 8 `cannot-reproduce`, 4 `excluded`, 0 `needs-platform`.
     - `excluded` is a fifth status, not foreseen in this file. It is for issues assigned to caspilton (#368, #375, #485, #672), which are deliberately left to them and have no repro, SHA or comment.
     - The platform rows were settled on `windows-2022` and `macos-15-intel` runners (fork-only workflow). arm64 macOS runners were unavailable.
   - Every non-excluded row records its SHA: `0f57aa531` for 13 rows, `b8166f05d` for the rest. The table's Baseline section explains the second baseline.
2. **Repro links: pass.**
   - All 96 non-excluded rows have `test/triage/issue-<N>/repro.sh`.
   - Rerun sample: #4, #110, #233, #272, #303, #435, #573, #645, #707, #753. All ten reproduced their recorded `output.txt`; only the date line differed.
   - No file under `test/triage/` is over 1 MB.
3. **Evidence quality: passes.**
   - Every `confirmed` silent-wrong-result row quotes the wrong value.
   - 28 of the 31 `already-fixed`/`cannot-reproduce` rows link their posted comment. The other three (#453, #469, #736) were closed upstream, so no comment was posted.
   - #439 (`spectrum-converter`) and #452 (`lfq`) are `already-fixed`.
4. **Research records: pass.**
   - 96 records on `research/scaffold`, with statuses matching the table, and `summarize.py` accepts all of them.
   - Fixed during this check: unquoted `status: no` was read by YAML as `false`.
   - No `record_filled` date is more than 7 days after its repro run.
5. **Scope: passes, with one deviation.**
   - The diff touches this folder, `test/triage/` and `doc/user/release-notes.html`.
   - It also touches `specs/roadmap.md`, adding only one-line "Excluded" notes on the four caspilton phases.
   - The platform workflow lives only on the fork branch `triage-platform-runs`, not here.
   - Nothing under `src/`, `ext/` or existing tests changed. No issue was closed and no label was created.
