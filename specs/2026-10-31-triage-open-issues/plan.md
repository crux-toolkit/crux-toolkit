# Triage open issues — Plan

Each task group is its own commit. Repro batches follow the roadmap's stage
order, so the most dangerous issues are triaged first.

## 1. Triage scaffolding

- Add `triage.md` in this folder with one row per open issue (100 rows),
  pre-filled with number, title, roadmap phase and category from
  `roadmap.md`; status empty.
- Add `test/triage/README.md`: what a `repro.sh` must contain (the crux
  command, parameters, input paths, and what output shows the bug), and
  that the scripts aren't part of CI.
- Add `test/triage/run.sh <N>`, which runs `issue-<N>/repro.sh` against a
  `CRUX` binary path and tees output to `issue-<N>/output.txt` with the
  binary's `crux version` at the top.

## 2. Baseline build

- Build upstream `master` @ `0f57aa531` from a normal clone (not a worktree,
  see #755) with the default pinned dependencies. Record the build command,
  compiler version and `crux version` in `triage.md`'s header.

## 3. Stage A and B issues

- #754, #755, #756, then the silent-wrong-result issues (#573, #716, #752,
  #753 and the rest of Stage B), each with a `repro.sh` and minimal input.
- For each wrong-value bug, the output must show the wrong value (NaN,
  asymmetric feature, shifted mass), not just that the command ran.
- Fill the table rows and the matching `research/issues/issue-<N>.yaml` on
  `research/scaffold` the same day.

## 4. Stage C issues (crashes, data loss)

- Same procedure. Stack traces or error text go into `output.txt`.

## 5. Platform-only issues

- For Windows/macOS-only issues (e.g. #318, #416, #442, #488, #651): run the
  `repro.sh` on the matching runner using that OS's `master` artifact from
  `main.yml`, via a `workflow_dispatch`-only workflow on the fork. Link the
  run in `triage.md`. Anything that still can't be run stays
  `needs-platform`.

## 6. Stage D–G issues (build, coverage, provenance, docs)

- Build issues: show the failing compile/config step, or that it now
  builds. Docs issues: link the page and show the gap.
- Verify #439 and #452 explicitly (`crux spectrum-convert`, `crux
  crux-lfq` on smoke-test inputs).

## 7. Stage H enhancements

- Confirm each requested feature is still absent (parameter list, `--help`,
  source search). `repro.sh` only where a command demonstrates it.

## 8. Evidence comments

- For each `already-fixed` / `cannot-reproduce` issue, post one comment
  with the command, output excerpt, master SHA and a link to the repro on
  this branch. Do not close yet.

## 9. Validation pass

- Run the checks in `validation.md`. Fix anything that fails before opening
  the PR.

## 10. PR

- Once #758 has merged to `master` and been synced into `develop` (#760),
  merge `develop` into `triage-open-issues` and open a PR into `develop`.
  Until then, push the branch upstream without a PR. Update
  `doc/user/release-notes.html` (CI requires it; note that no outputs
  change).
- The description states this is Phase 1, lists counts per status and any
  issue whose severity tier looks wrong, and says what is deliberately not
  included: no fixes, no CI wiring of the repro scripts, no labels or
  closures until merge.

## 11. After merge

- Create the three `triage:*` labels upstream and apply them per
  `triage.md`.
- Close the `already-fixed` and `cannot-reproduce` issues with a link to
  the merged PR.
