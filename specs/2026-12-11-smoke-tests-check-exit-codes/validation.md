# Smoke tests check exit codes — Validation

How to know Phase 1a is done and `smoke-tests-check-exit-codes` can merge into `develop`.

## 1. A failing command turns red (roadmap done-when)

- `CruxTester#exec` returns `thread.value.exitstatus`; `grep -n 'return 0' features/support/CruxTester.rb` finds nothing in `exec`.
- `features/harness.feature` passes with its non-zero expectation.
- Changed by hand to expect 0, it fails with "expected: 0, got: 1". Done locally and recorded in the PR, not committed.
- The `test/triage/issue-754/` repro, with the new `CruxTester`, reports the real exit code (1) instead of 0.

## 2. Intermediate steps are checked

- Point one "as an intermediate step" command at a missing input, locally and not committed. The scenario fails at that step, and the message names the command and its exit code.

## 3. Every scenario's exit expectation is verified (roadmap done-when)

- The full default run (`cucumber` from `test/smoke-tests`, binary built from this branch, Linux) is green: 132 existing scenarios minus the 1 known failure, plus the new harness scenario.
- `cucumber -r features known-failures` fails only on the known-failure example(s), each with the exit code its issue describes.
- Each known-failure feature carries an `@issue-<N>` tag for an open upstream issue.

## 4. CI picks it up unchanged

- A manual `test.yml` dispatch on the fork (apt cucumber on `ubuntu-22.04`) runs the full suite: the HTML report lists the scenarios (not "Finished in 0m0.03s", #734), and `cucumber_exit_code` is 0. Link the run in the PR.

## 5. Scope

- `git diff develop...smoke-tests-check-exit-codes --stat` touches only `test/smoke-tests/` (`features/support/CruxTester.rb`, `features/step_definitions/SmokeTestStepDefinitions.rb`, `features/kojak.feature`, `features/harness.feature`, `known-failures/kojak.feature`), `doc/user/release-notes.html` and this spec folder.
- No golden file changed. Nothing under `src/`, `ext/` or `.github/`.

## Merge criteria

All checks above pass together:
- a failing command, main or intermediate, turns its scenario red;
- the default suite is green;
- every known failure is linked to an open issue;
- CI runs the same profile;
- the diff is limited to the harness.

If one fails, fix it on the branch and re-check; don't merge with a follow-up promise. Once merged, the next phase is Phase 1b (#755).
