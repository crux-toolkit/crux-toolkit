# Smoke tests check exit codes — Plan

## 1. File the kojak issue

- Check that no issue about the kojak exit code exists (`gh issue list --search kojak --state all`), then file one upstream:
  - title: kojak exits 69 with mixed cross-linkers ("SearchModification::residues is required");
  - repro: the `kojak_multi-xlink` command line from `features/kojak.feature`, its exit code, and the last log lines;
  - note: `kojak_arp.kojak.txt` still matches the golden file.
- Record the issue number for the tag in step 3.

## 2. Return the real exit status

- `CruxTester#exec`: replace `return 0` / `#TODO` with `return thread.value.exitstatus`.
- Step definitions: "When I run … as an intermediate step" raises if the exit status isn't 0. The message names the command and the code.

## 3. Mark the known failure

- `features/kojak.feature`: move the `kojak_multi-xlink` row into a second `Examples:` block tagged `@known-failure @issue-<N>`, with a comment linking the issue.
- Add `test/smoke-tests/cucumber.yml`: a `default` profile with `--tags 'not @known-failure'`, and an `all` profile with no tag filter.
- Check the cucumber version in CI (Ubuntu 22.04 apt `cucumber`, and `cucumber-ruby` from brew) supports `not @tag` syntax and `cucumber.yml` profiles.

## 4. Negative-control scenario

- Add `features/harness.feature`. It runs, for example, `tide-search` on a spectrum file that doesn't exist and expects "the return value should be 1". It needs no golden file.
- Check by hand that changing its expectation to 0 turns it red. This is not committed.

## 5. Release note

- `doc/user/release-notes.html`, Minor changes: the smoke tests now check crux's exit code; the one scenario that fails because of that is tagged as a known failure, with its issue. No Crux outputs change.

## 6. Validation pass

- Run the checks in `validation.md`. Fix anything that fails before opening a PR.

## 7. PR

- Open a PR from `smoke-tests-check-exit-codes` into upstream `develop` (from the fork, as for #769).
- The description says:
  - this is Phase 1a (#754);
  - the one scenario found failing, and its new issue;
  - how to run known failures (`cucumber -p all`);
  - what is not included: no kojak fix, no workflow changes, no other harness changes.
