# Builds outside a git checkout don't crash — Validation

How to know Phase 1b is done and `builds-outside-git-checkout` can merge (into `smoke-tests-check-exit-codes` while stacked, then `master`).

## 1. tide-search runs from a worktree build (roadmap done-when)

- Before: Crux built from a `git worktree` of `master` crashes in tide-search on `demo.ms2` with the `substr` exception.
- After: Crux built from a `git worktree` of this branch:
  - `crux version` shows `5.0.0-<hash>-<date>`;
  - tide-index + tide-search on `small-yeast.fasta` + `demo.ms2` exit 0;
  - the target PSMs match a normal-clone build of the same commit.

## 2. tide-search runs from the source tarball (roadmap done-when)

- Make the CPack source package from this branch (`crux-*.Source.tar.gz`), unpack it outside any git repo, and build.
- `crux version` shows plain `5.0.0`, and tide-index + tide-search on the same inputs exit 0.
- The `.spectrumrecords` header's `version` field is empty.

## 3. A test covers a version string with no date (roadmap done-when)

- The new GoogleTest cases in `test/unit-tests` pass when built and run by hand.
- The no-date case fails (exception or wrong result) against the old `substr` code.
- `test/triage/issue-755/repro.sh`, adapted to the new helper, shows `5.0.0` → empty date with no exception.

## 4. No output change for normal builds

- With a normal clone build of this branch, tide-search output on the smoke inputs is unchanged.
- The spectrumrecords header `version` is still the commit date.
- The default smoke suite (`cucumber` in `test/smoke-tests`) is green, as after Phase 1a.

## 5. Scope

- The diff against `smoke-tests-check-exit-codes` touches only:
  - `make-version-header.cmake`;
  - `src/util/crux-utils.{h,cpp}`;
  - `test/unit-tests/`;
  - `doc/user/release-notes.html`;
  - this spec folder.

## Merge criteria

All checks above pass together:
- worktree and tarball builds run tide-search;
- the no-date test exists and passes;
- normal builds' outputs are unchanged;
- the diff is limited to the files above.

If one fails, fix it on the branch and re-check; don't merge with a follow-up promise. Once merged, the next phase is Phase 2 (unit tests build and run), which puts this test into `ctest`.
