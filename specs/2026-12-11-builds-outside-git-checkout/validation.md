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

## Results (2026-12-17)

Branch at `c19cbec8a`. There were three Release builds on Linux (gcc 13), all from that commit: a normal clone, a `git worktree` of that clone (where `.git` is a file), and the CPack source package (`crux-5.0.0.Source.tar.gz`) unpacked outside any repository. Locally only, `ext/CMakeLists.txt` pointed pwiz at a cached tarball, and the clone added `add_subdirectory(test/unit-tests)` so the unit tests would build. Neither change is committed. Searches used `small-yeast.fasta` and `demo.ms2` from `test/smoke-tests`, with `tide-search --store-spectra` so the spectrumrecords header was written.

1. **Pass.**
   - Before: on the base branch, `make-version-header.cmake` gives a worktree `5.0.0` while a clone gets `5.0.0-<hash>-<date>`. The old `getDateFromCurxVersion()` throws `basic_string::substr` on `5.0.0`. This is the same evidence as the triage row; no full master worktree build was redone.
   - After, with the worktree build:
     - `crux version` prints `5.0.0-c19cbec8a-2026-12-11`;
     - tide-index and tide-search both exit 0, with no exception in the log;
     - `tide-search.target.txt` (26 PSMs) and `tide-search.decoy.txt` are byte-identical to the clone build's.
2. **Pass.** The tarball build:
   - `crux version` prints `5.0.0`;
   - tide-index and tide-search exit 0;
   - target and decoy outputs are byte-identical to the clone build's;
   - the spectrumrecords header holds the source path and no version date.

   The header script also gives plain `5.0.0` for a package unpacked inside another git repository: it doesn't borrow that repository's hash.
3. **Pass.**
   - `crux_lfq_test --gtest_filter='CruxVersionDateTest.*'`: 7 tests, 7 passed.
   - Old code vs new code, each compiled on its own with each version string:
     - `5.0.0` and `""`: the old code throws `basic_string::substr`, the new code returns `""`;
     - `5.0.0-abcdef1`: old `.0-abcdef1`, new `""`;
     - `…-2026-09-29-dirty`: old `9-29-dirty`, new `""`;
     - dated versions: both give the date.
   - Deviation: `test/triage/issue-755/repro.sh` was not changed, because check 5 keeps `test/triage/` out of the diff. The same steps (clone, worktree and tarball headers, then the date helper) were run outside the repo, and they show `5.0.0` → `""` with no exception.
4. **Pass.**
   - The clone build's spectrumrecords header `version` is `2026-12-11`, the commit date.
   - Default smoke suite (`cucumber` from a copy of `test/smoke-tests` next to the clone build): 132 scenarios (132 passed), 1012 steps (1012 passed), as after Phase 1a. That includes the Tide scenarios, which compare against golden files.
   - No build of the base branch was redone, so "unchanged" rests on the golden files and on the three builds giving identical tide-search output.
5. **Pass.** The diff against `smoke-tests-check-exit-codes` touches:
   - `make-version-header.cmake`;
   - `src/util/crux-utils.{h,cpp}`;
   - `test/unit-tests/` (`CMakeLists.txt`, new `crux_version_test.cpp`);
   - `doc/user/release-notes.html`;
   - this folder.

Note for Phase 2: the complete `crux_lfq_test` run, which this phase did not change, ends in a segfault (exit 139) at `BinarySearchTest.EmptyVectorReturnsZero`. `binarySearchForIndexedPeak()` reads element 0 of an empty vector. The callers in `Utils.cpp` check for an empty bin first, so crux itself is not affected. Without that test, the other 61 tests pass.
