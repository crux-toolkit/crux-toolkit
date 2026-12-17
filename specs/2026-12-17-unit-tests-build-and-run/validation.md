# Unit tests build and run — Validation

How to know Phase 2 is done and `unit-tests-build-and-run` can merge (into `builds-outside-git-checkout` while stacked, then `master`).

## 1. `ctest` runs the unit tests with no manual steps (roadmap done-when)

- On a clean build dir, on Linux: `cmake -G Ninja -DCMAKE_BUILD_TYPE=Release -DCRUX_BUILD_TESTS=ON <src>`, then `cmake --build . -j8`, then `ctest`.
- Every test passes: the crux-lfq tests plus the 7 `CruxVersionDateTest` cases, with nothing edited or copied by hand.
- The `-j8` build from scratch doesn't fail on ordering (no missing library when `crux_lfq_test` links).

## 2. The segfault is reproduced, then fixed

- Before the fix (step 1 of the plan): `crux_lfq_test` exits 139 at `BinarySearchTest.EmptyVectorReturnsZero`.
- After: that test passes. The issue exists and is linked from the commit, the release note and the PR.
- With crux's own callers (`Utils.cpp:668` checks `size() > 0`), behaviour is unchanged. The crux-lfq smoke scenarios still pass.

## 3. Default builds are unchanged

- Configuring without the option (`OFF`) doesn't fetch GoogleTest (no `_deps/googletest-*`) and doesn't define a `crux_lfq_test` target.
- `make package` (or `cmake --build . --target package`) with `ON` produces a zip whose file list matches the `OFF` package's. No GoogleTest headers or libraries are included.
- The default smoke suite (`cucumber` in `test/smoke-tests`) is green, with 132 scenarios as after Phase 1a.

## 4. CI runs the tests

- A fork dispatch of `test.yml` on this branch shows the "Unit tests" step running `ctest` with all tests passed, and the job green. Link the run.
- The step fails the job on a red test: show this once, locally or with a throwaway commit on the fork (not pushed upstream), e.g. by flipping one expectation.

## 5. Docs and scope

- `test/unit-tests/README.md` has no mention of PXD005590 and gives the configure/build/ctest commands that check 1 used.
- The diff against `builds-outside-git-checkout` touches only:
  - root `CMakeLists.txt`;
  - `test/unit-tests/` (`CMakeLists.txt`, `README.md`);
  - `src/app/crux-lfq/Utils.cpp`;
  - `.github/workflows/test.yml`;
  - `doc/user/release-notes.html`;
  - `specs/tech-stack.md`;
  - this spec folder.

## Merge criteria

All checks above pass together:
- `ctest` runs every unit test with one configure flag and passes;
- the segfault is fixed and its issue is linked;
- default builds and packages are unchanged and the smoke suite is green;
- the fork `test.yml` run is green with the unit-test step;
- the diff is limited to the files above.

If one fails, fix it on the branch and re-check; don't merge with a follow-up promise. Once merged, the next phase is Phase 2a (test mzML files Comet can read, #756).
