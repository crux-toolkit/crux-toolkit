# Unit tests build and run — Plan

## 1. Reproduce on this branch

- Configure a clean build with `add_subdirectory(test/unit-tests)` (as Phase 1b did by hand) and run `crux_lfq_test`. Record that it ends in a segfault (exit 139) at `BinarySearchTest.EmptyVectorReturnsZero`, as the "before".
- File a GitHub issue for the empty-vector read in `binarySearchForIndexedPeak()`, with that evidence.

## 2. Fix the empty-vector read

- `src/app/crux-lfq/Utils.cpp`: return 0 when `indexedPeaks` is empty, before the backward loop reads element 0. Reference the new issue in the commit.
- Rebuild and confirm that all 62 tests in the binary pass (55 crux-lfq + 7 version-date).

## 3. Wire the tests into the root build

- Root `CMakeLists.txt`: add `option(CRUX_BUILD_TESTS "Build the unit tests (needs network for GoogleTest)" OFF)`. When it's `ON`, call `enable_testing()` and `add_subdirectory(test/unit-tests)` after `src`.
- `test/unit-tests/CMakeLists.txt`:
  - set `INSTALL_GTEST OFF` before `FetchContent_MakeAvailable`;
  - add dependencies so `crux_lfq_test` builds after the crux and ext libraries it links (check which targets exist: `crux-support`, `tide-support`, `crux-lfq-support` and the ext ExternalProjects);
  - leave the platform link lists alone.
- Check with a clean `-j8` Ninja build from scratch, `ctest` from the build root, and an `OFF` configure that never fetches GoogleTest.

## 4. README

- Rewrite `test/unit-tests/README.md`: what is tested, how to configure with `-DCRUX_BUILD_TESTS=ON`, build, run `ctest` (and run one test with `--gtest_filter`), and that the data is built in memory.

## 5. test.yml

- In the build job, configure with `-DCRUX_BUILD_TESTS=ON` and add a "Unit tests" step after the build: `ctest --output-on-failure` in the build dir. The step fails the job when a test fails.
- Keep the package and smoke-test steps unchanged.

## 6. Docs

- `doc/user/release-notes.html`, Minor changes: the unit tests and the crux-lfq empty-vector fix, linking the issue.
- `specs/tech-stack.md`: update the Unit tests rows.

## 7. Validation pass

- Run the checks in `validation.md`, including a fork `test.yml` dispatch (`gh workflow run test.yml -R acquayefrank/crux-toolkit --ref unit-tests-build-and-run`). Fix anything that fails, then record the results.

## 8. PR

- Push `unit-tests-build-and-run` to upstream and open a PR into `builds-outside-git-checkout`, stacked on #776.
- The description says:
  - this is Phase 2;
  - how to run the tests;
  - the segfault fix and its issue;
  - the fork CI run;
  - what is not included: `main.yml`, other platforms, cppunit-tests, default `ON`.
