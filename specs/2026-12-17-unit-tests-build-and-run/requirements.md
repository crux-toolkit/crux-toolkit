# Unit tests build and run — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 2: "Unit tests build and run". Its done-when: "`ctest` runs the crux-lfq tests locally with no manual steps."

**Why this phase is next:**
- Phases 1, 1a and 1b are in review (#772, #773, #776).
- `test/unit-tests` still isn't in the root build. No `CRUX_BUILD_TESTS` option exists, `enable_testing()` is only called inside the unit-test directory, and `test/unit-tests/README.md` still tells developers to download PXD005590.
- Phase 1b added `crux_version_test.cpp`, and it had to be built by hand. Phase 2 lets every later bug fix add a unit test that runs with no manual steps (mission: "Reproduce first"; tech-stack, Unit tests in CI).

**Branch:** `unit-tests-build-and-run`, stacked on `builds-outside-git-checkout` (#776), which is stacked on #773 and #772 (into `master`). It stacks because it builds `crux_version_test.cpp` from Phase 1b. The PR targets `builds-outside-git-checkout`.

## Scope

In scope, per roadmap Phase 2 and the decisions below:

1. **A `CRUX_BUILD_TESTS` CMake option**, default `OFF`.
   - When it is `ON`, the root `CMakeLists.txt` calls `enable_testing()` and `add_subdirectory(test/unit-tests)`, so `ctest` from the build root finds the tests.
   - `crux_lfq_test` builds after the libraries it links, which come from `src/` and the `ext/` ExternalProjects. A clean `-j` build must not race them.
2. **GoogleTest from FetchContent, pinned to v1.14.0**, as now. It is fetched only when `CRUX_BUILD_TESTS=ON`. GoogleTest's install rules are off (`INSTALL_GTEST OFF`), so `make package` with tests on ships the same files as with tests off.
3. **Fix the `BinarySearchTest.EmptyVectorReturnsZero` segfault.**
   - `binarySearchForIndexedPeak()` (`src/app/crux-lfq/Utils.cpp:617`) reads element 0 of an empty vector after its loop. It should return 0 for an empty vector, which is what the existing test expects.
   - crux's own callers check for an empty bin first, so crux output does not change.
   - File a GitHub issue for it, and have the fix commit and PR reference it.
4. **Correct `test/unit-tests/README.md`.** The tests build their data in memory. Document how to configure with `-DCRUX_BUILD_TESTS=ON`, build, and run `ctest`.
5. **A ctest step in the manual `test.yml`** (Ubuntu 22.04, Ninja): configure with `-DCRUX_BUILD_TESTS=ON`, build, and run `ctest --output-on-failure` so the job fails when a test fails.
6. **Release note.** Developers can build and run the unit tests with `-DCRUX_BUILD_TESTS=ON` and `ctest`. Also note the crux-lfq empty-vector fix.
7. **Tech-stack note.** Update the Unit tests rows in `specs/tech-stack.md` so they no longer say the tests aren't wired in.

## Explicitly out of scope

- **`ctest` on all platforms and on PRs (`main.yml`).** That is Phase 5. The Windows and macOS link lists in `test/unit-tests/CMakeLists.txt` aren't exercised here.
- **Porting or retiring `test/cppunit-tests`.** The tech-stack plan lists that separately.
- **New unit tests for other tools.** Later bug-fix phases add their own.
- **The committed mzML files under `test/unit-tests/test-data`**, which the tests copy but never read. Their CRLF problem is Phase 2a (#756).
- **Cleaning up the C++ standard mismatch** (`use_cxx14` sets 11; the unit-test CMake forces c++14), unless wiring the tests needs it.
- **Making tests `ON` by default.**

## Decisions (confirmed with the user before this directory was written)

- **Fix the segfault in this phase.** It's a two-line guard that the existing test already reproduces, and leaving it would make `ctest` red from day one. A linked issue keeps the "issue before fix" trail.
- **`CRUX_BUILD_TESTS` defaults `OFF`, with GoogleTest from FetchContent pinned at v1.14.0.** Normal and package builds don't fetch GoogleTest or compile the tests, so release builds and the CPack tarball are unaffected.
- **Stack on #776.** The stack becomes four deep (#772 → #773 → #776 → this), so this PR is reviewed after the ones below it.
- **Validate locally and add ctest to the manual `test.yml`**, proven with a dispatch on the fork as in Phase 1a. `main.yml` and the other platforms wait for Phase 5.

## Guardrails from mission.md / tech-stack.md

- **Reproduce first.** The segfault fix lands after the failing test is shown failing (exit 139) on this branch's base.
- **Invariant 1 (Reproducibility).** No crux command output changes. With tests `OFF`, the build and the package are unchanged.
- **Upstream maintainers:** a small, single-purpose PR with a release note and no unrelated churn.
- **Tech-stack, Unit tests:** GoogleTest v1.14.0 via FetchContent; covers crux-lfq, plus the Phase 1b version-date tests.
