# Builds outside a git checkout don't crash — Plan

## 1. Reproduce on this branch

- Build Crux from a `git worktree` of `master` (`b8166f05d`) and run tide-search on `test/smoke-tests/demo.ms2`. Record the crash (the exception text, and that the exit code is non-zero), as the "before" for validation.

## 2. Unit test first

- `test/unit-tests`: add GoogleTest cases for `dateFromCruxVersion()`:
  - `"5.0.0-0f57aa5-2026-09-29"` → `"2026-09-29"`;
  - `"5.0.0"` → `""`;
  - `""` → `""`;
  - `"5.0.0-abcdef1"` → `""`;
  - `"2026-09-29"` → `"2026-09-29"`.
- Show they fail or don't compile against the old code. Commit the tests.

## 3. Safe parser

- `src/util/crux-utils.{h,cpp}`: add `std::string dateFromCruxVersion(const std::string&)`, which returns the trailing `YYYY-MM-DD` or `""`. `getDateFromCurxVersion()` returns `dateFromCruxVersion(CRUX_VERSION)`.
- Build and run the unit tests by hand.

## 4. Worktree-aware version header

- `make-version-header.cmake`: replace `if (EXISTS "${SOURCE_DIR}/.git/HEAD")` with a `git -C ${SOURCE_DIR} rev-parse --short HEAD` call. On success, add the hash and the `git log -1 --format=%cd --date=short` date as today. On failure, or with no git, keep the plain version quietly.
- Check the three layouts the triage repro uses: clone, worktree and tarball.

## 5. Release note

- `doc/user/release-notes.html`, Minor changes, as in requirements item 5.

## 6. Validation pass

- Run the checks in `validation.md`. Fix anything that fails before opening a PR.

## 7. PR

- Push `builds-outside-git-checkout` to upstream and open a PR into `smoke-tests-check-exit-codes`, stacked on #773.
- The description says:
  - this is Phase 1b (#755);
  - the before/after for both layouts;
  - that the unit tests run in CI only after Phase 2;
  - what is not included: no tarball version stamping, no rename, no `ctest` wiring.
