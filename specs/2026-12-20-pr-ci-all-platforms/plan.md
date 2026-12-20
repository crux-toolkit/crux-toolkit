# PR CI on all platforms — Plan

## 1. pr.yml

- Write `.github/workflows/pr.yml`, using main.yml's per-OS configure steps as the reference:
  - triggers: `pull_request`, plus `workflow_dispatch`;
  - a `concurrency` group per ref, with `cancel-in-progress`;
  - matrix: `ubuntu-22.04`, `macos-15`, `macos-15-intel`, `windows-2022`, with `fail-fast: false`.
- Steps:
  1. checkout;
  2. setup-python (3.12);
  3. install Ninja (apt or brew; Windows uses the VS generator);
  4. configure with `-DCRUX_BUILD_TESTS=ON`, plus `-DINCLUDE_VENDOR_LIBRARIES=OFF` on Windows;
  5. `cmake --build . --config Release`;
  6. `ctest --output-on-failure -C Release`;
  7. `pip install -r test/golden/requirements.txt`, then `pytest test/golden --crux=<crux path> -v --junitxml=…`, with `--basetemp` under the workspace so outputs can be uploaded;
  8. upload the JUnit XML and the golden run's directory, on failure.
- Dispatch it on the fork to get a first picture of every platform before changing the harness.

## 2. Make the harness cross-platform

- `conftest.py`:
  - accept `crux.exe`;
  - add a `platform_id()` helper (`linux`, `darwin-arm64`, `darwin-x86_64`, `win32`);
  - keep inputs passed by relative name.
- `compare.read_table` already strips a trailing `\r`. Also check that the `file` column in Windows output holds a bare file name.
- Fix whatever the first fork run shows in the harness itself, as opposed to in Crux.

## 3. Unit tests on macOS and Windows

- From the first run, fix the build of `crux_lfq_test` on macOS and Windows, with the smallest changes to `test/unit-tests/CMakeLists.txt` (link lists, flags such as `-no-pie` that are Linux-only).
- If a unit test fails on one platform because of Crux behaviour, file an issue (with the user's go-ahead), and skip that test only there, with `GTEST_SKIP` or a ctest exclusion that cites the issue.

## 4. Per-platform expected failures

- For each failing (platform, golden file) and (platform, invariant):
  - read the uploaded outputs, and confirm the difference is real and beyond tolerance (not a harness bug);
  - link it to #416 if it's that macOS Tide difference; otherwise draft a new issue with the diff, and ask the user before filing.
- Record each one:
  - in `test/golden/PLATFORMS.md`: a table of platform, test case, issue and short reason;
  - in code: `PLATFORM_XFAIL = {(platform, test id): "#N"}` in `conftest.py`, applied in `pytest_collection_modifyitems` as `xfail(strict=True)` on that platform only.
- Add a test that checks `PLATFORMS.md` and the code agree.

## 5. Docs

- `test/golden/README.md`: a "PR CI" section covering what runs, where the artifacts are, and how to add a platform xfail.
- Release note (developer-facing): PRs are now built and tested on all four platforms.

## 6. Validation pass

- Run the checks in `validation.md`:
  1. Open a fork PR from this branch into a fork base branch that has the stack's code, so `pull_request` fires. It should be green on all four platforms, with xfails only where `PLATFORMS.md` says.
  2. Open a second fork PR that perturbs one golden value beyond tolerance. Every platform should be red.
  3. Open a third, with a platform-only difference (a temporary test that fails only when `platform_id()` is one value). Only that platform should be red.
- Close the throwaway PRs and delete their branches.
- Record the run links and per-platform timings.

## 7. PR

- Push `pr-ci-all-platforms` to upstream, and open a PR into `scientific-invariant-checks`, stacked on #783. Its own `pr.yml` runs on that PR, which is live evidence.
- The description says:
  - this is Phase 5;
  - what runs;
  - the per-platform xfails and their issues;
  - the timings, and that Phase 6 will cut them;
  - the fork evidence;
  - a recommendation that maintainers make the check required once it's stable.
