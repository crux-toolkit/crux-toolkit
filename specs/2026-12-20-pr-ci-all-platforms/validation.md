# PR CI on all platforms — Validation

How to know Phase 5 is done and `pr-ci-all-platforms` can merge (into `scientific-invariant-checks` while stacked, then `master`).

## 1. PRs run build + ctest + golden tests on all four platforms

- A `pull_request` event (a fork PR, then the upstream PR) starts `pr.yml` on `ubuntu-22.04`, `macos-15`, `macos-15-intel` and `windows-2022`. Each job builds Crux with tests on, runs `ctest`, then runs `pytest test/golden`.
- Each job reports the counts from ctest and pytest. Record them, with per-platform wall time.
- `lint.yml` still runs on the same PR.
- `main.yml` and `test.yml` are unchanged.

## 2. A PR is red if any platform's outputs differ beyond tolerance (roadmap done-when)

- **Perturbed golden value:** in a fork PR, one golden value is changed beyond its tolerance. All four platform jobs fail at the golden step, and the PR shows a failing check. Link the run.
- **Platform-only difference:** in a fork PR, a difference appears on one platform only. Only that platform's job fails. Link the run.
- `fail-fast: false`: one platform's failure doesn't cancel the others (seen in the runs above).

## 3. Known platform differences are recorded, not hidden (Invariant 2)

- Every golden or invariant case that fails on a platform today is a strict per-platform xfail. Each is listed in `PLATFORMS.md` with an issue, and the same case passes on every other platform.
- Each linked issue exists and has the diff as evidence. New issues are filed only with the user's go-ahead.
- No per-platform golden files, and no loosened tolerances. TOLERANCES.md is unchanged by this phase, unless a change is justified there per column.
- The PLATFORMS.md/code agreement test passes.
- Strictness: a platform xfail whose case passes fails the run (XPASS strict). Show it once, for example locally with the platform forced.

## 4. The harness and unit tests are portable

- The golden tests run on Windows with `crux.exe`. Outputs read correctly whatever the line endings, and no output contains a machine path.
- `ctest` builds and runs on all four platforms. Any unit test skipped on a platform cites an issue.
- On failure, the job uploads an artifact with the golden run's outputs and the JUnit report. Check one red run's artifact by hand.

## 5. Scope

- The diff against `scientific-invariant-checks` touches only:
  - `.github/workflows/pr.yml` (new);
  - `test/golden/`;
  - `test/unit-tests/` (only if the build needed fixes);
  - `doc/user/release-notes.html`;
  - this spec folder.
- No Crux C++ changes, and no changes to `main.yml`, `test.yml` or `lint.yml`.

## Merge criteria

All checks above pass together:
- PR CI runs build, ctest and golden tests on all four platforms;
- a perturbation turns every platform red, and a platform-only difference turns only that platform red;
- every current platform difference is a strict per-platform xfail with a filed issue;
- the harness and unit tests run on every platform;
- the diff is limited to the files above.

If one fails, fix it on the branch and re-check. Don't merge on the promise of a follow-up. Once merged, the next phase is Phase 6 (CI build caching, #736).
