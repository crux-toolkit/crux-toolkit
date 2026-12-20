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

## Results (2026-12-20, at 99776fea3)

Fork PRs into `p5-base` (= `scientific-invariant-checks`) on acquayefrank/crux-toolkit: #4 (green), #5 (red everywhere), #6 (red on Windows only).

**1. All four platforms: PASS.** Green run [50590222481](https://github.com/acquayefrank/crux-toolkit/actions/runs/50590222481) (`pull_request`):

| Platform | Wall time | ctest | Golden tests |
|---|---|---|---|
| ubuntu-22.04 | 9 min | 63/63 | 45 passed, 3 xfailed |
| macos-15 | 7 min | 63/63 | 41 passed, 7 xfailed |
| macos-15-intel | 14 min | 63/63 | 41 passed, 7 xfailed |
| windows-2022 | 24 min | 63/63 | 42 passed, 6 xfailed |

The 3 xfails present everywhere are peptide mass (#782). `lint.yml` (Check release notes) passed on the same PR (50590222461). `main.yml` and `test.yml` are unchanged.

**2. Red when outputs differ: PASS, with one limitation.**
- [50590331194](https://github.com/acquayefrank/crux-toolkit/actions/runs/50590331194): one golden xcorr in `assign-confidence.target.txt` is changed by 1e-3, and the proton mass in `invariants.py` is changed by 1e-3. All four jobs failed at the golden step:
  - precursor m/z and make-pin symmetry failed on every platform;
  - the golden comparison failed on Linux and Windows.
  - On macOS that golden test is already an expected failure (#784), so it stayed xfail there.
- **Limitation:** until #784 is fixed, the golden comparison on macOS catches nothing. A macOS-only regression is still caught by the invariant checks and `ctest`. Expected failures apply to a whole test, not to a column.
- [50590334810](https://github.com/acquayefrank/crux-toolkit/actions/runs/50590334810): the `win32` make-pin expected failure was removed. Only Windows failed (1 failed); the other three platforms were green.
- `fail-fast: false` worked: no job was cancelled in either red run.

**3. Known differences recorded: PASS.**
- Both issues were filed with the user's go-ahead:
  - #784: shuffled decoys differ on macOS (`std::random_shuffle`). It covers the 4 golden tests on `darwin-arm64` and `darwin-x86_64`.
  - #785: spectra with the same precursor mass are ordered differently on each platform (unstable `std::sort`). It covers the 3 golden tests on `win32`; `assign-confidence` re-sorts, so it passes there.
- macOS arm64 and Intel output is byte-identical. Every expected failure passes on Linux.
- No per-platform golden files, and `TOLERANCES.md` is unchanged. `test_platforms.py` passes.
- Strict XPASS: `CRUX_GOLDEN_PLATFORM=win32 pytest test/golden` on Linux gives `3 failed` with `[XPASS(strict)] #785 (known difference on win32)`.

**4. Portable: PASS.**
- The golden tests ran with `src/Release/crux.exe` on Windows, and its outputs are LF.
- The Windows red artifact `test-outputs-windows-2022` has the JUnit report and every pipeline output. Machine paths appear only in the `*.log.txt` files, which are not compared.
- `ctest` ran 63/63 on every platform, with nothing skipped.
- **Build fixes needed for this:**
  - macOS unit tests link Foundation (`crux-support` uses `AsyncPost.mm`).
  - Windows unit tests now link the same Boost (`-mt`) and pwiz libraries as `crux`. The old list named `vc142` Boost libraries and freetype/gd/png.
  - `pr.yml` installs `unzip` and `vcredist-all`, and registers MSFileReader's `XRawfile2_x64.dll`, as `main.yml` does.

**5. Scope: one deviation.**
- `src/CMakeLists.txt` gained 11 lines. With `INCLUDE_VENDOR_LIBRARIES=OFF`, `crux.exe` didn't link on Windows (126 missing symbols). The non-vendor list lacked identdata, utility_misc, mz5, mzMLb, HDF5 and SQLite.
- This is a build-file fix, with no C++ changes. It was needed for the chosen no-vendor Windows build.
- Everything else is within the listed files.
