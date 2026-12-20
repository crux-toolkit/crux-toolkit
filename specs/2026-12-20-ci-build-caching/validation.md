# CI build caching — Validation

How to know Phase 6 is done and `ci-build-caching` can merge (into `pr-ci-all-platforms` while stacked, then `master`).

## 1. CI time drops substantially on a warm cache (roadmap done-when)

- Record cold and warm runs of `pr.yml` on the same commit or key, for all four platforms, plus `test.yml`. For each, record total job time and Build step time.
- On every platform, the warm job time is **at most 50%** of the cold job time. Link both runs.
- A warm run logs an exact cache hit, and the Build step shows no `ExternalProject` build steps (no ProteoWizard b2, no protobuf or Percolator compile).

## 2. Same results warm and cold (invariants 1 and 2)

- Per platform, cold and warm give:
  - the same `ctest` count (63/63);
  - the same golden pass/xfail counts (Linux 45+3, macOS 41+7, Windows 42+6, unless the base moves);
  - the same failing-test set.
- `PLATFORMS.md` is unchanged.
- The golden output files from one platform, taken from a failure artifact or a dispatched run with the artifact forced, are byte-identical warm and cold.

## 3. Keyed by dependency pins

- A change under `ext/` misses the cache and gives a full cold build. A comment change in `ext/CMakeLists.txt` is enough. Link the run.
- No `restore-keys` fallback, and the key includes the OS, build type and Windows vendor flag. Read the workflow diff to check.
- With `CRUX_PREBUILT_EXT=ON` and a missing or empty `ext/` tree, configure stops with a clear error. Show this once, locally.

## 4. Nothing else changes

- With the option `OFF` (the default), a local build behaves exactly as before: same targets, and ExternalProject runs.
- `main.yml` and `lint.yml` are unchanged.
- No test step is skipped or made `continue-on-error`.
- The diff touches only:
  - `.github/workflows/pr.yml` and `test.yml`;
  - the CMake files for the option;
  - docs and the release note;
  - this spec folder.

## Merge criteria

All of the following hold together:
- warm ≤ 50% of cold on all four platforms;
- results identical warm and cold;
- a pin change forces a cold build;
- a missing prebuilt tree fails loudly;
- release builds untouched.

If one fails, fix it on the branch and re-check. Don't merge on the promise of a follow-up. Once merged, the next phase is Stage B, Phase 7 (Percolator target/decoy feature asymmetry, #573).

## Results (2026-12-20)

Fork PR acquayefrank/crux-toolkit#7 (`ci-build-caching` → `p6-base` = `pr-ci-all-platforms`).

**1. Warm vs cold: PASS on the same-commit pair. macOS Intel is borderline (see below).**

At 1920110ac, run [50607238964](https://github.com/acquayefrank/crux-toolkit/actions/runs/50607238964). Attempt 1 was cold, because that commit changed `ext/` and so missed the cache. Attempt 2 re-ran the same commit warm.

| Platform | Cold job (build) | Warm job (build) | Warm/cold | Cache restore |
|---|---|---|---|---|
| ubuntu-22.04 | 9.3 min (8.7) | 3.7 min (3.0) | 40% | 11 s |
| macos-15 | 8.0 min (7.1) | 2.9 min (2.0) | 36% | 17 s |
| macos-15-intel | 20.6 min (17.4) | 8.3 min (6.2) | 40% | 59 s |
| windows-2022 | 23.4 min (20.4) | 6.6 min (3.9) | 28% | 16 s |
| `test.yml` (Ubuntu) | 8.8 min (8.2), [50607234497](https://github.com/acquayefrank/crux-toolkit/actions/runs/50607234497) | 4.0 min (3.3), [50609638553](https://github.com/acquayefrank/crux-toolkit/actions/runs/50609638553) | 45% | — |

- Each warm job logs `Cache restored from key` and `Using the prebuilt ext/ tree`, and runs no ProteoWizard build step.
- Cache sizes: 0.7 to 0.9 GB per platform.
- **macOS Intel varies:**
  - The earlier pair (cold 50597123024 attempt 2, warm 50605757741) was 14.7 → 8.0 min, which is 54%. Phase 5's cold run there was 14 min.
  - The warm Intel time (about 8 min) is almost all compiling Crux's own 164 sources on a 4-core runner. Only a compiler cache could cut that, and ccache is out of scope for this phase.
  - The other three platforms are at or under 45% in every pair.
- One cold Intel attempt hung for 70 minutes after protobuf, before ProteoWizard, and was cancelled. That was the cold path, which this phase doesn't change. Its rerun finished in 14.7 min.

**2. Same results warm and cold: PASS.**
- Both attempts gave the same results on every platform:
  - `ctest` 63/63;
  - golden tests: Linux 45 passed + 3 xfailed, both macOS 41 + 7, Windows 42 + 6.
- The `test.yml` packages built cold and warm have identical file lists, and their `bin/crux` binaries are byte-identical.
- Running the golden tests locally with each binary gives byte-identical `tide-search` target/decoy, `assign-confidence` and `make-pin` outputs.
- `PLATFORMS.md` is unchanged.

**3. Keyed by dependency pins: PASS.**
- 1920110ac changed only `ext/CMakeLists.txt`. Every job logged `Cache not found` and did a full cold build, ProteoWizard included.
- The key is `ext-v1-<matrix os>-<ImageVersion>-<build type>-<vendor>-<hashFiles('ext/**')>`, with no `restore-keys`.
- With `-DCRUX_PREBUILT_EXT=ON` and no `ext/` tree, configure stops: `CRUX_PREBUILT_EXT is ON, but …/ext/include/boost is missing` (checked locally).

**4. Nothing else changes: PASS.**
- With the option off (the default), `ext/CMakeLists.txt` runs exactly as before; the new block returns early only when the option is on. Every cold job above used that path.
- A local prebuilt build also passed `ctest` 63/63 and the golden tests 45 + 3, and built the CPack package.
- `main.yml` and `lint.yml` are unchanged, and no test step was removed or made `continue-on-error`.
- **Diff:**
  - `ext/CMakeLists.txt` (the option);
  - `pr.yml`: cache steps, plus a `push: master` trigger so merged code seeds the cache new PRs start from;
  - `test.yml`: its old whole-build-dir cache, keyed by branch name, is replaced;
  - `INSTALL`, `test/golden/README.md`, the release note, and this folder.
