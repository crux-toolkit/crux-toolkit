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
