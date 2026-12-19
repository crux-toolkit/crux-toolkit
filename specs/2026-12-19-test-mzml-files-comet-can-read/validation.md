# Test mzML files Comet can read — Validation

How to know Phase 2a is done and `test-mzml-files-comet-can-read` can merge (into `unit-tests-build-and-run` while stacked, then `master`).

## 1. `crux comet` runs on every committed mzML (roadmap done-when)

- `git ls-files '*.mzML' '*.mzml'` lists exactly the three `test/smoke-tests/` files.
- Before (on this branch's base): the new Comet scenario fails for all three, with exit 249 and `parseOffset() 4: Syntax error parsing XML`.
- After: the scenario passes for all three, with exit 0 and a `comet.txt` that has at least one PSM row. Record the PSM row counts and run times.

## 2. The index is valid and stays valid (roadmap done-when: byte-exact)

- `python3 -I test/tools/mzml_index.py check` on the three files:
  - before: exit 1, with the 5/802, 7/672 and 1/101 counts from triage;
  - after: exit 0, all offsets correct, and the `indexListOffset` and checksum correct;
  - the K562 `<fileChecksum>` values are the original ones, unchanged.
- `.gitattributes` holds `*.mzML -text`. `git ls-files --eol '*.mzML'` shows `i/lf` and `attr/-text`. A fresh clone with `core.autocrlf=true` checks the files out byte-identical to the committed blobs (same SHA-1), so the index check still passes.
- The ctest `mzml_index_check` passes with `CRUX_BUILD_TESTS=ON`. It fails when one offset in a copy of a file is changed by hand: show this once, locally.

## 3. The spectra and the outputs didn't change (Invariant 1)

- For each file, the old bytes with CRs stripped are identical to the new bytes up to and including `</mzML>` (`cmp` of the prefixes). The K562 files are identical in full. `git diff --ignore-cr-at-eol --stat` shows only `sliced-mzml.mzML` index lines.
- The full smoke suite is green, with the existing LFQ (`lfq-no-norm`, `lfq-with-norm`) and `pipeline-lfq` goldens unchanged. The scenario count is 132 plus the new Comet scenarios.

## 4. CI runs it

- A fork dispatch of `test.yml` on this branch is green:
  - the "Unit tests" step shows `mzml_index_check` passed among 63 tests;
  - the smoke job runs the new Comet scenarios.
  Link the run.
- A red run: on a throwaway fork-only branch, put back one stale file. Both the ctest and the Comet scenario fail. Don't push the branch upstream, and delete it afterwards. Link the run.

## 5. Scope

- The diff against `unit-tests-build-and-run` touches only:
  - `.gitattributes`;
  - the three `test/smoke-tests/*.mzML` files (line endings, plus the sliced index);
  - the deleted `test/unit-tests/test-data/`;
  - `test/smoke-tests/CMakeLists.txt` and `test/smoke-tests/features/comet.feature`;
  - `test/unit-tests/CMakeLists.txt` and `test/unit-tests/README.md`;
  - `test/tools/mzml_index.py`;
  - `specs/roadmap.md` (Phase 2a bullet only);
  - `specs/2026-10-31-triage-open-issues/triage.md` (row #756 only);
  - `doc/user/release-notes.html`;
  - this spec folder.
- No file under `src/` or `ext/` changes.

## Merge criteria

All checks above pass together:
- `crux comet` exits 0 on every committed mzML, and the before/after is recorded;
- the index check passes, runs in `ctest`, and has been shown to fail on a stale file;
- `.gitattributes` keeps the files byte-exact;
- the spectrum bytes and all existing goldens are unchanged, and the smoke suite is green;
- the fork `test.yml` run is green, and the red run has been shown;
- the diff is limited to the files above, and the roadmap, `triage.md` and the #756 title name both causes.

If one fails, fix it on the branch and re-check. Don't merge on the promise of a follow-up. Once merged, the next phase is Phase 3 (golden-output harness skeleton).

## Results (2026-12-19)

Branch at `72fd89e89`. Linux (gcc 13.3, CMake 3.28, Python 3), with the Phase 2 build directory (`CRUX_BUILD_TESTS=ON`, Unix Makefiles) reconfigured and rebuilt incrementally on this branch's source. No file under `src/` or `ext/` changed, so `crux` is the Phase 2 binary. Locally only, `ext/CMakeLists.txt` points pwiz at a cached tarball, as in Phase 2; that change is not committed. Fork CI ran at `60bb1d871`. The only later commit, `72fd89e89`, puts back CRLF line endings that the edit had dropped from `test/unit-tests/CMakeLists.txt` and `README.md`. After it, `ctest` passes 63/63 again locally.

Deviation from the plan: the decision changed during step 1. The K562 files are byte-exact originals once the CRs are stripped. So all three files are LF now, and only `sliced-mzml.mzML` is re-indexed (see `requirements.md`, Decisions). The correction was posted on #756: issuecomment-7870527756.

1. **Pass.**
   - `git ls-files '*.mzML' '*.mzml'` lists only the three `test/smoke-tests/` files.
   - Before (the mzML files as committed at `61acff8f7`, unchanged from the base): all three new Comet scenarios fail with `got: 249`. The comet log says `parseOffset() 4` (sliced) or `parseOffset() 2` (K562): `Syntax error parsing XML`.
   - After: all three pass, with exit 0. PSM rows in `comet.txt` and Comet's elapsed time:

     | File | PSM rows | Elapsed time |
     |---|---|---|
     | `sliced-mzml.mzML` | 344 | 0.16 s |
     | `20100614_Velos1_TaGe_SA_K562_3.mzML` | 3639 | 1.91 s |
     | `20100614_Velos1_TaGe_SA_K562_4.mzML` | 3034 | 1.48 s |

     A failed run also leaves a `comet.txt` (header only), so the scenario checks the exit code, not that the file exists.
2. **Pass.**
   - `mzml_index.py check`, before: exit 1 for all six committed copies, with 0/802, 0/672 and 0/101 offsets correct, a wrong `indexListOffset` and a wrong checksum. Deviation: triage counted 5/802, 7/672 and 1/101, because it checked only that an offset points at a `<`. The new check also requires the element's id to match.
   - LF copies of the old files: both K562 files pass (802/802 and 672/672). `sliced-mzml.mzML` still fails, with 1/101 correct.
   - After: exit 0 for all three. The K562 `<fileChecksum>` values are the original ones, and the files are byte-identical to the old ones with CRs stripped. `reindex` on an already-correct K562 file gives back identical bytes.
   - `.gitattributes` holds `*.mzML -text` and `*.mzml -text`. `git ls-files --eol` shows `i/lf w/lf attr/-text` for all three. A clone with `core.autocrlf=true` checks out all three with the same SHA-1 as the committed blobs, and `check` passes on them.
   - `ctest`: 63 tests, 63 passed, including `mzml_index_check`. Red: with the old `sliced-mzml.mzML` put back in the build's source tree, `mzml_index_check` fails (`0/101 index offsets correct`). With the file restored, it passes.
3. **Pass.**
   - Up to and including `</mzML>`, each new file is byte-identical to the old one with CRs stripped (`cmp -n`). `git diff --ignore-cr-at-eol --stat` shows changes only in `sliced-mzml.mzML` (102 lines, its index).
   - Full smoke suite (`cucumber` from a copy of `test/smoke-tests`): 135 scenarios (135 passed) and 1027 steps (1027 passed), in 558 s. That's the 132 from Phase 2 plus the 3 new Comet scenarios. The LFQ (`lfq-no-norm`, `lfq-with-norm`) and `pipeline-lfq` goldens pass, unchanged.
4. **Pass.**
   - Green: https://github.com/acquayefrank/crux-toolkit/actions/runs/50512868565. "Unit tests": `100% tests passed, 0 tests failed out of 63`, including `mzml_index_check`. The smoke job's report: `135 scenarios (135 passed)`, including the 3 Comet mzML scenarios.
   - Red: https://github.com/acquayefrank/crux-toolkit/actions/runs/50513378357, on the throwaway fork-only branch `p2a-red-check`, with the stale `sliced-mzml.mzML` put back. "Unit tests" fails (`mzml_index_check`, `0/101 index offsets correct`), and the build job fails at that step. Deviation: the smoke job is skipped once the build job fails, so CI didn't run the Comet scenario on the stale file. It's shown red locally in check 1. The branch was not pushed upstream and was deleted afterwards.
5. **Pass.**
   - The diff against `unit-tests-build-and-run` touches only the listed files:
     - `.gitattributes`;
     - the three mzML files;
     - the deleted `test/unit-tests/test-data/` (three mzML files and its `.gitkeep`);
     - `test/smoke-tests/CMakeLists.txt` and `features/comet.feature`;
     - `test/unit-tests/CMakeLists.txt` and `README.md`;
     - `test/tools/mzml_index.py`;
     - `specs/roadmap.md` (Phase 2a bullet);
     - `triage.md` (row #756);
     - `doc/user/release-notes.html`;
     - this folder.
   - No file under `src/` or `ext/` changes.
   - The roadmap and `triage.md` name both causes. The #756 title is not changed yet: that waits for the user's go-ahead at PR time.
