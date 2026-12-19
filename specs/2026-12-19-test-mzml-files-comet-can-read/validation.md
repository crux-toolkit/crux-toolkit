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
