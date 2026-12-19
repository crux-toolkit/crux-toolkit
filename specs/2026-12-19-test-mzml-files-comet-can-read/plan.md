# Test mzML files Comet can read — Plan

## 1. The index tool

- Add `test/tools/mzml_index.py`, from `test/triage/issue-756/reindex.py`:
  - `check FILE...` reports, for each file:
    - how many `<offset>` values point at their `<spectrum`/`<chromatogram` tag with the right `id`;
    - whether `<indexListOffset>` points at `<indexList`;
    - whether the SHA-1 `<fileChecksum>` matches.
    It exits 1 if anything is wrong.
  - `reindex IN OUT` keeps the file's line endings and rewrites only the part after `</mzML>`.
- Run `check` on the six committed files and record the "before": wrong offsets, exit 1.

## 2. Reproduce the Comet failure

- Add a scenario outline to `test/smoke-tests/features/comet.feature`, "comet reads the committed mzML files". It runs `crux comet` on each of the three files with a small FASTA:
  - `small-yeast.fasta` for `sliced-mzml.mzML`;
  - `lfq-pipeline-human.fasta` for the K562 files.
  It checks `the return value should be 0`.
  Time the K562 runs. If one takes more than about a minute, use a smaller FASTA or a parameter that limits the search, and note it in the scenario.
- Run it on the current files and record the "before": all three exit 249 with the `parseOffset` error.

## 3. Re-index and de-duplicate

- Re-index the three `test/smoke-tests/*.mzML` files in place with `mzml_index.py reindex` (CRLF kept).
- Check:
  - `mzml_index.py check` passes on all three;
  - everything before `</mzML>` is byte-identical to the old file (compare those prefixes with `cmp`).
- Delete `test/unit-tests/test-data/`:
  - `test/smoke-tests/CMakeLists.txt`: copy the mzML files from `test/smoke-tests/`;
  - `test/unit-tests/CMakeLists.txt`: remove the `test-data` copy and `TEST_DATA_PATH`;
  - `test/unit-tests/README.md`: remove the `test-data/` sentence.
- Add `.gitattributes`: `*.mzML -text` and `*.mzml -text`. Check `git ls-files --eol '*.mzML'` shows `attr/-text`.

## 4. The ctest check

- In `test/unit-tests/CMakeLists.txt` (built only with `CRUX_BUILD_TESTS=ON`):
  - `find_package(Python3 COMPONENTS Interpreter)`;
  - if it's found, `add_test(NAME mzml_index_check ...)`. It runs `python3 -I test/tools/mzml_index.py check` on `file(GLOB_RECURSE ... *.mzML)` from the source tree.
- `ctest` now runs 63 tests: 62 from Phase 2, plus this one.

## 5. Wording and docs

- `specs/roadmap.md` Phase 2a: say the committed index was stale, so Comet couldn't parse the files. Say `.gitattributes` keeps the bytes exact because any line-ending change breaks the offsets.
- Retitle #756 to name the stale index. Done with the user's go-ahead, at PR time.
- `doc/user/release-notes.html`, Minor changes: the test mzML files are re-indexed (#756), duplicate copies are removed, and there is a new index check.

## 6. Validation pass

- Run the checks in `validation.md`:
  - a full local build with `CRUX_BUILD_TESTS=ON`, `ctest`, and the full smoke suite;
  - a fork `test.yml` dispatch (`gh workflow run test.yml -R acquayefrank/crux-toolkit --ref test-mzml-files-comet-can-read`);
  - one deliberate red run.
- Fix anything that fails, then record the results in `validation.md`.

## 7. PR

- Push `test-mzml-files-comet-can-read` to upstream. Open a PR into `unit-tests-build-and-run`, stacked on #778.
- The description says:
  - this is Phase 2a and fixes #756;
  - the real cause is a stale index;
  - the mzML diffs touch only the index, with the command to check that;
  - which duplicates were removed;
  - the before/after evidence and the fork CI run;
  - what is not included: LF conversion, reader changes, golden values.
