# Test mzML files Comet can read — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 2a: "Test mzML files Comet can read" (🟡 #756). Its done-when: "`crux comet` runs on every committed mzML, and `.gitattributes` keeps them byte-exact."

**Why this phase is next:**
- Phases 1, 1a, 1b and 2 are in review (#772, #773, #776, #778).
- The repository's only mzML files are the three below. `crux comet` can't read any of them: it fails with `parseOffset() 4: Syntax error parsing XML` (exit 249). So the Comet path has no mzML test, and the golden harness in Phase 3 can't add one.
- **The cause is not what the roadmap and the issue title say.** Triage (`specs/2026-10-31-triage-open-issues/triage.md`, row #756; `test/triage/issue-756/`) found the committed index is stale. Only 5/802 (K562_3), 7/672 (K562_4) and 1/101 (sliced) of the `<offset>` values point at a `<spectrum` tag. Converting to LF doesn't help. Recomputing the index fixes it with CRLF or LF: `crux comet` then exits 0, with 344 PSM rows on `sliced-mzml.mzML` + `small-yeast.fasta`. This was posted on the issue.

**Branch:** `test-mzml-files-comet-can-read`, stacked on `unit-tests-build-and-run` (#778), which is stacked on #776 → #773 → #772 (into `master`). It stacks because its index check runs under the `ctest` that Phase 2 adds, and `test.yml` already runs `ctest` from #778. The PR targets `unit-tests-build-and-run`.

## The files

Three files, each committed twice as byte-identical copies (same MD5). All have CRLF line endings in the index (`git ls-files --eol`: `i/crlf`), and no `.gitattributes` exists:

| File | Size | Copies |
|---|---|---|
| `20100614_Velos1_TaGe_SA_K562_3.mzML` | 11.1 MB | `test/smoke-tests/`, `test/unit-tests/test-data/` |
| `20100614_Velos1_TaGe_SA_K562_4.mzML` | 9.4 MB | same |
| `sliced-mzml.mzML` | 0.9 MB | same |

Who reads them:
- **Smoke tests:** `lfq.feature` (both LFQ scenarios) and `pipeline.feature` (`pipeline-lfq`), compared against `good_results/lfq-*` and `pipeline-lfq-*`. CI's `test.yml` moves `test/smoke-tests/` and runs cucumber there, so it reads the `test/smoke-tests/` copies. A CMake build copies the `test/unit-tests/test-data/` copies into the smoke build directory (`test/smoke-tests/CMakeLists.txt:34-39`).
- **Unit tests:** none. `test/unit-tests/CMakeLists.txt:8-11` copies `test-data/` and defines `TEST_DATA_PATH`, but no test uses either (README line 6).

## Scope

In scope, per roadmap Phase 2a and the decisions below:

1. **Re-index the three files.** Recompute every `<offset>`, the `<indexListOffset>` and the SHA-1 `<fileChecksum>` for the bytes in the file, per the indexedmzML 1.1 schema. Keep the CRLF line endings. Only the index section after `</mzML>` changes; the spectrum data stays byte-identical.
2. **A committed mzML index tool:** `test/tools/mzml_index.py` (from `test/triage/issue-756/reindex.py`), with two modes:
   - `check FILE...`: exit non-zero if any offset, `indexListOffset` or checksum is wrong, and say which;
   - `reindex IN OUT`: what scope item 1 runs.
   Standard library only, run with `python3 -I`.
3. **One copy of each file.** Keep `test/smoke-tests/`, which CI reads. Delete `test/unit-tests/test-data/` and:
   - point `test/smoke-tests/CMakeLists.txt` at the smoke-tests copies;
   - remove the unused `test-data` copy and `TEST_DATA_PATH` from `test/unit-tests/CMakeLists.txt`;
   - fix `test/unit-tests/README.md`, which mentions `test-data/`.
4. **`.gitattributes`:** `*.mzML -text` (and `*.mzml`), so git never converts their line endings and invalidates the offsets again.
5. **Tests that keep it fixed:**
   - a ctest (`mzml_index_check`, needs `CRUX_BUILD_TESTS=ON` and Python 3) that runs `mzml_index.py check` on every committed mzML (found by glob, so a new file is covered);
   - a `comet.feature` scenario that runs `crux comet` on each of the three files and checks it exits 0 and writes `comet.txt`.
6. **Correct the wording.** The roadmap Phase 2a bullet and the #756 title blame CRLF. Change both to say the index was stale, and keep the `.gitattributes` reason.
7. **Release note** (developer-facing): the test mzML files are re-indexed so Comet reads them, and duplicated copies are removed.

## Explicitly out of scope

- **Converting to LF**, or regenerating the files with msconvert. Either would rewrite every line and make the diff unreviewable.
- **Making Comet/MSToolkit tolerate a stale index** (falling back to a scan). That's a reader change with its own risks. This phase is about the test data. If it seems worth doing, file it as a separate issue.
- **Golden comparison of Comet output on mzML.** The new scenario checks that Comet runs. Value checks belong to the Phase 3 harness.
- **Other spectrum formats** (`.ms2`, `.mgf`, `.cms2`). They have no index to go stale.
- **Running the index check on every PR** (`main.yml`). That's Phase 5. Here it runs in `test.yml` with the other `ctest` tests.

## Decisions (confirmed with the user before this directory was written)

- **Re-index, drop the duplicates, and correct the CRLF wording** in the roadmap and the issue title. One copy can't drift from the other, and the record should name the real cause.
- **Re-index with the triage helper and keep CRLF.** msconvert isn't installed, and the helper has already been shown to make `crux comet` work. Keeping CRLF means the diff touches only the index lines, so a reviewer can see the spectra didn't change.
- **Validate with a Comet smoke scenario plus an index check**, with the existing LFQ and pipeline goldens unchanged and a fork `test.yml` run.

## Guardrails from mission.md / tech-stack.md

- **Reproduce first.** Before re-indexing, the new Comet scenario and the index check must fail on this branch's base (exit 249 and wrong offsets), then pass after.
- **Invariant 1 (Reproducibility).** The spectrum data doesn't change, so the LFQ and pipeline golden outputs must not change. If one does, stop: the readers depended on the old index.
- **Upstream maintainers:** a small, single-purpose PR. The re-indexed mzML diffs are large but touch only the index lines. The PR description says so, with the command to check it.
- **Tech-stack:** Python 3 standard library only for test tooling; cucumber for smoke tests; ctest for build-time checks.
