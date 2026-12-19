# Test mzML files Comet can read — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 2a: "Test mzML files Comet can read" (🟡 #756). Its done-when: "`crux comet` runs on every committed mzML, and `.gitattributes` keeps them byte-exact."

**Why this phase is next:**
- Phases 1, 1a, 1b and 2 are in review (#772, #773, #776, #778).
- The repository's only mzML files are the three below. `crux comet` can't read any of them: it fails with `parseOffset() 4: Syntax error parsing XML` (exit 249). So the Comet path has no mzML test, and the golden harness in Phase 3 can't add one.
- **There are two causes.** Triage (`specs/2026-10-31-triage-open-issues/triage.md`, row #756) blamed only a stale index. It had tested LF on `sliced-mzml.mzML` alone. Rechecked on 2026-12-19:
  - **K562_3 and K562_4:** with the CRs stripped, all 802 and 672 offsets, the `indexListOffset` and the SHA-1 `fileChecksum` are correct. So the files are the original indexed mzML, and git's CRLF conversion broke the index. `crux comet` on K562_4 exits 249 as committed, and exits 0 with 3034 PSM rows in 4 s as LF (`lfq-pipeline-human.fasta`).
  - **`sliced-mzml.mzML`:** its index is stale even as LF. Each offset is one byte further off per spectrum (1/101 correct), and the checksum doesn't match. Triage showed that a recomputed index makes `crux comet` exit 0 with 344 PSM rows (`small-yeast.fasta`).
  - The correction was posted on #756 (issuecomment-7870527756).

**Branch:** `test-mzml-files-comet-can-read`, stacked on `unit-tests-build-and-run` (#778), which is stacked on #776 → #773 → #772 (into `master`). It stacks because its index check runs under the `ctest` that Phase 2 adds, and `test.yml` already runs `ctest` from #778. The PR targets `unit-tests-build-and-run`.

## The files

Three files, each committed twice as byte-identical copies (same MD5). All are stored with CRLF line endings (`git ls-files --eol`: `i/crlf`), and no `.gitattributes` exists:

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

1. **Fix the three files, all as LF.**
   - K562_3 and K562_4: strip the CRs. That restores the original bytes, and their own SHA-1 checksum verifies it. No re-index.
   - `sliced-mzml.mzML`: strip the CRs, then recompute every `<offset>`, the `<indexListOffset>` and the SHA-1 `<fileChecksum>` per the indexedmzML 1.1 schema. Only the part after `</mzML>` changes beyond the line endings.
2. **A committed mzML index tool:** `test/tools/mzml_index.py` (from `test/triage/issue-756/reindex.py`), with two modes:
   - `check FILE...`: exit non-zero if any offset, `indexListOffset` or checksum is wrong, and say which;
   - `reindex IN OUT`: what scope item 1 runs on `sliced-mzml.mzML`. It keeps the input's line endings.
   Standard library only, run with `python3 -I`.
3. **One copy of each file.** Keep `test/smoke-tests/`, which CI reads. Delete `test/unit-tests/test-data/` and:
   - point `test/smoke-tests/CMakeLists.txt` at the smoke-tests copies;
   - remove the unused `test-data` copy and `TEST_DATA_PATH` from `test/unit-tests/CMakeLists.txt`;
   - fix `test/unit-tests/README.md`, which mentions `test-data/`.
4. **`.gitattributes`:** `*.mzML -text` (and `*.mzml`), so git never converts their line endings and invalidates the offsets again.
5. **Tests that keep it fixed:**
   - a ctest (`mzml_index_check`, needs `CRUX_BUILD_TESTS=ON` and Python 3) that runs `mzml_index.py check` on every committed mzML (found by glob, so a new file is covered);
   - a `comet.feature` scenario that runs `crux comet` on each of the three files and checks it exits 0 and writes `comet.txt`.
6. **Correct the record.**
   - The roadmap Phase 2a bullet blames CRLF only. Add that `sliced-mzml.mzML` also had a stale index.
   - The #756 row in `triage.md` says line endings don't matter. Correct it.
   - The #756 title blames CRLF only. Add the stale index to it, with the user's go-ahead at PR time.
7. **Release note** (developer-facing): the test mzML files are restored to LF and `sliced-mzml.mzML` is re-indexed, so Comet reads them, and the duplicate copies are removed.

## Explicitly out of scope

- **Regenerating the files with msconvert.** It's not installed, and it may change more than the index.
- **Making Comet/MSToolkit tolerate a stale index** (falling back to a scan). That's a reader change with its own risks. This phase is about the test data. If it seems worth doing, file it as a separate issue.
- **Golden comparison of Comet output on mzML.** The new scenario checks that Comet runs. Value checks belong to the Phase 3 harness.
- **Other spectrum formats** (`.ms2`, `.mgf`, `.cms2`). They have no index to go stale.
- **Running the index check on every PR** (`main.yml`). That's Phase 5. Here it runs in `test.yml` with the other `ctest` tests.

## Decisions (confirmed with the user before this directory was written)

- **Re-index, drop the duplicates, and correct the CRLF wording** in the roadmap and the issue title. One copy can't drift from the other, and the record should name the real cause.
- **All LF; re-index only `sliced-mzml.mzML`, with the triage helper.** First the user chose to keep CRLF and re-index all three. During step 1, the K562 files turned out to be byte-exact originals once the CRs are stripped, with a matching checksum. So the user changed the decision (2026-12-19): restoring LF puts back the original files, which beats writing a new index for them. The cost is a diff that shows every line changed. `git diff --ignore-cr-at-eol` shows only the `sliced-mzml.mzML` index lines.
- **Validate with a Comet smoke scenario plus an index check**, with the existing LFQ and pipeline goldens unchanged and a fork `test.yml` run.

## Guardrails from mission.md / tech-stack.md

- **Reproduce first.** Before re-indexing, the new Comet scenario and the index check must fail on this branch's base (exit 249 and wrong offsets), then pass after.
- **Invariant 1 (Reproducibility).** Apart from line endings, the spectrum data doesn't change, so the LFQ and pipeline golden outputs must not change. If one does, stop: the readers depended on the old index.
- **Upstream maintainers:** a small, single-purpose PR. The mzML diffs are large because of the line endings. The PR description gives the command that shows they change nothing else.
- **Tech-stack:** Python 3 standard library only for test tooling; cucumber for smoke tests; ctest for build-time checks.
