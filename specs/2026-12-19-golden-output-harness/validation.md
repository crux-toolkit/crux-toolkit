# Golden-output harness skeleton — Validation

How to know Phase 3 is done and `golden-output-harness` can merge (into `test-mzml-files-comet-can-read` while stacked, then `master`).

## 1. The harness passes locally (roadmap done-when)

- With the master build: `pip install -r test/golden/requirements.txt`, then `pytest test/golden --crux=<crux> -v`. All tests pass: the golden test and the comparator self-tests.
- With no `--crux` and no `CRUX`, the run stops with a clear message, not a traceback from deep inside a test.
- The golden test runs in a temporary directory and leaves nothing in the source tree (`git status` is clean afterwards).

## 2. It fails when a value is perturbed (roadmap done-when)

- **Self-tests:** `test_compare.py` covers every class:
  - exact: a changed sequence or charge fails;
  - `abs_da`: +0.9e-6 Da passes and +1.1e-6 Da fails;
  - `rel`: a relative change of 0.9e-6 passes and 1.1e-6 fails;
  - `qvalue`: a swapped order fails even within the relative tolerance;
  - NaN fails where the column doesn't allow it;
  - a missing row and a reordered column both fail.
- **By hand:** change one XCorr and one peptide mass in a copy of the golden file, beyond the tolerance. The golden test fails, and the message names the row, column, both values and the tolerance. Then change them within the tolerance, and the test passes. Record the messages.
- Changing one parameter, such as dropping `--mass-precision`, makes the golden test fail (the masses are rounded). Record it.

## 3. The golden files are honest (Invariants 1 and 4)

- Running the golden command three times (twice in a row, once in another directory) gives byte-identical target and decoy files.
- The golden files hold no NaN/Inf, no absolute paths, and nothing machine-specific.
- `--update-golden` rewrites the golden files with the same bytes when nothing has changed: running it on a clean tree leaves `git status` clean.
- `TOLERANCES.md` matches the column map (checked by a test), and gives a class and a reason for every `tide-search` tsv column.

## 4. CI runs it

- A fork dispatch of `test.yml` on this branch is green, and the new step shows the pytest summary, with every test passed. Link the run.
- A red run: on a throwaway fork-only branch, perturb one golden value beyond the tolerance. The step fails, and the job fails at that step. Don't push the branch upstream, and delete it afterwards. Link the run.

## 5. Scope

- The diff against the base branch touches only:
  - `test/golden/`;
  - `.github/workflows/test.yml`;
  - `doc/user/release-notes.html`;
  - this spec folder.
- No C++ or CMake file changes, and no existing smoke test changes.

## Merge criteria

All checks above pass together:
- the harness passes locally against the master build;
- every tolerance class fails on a perturbation (self-tests), and the golden test fails on a perturbation by hand;
- the golden outputs are reproducible, and `--update-golden` is a no-op on a clean tree;
- `TOLERANCES.md` and the column map agree;
- the fork `test.yml` run is green, and the red run has been shown;
- the diff is limited to the files above.

If one fails, fix it on the branch and re-check. Don't merge on the promise of a follow-up. Once merged, the next phase is Phase 4 (scientific invariant checks).

## Results (2026-12-19)

Branch at `4023a3577`. Local runs used Linux x86_64, Python 3.13 and pytest 9.0.2 (the pinned version), with the master build `/home/acquayefrank/build/p3/build/src/crux`, which reports `Crux version 5.0.0-b8166f05d-2026-11-22`. That build is a normal clone of `upstream/master`, configured with Release. Locally only, `ext/CMakeLists.txt` points pwiz at a cached tarball; that change is not committed. The golden files were made by this build with `--update-golden`.

Deviation from the spec: the option has to be written `--crux=<path>`. With a space, pytest reads the path as a test path before `conftest.py` has registered the option, and the run fails while collecting. The README, the CI step and the spec all use `--crux=`, or the `CRUX` variable.

1. **Pass.**
   - `pytest test/golden --crux=<crux>`: 18 passed (17 comparator self-tests, plus the golden test). The same run with `CRUX=<crux>` also gives 18 passed.
   - With neither set, the 17 self-tests pass and the golden test errors with `No crux binary: pass --crux <path> or set CRUX.`, without a traceback.
   - `git status` is clean after every run.
2. **Pass.**
   - Self-tests: all classes are covered, as listed in check 2, and all pass.
   - By hand, on line 2 of the target golden file:
     - XCorr `0.04299834` → `0.04299900` and peptide mass `816.43412000` → `816.43412200` fail, with 2 differences: `column 'peptide mass' … (class abs_da: |diff| 2e-06 > tolerance 1e-06)` and `column 'xcorr score' … (class rel: |diff| 6.6e-07 > tolerance 4.3e-08)`;
     - within the tolerance (`0.04299835`, `816.43412090`), the test passes.
   - Dropping `--mass-precision 8` from the search makes the golden test fail with 51 differences, from the rounded masses.
3. **Pass**, with a finding.
   - The golden command, run three times (twice in one directory, once in another), gave byte-identical target and decoy files. The harness's own output is byte-identical to them too.
   - Finding: with `--num-threads 4`, tide-search writes the same rows in a different order. That is why the golden run pins one thread. It touches invariant 1 ("regardless of thread count"). Filed as #780: the order also varies between 4-thread runs.
   - The golden files hold no NaN/Inf and no absolute paths. They have 26 target rows and 26 decoy rows, and `file` is `demo.ms2`.
   - `--update-golden` on a clean tree leaves `git status` clean.
   - `test_tolerances_md_matches_columns_py` passes, so every one of the 25 `tide-search` columns has a class and a reason.
4. **Pass.**
   - Green: https://github.com/acquayefrank/crux-toolkit/actions/runs/50530173800. "Golden-output tests" shows `18 passed` on Ubuntu 22.04, built by CI, so with a different compiler from the one that made the golden files. The smoke job is green too.
   - Red: https://github.com/acquayefrank/crux-toolkit/actions/runs/50530178169, on the throwaway fork-only branch `p3-red-check`, with one golden XCorr changed. The step fails (`class rel: |diff| 6.6e-07 > tolerance 4.3e-08`), and so does the build job. The branch was not pushed upstream and was deleted afterwards.
5. **Pass.**
   - The diff against `upstream/master` touches only:
     - `test/golden/`;
     - `.github/workflows/test.yml`;
     - `doc/user/release-notes.html`;
     - this folder.
   - No C++ or CMake file changes, and no smoke test changes.

### After stacking (2026-12-19)

At the user's request, the branch was rebased from `upstream/master` onto `test-mzml-files-comet-can-read` (#779). The old tip is kept locally as `backup/golden-output-harness-master` (`984624fd1`).
- The rebase hit conflicts in `test.yml` and the release notes. In `test.yml`, the golden steps now come after #778's "Unit tests" step. In the release notes, the Phase 3 note comes first and the stack's notes are kept.
- The golden tests pass unchanged against the stack's build (`Crux version 5.0.0-72fd89e89-2026-12-19`): 18 passed.
- The scope check in item 5 still holds against `test-mzml-files-comet-can-read`: only `test/golden/`, `test.yml`, the release notes and this folder.
- The fork `test.yml` run on the stacked branch is recorded below.
- Fork `test.yml` on the stacked branch (pushed to the fork as `golden-output-harness-stacked`): https://github.com/acquayefrank/crux-toolkit/actions/runs/50549394711. It is green: "Unit tests" shows `100% tests passed, 0 tests failed out of 63`, and "Golden-output tests" shows `18 passed`. The smoke job is green too.
