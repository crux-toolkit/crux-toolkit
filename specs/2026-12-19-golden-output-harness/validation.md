# Golden-output harness skeleton — Validation

How to know Phase 3 is done and `golden-output-harness` can merge into `master`.

## 1. The harness passes locally (roadmap done-when)

- With the master build: `pip install -r test/golden/requirements.txt`, then `pytest test/golden --crux <crux> -v`. All tests pass: the golden test and the comparator self-tests.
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

- The diff against `upstream/master` touches only:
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
