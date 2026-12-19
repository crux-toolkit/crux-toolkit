# Golden-output harness skeleton — Plan

## 1. A master build

- Build `crux` from this branch's base (`upstream/master`, b8166f05d) in a normal git clone. A clone avoids the #755 crash in builds outside a git checkout. This build produces the golden files and the local runs.
- Run the golden command twice, and once more with a different output directory. Record that the outputs are byte-identical (Invariant 1). If they're not, stop and file a bug.
- Choose `--mass-precision`: the smallest value that resolves 1e-6 Da. Check that scores are written with enough digits for relative 1e-6, and add `--precision` if not. Record both choices in `TOLERANCES.md`.

## 2. The comparator and its self-tests

- `test/golden/compare.py` (standard library only):
  - reads two tab-delimited files;
  - checks column names and order, and the row count;
  - compares each cell by its column's class (exact, `abs_da` 1e-6, `rel` 1e-6, `qvalue` = rank order + rel 1e-6), with the NaN/Inf rule;
  - returns a list of differences, each giving the file, row, column, both values and the tolerance.
- `test/golden/columns.py`: the column-to-class map for `tide-search` tsv. A column missing from the map is an error.
- `test/golden/test_compare.py`: for each class, the boundary pass, the just-outside fail and the NaN fail, plus row-count and column-order failures. Run it without Crux.

## 3. TOLERANCES.md

- `test/golden/TOLERANCES.md`, written from tech-stack.md §1:
  - the classes and the rounded-output rule;
  - the justification rule for looser tolerances;
  - the table of `tide-search` tsv columns, with each class and its reason.
- A test in `test_compare.py` parses the table and checks it against `columns.py`.

## 4. The harness and the first golden test

- `test/golden/conftest.py`:
  - the `--crux` option, falling back to the `CRUX` environment variable, with a clear error if neither is set;
  - the `--update-golden` flag;
  - a fixture that runs a Crux command in `tmp_path`, with inputs symlinked or copied in under relative names, and fails the test if the command exits non-zero.
- `test/golden/test_tide_search.py`:
  - `tide-index --seed 1 small-yeast.fasta`, then `tide-search` with the pinned parameters on `demo.ms2`;
  - compare `tide-search.target.txt` and `.decoy.txt` with `test/golden/expected/tide-search/`.
- `test/golden/requirements.txt`: the pinned pytest version.
- Generate the golden files with `--update-golden` from the step-1 build, and commit them, saying in the commit message which binary made them.

## 5. CI and docs

- `.github/workflows/test.yml`: in the build job, after the build, add a step that sets up Python, runs `pip install -r test/golden/requirements.txt`, then `pytest test/golden --crux=<build>/src/crux -v` (`--crux=` with `=`: pytest reads a space-separated value as a test path). The step fails the job if a test fails.
- `test/golden/README.md`: how to run, add a test, update golden files, and where the policy lives.
- `doc/user/release-notes.html`, Minor changes: a new golden-output test harness for developers.

## 6. Validation pass

- Run the checks in `validation.md`:
  - the local runs, the by-hand perturbation and a repeat run;
  - a fork `test.yml` dispatch (`gh workflow run test.yml -R acquayefrank/crux-toolkit --ref golden-output-harness`);
  - one red run, with a perturbed golden value on a throwaway fork branch.
- Fix anything that fails, then record the results in `validation.md`.

## 7. PR

- Push `golden-output-harness` to upstream, and open a PR into `master`. It isn't stacked.
- The description says:
  - this is Phase 3;
  - how to run the harness;
  - the tolerance classes, linking `TOLERANCES.md`;
  - how the golden files were made;
  - the evidence, and the fork runs;
  - the expected small conflicts with #778 (`test.yml`) and the release notes;
  - what is not included: other formats, invariants, platforms, ctest.
