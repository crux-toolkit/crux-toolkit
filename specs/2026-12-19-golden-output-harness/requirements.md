# Golden-output harness skeleton — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 3: "Golden-output harness skeleton". It asks for a pytest harness and `TOLERANCES.md`, plus a first golden test for `tide-index` + `tide-search` on the existing smoke-test data. Its done-when: "the harness passes locally and fails when a value is deliberately perturbed."

**Why this phase is next:**
- Phases 1 to 2a are in review as a stack: #772 → #773 → #776 → #778 → #779.
- Today, expected outputs are checked only by the Cucumber smoke tests. They compare files line by line, or to N digits, with no written rule for which columns must match exactly. That's tech-stack.md's current-state gap 3, "No tolerance policy".
- Every Stage B fix needs this harness. Those phases fix silent wrong results (#573, #716, #435 and others). Their done-when checks are "values match a reference within tolerance", and Phase 4's invariant checks run inside this harness.

**Branch:** `golden-output-harness`, stacked on `test-mzml-files-comet-can-read` (#779). That puts it on top of #779 → #778 → #776 → #773 → #772 → `master`. The PR targets `test-mzml-files-comet-can-read`. Its `test.yml` step comes after #778's `ctest` step. (It was first cut from `upstream/master` and rebased onto the stack at PR time, at the user's request; see Decisions.)

## Scope

In scope, per roadmap Phase 3 and tech-stack.md §1 "Golden-output oracle":

1. **The harness** under `test/golden/`:
   - Run it with `pytest test/golden --crux=<path-to-crux>`. If `--crux` is missing, it also reads `CRUX`, and fails clearly if neither is set.
   - Python 3 and pytest only. pytest is pinned in `test/golden/requirements.txt`. The comparator uses the standard library.
   - Each test runs Crux in a fresh temporary directory, with inputs given as relative paths so that output paths don't depend on the machine.
2. **The comparator.** It compares a tab-delimited output with its golden file, column by column, using a column-to-class map:
   - **exact:** identifiers, sequences, modification strings, protein IDs, charges, ranks, counts, the `target/decoy` label, and column names and order;
   - **absolute 1e-6 Da:** masses (neutral and m/z). Golden runs set `--mass-precision` high enough to resolve this;
   - **relative 1e-6:** scores (XCorr, Tailor, delta_cn, delta_lcn, b/y fraction);
   - **exact rank order plus relative 1e-6:** q-values and PEPs. This class is defined and self-tested now, though the first test has no such columns;
   - **NaN/Inf:** a failure unless the column's entry in the map allows it.
   Other rules:
   - Rows are matched by the file's own order, which tide-search writes deterministically. The row count must match exactly.
   - A column missing from the map is an error, so every column gets a class on purpose.
   - A failure names the file, row, column, both values and the tolerance.
3. **`test/golden/TOLERANCES.md`**, the written policy from tech-stack.md. It covers:
   - the classes, and the rule for masses read from output written at lower precision;
   - the rule that any looser tolerance needs a written justification for its column;
   - the map for `tide-search` tsv columns, with the reason for each class.
   The harness reads its column map from code, which mirrors this file. A test checks that the two agree.
4. **The first golden test:** `tide-index` + `tide-search` on `test/smoke-tests/demo.ms2` + `small-yeast.fasta`.
   - Fixed parameters: `--seed 1`, `--num-threads 1`, and `--mass-precision` high enough for 1e-6 Da (at least 7; the trial used 8).
   - Golden files: `tide-search.target.txt` and `tide-search.decoy.txt`, committed under `test/golden/expected/tide-search/`.
   - The input files are read from `test/smoke-tests/`, not copied.
5. **`--update-golden`.** It rewrites the golden files from the current binary instead of comparing. It's the only way golden files change, and the PR that uses it must explain the diff (tech-stack.md).
6. **Comparator self-tests** (`test/golden/test_compare.py`). For each class:
   - a value inside the tolerance passes;
   - a value just outside fails;
   - a NaN fails;
   - a row-count or column-order change fails.
   They use small in-memory tables, not Crux.
7. **CI:** a step in the manual `test.yml` that installs the pinned pytest and runs the harness against the built `crux` (Ubuntu 22.04 only).
8. **Docs:** a `test/golden/README.md` (how to run it, add a test, and update golden files) and a release note (developer-facing).

## Explicitly out of scope

- **Other output formats** (pin, pepXML, mzIdentML, SQT), and other commands. Later phases add them, and format equivalence is Phase 4/tech-stack.
- **Invariant checks** (no NaN/Inf across all outputs, target/decoy symmetry, monotone q-values, mass consistency) and `INVARIANTS.md`. That's Phase 4. Only the per-column NaN rule from the tolerance policy is here.
- **Other platforms, and running on PRs** (`main.yml`). That's Phase 5.
- **A ctest wrapper** for the harness. It can come later, once #778 (`CRUX_BUILD_TESTS`) has merged.
- **Porting the Cucumber smoke tests** to pytest (#670), and removing the existing `good_results/`.
- **Changing any Crux output.** If a golden run shows a bug, file it; don't fix it here.

## Decisions (confirmed with the user before this directory was written)

- **First test: target and decoy tsv** from `tide-index` + `tide-search` on `demo.ms2` + `small-yeast.fasta`, with the mass precision raised, a fixed seed and one thread. Other formats wait for later phases.
- **Run with plain pytest** (`pytest test/golden --crux=<path>`), plus a step in the manual `test.yml`. No ctest wrapper for now. The branch was first planned off `master`, unstacked. At PR time the user asked to stack it as usual, so it was rebased onto #779. The golden files were made by the `master` build, and they pass unchanged with the stack's build.
- **Prove the failure case with committed self-tests**, one perturbation per tolerance class, plus one perturbation of a golden file by hand and a fork `test.yml` run.

## Guardrails from mission.md / tech-stack.md

- **Invariant 1 (Reproducibility).** The golden run pins its seed and thread count, and runs twice in a row with byte-identical output. If outputs differ between runs, that's a bug to file, not a tolerance to widen.
- **Invariant 2 (Cross-platform consistency).** These tolerances are what Phase 5 will apply across platforms. Set them from the policy, not from what one Linux run happens to produce.
- **Invariant 4 (No silent invalid values).** NaN/Inf fails unless a column explicitly allows it.
- **Tech-stack §1:** golden files change only through `--update-golden`, and a looser tolerance needs a written justification for its column.
- **Upstream maintainers:** one small, self-contained PR. It adds files under `test/golden/`, one CI step and a release note, and changes no C++.
