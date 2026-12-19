# Scientific invariant checks — Validation

How to know Phase 4 is done and `scientific-invariant-checks` can merge (into `golden-output-harness` while stacked, then `master`).

## 1. Each check runs on every output the matrix says it applies to (roadmap done-when)

- `INVARIANTS.md` has a row for each golden output (tide-search target and decoy, assign-confidence target, make-pin pin) and a column for each of the five invariants. Every cell says "applies" or "not applicable", with a reason.
- `pytest test/golden --crux=<crux> -v` shows one test per (output, invariant) cell marked "applies", and no others.
- A test confirms that the markdown matrix equals the code matrix.
- If an applicable check is given an output without its required columns, it fails, and doesn't skip (shown by a self-test).

## 2. Current violations are expected failures linked to issues (roadmap done-when)

- Every (output, invariant) that fails on the stack build is `xfail(strict=True)`, with an issue number in its reason, and is listed in INVARIANTS.md.
- Each issue exists and holds the evidence. Expected: a new issue for the 5-decimal residue masses (peptide_mass on tide-search, and on whatever else it shows in).
- Strictness is shown by removing one xfail marker, which makes the run fail, and by an xfail'd check that passes, which also fails the run. Record both.
- Every other cell passes. In the pytest summary, the xfail count equals the number of listed violations.

## 3. The checks themselves are right

- Self-tests: each of the five checks passes on a clean table and reports a broken one, and a missing column fails (see plan §2).
- Peptide mass is checked by hand for one PSM with a static C mod and one without. The residue table and the computed values are written into validation.md.
- The symmetry derivations are checked by hand on one target row and one decoy row of `make-pin.pin`.

## 4. Golden outputs are honest (Invariants 1 and 4)

- The new golden files (assign-confidence and make-pin) are byte-identical across three runs. They have no absolute paths, and `--update-golden` changes nothing on a clean tree.
- `TOLERANCES.md` and `columns.py` agree for every table (the existing test).

## 5. CI runs it

- A fork `test.yml` dispatch on the stacked branch is green: ctest passes, and the golden step shows passed and xfailed counts that match check 2. Link the run.
- A red run on a throwaway fork-only branch: one invariant broken on purpose, so the step fails. Don't push the branch upstream, and delete it afterwards. Link the run.

## 6. Scope

- The diff against `golden-output-harness` touches only:
  - `test/golden/`;
  - `doc/user/release-notes.html`;
  - this spec folder.
- No C++, CMake or workflow changes. The existing `test.yml` step already runs `pytest test/golden`.

## Merge criteria

All checks above pass together:
- every applicable (output, invariant) runs;
- current violations are strict expected failures, each with a filed issue;
- the checks are proven by self-tests and hand calculation;
- the golden outputs are reproducible;
- the fork run is green, and the red run has been shown;
- the diff is limited to the files above.

If one fails, fix it on the branch and re-check. Don't merge on the promise of a follow-up. Once merged, the next phase is Phase 5 (PR CI on all platforms).
