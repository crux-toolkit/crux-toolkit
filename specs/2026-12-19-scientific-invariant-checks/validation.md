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

## Results (2026-12-19)

Branch at `03e37795a`. Linux x86_64, Python 3.13, pytest 9.0.2. `crux` is the stack's build, `Crux version 5.0.0-72fd89e89-2026-12-19`, which also made the new golden files. Its tide-search golden files are unchanged from Phase 3.

Findings that changed the plan while building:
- **The two new commands don't accept `--mass-precision`.** `assign-confidence` and `make-pin` reject it, so they write masses with 4 decimals, and the rounded-output rule applies to them.
- **assign-confidence computes q-values from `tailor score`, not XCorr.** Its log says "Automatically detected score type: tailor score". Sorted by XCorr, its q-values are not monotone (7 violations). Sorted by tailor score, they are (0). `monotone_qvalues` uses tailor score, and INVARIANTS.md says why.
- **make-pin's masses are computed in single precision.** `CalcMass` and `ExpMass` differ from tide-search's values + proton by up to about 1.2e-4 Da, for targets and decoys alike. A symmetry check at 1e-6 Da flagged 49 rows. So the symmetry check compares mass features at 1e-3 Da, which is enough to catch a wrong formula. Mass precision belongs to `peptide_mass`, which catches it (#782). INVARIANTS.md documents both.
- **precursor_mz on rounded output** adds both values' rounding (m/z's half unit, plus the neutral mass's half unit / z), instead of taking the larger one. Taking the larger one wrongly failed one charge-1 assign-confidence row: diff 7.65e-5, against a correct allowance of 1e-4.
- **Issue #782**, filed with the user's go-ahead: "Peptide masses are 1e-5 to 1.5e-4 Da off full-precision monoisotopic values". It names three likely causes: the 5-decimal residue table, tide-search's `peptide mass` quantized to 1e-5 Da, and make-pin's single-precision `CalcMass`.

1. **Pass.**
   - INVARIANTS.md has 3 outputs × 5 invariants, with every cell `applies`, `xfail #782` or `n/a: reason`.
   - pytest runs 11 `test_invariant` cases: 8 `applies` and 3 `xfail`, and nothing for the 4 `n/a` cells.
   - `test_invariants_md_matches_matrix` passes.
   - A missing column fails, as `test_pin_symmetry_missing_column_fails` shows.
2. **Pass.**
   - `43 passed, 3 xfailed`. The 3 xfails are `peptide_mass` on tide-search, assign-confidence and make-pin, each citing #782.
   - Strictness, shown both ways:
     - with the marker removed from tide-search `peptide_mass`, that case fails (`1 failed, 8 passed, 2 xfailed`);
     - with an `applies` cell (tide-search `precursor_mz`) marked xfail, the run fails with `[XPASS(strict)]`.
3. **Pass.**
   - Self-tests: 14 in `test_invariants.py`, covering every check passing and failing, ties, direction, rounding, unknown residues, missing columns and the matrix agreement.
   - Residue masses by hand (NIST compositions): T 101.04767847, L 113.08406398, E 129.04259309, N 114.04292744, V 99.06841391, K 128.09496302, C 103.00918496, H₂O 18.01056468.
     - TLENNVK: reference 816.43413203, reported 816.43412000 (−1.20e-5).
     - LAVCGIAAICQK with 2 × C+57.02146: reference 1302.67880605, reported 1302.67876000 (−4.60e-5).
     These match the checker's values.
   - Symmetry by hand, for `target_0_120_2_1` and `decoy_0_120_2_1`: in both, XCorr equals tide's `xcorr score`, PepLen = 7, lnNumDSP = ln 1 = 0, ExpMass 817.4099 ≈ 817.40992, and dM −0.01574043 ≈ (ExpMass − CalcMass)/2 = −0.015750. `distinct matches/spectrum` is 1, 2 or 3 across the rows, so `lnNumDSP` is checked on non-zero values too.
4. **Pass.**
   - Three `--update-golden` runs in a row, each in a fresh temporary directory, leave `git status` clean.
   - The golden files have no absolute paths. The assign-confidence golden file has 13 rows, and the pin has 26 targets and 26 decoys.
   - The TOLERANCES.md/columns.py test passes, covering the two new tables.
5. **Pass.**
   - Green: https://github.com/acquayefrank/crux-toolkit/actions/runs/50555562352. ctest: `100% tests passed, 0 tests failed out of 63`. Golden step: `43 passed, 3 xfailed`. The smoke job is green.
   - Red: https://github.com/acquayefrank/crux-toolkit/actions/runs/50555567224, on the throwaway fork-only branch `p4-red-check`, with the xfail removed from tide-search `peptide_mass`. The step fails with `peptide_mass on tide-search tsv: 52 violation(s)`, plus the matrix-agreement test, and the build job fails at that step. The branch was not pushed upstream and was deleted afterwards.
6. **Pass.**
   - The diff against `golden-output-harness` touches only `test/golden/`, `doc/user/release-notes.html` and this folder.
   - No C++, CMake or workflow changes.
