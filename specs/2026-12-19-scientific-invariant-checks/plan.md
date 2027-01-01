# Scientific invariant checks — Plan

## 1. New golden outputs

- In `test/golden/test_tide_search.py`, or a new `test_pipeline.py` that reuses the tide-search run, add:
  - `assign-confidence --output-dir ac search-out/tide-search.target.txt`;
  - `make-pin --output-dir pin search-out/tide-search.target.txt search-out/tide-search.decoy.txt`.
  Keep the Phase 3 parameters. These commands don't take `--mass-precision`.
- Add column tables for `assign-confidence.target.txt` and `make-pin.pin` to `columns.py` and `TOLERANCES.md`:
  - `tdc q-value` is `qvalue`;
  - masses are `abs_da`, at 4 decimals, so the rounded-output rule applies;
  - `Label` and `SpecId` are `exact`.
- Generate the golden files with `--update-golden` from the stack build. Run the commands three times to confirm the output is byte-identical.

## 2. The checks and their self-tests

- `test/golden/invariants.py`, with one function per invariant. Each takes `(header, rows)` and any parameters, and returns a list of violation messages. A required column that's missing is itself a violation.
- Monoisotopic residue masses (full precision, source cited), plus H₂O and the proton, as constants in `invariants.py`.
- Parsing of tide-search modification strings (`5_S_57.0215`) and pin peptides (`K.PEPC[57.02]K.Q`), with static mods passed in from the test's declared parameters.
- `test/golden/test_invariants.py`: for each check, a clean table passes and a broken one fails. Cases:
  - an NaN cell;
  - a feature derived differently for decoys;
  - a q-value that decreases;
  - a peptide mass 2e-6 Da off;
  - an m/z that doesn't match its neutral mass.
  Also a missing required column fails.

## 3. INVARIANTS.md and applicability

- `test/golden/INVARIANTS.md`:
  - the check definitions, with formulas and tolerances;
  - the feature derivations used by the symmetry check;
  - the matrix of golden outputs × invariants, with "applies" or "not applicable — reason" in each cell.
- In code, the same matrix drives `test_invariants_on_golden.py`, parametrized over (output, invariant). It runs every check marked "applies" on the output the harness just produced (not the golden file, so the result reflects the current binary).
- Add a test that the markdown matrix and the code matrix agree.

## 4. Run the checks on real output, and file violations

- Run everything on the stack build. For each failing (output, invariant):
  - confirm it's a real violation, not a bug in the check, by checking one row by hand;
  - find an existing issue, or draft a new one with the evidence. The 5-decimal residue masses issue is expected. Ask the user before filing.
  - mark it `xfail(strict=True, reason="#N …")` in the code matrix, and note it in INVARIANTS.md.
- Record findings outside the five checks, such as assign-confidence's `retention time` of 0, in validation.md, citing the existing issue (#716/#752) if one fits.

## 5. Docs

- README: an invariants section (what runs, how to add a check, how to mark a known violation).
- TOLERANCES.md: the new column tables.
- `doc/user/release-notes.html`: a developer-facing note.

## 6. Validation pass

- Run the checks in `validation.md`:
  - locally;
  - a fork `test.yml` dispatch on the stacked branch;
  - one red run that breaks an invariant on purpose (a golden-independent check, such as a temporary self-test that injects a NaN into real output).
- Record the results.

## 7. PR

- Push `scientific-invariant-checks` to upstream, and open a PR into `golden-output-harness`, stacked on #781.
- The description says:
  - this is Phase 4;
  - the matrix;
  - the violations found, with their issues and expected failures;
  - the evidence and the fork runs;
  - what is not included.
