# Percolator target/decoy feature symmetry — Validation

**Amended 2026-12-20:** the test pipeline is K562 (see Amendments in `requirements.md`), and section 2's q-value check is replaced by feature equality plus scores.

How to know Phase 7 is done and `percolator-feature-symmetry` can merge (into `ci-build-caching` while stacked, then `master`).

## 1. The symmetry invariant passes (roadmap done-when)

- The tightened `target_decoy_symmetry` check on `make-pin.pin` from the two-decoys pipeline is a strict xfail (#573) on the base commit. Show the output.
- After the fix it passes:
  - every decoy row's `lnNumDSP` equals ln(target count) for its spectrum;
  - the targets are unchanged.
- The self-tests in `test_invariants.py` show the check passes a symmetric pin and catches the decoy-count pin.
- The check still passes on the demo pipeline's `make-pin.pin`, and that golden file is unchanged.

## 2. Percolator q-values match a hand-built pin (roadmap done-when)

- `handpin.py` builds the pin from the tsv files only; it imports nothing from Crux.
- ~~`crux percolator --seed 1` on the tide-search files and on the hand-built pin give identical PSM q-values.~~ Replaced:
  - every `make-pin` feature except `ExpMass`, `CalcMass`, `dM` and `absdM` matches the hand-built pin within `TOLERANCES.md`. It was a strict xfail (#573) before the fix, failing only on `lnNumDSP` of `decoy_0_11602_2_1`, and passes after;
  - the mass columns, and the q-value comparison, stay strict xfails for #782;
  - the K562 `percolator.target.psms.txt` golden file records the fixed scores. The pre-fix build fails it on `score`.
- On the issue's own files (`test/triage/issue-573`), `make-pin` now writes lnNumDSP 6.2596 for all 10 PSMs. Run `repro.sh` against the new build.

## 3. Fail loudly

- A decoy PSM whose spectrum has no target PSM makes `make-pin` (and `crux percolator`) exit non-zero. The error names the file, scan and charge. A test covers it.

## 4. Nothing else moves

- All existing golden tests and invariants keep their results:
  - Linux 45 passed + 3 xfailed, plus the new tests;
  - the macOS and Windows expected failures are unchanged.
- tide-search output is byte-identical before and after: diff the demo tide-search golden files.
- The pin column set and order are unchanged.

## 5. All four platforms

- A fork PR runs `pr.yml` on all four platforms: green, or failing only in strict per-platform xfails listed in `PLATFORMS.md` with an issue. #784 is expected on macOS for the two-decoys pipeline.
- A red fork run, with the old per-row count put back in a throwaway commit, fails the symmetry and q-value tests on every platform where they aren't already expected to fail.

## 6. Scope

- The diff touches:
  - `src/app/MakePinApplication.cpp` and/or `src/io/PinWriter.*`, plus the reader glue needed to key decoys by spectrum;
  - `test/golden/`;
  - the release note;
  - this spec folder.
- No change to tide-search output code.

## Merge criteria

All of the following hold together:
- strict xfail before the fix, then a pass after, for both the symmetry check and the hand-built-pin q-value check;
- the issue's files give a single lnNumDSP;
- the missing-target case fails loudly;
- no existing golden output changes;
- all four platforms are green apart from listed xfails.

If one fails, fix it on the branch and re-check. Don't merge on the promise of a follow-up. Once merged, the next phase is Phase 8 (NaN retention times, #716).
