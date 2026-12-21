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

## Results (2026-12-21)

Local build at eb284b191 and later (Linux, Makefiles). Fork PRs acquayefrank/crux-toolkit#8 (green) and #10 (red), both into `p7-base` = `ci-build-caching`.

**1. Symmetry invariant: PASS.**
- With the pre-fix build, `target_decoy_symmetry` on the K562 `make-pin.pin` fails with one violation: `decoy_0_11602_2_1`, `lnNumDSP` 1.79175949 (ln 6) where ln 7 = 1.94591015 was derived. It was a strict xfail (#573) until the fix.
- With the fix, it passes. The target row is unchanged at 1.94591010.
- `test_invariants.py` self-tests: a decoy that uses the target count passes; a decoy whose spectrum has no target row fails.
- The demo pipeline's `make-pin.pin` golden file and all other demo golden files are unchanged.

**2. Hand-built pin: PASS, with the revised done-check (see Amendments in `requirements.md`).**
- `handpin.py` reads only the tide-search tsv files; it imports nothing from Crux.
- Pre-fix build: `test_make_pin_matches_hand_pin` fails on exactly one cell, `lnNumDSP` of `decoy_0_11602_2_1`. With the fix it passes, on all four platforms.
- `ExpMass`, `CalcMass`, `dM` and `absdM` differ by up to 1e-4 Da (#782): a strict xfail everywhere.
- Percolator q-values on the hand-built pin differ from those on the tide files in 151 PSMs because of those masses: a strict xfail for #782 on Linux and Windows. On macOS (different decoys, #784) they happen to match, so the marker leaves macOS out; noted in `PLATFORMS.md`.
- The K562 `percolator.target.psms.txt` golden file records the fixed scores. The pre-fix build fails it on `score` (730 cells on Linux).
- `test/triage/issue-573/repro.sh` with the new build: lnNumDSP 6.25958157 on all 10 PSMs (5 targets, 5 decoys).

**3. Fail loudly: PASS.**
- A target file missing one decoy's spectrum makes `make-pin` exit non-zero, naming the file, scan and charge. The pre-fix build exits 0.
- Deviation: the error applies only to decoys from input files with no target PSMs (separate decoy files). The first version also stopped on concatenated searches and broke two smoke scenarios (`make-pin.feature:15`, `pipeline.feature:17`, the Comet `--decoy_search 1` pipeline with 98 decoy-only spectra). A new test checks that a concatenated tide-search with decoy-only spectra passes make-pin and keeps each row's own count.

**4. Nothing else moves: PASS.**
- Local golden tests: 58 passed + 6 xfailed (before this phase: 45 + 3; new: 13 tests, 3 of them strict xfails for #782).
- Smoke tests: 135/135 scenarios. `ctest`: 63/63.
- tide-search code is untouched; the demo tide-search golden files are unchanged.
- The pin column set and order are unchanged.

**5. All four platforms: PASS.**
- Green run [50736091810](https://github.com/acquayefrank/crux-toolkit/actions/runs/50736091810) at eff636439: all four jobs succeeded. `ctest` 63/63 everywhere. Golden tests: Linux 58 passed + 6 xfailed; macOS arm64, macOS Intel and Windows 51 + 13.
- The first green run ([50681270470](https://github.com/acquayefrank/crux-toolkit/actions/runs/50681270470)) found:
  - macOS: the K562 golden files differ because the decoys differ (#784). Now strict per-platform xfails.
  - Windows: proteins of a shared peptide are listed in another order (tide-index `std::sort` ties). Filed as #788; the four K562 golden files are strict xfails on `win32`.
  - Windows: the missing-target test wrote its input with CRLF, which Crux can't parse. Fixed in the test.
- Red run [50736113874](https://github.com/acquayefrank/crux-toolkit/actions/runs/50736113874), fix disabled in a throwaway commit (branch `p7-red2`):
  - Linux: 5 failed (symmetry invariant, make-pin and percolator golden files, hand-pin features, missing-target error).
  - macOS arm64, macOS Intel, Windows: 3 failed each (symmetry invariant, hand-pin features, missing-target error). Their golden files are already platform xfails.
  - An earlier red run before the platform xfails ([50681274917](https://github.com/acquayefrank/crux-toolkit/actions/runs/50681274917)) also failed the symmetry check on all four.

**6. Scope: PASS.** The diff touches `src/app/MakePinApplication.{cpp,h}`, `test/golden/`, the release note and this spec folder. No reader or tide-search code changed; the pepXML, mzIdentML and SQT paths all go through the same `MakePinApplication::main` loop.

**Merge criteria:** all met, with the revised done-check for section 2.
