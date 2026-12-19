# Scientific invariant checks — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 4: "Scientific invariant checks". It asks for generic harness checks:
- no NaN/Inf;
- target/decoy feature symmetry;
- monotone q-values;
- peptide mass = residues + H₂O + mods;
- precursor m/z consistent with spectrum neutral mass;
plus the command-to-invariant applicability matrix (`test/golden/INVARIANTS.md`). Its done-when: "each check runs on every golden output the matrix says it applies to. Any current violations are recorded as expected failures, each linked to its issue."

**Why this phase is next:**
- Phase 3 (#781) added the harness and one golden output, from tide-search. Every Stage B phase states its done-when as one of these invariants. For example, Phase 7 (#573) is done when "the symmetry invariant passes".
- These are mission invariants 3 (target/decoy symmetry), 4 (no silent invalid values) and 5 (explicit units and conventions), turned into checks that run on every golden output. tech-stack.md §1 defines the mass formulas and the applicability matrix.

**Branch:** `scientific-invariant-checks`, stacked on `golden-output-harness` (#781), as usual for this roadmap. The PR targets `golden-output-harness`.

## What the current golden output can and can't check

The only golden output so far is `tide-search.target.txt` and `.decoy.txt` (26 rows each):
- it has no q-values;
- its only features are XCorr, Tailor and the b/y ion counts.
So this phase adds golden outputs that the checks can run on (Decision 1).

Trial runs on the Phase 3 golden search already show:
- **Peptide mass is 1e-5 to 6e-5 Da below full-precision monoisotopic masses** on every PSM, against a tolerance of 1e-6 Da. Crux's residue table and the default `C+57.02146` mod have only 5 decimals (`src/util/mass.cpp`, `src/util/AminoAcidUtil.cpp`: A = 71.03711, C = 103.00919, G = 57.02146). No open issue covers this; earlier issues on mod precision, like #611, are closed.
- **Spectrum neutral mass and precursor m/z agree** within 3e-9 for charge z with `m_proton = 1.007276`.
- **`assign-confidence` and `make-pin` don't accept `--mass-precision`**: the run exits with a FATAL error. They write masses to 4 decimals, so the rounded-output rule of TOLERANCES.md applies (±5e-5, times z when a neutral mass is rebuilt from m/z).
- **`assign-confidence` writes `retention time` as `0.0000`**, though tide-search wrote 275.8. This is #716/#752 territory, not one of the five invariants here. It's recorded in the golden file and in validation.md, and not fixed.

## Scope

In scope, per roadmap Phase 4 and the decisions below:

1. **Two more golden outputs**, chained from the Phase 3 tide-search run in the same test, with fixed parameters:
   - `assign-confidence` on the tide-search target file (default TDC), giving `assign-confidence.target.txt`, which has q-values;
   - `make-pin` on the target and decoy files, giving `make-pin.pin`, the Percolator features with a `Label` column.
   Each gets golden files, a column table in `TOLERANCES.md` and `columns.py`, and exact/abs_da/rel/qvalue classes as in Phase 3.
2. **The five invariant checks**, in `test/golden/invariants.py`. Each check reads one output table and returns its violations. They are standard library only, and every tolerance comes from TOLERANCES.md.
   - **no_nan_inf:** no cell in any column is NaN or Inf, unless TOLERANCES.md allows it for that column.
   - **target_decoy_symmetry**, for files that hold both targets and decoys (`make-pin.pin`, and tide-search target + decoy taken together):
     - both labels have the same columns;
     - every feature is finite for both labels;
     - each feature that has a defined derivation is derived the same way for both labels. Each derivation is listed in INVARIANTS.md, for example:
       - `PepLen` = length of the peptide;
       - `ChargeN` = one-hot charge;
       - `lnNumDSP` = ln(distinct matches/spectrum);
       - `ExpMass` = neutral mass + proton;
       - `dM` and `absdM` from `ExpMass` and `CalcMass`.
       It is checked per row, and violations are reported by label.
   - **monotone_qvalues:** with rows sorted by the score the q-value was computed from (XCorr, best first, for TDC on tide-search), q-values never decrease.
   - **peptide_mass:** `M = Σ residue masses + H₂O + Σ modification deltas`, within 1e-6 Da (TOLERANCES.md, including the rounded-output rule).
     - It uses an independent full-precision monoisotopic table (Unimod/NIST values, with the source cited in the file), not Crux's constants.
     - Mod deltas are read from the row's own modification string (tide-search) or `[..]` notation (pin).
     - Static mods that the output doesn't show come from the run's declared parameters, which the test passes in.
   - **precursor_mz:** `m/z = (S + z · m_proton) / z`, with `m_proton = 1.007276 Da`, within the policy tolerance.
3. **`test/golden/INVARIANTS.md`:** the applicability matrix. Its rows are the golden outputs, and its columns are the five invariants. Each cell says either "applies" or "not applicable", with the reason (for example, no q-value column). It also lists each check's exact definition and the feature derivations. A test checks that the matrix and the code's applicability table agree. A check marked "applies" on an output that lacks the columns it needs fails; it doesn't skip.
4. **Expected failures.** A check that fails today on a golden output is run as `pytest.mark.xfail(strict=True, reason="#<issue>")`. So when the fix lands, the run fails until the marker is removed.
   - Each one is linked to an issue. Filing the new one for the 5-decimal residue masses is in scope, at the user's go-ahead.
   - #573 (lnNumDSP) concerns Percolator's own feature handling, so it may not show in `make-pin` output. If it does, it becomes an xfail with #573.
5. **Self-tests** (`test/golden/test_invariants.py`): each check, on small in-memory tables, passes on a clean table and reports a violation on a broken one. No Crux needed.
6. **Docs:** README (invariants section), TOLERANCES.md (new column tables), and a release note.

## Explicitly out of scope

- **Fixing any violation found**, including the residue-mass precision. That's for its own phase, after the issue is filed.
- **Percolator output and its golden file.** Phase 7 (#573) adds it, and turns the symmetry check on for it.
- **Format equivalence** (tsv vs pepXML vs mzIdentML). It's in tech-stack's matrix but isn't one of this phase's five checks.
- **Other platforms and PR CI** (Phase 5).
- **Statistical symmetry tests** (such as distribution comparisons). On 26 rows they would be noise. Symmetry here means "derived the same way", checked row by row.

## Decisions (confirmed with the user before this directory was written)

- **Add `assign-confidence` and `make-pin` golden outputs**, chained from the existing tide-search run, so monotone q-values and target/decoy symmetry have real inputs. Percolator waits for Phase 7.
- **The peptide-mass check uses full-precision masses at 1e-6 Da.** Today's failure from Crux's 5-decimal residue table becomes a strict expected failure linked to a new issue. Comparing against Crux's own constants would never catch a wrong constant, and looser tolerances would hide the gap.
- **Prove the checks with self-tests plus strict xfail.** Each check has a passing and a violating self-test. Known violations on real outputs are `xfail(strict=True)` with their issue number. Then a fork `test.yml` run, plus one red run.

## Guardrails from mission.md / tech-stack.md

- **Invariants 3, 4 and 5** are what this phase checks. Invariant 1 still holds: the new golden runs pin their parameters and are byte-identical across repeat runs.
- **Tech-stack §1:** tolerances come from TOLERANCES.md. Applicability comes from INVARIANTS.md, and an applicable check never silently reports "not applicable".
- **Reference values are independent:** the residue masses come from Unimod/NIST, not from Crux's source (mission invariant 7, in spirit).
- **Upstream maintainers:** test-only changes, with no C++. New issues are filed with evidence before being cited.
