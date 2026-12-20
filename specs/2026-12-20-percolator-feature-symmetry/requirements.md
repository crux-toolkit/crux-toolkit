# Percolator target/decoy feature symmetry — Requirements

**Roadmap source:** `specs/roadmap.md`, Phase 7 — "Percolator target/decoy feature asymmetry" (#573). This is the first phase of Stage B (silent wrong results). Stage A is in place on the PR stack: build, golden harness, invariant checks, PR CI on four platforms (#786) and caching (#787). Triage confirmed #573 at 0f57aa531, with the issue's own files: lnNumDSP is 6.2596 on all 5 targets and 6.2383 on all 5 decoys.

**Branch:** `percolator-feature-symmetry`, cut from `ci-build-caching` (#787), stacked like the earlier phases. #573 is assigned to wsnoble (not caspilton).

## The bug, as it stands today

- `tide-search` with separate target and decoy files writes its own candidate count in each file's `distinct matches/spectrum` (`TideMatchSet.cpp`): `CandPeptidesTarget_` for targets, `CandPeptidesDecoy_` for decoys.
- `make-pin`, and so `crux percolator`, turns each row's own count into `lnNumDSP` (`PinWriter.cpp`, `match->getLnExperimentSize()`).
- When the two counts differ, the feature differs by label. Percolator can then partly learn the label from a feature, which breaks FDR control (invariant 3).
- They differ in real searches:
  - with `tide-index --num-decoys-per-target 2` on the golden demo inputs (`demo.ms2`, `small-yeast.fasta`), all 23 spectra have a decoy count twice the target count;
  - the issue's files (an older tide-search) have 523 against 512.
- With one decoy per target the counts happen to be equal, which is why the Phase 4 symmetry check passed. That check derives each pin row from its own tsv row, so it can't see this bug.

## Scope

1. **`make-pin` gives each decoy PSM the `lnNumDSP` (or `lnNumSP`) of its spectrum's target count.** The spectrum is identified by (file, scan, charge). Targets keep their own count. `crux percolator` goes through `make-pin`, so it's fixed too.
2. **If a decoy PSM's spectrum has no target PSM to take the count from, `make-pin` stops** with an error naming the spectrum (invariant 9). Before the fix, it silently used the decoy count.
3. **Tighter `target_decoy_symmetry` invariant** for `make-pin.pin`: a decoy's `lnNumDSP` must equal ln(the target `distinct matches/spectrum` of the same spectrum). Update `INVARIANTS.md` and its derivation table to match.
4. **New golden-test case** where the counts really differ. This was the tide pipeline with `--num-decoys-per-target 2` on the demo inputs; it is now the K562 search (see Amendments). It adds golden outputs for `make-pin` and `percolator`.
5. **A hand-built pin and a Percolator comparison:**
   - a Python script in `test/golden` builds the pin straight from the tide-search tsv files, independent of Crux, with `lnNumDSP` from the target count;
   - `crux percolator` on the tide-search files and `crux percolator` on the hand-built pin give the same PSM q-values.
6. **A release note** stating the user-visible change: decoy `lnNumDSP` in `make-pin` and `crux percolator` output, when target and decoy candidate counts differ.

## Explicitly out of scope

- **`tide-search` output.** The decoy tsv keeps reporting the decoy candidate count, so no existing column changes meaning (decided with the user).
- **Concatenated search (`--concat T`).** Both labels already get the same combined count.
- **Other Percolator features.** This phase fixes `lnNumDSP`/`lnNumSP` only. Any other asymmetry found by the tighter check gets its own issue.
- **Standalone Percolator's own pin reading.** It uses features as given. `crux percolator` vs standalone Percolator (invariant 7) is a later phase.
- **The other `make-pin` input formats** (pepXML, mzIdentML, SQT) are fixed by the same code path, but only the tsv path gets a golden test here.

## Decisions (confirmed with the user before this directory was written)

- **Fix in `make-pin` only.** That is where the asymmetric feature is made. Changing tide-search's decoy column would change the meaning of an existing output for every user and script that reads it.
- **Missing target count: fail loudly. Test data: a real search.**
  - A guessed count would quietly bring back the asymmetry; invariant 9 says stop.
  - The test input is a real tide-search where counts differ (`--num-decoys-per-target 2`, demo inputs), not edited files.
  - The issue's sample files stay as the triage repro.
- **Done when:**
  - the tightened symmetry invariant is a strict xfail before the fix, and passes after it;
  - `crux percolator` on the tide files and on a hand-built pin give identical q-values (the `qvalue` tolerance class: same rank order, relative 1e-6).

## Amendments during implementation (2026-12-20)

Two findings changed the test data and the done-check. The user chose the revised done-check.

- **Test data: the K562 search, not two decoys per target.**
  - With `--num-decoys-per-target 2`, `make-pin` writes duplicate `SpecId`s: there are 2 decoy rows per spectrum and the decoy index isn't in the id. That's a separate problem, so it can't serve as test data here.
  - The K562 search instead uses the existing smoke inputs `20100614_Velos1_TaGe_SA_K562_3.mzML` and `lfq-pipeline-human.fasta`, with `--top-match 1` and one decoy per target.
  - tide-index can't make decoys for 17 low-complexity human peptides. So scan 11602 (charge 2) has 7 target candidates and 6 decoy candidates: a real search, unedited, where the counts differ.
  - The pipeline runs in about 30 s.
- **Done-check: feature equality plus scores.** Percolator on the hand-built pin can't match Percolator on the tide files yet.
  - `make-pin` handles masses in single precision (#782): `ExpMass`/`CalcMass` are 1e-4 off on many rows, and `dM`/`absdM` by up to ~3e-5.
  - Percolator is sensitive enough that this alone changes 151 q-values.
  - With only the decoy `lnNumDSP` corrected in `make-pin`'s own pin, the q-values are identical to the fixed build's.
  - So the check is now:
    - every `make-pin` feature but the four mass columns equals the hand-built pin within `TOLERANCES.md`: strict xfail #573 before the fix, then a pass;
    - the mass columns and the hand-pin Percolator q-values are strict xfails for #782;
    - a K562 Percolator golden file records the fixed scores, which move at the 1e-5 level when the bug is put back.
- **Concatenated searches are left alone.**
  - The fix applies only to decoys read from input files that hold no target PSMs, i.e. separate decoy files.
  - In a concatenated search (e.g. `crux pipeline --search-engine comet --decoy_search 1`), one count covers both labels. There, a spectrum can legitimately have only decoys among its top matches: 98 in the pipeline smoke test.
  - Failing on those broke two smoke scenarios, so the error applies only to separate decoy files. A test covers decoy-only spectra in a concatenated tide-search.

## Guardrails from mission.md / tech-stack.md

- **Invariant 3 (target/decoy symmetry):** the reason for this phase. The fix must not add any other label-dependent path.
- **Invariant 9 (fail loudly):** a decoy PSM with no target count stops `make-pin`; no fallback.
- **Invariant 1 (reproducibility):** Percolator runs in the tests use a fixed `--seed`.
- **Invariant 2:** the new tests run on all four PR CI platforms.
  - A known platform difference, for example #784 (macOS decoys) or #785 (row order), is a strict per-platform xfail in `PLATFORMS.md`, never a per-platform golden file.
  - The tide pipeline with two decoys per target will hit #784 on macOS.
- **tech-stack tolerance policy:** pin features are compared by `TOLERANCES.md` classes, and q-values by the `qvalue` class.
- **Existing golden outputs:** the demo `make-pin.pin` doesn't change, because its counts are equal. If it changes, that's a bug in the fix.
