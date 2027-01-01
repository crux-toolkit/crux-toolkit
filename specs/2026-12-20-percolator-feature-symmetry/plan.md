# Percolator target/decoy feature symmetry — Plan

Numbered task groups. Each can be its own commit.

**Amended 2026-12-20:** the "two-decoys pipeline" below is now the K562 pipeline. The hand-pin q-value check is now a strict xfail for #782, and the done-check is feature equality plus scores. See Amendments in `requirements.md`.

## 1. Show the bug in the harness first

- Add the two-decoys pipeline to `test/golden/conftest.py`:
  - tide-index with `--seed 1 --num-decoys-per-target 2` on the demo inputs;
  - tide-search with `--num-threads 1`;
  - make-pin;
  - `crux percolator --seed 1`.
  Reuse `copy_smoke_input` and `run_crux_in`.
- Tighten `target_decoy_symmetry` in `invariants.py`: for pin rows labelled -1, `lnNumDSP` must equal ln(the target-file `distinct matches/spectrum` for the same (file, scan, charge)). Add self-tests in `test_invariants.py`: a symmetric pin passes, and a pin with the decoy's own count fails.
- Add the new outputs to the `INVARIANTS.md` matrix. Mark the new `make-pin` symmetry cell `xfail #573`, and check it fails strictly on the current code.

## 2. Hand-built pin and Percolator comparison

- Add `test/golden/handpin.py`. It reads `tide-search.target.txt` and `.decoy.txt` and writes a pin with the same feature columns `make-pin` writes, derived as in the `INVARIANTS.md` table, with `lnNumDSP` = ln(target count).
- Add a test: run `crux percolator --seed 1` on the hand-built pin, and compare its `percolator.target.psms.txt` q-values with those from `crux percolator` on the tide-search files.
  - Use the `qvalue` tolerance class.
  - It's a strict xfail for #573 until the fix lands.
- Commit the golden outputs for the new pipeline with `--update-golden`, only after the fix (task 3), so they record correct values.

## 3. Fix `make-pin`

- In `MakePinApplication` (or the `PinWriter` path it uses), build a map from (file, scan, charge) to the target's experiment size from the target collection. When writing a decoy PSM, use the mapped value for `lnNumSP`/`lnNumDSP`.
- If a decoy's spectrum is missing from the map, call `carp(CARP_FATAL, …)` with the file, scan and charge.
- Make sure the pepXML, mzIdentML and SQT readers go through the same path. Read the code; no new golden test for those formats.
- Remove the `xfail #573` markers. The demo golden `make-pin.pin` must stay unchanged. The new pipeline's goldens are written now.
- Add a regression test for the error, with a target file that lacks one decoy's spectrum: it gets a non-zero exit and the message.

## 4. Docs

- `INVARIANTS.md`: the new derivation row for decoy `lnNumDSP`, and the new outputs in the matrix.
- `TOLERANCES.md`: column tables for the new golden outputs, if `percolator` output isn't there yet.
- Release note.
- Comment on #573 with the before/after evidence, once the PR exists. Ask the user before posting.

## 5. Validation pass

- Run the checks in `validation.md`:
  - locally;
  - on a fork PR for all four platforms, through `pr.yml` from Phase 5;
  - a red run that shows the strict xfail and the symmetry check catching a reintroduced bug.
- Record the results.

## 6. PR

- Ask the user, then push upstream and open a PR from `percolator-feature-symmetry` into `ci-build-caching`, stacked on #787.
- The description states:
  - the user-visible change to decoy `lnNumDSP`;
  - that tide-search output is unchanged;
  - that it fixes #573.
