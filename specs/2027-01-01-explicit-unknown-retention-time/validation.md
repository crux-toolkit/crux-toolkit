# Explicit unknown retention time — Validation

How to know this phase is done and `explicit-unknown-retention-time` can merge into `percolator-feature-symmetry`.

## 1. Retention times are right, scan by scan

`test_retention_time.py` compares each output row with the value read directly from the spectrum file:

- **demo.ms2** (76 of 150 scans have a retention time): every row whose scan has one shows it, within the column's tolerance. Every other row is unknown.
- **K562 mzML** (all rows have one today): every row shows the file's value, and none is unknown.
- This holds for `tide-search` (target and decoy), `assign-confidence`, `make-pin` and `percolator`.
- The check uses the units each reader gives today. It records them, and doesn't judge them (#753).

## 2. Every input format agrees on "unknown"

- `crux percolator` on `comet.txt` and on `comet.pin`: the retention time field is empty on every row, the run exits 0, and the log has the warning.
- `crux percolator` on `comet.pep.xml`: the same known values as before this branch.
- An empty field, `nan`, `null` and a missing column each read as unknown. Other text that isn't a number is an error.
- `crux lfq` reads a Percolator file with empty retention times and takes them from the MS2 scans, as it does for 0 now.

## 3. Nothing else changes

- Percolator scores, q-values and PEPs are identical before and after, for the demo, K562 and Comet inputs.
- The scripted diff of golden and smoke expected files shows changes only in retention time columns, and only on scans with no retention time.
- No `nan` appears in any result file. It appears only in the `rt` column of `.pin` files.

## 4. The checks can fail

- Before the fix, the new tests fail on the current code for #752 and #716 (strict xfail).
- After the fix, putting the default of 0 back turns them red in CI.

## 5. Platforms and docs

- `pr.yml` is green on ubuntu-22.04, macos-15, macos-15-intel and windows-2022: build, `ctest` and golden tests. No new platform exceptions.
- Smoke tests pass locally.
- The file-format page and the release note describe the change.

## Merge criteria

All checks above pass, with results recorded here. If one fails, fix it on the branch and check again. The stack merges bottom-up, so #789 and everything below it merge first. The next phase is then 8b, one retention-time unit across readers (#753).
