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

## Results

Local checks on Linux, 2027-01-01, and CI as listed below.

| Check | Result |
|---|---|
| 1. Scan by scan | PASS. demo.ms2 and K562, all listed outputs; also mzTab, and Percolator's pepXML through `crux pipeline`. |
| 2. Unknown in every input | PASS for tsv (empty, `nan`, `null`, no column, and `12.3x` as an error), `comet.txt`, `comet.pin` and `comet.pep.xml`. `crux lfq` gives the same quantities for an empty `rt` as for 0. No command-level test covers SQT or mzIdentML input with a missing time. |
| 3. Nothing else changes | PASS. Binaries from before and after, on the same demo, K562 and three Comet inputs: in Percolator's PSM and peptide files, and in tide-search's files on the demo, only retention time cells differ, from 0 or `nan` to empty. |
| 4. The checks can fail | PASS locally: 15 tests in `test_retention_time.py` fail with the binary from before the fix. In CI, the red run below fails on the three platforms that ran. |
| 5. Platforms and docs | Linux: `ctest` 70/70, golden 97 passed and 6 expected failures, smoke 135/135. Other platforms: see CI below. Docs written. |

Two things found on the way:

- **The smoke-test comparator ignored a value that was missing in only one file.** So an expected empty field matched any number. It now reports that, and treats two empty fields as equal when row order is ignored.
- **Eight expected files keep their 0** (six for `assign-confidence`, two pins for `psm-convert`). Their inputs are result files from an older Crux that contain 0, which is read as 0 (see "Known limits").

CI:

- **PR #791, [run 53189588177](https://github.com/crux-toolkit/crux-toolkit/actions/runs/53189588177), e6509ca35:**
  - ubuntu-22.04 and macos-15-intel passed.
  - windows-2022: ctest passed, and 5 tests in `test_retention_time.py` failed. Their helper wrote the edited tsv with CRLF line endings on Windows, and Crux can't read a CRLF tsv. The same 5 fail on Linux if the helper writes CRLF. Fixed in the helper, and confirmed by the next run.
  - macos-15 was cancelled after 15 minutes without getting a runner, so it had no result in this run.
- **PR #791, [run 53193689512](https://github.com/crux-toolkit/crux-toolkit/actions/runs/53193689512), 467509a8e: PASS on all four platforms.** ctest 70/70 on each. Golden tests: 97 passed and 6 expected failures on ubuntu-22.04; 90 passed and 13 expected failures on macos-15, macos-15-intel and windows-2022. No new platform exceptions.
- **Red run, [53189676162](https://github.com/acquayefrank/crux-toolkit/actions/runs/53189676162)** (fork branch `p8-red`, unknown is 0 again): 5 unit tests and the scan-by-scan tests for #752 fail on ubuntu-22.04, windows-2022 and macos-15-intel. macos-15 got no runner here either.
