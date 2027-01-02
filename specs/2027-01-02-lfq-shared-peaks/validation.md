# crux lfq: shared peaks — Validation

How to know this phase is done and `lfq-shared-peaks` can merge into `one-retention-time-unit`.

## 1. A shared peak is reported for both peptides (roadmap done-when)

On the hand-made file:

- Default: both peptides have intensity 0 and `MSMSAmbiguousPeakfinding`. The third peptide has the intensity worked out by hand, and `MSMS`.
- `--quantify-ambiguous-peptides T`: both peptides have the full intensity worked out by hand, and `MSMSAmbiguousPeakfinding`. The third peptide doesn't change.
- `crux-lfq-peaks.txt` has one row for the shared peak. It names both peptides, and `PSMs Mapped` is the number of PSMs in the input.

On the K562 file, EGVVECSFVK and EYQELMNVK are both ambiguous.

## 2. The same output every time

On the K562 file, `crux-lfq-mod-pep.txt` and `crux-lfq-peaks.txt` are identical, including the order of the rows and apart from the path they show:

- with the spectrum file in two folders that give different results today;
- with `--num-threads` 1 and 4;
- in repeated runs with 4 threads;
- with the rows of the PSM file reversed;
- with `--normalize T` on two files, for 1 and 4 threads.

## 3. Nothing else changes

- Before and after on the K562 file, `crux-lfq-mod-pep.txt` differs only for peptides that share a peak.
- In `crux-lfq-peaks.txt`, every changed row is explained by a shared peak, by `PSMs Mapped`, or by showing the PSM with the lowest scan number. Peak intensities don't change.
- The scripted diff of the smoke tests' expected files shows only these kinds of change.

## 4. The checks can fail

- The new tests fail with the build of #792.
- After the fix, putting the copy back turns them red in CI.

## 5. Platforms and docs

- `pr.yml` is green on ubuntu-22.04, macos-15, macos-15-intel and windows-2022, with no new platform exceptions.
- `ctest`, the golden tests and the smoke tests pass locally.
- The help text and the release note match the behaviour.

## Merge criteria

All checks above pass, with results recorded here. If one fails, fix it on the branch and check again. The stack merges bottom-up, so #792 and everything below it merge first. The next roadmap phase after this is 9 (#435).

## Results

Local checks on Linux, 2027-01-02. CI on four platforms and the red run are still to do.

| Check | Result |
|---|---|
| 1. Shared peak | PASS. On the hand-made file, all intensities equal the values worked out by hand, with `--quantify-ambiguous-peptides` F and T, and on both sides of the 30% rule. EGVVECSFVK and EYQELMNVK are both ambiguous on the K562 file. |
| 2. Same output every time | PASS. Byte-identical for two folders, 1, 3 and 4 threads, a repeated run with 4 threads and a reversed PSM file. With `--normalize T`, 1 and 4 threads agree, as they already did before. |
| 3. Nothing else changes | PASS, with one more kind of change than listed above: `Num Charge States Observed` in 2 rows, because a merged peak has the charge states found for all its PSMs. On the K562 file, only the two peptides change in `crux-lfq-mod-pep.txt`. |
| 4. The checks can fail | PASS locally: with the build of #792, 13 of the 14 tests in `test_lfq_shared_peaks.py` fail. The one with `--normalize T` passes. With only the merge fixed, the two tests for the `assign-confidence` format fail. |
| 5. Platforms and docs | Linux: `ctest` 72/72, golden 125 passed and 6 expected failures, smoke 135/135 after updating two expected files. Docs written. |

Expected files: only `pipeline-lfq-mod-pep.txt` and `pipeline-lfq-peaks.txt` change. The first has 4 changed peptides in 2 shared peaks (ILNPEEIEK and YGVSGYPTLK share the other one). The second has 76 changed rows out of 657: 74 show the changes listed above, and 2 are the shared peaks. No peak intensity changes. The rows are also in the new fixed order.

Found on the way:

- **`--integrate T` changes more.** Merged peaks cover the scans found for each of their PSMs, so the intensity of 30 of 494 peptides changes on the K562 file. The release note says so.
- **Two forms of one peptide, in the `assign-confidence` format.** M[15.9949]PEPMTIDEK and MPEPM[15.9949]TIDEK share a peak. In the `percolator` format both became ambiguous. In the `assign-confidence` format one still got everything and the other was `NotDetected`, because `crux lfq` compared the sequences without their modifications there. This was listed as out of scope, to be decided by the user, who chose to fix it in this branch. Both formats now agree.
