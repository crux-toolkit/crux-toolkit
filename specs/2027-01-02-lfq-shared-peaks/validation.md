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
