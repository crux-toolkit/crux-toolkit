# One retention-time unit — Validation

How to know this phase is done and `one-retention-time-unit` can merge into `explicit-unknown-retention-time`.

## 1. Every reader gives minutes (roadmap done-when)

- The same spectra as ms2, MGF, mzXML, mzML in minutes and mzML in seconds give the same retention time for each scan in `tide-search` output, equal to the value set when the files were written, within rounding.
- This holds with `--spectrum-parser pwiz` and `mstoolkit`.
- pepXML input: `crux percolator comet.pep.xml` gives `retention_time_sec` / 60.
- SQT input with an `I RTime` line: `make-pin` gives the same number.
- An mzML retention time with a unit that isn't a time stops the run, and the error names the unit.

## 2. Every writer uses the right unit

- `retention time` and `rt` columns in tsv and pin files: minutes.
- mzTab `retention_time` and Percolator's `retention_time_sec`: seconds.
- The scan-by-scan check passes on the demo and K562 pipelines with one expected unit and no per-format scale.

## 3. `crux lfq` doesn't depend on the unit in the file

- The K562 mzML in minutes, and the same file with its times in seconds, give the same `crux-lfq-mod-pep.txt` and `crux-lfq-peaks.txt`, within rounding of the rewritten times.
- `--is-rt-seconds T` on a PSM file in seconds gives the same result as the default on the same file in minutes.

## 4. Nothing else changes

- Percolator scores, q-values and PEPs are identical before and after, on the demo, K562 and Comet inputs.
- The scripted diff of the expected files shows only retention time cells, each changed by a factor of 60.
- Results from mzML in minutes are unchanged, except in the fields defined in seconds.
- `diameter` output is unchanged.
- Unknown retention times stay unknown (#752): the tests from #791 pass, with only their unit changed.

## 5. The checks can fail

- Before the fix, the new tests fail on the current code by a factor of 60 (strict xfail).
- After the fix, removing the pwiz conversion turns them red in CI.

## 6. Platforms and docs

- `pr.yml` is green on ubuntu-22.04, macos-15, macos-15-intel and windows-2022, with no new platform exceptions.
- `ctest` and the smoke tests pass locally.
- The file-format page, the `--is-rt-seconds` help and the release note state the unit.

## Merge criteria

All checks above pass, with results recorded here. If one fails, fix it on the branch and check again. The stack merges bottom-up, so #791 and everything below it merge first. The next roadmap phase after this is 9 (#435, #453).
