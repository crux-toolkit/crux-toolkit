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

## Results

Local checks on Linux, 2027-01-01, and CI as listed below.

| Check | Result |
|---|---|
| 1. Readers | PASS. ms2, MGF, mzXML, mzML in minutes and mzML in seconds give the same times, with `pwiz` and `mstoolkit`. SQT, `comet.pep.xml` and the error for a unit that isn't a time also pass. |
| 2. Writers | PASS. The scan-by-scan check has one unit. Percolator's `retention_time_sec` can be 0.003 s off in `crux pipeline`, because `tide-search` writes minutes with 4 decimals. |
| 3. `crux lfq` | PASS. Identical output for mzML in minutes and in seconds, and for a PSM file in seconds with `--is-rt-seconds T`. |
| 4. Nothing else changes | PASS. Binaries from before and after, on the demo, K562 and three Comet inputs: only retention time cells differ in Percolator's PSM and peptide files, each by a factor of 60. K562 (mzML in minutes) doesn't change at all. `diameter` smoke tests pass with unchanged expected files. |
| 5. The checks can fail | PASS, in CI too (red run below). Locally: with the binary from #791, 7 of the 14 tests in `test_retention_time_units.py` fail, 5 of them by a factor of 60. |
| 6. Platforms and docs | PASS on all four platforms. Linux, locally: `ctest` 71/71, golden 111 passed and 6 expected failures, smoke 135/135. Docs written. |

CI:

- **PR #792, [run 53200803890](https://github.com/crux-toolkit/crux-toolkit/actions/runs/53200803890), 32b471f96: PASS on all four platforms.** ctest 71/71 on each. Golden tests: 111 passed and 6 expected failures on ubuntu-22.04; 104 passed and 13 expected failures on macos-15, macos-15-intel and windows-2022. No new platform exceptions.
- **Red run, [53200828778](https://github.com/acquayefrank/crux-toolkit/actions/runs/53200828778)** (fork branch `p8b-red`, the unit from pwiz is ignored again): fails on all four platforms, 16 tests on ubuntu-22.04 and 13 on each of the others. Among them are ms2, MGF, mzXML and mzML in seconds with `pwiz`, the wrong-unit error and `crux lfq`.

Changes from the plan:

- **The test inputs are written by `rtinputs.py` when the tests run,** not committed as files. There is nothing to keep in step with the script.
- **The fix and its tests are one commit,** without a separate commit of expected failures. The run on the #791 binary shows that the tests fail without the fix.
- **Ten expected files keep their numbers,** because their inputs are result files from an older Crux.

Found on the way, not part of this phase:

- **`crux lfq` results depend on the spectrum file's path.** When two peptides fit the same peak, the order of an `unordered_set`, whose hash includes the path, decides which one gets it. On the K562 file, EGVVECSFVK and EYQELMNVK swap an intensity of 691907 when the file is in another folder. The binary from #791 does it too. The lfq test uses the same path in every run.
