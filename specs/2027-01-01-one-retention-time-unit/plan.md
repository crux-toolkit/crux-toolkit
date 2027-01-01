# One retention-time unit — Plan

Numbered task groups. Each can be its own commit.

## 1. Inputs and failing tests

- Add a script that writes the same few spectra as ms2, MGF, mzXML, mzML in minutes and mzML in seconds, and commit its small outputs under `test/golden`. The retention times are chosen in the script, so the expected values don't come from Crux.
- In `rtcheck.py`, drop `SCALE` and expect minutes everywhere.
- Add the cases from `validation.md`. Mark the failing ones strict xfail for #753, and check that they fail by a factor of 60.

## 2. Readers

- `Spectrum::parsePwizSpecInfo`: use pwiz's `timeInSeconds()` / 60. Stop with an error if the unit isn't a time.
- Check every place that gets a retention time from pwiz without going through `Spectrum`.
- `PepXMLReader`: convert `retention_time_sec` to minutes.
- `SQTReader`: read as minutes, and correct the example in the comment.
- Put the conversions in `util/RetentionTime.h`, with unit tests, and say there that a retention time in Crux is in minutes.

## 3. Writers

- `TideMatchSet`: mzTab `retention_time` in seconds.
- The Percolator patch: `retention_time_sec` = `rt` × 60. The `rt` column stays as it is.
- Remove the xfail markers.

## 4. `crux lfq`

- Check that MS1 and MS2 times, and times from the PSM file, all arrive in minutes.
- Correct the help text of `--is-rt-seconds`, which now says "in seconds or minutes (T) or not (F)".

## 5. Expected outputs

- Update the golden files and smoke-test `good_results` by script: each changed cell must be a retention time, divided by 60 (or multiplied, in mzTab and pepXML). Check the new values against the spectrum file, not only against the old ones.
- Smoke-test inputs made by an older Crux keep their numbers, which are now read as minutes.
- Update `TOLERANCES.md` and `INVARIANTS.md` where they mention the unit.

## 6. Docs

- `txt-format.html`: minutes, for `retention time` and `rt`.
- Release note: commands, input formats, direction and what to do with older results.

## 7. Validation pass

- Run the checks in `validation.md` locally, with at most two `tide-index` runs at a time.
- Ask the user, then run CI on four platforms, plus a red run with the pwiz conversion removed. Record the results.

## 8. PR

- Ask the user, then push upstream and open a PR from `one-retention-time-unit` into `explicit-unknown-retention-time`, stacked on #791.
- The description says that values from ms2, MGF and mzXML input change, and lists the known limits.
- Draft a comment for #753, and ask before posting.
