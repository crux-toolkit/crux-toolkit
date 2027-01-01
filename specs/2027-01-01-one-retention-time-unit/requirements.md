# One retention-time unit — Requirements

**Roadmap source:** `specs/roadmap.md`, Phase 8b — "One retention-time unit across readers" (#753, open and unassigned). Phases 8 and 8a are done and in review as #791.

**Branch:** `one-retention-time-unit`, cut from `explicit-unknown-retention-time` (#791) at c4f95a00e, stacked like the earlier phases.

## The bug, as it stands today

Readers store the retention time in whatever unit they get, and nothing records which one. Measured on 2027-01-01 with `tide-search`, built from #791:

| Input | `--spectrum-parser pwiz` (default) | `--spectrum-parser mstoolkit` |
|---|---|---|
| `demo.ms2`, scan 35 | 644.6340 (seconds) | 10.7439 (minutes) |
| `small.raw2xml.mzXML`, scan 27 | 15.5503 (seconds) | 0.2592 (minutes) |
| `good3.mgf`, scan 1581 | 2376.8154 (seconds) | 39.6136 (minutes) |
| K562 mzML in minutes, scan 11601 | 81.1584 (minutes) | 81.1584 (minutes) |
| The same mzML with its times rewritten in seconds | 4869.5024 (seconds) | 81.1584 (minutes) |

- **Cause for pwiz:** `Spectrum::parsePwizSpecInfo` takes the number with `valueAs<double>()` and ignores its unit. MSToolkit converts everything to minutes itself.
- **pepXML input:** `retention_time_sec` is stored as is, in seconds.
- **pepXML and mzTab output:** both formats define the field in seconds. Percolator's pepXML and tide-search's mzTab write Crux's number unchanged, so for mzML in minutes they hold minutes.
- **`crux lfq`** works in minutes, but gets seconds from an mzML file that uses seconds.

## Scope

1. **Minutes inside Crux.** Every reader converts to minutes when it reads: pwiz, using the unit in the file; pepXML, from seconds; MSToolkit is already in minutes.
2. **Minutes in tab-delimited and pin output.** Column names stay `retention time` and `rt`.
3. **Seconds where the format says so.** mzTab and Percolator's pepXML output convert from minutes. Percolator's goes through the patch added in #791.
4. **Fail loudly.** A retention time in an mzML file with a unit that is not a time is an error.
5. **One unit in the tests:** `SCALE` goes away from `test/golden/rtcheck.py`, and the check covers every input format (see `validation.md`).
6. **Docs:** the unit in `txt-format.html`, a correct `--is-rt-seconds` help text, and a release note.

## Explicitly out of scope

- **Renaming columns or adding the unit to a header.** It would break scripts that read them by name.
- **Hardklör, Bullseye, Kojak and Comet.** They use their own readers, and Comet's pepXML is already in seconds.
- **`diameter`.** It replaces retention times with scan number / highest scan number, so the unit doesn't reach its output. That must stay so.
- **The MSToolkit crash on `test.mgf`.** `tide-search --spectrum-parser mstoolkit` crashes on that file, before and after #791. It has no retention times, so it is a separate bug. Ask the user before filing it.

## Decisions (confirmed with the user before this directory was written)

- **Minutes.** `crux lfq` and MSToolkit already use minutes, and #753 proposes them. Results from mzML files in minutes don't change. Results from ms2, MGF and mzXML input become 60 times smaller.
- **Keep the column names and document the unit.** Crux can't tell which unit an older result file uses, so it reads tsv and pin files as minutes. `--is-rt-seconds` stays in `crux lfq` for older and outside files.
- **Done means the same scans give the same times in every format**, not only on the ms2 and mzML files already in the repo.

## Made while writing this, for the user to check

- **SQT `I RTime` lines are read as minutes,** as in ms2 files, which use the same line. Today they are stored as is. The example in `SQTReader.cpp` (`644.634`) is in seconds, but it is only a comment: no SQT file in the repo has this line, and Crux doesn't write it.

## Known limits

- **Older Crux results from ms2, MGF or mzXML input** hold seconds and will be read as minutes. Only `crux lfq` has an option for that. The release note says to rerun the search.
- **Older `.spectrumrecords` files** have the same problem, because they don't record the unit.

## Guardrails from mission.md / tech-stack.md

- **Invariant 5 (explicit units):** the reason for this phase. The unit is in the docs for every column.
- **Invariant 6 (format equivalence):** the same search read as tsv and as pepXML gives the same retention times.
- **Invariant 9 (fail loudly):** no guessing when the unit isn't a time.
- **Behaviour changes are announced:** the release note names the commands, the input formats and the direction (60 times smaller).
- **Scoring doesn't change:** retention time is not a Percolator feature, so scores, q-values and PEPs must be identical.
