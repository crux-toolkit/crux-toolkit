# Explicit unknown retention time — Plan

Numbered task groups. Each can be its own commit.

## 1. Show the bug in the harness first

- Add `test/golden/rtcheck.py`. It reads retention times straight from ms2 (`I RTime`) and mzML (`scan start time`), using only the Python standard library.
- Add `test_retention_time.py`, which joins outputs to those values by scan. Mark the failing cases strict xfail for #752 and #716, and check that they fail for the expected reason.
- Cases: `tide-search`, `assign-confidence`, `make-pin` and `percolator` on the demo and K562 pipelines, and `percolator` on `comet.txt`, `comet.pin` and `comet.pep.xml`.

## 2. Internal representation

- `Spectrum`, `SpectrumZState` and Tide's `Spectrum` start as unknown, with one shared helper to test and to format the value.
- Spectrum readers set a value only when the input has one: MSToolkit (0 means unknown), pwiz, and spectrumrecords (the `rtime` field in `spectrum.proto` is already optional, so leave it unset).
- Go through every use of `getRTime()` and `RTime()`. Two need care: DIAmeter's `SetNormalizedObvRTime()` and its `rt-diff` column, where an unknown value must not spread NaN through the normalization.
- Unit tests for the helper: unknown, a real 0 and a normal value.

## 3. Result readers

- `MatchFileReader`, `PepXMLReader`, `SQTReader` and the mzIdentML reader: a missing or empty value, `nan` or `null` means unknown.
- `crux lfq`: `std::stod` throws on an empty field. Handle that in `CruxLFQApplication.cpp` and `crux-lfq/Utils.cpp`, including an empty last column, which the line splitting may drop.

## 4. Result writers

- `TideMatchSet` (tsv and mzTab), `Match`/`MatchFileWriter`, the pepXML writer and `PinWriter`, as in the table in `requirements.md`.
- Patch Percolator's tab and pepXML output through `ext/patches/percolator`. Check that the `ext/` cache key changes with the patch.
- The warning in `make-pin` and `crux percolator`.
- Remove the xfail markers.

## 5. Expected outputs

- Regenerate the golden files and the affected smoke-test `good_results`. Review the diff by script: the only change allowed is 0 to empty (or `nan` in a pin) in a retention time column, on scans with no retention time.
- Allow `nan` in the pin `rt` column in the `no_nan_inf` check, and update `INVARIANTS.md` and `TOLERANCES.md`.

## 6. Docs

- `doc/user/file-formats/txt-format.html`, and the pin description if there is one: how unknown is written.
- Release note: commands, columns and the change from 0 (or `nan`) to empty.

## 7. Validation pass

- Run the checks in `validation.md` locally, at most two `tide-index` runs at a time on the laptop (about 2.3 GB each).
- Fork PR for all four platforms, plus a red run with the old default of 0 put back. Record the results.

## 8. PR

- Ask the user, then push upstream and open a PR from `explicit-unknown-retention-time` into `percolator-feature-symmetry`, stacked on #789.
- The description states the output change, that it fixes #752 and the rest of #716, and that units (#753) and recovering Comet's values are not included.
- Draft comments for #716 and #752, and ask before posting.
