# Explicit unknown retention time — Requirements

**Roadmap source:** `specs/roadmap.md`, Phase 8 — "NaN retention times" (#716) and Phase 8a — "Explicit 'RT unknown' instead of rt = 0" (#752). They are combined into one PR, agreed with the user on 2027-01-01, because they share one cause: Crux has no way to say "retention time unknown". Phase 7 (#573) is done and in review as #789.

**Branch:** `explicit-unknown-retention-time`, cut from `percolator-feature-symmetry` (#789) at 94122560c, stacked like the earlier phases. #716 is closed upstream; #752 is open and unassigned.

## The bug, as it stands today

Checked on 2027-01-01 with the stack merged with `master` e3c9788b7 (Comet 2026.03.1), on `demo.ms2`, where 76 of 150 scans have an `I RTime` line:

| Input to `crux percolator` | Retention time in `percolator.target.psms.txt` |
|---|---|
| `comet.pep.xml` | Real values (fixed on `master` since triage) |
| `comet.txt`, which has no retention time column | `0` on all 118 rows |
| `comet.pin`, which has no `rt` column | `nan` on all 118 rows |

- `tide-search` writes `0.0000` on 17 of 26 target rows. All 17 are scans with no `RTime` in `demo.ms2`; no scan that has one gets a 0. `make-pin` and `assign-confidence` pass the 0 on.
- The 0 comes from the defaults: `Spectrum::retention_time_(0.0)`, `SpectrumZState::rtime_ = 0`, `rtime_(0.0)` in `spectrum_collection.h`, and `retention_time = 0.0` in `PepXMLReader.cpp`.
- The `nan` comes from Percolator: its `PSMDescription` starts at NaN, and Crux always passes `--output-retention-time`.

## Scope

1. **One internal meaning of "unknown".** Spectra start with an unknown retention time, and only a value read from the input replaces it. A `hasRTime()`-style check is the one way to ask.
2. **Writers.**

   | Output | Unknown retention time |
   |---|---|
   | Tab-delimited results (`tide-search`, `assign-confidence`, `psm-convert`, Percolator's target and decoy files) | Empty field |
   | pepXML | `retention_time_sec` left out |
   | mzTab | `null` |
   | `.pin` | `nan` |

3. **Readers.** An empty field, `nan`, `null` and a missing column or attribute all mean unknown, in tsv, pepXML, SQT, mzIdentML, spectrumrecords and `.pin` input, and in `crux lfq`.
4. **A warning** from `make-pin` and `crux percolator` when no PSM in the input has a retention time. For Comet text input, it says that `comet.pep.xml` carries them.
5. **A scan-by-scan check** in `test/golden`, independent of Crux's readers (see `validation.md`).
6. **Docs:** the file-format pages and a release note.

## Explicitly out of scope

- **Recovering Comet's retention times** in `crux pipeline`, for example by looking scans up in the spectrum file. It would be a separate issue; ask the user before filing it.
- **Time units (#753).** That is Phase 8b. Values that are present must not change here.
- **Percolator's scoring.** `rt` is not a scoring feature, and scores must not change.
- **Comet's own output files.** Comet writes them, not Crux.

## Decisions (confirmed with the user before this directory was written)

- **Unknown is an empty field.** It can't be mistaken for a measurement, as 0 and -1 can, and it keeps NaN out of results (invariant 4). `.pin` is the exception: Percolator stops on a blank `rt` ("error reading in feature vector") but accepts `nan`. With `nan` instead of 0 in the pin, the first four columns of the Percolator output are identical.
- **Percolator gets a small patch** in `ext/patches/percolator`, so that it writes an empty field instead of `nan`.
- **Comet text input is marked unknown, with a warning.** This keeps the PR to one cause. Stopping with an error was rejected, because scoring doesn't need retention times and it would break existing `comet.txt` and `comet.pin` workflows.
- **Done means a scan-by-scan check**, not only updated golden files. Golden files show that output hasn't changed, not that it is right.

## Known limits

- **A real retention time of 0.** MSToolkit returns 0 both for "no RTime" and for a true 0, so a 0 from MSToolkit is treated as unknown. pwiz can tell the two apart, so a real 0 is kept there.
- **Files from older Crux versions.** A 0 in them is read as 0, because Crux can't tell what it meant. `crux lfq` keeps treating values ≤ 0 as missing.

## Guardrails from mission.md / tech-stack.md

- **Invariant 4 (no silent invalid values):** unknown is explicit and documented. `nan` is allowed only in the pin `rt` column, and listed in `TOLERANCES.md`.
- **Invariant 6 (format equivalence):** the same search gives the same known or unknown status through tsv and pepXML.
- **Invariant 2 (cross-platform consistency):** the written text must be the same on all four platforms. MSVC and glibc can print NaN differently, so write the literal `nan`.
- **Invariant 9 (fail loudly):** text that isn't a number, empty or one of the unknown markers is still an error.
- **Behaviour changes are announced:** the release note names the commands and columns where 0 becomes empty.
