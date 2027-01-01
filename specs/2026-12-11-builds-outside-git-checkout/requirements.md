# Builds outside a git checkout don't crash — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 1b: "Builds outside a git checkout don't crash" (🟠 #755).

**Why this phase is next:**
- Phase 1 (#772) and Phase 1a (#773) are in review.
- Nothing for #755 exists yet: `make-version-header.cmake` still only adds the git hash and date when `${SOURCE_DIR}/.git/HEAD` exists, and `getDateFromCurxVersion()` still cuts the last 10 characters without checking.

**Branch:** `builds-outside-git-checkout`. It is stacked on `smoke-tests-check-exit-codes` (#773), which is stacked on `triage-open-issues` (#772, into `master`). This phase's PR targets `smoke-tests-check-exit-codes`.

## The bug, as triaged

From `test/triage/issue-755/`, on `0f57aa531`:
- A **git worktree** (`.git` is a file) and a **source tarball** (no `.git`) both get `#define CRUX_VERSION "5.0.0"`. A clone gets `"5.0.0-<hash>-<date>"`.
- `getDateFromCurxVersion()` (`src/util/crux-utils.cpp:1583`) calls `version.substr(len - 10, 10)`. On `"5.0.0"` that throws `std::out_of_range` ("basic_string::substr: __pos … > this->size() (which is 5)").
- Its only caller is `SpectrumRecordWriter::convert` (`src/io/SpectrumRecordWriter.cpp:39`). That runs whenever tide-search converts spectra, so tide-search crashes on every non-spectrumrecords input. The date goes only into the `version` field of the spectrumrecords header (`src/app/tide/protobuf/header.proto`), and no code reads it back.

## Scope

In scope, per roadmap Phase 1b plus the decisions below:

1. **A safe date parser.**
   - Replace the body of `getDateFromCurxVersion()` with a pure helper, `dateFromCruxVersion(const std::string& version)`. It returns the trailing `YYYY-MM-DD` when the version ends in one, and an empty string otherwise.
   - `getDateFromCurxVersion()` keeps its name and signature, so no caller changes, and calls the helper with `CRUX_VERSION`.
2. **Worktree builds get the full version.** `make-version-header.cmake` decides whether `SOURCE_DIR` is a git checkout by running `git -C <src> rev-parse --short HEAD`, not by testing `.git/HEAD`. Worktrees then report `5.0.0-<hash>-<date>` like clones. When git is missing or fails, it falls back to the plain version, with no error and no CMake warning spam.
3. **The source tarball stays `5.0.0`** and works through item 1. Its spectrumrecords header gets an empty `version`.
4. **Unit tests** for the helper in `test/unit-tests`, as GoogleTest cases:
   - a dated version;
   - a plain `"5.0.0"`;
   - an empty string;
   - a version whose last 10 characters aren't a date, e.g. `"5.0.0-abcdef1"`;
   - a too-short string.

   They are wired into `ctest` in Phase 2; until then they are built and run by hand for validation.
5. **Release note.** tide-search no longer crashes when Crux is built from a worktree or the source package, and worktree builds now report the commit hash and date.

## Explicitly out of scope

- **Stamping the hash and date into the CPack source tarball.** The user chose the parser-plus-worktree fix; a fully versioned tarball is a provenance improvement for later (invariant 8, Phase 7 territory).
- **Wiring `test/unit-tests` into the root CMake or CI.** That is Phase 2.
- **Changing what the spectrumrecords header holds.** It keeps the date when there is one. Writing the full version string instead would change `.spectrumrecords` output for every build.
- **Renaming the misspelled `getDateFromCurxVersion`.** No issue calls for it (mission: no unrequested refactors).

## Decisions (confirmed with the user before this directory was written)

- **Fix the parser and make worktrees versioned.** The parser fix alone stops the crash. But worktree builds are what parallel phase work uses, and a plain `5.0.0` there loses the provenance invariant 8 asks for. Asking git directly is a small, contained change to one CMake script.
- **The test is a GoogleTest unit test, run by hand until Phase 2 wires `ctest`.** It is the natural home for a pure function. Phase 2 then puts it in CI with no rework. A one-off shell harness would be thrown away.
- **Validation is by local builds** from a `git worktree` and from the CPack source tarball, each running tide-index + tide-search on smoke inputs. Master in the same worktree setup is shown crashing for contrast. These are the two layouts the roadmap names, and about 11 minutes per build with the cached ProteoWizard is affordable.

## Guardrails from mission.md / tech-stack.md

- **Invariant 9 (Fail loudly) and invariant 8 (Provenance).** A version string without a date is valid input and must not throw. Worktree builds should record the commit they came from.
- **Invariant 1 (Reproducibility).** `.spectrumrecords` content is unchanged for builds that have a date. For dateless builds the `version` field is empty; before, there was no output at all.
- **Reproduce first.** `test/triage/issue-755/` is the reproduction. The new unit test fails against the old function body and passes after the fix.
- **Tech-stack, Unit tests:** GoogleTest in `test/unit-tests`, not yet in the root build (Phase 2). This phase adds cases there without wiring them.
