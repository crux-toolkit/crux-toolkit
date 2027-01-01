# PR CI on all platforms — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 5: "PR CI on all platforms". A PR workflow runs build + `ctest` + golden tests on Ubuntu, macOS (arm64 and x86_64) and Windows. Its done-when: "a PR is red if any platform's outputs differ beyond tolerance."

**Why this phase is next:**
- Phases 1 to 4 are in review as a stack (#772 → … → #783).
- `ctest` (Phase 2) and the golden and invariant tests (Phases 3–4) run only in the manual, Ubuntu-only `test.yml`. On pull requests, the only check is `lint.yml`, the release-notes check.
- `main.yml` builds all four platforms, but only on push to `master`/`develop`. It runs no tests except the Ubuntu smoke suite.
- Mission invariant 2 says Linux, macOS (Intel and Apple Silicon) and Windows must produce identical results within the tolerance policy, and any difference is a bug. tech-stack §4 makes PR CI on these four platforms the gatekeeper. Nothing checks that yet.

**Branch:** `pr-ci-all-platforms`, stacked on `scientific-invariant-checks` (#783). The PR targets `scientific-invariant-checks`.

## Scope

In scope, per roadmap Phase 5 and the decisions below:

1. **A new `.github/workflows/pr.yml`**, triggered on `pull_request`, plus `workflow_dispatch` for manual runs:
   - a matrix over `ubuntu-22.04`, `macos-15` (arm64), `macos-15-intel` and `windows-2022`, with `fail-fast: false`, so one platform's failure doesn't hide another's;
   - configure with `-DCMAKE_BUILD_TYPE=Release -DCRUX_BUILD_TESTS=ON`. Use Ninja on Ubuntu and macOS, and Visual Studio 17 2022 x64 on Windows, with `-DINCLUDE_VENDOR_LIBRARIES=OFF` so there's no Thermo download or DLL registration;
   - build `crux` and the test targets (no packaging), then run `ctest --output-on-failure -C Release`;
   - set up Python, install `test/golden/requirements.txt`, and run `pytest test/golden --crux=<path>`. The path is `build/src/crux` on Ubuntu and macOS, and `build/src/Release/crux.exe` on Windows;
   - on failure, upload the pytest report and the golden run's outputs as an artifact, so a platform difference can be read without rerunning;
   - a concurrency group per PR, so a new push cancels the old run.
2. **Per-platform expected failures.** A golden comparison or invariant check that fails on one platform because of a known bug becomes a strict expected failure **on that platform only**. It is linked to an issue: #416 (macOS) when it fits, or a new issue with evidence, filed at the user's go-ahead. Every other platform must pass.
   - **Golden comparisons:** a per-platform table in `test/golden/PLATFORMS.md`, mirrored in code. A test checks that they agree.
   - **Invariant checks:** the existing matrix gains an optional platform qualifier.
3. **Make the harness work on every platform:**
   - Windows `.exe` paths, and no POSIX-only assumptions;
   - line endings: `expected/** -text` is already set; read outputs in a way that tolerates CRLF;
   - pass the platform to the xfail logic (`sys.platform` plus machine: `linux`, `darwin-arm64`, `darwin-x86_64`, `win32`).
4. **Make the unit tests build on macOS and Windows**, if they don't already (`test/unit-tests/CMakeLists.txt` has per-platform link lists that Phase 2 never exercised). Fix only what's needed to build and run them. A test that genuinely fails on one platform becomes an issue plus a platform-specific skip, citing it.
5. **Docs:** a README section (what PR CI runs, how to read a platform failure, how to mark a known platform difference), `PLATFORMS.md`, and a release note.

## Explicitly out of scope

- **Build caching** (#736). That's Phase 6, so this phase's runs are slow, possibly 30–60 minutes per platform.
- **Changing `main.yml`** or the release packaging, and moving the smoke tests into PR CI. Cucumber stays as it is in main.yml and test.yml.
- **Fixing platform differences.** This phase finds and records them; Stage D phases (#416, #651 and others) fix them.
- **Vendor-library builds on Windows.** Releases still build them in main.yml.
- **Branch protection** (making the check required). That's a maintainer setting, so it's recommended in the PR, not done.

## Decisions (confirmed with the user before this directory was written)

- **Known platform differences are strict expected failures for that platform only**, each linked to an issue (#416 or new). Every other platform must pass, and a new difference turns the PR red. Separate golden files per platform would hide differences that mission invariant 2 calls bugs.
- **A new `pr.yml` with no vendor libraries.** It builds with tests on, then runs ctest and the golden tests, on the four-OS matrix. Windows uses `INCLUDE_VENDOR_LIBRARIES=OFF`. `main.yml` stays as it is for releases.
- **Prove it with PRs inside the fork**, so real `pull_request` events run. One PR is green (or passes with only the recorded xfails) on all four platforms. One perturbs a golden value beyond tolerance and turns red on every platform. A platform-only difference turns only that platform red.

## Guardrails from mission.md / tech-stack.md

- **Invariant 2 (Cross-platform consistency):** one set of golden files and one tolerance policy for every platform. A difference is recorded as a linked bug, never absorbed by a looser tolerance or a per-platform golden file.
- **Tech-stack §4:** the four named runners, plus the existing release-notes check (`lint.yml`), unchanged.
- **Tech-stack §1:** tolerances stay as TOLERANCES.md sets them. A per-column loosening needs a written justification, and this phase isn't expected to add any.
- **Upstream maintainers:** a new workflow file, and test-harness changes only. The release workflow is untouched. Runner time is the cost, and Phase 6 cuts it.
