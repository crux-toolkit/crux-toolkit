# CI build caching — Requirements

**Roadmap source:** `specs/roadmap.md`, Phase 6 — "CI build caching" (#736). Phase 5 (PR #786) added `pr.yml`, which builds every dependency in `ext/` from scratch on every PR, on all four platforms. Cold job times were 9 min (Linux), 7 min (macOS arm64), 14 min (macOS Intel) and 24 min (Windows), in run 50590222481. This phase is next because `tech-stack.md` gap 7 names slow CI as a reason people don't run the tests. Phase 5's matrix now makes that cost four times over.

**Branch:** `ci-build-caching`, cut from `pr-ci-all-platforms` (#786), stacked like the earlier phases.

**Issue:** #736 is assigned to CharlesEGrant (not caspilton). It asked for Ninja plus caching. Ninja is already used on Linux and macOS in `main.yml`, `test.yml` and `pr.yml`, so this phase covers caching.

## Scope

1. Cache the `ext/` build outputs in `pr.yml` (all four platforms) and `test.yml` (Ubuntu). The cache key is the dependency pins:
   - a hash of `ext/CMakeLists.txt` (URLs, `GIT_TAG`s, `PERCOLATOR_GIT_VERSION`);
   - `ext/patches/**` and the other `ext/*.cmake` files;
   - the OS/runner image;
   - the build options that change `ext/`: build type, and on Windows `INCLUDE_VENDOR_LIBRARIES`.
2. A CMake option lets a configure reuse an already-built `ext/` tree instead of running the ExternalProject builds. A plain restore isn't enough: ExternalProject decides what to rebuild from timestamps, and a fresh checkout makes every source look new.
3. The cached tree is everything Crux compiles and links against from `ext/`:
   - the `build/ext` install prefix (`include/`, `lib/`, `lib64/`, `bin/`);
   - the parts of `ext/build/src/...` that `src/CMakeLists.txt` and `test/unit-tests/CMakeLists.txt` reach into directly: ProteoWizard headers and `boost_aux`, the Percolator sources and `percolator-build` libraries, and Comet.
4. Measure cold and warm times per platform, and record them in `validation.md`.
5. Document how the cache works and how to force a cold build: README or INSTALL notes, plus a release note.

## Explicitly out of scope

- **`main.yml` (release packages).** It keeps building everything from scratch, so no cached object can ever reach a shipped package. Decided with the user.
- **ccache/sccache for Crux's own sources.** It would help less than the `ext/` cache (ProteoWizard builds with b2 and is most of the time), and it adds moving parts. Possible later.
- **Changing dependency versions or patches.** Pins stay exactly as they are; this phase only keys on them.
- Self-hosted runners, prebuilt dependency packages, or a container image.

## Decisions (confirmed with the user before this directory was written)

- **Workflows: `pr.yml` + `test.yml`.** These are the developer-feedback loops #736 is about. `main.yml` stays uncached, so releases are always built from clean sources.
- **Mechanism: cache the `ext/` install prefix and skip ExternalProject on a hit.** Restoring `build/ext` and relying on ExternalProject timestamps is fragile. ccache can't see ProteoWizard's b2 build. On a hit, a CMake option makes `ext/` a no-op, and Crux uses the restored headers and libraries. On a miss, the normal build runs and its output is saved.
- **Done when:**
  - warm-cache job time is at most half the cold time on each of the 4 platforms;
  - `ctest` and golden-test results are identical warm and cold;
  - changing a pin forces a cold rebuild (shown once).

## Guardrails from mission.md / tech-stack.md

- **Invariant 1 (reproducibility):** a warm-cache build must give the same Crux. The golden outputs must be the same as a cold build's, and so must the pass/xfail counts, per platform.
- **Invariant 2 (cross-platform consistency):** the per-platform expected failures in `test/golden/PLATFORMS.md` (#784, #785) must stay exactly the same with and without the cache. Caching must not hide or create a platform difference.
- **"How we work":** golden and invariant tests gate every PR. Caching only shortens the build before them and never skips a test step.
- **tech-stack "CI: push to master" row:** `main.yml` stays the clean release build.
- **Never cache across trust boundaries:**
  - the key includes the OS;
  - caches written by fork PRs are scoped to that PR by GitHub;
  - nothing is restored by a partial-key fallback that could mix dependency versions.
