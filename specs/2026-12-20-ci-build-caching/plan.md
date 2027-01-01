# CI build caching — Plan

Numbered task groups. Each can be its own commit.

## 1. Measure the cold baseline

- From the Phase 5 green run (50590222481) and a fresh `pr.yml` run on this branch, record per platform:
  - total job time;
  - time in the Build step;
  - how much of the build is `ext/` (from the build log timestamps).
- Do the same for `test.yml` on the fork.

## 2. Let CMake reuse a prebuilt `ext/`

- Add a cache variable, for example `CRUX_PREBUILT_EXT=ON`, read in the top-level `CMakeLists.txt` or `ext/CMakeLists.txt`.
  - When it is set and the expected outputs exist, skip the `ExternalProject_Add` targets, and keep the dependency edges that `src/` relies on as no-op targets.
  - If the option is set but an expected output is missing, fail loudly at configure time (invariant 9). Don't silently do a partial rebuild.
- Default `OFF`, so local and release builds don't change.
- Check locally on Linux:
  - a normal build;
  - copy out the `ext/` tree;
  - a fresh build dir with the tree restored and the option on;
  - the result: `crux` links, `ctest` passes, and the golden tests give identical results.

## 3. Define what is cached and the key

- Paths: the `build/ext` prefix plus the `ext/build/src/...` subtrees that `src/` and `test/unit-tests/` reference: ProteoWizard headers and `boost_aux`, the Percolator sources and build libraries, and Comet. Leave out downloads, object files and source tarballs where possible, to keep the cache small.
- Key: `ext-v1-${{ runner.os }}-${{ matrix.os }}-<build type>-<vendor flag>-${{ hashFiles('ext/**') }}`.
  - No `restore-keys` prefix fallback: a near-miss must not restore a different dependency set.
  - The `v1` prefix lets us invalidate the cache by hand.
- Check that the cache size per platform is within GitHub's limits (10 GB per repo).

## 4. Wire it into `pr.yml` and `test.yml`

- `actions/cache/restore` before Configure. Pass `-DCRUX_PREBUILT_EXT=ON` only on an exact hit.
- `actions/cache/save` after a successful build on a miss. Save only from runs on the base repo's branches or PRs, as GitHub's cache scoping allows.
- Windows: the prebuilt tree has to work with the MSBuild multi-config layout (`Release`). Keep the MSFileReader registration, which is still needed to compile MSToolkit headers on a hit.
- Leave `main.yml` untouched.

## 5. Docs

- A README or INSTALL note on the cache: what's in it, the key, how to force a cold build (bump `v1` or edit `ext/`), and that release builds never use it.
- Release note in `doc/user/release-notes.html`.
- Update the `tech-stack.md` "CI: PR" row only if its facts change. Otherwise leave the specs alone.

## 6. Validation pass

- Run the checks in `validation.md` on fork PRs:
  - a cold run;
  - a warm run on the same key;
  - a run with a pin touched (a comment change in `ext/CMakeLists.txt`) that must go cold.
- Record times and results. Delete the throwaway fork branches and close the fork PRs.

## 7. PR

- Ask the user, then push upstream and open a PR from `ci-build-caching` into `pr-ci-all-platforms`, stacked on #786.
- The description states:
  - what is cached and what isn't;
  - that `main.yml` and ccache are out of scope;
  - the cold/warm table.
