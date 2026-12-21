# Golden-output tests

These pytest tests run Crux commands on small committed inputs and compare
each output with a committed **golden file**, one cell at a time. Each
column has a tolerance class, such as exact, 1e-6 Da or a relative 1e-6.
The policy is in [`TOLERANCES.md`](TOLERANCES.md).

## Run

Needs Python 3 and the pinned pytest:

```sh
pip install -r test/golden/requirements.txt
pytest test/golden --crux=<build>/src/crux -v
```

Write it as `--crux=<path>`, with `=`. pytest reads `--crux <path>` (with a
space) as a test path. Or set `CRUX=<path>` instead.

`test_compare.py` checks the comparator itself, and doesn't need Crux.
Each golden test runs in its own temporary directory and leaves nothing in
the source tree.

## Pipelines

- **Demo** (`test_tide_search.py`): tide-index and tide-search on
  `demo.ms2` and `small-yeast.fasta`, then assign-confidence and make-pin.
- **K562** (`test_percolator_symmetry.py`): the same search on
  `20100614_Velos1_TaGe_SA_K562_3.mzML` and `lfq-pipeline-human.fasta`,
  then make-pin and crux percolator. One spectrum there has fewer decoy
  than target candidates, which exposed #573. `handpin.py` builds the pin
  from the tide-search files without Crux, and the tests compare it with
  make-pin's pin, feature by feature, and compare Percolator's q-values on
  both.

## Scientific invariants

The run also checks scientific invariants on each output it produces:
- no NaN/Inf;
- target/decoy symmetry;
- monotone q-values;
- peptide mass;
- precursor m/z.

[`INVARIANTS.md`](INVARIANTS.md) defines each check and has a matrix of
which checks apply to which output. The checks are in `invariants.py`, and
`test_invariants.py` tests the checks themselves.

A check that fails today because of a known bug is a strict expected
failure, `xfail #N` in the matrix. When the bug is fixed, the run fails
until the marker is removed from both `INVARIANTS.md` and `MATRIX` in
`test_invariants_on_golden.py`. To add an output, add its row to both
places and wire its checks in `run_check()`.

## PR CI

Every pull request runs these tests on four platforms, after building Crux
and running `ctest`: Linux, macOS on Apple silicon and Intel, and Windows
(`.github/workflows/pr.yml`). Every platform uses the same golden files and
tolerances.

A test that fails on one platform because of a known bug is a strict
expected failure on that platform only. [`PLATFORMS.md`](PLATFORMS.md)
lists them, and `PLATFORM_XFAIL` in `conftest.py` must match it
(`test_platforms.py` checks this). To see a platform's expected failures
from another machine, set `CRUX_GOLDEN_PLATFORM` (for example
`darwin-arm64`). When a test fails, the job uploads its outputs as
`test-outputs-<os>`.

To save time, the jobs cache the built `ext/` dependencies. The cache is
keyed on everything under `ext/`, the runner image, the build type and the
Windows vendor setting, and a hit configures with `-DCRUX_PREBUILT_EXT=ON`
(see `INSTALL`). Any change under `ext/` rebuilds from scratch, and so does
bumping `EXT_CACHE_VERSION` in `pr.yml`. The tests themselves always run.

## Update golden files

```sh
pytest test/golden --crux=<build>/src/crux --update-golden
```

This rewrites the files under `expected/` with the current output. It's
the only way golden files change. The PR that changes them must explain
every difference.

## Add a test

1. Write `test_<command>.py`. Use these fixtures from `conftest.py`:
   - `smoke_input` copies inputs from `test/smoke-tests` into the temporary
     directory;
   - `run_crux` runs Crux there and fails the test if Crux exits non-zero;
   - `tide_pipeline` runs the shared tide-search pipeline once a session,
     and returns its outputs;
   - `golden` compares an output with `expected/<name>`.
2. Pin anything that changes the output: seeds, `--num-threads 1`, and
   `--mass-precision 8` for masses.
3. Give every output column a class in `columns.py` and in a new table in
   `TOLERANCES.md`. A test checks that the two agree.
4. Create the golden files with `--update-golden`. Check them by hand, then
   commit them.
