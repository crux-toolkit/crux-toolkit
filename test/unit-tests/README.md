# Unit tests

GoogleTest unit tests for Crux. They cover crux-lfq (`crux_lfq_test.cpp`)
and the Crux version date (`crux_version_test.cpp`). Every test builds its
data in memory, so nothing has to be downloaded.

`ctest` also runs `mzml_index_check`, if Python 3 is found. It checks that
every mzML file under `test/` has an index that matches its bytes
(`test/tools/mzml_index.py`), which Comet needs (#756).

## Build and run

The tests are off by default. Turn them on with `CRUX_BUILD_TESTS` when you
configure. CMake then downloads GoogleTest v1.14.0, so the configure step
needs network access.

```sh
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release -DCRUX_BUILD_TESTS=ON <path-to-crux-toolkit>
cmake --build . -j8
ctest --output-on-failure
```

The test binary is `test/unit-tests/crux_lfq_test` in the build directory.
To run some of the tests, use a GoogleTest filter:

```sh
test/unit-tests/crux_lfq_test --gtest_filter='CruxVersionDateTest.*'
```

## Adding tests

Add the new `.cpp` file to `add_executable(crux_lfq_test ...)` in
`CMakeLists.txt`. `ctest` finds the new cases on the next build.
