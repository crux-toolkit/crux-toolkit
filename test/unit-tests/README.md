# Unit tests

GoogleTest unit tests for Crux. They cover crux-lfq (`crux_lfq_test.cpp`)
and the Crux version date (`crux_version_test.cpp`). Every test builds its
data in memory, so nothing has to be downloaded. The mzML files in
`test-data/` are copied into the build directory but not read by any test.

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
