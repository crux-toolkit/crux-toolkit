# Known platform differences

The golden files and tolerances are the same on every platform (mission invariant 2). PR CI (`.github/workflows/pr.yml`) runs the golden tests on four platforms:

| Platform id | Runner |
|---|---|
| `linux` | ubuntu-22.04 |
| `darwin-arm64` | macos-15 |
| `darwin-x86_64` | macos-15-intel |
| `win32` | windows-2022 |

If a test fails on one platform because of a known bug, it is a strict expected failure on that platform only, linked to its issue. The other platforms must pass it. When the bug is fixed, the run on that platform fails (XPASS) until the row is removed, both here and from `PLATFORM_XFAIL` in `conftest.py`. `test_platforms.py` checks that the two agree.

Never add a per-platform golden file or loosen a tolerance to make a platform pass.

## Expected failures

| Platform | Test | Issue | Difference |
|---|---|---|---|
| `darwin-arm64` | `test_tide_pipeline_golden[tide-search.target.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-arm64` | `test_tide_pipeline_golden[tide-search.decoy.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-arm64` | `test_tide_pipeline_golden[assign-confidence.target.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-arm64` | `test_tide_pipeline_golden[make-pin.pin]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-x86_64` | `test_tide_pipeline_golden[tide-search.target.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-x86_64` | `test_tide_pipeline_golden[tide-search.decoy.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-x86_64` | `test_tide_pipeline_golden[assign-confidence.target.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `darwin-x86_64` | `test_tide_pipeline_golden[make-pin.pin]` | #784 | Shuffled decoys differ (`std::random_shuffle`); also #785 |
| `win32` | `test_tide_pipeline_golden[tide-search.target.txt]` | #785 | Spectra with the same precursor mass in another order |
| `win32` | `test_tide_pipeline_golden[tide-search.decoy.txt]` | #785 | Spectra with the same precursor mass in another order |
| `win32` | `test_tide_pipeline_golden[make-pin.pin]` | #785 | Spectra with the same precursor mass in another order |
