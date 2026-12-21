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
| `darwin-arm64` | `test_k562_pipeline_golden[tide-search.target.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-arm64` | `test_k562_pipeline_golden[tide-search.decoy.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-arm64` | `test_k562_pipeline_golden[make-pin.pin]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-arm64` | `test_k562_pipeline_golden[percolator.target.psms.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-x86_64` | `test_k562_pipeline_golden[tide-search.target.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-x86_64` | `test_k562_pipeline_golden[tide-search.decoy.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-x86_64` | `test_k562_pipeline_golden[make-pin.pin]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `darwin-x86_64` | `test_k562_pipeline_golden[percolator.target.psms.txt]` | #784 | Shuffled decoys differ (`std::random_shuffle`), and the tailor scores with them |
| `win32` | `test_tide_pipeline_golden[tide-search.target.txt]` | #785 | Spectra with the same precursor mass in another order |
| `win32` | `test_tide_pipeline_golden[tide-search.decoy.txt]` | #785 | Spectra with the same precursor mass in another order |
| `win32` | `test_tide_pipeline_golden[make-pin.pin]` | #785 | Spectra with the same precursor mass in another order |
| `win32` | `test_k562_pipeline_golden[tide-search.target.txt]` | #788 | Proteins of a shared peptide in another order (and its flanking residues) |
| `win32` | `test_k562_pipeline_golden[tide-search.decoy.txt]` | #788 | Proteins of a shared peptide in another order (and its flanking residues) |
| `win32` | `test_k562_pipeline_golden[make-pin.pin]` | #788 | Proteins of a shared peptide in another order (and its flanking residues) |
| `win32` | `test_k562_pipeline_golden[percolator.target.psms.txt]` | #788 | Proteins of a shared peptide in another order (and its flanking residues) |

## Expected passes

`test_percolator_on_hand_pin_matches` is a strict expected failure (#782) everywhere but macOS. There the shuffled decoys differ (#784), and with those decoys the single-precision masses of #782 happen not to change any Percolator q-value, so the test passes. Its marker in `test_percolator_symmetry.py` leaves macOS out.
