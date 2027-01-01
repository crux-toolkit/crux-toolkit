"""Retention times in Crux outputs, scan by scan (#716, #752).

Every row must show the retention time its scan has in the spectrum file,
or the unknown marker if the scan has none (see rtcheck.py). demo.ms2 has a
retention time on 76 of its 150 scans; the K562 mzML has one on every scan.
"""
import pytest

import rtcheck
from compare import read_table
from conftest import SMOKE_DATA, K562_INPUTS, copy_smoke_input, run_crux_in

MISSING_AS_ZERO = pytest.mark.xfail(strict=True, raises=rtcheck.Mismatch,
                                    reason="#752")
MISSING_AS_NAN = pytest.mark.xfail(strict=True, raises=rtcheck.Mismatch,
                                   reason="#716")


@pytest.fixture(scope="session")
def demo_times():
  return rtcheck.read_ms2(SMOKE_DATA / "demo.ms2")


@pytest.fixture(scope="session")
def k562_times():
  return rtcheck.read_mzml(SMOKE_DATA / K562_INPUTS[1])


def _rows(path):
  """(scan, retention time) pairs of a tide, pin or Percolator file."""
  header, rows = read_table(path)
  rt = header.index("retention time" if "retention time" in header else "rt")
  if "PSMId" in header:  # <file or target/decoy>_..._<scan>_<charge>_<rank>
    col = header.index("PSMId")
    return [(int(r[col].split("_")[-3]), r[rt]) for r in rows]
  col = header.index("scan" if "scan" in header else "ScanNr")
  return [(int(r[col]), r[rt]) for r in rows]


def _unknown(name):
  return rtcheck.UNKNOWN_IN_PIN if name.endswith(".pin") else rtcheck.UNKNOWN


# ------------------------------------------------- the check itself

def test_reads_ms2(demo_times):
  assert len(demo_times) == 150
  assert sum(t is not None for t in demo_times.values()) == 76
  assert demo_times[10] is None
  assert demo_times[12] == pytest.approx(3.4861 * 60)


def test_reads_mzml(k562_times):
  assert len(k562_times) == 801
  assert None not in k562_times.values()
  assert k562_times[11187] == pytest.approx(79.009188333333)


@pytest.mark.parametrize("text,unknown,ok", [
    ("", "", True), ("nan", "nan", True),
    ("0.0000", "", False), ("0", "nan", False), ("-1", "", False),
    ("nan", "", False), ("", "nan", False),
])
def test_scan_without_time(text, unknown, ok):
  assert (not rtcheck.differences([(1, text)], {1: None}, unknown)) == ok


@pytest.mark.parametrize("text,ok", [
    ("209.166", True), ("209.16600037", True), ("2.09166e+02", True),
    ("209.2", True), ("209.165", False), ("209.3", False), ("0", False),
    ("", False), ("nan", False),
])
def test_scan_with_time(text, ok):
  assert (not rtcheck.differences([(1, text)], {1: 209.166})) == ok


def test_no_rows_is_an_error():
  with pytest.raises(ValueError):
    rtcheck.check([], {1: None})


# ------------------------------------------------- tide-search pipelines

@MISSING_AS_ZERO
@pytest.mark.parametrize("name", [
    "tide-search.target.txt", "tide-search.decoy.txt",
    "assign-confidence.target.txt", "make-pin.pin"])
def test_demo(tide_pipeline, demo_times, name):
  rtcheck.check(_rows(tide_pipeline[name]), demo_times,
                unknown=_unknown(name))


@pytest.mark.parametrize("name", [
    "tide-search.target.txt", "tide-search.decoy.txt", "make-pin.pin",
    "percolator.target.psms.txt"])
def test_k562(k562_pipeline, k562_times, name):
  rtcheck.check(_rows(k562_pipeline[name]), k562_times,
                unknown=_unknown(name))


# ------------------------------------------------- Percolator on Comet files

@pytest.fixture(scope="session")
def comet_search(crux, tmp_path_factory):
  """Comet on the demo inputs, with every output Percolator can read."""
  workdir = tmp_path_factory.mktemp("comet")
  for name in ("small-yeast.fasta", "demo.ms2"):
    copy_smoke_input(workdir, name)
  run_crux_in(crux, workdir, "comet", "--decoy_search", "1",
              "--output_percolatorfile", "1", "--output-dir", "comet-out",
              "demo.ms2", "small-yeast.fasta")
  return workdir


def _percolator(crux, comet_search, name):
  out = f"percolator-{name}"
  run_crux_in(crux, comet_search, "percolator", "--seed", "1",
              "--output-dir", out, f"comet-out/{name}")
  return [row for label in ("target", "decoy")
          for row in _rows(comet_search / out / f"percolator.{label}.psms.txt")]


@pytest.mark.parametrize("name", [
    pytest.param("comet.txt", marks=MISSING_AS_ZERO),
    pytest.param("comet.pin", marks=MISSING_AS_NAN)])
def test_percolator_input_without_times(crux, comet_search, demo_times, name):
  """These files have no retention times, so every row is unknown."""
  rtcheck.check(_percolator(crux, comet_search, name),
                dict.fromkeys(demo_times))


@MISSING_AS_ZERO
def test_percolator_on_comet_pepxml(crux, comet_search, demo_times):
  """Comet rounds retention_time_sec to 0.1 s and leaves it out if absent."""
  rtcheck.check(_percolator(crux, comet_search, "comet.pep.xml"), demo_times,
                slack=0.05)
