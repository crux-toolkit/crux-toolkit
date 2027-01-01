"""Retention times in Crux outputs, scan by scan (#716, #752).

Every row must show the retention time its scan has in the spectrum file,
or the unknown marker if the scan has none (see rtcheck.py). demo.ms2 has a
retention time on 76 of its 150 scans; the K562 mzML has one on every scan.
"""
import re
import shutil
import subprocess

import pytest

import rtcheck
from compare import read_table
from conftest import SMOKE_DATA, K562_INPUTS, copy_smoke_input, run_crux_in

NO_TIMES_WARNING = "No PSM in the input has a retention time"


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
  proc = run_crux_in(crux, comet_search, "percolator", "--seed", "1",
                     "--output-dir", out, f"comet-out/{name}")
  warned = proc.stderr.count(NO_TIMES_WARNING)
  rows = [row for label in ("target", "decoy")
          for row in _rows(comet_search / out / f"percolator.{label}.psms.txt")]
  return rows, warned


@pytest.mark.parametrize("name", ["comet.txt", "comet.pin"])
def test_percolator_input_without_times(crux, comet_search, demo_times, name):
  """These files have no retention times, so every row is unknown."""
  rows, warned = _percolator(crux, comet_search, name)
  rtcheck.check(rows, dict.fromkeys(demo_times))
  assert warned == 1


def test_percolator_on_comet_pepxml(crux, comet_search, demo_times):
  """Comet rounds retention_time_sec to 0.1 s and leaves it out if absent."""
  rows, warned = _percolator(crux, comet_search, "comet.pep.xml")
  rtcheck.check(rows, demo_times, slack=0.05)
  assert warned == 0


# ------------------------------------------------- how "unknown" is read

def _edit_column(src, dst, column, edit):
  """Copy a tab-delimited file with one column's cells edited, or the whole
  column dropped if edit is None."""
  header, rows = read_table(src)
  i = header.index(column)
  if edit is None:
    table = [row[:i] + row[i + 1:] for row in [header, *rows]]
  else:
    table = [header] + [row[:i] + [edit(row[i])] + row[i + 1:] for row in rows]
  # newline="\n": Crux can't read a CRLF tsv, and Windows writes CRLF.
  dst.write_text("".join("\t".join(row) + "\n" for row in table),
                 newline="\n")


def _make_pin(crux, tide_pipeline, tmp_path, edit):
  for label in ("target", "decoy"):
    name = f"tide-search.{label}.txt"
    _edit_column(tide_pipeline[name], tmp_path / name, "retention time", edit)
  return subprocess.run(
      [str(crux), "make-pin", "--output-dir", "out", "tide-search.target.txt",
       "tide-search.decoy.txt"], cwd=tmp_path, capture_output=True, text=True)


@pytest.mark.parametrize("edit", [
    pytest.param(lambda text: "", id="empty"),
    pytest.param(lambda text: "nan", id="nan"),
    pytest.param(lambda text: "null", id="null"),
    pytest.param(None, id="no column")])
def test_reads_unknown(crux, tide_pipeline, demo_times, tmp_path, edit):
  proc = _make_pin(crux, tide_pipeline, tmp_path, edit)
  assert proc.returncode == 0, proc.stderr
  assert proc.stderr.count(NO_TIMES_WARNING) == 1
  rtcheck.check(_rows(tmp_path / "out" / "make-pin.pin"),
                dict.fromkeys(demo_times), unknown=rtcheck.UNKNOWN_IN_PIN)


def test_some_known_times_do_not_warn(crux, tide_pipeline, tmp_path):
  proc = _make_pin(crux, tide_pipeline, tmp_path, lambda text: text)
  assert proc.returncode == 0, proc.stderr
  assert NO_TIMES_WARNING not in proc.stderr


def test_other_text_is_an_error(crux, tide_pipeline, tmp_path):
  proc = _make_pin(crux, tide_pipeline, tmp_path, lambda text: "12.3x")
  assert proc.returncode != 0
  assert "Invalid retention time '12.3x'" in proc.stderr


def test_lfq_takes_missing_times_from_the_scans(crux, k562_pipeline, tmp_path):
  """An empty rt, which is the last column of a Percolator file, gives the
  same quantities as the 0 that Crux wrote before."""
  shutil.copyfile(SMOKE_DATA / K562_INPUTS[1], tmp_path / K562_INPUTS[1])
  results = []
  for name, text in (("zero", "0"), ("empty", "")):
    _edit_column(k562_pipeline["percolator.target.psms.txt"],
                 tmp_path / f"{name}.txt", "rt", lambda _: text)
    proc = run_crux_in(crux, tmp_path, "lfq", "--psm-file-format",
                       "percolator", "--is-psm-filtered", "T",
                       "--output-dir", name, f"{name}.txt", K562_INPUTS[1])
    assert "for PSMs that lack them" in proc.stderr
    results.append({f: sorted((tmp_path / name / f).read_text().splitlines())
                    for f in ("crux-lfq-mod-pep.txt", "crux-lfq-peaks.txt")})
  assert len(results[0]["crux-lfq-peaks.txt"]) > 1
  assert results[0] == results[1]


def test_mztab_unknown_is_null(crux, demo_times, tmp_path):
  for name in ("small-yeast.fasta", "demo.ms2"):
    copy_smoke_input(tmp_path, name)
  run_crux_in(crux, tmp_path, "tide-search", "--mztab-output", "T",
              "--output-dir", "out", "demo.ms2", "small-yeast.fasta")
  table = [line.split("\t") for path in (tmp_path / "out").glob("*target*.mzTab")
           for line in path.read_text().splitlines()
           if line.startswith(("PSH", "PSM"))]
  rt, ref = (table[0].index(c) for c in ("retention_time", "spectra_ref"))
  rtcheck.check([(int(row[ref].rsplit("=", 1)[1]), row[rt])
                 for row in table[1:]], demo_times, unknown="null")


def test_percolator_pepxml_leaves_out_unknown(crux, tmp_path):
  """Only crux pipeline can write Percolator's pepXML. demo.ms2 has too few
  confident PSMs, so this removes the time of every other scan of
  pipeline-demo.ms2, which has one on every scan."""
  lines, drop = [], False
  for line in (SMOKE_DATA / "pipeline-demo.ms2").read_text().splitlines(True):
    if line.startswith("S"):
      drop = not drop
    if not (drop and line.startswith("I\tRTime")):
      lines.append(line)
  (tmp_path / "half.ms2").write_text("".join(lines), newline="\n")
  copy_smoke_input(tmp_path, "small-yeast.fasta")
  run_crux_in(crux, tmp_path, "pipeline", "--pepxml-output", "T",
              "--output-dir", "out", "half.ms2", "small-yeast.fasta")
  pepxml = (tmp_path / "out" / "percolator.pep.xml").read_text()
  rows = [(int(re.search(r'start_scan="(\d+)"', query).group(1)),
           (re.findall(r'retention_time_sec="([^"]*)"', query) or [""])[0])
          for query in re.findall(r"<spectrum_query [^>]*>", pepxml)]
  assert {text == "" for _, text in rows} == {True, False}
  rtcheck.check(rows, rtcheck.read_ms2(tmp_path / "half.ms2"))
