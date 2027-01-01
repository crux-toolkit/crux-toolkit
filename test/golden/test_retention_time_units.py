"""Retention times are in minutes, whatever the input format (#753).

rtinputs.py writes the same three spectra in every format, with retention
times that it sets itself.
"""
import re
import shutil
import subprocess

import pytest

import rtcheck
import rtinputs
from conftest import K562_INPUTS, SMOKE_DATA, run_crux_in
from test_retention_time import _edit_column, _rows


def _search(crux, tide_pipeline, tmp_path, kind, *args):
  """tide-search the three spectra against the demo pipeline's index."""
  name, write = rtinputs.WRITERS[kind]
  write(tmp_path / name, rtinputs.spectra(SMOKE_DATA / "demo.ms2"))
  index = tide_pipeline["tide-search.target.txt"].parent.parent
  return subprocess.run(
      [str(crux), "tide-search", "--num-threads", "1", "--output-dir", "out",
       *args, name, str(index / "small-yeast-index")],
      cwd=tmp_path, capture_output=True, text=True)


@pytest.mark.parametrize("parser", ["pwiz", "mstoolkit"])
@pytest.mark.parametrize("kind", ["ms2", "mgf", "mzXML", "mzML-minute",
                                  "mzML-second"])
def test_every_format_gives_minutes(crux, tide_pipeline, tmp_path, kind,
                                    parser):
  proc = _search(crux, tide_pipeline, tmp_path, kind, "--spectrum-parser",
                 parser)
  assert proc.returncode == 0, proc.stderr
  rows = _rows(tmp_path / "out" / "tide-search.target.txt")
  assert {scan for scan, _ in rows} == set(rtinputs.TIMES)
  rtcheck.check(rows, rtinputs.TIMES)


def test_mztab_is_in_seconds(crux, tide_pipeline, tmp_path):
  proc = _search(crux, tide_pipeline, tmp_path, "mzML-minute",
                 "--mztab-output", "T")
  assert proc.returncode == 0, proc.stderr
  rtcheck.check(rtcheck.read_mztab(tmp_path / "out"),
                rtcheck.in_seconds(rtinputs.TIMES), unknown="null")


def test_unit_that_is_not_a_time_is_an_error(crux, tide_pipeline, tmp_path):
  proc = _search(crux, tide_pipeline, tmp_path, "mzML-dalton")
  assert proc.returncode != 0
  assert "the unit 'dalton', which is not a unit of time" in proc.stderr


def test_sqt_is_read_as_minutes(crux, tmp_path):
  """SQT 'I RTime' lines are taken to be in minutes, as in ms2 files."""
  (tmp_path / "x.fasta").write_text(">P1\nMKAAAAGGGGLR\n", newline="\n")
  lines = ["H\tSQTGenerator\tx", "H\tDatabase\tx.fasta"]
  for scan, rtime in rtinputs.TIMES.items():
    lines += [f"S\t{scan}\t{scan}\t2\t0\tx\t900.5\t0\t0\t1",
              f"I\tRTime\t{rtime}",
              "M\t1\t1\t900.5\t0.1\t2.0\t100\t5\t20\tK.AAAAGGGGLR.-\tU",
              "L\tP1",
              "M\t2\t2\t900.5\t0.2\t1.0\t50\t4\t20\tK.AAAAGGGGLR.-\tU",
              "L\tdecoy_P1"]
  (tmp_path / "x.sqt").write_text("\n".join(lines) + "\n", newline="\n")
  run_crux_in(crux, tmp_path, "make-pin", "--output-dir", "out", "x.sqt")
  rtcheck.check(_rows(tmp_path / "out" / "make-pin.pin"), rtinputs.TIMES,
                unknown=rtcheck.UNKNOWN_IN_PIN)


# ------------------------------------------------- crux lfq

def _minutes_and_seconds(text):
  """A retention time as text in both units, within 1e-6 s of the given
  minutes. The minutes are exactly what Crux gets when it divides the seconds
  by 60, so that the two runs work with equal numbers."""
  seconds = round(float(text) * 60, 6)
  return repr(seconds / 60), repr(seconds)


def _lfq(crux, workdir, psms, *args):
  """Run crux lfq in workdir, which holds the mzML file. Its name must be the
  same in every run: it can decide which of two peptides gets a peak that
  fits both."""
  out = f"lfq-{psms}"
  shutil.copyfile(workdir.parent / psms, workdir / psms)
  run_crux_in(crux, workdir, "lfq", "--psm-file-format", "percolator",
              "--is-psm-filtered", "T", "--output-dir", out, *args, psms,
              K562_INPUTS[1])
  result = {f: sorted((workdir / out / f).read_text().splitlines())
            for f in ("crux-lfq-mod-pep.txt", "crux-lfq-peaks.txt")}
  assert min(map(len, result.values())) > 1
  return result


def test_lfq_does_not_depend_on_the_unit(crux, k562_pipeline, tmp_path):
  """The same run with its times in minutes and in seconds: in the mzML
  file, and in the PSM file with --is-rt-seconds."""
  original = (SMOKE_DATA / K562_INPUTS[1]).read_text(encoding="utf-8")
  # Without the index, whose offsets would be wrong.
  original = ('<?xml version="1.0" encoding="utf-8"?>\n'
              + original[original.index("<mzML "):original.index("</mzML>")]
              + "</mzML>\n")
  workdirs = []
  for i, unit in enumerate(('UO:0000031" unitName="minute"',
                            'UO:0000010" unitName="second"')):
    text, n = re.subn(
        r'(name="scan start time" value=")([^"]*)(" unitCvRef="UO" '
        r'unitAccession=")UO:0000031" unitName="minute"',
        lambda m: m[1] + _minutes_and_seconds(m[2])[i] + m[3] + unit, original)
    assert n == 801
    workdirs.append(tmp_path / f"workdir{i}")
    workdirs[i].mkdir()
    (workdirs[i] / K562_INPUTS[1]).write_text(text, encoding="utf-8",
                                              newline="\n")
  minutes, seconds = workdirs
  for name, edit in (("min.txt", lambda t: _minutes_and_seconds(t)[0]),
                     ("sec.txt", lambda t: _minutes_and_seconds(t)[1]),
                     ("none.txt", lambda t: "")):
    _edit_column(k562_pipeline["percolator.target.psms.txt"],
                 tmp_path / name, "rt", edit)

  expected = _lfq(crux, minutes, "min.txt")
  assert _lfq(crux, seconds, "min.txt") == expected
  assert _lfq(crux, minutes, "sec.txt", "--is-rt-seconds", "T") == expected
  # with the times taken from the MS2 scans
  assert _lfq(crux, seconds, "none.txt") == _lfq(crux, minutes, "none.txt")
