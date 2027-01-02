"""crux lfq: a peak that fits two peptides, and the same output every time
(#793).

The first tests use a small mzML file made here, with intensities worked out
by hand. The others use the K562 file, where EGVVECSFVK and EYQELMNVK share a
peak.
"""
import csv
import shutil

import pytest

import rtinputs
from conftest import K562_INPUTS, SMOKE_DATA, run_crux_in

PROTON = 1.007276466879
C13 = 1.0033548381
WATER = 18.0105646863
RESIDUES = {"A": 71.0371137878, "D": 115.0269430320, "E": 129.0425930962,
            "G": 57.0214637236, "I": 113.0840639785, "K": 128.0949630177,
            "L": 113.0840639785, "M": 131.0404846, "P": 97.0527638520, "T": 101.0476784729,
            "V": 99.0684139143}
OXIDATION = 15.9949

# The same residues in another order, so the same mass.
FIRST, SECOND = "PEPTIDEK", "PEPTDIEK"
OTHER = "AGLTVEDLK"

# Intensities of the isotope peaks M, M+1 and M+2 at the top of each elution
# peak. crux lfq adds the three and divides by the charge, 2.
SHARED_PEAK = (10000, 4600, 1400)       # 16000 / 2 = 8000
OTHER_PEAK = (20000, 9600, 2800)        # 32400 / 2 = 16200
# FIRST elutes again later. Only a PSM from there makes crux lfq look for it.
LARGE_LATER_PEAK = (40000, 18400, 5600)  # 64000 / 2 = 32000
SMALL_LATER_PEAK = (12000, 5600, 1600)   # 19200 / 2 = 9600

SHAPE = (0.1, 0.3, 0.7, 1, 0.6, 0.2, 0.1)
# The MS1 scans of the two elution peaks are 10, 20, ... 70 and 210, ... 270;
# a scan's retention time is its number / 10 minutes. The 13 between are empty.
MS1_SCANS = range(10, 271, 10)


def _mass(peptide):
  bare = peptide.replace(f"[{OXIDATION}]", "")
  return (sum(RESIDUES[aa] for aa in bare) + WATER
          + OXIDATION * peptide.count("["))


def _write_inputs(workdir, psms, later_peak=LARGE_LATER_PEAK, shared=FIRST,
                  shared_peak=SHARED_PEAK):
  """psms: [(scan, peptide)], all with charge 2. shared: a peptide with the
  mass of the shared peak."""
  def isotopes(peptide, top, height):
    mass = _mass(peptide)
    return [((mass + i * C13) / 2 + PROTON, intensity * height)
            for i, intensity in enumerate(top)]

  data = []
  for scan in MS1_SCANS:
    peaks = [(300.0, 50.0)]
    if scan <= 70:
      height = SHAPE[scan // 10 - 1]
      peaks += isotopes(shared, shared_peak, height)
      peaks += isotopes(OTHER, OTHER_PEAK, height)
    elif scan >= 210:
      peaks += isotopes(shared, later_peak, SHAPE[scan // 10 - 21])
    data.append((scan, None, None, sorted(peaks)))
  rtinputs.write_mzml(workdir / "x.mzML", data, "minute",
                      {scan: scan / 10 for scan in MS1_SCANS})
  columns = ("PSMId", "filename", "score", "q-value", "posterior_error_prob",
             "peptide", "proteinIds", "rt")
  rows = [columns] + [
      (f"target_0_{scan}_2_1", "x.mzML", "1", "0.001", "0.001",
       f"K.{peptide}.A", f"protein_{peptide}", str(scan / 10))
      for scan, peptide in psms]
  _write_table(workdir / "psms.txt", rows)
  # The same PSMs in the other format
  columns = ("scan", "charge", "spectrum precursor m/z", "peptide mass",
             "sequence", "unmodified sequence", "spectrum neutral mass",
             "retention time", "tdc q-value", "protein id", "file")
  rows = [columns] + [
      (scan, 2, _mass(peptide) / 2 + PROTON, _mass(peptide), peptide,
       peptide.replace(f"[{OXIDATION}]", ""), _mass(peptide), scan / 10,
       0.001, f"protein_{peptide}", "x.mzML") for scan, peptide in psms]
  _write_table(workdir / "psms-ac.txt", rows)


def _write_table(path, rows):
  path.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows),
                  newline="\n")


def _read(path):
  with open(path, newline="") as f:
    return list(csv.DictReader(f, delimiter="\t"))


PSM_FILES = {"percolator": "psms.txt", "assign-confidence": "psms-ac.txt"}


def _lfq(crux, workdir, *args, psm_format="percolator"):
  """Return {peptide: (intensity, detection type)} and the rows of peaks."""
  run_crux_in(crux, workdir, "lfq", "--psm-file-format", psm_format,
              "--is-psm-filtered", "T", "--output-dir", "out", *args,
              PSM_FILES[psm_format], "x.mzML")
  peptides = {row["Sequence"]: (float(row["Intensity_x.mzML"]),
                                row["Detection Type_x.mzML"])
              for row in _read(workdir / "out" / "crux-lfq-mod-pep.txt")}
  return peptides, _read(workdir / "out" / "crux-lfq-peaks.txt")


AMBIGUOUS = "MSMSAmbiguousPeakfinding"
PSMS = [(45, SECOND), (35, FIRST), (38, FIRST), (36, OTHER)]


@pytest.mark.parametrize("quantify,intensity", [("F", 0), ("T", 8000)])
@pytest.mark.parametrize("psms", [PSMS, PSMS[::-1]], ids=["psms", "reversed"])
def test_shared_peak(crux, tmp_path, psms, quantify, intensity):
  _write_inputs(tmp_path, psms)
  peptides, peaks = _lfq(crux, tmp_path, "--quantify-ambiguous-peptides",
                         quantify)
  assert peptides == {FIRST: (intensity, AMBIGUOUS),
                      SECOND: (intensity, AMBIGUOUS),
                      OTHER: (16200, "MSMS")}
  # One row per peak, lowest scan first. The time is from the lowest scan too.
  assert [(row["Base Sequence"], float(row["MS2 Retention Time"]),
           float(row["Peak intensity"]), row["PSMs Mapped"])
          for row in peaks] == [
              (f"{SECOND}|{FIRST}|", 3.5, 8000, "3"),
              (f"{OTHER}|", 3.6, 16200, "1")]


@pytest.mark.parametrize("later_peak,quantify,expected", [
    # The shared peak is 8000 / (8000 + 32000) = 20% of the two: at most 30%,
    # so FIRST keeps its own peak.
    pytest.param(LARGE_LATER_PEAK, "F", (32000, "MSMS"), id="20%-F"),
    pytest.param(LARGE_LATER_PEAK, "T", (32000, "MSMS"), id="20%-T"),
    # 8000 / (8000 + 9600) = 45%
    pytest.param(SMALL_LATER_PEAK, "F", (0, AMBIGUOUS), id="45%-F"),
    pytest.param(SMALL_LATER_PEAK, "T", (9600, AMBIGUOUS), id="45%-T")])
def test_peptide_with_its_own_peak_too(crux, tmp_path, later_peak, quantify,
                                       expected):
  _write_inputs(tmp_path, [*PSMS, (245, FIRST)], later_peak)
  peptides, _ = _lfq(crux, tmp_path, "--quantify-ambiguous-peptides", quantify)
  assert peptides == {
      FIRST: expected,
      SECOND: (8000 if quantify == "T" else 0, AMBIGUOUS),
      OTHER: (16200, "MSMS")}


@pytest.mark.parametrize("quantify,intensity", [("F", 0), ("T", 10000)])
@pytest.mark.parametrize("psm_format", PSM_FILES)
def test_same_peptide_modified_at_two_positions(crux, tmp_path, psm_format,
                                                quantify, intensity):
  """Both forms have the same sequence without modifications. For this larger
  peptide, crux lfq adds four isotope peaks: 20000 / 2 = 10000."""
  forms = (f"M[{OXIDATION}]PEPMTIDEK", f"MPEPM[{OXIDATION}]TIDEK")
  _write_inputs(tmp_path, [(35, forms[0]), (38, forms[1]), (36, OTHER)],
                shared=forms[0], shared_peak=(10000, 6000, 2800, 1200))
  peptides, _ = _lfq(crux, tmp_path, "--mods-spec", "2M+15.9949",
                     "--quantify-ambiguous-peptides", quantify,
                     psm_format=psm_format)
  assert peptides == {forms[0]: (intensity, AMBIGUOUS),
                      forms[1]: (intensity, AMBIGUOUS),
                      OTHER: (16200, "MSMS")}


# ------------------------------------------------- the same output every time

def _k562_lfq(crux, workdir, folder, threads, psms):
  """Run on the spectrum file in workdir/folder; return both output files,
  without the folder."""
  spectra = f"{folder}/{K562_INPUTS[1]}"
  if not (workdir / spectra).exists():
    (workdir / folder).mkdir()
    shutil.copyfile(SMOKE_DATA / K562_INPUTS[1], workdir / spectra)
  out = workdir / "out"
  if out.exists():
    shutil.rmtree(out)
  run_crux_in(crux, workdir, "lfq", "--psm-file-format", "percolator",
              "--is-psm-filtered", "T", "--num-threads", threads,
              "--output-dir", "out", psms, spectra)
  return {name: (out / name).read_text().replace(f"{folder}/", "")
          for name in ("crux-lfq-mod-pep.txt", "crux-lfq-peaks.txt")}


def test_same_output_every_time(crux, k562_pipeline, tmp_path):
  lines = k562_pipeline["percolator.target.psms.txt"].read_text().splitlines()
  for name, rows in (("psms.txt", lines[1:]), ("reversed.txt", lines[:0:-1])):
    (tmp_path / name).write_text("\n".join([lines[0], *rows]) + "\n",
                                 newline="\n")
  expected = _k562_lfq(crux, tmp_path, "a", "1", "psms.txt")
  shared = [line.split("\t") for line
            in expected["crux-lfq-mod-pep.txt"].splitlines()
            if line.startswith(("EGVVECSFVK\t", "EYQELMNVK\t"))]
  assert [row[3:] for row in shared] == [["0", AMBIGUOUS]] * 2
  for folder, threads, psms in (("folder2", "1", "psms.txt"),
                                ("a", "4", "psms.txt"),
                                ("a", "4", "psms.txt"),
                                ("a", "3", "psms.txt"),
                                ("a", "1", "reversed.txt")):
    assert _k562_lfq(crux, tmp_path, folder, threads, psms) == expected, (
        folder, threads, psms)


def test_same_output_with_normalization(crux, tmp_path):
  inputs = ("lfq-psms-with-norm.tsv", "lfq-specfile-replicates.tsv",
            K562_INPUTS[1], K562_INPUTS[1].replace("_3.", "_4."))
  for name in inputs:
    shutil.copyfile(SMOKE_DATA / name, tmp_path / name)
  results = []
  for threads in ("1", "4"):
    out = tmp_path / f"out{threads}"
    run_crux_in(crux, tmp_path, "lfq", "--normalize", "T",
                "--psm-file-format", "assign-confidence", "--is-psm-filtered",
                "T", "--num-threads", threads, "--specfile-replicates",
                inputs[1], "--output-dir", out.name, inputs[0], *inputs[2:])
    results.append({name: (out / name).read_text() for name in
                    ("crux-lfq-mod-pep.txt", "crux-lfq-peaks.txt")})
  assert results[0] == results[1]
