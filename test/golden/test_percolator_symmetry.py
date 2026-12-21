"""Percolator target/decoy feature symmetry (#573), on the K562 pipeline.

K562_PIPELINE in conftest.py runs a real search in which one spectrum has
fewer decoy candidates than target candidates. These tests check:
- its outputs against their golden files;
- make-pin's pin against one built by hand from the tide-search files
  (handpin.py), feature by feature;
- crux percolator on the tide-search files against crux percolator on the
  hand-built pin;
- that make-pin stops when a decoy's spectrum has no target PSM, and
  doesn't stop on decoy-only spectra of a concatenated search.
Known violations are strict expected failures that name their issue.
Before the #573 fix, the hand-pin feature test and the missing-target test
failed, and so did target_decoy_symmetry on this pin.
"""
import math
import shutil
import subprocess

import pytest

import handpin
from columns import MAKE_PIN, PERCOLATOR_PSMS, TIDE_SEARCH_TSV
from compare import compare_files, fold_trailing, read_table
from conftest import platform_id, run_crux_in

# make-pin handles masses in single precision (#782): ExpMass and CalcMass
# are 1 off in the 4th decimal on many rows, and dM/absdM differ from the
# tide-search masses by up to ~1e-4 Da. Percolator is sensitive enough that
# this alone moves q-values.
MASS_ISSUE = "#782"
MASS_COLUMNS = ("ExpMass", "CalcMass", "dM", "absdM")

GOLDEN = {
    "tide-search.target.txt": TIDE_SEARCH_TSV,
    "tide-search.decoy.txt": TIDE_SEARCH_TSV,
    "make-pin.pin": MAKE_PIN,
    "percolator.target.psms.txt": PERCOLATOR_PSMS,
}


@pytest.mark.parametrize("name", GOLDEN)
def test_k562_pipeline_golden(k562_pipeline, golden, name):
  golden(k562_pipeline[name], f"k562/{name}", GOLDEN[name])


@pytest.fixture(scope="module")
def hand_pin(k562_pipeline, tmp_path_factory):
  """The pin built by hand from the K562 tide-search files."""
  header, rows = handpin.build(
      handpin.read_tsv(k562_pipeline["tide-search.target.txt"]),
      handpin.read_tsv(k562_pipeline["tide-search.decoy.txt"]))
  path = tmp_path_factory.mktemp("hand-pin") / "hand.pin"
  handpin.write(path, header, rows)
  return path


def _columns(src, dst, keep):
  """Copy a tab-separated file, keeping only the columns keep() accepts."""
  header, rows = fold_trailing(*read_table(src))
  idx = [i for i, c in enumerate(header) if keep(c)]
  with open(dst, "w", newline="\n") as f:
    for row in [header] + rows:
      f.write("\t".join(row[i] for i in idx) + "\n")


def _fail_on(diffs):
  if diffs:
    pytest.fail(f"{len(diffs)} difference(s):\n" + "\n".join(diffs[:20]),
                pytrace=False)


def test_make_pin_matches_hand_pin(k562_pipeline, hand_pin, tmp_path):
  """Every feature but the masses, within TOLERANCES.md. Before the #573
  fix, the one decoy at scan 11602 had a different lnNumDSP."""
  keep = lambda c: c not in MASS_COLUMNS
  _columns(k562_pipeline["make-pin.pin"], tmp_path / "make-pin.pin", keep)
  _columns(hand_pin, tmp_path / "hand.pin", keep)
  _fail_on(compare_files(tmp_path / "make-pin.pin", tmp_path / "hand.pin",
                         MAKE_PIN, name="make-pin.pin vs hand-built pin"))


@pytest.mark.xfail(strict=True, reason=MASS_ISSUE)
def test_make_pin_mass_features_match_hand_pin(k562_pipeline, hand_pin,
                                               tmp_path):
  keep = lambda c: c in ("SpecId",) + MASS_COLUMNS
  _columns(k562_pipeline["make-pin.pin"], tmp_path / "make-pin.pin", keep)
  _columns(hand_pin, tmp_path / "hand.pin", keep)
  _fail_on(compare_files(tmp_path / "make-pin.pin", tmp_path / "hand.pin",
                         MAKE_PIN, name="make-pin.pin vs hand-built pin"))


# On macOS the shuffled decoys differ (#784), and with those decoys the mass
# differences happen not to move any q-value, so the test passes there. See
# PLATFORMS.md.
@pytest.mark.xfail(not platform_id().startswith("darwin"), strict=True,
                   reason=MASS_ISSUE)
def test_percolator_on_hand_pin_matches(crux, k562_pipeline, hand_pin,
                                        tmp_path):
  """Same seed: the same q-values from the tide files and the hand pin."""
  shutil.copyfile(hand_pin, tmp_path / "hand.pin")
  run_crux_in(crux, tmp_path, "percolator", "--seed", "1",
              "--output-dir", "out", "hand.pin")
  keep = lambda c: c in ("PSMId", "q-value")
  _columns(tmp_path / "out" / "percolator.target.psms.txt",
           tmp_path / "hand.psms", keep)
  _columns(k562_pipeline["percolator.target.psms.txt"],
           tmp_path / "tide.psms", keep)
  _fail_on(compare_files(tmp_path / "tide.psms", tmp_path / "hand.psms",
                         PERCOLATOR_PSMS, name="percolator q-values"))


def test_make_pin_fails_without_target_for_decoy(crux, k562_pipeline,
                                                 tmp_path):
  """A decoy PSM whose spectrum has no target PSM has no target count."""
  target = k562_pipeline["tide-search.target.txt"].read_text().splitlines()
  scan_col = target[0].split("\t").index("scan")
  dropped = target[1].split("\t")[scan_col]
  # newline="\n": Crux can't read a CRLF tsv, and Windows writes CRLF.
  (tmp_path / "t.txt").write_text("\n".join([target[0]] + target[2:]) + "\n",
                                  newline="\n")
  shutil.copyfile(k562_pipeline["tide-search.decoy.txt"], tmp_path / "d.txt")
  proc = subprocess.run([str(crux), "make-pin", "--output-dir", "out",
                         "t.txt", "d.txt"], cwd=tmp_path,
                        capture_output=True, text=True)
  assert proc.returncode != 0
  assert f"scan {dropped}" in proc.stderr


def test_make_pin_accepts_decoy_only_spectra_in_concatenated_search(
    crux, k562_pipeline, tmp_path):
  """In a concatenated search one count covers both labels, and a spectrum
  can have only decoys among its top matches. make-pin keeps each row's own
  count there and doesn't stop."""
  workdir = k562_pipeline["workdir"]
  run_crux_in(crux, workdir, "tide-search", "--num-threads", "1",
              "--mass-precision", "8", "--top-match", "1", "--concat", "T",
              "--output-dir", tmp_path / "concat",
              "20100614_Velos1_TaGe_SA_K562_3.mzML", "human-index")
  search = tmp_path / "concat" / "tide-search.txt"
  header, rows = read_table(search)
  protein = header.index("protein id")
  decoy_only = {(r[header.index("scan")], r[header.index("charge")])
                for r in rows if r[protein].startswith("decoy_")}
  decoy_only -= {(r[header.index("scan")], r[header.index("charge")])
                 for r in rows if not r[protein].startswith("decoy_")}
  assert decoy_only, "the test data needs a spectrum with only decoy PSMs"
  run_crux_in(crux, tmp_path, "make-pin", "--output-dir", "pin", search)
  pin_header, pin_rows = fold_trailing(*read_table(tmp_path / "pin" /
                                                   "make-pin.pin"))
  count = {(r[header.index("scan")], r[header.index("charge")]):
           float(r[header.index("distinct matches/spectrum")]) for r in rows}
  spec_id, scan = pin_header.index("SpecId"), pin_header.index("ScanNr")
  ln = pin_header.index("lnNumDSP")
  for r in pin_rows:
    charge = r[spec_id].split("_")[-2]  # <label>_<file>_<scan>_<z>_<rank>
    expected = math.log(count[(r[scan], charge)])
    assert abs(float(r[ln]) - expected) <= 1e-6 * expected, r[spec_id]
