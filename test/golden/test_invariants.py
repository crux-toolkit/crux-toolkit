"""Self-tests of the invariant checks: each passes a clean table and
reports a broken one. These don't run Crux."""
import math
import re

import pytest

import invariants as inv
import test_invariants_on_golden as on_golden
from conftest import GOLDEN_DIR

PROTON = inv.PROTON


def mass(seq, mods=0.0):
  return sum(inv.RESIDUE[a] for a in seq) + inv.H2O + mods


# ------------------------------------------------------- reference masses

def test_reference_residue_masses():
  # Unimod monoisotopic residue masses, 6 decimals.
  assert inv.RESIDUE["G"] == pytest.approx(57.021464, abs=1e-6)
  assert inv.RESIDUE["C"] == pytest.approx(103.009185, abs=1e-6)
  assert inv.RESIDUE["W"] == pytest.approx(186.079313, abs=1e-6)
  assert inv.H2O == pytest.approx(18.010565, abs=1e-6)


# ------------------------------------------------------------ no_nan_inf

def test_no_nan_inf():
  head = ["a", "b"]
  assert inv.no_nan_inf((head, [["1.0", "x"]])) == []
  for bad in ("nan", "-nan", "inf", "-Inf"):
    assert inv.no_nan_inf((head, [["1.0", bad]]))
  assert inv.no_nan_inf((head, [["1.0", "nan"]]), allowed=("b",)) == []


# ------------------------------------------------------ monotone_qvalues

QHEAD = ["score", "q"]


def test_monotone_qvalues():
  rows = [["3.0", "0.0"], ["2.0", "0.1"], ["2.0", "0.1"], ["1.0", "0.5"]]
  assert inv.monotone_qvalues((QHEAD, rows), "q", "score") == []
  rows[3][1] = "0.05"  # worse score, smaller q-value
  assert inv.monotone_qvalues((QHEAD, rows), "q", "score")


def test_monotone_qvalues_ties_and_direction():
  # A tied group may hold different q-values; the next group may not go
  # below the largest of them.
  rows = [["2.0", "0.1"], ["2.0", "0.2"], ["1.0", "0.15"]]
  assert inv.monotone_qvalues((QHEAD, rows), "q", "score")
  # Lower is better (for example a p-value).
  rows = [["0.001", "0.0"], ["0.01", "0.2"]]
  assert inv.monotone_qvalues((QHEAD, rows), "q", "score",
                              higher_is_better=False) == []
  assert inv.monotone_qvalues((QHEAD, rows), "q", "score")


# ---------------------------------------------------------- precursor_mz

MZHEAD = ["spectrum precursor m/z", "spectrum neutral mass", "charge"]


def test_precursor_mz():
  s = 1000.5
  rows = [[f"{(s + 2 * PROTON) / 2:.8f}", f"{s:.8f}", "2"]]
  assert inv.precursor_mz((MZHEAD, rows)) == []
  rows = [[f"{(s + 2 * PROTON) / 2 + 2e-6:.8f}", f"{s:.8f}", "2"]]
  assert inv.precursor_mz((MZHEAD, rows))


def test_precursor_mz_rounded_output():
  # 4 decimals each: allow 5e-5 for the m/z plus 5e-5/z for the mass.
  s = 1488.84275
  mz = s + PROTON
  rows = [[f"{mz:.4f}", f"{s:.4f}", "1"]]
  assert inv.precursor_mz((MZHEAD, rows)) == []
  rows = [[f"{mz + 2e-4:.4f}", f"{s:.4f}", "1"]]
  assert inv.precursor_mz((MZHEAD, rows))


# ---------------------------------------------------------- peptide_mass

TIDE = ["sequence", "modifications", "peptide mass"]
STATIC = {"C": 57.021464}


def test_peptide_mass_tide():
  m = mass("PEPCK", STATIC["C"])
  rows = [["PEPCK", "4_S_57.0215", f"{m:.8f}"]]
  args = dict(seq_col="sequence", mods_col="modifications")
  assert inv.peptide_mass((TIDE, rows), "peptide mass", STATIC, **args) == []
  rows[0][2] = f"{m + 2e-6:.8f}"
  assert inv.peptide_mass((TIDE, rows), "peptide mass", STATIC, **args)
  # Variable mods come from the cell.
  rows = [["PEPMK", "4_V_15.9949", f"{mass('PEPMK', 15.9949):.8f}"]]
  assert inv.peptide_mass((TIDE, rows), "peptide mass", STATIC, **args) == []


def test_peptide_mass_static_only_and_pin():
  m = mass("ACK", STATIC["C"])
  head = ["sequence", "peptide mass"]
  assert inv.peptide_mass((head, [["ACK", f"{m:.8f}"]]), "peptide mass",
                          STATIC, seq_col="sequence") == []
  head = ["Peptide", "CalcMass"]
  rows = [["K.AC[15.9949]K.-", f"{m + 15.9949 + PROTON:.8f}"]]
  assert inv.peptide_mass((head, rows), "CalcMass", STATIC,
                          pin_peptide_col="Peptide", plus_proton=True) == []
  rows[0][1] = f"{m + PROTON:.8f}"  # the variable mod left out
  assert inv.peptide_mass((head, rows), "CalcMass", STATIC,
                          pin_peptide_col="Peptide", plus_proton=True)


def test_peptide_mass_unknown_residue_fails():
  head = ["sequence", "peptide mass"]
  assert inv.peptide_mass((head, [["PEPXK", "500.0"]]), "peptide mass", {},
                          seq_col="sequence")


# ---------------------------------------------------------- symmetry

TIDE_HEAD = ["scan", "charge", "spectrum neutral mass", "peptide mass",
             "delta_cn", "delta_lcn", "xcorr score", "tailor score",
             "b/y ions matched", "b/y ions total", "b/y ions fraction",
             "xcorr rank", "distinct matches/spectrum", "sequence",
             "target/decoy"]
PIN_HEAD = ["SpecId", "Label", "ScanNr", "ExpMass", "CalcMass", "deltLCn",
            "deltCn", "XCorr", "TailorScore", "byIonsMatched", "byIonsTotal",
            "byIonsFraction", "PepLen", "Charge1", "Charge2", "Charge3",
            "lnNumDSP", "dM", "absdM", "Peptide"]


def _tide_row(label, seq, distinct="2"):
  s, m = 1000.5, mass(seq)
  return ["7", "2", f"{s:.8f}", f"{m:.8f}", "0.1", "0.2", "1.5", "0.9",
          "3", "12", "0.25000000", "1", distinct, seq, label]


def _pin_row(label, seq, distinct=2):
  s, m = 1000.5, mass(seq)
  name = "target" if label == "1" else "decoy"
  dm = (s - m) / 2
  return [f"{name}_0_7_2_1", label, "7", f"{s + PROTON:.4f}",
          f"{m + PROTON:.4f}", "0.2", "0.1", "1.5", "0.9", "3", "12", "0.25",
          str(len(seq)), "0", "1", "0", f"{math.log(distinct):.8f}",
          f"{dm:.8f}", f"{abs(dm):.8f}", f"K.{seq}.R"]


def _symmetry_tables(pin_decoy_row=None):
  target = (TIDE_HEAD, [_tide_row("target", "PEPTIDEK")])
  decoy = (TIDE_HEAD, [_tide_row("decoy", "PEDITPEK")])
  pin = (PIN_HEAD, [_pin_row("1", "PEPTIDEK"),
                    pin_decoy_row or _pin_row("-1", "PEDITPEK")])
  return pin, target, decoy


def test_pin_symmetry_clean():
  assert inv.pin_symmetry(*_symmetry_tables()) == []


def test_pin_symmetry_decoy_feature_derived_differently():
  # lnNumDSP from a different count for the decoy (as in #573).
  bad = _pin_row("-1", "PEDITPEK", distinct=5)
  out = inv.pin_symmetry(*_symmetry_tables(bad))
  assert out and all(m.startswith("decoy") for m in out)
  assert any("lnNumDSP" in m for m in out)


def test_pin_symmetry_decoy_uses_target_count():
  # #573: the decoy file reports 3 candidates and the target file 2. The
  # pin must give the decoy ln(2), the target count, not its own ln(3).
  target = (TIDE_HEAD, [_tide_row("target", "PEPTIDEK", distinct="2")])
  decoy = (TIDE_HEAD, [_tide_row("decoy", "PEDITPEK", distinct="3")])
  good = (PIN_HEAD, [_pin_row("1", "PEPTIDEK", 2),
                     _pin_row("-1", "PEDITPEK", 2)])
  assert inv.pin_symmetry(good, target, decoy) == []
  own = (PIN_HEAD, [_pin_row("1", "PEPTIDEK", 2),
                    _pin_row("-1", "PEDITPEK", 3)])
  out = inv.pin_symmetry(own, target, decoy)
  assert len(out) == 1 and out[0].startswith("decoy")
  assert "lnNumDSP" in out[0]


def test_pin_symmetry_decoy_without_target_spectrum_fails():
  target = (TIDE_HEAD, [])
  decoy = (TIDE_HEAD, [_tide_row("decoy", "PEDITPEK")])
  pin = (PIN_HEAD, [_pin_row("-1", "PEDITPEK")])
  out = inv.pin_symmetry(pin, target, decoy)
  assert any("no target row for its spectrum" in m for m in out)


def test_pin_symmetry_missing_column_fails():
  pin, target, decoy = _symmetry_tables()
  head = [c for c in pin[0] if c != "lnNumDSP"]
  rows = [[v for c, v in zip(pin[0], r) if c != "lnNumDSP"] for r in pin[1]]
  assert any("missing" in m for m in inv.pin_symmetry((head, rows), target,
                                                      decoy))


def test_tide_symmetry():
  target = (TIDE_HEAD, [_tide_row("target", "PEPTIDEK")])
  decoy = (TIDE_HEAD, [_tide_row("decoy", "PEDITPEK")])
  assert inv.tide_symmetry(target, decoy) == []
  bad = _tide_row("decoy", "PEDITPEK")
  bad[TIDE_HEAD.index("b/y ions fraction")] = "0.50000000"
  assert inv.tide_symmetry(target, (TIDE_HEAD, [bad]))
  bad = _tide_row("target", "PEDITPEK")  # wrong label in the decoy file
  assert inv.tide_symmetry(target, (TIDE_HEAD, [bad]))


# ------------------------------------------- INVARIANTS.md matches the code

def _policy_matrix():
  """Parse the matrix table in INVARIANTS.md: {output: {invariant: cell}}."""
  lines = (GOLDEN_DIR / "INVARIANTS.md").read_text().splitlines()
  start = lines.index("## Applicability matrix")
  table = [l for l in lines[start:] if l.startswith("|")]
  head = [c.strip(" `") for c in table[0].strip("|").split("|")]
  matrix = {}
  for line in table[2:]:
    cells = [c.strip() for c in line.strip("|").split("|")]
    output = cells[0].strip("`")
    row = {}
    for inv_name, cell in zip(head[1:], cells[1:]):
      if cell.startswith("n/a"):
        row[inv_name] = on_golden.NA
      elif cell.startswith("xfail"):
        row[inv_name] = "xfail " + re.search(r"#\w+", cell).group(0)
      else:
        row[inv_name] = cell
    matrix[output] = row
  return matrix


def test_invariants_md_matches_matrix():
  assert _policy_matrix() == on_golden.MATRIX
