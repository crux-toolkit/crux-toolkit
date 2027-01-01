"""Run each scientific invariant on each golden output it applies to.

MATRIX mirrors the applicability matrix in INVARIANTS.md (a test checks
that they agree). The checks run on the output the current binary just
wrote, not on the golden file. A known violation is a strict expected
failure that names its issue: when the fix lands, the run fails until the
marker is removed here and in INVARIANTS.md.
"""
import pytest

import invariants as inv
from compare import read_table
from conftest import TIDE_STATIC_MODS

INVARIANTS = ("no_nan_inf", "target_decoy_symmetry", "monotone_qvalues",
              "peptide_mass", "precursor_mz")
OUTPUTS = ("tide-search tsv", "assign-confidence tsv", "make-pin pin",
           "make-pin pin (K562)", "percolator psms tsv (K562)")
# Which session pipeline (conftest.py) writes each output.
PIPELINE = {"tide-search tsv": "tide_pipeline",
            "assign-confidence tsv": "tide_pipeline",
            "make-pin pin": "tide_pipeline",
            "make-pin pin (K562)": "k562_pipeline",
            "percolator psms tsv (K562)": "k562_pipeline"}

# Peptide masses are 1e-5 to 1.5e-4 Da off full-precision values: Crux's
# residue table has 5 decimals, and make-pin computes CalcMass in single
# precision.
MASS_ISSUE = "#782"

APPLIES = "applies"
NA = "n/a"


def xfail(issue):
  return f"xfail {issue}"


MATRIX = {
    "tide-search tsv": {
        "no_nan_inf": APPLIES,
        "target_decoy_symmetry": APPLIES,
        "monotone_qvalues": NA,
        "peptide_mass": xfail(MASS_ISSUE),
        "precursor_mz": APPLIES,
    },
    "assign-confidence tsv": {
        "no_nan_inf": APPLIES,
        "target_decoy_symmetry": NA,
        "monotone_qvalues": APPLIES,
        "peptide_mass": xfail(MASS_ISSUE),
        "precursor_mz": APPLIES,
    },
    "make-pin pin": {
        "no_nan_inf": APPLIES,
        "target_decoy_symmetry": APPLIES,
        "monotone_qvalues": NA,
        "peptide_mass": xfail(MASS_ISSUE),
        "precursor_mz": NA,
    },
    "make-pin pin (K562)": {
        "no_nan_inf": APPLIES,
        # Fixed by #573: decoys get the target candidate count.
        "target_decoy_symmetry": APPLIES,
        "monotone_qvalues": NA,
        "peptide_mass": xfail(MASS_ISSUE),
        "precursor_mz": NA,
    },
    "percolator psms tsv (K562)": {
        "no_nan_inf": APPLIES,
        "target_decoy_symmetry": NA,
        "monotone_qvalues": APPLIES,
        "peptide_mass": NA,
        "precursor_mz": NA,
    },
}


def _tables(paths):
  return {name: read_table(path) for name, path in paths.items()
          if name != "workdir"}


def run_check(output, invariant, t):
  """The violations of one invariant on one output; t: {file: table}."""
  target, decoy = t["tide-search.target.txt"], t["tide-search.decoy.txt"]
  ac, pin = t.get("assign-confidence.target.txt"), t["make-pin.pin"]
  static = TIDE_STATIC_MODS
  if output == "tide-search tsv":
    if invariant == "no_nan_inf":
      return inv.no_nan_inf(target) + inv.no_nan_inf(decoy)
    if invariant == "target_decoy_symmetry":
      return inv.tide_symmetry(target, decoy)
    if invariant == "peptide_mass":
      return [m for tbl in (target, decoy) for m in inv.peptide_mass(
          tbl, "peptide mass", static, seq_col="sequence",
          mods_col="modifications")]
    if invariant == "precursor_mz":
      return inv.precursor_mz(target) + inv.precursor_mz(decoy)
  if output == "assign-confidence tsv":
    if invariant == "no_nan_inf":
      return inv.no_nan_inf(ac)
    if invariant == "monotone_qvalues":
      # assign-confidence picks tailor score for tide-search input (its
      # log: "Automatically detected score type: tailor score").
      return inv.monotone_qvalues(ac, "tdc q-value", "tailor score")
    if invariant == "peptide_mass":
      return inv.peptide_mass(ac, "peptide mass", static, seq_col="sequence")
    if invariant == "precursor_mz":
      return inv.precursor_mz(ac)
  if output == "make-pin pin (K562)":
    output = "make-pin pin"  # the same checks, on the K562 pipeline
  if output == "percolator psms tsv (K562)":
    perc = t["percolator.target.psms.txt"]
    if invariant == "no_nan_inf":
      return inv.no_nan_inf(perc)
    if invariant == "monotone_qvalues":
      return inv.monotone_qvalues(perc, "q-value", "score")
  if output == "make-pin pin":
    if invariant == "no_nan_inf":
      return inv.no_nan_inf(pin, allowed=inv.PIN_NAN_ALLOWED)
    if invariant == "target_decoy_symmetry":
      return inv.pin_symmetry(pin, target, decoy)
    if invariant == "peptide_mass":
      return inv.peptide_mass(pin, "CalcMass", static,
                              pin_peptide_col="Peptide", plus_proton=True)
  raise AssertionError(f"no check wired for {output} / {invariant}")


CASES = []
for _output in OUTPUTS:
  for _invariant in INVARIANTS:
    _cell = MATRIX[_output][_invariant]
    if _cell == NA:
      continue
    _marks = ([pytest.mark.xfail(strict=True, reason=_cell.split(" ", 1)[1])]
              if _cell.startswith("xfail") else [])
    CASES.append(pytest.param(_output, _invariant, marks=_marks,
                              id=f"{_output}-{_invariant}"))


@pytest.mark.parametrize("output,invariant", CASES)
def test_invariant(request, output, invariant):
  paths = request.getfixturevalue(PIPELINE[output])
  violations = run_check(output, invariant, _tables(paths))
  if violations:
    shown = "\n".join(violations[:10])
    more = (f"\n... and {len(violations) - 10} more"
            if len(violations) > 10 else "")
    pytest.fail(f"{invariant} on {output}: {len(violations)} "
                f"violation(s):\n{shown}{more}", pytrace=False)
