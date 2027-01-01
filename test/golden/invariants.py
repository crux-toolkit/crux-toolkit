"""Scientific invariant checks for golden outputs (see INVARIANTS.md).

Each check takes a table, (header, rows) as compare.read_table returns it,
and returns a list of violation messages; an empty list means it holds. A
column the check needs but the table lacks is itself a violation, never a
reason to skip.

Masses use an independent reference: residue masses are computed from
elemental compositions and NIST atomic masses, not taken from Crux.
"""
import math
import re

from compare import _non_finite, _written_half_unit

# NIST monoisotopic atomic masses (Da), NIST "Atomic Weights and Isotopic
# Compositions", https://www.nist.gov/pml/atomic-weights-and-isotopic-compositions-relative-atomic-masses
ATOM = {"C": 12.0, "H": 1.00782503223, "N": 14.00307400443,
        "O": 15.99491461957, "S": 31.9720711744}
# Proton mass (Da), CODATA 2018.
PROTON = 1.007276466621

# Amino acid residues (amino acid minus H2O), by elemental composition.
_RESIDUE_FORMULA = {
    "G": "C2H3NO", "A": "C3H5NO", "S": "C3H5NO2", "P": "C5H7NO",
    "V": "C5H9NO", "T": "C4H7NO2", "C": "C3H5NOS", "L": "C6H11NO",
    "I": "C6H11NO", "N": "C4H6N2O2", "D": "C4H5NO3", "Q": "C5H8N2O2",
    "K": "C6H12N2O", "E": "C5H7NO3", "M": "C5H9NOS", "H": "C6H7N3O",
    "F": "C9H9NO", "R": "C6H12N4O", "Y": "C9H9NO2", "W": "C11H10N2O",
}


def formula_mass(formula):
  return sum(ATOM[el] * int(n or 1)
             for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula))


RESIDUE = {aa: formula_mass(f) for aa, f in _RESIDUE_FORMULA.items()}
H2O = formula_mass("H2O")

ABS_DA = 1e-6


def _col(header, name, missing):
  if name not in header:
    missing.append(name)
    return None
  return header.index(name)


def _missing_msg(missing):
  return [f"required column(s) missing: {missing}"] if missing else []


def _mass_tolerance(text, factor=1):
  """1e-6 Da, or the rounded-output allowance if that is larger."""
  return max(ABS_DA, factor * _written_half_unit(text))


# ---------------------------------------------------------------- no_nan_inf

# An unknown retention time is nan in a pin: Percolator stops on an empty
# field there (#716, #752). test_retention_time.py checks which scans have it.
PIN_NAN_ALLOWED = ("rt",)


def no_nan_inf(table, allowed=()):
  header, rows = table
  out = []
  for r, row in enumerate(rows, start=2):
    for col, cell in zip(header, row):
      if col not in allowed and _non_finite(cell):
        out.append(f"line {r}, column {col!r}: {cell!r}")
  return out


# ------------------------------------------------------- monotone_qvalues

def monotone_qvalues(table, qcol, score_col, higher_is_better=True):
  """Sorted from the best score down, q-values never decrease.

  Rows with tied scores form one group; every q-value in a group must be
  >= every q-value in a better group.
  """
  header, rows = table
  missing = []
  qi, si = _col(header, qcol, missing), _col(header, score_col, missing)
  if missing:
    return _missing_msg(missing)
  groups = {}
  for row in rows:
    groups.setdefault(float(row[si]), []).append(float(row[qi]))
  out, worst_so_far, worst_score = [], -math.inf, None
  for score in sorted(groups, reverse=higher_is_better):
    qs = groups[score]
    if min(qs) < worst_so_far:
      out.append(f"{score_col} {score}: q-value {min(qs)} is below q-value "
                 f"{worst_so_far} of the better score {worst_score}")
    if max(qs) > worst_so_far:
      worst_so_far, worst_score = max(qs), score
  return out


# ---------------------------------------------------------- precursor_mz

def precursor_mz(table, mz_col="spectrum precursor m/z",
                 mass_col="spectrum neutral mass", charge_col="charge"):
  """m/z = (S + z * proton) / z, for neutral mass S and charge z."""
  header, rows = table
  missing = []
  mi, si, zi = (_col(header, c, missing)
                for c in (mz_col, mass_col, charge_col))
  if missing:
    return _missing_msg(missing)
  out = []
  for r, row in enumerate(rows, start=2):
    z = int(row[zi])
    expected = (float(row[si]) + z * PROTON) / z
    # Both values may be rounded where they were written: allow half a
    # unit in the last decimal of each, the neutral mass's divided by z
    # because we compare in m/z units (TOLERANCES.md, rounded output).
    tol = max(ABS_DA, _written_half_unit(row[mi]) +
              _written_half_unit(row[si]) / z)
    diff = float(row[mi]) - expected
    if abs(diff) > tol:
      out.append(f"line {r}: m/z {row[mi]} but (S + z*proton)/z = "
                 f"{expected:.8f} for S={row[si]}, z={z} "
                 f"(diff {diff:.3g}, tolerance {tol:.3g})")
  return out


# ----------------------------------------------------------- peptide_mass

def tide_mods(text, sequence, static):
  """Total modification delta for a tide-search 'modifications' cell.

  Cells look like "5_S_57.0215,7_S_57.0215" (1-based position, S static or
  V variable, delta). Static deltas come from the declared parameters
  (static, e.g. {"C": 57.02146}), because the cell rounds them; variable
  deltas can only come from the cell.
  """
  total = 0.0
  for item in filter(None, text.split(",")):
    pos, kind, delta = item.split("_")
    residue = sequence[int(pos) - 1]
    if kind == "S" and residue in static:
      total += static[residue]
    else:
      total += float(delta)
  return total


def pin_peptide(text):
  """Split a pin peptide "K.PEP[15.99]TIDE.R" into (residues, mod delta)."""
  core = text.split(".", 1)[1].rsplit(".", 1)[0] if text.count(".") >= 2 \
      else text
  deltas = [float(d) for d in re.findall(r"\[([-+]?[\d.]+)\]", core)]
  return re.sub(r"\[[^\]]*\]", "", core), sum(deltas)


def peptide_mass(table, mass_col, static, seq_col=None, mods_col=None,
                 pin_peptide_col=None, plus_proton=False):
  """M = sum(residues) + H2O + sum(mod deltas), within 1e-6 Da.

  static: declared static mods, {residue: delta}, applied to every
  occurrence when the output doesn't list them (assign-confidence, pin).
  plus_proton: the column holds M + proton (pin CalcMass).
  """
  header, rows = table
  missing = []
  mi = _col(header, mass_col, missing)
  si = _col(header, seq_col, missing) if seq_col else None
  di = _col(header, mods_col, missing) if mods_col else None
  pi = _col(header, pin_peptide_col, missing) if pin_peptide_col else None
  if missing:
    return _missing_msg(missing)
  out = []
  for r, row in enumerate(rows, start=2):
    if pi is not None:
      seq, var = pin_peptide(row[pi])
      mods = var + sum(static.get(aa, 0.0) for aa in seq)
    else:
      seq = row[si]
      if di is not None:
        mods = tide_mods(row[di], seq, static)
      else:
        mods = sum(static.get(aa, 0.0) for aa in seq)
    unknown = sorted(set(seq) - set(RESIDUE))
    if unknown:
      out.append(f"line {r}: no reference mass for residue(s) {unknown} "
                 f"in {seq}")
      continue
    expected = sum(RESIDUE[aa] for aa in seq) + H2O + mods
    if plus_proton:
      expected += PROTON
    tol = _mass_tolerance(row[mi])
    diff = float(row[mi]) - expected
    if abs(diff) > tol:
      out.append(f"line {r}: {mass_col} {row[mi]} for {seq} but residues + "
                 f"H2O + mods = {expected:.8f} (diff {diff:.3g}, "
                 f"tolerance {tol:.3g})")
  return out


# -------------------------------------------------- target_decoy_symmetry

def _same(a, b, tol):
  return abs(a - b) <= tol


def tide_symmetry(target, decoy):
  """tide-search target and decoy files: the same columns, finite
  features, the right labels, and b/y ions fraction derived the same way."""
  out = []
  if target[0] != decoy[0]:
    return [f"target and decoy columns differ: {target[0]} vs {decoy[0]}"]
  header = target[0]
  missing = []
  idx = {c: _col(header, c, missing) for c in
         ("target/decoy", "b/y ions matched", "b/y ions total",
          "b/y ions fraction")}
  if missing:
    return _missing_msg(missing)
  for label, (_, rows) in (("target", target), ("decoy", decoy)):
    for r, row in enumerate(rows, start=2):
      if row[idx["target/decoy"]] != label:
        out.append(f"{label} line {r}: target/decoy is "
                   f"{row[idx['target/decoy']]!r}")
      total = int(row[idx["b/y ions total"]])
      frac = int(row[idx["b/y ions matched"]]) / total if total else 0.0
      cell = row[idx["b/y ions fraction"]]
      if not _same(float(cell), frac, max(1e-6 * frac, _written_half_unit(cell))):
        out.append(f"{label} line {r}: b/y ions fraction {cell} != "
                   f"matched/total = {frac:.8f}")
    out += [f"{label} {m}" for m in no_nan_inf((header, rows))]
  return out


# Pin features and how each is derived from the tide-search row it came
# from (the same derivation for both labels). Each entry:
#   feature: (function(tide_row_dict, pin_row_dict) -> expected, kind)
# kind "exact": equal; "rel": relative 1e-6 or the cell's rounding;
# "mass": within SYMMETRY_MASS_DA. The symmetry check asks whether the
# same formula was used for targets and decoys, not how precisely it was
# evaluated: precision is what peptide_mass and precursor_mz check. A
# wrong formula (a missing proton, a different mod) is off by far more.
SYMMETRY_MASS_DA = 1e-3
def _charge(pin):
  return int(pin["SpecId"].split("_")[-2])


PIN_DERIVATIONS = {
    "ScanNr": (lambda t, p: float(t["scan"]), "exact"),
    "ExpMass": (lambda t, p: float(t["spectrum neutral mass"]) + PROTON,
                "mass"),
    "CalcMass": (lambda t, p: float(t["peptide mass"]) + PROTON, "mass"),
    "deltCn": (lambda t, p: float(t["delta_cn"]), "rel"),
    "deltLCn": (lambda t, p: float(t["delta_lcn"]), "rel"),
    "XCorr": (lambda t, p: float(t["xcorr score"]), "rel"),
    "TailorScore": (lambda t, p: float(t["tailor score"]), "rel"),
    "byIonsMatched": (lambda t, p: float(t["b/y ions matched"]), "exact"),
    "byIonsTotal": (lambda t, p: float(t["b/y ions total"]), "exact"),
    "byIonsFraction": (lambda t, p: float(t["b/y ions fraction"]), "rel"),
    "PepLen": (lambda t, p: float(len(t["sequence"])), "exact"),
    "Charge1": (lambda t, p: float(int(t["charge"]) == 1), "exact"),
    "Charge2": (lambda t, p: float(int(t["charge"]) == 2), "exact"),
    "Charge3": (lambda t, p: float(int(t["charge"]) == 3), "exact"),
    # Both labels use the spectrum's *target* candidate count (#573): the
    # decoy file's own count can differ, and a feature that differs by
    # label lets Percolator learn the label. Filled in by pin_symmetry.
    "lnNumDSP": (lambda t, p: math.log(p["_target_count"]), "rel"),
    "dM": (lambda t, p: (float(p["ExpMass"]) - float(p["CalcMass"]))
           / _charge(p), "mass"),
    "absdM": (lambda t, p: abs(float(p["ExpMass"]) - float(p["CalcMass"]))
              / _charge(p), "mass"),
}


def pin_symmetry(pin, tide_target, tide_decoy):
  """make-pin features: finite for both labels, and each derived from its
  tide-search row in the same way for targets and decoys. lnNumDSP must
  come from the target candidate count of the spectrum for both labels."""
  header, rows = pin
  missing = [c for c in ("SpecId", "Label", *PIN_DERIVATIONS)
             if c not in header]
  if missing:
    return _missing_msg(missing)
  tide = {}
  for label, (t_head, t_rows) in (("1", tide_target), ("-1", tide_decoy)):
    for row in t_rows:
      d = dict(zip(t_head, row))
      tide[(label, d["scan"], d["charge"], d["xcorr rank"])] = d
  # The target candidate count of each spectrum (file, scan, charge).
  t_head, t_rows = tide_target
  target_count = {}
  for row in t_rows:
    d = dict(zip(t_head, row))
    target_count[(d.get("file", ""), d["scan"], d["charge"])] = float(
        d["distinct matches/spectrum"])
  out = no_nan_inf(pin, allowed=PIN_NAN_ALLOWED)
  counts = {"1": 0, "-1": 0}
  for r, row in enumerate(rows, start=2):
    p = dict(zip(header, row))
    label = p["Label"]
    counts[label] = counts.get(label, 0) + 1
    _, _, scan, charge, rank = p["SpecId"].rsplit("_", 4)
    t = tide.get((label, scan, charge, rank))
    name = "target" if label == "1" else "decoy"
    if t is None:
      out.append(f"{name} line {r}: no tide-search row for {p['SpecId']}")
      continue
    count = target_count.get((p.get("filename", t.get("file", "")), scan,
                              charge))
    if count is None:
      out.append(f"{name} line {r} ({p['SpecId']}): no target row for its "
                 f"spectrum, so no target candidate count")
      continue
    p["_target_count"] = count
    for feature, (derive, kind) in PIN_DERIVATIONS.items():
      cell = p[feature]
      expected = derive(t, p)
      if kind == "exact":
        ok = float(cell) == expected
      elif kind == "mass":
        ok = _same(float(cell), expected, SYMMETRY_MASS_DA)
      else:
        tol = max(1e-6 * abs(expected), _written_half_unit(cell))
        ok = _same(float(cell), expected, tol)
      if not ok:
        out.append(f"{name} line {r} ({p['SpecId']}), {feature}: "
                   f"{cell} but derived {expected:.8f}")
  if counts.get("1") != len(tide_target[1]) or \
      counts.get("-1") != len(tide_decoy[1]):
    out.append(f"pin has {counts.get('1', 0)} targets and "
               f"{counts.get('-1', 0)} decoys; tide-search has "
               f"{len(tide_target[1])} and {len(tide_decoy[1])}")
  return out
