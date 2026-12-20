"""Compare a tab-delimited Crux output with its golden file.

Each column has a tolerance class (see TOLERANCES.md):

  exact   the text must be identical
  abs_da  |actual - expected| <= 1e-6 (masses, Da or m/z)
  rel     |actual - expected| <= 1e-6 * |expected| (scores)
  qvalue  rel, and the rows' rank order by this column must be identical

For abs_da, rel and qvalue, a value can never be closer than its written
precision allows, so the tolerance is never less than half a unit in the
last decimal written in the golden file (the rounded-output rule).

NaN or Inf in any cell is a failure, unless the column allows it; then the
other file must have the same NaN or Inf.

compare_files() returns a list of difference messages; empty means equal.
"""
import csv
import math
from dataclasses import dataclass

ABS_DA = 1e-6
REL = 1e-6
CLASSES = ("exact", "abs_da", "rel", "qvalue")


@dataclass(frozen=True)
class Column:
  cls: str
  allow_nan: bool = False

  def __post_init__(self):
    if self.cls not in CLASSES:
      raise ValueError(f"unknown tolerance class {self.cls!r}")


def read_table(path):
  """Return (header, rows) of a tab-delimited file."""
  with open(path, newline="") as f:
    rows = [[cell.rstrip("\r") for cell in row]
            for row in csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)]
  if not rows:
    return [], []
  return rows[0], rows[1:]


def _float(text):
  try:
    return float(text)
  except ValueError:
    return None


def _non_finite(text):
  value = _float(text)
  return value is not None and not math.isfinite(value)


def _written_half_unit(text):
  """Half a unit in the last decimal written in text (0 if none)."""
  mantissa = text.lower().split("e")[0]
  if "." not in mantissa:
    return 0.0
  decimals = len(mantissa.split(".")[1])
  exponent = int(text.lower().split("e")[1]) if "e" in text.lower() else 0
  return 0.5 * 10.0 ** (exponent - decimals)


def tolerance(cls, expected_text):
  """The allowed absolute difference for one golden value."""
  expected = float(expected_text)
  tol = ABS_DA if cls == "abs_da" else REL * abs(expected)
  return max(tol, _written_half_unit(expected_text))


def _ranks(values):
  """Dense ranks of floats, so that ties get the same rank."""
  order = sorted(set(values))
  index = {v: i for i, v in enumerate(order)}
  return [index[v] for v in values]


def fold_trailing(header, rows):
  """Percolator pin files list a PSM's proteins as extra tab-separated
  cells after the last column, Proteins. Fold them back into that column
  (joined by tabs), so every row has one cell per column."""
  if not header or header[-1] != "Proteins":
    return header, rows
  n = len(header)
  return header, [row[:n - 1] + ["\t".join(row[n - 1:])]
                  if len(row) > n else row for row in rows]


def compare_tables(actual, expected, columns, name="output"):
  """Compare two (header, rows) tables. Return a list of messages."""
  a_head, a_rows = fold_trailing(*actual)
  e_head, e_rows = fold_trailing(*expected)
  diffs = []
  if a_head != e_head:
    return [f"{name}: columns differ:\n  actual:   {a_head}\n"
            f"  expected: {e_head}"]
  unknown = [c for c in e_head if c not in columns]
  if unknown:
    return [f"{name}: no tolerance class for columns {unknown}; add them to "
            f"columns.py and TOLERANCES.md"]
  if len(a_rows) != len(e_rows):
    diffs.append(f"{name}: {len(a_rows)} rows, expected {len(e_rows)}")
  for r, (a_row, e_row) in enumerate(zip(a_rows, e_rows), start=2):
    if len(a_row) != len(e_head) or len(e_row) != len(e_head):
      diffs.append(f"{name} line {r}: {len(a_row)} cells, expected "
                   f"{len(e_row)}")
      continue
    for col, a, e in zip(e_head, a_row, e_row):
      msg = _compare_cell(columns[col], a, e)
      if msg:
        diffs.append(f"{name} line {r}, column {col!r}: actual {a!r}, "
                     f"expected {e!r} ({msg})")
  for col in e_head:
    if columns[col].cls == "qvalue" and len(a_rows) == len(e_rows):
      i = e_head.index(col)
      try:
        a_vals = [float(row[i]) for row in a_rows]
        e_vals = [float(row[i]) for row in e_rows]
      except (ValueError, IndexError):
        continue  # already reported cell by cell
      if _ranks(a_vals) != _ranks(e_vals):
        diffs.append(f"{name}, column {col!r}: rank order of the rows "
                     f"differs from the golden file (class qvalue)")
  return diffs


def _compare_cell(column, a, e):
  if _non_finite(a) or _non_finite(e):
    if not column.allow_nan:
      return "NaN/Inf is not allowed in this column"
    return None if a.lower() == e.lower() else "NaN/Inf differs"
  if column.cls == "exact":
    return None if a == e else "class exact"
  a_val, e_val = _float(a), _float(e)
  if a_val is None or e_val is None:
    return None if a == e else f"class {column.cls}: not a number"
  tol = tolerance(column.cls, e)
  diff = abs(a_val - e_val)
  # A relative slack of 1e-9 absorbs the binary rounding of the decimal
  # text, so a value exactly on the tolerance passes.
  if diff > tol * (1 + 1e-9) + 1e-15:
    return f"class {column.cls}: |diff| {diff:.3g} > tolerance {tol:.3g}"
  return None


def compare_files(actual_path, expected_path, columns, name=None):
  return compare_tables(read_table(actual_path), read_table(expected_path),
                        columns, name or str(expected_path))
