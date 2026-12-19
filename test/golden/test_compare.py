"""Self-tests of the comparator: each tolerance class must catch a change.

These don't run Crux. Each perturbs one value in a small in-memory table.
"""
import re

import pytest

import columns
from compare import Column, compare_tables, tolerance
from conftest import GOLDEN_DIR

HEAD = ["seq", "charge", "mass", "score", "q"]
COLS = {"seq": Column("exact"), "charge": Column("exact"),
        "mass": Column("abs_da"), "score": Column("rel"),
        "q": Column("qvalue")}
ROWS = [["PEPTIDE", "2", "799.35996012", "2.50000000", "0.01000000"],
        ["ELVISK", "3", "701.41220000", "1.25000000", "0.02000000"],
        ["SAMPLER", "2", "772.38210000", "0.00012345", "0.03000000"]]


def diffs(rows, head=HEAD, cols=COLS):
  return compare_tables((head, rows), (HEAD, ROWS), cols)


def changed(row, col, value):
  rows = [list(r) for r in ROWS]
  rows[row][HEAD.index(col)] = value
  return rows


def test_identical_tables_pass():
  assert diffs([list(r) for r in ROWS]) == []


@pytest.mark.parametrize("col,value", [("seq", "PEPTIDF"), ("charge", "3")])
def test_exact_change_fails(col, value):
  assert diffs(changed(0, col, value))


def test_abs_da_boundary():
  assert diffs(changed(0, "mass", "799.35996102")) == []  # +0.9e-6 Da
  assert diffs(changed(0, "mass", "799.35996122"))        # +1.1e-6 Da


def test_rel_boundary():
  # 2.5 * 1e-6 = 2.5e-6 allowed
  assert diffs(changed(0, "score", "2.50000225")) == []   # 0.9e-6 relative
  assert diffs(changed(0, "score", "2.50000275"))         # 1.1e-6 relative


def test_rel_rounded_output_rule():
  # 0.00012345 has 8 decimals: tolerance is 5e-9, not 1.2e-10.
  assert tolerance("rel", "0.00012345") == pytest.approx(5e-9)
  assert diffs(changed(2, "score", "0.00012345")) == []
  assert diffs(changed(2, "score", "0.00012346"))


def test_qvalue_within_rel_passes():
  assert diffs(changed(1, "q", "0.02000001")) == []


def test_qvalue_rank_order_change_fails():
  # Two q-values 1e-8 apart (tolerance 2e-8 each): swapping them keeps
  # every cell within tolerance, but the rank order changes.
  head, cols = ["q"], {"q": Column("qvalue")}
  golden = [["0.02000000"], ["0.02000001"]]
  swapped = [["0.02000001"], ["0.02000000"]]
  out = compare_tables((head, swapped), (head, golden), cols)
  assert out and all("rank order" in d for d in out)
  # A tie that stays a tie passes.
  tie = [["0.02000000"], ["0.02000000"]]
  assert compare_tables((head, tie), (head, tie), cols) == []


@pytest.mark.parametrize("value", ["nan", "-nan", "inf", "NaN"])
def test_nan_fails_unless_allowed(value):
  assert diffs(changed(0, "score", value))
  allowed = dict(COLS, score=Column("rel", allow_nan=True))
  rows = changed(0, "score", value)
  # Allowed, but only if the golden file has the same value.
  assert compare_tables((HEAD, rows), (HEAD, rows), allowed) == []
  assert compare_tables((HEAD, rows), (HEAD, ROWS), allowed)


def test_missing_row_fails():
  assert any("rows" in d for d in diffs([list(r) for r in ROWS[:-1]]))


def test_reordered_columns_fail():
  head = ["charge", "seq", "mass", "score", "q"]
  rows = [[r[1], r[0], *r[2:]] for r in ROWS]
  assert any("columns differ" in d for d in diffs(rows, head=head))


def test_unknown_column_fails():
  cols = {k: v for k, v in COLS.items() if k != "score"}
  assert any("no tolerance class" in d for d in diffs(
      [list(r) for r in ROWS], cols=cols))


def test_unknown_class_rejected():
  with pytest.raises(ValueError):
    Column("loose")


def _policy_tables():
  """Parse the column tables in TOLERANCES.md: {heading: {col: cls}}."""
  tables, heading = {}, None
  for line in (GOLDEN_DIR / "TOLERANCES.md").read_text().splitlines():
    if line.startswith("### "):
      heading = line[4:].strip()
      tables[heading] = {}
    m = re.match(r"\|\s*`([^`]+)`\s*\|\s*`(\w+)`( \(NaN allowed\))?\s*\|",
                 line)
    if heading and m:
      tables[heading][m.group(1)] = Column(m.group(2), bool(m.group(3)))
  return tables


def test_tolerances_md_matches_columns_py():
  assert _policy_tables() == columns.TABLES
