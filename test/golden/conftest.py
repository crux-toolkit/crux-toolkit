"""pytest setup for the golden-output tests.

  pytest test/golden --crux <path-to-crux>        compare with golden files
  pytest test/golden --crux <path> --update-golden rewrite the golden files

--crux falls back to the CRUX environment variable. The comparator
self-tests (test_compare.py) don't need Crux.
"""
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from compare import compare_files

GOLDEN_DIR = Path(__file__).resolve().parent
REPO = GOLDEN_DIR.parent.parent
SMOKE_DATA = REPO / "test" / "smoke-tests"
EXPECTED = GOLDEN_DIR / "expected"


def pytest_addoption(parser):
  parser.addoption("--crux", default=os.environ.get("CRUX"),
                   help="path to the crux binary (default: $CRUX)")
  parser.addoption("--update-golden", action="store_true",
                   help="rewrite the golden files instead of comparing")


@pytest.fixture(scope="session")
def crux(request):
  path = request.config.getoption("--crux")
  if not path:
    pytest.fail("No crux binary: pass --crux <path> or set CRUX.",
                pytrace=False)
  path = Path(path).resolve()
  if not (path.is_file() and os.access(path, os.X_OK)):
    pytest.fail(f"--crux {path} is not an executable file.", pytrace=False)
  return path


@pytest.fixture
def run_crux(crux, tmp_path):
  """Run one crux command in tmp_path; fail the test if it exits non-zero."""

  def run(*args):
    proc = subprocess.run([str(crux), *map(str, args)], cwd=tmp_path,
                          capture_output=True, text=True)
    if proc.returncode != 0:
      tail = "\n".join(proc.stderr.splitlines()[-20:])
      pytest.fail(f"crux {' '.join(map(str, args))} exited "
                  f"{proc.returncode}:\n{tail}", pytrace=False)
    return proc

  return run


@pytest.fixture
def smoke_input(tmp_path):
  """Copy a file from test/smoke-tests into tmp_path; return its name.

  Inputs are passed by relative name, so no output holds a machine path.
  """

  def copy(name):
    shutil.copyfile(SMOKE_DATA / name, tmp_path / name)
    return name

  return copy


@pytest.fixture
def golden(request):
  """Compare an output file with its golden file (or rewrite the golden)."""
  update = request.config.getoption("--update-golden")

  def check(actual, golden_name, columns):
    expected = EXPECTED / golden_name
    if update:
      expected.parent.mkdir(parents=True, exist_ok=True)
      shutil.copyfile(actual, expected)
      return
    if not expected.is_file():
      pytest.fail(f"No golden file {expected}; create it with "
                  f"--update-golden.", pytrace=False)
    diffs = compare_files(actual, expected, columns, name=golden_name)
    if diffs:
      shown = "\n".join(diffs[:20])
      more = f"\n... and {len(diffs) - 20} more" if len(diffs) > 20 else ""
      pytest.fail(f"{len(diffs)} difference(s) from the golden file:\n"
                  f"{shown}{more}", pytrace=False)

  return check
