"""pytest setup for the golden-output tests.

  pytest test/golden --crux <path-to-crux>        compare with golden files
  pytest test/golden --crux <path> --update-golden rewrite the golden files

--crux falls back to the CRUX environment variable. The comparator
self-tests (test_compare.py) don't need Crux.
"""
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from compare import compare_files

GOLDEN_DIR = Path(__file__).resolve().parent
REPO = GOLDEN_DIR.parent.parent
SMOKE_DATA = REPO / "test" / "smoke-tests"
EXPECTED = GOLDEN_DIR / "expected"


def platform_id():
  """linux, darwin-arm64, darwin-x86_64 or win32 (see PLATFORMS.md).

  CRUX_GOLDEN_PLATFORM overrides it, to check a platform's expected
  failures from another machine.
  """
  if os.environ.get("CRUX_GOLDEN_PLATFORM"):
    return os.environ["CRUX_GOLDEN_PLATFORM"]
  if sys.platform == "darwin":
    machine = platform.machine().lower()
    return "darwin-arm64" if machine in ("arm64", "aarch64") else \
        "darwin-x86_64"
  if sys.platform.startswith("win"):
    return "win32"
  return sys.platform


PLATFORMS = ("linux", "darwin-arm64", "darwin-x86_64", "win32")

# Known platform differences: (platform, test id) -> issue. Each is a strict
# expected failure on that platform only; every other platform must pass.
# Mirrors the table in PLATFORMS.md (test_platforms.py checks they agree).
PLATFORM_XFAIL = {
    ("darwin-arm64", "test_tide_pipeline_golden[tide-search.target.txt]"): "#784",
    ("darwin-arm64", "test_tide_pipeline_golden[tide-search.decoy.txt]"): "#784",
    ("darwin-arm64", "test_tide_pipeline_golden[assign-confidence.target.txt]"): "#784",
    ("darwin-arm64", "test_tide_pipeline_golden[make-pin.pin]"): "#784",
    ("darwin-x86_64", "test_tide_pipeline_golden[tide-search.target.txt]"): "#784",
    ("darwin-x86_64", "test_tide_pipeline_golden[tide-search.decoy.txt]"): "#784",
    ("darwin-x86_64", "test_tide_pipeline_golden[assign-confidence.target.txt]"): "#784",
    ("darwin-x86_64", "test_tide_pipeline_golden[make-pin.pin]"): "#784",
    ("darwin-arm64", "test_k562_pipeline_golden[tide-search.target.txt]"): "#784",
    ("darwin-arm64", "test_k562_pipeline_golden[tide-search.decoy.txt]"): "#784",
    ("darwin-arm64", "test_k562_pipeline_golden[make-pin.pin]"): "#784",
    ("darwin-arm64", "test_k562_pipeline_golden[percolator.target.psms.txt]"): "#784",
    ("darwin-x86_64", "test_k562_pipeline_golden[tide-search.target.txt]"): "#784",
    ("darwin-x86_64", "test_k562_pipeline_golden[tide-search.decoy.txt]"): "#784",
    ("darwin-x86_64", "test_k562_pipeline_golden[make-pin.pin]"): "#784",
    ("darwin-x86_64", "test_k562_pipeline_golden[percolator.target.psms.txt]"): "#784",
    ("win32", "test_tide_pipeline_golden[tide-search.target.txt]"): "#785",
    ("win32", "test_tide_pipeline_golden[tide-search.decoy.txt]"): "#785",
    ("win32", "test_tide_pipeline_golden[make-pin.pin]"): "#785",
    ("win32", "test_k562_pipeline_golden[tide-search.target.txt]"): "#788",
    ("win32", "test_k562_pipeline_golden[tide-search.decoy.txt]"): "#788",
    ("win32", "test_k562_pipeline_golden[make-pin.pin]"): "#788",
    ("win32", "test_k562_pipeline_golden[percolator.target.psms.txt]"): "#788",
}


def pytest_collection_modifyitems(config, items):
  here = platform_id()
  for item in items:
    test_id = item.nodeid.split("::", 1)[1] if "::" in item.nodeid else \
        item.nodeid
    issue = PLATFORM_XFAIL.get((here, test_id))
    if issue:
      item.add_marker(pytest.mark.xfail(
          strict=True, reason=f"{issue} (known difference on {here})"))


def pytest_report_header(config):
  return f"golden platform: {platform_id()}"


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


def run_crux_in(crux, workdir, *args):
  """Run one crux command in workdir; fail the test if it exits non-zero."""
  proc = subprocess.run([str(crux), *map(str, args)], cwd=workdir,
                        capture_output=True, text=True)
  if proc.returncode != 0:
    tail = "\n".join(proc.stderr.splitlines()[-20:])
    pytest.fail(f"crux {' '.join(map(str, args))} exited "
                f"{proc.returncode}:\n{tail}", pytrace=False)
  return proc


def copy_smoke_input(workdir, name):
  """Copy a file from test/smoke-tests into workdir; return its name.

  Inputs are passed by relative name, so no output holds a machine path.
  """
  shutil.copyfile(SMOKE_DATA / name, Path(workdir) / name)
  return name


@pytest.fixture
def run_crux(crux, tmp_path):
  """Run one crux command in tmp_path."""
  return lambda *args: run_crux_in(crux, tmp_path, *args)


@pytest.fixture
def smoke_input(tmp_path):
  """Copy a file from test/smoke-tests into tmp_path."""
  return lambda name: copy_smoke_input(tmp_path, name)


# The tide-search pipeline that the golden and invariant tests share. Its
# parameters are pinned so the output is reproducible: with more than one
# thread, tide-search writes the same rows in a different order (#780), and
# --mass-precision 8 writes masses finely enough for the 1e-6 Da tolerance.
# assign-confidence and make-pin don't accept --mass-precision.
TIDE_STATIC_MODS = {"C": 57.02146}  # tide-index's default mods-spec
TIDE_PIPELINE = [
    ("tide-index", "--seed", "1", "--output-dir", "index-out",
     "small-yeast.fasta", "small-yeast-index"),
    ("tide-search", "--num-threads", "1", "--mass-precision", "8",
     "--output-dir", "search-out", "demo.ms2", "small-yeast-index"),
    ("assign-confidence", "--output-dir", "ac-out",
     "search-out/tide-search.target.txt"),
    ("make-pin", "--output-dir", "pin-out",
     "search-out/tide-search.target.txt",
     "search-out/tide-search.decoy.txt"),
]
TIDE_OUTPUTS = {
    "tide-search.target.txt": "search-out/tide-search.target.txt",
    "tide-search.decoy.txt": "search-out/tide-search.decoy.txt",
    "assign-confidence.target.txt": "ac-out/assign-confidence.target.txt",
    "make-pin.pin": "pin-out/make-pin.pin",
}


@pytest.fixture(scope="session")
def tide_pipeline(crux, tmp_path_factory):
  """Run the pipeline once per session; return {output name: path}."""
  workdir = tmp_path_factory.mktemp("tide-pipeline")
  for name in ("small-yeast.fasta", "demo.ms2"):
    copy_smoke_input(workdir, name)
  for args in TIDE_PIPELINE:
    run_crux_in(crux, workdir, *args)
  return {name: workdir / rel for name, rel in TIDE_OUTPUTS.items()}


# A second pipeline whose target and decoy candidate counts really differ
# (#573): the full K562 mzML against the human FASTA. tide-index can't make
# decoys for 17 low-complexity peptides, so at least one spectrum has one
# fewer decoy candidate than target candidates. --top-match 1 keeps the
# outputs small; crux percolator runs make-pin itself, with a fixed seed.
K562_INPUTS = ("lfq-pipeline-human.fasta",
               "20100614_Velos1_TaGe_SA_K562_3.mzML")
K562_PIPELINE = [
    ("tide-index", "--seed", "1", "--output-dir", "index-out",
     "lfq-pipeline-human.fasta", "human-index"),
    ("tide-search", "--num-threads", "1", "--mass-precision", "8",
     "--top-match", "1", "--output-dir", "search-out",
     "20100614_Velos1_TaGe_SA_K562_3.mzML", "human-index"),
    ("make-pin", "--output-dir", "pin-out",
     "search-out/tide-search.target.txt",
     "search-out/tide-search.decoy.txt"),
    ("percolator", "--seed", "1", "--output-dir", "percolator-out",
     "search-out/tide-search.target.txt"),
]
K562_OUTPUTS = {
    "tide-search.target.txt": "search-out/tide-search.target.txt",
    "tide-search.decoy.txt": "search-out/tide-search.decoy.txt",
    "make-pin.pin": "pin-out/make-pin.pin",
    "percolator.target.psms.txt": "percolator-out/percolator.target.psms.txt",
}


@pytest.fixture(scope="session")
def k562_pipeline(crux, tmp_path_factory):
  """Run the K562 pipeline once per session; return {output name: path}."""
  workdir = tmp_path_factory.mktemp("k562-pipeline")
  for name in K562_INPUTS:
    copy_smoke_input(workdir, name)
  for args in K562_PIPELINE:
    run_crux_in(crux, workdir, *args)
  outputs = {name: workdir / rel for name, rel in K562_OUTPUTS.items()}
  outputs["workdir"] = workdir
  return outputs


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
