"""PLATFORMS.md and PLATFORM_XFAIL in conftest.py must agree."""
import re

from conftest import GOLDEN_DIR, PLATFORM_XFAIL, PLATFORMS, platform_id


def _policy_rows():
  text = (GOLDEN_DIR / "PLATFORMS.md").read_text()
  table = text.split("## Expected failures", 1)[1]
  rows = {}
  for line in table.splitlines():
    m = re.match(r"\|\s*`([^`]+)`\s*\|\s*`([^`]+)`\s*\|\s*(#\d+)\s*\|", line)
    if m:
      rows[(m.group(1), m.group(2))] = m.group(3)
  return rows


def test_platforms_md_matches_conftest():
  assert _policy_rows() == PLATFORM_XFAIL


def test_platform_ids_known():
  assert platform_id() in PLATFORMS
  assert all(p in PLATFORMS for p, _ in PLATFORM_XFAIL)
