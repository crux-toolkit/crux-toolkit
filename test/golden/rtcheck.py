"""Check retention times in Crux outputs against the spectrum file, by scan.

The spectrum file is read here with the standard library only, so the check
doesn't depend on any of Crux's readers. A scan without a retention time
must be reported as unknown, never as 0 or another number (#716, #752).

Retention times are in minutes here, as in Crux's tab-delimited and pin
files (#753). Compare mzTab and pepXML, which use seconds, with in_seconds().
"""
import xml.etree.ElementTree as ET

from compare import REL, _float

# How each kind of output writes an unknown retention time. Percolator
# stops on an empty field in a pin.
UNKNOWN = ""
UNKNOWN_IN_PIN = "nan"


class Mismatch(AssertionError):
  """A retention time is wrong. The xfail markers accept only this error,
  so a crash or a missing file is still a failure."""


def read_ms2(path):
  """Return {scan: retention time in minutes, or None if absent}."""
  times, scan = {}, None
  with open(path) as f:
    for line in f:
      if line.startswith("S\t"):
        scan = int(line.split("\t")[1])
        times[scan] = None
      elif line.startswith("I\tRTime\t"):
        times[scan] = float(line.split("\t")[2])
  return times


def read_mzml(path):
  """As read_ms2, from 'scan start time' (MS:1000016), which must be in
  minutes."""
  ns = "{http://psi.hupo.org/ms/mzml}"
  times = {}
  for _, spectrum in ET.iterparse(path):
    if spectrum.tag != ns + "spectrum":
      continue
    scan = int(spectrum.get("id").rsplit("scan=", 1)[1])
    times[scan] = None
    for cv in spectrum.iter(ns + "cvParam"):
      if cv.get("accession") == "MS:1000016":
        if cv.get("unitName") != "minute":
          raise ValueError(f"scan {scan}: unit {cv.get('unitName')!r}")
        times[scan] = float(cv.get("value"))
    spectrum.clear()
  return times


def in_seconds(times):
  return {scan: t if t is None else t * 60 for scan, t in times.items()}


def read_mztab(outdir):
  """(scan, retention time) pairs of the target mzTab file in outdir."""
  table = [line.split("\t") for path in outdir.glob("*target*.mzTab")
           for line in path.read_text().splitlines()
           if line.startswith(("PSH", "PSM"))]
  rt, ref = (table[0].index(c) for c in ("retention_time", "spectra_ref"))
  return [(int(row[ref].rsplit("=", 1)[1]), row[rt]) for row in table[1:]]


def _half_unit(text):
  """Half a unit in the last digit written, for 12.30 as for 1.23e+01."""
  mantissa, _, exponent = text.lower().partition("e")
  decimals = len(mantissa.partition(".")[2])
  return 0.5 * 10.0 ** (int(exponent or 0) - decimals)


def differences(rows, times, unknown=UNKNOWN, slack=0.0):
  """Compare (scan, written retention time) pairs with the spectrum file.

  slack is added to the tolerance, for a value that an earlier program
  rounded. Returns a list of messages; empty means all rows are right.
  """
  out = []
  for scan, text in rows:
    if scan not in times:
      out.append(f"scan {scan}: not in the spectrum file")
      continue
    expected = times[scan]
    if expected is None:
      if text != unknown:
        out.append(f"scan {scan}: {text!r}, but the spectrum file has no "
                   f"retention time (expected {unknown!r})")
      continue
    value = _float(text)
    # Not "abs(...) > tolerance": that is false for NaN.
    if value is None or not (abs(value - expected) <=
                             _half_unit(text) + REL * expected + slack):
      out.append(f"scan {scan}: {text!r}, but the spectrum file has "
                 f"{expected:.6f}")
  return out


def check(rows, times, **kwargs):
  """Raise Mismatch if any row is wrong, or if there are no rows."""
  rows = list(rows)
  if not rows:
    raise ValueError("no rows to check")
  out = differences(rows, times, **kwargs)
  if out:
    raise Mismatch(f"{len(out)} of {len(rows)} rows:\n" + "\n".join(out[:20]))
