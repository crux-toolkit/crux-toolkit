"""Build a Percolator pin file by hand from tide-search tsv output.

Independent of Crux: every feature is derived from the tide-search target
and decoy files as INVARIANTS.md describes, with lnNumDSP from the
spectrum's *target* candidate count for both labels (#573). The tests run
crux percolator on this pin and on the tide-search files, and compare the
q-values.

Usage: python handpin.py TARGET.txt DECOY.txt OUT.pin

Supported input: tide-search tsv with trypsin digestion and no variable
modifications (the golden pipelines). Anything else is rejected rather than
guessed.
"""
import math
import re
import sys

PROTON = 1.007276466621  # CODATA 2018, as in invariants.py


def read_tsv(path):
  with open(path, newline="") as f:
    lines = f.read().splitlines()
  head = lines[0].split("\t")
  return [dict(zip(head, line.split("\t"))) for line in lines[1:] if line]


def _enz(seq, flank):
  """Trypsin indicators: enzN, enzC, enzInt (missed cleavages)."""
  before, after = flank[0], flank[1]
  enz_n = before == "-" or (before in "KR" and seq[0] != "P")
  enz_c = after == "-" or (seq[-1] in "KR" and after != "P")
  enz_int = sum(1 for i in range(len(seq) - 1)
                if seq[i] in "KR" and seq[i + 1] != "P")
  return int(enz_n), int(enz_c), enz_int


def _proteins(cell):
  return "\t".join(re.sub(r"\(\d+\)$", "", p) for p in cell.split(","))


def _fmt(x, places=8):
  return f"{x:.{places}f}"


def build(target_rows, decoy_rows):
  """Return (header, rows) of the pin, targets then decoys in file order."""
  for row in target_rows + decoy_rows:
    # Static mods ("4_S_57.0215") aren't written in the pin's Peptide;
    # variable mods ("_V_") would be, and aren't supported here.
    if "_V_" in row.get("modifications", ""):
      raise ValueError(f"variable modifications aren't supported: "
                       f"scan {row['scan']}: {row['modifications']}")
  target_count = {}
  for row in target_rows:
    target_count[(row["file"], row["scan"], row["charge"])] = int(
        row["distinct matches/spectrum"])
  max_charge = max(int(r["charge"]) for r in target_rows + decoy_rows)
  header = (["SpecId", "Label", "filename", "ScanNr", "rt", "ExpMass",
             "CalcMass", "deltLCn", "deltCn", "XCorr", "TailorScore",
             "byIonsMatched", "byIonsTotal", "byIonsFraction",
             "byIonsRepeatMatch", "PepLen"]
            + [f"Charge{z}" for z in range(1, max_charge + 1)]
            + ["enzN", "enzC", "enzInt", "lnNumDSP", "dM", "absdM",
               "Peptide", "Proteins"])
  rows = []
  for label, name, table in (("1", "target", target_rows),
                             ("-1", "decoy", decoy_rows)):
    for r in table:
      key = (r["file"], r["scan"], r["charge"])
      if key not in target_count:
        raise ValueError(f"decoy PSM for {key} has no target PSM")
      z = int(r["charge"])
      seq = r["sequence"]
      neutral = float(r["spectrum neutral mass"])
      pep = float(r["peptide mass"])
      dm = (neutral - pep) / z
      enz_n, enz_c, enz_int = _enz(seq, r["flanking aa"])
      rows.append(
          [f"{name}_0_{r['scan']}_{z}_{r['xcorr rank']}", label, r["file"],
           r["scan"], r["retention time"], _fmt(neutral + PROTON, 4),
           _fmt(pep + PROTON, 4), r["delta_lcn"], r["delta_cn"],
           r["xcorr score"], r["tailor score"], r["b/y ions matched"],
           r["b/y ions total"], r["b/y ions fraction"],
           r["b/y ion repeat match"], str(len(seq))]
          + [str(int(z == c)) for c in range(1, max_charge + 1)]
          + [str(enz_n), str(enz_c), str(enz_int),
             _fmt(math.log(target_count[key])), _fmt(dm), _fmt(abs(dm)),
             f"{r['flanking aa'][0]}.{seq}.{r['flanking aa'][1]}",
             _proteins(r["protein id"])])
  return header, rows


def write(path, header, rows):
  with open(path, "w", newline="\n") as f:
    f.write("\t".join(header) + "\n")
    for row in rows:
      f.write("\t".join(row) + "\n")


def main(argv):
  if len(argv) != 4:
    sys.exit(__doc__)
  header, rows = build(read_tsv(argv[1]), read_tsv(argv[2]))
  write(argv[3], header, rows)


if __name__ == "__main__":
  main(sys.argv)
