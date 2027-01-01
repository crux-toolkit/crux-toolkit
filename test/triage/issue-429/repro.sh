# https://github.com/crux-toolkit/crux-toolkit/issues/429
# Reported: make-pin on an mzid whose spectrumIDs are Thermo native IDs
# ("controllerType=0 controllerNumber=1 scan=8861") logs "Error parsing scans
# line" / "Cannot find first,last scan" for every PSM, plus "Unknown
# modification: 57.021464". The reporters' files are not attached, so the
# smoke Sequest_example_ver1.1.mzid is edited: its spectrumIDs
# ("file=DTA<n>") become "controllerType=0 controllerNumber=1 scan=<8860+n>"
# and its Carbamidomethyl gets monoisotopicMassDelta="57.021464".
# Evidence: ERROR counts and the scan numbers that come out, before and after.
src="$SMOKE_DATA/Sequest_example_ver1.1.mzid"
sed -E 's/spectrumID="file=DTA([0-9]+)"/spectrumID="controllerType=0 controllerNumber=1 scan=886\1"/;
        s/avgMassDelta="57.0" residues="C"/monoisotopicMassDelta="57.021464" residues="C"/' "$src" > thermo.mzid
echo "spectrumIDs in the edited file: $(grep -o 'spectrumID="[^"]*"' thermo.mzid | head -2 | tr '\n' ' ')"
for f in "$src" thermo.mzid; do
  n=$(basename "$f" .mzid)
  "$CRUX" make-pin --no-analytics T --output-dir pin-$n "$f" > pin-$n.log 2>&1
  status=$?
  echo "--- make-pin $(basename "$f"): exit=$status $(grep -m1 FATAL pin-$n.log)"
  grep -E '^ERROR' pin-$n.log | sed -E 's/[0-9]+$/N/' | sort | uniq -c | sed 's/^/  /' | head -5
  "$CRUX" psm-convert --no-analytics T --output-dir pc-$n "$f" tsv > pc-$n.log 2>&1
  status=$?
  echo "  psm-convert exit=$status; scans: $(tail -n +2 pc-$n/psm-convert.txt | cut -f1 | sort -u | tr '\n' ' ' | cut -c1-120)"
done
