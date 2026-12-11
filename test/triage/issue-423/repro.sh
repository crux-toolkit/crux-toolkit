# https://github.com/crux-toolkit/crux-toolkit/issues/423
# Reported: Crux's mzIdentML output is not valid against the mzIdentML 1.1.0
# schema (missing cvList, DBSequence without searchDatabase_ref,
# SpectrumIdentificationResult without spectraData_ref, ...), so PRIDE tools
# reject it. Evidence: xmllint schema validation (mzIdentML1.1.0.xsd from
# HUPO-PSI, committed here) of percolator --mzid-output T and psm-convert
# mzidentml output: error count and the distinct error kinds.
"$CRUX" comet --no-analytics T --decoy_search 1 --output_percolatorfile 1 --output-dir comet \
  "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta" > comet.log 2>&1
echo "comet exit=$?"
"$CRUX" percolator --no-analytics T --mzid-output T --output-dir perc comet/comet.pin > perc.log 2>&1
echo "percolator --mzid-output T exit=$? $(grep -m1 FATAL perc.log)"
echo "  files written: $(ls perc | tr '\n' ' ')"
"$CRUX" psm-convert --no-analytics T --output-dir pc comet/comet.txt mzidentml > pc.log 2>&1
echo "psm-convert mzidentml exit=$? $(grep -m1 FATAL pc.log)"
for f in $(ls perc/*.mzid pc/*.mzid 2>/dev/null); do
  xmllint --noout --schema "$ISSUE_DIR/mzIdentML1.1.0.xsd" "$f" > val.txt 2>&1
  echo "--- $f: xmllint exit=$?, $(grep -c 'validity error' val.txt) validity errors"
  grep 'validity error' val.txt | sed -E 's/^[^:]*:[0-9]+: //; s/\{[^}]*\}//g' | sort | uniq -c | sort -rn | head -6 | cut -c1-190
done
