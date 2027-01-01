# https://github.com/crux-toolkit/crux-toolkit/issues/652
# Reported: when DIAmeter fails, output files from an earlier successful run
# stay in the output directory and look current (fooling the smoke tests).
# Agreed fix (2023-05-12): remove them with --overwrite T, stop with an error
# with --overwrite F. Evidence: plant marked copies of diameter's outputs in
# the output dir, run diameter so that it fails (index that does not exist),
# and list which planted files survive, for --overwrite T and F.
for ow in T F; do
  d=dm-$ow; mkdir -p $d/percolator-output
  for f in diameter.psm-features.txt diameter.psm-features.filtered.txt diameter.features.pin \
           diameter.tmp.txt percolator-output/percolator.target.psms.txt; do
    echo "STALE from an earlier run" > $d/$f
  done
  "$CRUX" diameter --no-analytics T --overwrite $ow --output-dir $d \
    "$SMOKE_DATA/diameter_test.mzXML" no-such.idx > $d.log 2>&1
  status=$?
  echo "--overwrite $ow: diameter exit=$status $(grep -m1 -E 'FATAL|exists' $d.log | cut -c1-120)"
  echo "  planted files still marked STALE: $(grep -rl STALE $d | sed "s|^$d/||" | tr '\n' ' ')"
done
