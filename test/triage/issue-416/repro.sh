# https://github.com/crux-toolkit/crux-toolkit/issues/416
# Reported: 21 smoke-test scenarios fail on macOS (assign-confidence,
# barista, hardklor, make-pin, percolator, psm-convert, q-ranker,
# search-for-xlinks, spectral-counts, tide-index). Evidence: run the whole
# cucumber smoke suite against $CRUX and list the failing scenarios. The
# features expect crux at ../../src/crux, so a copy of test/smoke-tests is
# laid out that way. Meant for a macos-15 runner; on Linux it is the
# baseline. Needs cucumber.
mkdir -p t/src t/test
ln -s "$CRUX" t/src/crux
cp -r "$SMOKE_DATA" t/test/smoke-tests
cd t/test/smoke-tests
cucumber --format progress > cucumber.out 2>&1
echo "cucumber exit=$?"
grep -E '^[0-9]+ scenarios|^[0-9]+ steps' cucumber.out ||
  { echo "no cucumber summary; last lines of its output:"; tail -8 cucumber.out | sed 's/^/  /'; }
grep -E '^cucumber features/' cucumber.out | sed 's/ #.*//' | sort | sed 's/^/  failing: /'
