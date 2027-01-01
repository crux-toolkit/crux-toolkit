# https://github.com/crux-toolkit/crux-toolkit/issues/754
# Evidence: CruxTester#exec returns 0 for a crux command that exits non-zero.
cmd="tide-search no-such-spectra.ms2 no-such-index"

"$CRUX" $cmd --no-analytics T > /dev/null 2>&1
echo "direct run: exit=$?"

ruby -e '
  require ARGV[0]
  t = CruxTester.new(ARGV[1])
  t.set_test_name("issue-754")
  puts "CruxTester#exec returned #{t.exec(ARGV[2])}"
' "$SMOKE_DATA/features/support/CruxTester.rb" "$CRUX" "$cmd"
