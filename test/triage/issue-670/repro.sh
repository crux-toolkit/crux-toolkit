# https://github.com/crux-toolkit/crux-toolkit/issues/670
# Request: convert the Ruby code of the cucumber smoke tests to Python.
# Evidence: the Ruby and Python files under test/smoke-tests/features.
find "$SMOKE_DATA/features" -name '*.rb' -o -name '*.py' | sort | while read -r f; do
  echo "  ${f#$SMOKE_DATA/}: $(wc -l < "$f") lines"; done
