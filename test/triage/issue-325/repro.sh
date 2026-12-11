# https://github.com/crux-toolkit/crux-toolkit/issues/325
# Request: once lint errors are gone, re-enable readability/casting and fix
# what it finds. Evidence: whether readability/casting is still excluded in
# test/lint, and how many readability/casting findings a current cpplint
# (CPPLINT, e.g. from `pip install cpplint`) reports over src/.
lint="$ISSUE_DIR/../../../test/lint"
grep -n 'readability/casting' "$lint"/*_rules.txt | sed "s|^$lint/|test/lint/|"
CPPLINT=${CPPLINT:-cpplint}
command -v "$CPPLINT" > /dev/null || { echo "no cpplint"; exit 0; }
find "$ISSUE_DIR/../../../src" -name '*.cpp' -o -name '*.h' -o -name '*.cc' > files.txt
"$CPPLINT" --quiet --filter=-,+readability/casting $(cat files.txt) > lint.txt 2>&1
echo "readability/casting findings: $(grep -c 'readability/casting' lint.txt) in $(grep 'readability/casting' lint.txt | cut -d: -f1 | sort -u | wc -l) files"
