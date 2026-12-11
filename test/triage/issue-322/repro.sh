# https://github.com/crux-toolkit/crux-toolkit/issues/322
# Request: fix the lint errors in all directories. Evidence: (1) whether the
# project's lint harness (test/lint) can run: cruxlint.sh calls python2 and
# the bundled cpplint.py is Python 2 only; no CI workflow runs it; (2) the
# error count with the harness's own filter (lax + include rules on,
# exclude rules off), using a current cpplint (CPPLINT, e.g. from
# `pip install cpplint`) over src/.
root="$ISSUE_DIR/../../.."
lint="$root/test/lint"
echo "cruxlint.sh calls: $(grep -o 'python2 cpplint/cpplint.py' "$lint/cruxlint.sh")"
echo "python2 available: $(command -v python2 || echo no)"
echo "bundled cpplint.py under python3: $(python3 "$lint/cpplint/cpplint.py" "$root/src/app/CreateDocs.cpp" 2>&1 | grep -m1 -o "NameError[^)]*)")"
echo "CI workflows mentioning lint/cpplint: $(grep -l -i 'cpplint\|cruxlint\|runall.sh' "$root"/.github/workflows/*.yml 2>/dev/null | xargs -r -n1 basename | tr '\n' ' ')"
CPPLINT=${CPPLINT:-cpplint}
command -v "$CPPLINT" > /dev/null || { echo "no cpplint for step (2)"; exit 0; }
filter=""
while IFS='' read -r l || [[ -n $l ]]; do filter+="+$l,"; done < "$lint/include_lax_rules.txt"
while IFS='' read -r l || [[ -n $l ]]; do filter+="+$l,"; done < "$lint/include_rules.txt"
while IFS='' read -r l || [[ -n $l ]]; do filter+="-$l,"; done < "$lint/exclude_rules.txt"
echo "$("$CPPLINT" --version | grep -m1 -o 'cpplint [0-9.]*') with the harness filter over src/ (excluding src/app/tide and third-party code is not done):"
find "$root/src" -name '*.cpp' -o -name '*.h' -o -name '*.cc' | sort > files.txt
"$CPPLINT" --quiet "--filter=$filter" $(cat files.txt) > lint.txt 2>&1
echo "  files: $(wc -l < files.txt), errors: $(grep -c '\[[a-z/_]*\] \[[0-9]\]$' lint.txt)"
grep -o '\[[a-z/_]*\] \[[0-9]\]$' lint.txt | sed 's/ \[[0-9]\]$//' | sort | uniq -c | sort -rn | head -8 | sed 's/^/  /'
