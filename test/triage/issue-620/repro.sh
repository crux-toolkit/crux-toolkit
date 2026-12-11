# https://github.com/crux-toolkit/crux-toolkit/issues/620
# Request: allow DIAmeter to use several threads. Evidence: DIAmeter forces
# num-threads to 1 in its source, and --num-threads is not a diameter option.
# The option check is shown without --no-analytics: with it, crux skips the
# check for every option that sorts after "no-analytics" (see the note in
# triage.md), so --num-threads would look accepted. The check runs before
# crux posts analytics, and the dummy inputs x and y are never read.
grep -n 'Params::Set("num-threads"' "$ISSUE_DIR/../../../src/app/DIAmeterApplication.cpp" | sed 's/^/DIAmeterApplication.cpp:/'
"$CRUX" diameter 2>&1 | grep -cE '^ +\[--num-threads' | sed 's/^/--num-threads in diameter usage: /'
"$CRUX" diameter --num-threads 4 x y > out.txt 2>&1
echo "diameter --num-threads 4: exit=$? $(grep -A1 FATAL out.txt | tr '\n' ' ' | tr -s '\t ' ' ')"
