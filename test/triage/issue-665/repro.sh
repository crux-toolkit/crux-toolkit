# https://github.com/crux-toolkit/crux-toolkit/issues/665
# Request: DIAmeter output that quantification tools can use (the paper
# mentions pepXML export, e.g. for Skyline). Evidence: diameter's output
# options, and that --pepxml-output is not a diameter option. The check is
# shown without --no-analytics, which would skip it (see #620); it runs
# before crux posts analytics, and the dummy inputs x and y are never read.
"$CRUX" diameter 2>&1 | grep -E '^ +\[--' | grep -iE 'output|xml' | sed 's/^ */diameter option: /'
"$CRUX" diameter --pepxml-output T x y > out.txt 2>&1
echo "diameter --pepxml-output T: exit=$? $(grep -A1 FATAL out.txt | tr '\n' ' ' | tr -s '\t ' ' ')"
