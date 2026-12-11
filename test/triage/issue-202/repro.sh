# https://github.com/crux-toolkit/crux-toolkit/issues/202
# Reported: assign-confidence on a file that doesn't exist (or has no
# extension) says only "No search paths found!". Evidence: the message for a
# missing file "foo" and for an existing extension-less copy of a
# concatenated tide-search result.
"$CRUX" assign-confidence --no-analytics T --estimation-method tdc --output-dir a1 foo > a1.log 2>&1
echo "missing file 'foo': exit=$? $(grep -m1 -E 'FATAL|ERROR|No search' a1.log)"
cp "$SMOKE_DATA/assign-concat-tide-search.txt" concat
"$CRUX" assign-confidence --no-analytics T --estimation-method tdc --output-dir a2 concat > a2.log 2>&1
echo "existing file 'concat' (no extension): exit=$? $(grep -m1 -E 'FATAL|ERROR|No search' a2.log)"
