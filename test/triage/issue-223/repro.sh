# https://github.com/crux-toolkit/crux-toolkit/issues/223
# Request: group the options in the parameter file by command. Evidence: the
# section banners (a "# <title> #" line between two lines of #'s) in the
# params file crux writes, and the first options in file order.
"$CRUX" generate-peptides --no-analytics T --output-dir gp "$SMOKE_DATA/small-yeast.fasta" > gp.log 2>&1
f=gp/generate-peptides.params.txt
echo "params file: $(wc -l < $f) lines, $(grep -c '^[a-zA-Z_-]*=' $f) options"
awk 'prev ~ /^#+$/ && $0 ~ /^# .* #$/ { print "  section: " $0 } { prev = $0 }' $f
echo "  first 10 options in file order: $(grep -o '^[a-zA-Z_-]*=' $f | head -10 | tr -d '=' | tr '\n' ' ')"
