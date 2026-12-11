# https://github.com/crux-toolkit/crux-toolkit/issues/233
# Request: every crux command's first line of output should be the Crux
# version. Evidence: the first stderr line, and the line number of the
# first line with the version, for a few commands.
for cmd in "tide-index $SMOKE_DATA/small-yeast.fasta idx" "generate-peptides $SMOKE_DATA/small-yeast.fasta" "version"; do
  "$CRUX" $cmd --no-analytics T --output-dir out-${cmd%% *} > o.txt 2> e.txt
  n=$(cat e.txt o.txt | grep -n -m1 -E 'Crux version|5\.[0-9]+\.[0-9]+-[0-9a-f]{9}' | cut -d: -f1)
  echo "crux ${cmd%% *}: first line \"$(cat e.txt o.txt | head -1)\"; version first appears on line ${n:-never}"
done
"$CRUX" > o.txt 2>&1
echo "crux (no command): first line \"$(head -1 o.txt)\"; version appears: $(grep -c -E 'Crux version|[0-9]\.[0-9]+-[0-9a-f]{9}' o.txt)"
