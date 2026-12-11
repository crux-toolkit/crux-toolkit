# https://github.com/crux-toolkit/crux-toolkit/issues/94
# Reported: the hardklor.mono.txt that crux bullseye writes along the way is
# XML (which bullseye then can't read) and differs from crux hardklor's output
# on the same MS1 file. Evidence: both commands' exit codes, the first line of
# each hardklor.mono.txt and whether the two files are identical.
"$CRUX" bullseye --no-analytics T --output-dir be \
  "$SMOKE_DATA/hardklor.test.ms1" "$SMOKE_DATA/bullseye.test.ms2" > be.log 2>&1
echo "bullseye exit=$?"
"$CRUX" hardklor --no-analytics T --output-dir hk "$SMOKE_DATA/hardklor.test.ms1" > hk.log 2>&1
echo "hardklor exit=$?"
for d in be hk; do
  echo "$d/hardklor.mono.txt: $(wc -l < $d/hardklor.mono.txt) lines, line 2: $(sed -n 2p $d/hardklor.mono.txt | tr '\t' ' ')"
done
cmp be/hardklor.mono.txt hk/hardklor.mono.txt && echo "bullseye and hardklor hardklor.mono.txt are identical"
