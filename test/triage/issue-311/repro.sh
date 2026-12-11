# https://github.com/crux-toolkit/crux-toolkit/issues/311
# Request: --use-a-ions ... --use-z-ions flags for tide-index. Evidence:
# tide-index options naming ion types.
"$CRUX" tide-index 2>&1 | grep -E '^ +\[--' > opts.txt
echo "crux tide-index: $(wc -l < opts.txt) options; matching /use-[a-z]-ions|ion-type/: $(grep -cE -- 'use-[a-z]-ions|ion-type' opts.txt)"
grep -E -- 'use-[a-z]-ions|ion-type' opts.txt | sed 's/^ */  /'
