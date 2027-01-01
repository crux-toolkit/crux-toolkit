# https://github.com/crux-toolkit/crux-toolkit/issues/723
# Request: tide-search options choosing which ion types (a/b/c/x/y/z) are
# scored; today always b and y. Evidence: tide-search options naming ion
# types (only --use-neutral-loss-peaks is related).
"$CRUX" tide-search 2>&1 | grep -E '^ +\[--' > opts.txt
echo "crux tide-search: $(wc -l < opts.txt) options; matching /use-[a-z]-ions|ion-type|neutral-loss/: $(grep -cE -- 'use-[a-z]-ions|ion-type|neutral-loss' opts.txt)"
grep -E -- 'use-[a-z]-ions|ion-type|neutral-loss' opts.txt | sed 's/^ */  /'
