# https://github.com/crux-toolkit/crux-toolkit/issues/91
# Request: amino-acid-dependent neutral losses (water from S/T/E/D, ammonia
# from N/Q/K/R). Evidence: tide-search options about neutral losses; the
# only one is the global on/off switch.
"$CRUX" tide-search 2>&1 | grep -E '^ +\[--' > opts.txt
echo "crux tide-search: $(wc -l < opts.txt) options; matching /loss/: $(grep -cE -- 'loss' opts.txt)"
grep -E -- 'loss' opts.txt | sed 's/^ */  /'
