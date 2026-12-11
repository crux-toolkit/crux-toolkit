# https://github.com/crux-toolkit/crux-toolkit/issues/85
# Request: per-modification flags saying whether a mod prevents enzymatic
# cleavage (or cross-linking) in Tide. Evidence: tide-index options about
# mods or cleavage, none of which carries such a flag.
"$CRUX" tide-index 2>&1 | grep -E '^ +\[--' > opts.txt
echo "crux tide-index: $(wc -l < opts.txt) options; matching /mod|cleav/: $(grep -cE -- 'mod|cleav' opts.txt)"
grep -E -- 'mod|cleav' opts.txt | sed 's/^ */  /'
