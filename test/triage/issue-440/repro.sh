# https://github.com/crux-toolkit/crux-toolkit/issues/440
# Request: a param-medic ppm threshold above which the estimated precursor
# window is replaced by a fixed m/z window (proposed: param-medic-ppm-
# threshold, default infinity, fallback 1.5 m/z). Evidence: param-medic's
# options; the only ppm one is pm-max-precursor-delta-ppm (a pairing cut-off).
"$CRUX" param-medic 2>&1 | grep -E '^ +\[--' > opts.txt
echo "param-medic: $(wc -l < opts.txt) options; with ppm, threshold or units: $(grep -ciE 'ppm|threshold|unit' opts.txt)"
grep -iE 'ppm|threshold|unit' opts.txt | sed 's/^ */  /'
