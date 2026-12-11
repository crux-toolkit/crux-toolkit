# https://github.com/crux-toolkit/crux-toolkit/issues/705
# Reported: --auto_fragment_bin_tol is a Tide option but is also associated
# with Comet. Evidence: which commands crux says use it, its description,
# and Tide's own option (auto-mz-bin-width).
"$CRUX" tide-search --no-analytics T --auto_fragment_bin_tol warn x y 2>&1 | grep -A1 'FATAL' | sed 's/^/tide-search: /'
"$CRUX" comet 2>&1 | grep -A3 -- '--auto_fragment_bin_tol' | sed 's/^/comet usage: /'
"$CRUX" tide-search 2>&1 | grep -A1 -- '--auto-mz-bin-width' | sed 's/^/tide-search usage: /'
