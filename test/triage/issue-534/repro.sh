# https://github.com/crux-toolkit/crux-toolkit/issues/534
# Reported: with concat=T, crux comet wrote targets and decoys to
# comet.target.txt instead of comet.txt. Later ask (2026-03-05 comments):
# `crux pipeline --search-engine comet --concat T` should reject --concat as
# `crux comet --concat T` does. Evidence: output file names, and whether
# pipeline accepts --concat with comet.
run() { local d="$1"; shift; "$CRUX" "$@" --no-analytics T --output-dir "$d" > "$d.log" 2>&1
        echo "--- crux ${*:1:3}: exit=$?"; grep -m2 -iE 'concat|error|fatal' "$d.log" | sed 's/^/  log: /'
        [[ -d $d ]] && echo "  files: $(cd "$d" && ls *.txt 2>/dev/null | tr '\n' ' ')"; }
run c-concat comet --concat T "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta"
run c-ds1 comet --decoy_search 1 "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta"
run c-ds2 comet --decoy_search 2 "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta"
run p-concat pipeline --search-engine comet --concat T "$SMOKE_DATA/demo.ms2" "$SMOKE_DATA/small-yeast.fasta"
