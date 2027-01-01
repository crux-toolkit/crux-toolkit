# https://github.com/crux-toolkit/crux-toolkit/issues/167
# Request: make Q-Ranker's --use-spec-features work with modified peptides.
# Evidence: q-ranker is no longer a crux command.
"$CRUX" q-ranker > out.txt 2>&1
echo "crux q-ranker: exit=$? $(head -1 out.txt)"
echo "commands listed by crux: $("$CRUX" 2>&1 | grep -cE '^  [a-z-]+ ')"
echo "q-ranker listed: $("$CRUX" 2>&1 | grep -c 'q-ranker')"
