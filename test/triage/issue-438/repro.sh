# https://github.com/crux-toolkit/crux-toolkit/issues/438
# Request: a command for TMT/iTRAQ reporter-ion quantitation (planned as
# "libra"). Evidence: crux's command list.
"$CRUX" > cmds.txt 2>&1
echo "commands: $(grep -oE '^  [a-z][a-z-]+' cmds.txt | tr -d ' ' | tr '\n' ' ')"
echo "matching tmt|itraq|libra|reporter|isobaric: $(grep -ciE 'tmt|itraq|libra|reporter|isobaric' cmds.txt)"
