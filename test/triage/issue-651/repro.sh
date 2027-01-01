# https://github.com/crux-toolkit/crux-toolkit/issues/651
# Reported: Crux doesn't build on macOS for Apple M1 (arm64): ProteoWizard's
# bundled FreeType fails with "call to undeclared function
# 'ATSFontGetFileReference'". Evidence: upstream CI ("Build all Crux
# distributions", main.yml) builds and packages master on a macos-15-arm64
# runner. This repro reads that CI run with gh instead of running $CRUX;
# RUN_ID is the master push run for the SHA in triage.md.
RUN_ID=${RUN_ID:-45115241570}
repo=crux-toolkit/crux-toolkit
gh run view $RUN_ID -R $repo --json headSha,headBranch,event,conclusion,url \
  -q '"run \(.url)\n  \(.event) on \(.headBranch) @ \(.headSha[0:9]): \(.conclusion)"'
job=$(gh run view $RUN_ID -R $repo --json jobs -q '.jobs[] | select(.name == "Build Crux Distributions (macos-15)") | .databaseId')
gh run view $RUN_ID -R $repo --json jobs \
  -q '.jobs[] | select(.name == "Build Crux Distributions (macos-15)") | "  job \(.name): \(.conclusion); steps: " + ([.steps[] | select(.name | test("build")) | "\(.name)=\(.conclusion)"] | join(" "))'
gh api repos/$repo/actions/jobs/$job/logs > job.log 2>/dev/null
echo "  runner image: $(grep -m1 -o 'Image: .*' job.log)"
echo "  compile errors in the log: $(grep -c ' error: ' job.log); FreeType ATSFontGetFileReference errors: $(grep -c ATSFontGetFileReference job.log)"
gh api repos/$repo/actions/runs/$RUN_ID/artifacts -q '.artifacts[] | select(.name | test("macos-15$")) | "  artifact: \(.name) (\(.size_in_bytes) bytes)"'
