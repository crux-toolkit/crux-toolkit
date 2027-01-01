# https://github.com/crux-toolkit/crux-toolkit/issues/162
# Request: update the API description in the developer notes (it describes
# a C-era API) and document the CruxApplication extension API. Evidence:
# the last change to doc/developer/crux-api.html, the types it describes,
# and whether it mentions CruxApplication. SRC_ROOT: the master checkout.
root=${SRC_ROOT:-$ISSUE_DIR/../../..}
( cd "$root" && git log -1 --format="docs from %h" 2>/dev/null )
cd "$root"
echo "crux-api.html last changed: $(git log -1 --format='%h %ad' --date=short -- doc/developer/crux-api.html)"
echo "types described: $(sed 's/<[^>]*>//g' doc/developer/crux-api.html | grep -o '^[a-z_]*:' | tr -d ':' | tr '\n' ' ')"
echo "mentions CruxApplication: $(grep -c 'CruxApplication' doc/developer/crux-api.html)"
echo "src classes it names that exist: $(for t in peptide_iterator amino_acid chemical_modification; do ls src/model/*$t* 2>/dev/null; done | wc -l)"
