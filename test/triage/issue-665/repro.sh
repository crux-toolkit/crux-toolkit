# https://github.com/crux-toolkit/crux-toolkit/issues/665
# Request: DIAmeter output that quantification tools can use (the paper
# mentions pepXML export, e.g. for Skyline). Evidence: diameter's output
# options and rejection of --pepxml-output.
"$CRUX" diameter 2>&1 | grep -E '^ +\[--' | grep -iE 'output|xml' | sed 's/^ */diameter option: /'
"$CRUX" tide-index --no-analytics T --seed 7 --decoy-format peptide-reverse --output-dir idx \
  "$SMOKE_DATA/small-yeast.fasta" yeast.idx > index.log 2>&1
"$CRUX" diameter --no-analytics T --pepxml-output T --top-match 5 --prec-ppm 10 --frag-ppm 10 --output-dir dm \
  "$SMOKE_DATA/diameter_test.mzXML" yeast.idx > out.txt 2>&1
echo "diameter --pepxml-output T: exit=$? $(grep -A1 FATAL out.txt | tr '\n' ' ' | tr -s '\t ' ' ')"
echo "  pepXML files written: $(ls dm/*.pep.xml 2>/dev/null | wc -l)"
