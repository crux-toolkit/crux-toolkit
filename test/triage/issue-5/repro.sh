# https://github.com/crux-toolkit/crux-toolkit/issues/5
# Request: SpectrumCollection lookups by scan should use binary search
# instead of a linear scan. Evidence: the container and the lookup loop in
# src/io/SpectrumCollection.{h,cpp}.
src="$ISSUE_DIR/../../../src/io"
grep -n 'spectra_;' "$src/SpectrumCollection.h" | sed 's/^/SpectrumCollection.h:/'
awk '/^bool SpectrumCollection::getSpectrum\(/ { p = 1 } p { print FILENAME ":" FNR ": " $0 } p && /^}/ { exit }' "$src/SpectrumCollection.cpp" | sed "s|^$src/||" | grep -E 'getSpectrum|for \(|if \(|return'
