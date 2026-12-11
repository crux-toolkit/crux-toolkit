# https://github.com/crux-toolkit/crux-toolkit/issues/113
# Request: PinWriter should write through DelimitedFileWriter. Evidence:
# which writer class src/io/PinWriter.{h,cpp} uses.
src="$ISSUE_DIR/../../../src/io"
echo "PinWriter mentions of DelimitedFileWriter: $(cat "$src/PinWriter.h" "$src/PinWriter.cpp" | grep -c DelimitedFileWriter)"
grep -n 'ofstream\|ostream\|out_\b\|out_ <<\|\*out_' "$src/PinWriter.h" | head -3 | sed 's/^/PinWriter.h:/'
