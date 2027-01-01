"""Check or rebuild the index of an indexed mzML file (indexedmzML 1.1).

Usage:
  python3 -I mzml_index.py check FILE...
  python3 -I mzml_index.py reindex IN OUT

check:   every <offset> must be the byte position of the <spectrum> or
         <chromatogram> element with that id, <indexListOffset> must be the
         position of <indexList>, and the SHA-1 <fileChecksum> must cover the
         file up to and including "<fileChecksum>". Exits 1 if any file fails.
reindex: writes IN to OUT with the index, indexListOffset and checksum
         recomputed. Everything up to and including </mzML> is copied as is,
         and the file's line endings are kept.

An index is only valid for the exact bytes it was computed on. Changing line
endings (for example git's CRLF conversion) moves every offset, which is why
.gitattributes marks *.mzML as -text. See issue #756.
"""
import hashlib
import re
import sys

ELEMENT = rb"<(spectrum|chromatogram)\s[^>]*?\bid=\"([^\"]*)\""
OFFSET = rb"<offset idRef=\"([^\"]*)\">(\d+)</offset>"
CHECKSUM_TAG = b"<fileChecksum>"


def check(path):
  data = open(path, "rb").read()
  problems = []
  end = data.find(b"</mzML>")
  if end < 0:
    return ["no </mzML>; not an mzML file"]
  offsets = re.findall(OFFSET, data[end:])
  if not offsets:
    return ["no index (not an indexed mzML)"]
  elements = {ref: m.start() for m in re.finditer(ELEMENT, data[:end])
              for ref in [m.group(2)]}
  wrong = [ref.decode() for ref, off in offsets
           if elements.get(ref) != int(off)]
  if wrong:
    problems.append(f"{len(offsets) - len(wrong)}/{len(offsets)} index "
                    f"offsets correct; first wrong: {wrong[0]}")
  missing = len(elements) - len({ref for ref, _ in offsets})
  if missing > 0:
    problems.append(f"{missing} elements are missing from the index")
  m = re.search(rb"<indexListOffset>(\d+)</indexListOffset>", data)
  if not m or not data.startswith(b"<indexList", int(m.group(1))):
    problems.append("indexListOffset does not point at <indexList>")
  m = re.search(rb"<fileChecksum>([0-9a-fA-F]+)</fileChecksum>", data)
  if not m:
    problems.append("no fileChecksum")
  else:
    sha1 = hashlib.sha1(data[:m.start() + len(CHECKSUM_TAG)]).hexdigest()
    if sha1 != m.group(1).decode().lower():
      problems.append(f"fileChecksum {m.group(1).decode()} != SHA-1 {sha1}")
  return problems


def reindex(src, dst):
  data = open(src, "rb").read()
  nl = b"\r\n" if b"\r\n" in data else b"\n"
  body = data[:data.index(b"</mzML>") + len(b"</mzML>")] + nl
  lines = []
  for kind in (b"spectrum", b"chromatogram"):
    entries = [(m.group(2), m.start()) for m in re.finditer(ELEMENT, body)
               if m.group(1) == kind]
    if entries:
      lines.append(b'    <index name="' + kind + b'">')
      lines += [b'      <offset idRef="' + ref + b'">' + str(off).encode() +
                b"</offset>" for ref, off in entries]
      lines.append(b"    </index>")
  count = sum(1 for l in lines if l.startswith(b"    <index "))
  out = body + nl.join([b'  <indexList count="' + str(count).encode() + b'">']
                       + lines + [b"  </indexList>"]) + nl
  # indexListOffset points at the "<" of <indexList>, after its 2 spaces.
  out += (b"  <indexListOffset>" + str(len(body) + 2).encode() +
          b"</indexListOffset>" + nl + b"  " + CHECKSUM_TAG)
  out += hashlib.sha1(out).hexdigest().encode() + b"</fileChecksum>" + nl
  out += b"</indexedmzML>" + nl
  open(dst, "wb").write(out)


def main(argv):
  if len(argv) >= 2 and argv[0] == "check":
    failed = 0
    for path in argv[1:]:
      problems = check(path)
      print(f"{path}: {'OK' if not problems else 'FAIL'}")
      for p in problems:
        print(f"  {p}")
      failed += bool(problems)
    return 1 if failed else 0
  if len(argv) == 3 and argv[0] == "reindex":
    reindex(argv[1], argv[2])
    return 0
  print(__doc__, file=sys.stderr)
  return 2


if __name__ == "__main__":
  sys.exit(main(sys.argv[1:]))
