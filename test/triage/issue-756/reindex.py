"""Rewrite an indexed mzML with a recomputed index, optionally as LF.

Usage: python3 -I reindex.py [--lf] <in.mzML> <out.mzML>

The offsets, indexListOffset and SHA-1 fileChecksum are recomputed for the
bytes actually written, as the indexedmzML 1.1 schema defines them. Without
--lf the file keeps its CRLF line endings. Used as controls for issue #756,
to tell a stale index apart from the CRLF line endings.
"""
import hashlib
import re
import sys

lf = sys.argv[1] == "--lf"
src, dst = sys.argv[1 + lf:3 + lf]
data = open(src, "rb").read()
nl = b"\n" if lf or b"\r\n" not in data else b"\r\n"

body = data[:data.index(b"</mzML>") + len(b"</mzML>")]
if lf:
  body = body.replace(b"\r\n", b"\n")
body += nl

lines = []
for kind in (b"spectrum", b"chromatogram"):
  entries = [(m.group(1), m.start()) for m in re.finditer(
      rb"<" + kind + rb"\s[^>]*?\bid=\"([^\"]*)\"", body)]
  if entries:
    lines.append(b'    <index name="' + kind + b'">')
    lines += [b'      <offset idRef="' + ref + b'">' + str(off).encode() +
              b"</offset>" for ref, off in entries]
    lines.append(b"    </index>")

count = sum(1 for l in lines if l.startswith(b"    <index "))
index_list = b"  <indexList count=\"" + str(count).encode() + b"\">"
out = body + nl.join([index_list] + lines + [b"  </indexList>"]) + nl
# indexListOffset points at the "<" of <indexList>.
out += (b"  <indexListOffset>" + str(len(body) + 2).encode() +
        b"</indexListOffset>" + nl + b"  <fileChecksum>")
out += hashlib.sha1(out).hexdigest().encode() + b"</fileChecksum>" + nl
out += b"</indexedmzML>" + nl
open(dst, "wb").write(out)
