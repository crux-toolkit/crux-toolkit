"""The same three spectra in every input format, for #753.

The peaks are from demo.ms2. The retention times are set here, so what the
tests expect doesn't come from any of Crux's readers.
"""
import base64
import re
import struct

# scan: retention time in minutes. Each is exact in seconds too.
TIMES = {80: 12.5, 120: 90.25, 129: 0.75}


def spectra(demo_ms2):
  """[(scan, precursor m/z, charge, [(m/z, intensity)])] of TIMES' scans."""
  out, scan = [], None
  with open(demo_ms2) as f:
    for line in f:
      fields = line.split()
      if line.startswith("S"):
        scan = int(fields[1])
        if scan in TIMES:
          out.append([scan, float(fields[3]), None, []])
      elif scan in TIMES and line.startswith("Z"):
        out[-1][2] = int(fields[1])
      elif scan in TIMES and line[:1].isdigit():
        out[-1][3].append((float(fields[0]), float(fields[1])))
  return out


def write_ms2(path, data):
  text = "H\tCreationDate\t2027-01-01\n"
  for scan, mz, z, peaks in data:
    mass = mz * z - (z - 1) * 1.00727646688
    text += (f"S\t{scan}\t{scan}\t{mz}\nI\tRTime\t{TIMES[scan]}\n"
             f"Z\t{z}\t{mass:.4f}\n")
    text += "".join(f"{m} {i}\n" for m, i in peaks)
  path.write_text(text, newline="\n")


def write_mgf(path, data):
  text = ""
  for scan, mz, z, peaks in data:
    text += (f"BEGIN IONS\nTITLE=x.{scan}.{scan}.{z}\n"
             f"RTINSECONDS={TIMES[scan] * 60}\nSCANS={scan}\n"
             f"PEPMASS={mz}\nCHARGE={z}+\n")
    text += "".join(f"{m} {i}\n" for m, i in peaks) + "END IONS\n\n"
  path.write_text(text, newline="\n")


def write_mzxml(path, data):
  text = ('<?xml version="1.0" encoding="ISO-8859-1"?>\n'
          '<mzXML xmlns="http://sashimi.sourceforge.net/schema_revision/'
          'mzXML_2.0">\n'
          f'  <msRun scanCount="{len(data)}">\n'
          '    <parentFile fileName="x.raw" fileType="RAWData" '
          f'fileSha1="{"0" * 40}"/>\n')
  for scan, mz, z, peaks in data:
    raw = b"".join(struct.pack(">ff", *peak) for peak in peaks)
    text += (f'    <scan num="{scan}" msLevel="2" peaksCount="{len(peaks)}" '
             f'polarity="+" retentionTime="PT{TIMES[scan] * 60}S">\n'
             f'      <precursorMz precursorIntensity="1" '
             f'precursorCharge="{z}">{mz}</precursorMz>\n'
             '      <peaks precision="32" byteOrder="network" '
             f'pairOrder="m/z-int">{base64.b64encode(raw).decode()}</peaks>\n'
             '    </scan>\n')
  text += "  </msRun>\n"
  index = "".join(f'    <offset id="{m[1]}">{m.start()}</offset>\n'
                  for m in re.finditer(r'<scan num="(\d+)"', text))
  offset = len(text) + 2
  text += (f'  <index name="scan">\n{index}  </index>\n'
           f'  <indexOffset>{offset}</indexOffset>\n</mzXML>\n')
  path.write_text(text, newline="\n")


# unit: (per minute, accession, name)
MZML_UNITS = {
    "minute": (1, "UO", "UO:0000031", "minute"),
    "second": (60, "UO", "UO:0000010", "second"),
    "dalton": (1, "UO", "UO:0000221", "dalton"),
}


def write_mzml(path, data, unit, times=TIMES):
  """A spectrum whose charge is None is an MS1 scan."""
  per_minute, cv, accession, name = MZML_UNITS[unit]

  def param(accession, name, value="", unit=""):
    return (f'<cvParam cvRef="MS" accession="{accession}" name="{name}" '
            f'value="{value}"{unit}/>')

  def array(values, accession, name):
    raw = base64.b64encode(struct.pack(f"<{len(values)}d", *values)).decode()
    return (f'<binaryDataArray encodedLength="{len(raw)}">'
            + param("MS:1000523", "64-bit float")
            + param("MS:1000576", "no compression") + param(accession, name)
            + f"<binary>{raw}</binary></binaryDataArray>")

  text = ('<?xml version="1.0" encoding="utf-8"?>\n'
          '<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">\n'
          '<mzML xmlns="http://psi.hupo.org/ms/mzml" id="x" version="1.1.0">\n'
          '<cvList count="2"><cv id="MS" fullName="PSI-MS" URI="x"/>'
          '<cv id="UO" fullName="Unit Ontology" URI="x"/></cvList>\n'
          '<fileDescription><fileContent>'
          + param("MS:1000580", "MSn spectrum")
          + '</fileContent><sourceFileList count="1">'
          '<sourceFile id="RAW1" name="x.raw" location="file:///x">'
          + param("MS:1000768", "Thermo nativeID format")
          + param("MS:1000563", "Thermo RAW format")
          + '</sourceFile></sourceFileList></fileDescription>\n'
          '<softwareList count="1"><software id="x" version="1">'
          + param("MS:1000799", "custom unreleased software tool", "x")
          + '</software></softwareList>\n'
          '<instrumentConfigurationList count="1">'
          '<instrumentConfiguration id="IC1"/></instrumentConfigurationList>\n'
          '<dataProcessingList count="1"><dataProcessing id="dp">'
          '<processingMethod order="0" softwareRef="x">'
          + param("MS:1000544", "Conversion to mzML")
          + '</processingMethod></dataProcessing></dataProcessingList>\n'
          '<run id="x" defaultInstrumentConfigurationRef="IC1" '
          'defaultSourceFileRef="RAW1">\n'
          f'<spectrumList count="{len(data)}" '
          'defaultDataProcessingRef="dp">\n')
  for index, (scan, mz, z, peaks) in enumerate(data):
    time = param("MS:1000016", "scan start time", times[scan] * per_minute,
                 f' unitCvRef="{cv}" unitAccession="{accession}" '
                 f'unitName="{name}"')
    mz_unit = ' unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"'
    precursor = "" if z is None else (
        '<precursorList count="1"><precursor>'
        '<selectedIonList count="1"><selectedIon>'
        + param("MS:1000744", "selected ion m/z", mz, mz_unit)
        + param("MS:1000041", "charge state", z)
        + "</selectedIon></selectedIonList><activation>"
        + param("MS:1000133", "collision-induced dissociation")
        + "</activation></precursor></precursorList>")
    text += (f'<spectrum index="{index}" id="controllerType=0 '
             f'controllerNumber=1 scan={scan}" '
             f'defaultArrayLength="{len(peaks)}">'
             + (param("MS:1000579", "MS1 spectrum") if z is None else
                param("MS:1000580", "MSn spectrum"))
             + param("MS:1000511", "ms level", 1 if z is None else 2)
             + param("MS:1000127", "centroid spectrum")
             + '<scanList count="1">' + param("MS:1000795", "no combination")
             + f"<scan>{time}</scan></scanList>{precursor}"
             '<binaryDataArrayList count="2">'
             + array([m for m, _ in peaks], "MS:1000514", "m/z array")
             + array([i for _, i in peaks], "MS:1000515", "intensity array")
             + "</binaryDataArrayList></spectrum>\n")
  text += "</spectrumList>\n</run>\n</mzML>\n"
  offsets = "".join(
      f'<offset idRef="{m[1]}">{m.start()}</offset>\n'
      for m in re.finditer(r'<spectrum index="\d+" id="([^"]*)"', text))
  offset = len(text)
  text += (f'<indexList count="1">\n<index name="spectrum">\n{offsets}'
           f'</index>\n</indexList>\n<indexListOffset>{offset}'
           '</indexListOffset>\n'
           f'<fileChecksum>{"0" * 40}</fileChecksum>\n</indexedmzML>\n')
  path.write_text(text, newline="\n")


WRITERS = {
    "ms2": ("x.ms2", write_ms2),
    "mgf": ("x.mgf", write_mgf),
    "mzXML": ("x.mzXML", write_mzxml),
    "mzML-minute": ("x.mzML", lambda p, d: write_mzml(p, d, "minute")),
    "mzML-second": ("x.mzML", lambda p, d: write_mzml(p, d, "second")),
    "mzML-dalton": ("x.mzML", lambda p, d: write_mzml(p, d, "dalton")),
}
