"""Tolerance class of every column in the files the golden tests compare.

This mirrors the tables in TOLERANCES.md; test_compare.py checks that the
two agree. A column that isn't listed makes the comparison fail, so every
new column gets a class on purpose.
"""
from compare import Column

EXACT = Column("exact")
ABS_DA = Column("abs_da")
REL = Column("rel")
QVALUE = Column("qvalue")
REL_OR_NAN = Column("rel", allow_nan=True)

# tide-search.target.txt and tide-search.decoy.txt
TIDE_SEARCH_TSV = {
    "file": EXACT,
    "scan": EXACT,
    "charge": EXACT,
    "retention time": REL,
    "spectrum precursor m/z": ABS_DA,
    "spectrum neutral mass": ABS_DA,
    "peptide mass": ABS_DA,
    "delta_cn": REL,
    "delta_lcn": REL,
    "xcorr score": REL,
    "tailor score": REL,
    "b/y ions matched": EXACT,
    "b/y ions total": EXACT,
    "b/y ions fraction": REL,
    "b/y ion repeat match": EXACT,
    "xcorr rank": EXACT,
    "distinct matches/spectrum": EXACT,
    "sequence": EXACT,
    "modifications": EXACT,
    "unmodified sequence": EXACT,
    "protein id": EXACT,
    "flanking aa": EXACT,
    "target/decoy": EXACT,
    "original target sequence": EXACT,
    "decoy index": EXACT,
}

# assign-confidence.target.txt (masses written with 4 decimals)
ASSIGN_CONFIDENCE_TSV = {
    "file": EXACT,
    "scan": EXACT,
    "charge": EXACT,
    "retention time": REL,
    "spectrum precursor m/z": ABS_DA,
    "spectrum neutral mass": ABS_DA,
    "peptide mass": ABS_DA,
    "delta_cn": REL,
    "xcorr score": REL,
    "xcorr rank": EXACT,
    "tailor score": REL,
    "tdc q-value": QVALUE,
    "b/y ions matched": EXACT,
    "b/y ions total": EXACT,
    "b/y ions fraction": REL,
    "b/y ion repeat match": EXACT,
    "distinct matches/spectrum": EXACT,
    "sequence": EXACT,
    "unmodified sequence": EXACT,
    "protein id": EXACT,
    "flanking aa": EXACT,
}

# make-pin.pin (Percolator input; masses written with 4 decimals)
MAKE_PIN = {
    "SpecId": EXACT,
    "Label": EXACT,
    "filename": EXACT,
    "ScanNr": EXACT,
    "rt": REL_OR_NAN,
    "ExpMass": ABS_DA,
    "CalcMass": ABS_DA,
    "deltLCn": REL,
    "deltCn": REL,
    "XCorr": REL,
    "TailorScore": REL,
    "byIonsMatched": EXACT,
    "byIonsTotal": EXACT,
    "byIonsFraction": REL,
    "byIonsRepeatMatch": EXACT,
    "PepLen": EXACT,
    "Charge1": EXACT,
    "Charge2": EXACT,
    "Charge3": EXACT,
    "Charge4": EXACT,
    "Charge5": EXACT,
    "enzN": EXACT,
    "enzC": EXACT,
    "enzInt": EXACT,
    "lnNumDSP": REL,
    "dM": ABS_DA,
    "absdM": ABS_DA,
    "Peptide": EXACT,
    "Proteins": EXACT,
}

# percolator.target.psms.txt (crux percolator; scores and PEPs written with
# 6 significant digits)
PERCOLATOR_PSMS = {
    "PSMId": EXACT,
    "filename": EXACT,
    "score": REL,
    "q-value": QVALUE,
    "posterior_error_prob": QVALUE,
    "peptide": EXACT,
    "proteinIds": EXACT,
    "rt": REL,
}

# Section headings in TOLERANCES.md, mapped to the tables above.
TABLES = {
    "tide-search tsv": TIDE_SEARCH_TSV,
    "assign-confidence tsv": ASSIGN_CONFIDENCE_TSV,
    "make-pin pin": MAKE_PIN,
    "percolator psms tsv": PERCOLATOR_PSMS,
}
