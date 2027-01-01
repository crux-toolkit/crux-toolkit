"""Tolerance class of every column in the files the golden tests compare.

This mirrors the tables in TOLERANCES.md; test_compare.py checks that the
two agree. A column that isn't listed makes the comparison fail, so every
new column gets a class on purpose.
"""
from compare import Column

EXACT = Column("exact")
ABS_DA = Column("abs_da")
REL = Column("rel")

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

# Section headings in TOLERANCES.md, mapped to the tables above.
TABLES = {
    "tide-search tsv": TIDE_SEARCH_TSV,
}
