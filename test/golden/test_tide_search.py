"""Golden tests: the tide-search pipeline on the smoke-test data.

tide-index + tide-search on demo.ms2 and small-yeast.fasta, then
assign-confidence and make-pin on the search results (see TIDE_PIPELINE in
conftest.py). Each output is compared with its golden file.
"""
import pytest

from columns import ASSIGN_CONFIDENCE_TSV, MAKE_PIN, TIDE_SEARCH_TSV

GOLDEN = {
    "tide-search.target.txt": TIDE_SEARCH_TSV,
    "tide-search.decoy.txt": TIDE_SEARCH_TSV,
    "assign-confidence.target.txt": ASSIGN_CONFIDENCE_TSV,
    "make-pin.pin": MAKE_PIN,
}


@pytest.mark.parametrize("name", GOLDEN)
def test_tide_pipeline_golden(tide_pipeline, golden, name):
  golden(tide_pipeline[name], f"tide-search/{name}", GOLDEN[name])
