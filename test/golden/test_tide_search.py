"""Golden test: tide-index + tide-search on the smoke-test data.

The seed and thread count are fixed so the output is reproducible: with
more than one thread, tide-search writes the same rows in a different order
(#780).
--mass-precision 8 writes masses finely enough for the 1e-6 Da tolerance.
"""
from columns import TIDE_SEARCH_TSV

INDEX_ARGS = ["--seed", "1"]
SEARCH_ARGS = ["--num-threads", "1", "--mass-precision", "8"]


def test_tide_search_demo(run_crux, smoke_input, golden, tmp_path):
  fasta = smoke_input("small-yeast.fasta")
  spectra = smoke_input("demo.ms2")
  run_crux("tide-index", *INDEX_ARGS, "--output-dir", "index-out",
           fasta, "small-yeast-index")
  run_crux("tide-search", *SEARCH_ARGS, "--output-dir", "search-out",
           spectra, "small-yeast-index")
  for kind in ("target", "decoy"):
    golden(tmp_path / "search-out" / f"tide-search.{kind}.txt",
           f"tide-search/tide-search.{kind}.txt", TIDE_SEARCH_TSV)
