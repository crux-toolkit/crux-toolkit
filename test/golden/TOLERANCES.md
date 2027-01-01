# Golden-output tolerance policy

The golden tests compare each Crux output with a committed golden file, one cell at a time. Each column belongs to one tolerance class. This file is the policy, and `columns.py` implements it. `test_compare.py` checks that the column tables below match `columns.py`.

The policy comes from `specs/tech-stack.md` §1 ("Golden-output oracle"). It is also what will judge cross-platform runs (mission invariant 2). Set a column's class from what the value *is*, not from what one machine happens to print.

## Classes

| Class | Rule | Used for |
|---|---|---|
| `exact` | The text is identical. | Identifiers, file names, scan numbers, sequences, modification strings, protein IDs, charges, ranks, counts, labels. |
| `abs_da` | \|actual − expected\| ≤ 1e-6. | Masses, neutral or m/z (Da or Th). |
| `rel` | \|actual − expected\| ≤ 1e-6 × \|expected\|. | Scores and other real-valued results (XCorr, Tailor, delta_cn, E-values, Percolator scores). |
| `qvalue` | `rel`, and the rank order of the rows by this column is identical (ties stay ties). | q-values and PEPs. |

The file as a whole must also match exactly in:
- the column names and their order;
- the number of rows;
- the row order.

The row order is the order Crux writes. Golden runs pin anything that changes it, such as the thread count.

## Rules

- **Rounded output.** A number can't be compared more finely than it is written. For `abs_da`, `rel` and `qvalue`, the tolerance is never less than half a unit in the last decimal written in the golden value. With 8 decimals, that's 5e-9. Example: a `rel` value of `0.00000012` allows ±5e-9, not ±1.2e-13.
- **Masses need precision.** Golden runs set `--mass-precision` high enough that the rounding is below 1e-6 Da: 7 or more, and the tests use 8. Otherwise the rounded-output rule would loosen `abs_da` to the default 4 decimals (±5e-5).
- **NaN/Inf.** A NaN or Inf in any cell fails the comparison, unless that column's class is marked "NaN allowed" in the tables below. Then the other file must hold the same value. Only `rt` in the pin allows it. Each column that does needs a reason (mission invariant 4).
- **Looser tolerances** need a written reason for that column in the tables below. "It differed on my machine" is not a reason.
- **Unknown columns** fail the comparison. A new output column needs a class here and in `columns.py` before its golden file can pass.
- **Updating golden files.** Only `pytest test/golden --crux <crux> --update-golden` changes them, and the PR that does it must explain the diff.

## Column tables

### tide-search tsv

`tide-search.target.txt` and `tide-search.decoy.txt`.

| Column | Class | Reason |
|---|---|---|
| `file` | `exact` | Input file name, passed by relative name. |
| `scan` | `exact` | Scan number from the spectrum file. |
| `charge` | `exact` | Integer charge state. |
| `retention time` | `rel` | Real value carried over from the spectrum file; empty if the scan has none. |
| `spectrum precursor m/z` | `abs_da` | Mass (m/z). |
| `spectrum neutral mass` | `abs_da` | Mass (Da). |
| `peptide mass` | `abs_da` | Mass (Da). |
| `delta_cn` | `rel` | Score difference. |
| `delta_lcn` | `rel` | Score difference. |
| `xcorr score` | `rel` | Score. |
| `tailor score` | `rel` | Score. |
| `b/y ions matched` | `exact` | Count. |
| `b/y ions total` | `exact` | Count. |
| `b/y ions fraction` | `rel` | Ratio of two counts. |
| `b/y ion repeat match` | `exact` | Count. |
| `xcorr rank` | `exact` | Rank. |
| `distinct matches/spectrum` | `exact` | Count. |
| `sequence` | `exact` | Peptide sequence. |
| `modifications` | `exact` | Modification string. |
| `unmodified sequence` | `exact` | Peptide sequence. |
| `protein id` | `exact` | Protein identifiers and positions. |
| `flanking aa` | `exact` | Residues. |
| `target/decoy` | `exact` | Label. |
| `original target sequence` | `exact` | Peptide sequence. |
| `decoy index` | `exact` | Integer index. |

### assign-confidence tsv

`assign-confidence.target.txt`. `assign-confidence` doesn't accept `--mass-precision`, so masses are written with 4 decimals, and the rounded-output rule allows ±5e-5.

| Column | Class | Reason |
|---|---|---|
| `file` | `exact` | Input file name. |
| `scan` | `exact` | Scan number. |
| `charge` | `exact` | Integer charge state. |
| `retention time` | `rel` | Real value; empty if the scan has none. |
| `spectrum precursor m/z` | `abs_da` | Mass (m/z). |
| `spectrum neutral mass` | `abs_da` | Mass (Da). |
| `peptide mass` | `abs_da` | Mass (Da). |
| `delta_cn` | `rel` | Score difference. |
| `xcorr score` | `rel` | Score. |
| `xcorr rank` | `exact` | Rank. |
| `tailor score` | `rel` | Score. |
| `tdc q-value` | `qvalue` | q-value. |
| `b/y ions matched` | `exact` | Count. |
| `b/y ions total` | `exact` | Count. |
| `b/y ions fraction` | `rel` | Ratio of two counts. |
| `b/y ion repeat match` | `exact` | Count. |
| `distinct matches/spectrum` | `exact` | Count. |
| `sequence` | `exact` | Peptide sequence. |
| `unmodified sequence` | `exact` | Peptide sequence. |
| `protein id` | `exact` | Protein identifiers and positions. |
| `flanking aa` | `exact` | Residues. |

### make-pin pin

`make-pin.pin`, the Percolator input. `make-pin` doesn't accept `--mass-precision`, so masses are written with 4 decimals.

| Column | Class | Reason |
|---|---|---|
| `SpecId` | `exact` | Identifier: label, file index, scan, charge, rank. |
| `Label` | `exact` | 1 for target, -1 for decoy. |
| `filename` | `exact` | Input file name. |
| `ScanNr` | `exact` | Scan number. |
| `rt` | `rel` (NaN allowed) | Real value; `nan` if the scan has none, because Percolator stops on an empty field here. |
| `ExpMass` | `abs_da` | Mass (Da, M+H). |
| `CalcMass` | `abs_da` | Mass (Da, M+H). |
| `deltLCn` | `rel` | Score difference. |
| `deltCn` | `rel` | Score difference. |
| `XCorr` | `rel` | Score. |
| `TailorScore` | `rel` | Score. |
| `byIonsMatched` | `exact` | Count. |
| `byIonsTotal` | `exact` | Count. |
| `byIonsFraction` | `rel` | Ratio of two counts. |
| `byIonsRepeatMatch` | `exact` | Count. |
| `PepLen` | `exact` | Count. |
| `Charge1` | `exact` | 0/1 indicator. |
| `Charge2` | `exact` | 0/1 indicator. |
| `Charge3` | `exact` | 0/1 indicator. |
| `Charge4` | `exact` | 0/1 indicator (written when the data has charge 4). |
| `Charge5` | `exact` | 0/1 indicator (written when the data has charge 5). |
| `enzN` | `exact` | 0/1 indicator. |
| `enzC` | `exact` | 0/1 indicator. |
| `enzInt` | `exact` | Count. |
| `lnNumDSP` | `rel` | Log of a count. |
| `dM` | `abs_da` | Mass difference (Da). |
| `absdM` | `abs_da` | Mass difference (Da). |
| `Peptide` | `exact` | Peptide with flanking residues. |
| `Proteins` | `exact` | Protein identifiers. |

### percolator psms tsv

`percolator.target.psms.txt` from `crux percolator`. Scores and PEPs are written with 6 significant digits, so the rounded-output rule sets their tolerance.

| Column | Class | Reason |
|---|---|---|
| `PSMId` | `exact` | Identifier: label, file index, scan, charge, rank. |
| `filename` | `exact` | Input file name. |
| `score` | `rel` | Percolator score. |
| `q-value` | `qvalue` | q-value. |
| `posterior_error_prob` | `qvalue` | Posterior error probability; its rank order must hold, as for q-values. |
| `peptide` | `exact` | Peptide with flanking residues. |
| `proteinIds` | `exact` | Protein identifiers. |
| `rt` | `rel` | Retention time; empty if the scan has none. |
