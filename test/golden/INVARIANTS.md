# Scientific invariants

The golden tests also check scientific invariants on every output they produce (mission invariants 3, 4 and 5; `specs/tech-stack.md` §1). The checks are in `invariants.py`. `test_invariants_on_golden.py` runs them on the output that the current binary has just written, not on the golden files. Tolerances follow [`TOLERANCES.md`](TOLERANCES.md), including its rounded-output rule.

## Checks

| Check | Definition |
|---|---|
| `no_nan_inf` | No cell is NaN or Inf, unless TOLERANCES.md allows it for that column (only `rt` in the pin). |
| `target_decoy_symmetry` | Targets and decoys have the same columns. Every feature is finite for both. Each feature in the derivation table below is derived from its source the same way for targets and decoys. This is checked row by row, and violations are reported by label. |
| `monotone_qvalues` | With rows sorted from the best score to the worst, by the score the q-values were computed from, q-values never decrease. Rows with tied scores form a group. No q-value in a group may be below the largest q-value of a better group. |
| `peptide_mass` | `M = Σ residue masses + H₂O + Σ modification deltas`, within 1e-6 Da, or within the rounding of the written value if that's larger. |
| `precursor_mz` | `m/z = (S + z · m_proton) / z` for neutral mass `S` and charge `z`, within 1e-6, or within the rounding of both written values if that's larger. |

**Reference masses.** Residue masses are computed from elemental compositions and NIST monoisotopic atomic masses, so they don't come from Crux. `m_proton = 1.007276466621` Da (CODATA 2018).
- Static modifications use the values declared on the command line or in the defaults. The test passes them in: `C+57.02146`, tide-index's default. The outputs round them, or leave them out.
- Variable modifications use the delta written in the output.

A check that applies to an output but can't find a column it needs fails; it doesn't skip.

### Feature derivations (target_decoy_symmetry)

For `make-pin.pin`, each feature is compared with the tide-search row it came from. The row is matched on label, scan, charge and rank from `SpecId`.

`lnNumDSP` is the exception: a decoy's value comes from its spectrum's target row (same file, scan and charge), not its own. The decoy file reports the decoy candidate count, which can differ from the target count; a feature that differs by label lets Percolator learn the label (#573). A decoy whose spectrum has no target row fails the check.

| Feature | Derived from |
|---|---|
| `ScanNr` | `scan` |
| `ExpMass` | `spectrum neutral mass` + m_proton |
| `CalcMass` | `peptide mass` + m_proton |
| `deltCn`, `deltLCn` | `delta_cn`, `delta_lcn` |
| `XCorr`, `TailorScore` | `xcorr score`, `tailor score` |
| `byIonsMatched`, `byIonsTotal`, `byIonsFraction` | the `b/y ions …` columns |
| `PepLen` | length of `sequence` |
| `Charge1`–`Charge3` | 1 if `charge` is that value, else 0 |
| `lnNumDSP` | ln(`distinct matches/spectrum` of the spectrum's **target** row), for both labels (#573) |
| `dM`, `absdM` | (`ExpMass` − `CalcMass`) / z, and its absolute value |

Tolerances:
- counts and indicators: exact;
- scores: relative 1e-6, or the written rounding;
- masses: 1e-3 Da. This check asks whether targets and decoys use the same formula, and a wrong formula (a missing proton, a different mod) is off by far more than 1e-3 Da. How precisely the masses are computed is checked by `peptide_mass` and `precursor_mz`.

For the tide-search target and decoy files, the derived feature is `b/y ions fraction` = matched / total. Each file's `target/decoy` column must also match the file it is in.

## Applicability matrix

Each cell is one of:
- `applies`: the check runs and must pass;
- `xfail #N`: the check runs, fails today because of issue #N, and is a strict expected failure. When #N is fixed, the run fails until the marker is removed, here and in `test_invariants_on_golden.py`;
- `n/a`: the check doesn't run, for the reason given.

| Output | `no_nan_inf` | `target_decoy_symmetry` | `monotone_qvalues` | `peptide_mass` | `precursor_mz` |
|---|---|---|---|---|---|
| `tide-search tsv` | applies | applies | n/a: no q-values | xfail #782 | applies |
| `assign-confidence tsv` | applies | n/a: targets only | applies | xfail #782 | applies |
| `make-pin pin` | applies | applies | n/a: no q-values | xfail #782 | n/a: no m/z column |
| `make-pin pin (K562)` | applies | applies | n/a: no q-values | xfail #782 | n/a: no m/z column |
| `percolator psms tsv (K562)` | applies | n/a: targets only | applies | n/a: no peptide mass column | n/a: no m/z column |

`test_invariants.py` checks that this table matches `MATRIX` in `test_invariants_on_golden.py`.

## Known violations

- **`peptide_mass`, on every output (#782).** Peptide masses are 1.2e-5 to 5.2e-5 Da below the reference in tide-search, and up to 1.5e-4 Da off in make-pin. Three causes are likely; see the issue.
  - Crux's residue mass table has 5 decimals (`src/util/mass.cpp`, `src/util/AminoAcidUtil.cpp`), so the error grows with peptide length.
  - make-pin also recomputes `CalcMass` in single precision (`FLOAT_T` is `float` unless `USE_DOUBLES` is defined), which differs from tide-search's `peptide mass` by up to about 1.2e-4 Da.

## Notes on the outputs

- **Two pipelines** (see `conftest.py`): the demo one (`demo.ms2`, `small-yeast.fasta`) and a K562 one (`20100614_Velos1_TaGe_SA_K562_3.mzML`, `lfq-pipeline-human.fasta`). In the K562 one, tide-index can't make decoys for 17 low-complexity human peptides, so scan 11602 (charge 2) has 7 target candidates and 6 decoy candidates. Before the #573 fix, make-pin wrote ln 7 for the target and ln 6 for the decoy, and `target_decoy_symmetry` failed there. In the demo pipeline the counts are equal on every spectrum, which is why the check couldn't see the bug.

- **assign-confidence's score.** For tide-search input, assign-confidence computes q-values from `tailor score`, not XCorr. Its log says "Automatically detected score type: tailor score". So `monotone_qvalues` sorts by `tailor score`. Sorted by XCorr, the q-values aren't monotone, which is expected.
- **Retention time.** A scan with no retention time in the spectrum file has an empty field, or `nan` in a pin, never 0 (#716, #752). `test_retention_time.py` checks every row against the spectrum file. Times are in minutes, whatever the input format (#753); `test_retention_time_units.py` checks that.
- **Shared peaks in `crux lfq`.** A peak that fits two peptides is reported as ambiguous for both, and the output is the same for any folder, thread count and order of PSMs (#793). `test_lfq_shared_peaks.py` checks the intensities against values worked out by hand.
