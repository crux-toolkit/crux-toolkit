# crux lfq: shared peaks — Requirements

**Roadmap source:** `specs/roadmap.md`, Phase 8c — "crux lfq: a peak shared by two peptides" (#793, open and unassigned). Phase 8b is in review as #792.

**Branch:** `lfq-shared-peaks`, cut from `one-retention-time-unit` (#792) at 97c98c3e2, stacked like the earlier phases.

## The bug, as it stands today

Measured on 2027-01-02 with the build of #792, one Percolator PSM file and `20100614_Velos1_TaGe_SA_K562_3.mzML`. EGVVECSFVK and EYQELMNVK have the same m/z and the same peak apex.

| Run | EGVVECSFVK | EYQELMNVK |
|---|---|---|
| file in folder `a`, 1 thread | 0, `NotDetected` | 691907, `MSMS` |
| file in folder `folder2`, 1 thread | 691907, `MSMS` | 0, `NotDetected` |
| file in folder `a`, `--num-threads 4` | 691907, `MSMS` | 0, `NotDetected` |

- **One peptide is lost.** `runErrorChecking` (`src/app/crux-lfq/Utils.cpp`) merges peaks with the same apex into a copy (`ChromatographicPeak storedPeak = it->second`) and throws the copy away.
- **`--quantify-ambiguous-peptides` has no effect on shared peaks,** because no peak ever has two peptides after that step. The code that handles them in `calculatePeptideResults` never runs.
- **`PSMs Mapped` is too low.** Peaks with several PSMs of one peptide are merged in the same place. With the merge kept, 52 rows of `crux-lfq-peaks.txt` change; AEGYAEGDLTLYHR goes from 1 to 3.
- **The order of the PSMs isn't fixed.** It decides which peptide wins, and which PSM's retention time, charge and m/z a peak shows. It depends on an `unordered_set` whose hash includes the path, on which thread finishes first, and on `std::sort` with ties. Two identical runs with 4 threads gave different `crux-lfq-peaks.txt` files: 23 rows differ.

## Scope

1. **Keep the merged peak,** so that a shared peak lists both peptides and `PSMs Mapped` counts all PSMs.
2. **Use the existing rules for shared peaks:** see the decisions below.
3. **One fixed order of PSMs,** used wherever "the first one" matters, and one fixed order of rows in `crux-lfq-peaks.txt`.
4. **Same output for any folder, thread count, repeated run and order of rows in the PSM file,** except for the path that the output itself shows.
5. **Docs:** a correct help text for `--quantify-ambiguous-peptides`, which now talks about peptides "not unique to a single protein", and a release note.

## Explicitly out of scope

- **Match-between-runs.** It isn't implemented in Crux, so the branches for MBR peaks in `runErrorChecking` stay as they are.
- **Splitting a shared peak's intensity between its peptides.** That would be a new method.
- **How peaks are found, cut and integrated.**
- **Peptides with the same sequence but different modifications.** `crux lfq` groups by sequence in some places and by modified sequence in others. If this turns out to matter for shared peaks, record it and ask, rather than change it here. *(It did matter. The user chose to fix the shared-peak case here: see the results in `validation.md`.)*
- **#794** (MGF crash) is Phase 41a.

## Decisions (confirmed with the user before this directory was written)

- **Ambiguous by default.** With `--quantify-ambiguous-peptides F` (the default), both peptides get intensity 0 and `MSMSAmbiguousPeakfinding`. With `T`, both get the peak's full intensity and the same label. This is what the existing code was written to do.
  - It also keeps the existing 30% rule: a peptide that has its own peak as well only becomes ambiguous if the shared peak is more than 30% of the two intensities together.
- **Order by scan number,** lowest first. Ties are broken by charge, then sequence, then the remaining fields, so that no tie is left to chance.
- **Proof by a small hand-made file:** an mzML with known peaks, where two peptides share one peak and a third has its own, and expected intensities worked out by hand.

## Behaviour changes to announce

- A peptide that got a shared peak's whole intensity now gets 0 by default, and is marked ambiguous. Protein quantities that used that value can change.
- `PSMs Mapped` goes up for peaks with several PSMs.
- The retention time, charge and m/z of some peaks change, because the PSM with the lowest scan number is now shown.

## Guardrails from mission.md / tech-stack.md

- **Invariant 1 (reproducibility):** the same result whatever the thread count, run or file location. This is the invariant the bug breaks.
- **Invariant 2 (cross-platform):** no order may come from a hash table or an unstable sort, because these differ between standard libraries.
- **Invariant 4 (no silent invalid values):** a peptide that loses its peak must say why.
- **Invariant 7 (reference implementations):** the code follows FlashLFQ, which was not run for this phase.
