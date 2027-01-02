# crux lfq: shared peaks — Plan

Numbered task groups. Each can be its own commit.

## 1. Hand-made input and failing tests

- Write a small mzML and PSM file from a Python helper in `test/golden`, as `rtinputs.py` does: two peptides with the same elemental composition sharing one peak, and a third with its own peak. Choose the intensities there, and work out the expected values in the test's comments.
- Add the cases from `validation.md` to a new `test/golden/test_lfq_shared_peaks.py`.
- Run them on the build of #792 and check that they fail for the right reason.

## 2. Keep the merged peak

- `runErrorChecking`: make `storedPeak` a reference.
- Check `--quantify-ambiguous-peptides` T and F, and the 30% rule.

## 3. One fixed order

- Add one comparison for `Identification`: scan number, charge, sequence, then the other fields.
- `CruxLFQApplication.cpp`: sort the unique identifications with it, in place of the order of the `unordered_set`.
- Threads: keep each thread's peaks in the order of their PSMs, so that the joined list doesn't depend on which thread finishes first.
- `runErrorChecking` and `mergeFeatureWith`: stable sorts.
- Write the rows of `crux-lfq-peaks.txt` in a fixed order, not in the order of an `unordered_map`.
- Look for other places where a hash table's order reaches the output, including `--normalize T` and protein quantities.

## 4. Unit tests

- In `crux_lfq_test.cpp`: merging two peaks with the same apex keeps both identifications, in either order.

## 5. Expected outputs

- Check which of the three `lfq` scenarios in the smoke tests change. Update their `good_results` only where the change is explained by this phase, with a scripted diff that lists each kind of change.

## 6. Docs

- Help text of `--quantify-ambiguous-peptides`.
- Release note: which values change, in which direction, and how to get intensities for shared peaks.

## 7. Validation pass

- Run the checks in `validation.md` locally, with at most two `tide-index` runs at a time.
- Ask the user, then run CI on four platforms, plus a red run with the copy put back. Record the results.

## 8. PR

- Ask the user, then push upstream and open a PR from `lfq-shared-peaks` into `one-retention-time-unit`, stacked on #792.
- Draft a comment for #793, which doesn't mention the thread count yet, and ask before posting.
