# Triage table

Source of truth for Phase 1 (see `requirements.md`). One row per open issue
in crux-toolkit/crux-toolkit.

## Baseline

- **Triaged against:** upstream `master` @ `0f57aa531` unless a row says
  otherwise.
- **Build:** fresh clone of `0f57aa531` (not a worktree, #755), Linux
  x86_64 (WSL2), GCC 13.3.0, CMake 3.28.3.
  `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_LATEST_PWIZ=OFF &&
  cmake --build build -j4`. `crux version`: `Crux version
  5.0.0-0f57aa531-2026-09-29`, ProteoWizard 3.0.26304, Percolator 3.07.1.

## Columns

- **Phase:** the roadmap phase the issue belongs to (`specs/roadmap.md`).
- **Category:** the `research/issues` category. It comes from the phase's
  severity marker in the roadmap, or else from its stage: B
  silent-wrong-result, C crash, D and E build, F and G usability, H
  enhancement. #439 and #452 (Phase 1) are feature requests, so
  enhancement.
- **Status:** `confirmed` · `cannot-reproduce` · `already-fixed` ·
  `excluded` (assigned to someone else; not worked on) ·
  `needs-platform` (interim only).
- **Platform:** where the repro was run (`linux`, `windows`, `macos-arm64`,
  `macos-x86_64`).
- **Repro:** `test/triage/issue-<N>/`, or the evidence of absence for an
  enhancement.
- **SHA:** the master commit the repro was run against.
- **Notes:** the wrong value seen, the fixing commit for `already-fixed`,
  the evidence-comment link, or a severity-tier concern.

| Issue | Title | Phase | Category | Status | Platform | Repro | SHA | Notes |
|---|---|---|---|---|---|---|---|---|
| [#4](https://github.com/crux-toolkit/crux-toolkit/issues/4) | Update handling of ambiguous AA masses | 29 | silent-wrong-result | | | | | |
| [#5](https://github.com/crux-toolkit/crux-toolkit/issues/5) | Change SpectrumCollection to use binary search for lookups | 81 | enhancement | | | | | |
| [#64](https://github.com/crux-toolkit/crux-toolkit/issues/64) | Tide theoretical spectra are limited to charge 2+ fragments | 63 | enhancement | | | | | |
| [#85](https://github.com/crux-toolkit/crux-toolkit/issues/85) | Specify whether a modification impacts digestion or cross-linking | 68 | enhancement | | | | | |
| [#91](https://github.com/crux-toolkit/crux-toolkit/issues/91) | Implement amino acid-dependent neutral losses | 69 | enhancement | | | | | |
| [#94](https://github.com/crux-toolkit/crux-toolkit/issues/94) | hardklor output: crux hardklor different than crux bullseye | 26 | silent-wrong-result | | | | | |
| [#110](https://github.com/crux-toolkit/crux-toolkit/issues/110) | Pass digestion rules instead of enzyme names | 67 | enhancement | | | | | |
| [#113](https://github.com/crux-toolkit/crux-toolkit/issues/113) | Modify PinWriter to use DelimitedFileWriter | 74 | enhancement | | | | | |
| [#159](https://github.com/crux-toolkit/crux-toolkit/issues/159) | MatchCollectionParser creating Proteins for Targets instead of PostProcess Proteins | 27 | silent-wrong-result | | | | | |
| [#162](https://github.com/crux-toolkit/crux-toolkit/issues/162) | Update Crux APIs | 61 | usability | | | | | |
| [#164](https://github.com/crux-toolkit/crux-toolkit/issues/164) | Add a "node" for Crux in ProteomeDiscoverer | 82 | enhancement | | | | | |
| [#165](https://github.com/crux-toolkit/crux-toolkit/issues/165) | Add support for ECD/ETD spectra to Tide | 64 | enhancement | | | | | |
| [#167](https://github.com/crux-toolkit/crux-toolkit/issues/167) | Enable --use-spec-features in Q-Ranker with modified peptides. | 73 | enhancement | | | | | |
| [#177](https://github.com/crux-toolkit/crux-toolkit/issues/177) | Bullseye does not follow spec | 26 | silent-wrong-result | | | | | |
| [#202](https://github.com/crux-toolkit/crux-toolkit/issues/202) | Improve "No search paths found!" error message | 53 | usability | | | | | |
| [#209](https://github.com/crux-toolkit/crux-toolkit/issues/209) | Percolator performs poorly in conjunction with exact p-values | 15 | silent-wrong-result | already-fixed | linux | [repro](../../test/triage/issue-209/) | 0f57aa531 | The fix proposed in the thread (give Percolator -log10 p-values) is in 1dc7df419 (kaipot, 2015-07-03, "pin writer fixes for exact p-values"): the pin has NegLog10PValue, NegLog10ResEvPValue, NegLog10CombinePValue. K562_3.mzML (801 spectra) vs lfq-pipeline-human.fasta, target PSMs at q <= 0.01: p-value scoring alone (TDC on combined p-value) 448, + Percolator 472; XCorr control 398 and 448. Percolator now improves on p-values instead of falling far below. Caveats: `--exact-p-value` is gone, so this uses `--score-function combined-p-values`; one small file, not the known-answer benchmark Phase 15 asks for. Evidence: [comment](https://github.com/crux-toolkit/crux-toolkit/issues/209#issuecomment-7569269475). |
| [#219](https://github.com/crux-toolkit/crux-toolkit/issues/219) | Enhance CMake packaging code to create installers for OS X and Windows | 48 | build | | | | | |
| [#223](https://github.com/crux-toolkit/crux-toolkit/issues/223) | Group parameter file options by command | 56 | usability | | | | | |
| [#225](https://github.com/crux-toolkit/crux-toolkit/issues/225) | tide-search results are incorrect when exact-pvalue is used with non-tsv formats | 14 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-225/) | 0f57aa531 | Now via `--score-function combined-p-values` (`--exact-p-value` is gone). The tsv is no longer corrupted: identical with and without the other formats. But on demo.ms2 with a 5 Da window (36 of 165 multi-PSM spectra have a rank-1 PSM that isn't the top XCorr), the other formats lose the ranking: SQT has no p-value and xcorr/sp rank -1 (Sp -1); mzid has `rank="-1"` and the XCorr exact p-value, not the combined p-value that ranks the PSMs; pepXML has `xcorr_rank` -1 and hits out of `hit_rank` order; pin gives every PSM of a spectrum the same SpecId (`target_0_81_2_-1`). Tied combined p-values get ranks 2 and 3 (#388). |
| [#233](https://github.com/crux-toolkit/crux-toolkit/issues/233) | All crux commands should start by outputting the Crux version number | 52 | usability | | | | | |
| [#272](https://github.com/crux-toolkit/crux-toolkit/issues/272) | tide-index should treat asterisks as stop codons | 65 | enhancement | | | | | |
| [#282](https://github.com/crux-toolkit/crux-toolkit/issues/282) | Make assign-confidence work with generic tab-delimited files | 57 | usability | | | | | |
| [#293](https://github.com/crux-toolkit/crux-toolkit/issues/293) | Add Crux version number to output files | 52 | usability | | | | | |
| [#298](https://github.com/crux-toolkit/crux-toolkit/issues/298) | Alternative output formats unavailable in conjunction with exact p-values | 14 | silent-wrong-result | already-fixed | linux | [repro](../../test/triage/issue-298/) | 0f57aa531 | The FATAL was removed in 6e41cffd1 (kaipot, 2016-08-01, "allow non-tsv output formats with exact-p-value"). On master `--exact-p-value` is no longer a tide-search option; `--score-function combined-p-values` runs with pin, pepXML, mzid and SQT all on (exit 0). Whether those outputs are right is #225. Evidence: [comment](https://github.com/crux-toolkit/crux-toolkit/issues/298#issuecomment-7568987941). |
| [#303](https://github.com/crux-toolkit/crux-toolkit/issues/303) | top-match does not work correctly for delimited files | 23 | silent-wrong-result | | | | | |
| [#311](https://github.com/crux-toolkit/crux-toolkit/issues/311) | Add use-*-ions flags to tide-index | 62 | enhancement | | | | | |
| [#318](https://github.com/crux-toolkit/crux-toolkit/issues/318) | PSMConvert fatal exception on mac os x | 38 | crash | | | | | |
| [#322](https://github.com/crux-toolkit/crux-toolkit/issues/322) | Fix lint test errors in all directories. | 47 | build | | | | | |
| [#325](https://github.com/crux-toolkit/crux-toolkit/issues/325) | Once lint errors are removed, add readability/casting test back in and fix errors | 47 | build | | | | | |
| [#332](https://github.com/crux-toolkit/crux-toolkit/issues/332) | Add PEFF support to tide-index | 66 | enhancement | | | | | |
| [#333](https://github.com/crux-toolkit/crux-toolkit/issues/333) | Allow tide-index to handle selenocysteine | 65 | enhancement | | | | | |
| [#335](https://github.com/crux-toolkit/crux-toolkit/issues/335) | Handle missing input columns in assign-confidence | 57 | usability | | | | | |
| [#346](https://github.com/crux-toolkit/crux-toolkit/issues/346) | Add to developers doc a page describing how to track Crux usage | 60 | usability | | | | | |
| [#353](https://github.com/crux-toolkit/crux-toolkit/issues/353) | Create smoke tests for cascade-search | 49 | build | | | | | |
| [#358](https://github.com/crux-toolkit/crux-toolkit/issues/358) | Cascade search file column bug | 24 | silent-wrong-result | | | | | |
| [#368](https://github.com/crux-toolkit/crux-toolkit/issues/368) | percolator -- different results based on input filetype | 10 | silent-wrong-result | excluded | | | | Assigned to caspilton; left to them, not triaged here. |
| [#375](https://github.com/crux-toolkit/crux-toolkit/issues/375) | crux percolator n-terminal modification | 11 | silent-wrong-result | excluded | | | | Assigned to caspilton; left to them, not triaged here. |
| [#378](https://github.com/crux-toolkit/crux-toolkit/issues/378) | Crux Percolator does not handle non-standard feature files properly | 21 | silent-wrong-result | already-fixed | linux | [repro](../../test/triage/issue-378/) | b8166f05d | Input: the issue's OpenSWATH pin (first 400 targets + 400 decoys of the 4.3 MB attachment, 336 kB). crux percolator now writes Percolator's own columns, `PSMId score q-value posterior_error_prob peptide proteinIds rt`, with no charge or precursor m/z. This is the fix the maintainers proposed in 2017; it came in with the Percolator 3.07.1 upgrade (51c4e0b48, 413f460a4). Remainder: crux still adds an `rt` column the input never had, as `nan` on every row (same gap as the #453 side finding, see #752). |
| [#388](https://github.com/crux-toolkit/crux-toolkit/issues/388) | Tide does not report ties properly | 13 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-388/) | 0f57aa531 | Ties made with I/L twins of every small-yeast.fasta protein (identical fragment masses). On demo.ms2, all 17 tied (scan, charge, xcorr) groups get different xcorr ranks (e.g. 2 and 3). 3 spectra are tied at the top (NFLETVELQVGLK vs NFIETVEIQVGIK); they get ranks 1 and 2, and `--top-match 1` reports only the L form. The issue says the winner is random; here it was the same with 1, 4 and 8 threads, so the order looks fixed by the index, not documented. |
| [#389](https://github.com/crux-toolkit/crux-toolkit/issues/389) | predict-peptide-ions does not allow modifications | 70 | enhancement | | | | | |
| [#396](https://github.com/crux-toolkit/crux-toolkit/issues/396) | make-pin not filling in some fields | 20 | silent-wrong-result | already-fixed | linux | [repro](../../test/triage/issue-396/) | b8166f05d | On tide-search output for demo.ms2 (`--top-match 5`, 51 PSMs), make-pin's deltLCn and deltCn have the same zero count as tide-search's delta_lcn and delta_cn (23 and 22 of 51; these are rows where Tide itself writes 0), so the values are carried over. The pin has no Sp column, and `--compute-sp` is no longer an option of any command, so Sp is no longer written as 0. Fixing commit not identified. |
| [#398](https://github.com/crux-toolkit/crux-toolkit/issues/398) | Can't build crux-support (ptr_fun wrapper error) | 43 | build | | | | | |
| [#408](https://github.com/crux-toolkit/crux-toolkit/issues/408) | pepXML splits search_hits across spectrum_queries | 22 | silent-wrong-result | cannot-reproduce | linux | [repro](../../test/triage/issue-408/) | b8166f05d | Ran with the issue's settings (`--top-match 5 --pepxml-output T`, 8 threads) on the K562 smoke mzML against `lfq-pipeline-human.fasta`. The reporter's HeLa file on Google Drive was not used. All three 8-thread runs and the 1-thread run give 715 `<spectrum_query>` for 715 distinct spectra (no spectrum split), 3523 search_hits (= tide-search.txt rows), the same hits-per-query histogram (5:679 4:28 2:8) and the same query order. Fixing commit not identified. |
| [#409](https://github.com/crux-toolkit/crux-toolkit/issues/409) | Problems with spectral-count temp files | 31 | crash | | | | | |
| [#416](https://github.com/crux-toolkit/crux-toolkit/issues/416) | Get smoke tests to work on MacOS | 46 | build | | | | | |
| [#417](https://github.com/crux-toolkit/crux-toolkit/issues/417) | error: ‘unique_ptr’ in namespace ‘std’ does not name a type | 43 | build | | | | | |
| [#418](https://github.com/crux-toolkit/crux-toolkit/issues/418) | param-medic not integrated with cascade-search | 37 | crash | | | | | |
| [#423](https://github.com/crux-toolkit/crux-toolkit/issues/423) | mzIdentML file malformed | 35 | crash | | | | | |
| [#429](https://github.com/crux-toolkit/crux-toolkit/issues/429) | Failure to parse mzid file | 35 | crash | | | | | |
| [#432](https://github.com/crux-toolkit/crux-toolkit/issues/432) | cascade-search failing at "Starting search" with (edited:) num-threads > 1 | 36 | crash | | | | | |
| [#435](https://github.com/crux-toolkit/crux-toolkit/issues/435) | Crux percolator: spectrum neutral mass and peptide mass are off by multiples of the TMT static mod | 9 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-435/) | 0f57aa531 | Comet TMT pepXML (issue's file, 70-query subset): make-pin CalcMass is 228.16 Da below Comet's calc_neutral_pep_mass (+proton) on 22/46 PSMs, all without a variable N-term mod; the static N-terminal TMT (229.16) is dropped. Correct on the other 24. Same mechanism as #375. |
| [#438](https://github.com/crux-toolkit/crux-toolkit/issues/438) | Add command for TMT/iTRAQ quantitation | 80 | enhancement | | | | | |
| [#439](https://github.com/crux-toolkit/crux-toolkit/issues/439) | Create spectrum-convert command | 1 | enhancement | | | | | |
| [#440](https://github.com/crux-toolkit/crux-toolkit/issues/440) | Allow param-medic to work in m/z or ppm | 75 | enhancement | | | | | |
| [#442](https://github.com/crux-toolkit/crux-toolkit/issues/442) | overwrite=T does not work on Windows | 39 | crash | | | | | |
| [#452](https://github.com/crux-toolkit/crux-toolkit/issues/452) | Add label-free MS1 quant | 1 | enhancement | | | | | |
| [#453](https://github.com/crux-toolkit/crux-toolkit/issues/453) | percolator reported mass seem to be wrong? (input from comet) | 9 | silent-wrong-result | already-fixed | linux | [repro](../../test/triage/issue-453/) | b8166f05d | Closed upstream on 2026-11-11 by a maintainer after their own check, so no evidence comment from us. On master, Comet's `.pin` ExpMass is now M+H, 1.00728 above comet.txt's spectrum neutral mass (scan 10: 1270.665447 → 1271.672724), which is what the Percolator adapter expects. percolator.target.psms.txt no longer has mass columns (`PSMId score q-value posterior_error_prob peptide proteinIds rt`). Side finding: on `.pin` input that column is `rt = nan` for every PSM, which is the #716 symptom on a path #740 did not cover (see #752). |
| [#457](https://github.com/crux-toolkit/crux-toolkit/issues/457) | Problem parsing mzidentml | 35 | crash | | | | | |
| [#467](https://github.com/crux-toolkit/crux-toolkit/issues/467) | Allow spectral-counts to handle multiple samples at once. | 76 | enhancement | | | | | |
| [#469](https://github.com/crux-toolkit/crux-toolkit/issues/469) | percolator "FATAL" error while trying to write pepXML | 34 | crash | | | | | |
| [#471](https://github.com/crux-toolkit/crux-toolkit/issues/471) | -nan reported as modification mass in pepxml | 12 | silent-wrong-result | cannot-reproduce | linux | [repro](../../test/triage/issue-471/) | 0f57aa531 | No nan in any pepXML Crux writes: tide-search and psm-convert print static C as `mass="160.0307"`. The reported writer is no longer used: since bc4562efe (Jul 2023) `crux percolator --pepxml-output` uses Percolator's own writer, which reads mods only from `[..]` in the pin peptide, and make-pin leaves static mods out, so static mods are now missing from that pepXML instead of nan. That writer has its own defects, candidates for new issues: it prints only PSMs under `--train-fdr`; precursor mass is in 4-significant-figure scientific notation (`1.491e+03`); `massdiff="1"` and `retention_time_sec="0.000"` are placeholders; times are local hour + 5 (`T27:13:38`); one `msms_run_summary` per PSM, all `search_engine="X! Tandem"`; a hardcoded `summary_xml` path. Evidence: [comment](https://github.com/crux-toolkit/crux-toolkit/issues/471#issuecomment-7567747007). The broken `percolator --pepxml-output` file found here is filed as [#762](https://github.com/crux-toolkit/crux-toolkit/issues/762) (2026-12-10). |
| [#478](https://github.com/crux-toolkit/crux-toolkit/issues/478) | <= in deisotope | 25 | silent-wrong-result | | | | | |
| [#485](https://github.com/crux-toolkit/crux-toolkit/issues/485) | Comet automatically adding Cysteine Static Modification | 16 | silent-wrong-result | excluded | | | | Assigned to caspilton (with kfattila) on 2026-12-09; left to them, not triaged here. |
| [#488](https://github.com/crux-toolkit/crux-toolkit/issues/488) | spectral-counts bug on Windows | 31 | crash | | | | | |
| [#491](https://github.com/crux-toolkit/crux-toolkit/issues/491) | Temporary filenames are not unique | 32 | crash | | | | | |
| [#501](https://github.com/crux-toolkit/crux-toolkit/issues/501) | Create additional smoke tests for spectral-counts | 50 | build | | | | | |
| [#533](https://github.com/crux-toolkit/crux-toolkit/issues/533) | crux comet does not support indexed databases | 40 | crash | | | | | |
| [#534](https://github.com/crux-toolkit/crux-toolkit/issues/534) | Comet decoys in target file with concat=T | 18 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-534/) | b8166f05d | The original report is fixed: `crux comet --decoy_search 1` writes `comet.txt`, `--decoy_search 2` writes `comet.target.txt`/`comet.decoy.txt`, and `crux comet --concat T` fails with "Options found that don't match comet application: concat". The follow-up the maintainers agreed on (2026-03-05) is still open: `crux pipeline --search-engine comet --concat T` does not reject `--concat`, ignores it and fails later with "Cannot perform post-processing without decoys. Set decoy_search to 1 or 2." |
| [#547](https://github.com/crux-toolkit/crux-toolkit/issues/547) | Add Comet E-value to Percolator features | 72 | enhancement | | | | | |
| [#548](https://github.com/crux-toolkit/crux-toolkit/issues/548) | Optimize DIAmeter's redundant usage of peaks_ in XCorr | 77 | enhancement | | | | | |
| [#566](https://github.com/crux-toolkit/crux-toolkit/issues/566) | Transition to Google Analytics 4 | 60 | usability | | | | | |
| [#573](https://github.com/crux-toolkit/crux-toolkit/issues/573) | Percolator calculates different lnNumDSP for targets and decoys | 7 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-573/) | 0f57aa531 | lnNumDSP 6.25958157 on all 5 targets, 6.23832464 on all 5 decoys (expected 6.2596 for all 10). make-pin writes the pin; Percolator then exits 1 because 10 PSMs are too few to train, which doesn't affect the evidence. |
| [#592](https://github.com/crux-toolkit/crux-toolkit/issues/592) | DIAmeter produces extraneous output files | 41 | crash | | | | | |
| [#593](https://github.com/crux-toolkit/crux-toolkit/issues/593) | DeepRT tutorial | 59 | usability | | | | | |
| [#609](https://github.com/crux-toolkit/crux-toolkit/issues/609) | Create tutorial for pipeline command | 59 | usability | | | | | |
| [#620](https://github.com/crux-toolkit/crux-toolkit/issues/620) | Allow multithreading in DIAmeter | 78 | enhancement | | | | | |
| [#638](https://github.com/crux-toolkit/crux-toolkit/issues/638) | Spectral Count keeps rejecting protein database | 30 | crash | | | | | |
| [#645](https://github.com/crux-toolkit/crux-toolkit/issues/645) | remove one of the fragment p-values from diameter | 28 | silent-wrong-result | | | | | |
| [#651](https://github.com/crux-toolkit/crux-toolkit/issues/651) | Crux won't build on latest version of MacOS for Apple M1 chip | 45 | build | | | | | |
| [#652](https://github.com/crux-toolkit/crux-toolkit/issues/652) | DIAMeter should remove all output files at launch. | 41 | crash | | | | | |
| [#665](https://github.com/crux-toolkit/crux-toolkit/issues/665) | DIAmeter quantification | 79 | enhancement | | | | | |
| [#670](https://github.com/crux-toolkit/crux-toolkit/issues/670) | Convert Ruby scripts in test/smoke to Python | 51 | build | | | | | |
| [#672](https://github.com/crux-toolkit/crux-toolkit/issues/672) | add b/y ions fractions to txt-formats | 71 | enhancement | | | | | |
| [#683](https://github.com/crux-toolkit/crux-toolkit/issues/683) | Add support to handle PEFF format in tide index. | 66 | enhancement | | | | | |
| [#705](https://github.com/crux-toolkit/crux-toolkit/issues/705) | Dissociate --auto_fragment_bin_tol from Comet | 55 | usability | | | | | |
| [#707](https://github.com/crux-toolkit/crux-toolkit/issues/707) | Wrong default protein delimiter for make-pin.pin | 19 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-707/) | b8166f05d | In a FASTA where every protein has a copy (so every peptide is shared), tide-search writes `COPY_YGL009C(98),YGL009C(98)`. make-pin writes the two proteins as tab-separated trailing fields (`[COPY_YGL009C][YGL009C]`, `PinWriter.cpp:358` joins with `'\t'`), while crux percolator passes `--protein-name-separator ,`. Result: all 13 target PSMs in percolator.target.psms.txt have a single protein in `proteinIds` (e.g. `[YOR168W]`), so the second protein is lost. |
| [#711](https://github.com/crux-toolkit/crux-toolkit/issues/711) | Add crux-lfq to main page | 58 | usability | | | | | |
| [#712](https://github.com/crux-toolkit/crux-toolkit/issues/712) | subtract-index not working | 33 | crash | | | | | |
| [#716](https://github.com/crux-toolkit/crux-toolkit/issues/716) | RT values are nan in percolator output | 8 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-716/) | 0f57aa531 | demo.ms2 has `I RTime` on 76 of its 150 scans (corrected 2026-12-10 during #752; the PSMs below include scans with RT). Comet → Percolator gives rt = -1 on all 830 pin rows and 118 target PSMs from comet.txt, and rt = 0 from comet.pep.xml. The pepXML path already shows #752's "0 looks real" problem on master. |
| [#722](https://github.com/crux-toolkit/crux-toolkit/issues/722) | spectrum-converter is missing from home page | 58 | usability | | | | | |
| [#723](https://github.com/crux-toolkit/crux-toolkit/issues/723) | Selecting ion types in tide-search | 62 | enhancement | | | | | |
| [#731](https://github.com/crux-toolkit/crux-toolkit/issues/731) | The comet variable modification format differs from crux comet to comet standalone | 17 | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-731/) | 0f57aa531 | Standalone Comet (Comet.cpp) requires exactly 8 fields and parses `min,max` and up to two neutral losses; `CometApplication::setVarMod` reads only the first 7 with no count check. On demo.ms2 with phospho STY: the 8th field (neutral loss 97.976896) is silently dropped, so comet.txt is byte-identical to the 7-field run; 6 and 10 fields are accepted without a warning; `2,3` in field 4 gives `FATAL: Could not convert string '2,3'` then a segfault (exit 139). The crux default `0.0 null 0 3 -1 0 0` is itself 7 fields, which standalone Comet rejects. |
| [#735](https://github.com/crux-toolkit/crux-toolkit/issues/735) | `-fpermissive` in the Comet patch obsolete? | 44 | build | | | | | |
| [#736](https://github.com/crux-toolkit/crux-toolkit/issues/736) | Faster repeated builds in the CI | 6 | build | | | | | |
| [#742](https://github.com/crux-toolkit/crux-toolkit/issues/742) | change comet index idx file name | 54 | usability | | | | | |
| [#752](https://github.com/crux-toolkit/crux-toolkit/issues/752) | make-pin/Percolator report rt = 0 when the search results have no retention time | 8a | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-752/) | b8166f05d | Triaged on current master b8166f05d, because the issue is about behaviour after #740, which 0f57aa531 doesn't have (`output.txt` is 0f57aa531, `output-b8166f05d.txt` is master). demo.ms2 has RT on 76 of 150 scans. On master, "no RT" is written as `rt = 0` on every path: comet.txt → Percolator gives 0 for all 118 target PSMs, including the 47 whose scans have RT (comet.txt has no RT column); comet.pep.xml and tide-search.txt give the real RT in seconds where the scan has one and 0 where it doesn't. On 0f57aa531 the comet.txt path gives -1 and pepXML 0 for all. The pepXML and Tide paths report RT in seconds while the ms2 has minutes (scan 158: 4.2795 → 256.8), relevant to #753. |
| [#753](https://github.com/crux-toolkit/crux-toolkit/issues/753) | Retention-time units differ between spectrum and PSM readers | 8b | silent-wrong-result | confirmed | linux | [repro](../../test/triage/issue-753/) | b8166f05d | tide-search's `retention time` column takes its unit from the input format: mzML scan start time in minutes is copied as is (sliced-mzml scan 20: 94.0133 min → 94.0133), mzXML `PT..S` seconds as is (small.raw2xml scan 33: 19.7116 → 19.7116), and ms2 `I RTime` minutes are multiplied by 60 (demo.ms2 scan 17: 3.5071 → 210.4260). The same column is minutes for one input format and seconds for the others. |
| [#754](https://github.com/crux-toolkit/crux-toolkit/issues/754) | Smoke tests never check crux's exit code (CruxTester.exec always returns 0) | 1a | crash | confirmed | linux | [repro](../../test/triage/issue-754/) | 0f57aa531 | `tide-search` on missing inputs exits 1; `CruxTester#exec` returns 0 for the same command. |
| [#755](https://github.com/crux-toolkit/crux-toolkit/issues/755) | tide-search crashes when crux is built outside a git checkout (CRUX_VERSION has no date) | 1b | crash | confirmed | linux | [repro](../../test/triage/issue-755/) | 0f57aa531 | No crux build needed: make-version-header.cmake yields `5.0.0` for worktree and tarball layouts, and getDateFromCurxVersion() compiled from src/util/crux-utils.cpp throws `basic_string::substr` on it. The full tide-search crash isn't re-run from a worktree build. |
| [#756](https://github.com/crux-toolkit/crux-toolkit/issues/756) | Comet can't read the K562 smoke-test mzML files (committed with CRLF line endings) | 2a | build | confirmed | linux | [repro](../../test/triage/issue-756/) | 0f57aa531 | Root cause differs from the issue: the committed index is stale (1/101, 5/802, 7/672 offsets point at an element), not the CRLF endings. sliced-mzml.mzML: exit 249 as committed and as LF with old index; exit 0 and 344 PSM rows with the index recomputed, whether CRLF or LF. Fix should re-index; `-text` in .gitattributes still prevents a recurrence. |
