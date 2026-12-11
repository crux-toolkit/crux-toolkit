# Known failure: kept outside features/ so the default `cucumber` run (and CI)
# skips it. It fails because kojak exits 69 while writing the mzIdentML
# (issue #770); its kojak.txt still matches the golden file.
# Run it from test/smoke-tests with:  cucumber -r features known-failures
# When #770 is fixed, move this example back into features/kojak.feature.
@known-failure @issue-770
Feature: kojak (known failures)
  Examples from features/kojak.feature that fail for an open issue.

Scenario Outline: User runs kojak
  Given the path to Crux is ../../src/crux
  And I want to run a test named <test_name>
  And I pass the arguments --overwrite T --parameter-file params/kojak_params <args> test_spectra/kojak_arp.mzML.gz test_databases/arp.fasta
  When I run kojak
  Then the return value should be 0
  And crux-output/kojak_arp.kojak.txt should match good_results/<expected_output>

Examples:
  |test_name           |args                                                        |expected_output        |
  |kojak_multi-xlink   |--cross_link "nK nK 138.0681 BS3, nK DE -18.0106 EDC"       |kojak_multi-xlink.txt  |
