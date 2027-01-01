Feature: harness
  The smoke-test harness reports crux's real exit status (#754), so a
  command that fails turns its scenario red.

Scenario: A command that fails returns a non-zero status
  Given the path to Crux is ../../src/crux
  And I want to run a test named harness_missing_input
  And I pass the arguments --overwrite T --output-dir crux-output/harness no-such-file.ms2 no-such-index
  When I run tide-search
  Then the return value should be 1
