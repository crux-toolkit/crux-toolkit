# Smoke tests check exit codes — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 1a: "Smoke tests check exit codes" (🟠 #754).

**Why this phase is next:**
- Phase 1 (triage) is done and is in review as #769.
- Phase 1a is the next unbuilt phase. `test/smoke-tests/features/support/CruxTester.rb` still ends `exec` with `return 0` and a `#TODO return thread.value.exitstatus`, so every "the return value should be 0" step passes whatever crux does.
- The triage repro `test/triage/issue-754/` shows it: crux exits 1, and `CruxTester#exec` returns 0.

**Branch:** `smoke-tests-check-exit-codes`, cut from upstream `develop` @ `b8166f05d`. It is not stacked on `triage-open-issues`: this phase needs nothing from #769, and fork PRs can't join a stack.

## What the real exit codes show today

I made `exec` return `thread.value.exitstatus` and ran the full suite on `b8166f05d` (Linux, the build used for triage):

- 132 scenarios; **1 fails**: `features/kojak.feature`, the `kojak_multi-xlink` example. It uses `--cross_link "nK nK 138.0681 BS3, nK DE -18.0106 EDC"` and exits **69** after "Exporting Results" with `SearchModification::residues is required`. Its `kojak_arp.kojak.txt` still matches the golden file, which is why nobody noticed.
- Every `When I run <cmd>` step is already followed by "the return value should be 0" (26 steps in 20 features).
- The four `When I run tide-index as an intermediate step` steps (cascade-search ×2, diameter, tide-search) assign `@last_ret` but nothing checks it. If one of those fails, the scenario fails later, with a confusing message, or not at all.

## Scope

In scope, per roadmap Phase 1a plus the decisions below:

1. **Return the real exit status.** `CruxTester#exec` returns `thread.value.exitstatus` (roadmap: "Return the real exit status").
2. **Intermediate steps fail on a non-zero exit.** The "as an intermediate step" step raises, naming the command and its exit code, so a failing setup command turns the scenario red at the step that failed.
3. **Every currently failing scenario is linked to an issue** (roadmap: "fix or record every scenario that had been failing unnoticed"). Today that is only `kojak_multi-xlink`:
   - File a new upstream issue for the kojak exit 69.
   - Move that example into its own `Examples:` block tagged `@known-failure` plus an issue tag. It stays runnable, and the default run skips it.
4. **A default cucumber profile** (`test/smoke-tests/cucumber.yml`) that excludes `@known-failure`. CI's existing commands (`cucumber -v -f html -o smoke-tests.html` in `main.yml`, and the same in `test.yml`) pick it up without workflow changes.
5. **A permanent negative-control scenario.** A small feature runs a command that must fail and expects a non-zero return value, so the harness itself stays tested.
6. **Release note** in `doc/user/release-notes.html` (CI requires one). It notes that no Crux outputs change.

## Explicitly out of scope

- **Fixing the kojak exit 69.** It gets an issue and a known-failure tag; the fix is its own phase (mission: one issue per PR, reproduce first). Kojak is vendored (`ext/`), so the cause may be upstream Kojak's mzIdentML export.
- **Workflow changes.** `test.yml`'s `continue-on-error` plus its later failing step, and `main.yml`'s Ubuntu-only smoke run, are left alone. Running smoke tests on more platforms is tech-stack gap 2, and #416 is a later phase.
- **#734** (empty smoke-test results artifact) and the rest of the harness (`cmp`, `fileComparator.py`, golden files). Golden files are not touched (tech-stack: "Golden files are updated only by an explicit `--update-golden` run").
- **Replacing Cucumber/Ruby** (tech-stack gap 5). That is not called for here.

## Decisions (confirmed with the user before this directory was written)

- **Scope: real exit codes plus intermediate steps.** A setup command that fails is the same blind spot as a main command that fails. The kojak failure is filed and marked, not fixed, because a fix belongs to its own reproduce-first phase.
- **Known failures use an `@known-failure` tag, excluded by the default profile.** The scenario stays visible and runnable (`cucumber -p all` or `--tags @known-failure`), the suite is green except for real regressions, and the CI workflows need no change because their result already follows cucumber's exit code. Expecting `69` was rejected: it would encode a bug as expected behaviour.
- **The harness is proven by a permanent negative test.** A scenario that expects a failing command to return non-zero keeps checking `CruxTester#exec` on every run. A one-off demonstration would prove the fix only once.

## Guardrails from mission.md / tech-stack.md

- **Invariant 9 (Fail loudly).** The point of the phase: a command that fails must turn the scenario red, and so must its setup steps.
- **"Reproduce first"** (How we work): `test/triage/issue-754/` is the reproduction, and the negative-control scenario becomes the failing-then-passing test.
- **Out of scope: modernising the repo.** Only `CruxTester.rb`, one step definition, one feature file's Examples split, a new `cucumber.yml` and one small new feature file. No harness rewrite.
- **Tech-stack, Tests and CI:** smoke tests are Ruby/Cucumber, run in CI on Ubuntu (`main.yml` on push, `test.yml` manually). This phase changes what those runs can detect, not where they run.
