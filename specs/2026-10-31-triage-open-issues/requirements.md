# Triage open issues — Requirements

**Roadmap source:** `specs/roadmap.md`, Stage A, Phase 1 — "Triage
snapshot". It is the first phase of the safety net, and nothing in it exists
yet: there is no `specs/2026-*` folder, no triage table and no status label
on any upstream issue. Every later phase assumes it knows which issues are
real on current `master`, so this comes before #754 (Phase 1a).

**Branch:** `triage-open-issues`, cut from `specs/constitution` @
`0a362eecf` (the top of the stack #740 → #757 → #758). Triage itself runs
against upstream `master` @ `0f57aa531` (2026-09-29), the baseline named in
`tech-stack.md` and `research/protocol.md`.

## Scope

In scope, per roadmap Phase 1 plus the decisions below:

1. **All 100 open issues.** The 95 in the roadmap's coverage list plus the
   five opened after the snapshot (#752, #753, #754, #755, #756). Each gets
   exactly one status:
   - `confirmed` — the bug reproduces on `0f57aa531`, or the requested
     enhancement is still absent;
   - `cannot-reproduce` — the documented steps no longer show the bug;
   - `already-fixed` — the bug or request is resolved on `master`, with the
     commit or PR that fixed it where it can be found;
   - `needs-platform` — interim only, for issues that can only be run on
     Windows or macOS, until the platform run in plan step 5 settles them.
2. **A committed triage table**, `triage.md` in this folder: issue, title,
   roadmap phase, category, status, platform, repro link, master SHA,
   notes. It is the source of truth and is reviewed in the PR.
3. **A repro for every bug** under `test/triage/issue-<N>/`: a short
   `repro.sh` (exact command line and parameters) and the smallest input
   that shows the behaviour, committed alongside. Inputs already in
   `test/smoke-tests/` are referenced, not copied.
4. **Enhancements** (21 issues labelled `enhancement`, plus the Stage H
   requests without the label) are checked for whether the feature now
   exists. They get a `repro.sh` only when a command can demonstrate the
   absence (e.g. an unknown-parameter error).
5. **#439 and #452** are verified specifically: the roadmap expects both to
   be `already-fixed` (`spectrum-convert` and `crux-lfq` exist).
6. **Research records:** one `research/issues/issue-<N>.yaml` per issue on
   the local `research/scaffold` branch, with `reproduction.status` and
   `notes` filled and `record_filled` set to the day of the run (protocol:
   no back-filling beyond 7 days).
7. **GitHub status labels** — `triage:confirmed`,
   `triage:cannot-reproduce`, `triage:already-fixed` — created and applied
   **after** the triage PR merges into `develop`.

## Explicitly out of scope

- **Fixing anything.** A repro that reveals a trivial fix still waits for
  its own phase. Mission: "Reproduce first … no reproduction, no fix", and
  the roadmap says no issue fixes until Stage A exists.
- **Failing tests in the test suites.** `repro.sh` scripts are triage
  evidence, not CI tests. Turning them into unit/golden tests is each fix
  phase's first step (definition of done, bullet 1). They aren't wired into
  CMake or Cucumber here.
- **Re-ordering the roadmap.** If triage shows an issue is in the wrong
  severity tier, it is noted in `triage.md` and raised in the PR, not edited
  into `roadmap.md` in this branch.
- **Closing issues before merge.** See decisions.
- **Any change to `src/` or `ext/`.** Out of scope per `mission.md`
  (no unrelated change to old code).

## Decisions (confirmed with the user before this directory was written)

- **Status lives in a committed table, mirrored to GitHub labels after
  merge.** The table is reviewable and versioned with the evidence. Labels
  make status visible on the issue list, but they change the shared repo,
  so they wait until maintainers have accepted the triage PR.
- **Every bug gets a script and a small committed input.** Commands alone
  would rest on issue attachments that may be gone or large. Platform-only
  bugs are run on the matching GitHub Actions runner with that OS's
  `master` build; if that isn't possible, they stay `needs-platform` and are
  listed in the PR. Enhancements are only checked for absence.
- **Evidence comments now, closing after merge.** `already-fixed` and
  `cannot-reproduce` issues get a comment with the evidence (command,
  output, SHA) during triage. They are closed only once the triage PR has
  merged into `develop`, so a reviewer can still challenge a status first.

## Guardrails from mission.md / tech-stack.md

- **Reproduce first / record evidence and close** (mission, How we work):
  an `already-fixed` or `cannot-reproduce` status needs the same evidence as
  `confirmed` — the command run, its output and the SHA.
- **Invariant 9, fail loudly:** an issue whose repro produces plausible
  output with no error (e.g. NaN RT, #716) is `confirmed` only if the wrong
  value is shown, not just that the command ran.
- **Out of scope: modernization.** `test/triage/` adds files only; no
  existing test, build file or workflow changes, except a dispatch-only
  workflow for the platform runs if one is needed.
- **Pinned dependencies** (tech-stack, Rules for dependencies): the build
  used for triage is the default pinned one (`USE_LATEST_PWIZ=OFF`).
- **#755:** builds from a `git worktree` crash in `tide-search`, so the
  triage build is made from a normal clone.
- **PR flow** (roadmap definition of done; tech-stack §4): the PR targets
  `develop`. The existing stack (#740 → #757 → #758) stays on `master`, so
  `specs/` only reaches `develop` once #758 merges and the sync workflow
  (#760) runs. The PR is opened after that; until then the branch is pushed
  upstream without a PR.
