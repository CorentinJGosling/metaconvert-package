# Handoff — implementing the 2026-09-07 audit fixes

Everything the next session needs is in this repository. Nothing depends on the audit
session that produced it.

| What | Where |
|---|---|
| The findings | `AUDIT-2026-09-07-findings.md` (repo root) |
| Reproduction scripts, one per finding | `audit/repro-2026-09-07/<auditor>/<script>.R` (1339 scripts) |
| Raw structured findings | `audit/repro-2026-09-07/findings/wave*.json` |
| Report generator | `audit/repro-2026-09-07/make_report.py` + `verdicts.py` |
| Finder workflow, if more auditors are wanted | `audit/repro-2026-09-07/audit-find-wave.js` |

All of it is under `audit/`, which `.Rbuildignore` already excludes, and
`AUDIT-*.md` is excluded too. None of it ships.

## Prompt to start the fixing session

```text
Read AUDIT-2026-09-07-findings.md in full before doing anything. It is a pre-release audit
of this package (metaConvert 2.0.1 on branch dev/2.1.0): 2 blockers, 43 distinct majors,
57 minors and 32 documentation findings, produced by 26 subsystem auditors and then
re-run by hand on the working tree. Ten findings were filed independently by two or three
auditors; those are marked and counted once.

Then work like this:

1. REPRODUCE BEFORE FIXING. Every finding names a script under
   audit/repro-2026-09-07/. Run it first:
     NOT_CRAN=true "/c/Program Files/R/R-4.5.1/bin/x64/Rscript.exe" audit/repro-2026-09-07/<auditor>/<script>.R
   Each script loads the package with pkgload::load_all() and prints the wrong value
   beside an independent reference (metafor, esc, compute.es, or a hand-coded formula).
   If a finding does not reproduce, say so and move on -- do not "fix" it.

2. WORK FROM THE "Fix plan, in order" SECTION, not from the raw finding list. It is
   sequenced by severity and by how localised each change is. Items 1-4 are small,
   well-isolated changes on default paths and should land first.

3. EVERY FIX LANDS WITH A TEST THAT FAILS ON THE PRE-FIX TREE. The reproduction script
   is already that test in all but form -- port its assertion into tests/testthat/.

4. AFTER EACH FIX, RE-RUN THE AFFECTED SUITE. The three suites and their current
   references are in checks.R; source it and use check_main() / check_archived() /
   check_sims(). Current state on the working tree, all passing:
     tests/testthat      5599 pass, 0 fail (NOT_CRAN=true)
     tests_save/checked  7227 pass, 0 fail
     simulations/tests   1016 pass, 1 fail (stale aggregates, see below)
     R CMD check --as-cran  0 errors, 0 warnings, 0 notes
   Never let a pass count fall without an explanation you can state in one sentence.

5. SOME FIXES WILL BREAK PINNED TESTS ON PURPOSE. That is expected where a pinned value
   was the defect. Rewrite those pins deliberately and tell me which you changed and why.

6. THE TWO BLOCKERS FIRST, in this order:
   a. R/es_from_USER.R, the "g" case of .dispatch_user_conversion(): a Hedges' g entered
      with only n_sample is multiplied by J a second time (0.5 -> 0.4788).
      Repro: audit/repro-2026-09-07/user-input-route/probe_g_nsample.R
   b. R/main_pool_arms.R, pool_arms(method = "pool"): arm sizes are updated but the first
      arm's comparison-level statistics (student_t, md, or, cohen_d, chisq) are kept, so a
      pooled study returns g = 0.9514 where its composite arm implies 1.2919.
      Repro: audit/repro-2026-09-07/aggregate-pool-compare-formulas/p15_pool_stats.R

Start by reproducing both blockers, then give me your plan for fix 1 before writing code.
```

## Two items that are not package code

- `tests/testthat/test-psychometric-colive-audit.R:155` reads `R/psychometric_utils.R`
  from disk. Under an installed package (covr, or R CMD check on the tarball) the file is
  absent and the test errors instead of skipping. Give it the same
  `skip_if_not(file.exists(...))` guard the neighbouring source-reading tests use.
- The simulation aggregates in `simulations/data/aggregated/` predate the current `R/`
  edits, so `simulations/tests/test-aggregates-fresh.R` fails on 560 provenance records.
  Numbers quoted from those aggregates (in CLAUDE.md, README, the paper) are not
  guaranteed to describe the code as it stands. Regenerate after the fixes land, not
  before, or the work is wasted:
  `cd simulations && Rscript -e "source('run_all.R'); run_all(nrep = 1000, cores = 26)"`

## Two items that affect the paper, not the package

Both come from the validation-set auditor and are worth deciding on before the supplement
is re-rendered:

- Pool `42125682-ERROR-OR` documents a default-path SE-outlier catch that does not happen.
  The row is reached only with the opt-in `se_outlier_missing_n = TRUE` (D2c). The package
  matches its own CLAUDE.md description; the pool README and the supplement overstate it.
- Two false SE-outlier flags fire on the SAFE pool `40866729`, because D2 mixes
  solved-table and sqrt(N)-fallback normalisations in one IQR pool. That is a specificity
  cost the supplement currently does not report.

## What the audit did not examine

15 of the 41 planned auditors did not run. The unexamined areas are listed at the end of
the findings document. None was ranked high-yield, but three are worth a later pass if
time allows: the pipeline diff review, Rd-versus-code for every man page, and closure of
the 2026-08-28 audit's minor and doc findings.

To run more auditors, use the wave script (4 finders per call keeps it inside a usage
window; more than that and the whole wave is lost when the limit hits):

```
Workflow({scriptPath: "audit/repro-2026-09-07/audit-find-wave.js",
          args: {labels: ["rd-vs-code-binary-continuous", "news-claims-a"]}})
```

Then `save_wave.py <task output file> <n>` and `make_report.py` to fold the results in.
Note that both scripts have the old session's scratchpad path hard-coded at the top;
point `SP` at wherever the new session writes.
