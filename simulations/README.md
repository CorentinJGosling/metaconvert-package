# metaConvert simulations — validating the conversion formulas the package chooses for you

This folder holds the Monte Carlo programme behind `metaConvert`'s **conversion
method arguments**: the ~16 places where `convert_df()` must pick one of several
competing formulas for turning one piece of input data into one effect size, and
where the package currently ships a default backed by a citation rather than by
evidence we generated.

```r
convert_df(df, measure = "r",
           table_2x2_to_cor = "tetrachoric",   # vs lipsey, cooper_delta, cooper_std
           smd_to_cor       = "viechtbauer",   # vs lipsey_cooper
           or_to_cor        = "bonett",        # vs pearson, digby
           or_to_rr         = "metaumbrella_cases",
           pre_post_to_smd  = "bonett", ...)   # vs d_av, d_z, endpoint
```

Each of those defaults silently picks an **estimand** on the user's behalf. The
aim here is to say, for every one of them, how much the choice costs, in which
region of the design space, and on which of the three things a meta-analyst
actually pools: the point estimate, its standard error, and its interval.

---

---

## State of play — read this first if you are picking the project up

Restructuring of the reliability studies, **2026-10-02, studies 10 to 14 regenerated** (16
minutes on 26 workers, `run_10to14_2026-10-02.log`, zero provenance mismatches on all 41
aggregates). Nothing a study measures changed; how the studies are organised and what
their files carry did:

- The reliability data-generating mechanisms live in `R/09_reliability_dgp.R`, so every
  study file sources on its own over `R/` (12 and 13 used to call generators defined in
  study 11's file). `tests/test-study-files-standalone.R` scans every study for that.
- The meta-analysis-level parts (10c pooling, 11c, 12a, 12b, 13c, 14) run through
  `run_meta_study()` (`R/10_meta_runner.R`), the counterpart of `run_study()` for a unit
  that is a whole meta-analysis. They write one long format, with a Monte Carlo SE on
  every mean (12a and 12b had none) and the paired differences between methods; the
  viewer reads them (see "The results viewer"). See "Writing a meta-analysis-level
  study" under "Running it".
- Rows that only repeated others are gone: the `sample` target of 10a, 10c (calibration),
  13a and 13b (an exact copy of the population rows: there is no same-sample statistic),
  and 10a's consistency arm (`icc_type` is inert, so it repeated the agreement arm to the
  last digit). The self-centred rows of 11a, 11b and 11e carry no bias and no bias or
  coverage MCSE, and 11a's paired table no `delta_cov_mcse`: none of them was a
  measurement. 11c's prediction-interval field is named `pi_contains_population_mean`,
  and its estimated tau² `tau2_hat`.
- Every value the aggregates carried before is unchanged, compared one by one against the
  previous files. The only exception is 11c's I² inflation in 2 of its 36 conditions, where
  one or two REML fits failed: it is now the mean of the paired differences over the
  meta-analyses that converged (moves of 0.005 and 0.017 points).
- Every reliability table of this README is rebuilt from the aggregates by
  `R/11_reliability_tables.R` and pinned (`published_table()`,
  `tests/test-published-numbers.R`). Pinning them corrected the printed figures that the
  aggregates did not support: 12a (one percentile, 62 for 61), 13b (`"nk"` under a severe
  floor, 0.48–0.59, printed 0.60 -- `?es_from_sem` and the Psychometrics vignette quote the
  same 0.60), 13c (one I², 84 for 83), and 11e, whose two tables mixed subsets of the
  sweep from row to row and now use all of it (the bands per coefficient, as V44's message
  quotes them). `reliability_paired()` computes, from `data/raw/`, the paired
  differences the prose quotes for 10c, 13a and 13b.
- The two libraries are attributed per study in the provenance record
  (`PROVENANCE_PER_STUDY`, `R/07_provenance.R`): editing them stales studies 10 to 14
  only, not 01 to 09.

Partial regeneration: **2026-09-28 (lot 3 of the COSMIN audit), studies 04, 05, 06, 09, 10, 11
and 12**, plus the **new studies 10c, 13 and 14**, 26 workers, 121 minutes of study time
(`run_04to14_2026-09-28.log`; 04 38.8, 05 26.7, 06 0.3, 09 40.0, 10 with 10c 1.3, 11 3.5, 12
6.2, 13 1.3, 14 3.0), zero source-provenance mismatches afterwards. The lot changed
`R/internal_flags.R`, `R/es_from_ALPHA.R`, `R/es_from_ICC.R`, `R/es_from_OMEGA.R`,
`R/es_from_SEM.R`, `R/psychometric_utils.R` and added `R/internal_labels.R`, which those studies'
provenance tracks. **Every regenerated aggregate (23 files) came back byte-identical**, so the
35 aggregates shipped before the lot are unchanged and only `PROVENANCE.csv` moved; six are
new (`10c_icc_scale_calibration`, `10c_icc_scale_pooling`, `13a_sem_retest`, `13b_sem_alpha`,
`13c_sem_pooling`, `14_pi_coverage`). The package documentation was then made to quote
studies 10c, 13 and 14, which staled their provenance again (the scheme cannot tell a roxygen
edit from a code change), so 10, 13 and 14 were re-run once more (5.4 min,
`run_10_13_14_2026-09-28.log`): all eight aggregates byte-identical, zero mismatches.
Simulation tests afterwards: 1,333 pass, 0 fail (+134: the new studies' tests and the checks
that walk the aggregates and the registry).

Previous partial regeneration: **2026-09-26, studies 04, 05, 06, 09 and 10** (7 aggregate files),
26 workers, 108 minutes (`run_04to10_2026-09-26.log`), zero source-provenance mismatches
afterwards. The SEM flag messages and V37's scope changed in `R/internal_flags.R` and
`R/es_from_SEM.R`, which those studies' provenance tracks; every aggregate came back
**byte-identical**. Simulation tests afterwards: 1,199 pass, 0 fail
(`run_tests_2026-09-27.log`).

Previous partial regeneration: **2026-09-24, studies 04, 05, 06, 09, 10 and 11** (20 aggregate
files), 26 workers, 115 minutes (`run_04to11_2026-09-24.log`), with zero
source-provenance mismatches afterwards. They had gone stale because that day's package
changes (ordinal alpha and omega levels, omega_HS, and the new `measure = "sem"`) touched
files their provenance tracks: `R/es_from_ALPHA.R`, `R/es_from_OMEGA.R` and
`R/internal_flags.R`, plus, for study 10, the new `R/es_from_SEM.R`, whose helpers the
input checks now call. Every aggregate came back **byte-identical**, so only
`PROVENANCE.csv` moved. Study 12 (the I² paradox) was added the same day and run on its
own (`run_12_2026-09-24.log`). Simulation tests afterwards: 1,199 pass, 0 fail
(`run_tests_2026-09-24.log`).

Last full regeneration: **2026-09-19, all 12 registered studies**, 24 workers,
**32 aggregate files / 58,683 rows**, with zero source-provenance mismatches
(125 minutes; `audit/2026-09-19-review/simulations/`). Every aggregate came back
**byte-identical** to the 2026-09-12 run — the 2026-09-13 and 2026-09-19 package
fixes touch paths no shipped study exercises — so only `PROVENANCE.csv` moved.
The 2026-09-12 run, described next, is therefore still the numerical record.

Previous full regeneration: **2026-09-12, all 12 registered studies**, 24 workers,
**32 aggregate files / 58,683 rows**, with zero source-provenance mismatches.
The original replication counts are retained: 1,000 for standard Monte Carlo
studies, an additional 300 for Study 03, 400 for Study 10b, 2,000 for Study 11c,
and one for deterministic diagnostics. All 21 raw result files were regenerated.
Observed elapsed time was **134 minutes**, including a pause to take a new source
snapshot after a package diagnostic fix. Completed unaffected results retained
their original source records; subsequent studies used the second frozen snapshot.

### Companion documents

| file | what it holds |
|---|---|
| `SOURCE-VERIFICATION.md` | every conversion method checked term-by-term against its source paper, with the adversarial refutations. **Read §4 before proposing any package fix** — it lists five "the package is wrong" claims that were investigated and disproved |
| `HANDOFF-package-fixes.md` | the package-fix brief (6 fixes, all applied; FIX 5's `@note` was later shortened and FIX 6's "leave the hierarchy alone" verdict was reversed — see NEWS.md 2.0.1) and the report format |
| `students/` | onboarding + 8 task sheets for non-statistician RAs, plus `SUPERVISOR-NOTES.md` |

### How to interpret the nrep = 1000 results

Performance depends on the method, scenario and target. Scoring a method against
its **own** estimand separates conversion behavior from estimand mismatch, but
does not guarantee small bias or calibrated intervals. Sparse binary tables,
boundary tetrachoric estimates and reliability coefficients under coarse response
formats can have non-estimability, unstable variances or poor coverage even on a
matched target. The covariance-guess studies also show sensitivity to nuisance
assumptions.

Read each method's coverage and variance calibration alongside its retained
replication counts and failure rate. The common-condition summaries below report
their exclusions, and the full CSVs retain the difficult cells. Low coverage can
reflect an approximation, sparse information, misspecification or a target
mismatch; it is not automatically explained by the choice of target.

Confirmed at full grid, and **now fixed**: `or_to_rr = "metaumbrella_exp"` had
coverage **0.497** — the worst shipped option, worse than the 0.756 seen on the
smaller grid. The cause was a non-identified 2x2 reconstruction (roadmap 1.1/1.8) and
a rounding rule that destroyed continuity-corrected tables (roadmap 1.10). After both
fixes its mean |bias| against the sample log RR is **exactly 0.00000** and its full-grid
coverage is **0.976**; `metaumbrella_cases` is identical to it, because the two now
solve the same table rather than searching for it.
`metafor_conv2x2` still fails to reconstruct in up to 83% of a cell (negative
discriminant; full-grid non-estimability 0.152). `grant`'s non-estimability reaches
0.620 in study 05 (`rr × br_guess ≥ 1`), now counted rather than silently dropped.

### Three things to know before continuing

**1. Study 03's `nrep = 1000` files were stale; they have been regenerated
(roadmap 3.5), together with every other aggregate in `data/aggregated/`.** The
history is kept because the lesson is general. The bug was in the *simulation*, not
the package: the `(z)`
routes were scored against `theta_pop = rho`, an r-scale target, so `atanh(rho) − rho`
was being reported as bias. Proof: the correlation between `phi (z)`'s apparent bias
and the pure scale gap was **0.9929**. After the fix (a scale-matched `theta_own`),
`phi (z)` bias fell 0.0347 → 0.0056 and its coverage rose to 0.9618, identical to
`phi (r)`. `tetrachoric (z)`'s remaining ≈0.23 is the genuine CAT estimand mismatch.
*Lesson worth carrying: whenever a study reports both r and z, check the target scale.*

**2. The `se_ratio` > 1 pattern is diagnosed: it is sparsity, and the continuity
correction is innocent.** In both binary studies `se_ratio` is > 1 for every method
(1.17–1.66 on the full grid), including `transpose`, which merely copies `logor_se`
through. This README used to name the +0.5 continuity correction as the likely cause
and say it had not been chased. It has now been chased, and **the causal direction was
backwards**. Split the grid by how likely a zero cell actually is:

| region | conditions | `se_ratio`, study 04 |
|---|---|---|
| **dense** — P(any zero cell) < 1e-4 | 105 | **0.989 – 1.000**, every method |
| **sparse** — everything else | 255 | 1.298 – 1.410 |

Where zero cells essentially never occur, every route is calibrated. The inflation
appears exactly where the tables get sparse, so the driver is **sparsity itself**
(Woolf's variance bias in the log OR / log RR), and the +0.5 correction — which only
ever applies in the sparse region — *suppresses* part of it. Removing the correction
makes the ratio worse (1.20–1.71 against 1.08–1.32), which is the opposite of what
"the correction inflates the SE" predicts. `transpose` being affected is the tell: a
route that copies the standard error through cannot have a per-method bug.

Reproduce it with `sparsity_split()` in `R/06_sparsity.R`; the split is pinned by
`tests/test-sparsity-diagnostic.R`.

**2b. Two routes must be read with `nonest_rate` beside them, or they look
miscalibrated when they are not.** `metafor_conv2x2` sits at 1.62 full-grid and looks
like the worst performer; it is at **0.992** in the dense region. Its full-grid figure
is a **selection artifact** — it fails to reconstruct a table in up to **82.6%** of a
cell (mean non-estimability 0.152) and is scored on the survivors. `grant` in study 05
is the same case: dense-region 1.10, but non-estimability reaching **1.000** in whole
cells where `rr × br_guess ≥ 1`. Every other route reconstructs essentially always
(non-estimability < 0.01), which is why only these two need the caveat.

**2c. Every number in studies 04 and 05 is measured at 1:1 allocation, and 1:1 is
the favourable end for 2b and for the split above.** Both studies hold `p_exp = 0.5`,
so the two arms are always equal. That is not a neutral choice. P(any zero cell)
depends on the two arms *separately* and is driven by the smaller one, so balance
maximises the dense region — moving participants out of either arm can only shrink it:

| `p_exp` | dense conditions | of 360 |
|---|---|---|
| 0.10 | 25 | 7% |
| 0.25 | 65 | 18% |
| **0.50 — the shipped grid** | **105** | **29%** |
| 0.75 | 85 | 24% |
| 0.90 | 45 | 13% |

The same mechanism drives 2b. `metafor::conv.2x2` reconstructs **every** integer
table and fails on roughly **half** the continuity-corrected ones (enumerating the
whole table space at `n = 50`: 0.00 integer, 0.45–0.68 corrected, at every
allocation), so its non-estimability is the *corrected-table share* times that
per-corrected rate — and the share is smallest at balance too, for the same reason the
dense region is largest there: 0.148 at 1:1 against 0.362 at 1:9 or 9:1.
Its shipped 0.152 is therefore a best case, as is `grant`'s in study 05.

**The no-go map itself is not conditional.** The point estimates in the table
further down are allocation-free: with both margins supplied the odds ratio determines
the 2×2 by a quadratic, and the solve recovers the table exactly (max error `0` over
400 draws per allocation, `p_exp` = 0.10 to 0.90). The original form of this item —
"`metaumbrella_exp`'s 0.497 is conditional on `p_exp = 0.5`" — was about the
non-identified tie the old *search* faced at equal arms; items 1.1/1.8/1.10 replaced
the search with the solve, so that reading is retired rather than corrected.

Reproduce both halves with `dense_region_by_allocation()` and
`corrected_table_share()` in `R/06_sparsity.R`; pinned by
`tests/test-allocation-scope.R`, whose first assertion fails on purpose if anyone adds
a second `p_exp` level — at which point this paragraph should be deleted, not edited.

**3. Pre-post coverage is thinner than the eight-study structure suggests, but the
old form of this note named the wrong kernels, and named them in prose, which is how
it went stale unnoticed.** Study 08 does exercise all five `pre_post_to_smd` values;
what it under-exercises is the code beneath them — and not the code the old table named.
The two-group entry point is a dispatcher rather than a kernel.
Under `pool_sd = FALSE` — its default, and study 08's setting — it calls the
single-group kernel once per arm and combines, so study 08 runs that kernel **twice on
every row**. Measured by rebinding both kernels to counting wrappers and calling study
08's own route, `es_from_means_sd_pre_post`:

| route call | `.single_group_pre_post_to_smd` | `.pooled_pre_post_to_smd` |
|---|---|---|
| `pool_sd = FALSE` (the default), 2 rows | **4** — two per row, one per arm | 0 |
| `pool_sd = TRUE`, 1 row | 0 | **1** |

Dispatch is at `R/internal_multiple_formulas.R:1389` (pooled) and `:1400`/`:1407` (per
arm); the per-row `mapply` that makes the count scale with rows is at
`R/es_from_PAIRED_MEANS.R:154`.

35 exported functions take `pre_post_to_smd` (19 until 2026-10-12, when the four routes
of a within-group d or g reported by a study were added, 23 until 2026-11-28, when the
four routes of a t or F comparing the changes of two groups were added, 27 until
2026-11-29, when the z of a Mann-Whitney test of the changes was added, and 28 until
2026-12-01, when its U and p-value, the d and g of the changes and the mean difference of the
changes were added). They used to split across
**four** code paths: the fourth was the paired-t/F family, which called neither kernel and
reimplemented the arithmetic inline. **That path has since been removed** — those five
routes now delegate through `.paired_t_to_smd()`, so there are three kernels and one
implementation of each. Where they land now:

| code path | exported routes | run by the simulation? | otherwise covered by |
|---|---|---|---|
| `.pre_post_to_smd` — the two-group dispatcher plus the `pool_sd = FALSE` combination step (difference of per-arm d/g, summed variances, CI on `n_exp + n_nexp - 2`) | the 7 two-group means / mean-change routes | **yes** — study 08, every row | study 99's deterministic cross-route identity block |
| `.single_group_pre_post_to_smd` — the per-arm engine; all five methods | the same 7 indirectly, plus 7 of the 8 `*_single_group` routes directly | **yes, but only as the per-arm engine.** Its own entry points are unsimulated | `tests_save/checked/test-EXTERNAL-PAIRED-SINGLE-GROUP.R`, `test-PAIRED-SINGLE-GROUP-2.R`, `test-paired-cross-validation.R` |
| `.pooled_pre_post_to_smd` — `pool_sd = TRUE`: own pooled standardizer, own variance forms, own df | the 7 two-group routes that accept `pool_sd` | **no — genuinely never run** | `tests_save/checked/test-pooled-variance-calibration.R`: 6 blocks, **78 assertions**, including bit-exact agreement with `metafor::escalc` and Monte-Carlo calibration of the one branch with no closed-form reference. Plus `test-pool-sd.R` |
| the paired-t/F family — **delegates** to the single-group kernel since the duplication was removed | `es_from_paired_t`, `_t_pval`, `_f`, `_f_pval`, `_t_single_group` | not by Monte Carlo; the four two-group ones are in study 99's equivalence block | `tests/testthat/test-paired-t-delegation.R` (what the delegation must preserve), plus the cross-route pins in `tests_save/checked/test-paired-cross-validation.R` and `test-INTERNAL-FULL-LIFECYCLE.R` |
| a within-group d or g reported by a study — written as the paired t that gives it and handed to the two paired-t routes above, so no arithmetic of its own | `es_from_paired_d`, `_g`, `_d_single_group`, `_g_single_group` | not by Monte Carlo | `tests/testthat/test-paired-d-routes.R` (the closed forms of the four reported / requested standardizer combinations, and equality with the paired-t routes on the equivalent t) |
| a t or F comparing the changes of two groups — written as the mean changes that give it, on one SD of the change pooled across the groups, and handed to `es_from_mean_change_sd(pool_sd = TRUE)`, so no arithmetic of its own | `es_from_student_t_change`, `_pval`, `es_from_anova_f_change`, `_pval` | not by Monte Carlo | `tests/testthat/test-change-t-routes.R` (the closed forms under the two standardizers, equality with `es_from_student_t()` and with `es_from_mean_change_sd(pool_sd = TRUE)` on raw data, the t interval of the mean difference) |
| the z, U and p-value of a Mann-Whitney test of the changes — read as the t of the changes its correlation r = \|z\| / sqrt(N) gives on N - 2 df, and handed to `es_from_student_t_change()` above, so no arithmetic of their own | `es_from_mann_whitney_z_change`, `_u_change`, `_pval_change` | not by Monte Carlo | `tests/testthat/test-mann-whitney-routes.R` and `test-mann-whitney-change.R` (equality with `es_from_student_t_change()` on that t under the two standardizers, and with the d of the ranks of `es_from_mann_whitney_z()` under morris_dz) |
| a d or g of the changes, or the difference of the mean changes with its SE, CI or p-value — written as the t of the changes it gives and handed to the worker of `es_from_student_t_change()` above, so no arithmetic of their own | `es_from_cohen_d_change`, `es_from_hedges_g_change`, `es_from_md_change_se`, `_ci`, `_pval` | not by Monte Carlo | `tests/testthat/test-change-d-routes.R` and `test-md-change.R` (equality with `es_from_student_t_change()` on the t the value implies, the closed forms of the two types under the two standardizers, the md of the md routes) |

**"Unsimulated" is the accurate word; "uncovered" is not.** Every path above has package
test coverage, and the one the old table called "never run" has the most of any of them.
What the simulation cannot currently say anything about is *calibration under a
data-generating mechanism* for paths 3 and 4, and for path 2 reached through its own
entry points.

The fourth path **was** a duplicate implementation: it reproduced the single-group
kernel's arithmetic in place rather than calling it. The two agreed, with a maximum
|difference| over d, SE, g and g's SE of `0` for `morris_dz` and `1.1e-16` for
`morris_drm`, but only for as long as both were kept in step by hand. The duplication
has been removed, and with it the risk of drift; the delegation moves no
number a user can see (max |difference| `3.55e-15` over a 576-row grid). Those routes
still offer only two of the five methods and still **error** on the other three rather
than silently coercing, because a paired t does not identify the separate pre/post SDs
the other three need.

The removal was **detected by the test above**, not planned alongside it: that test
asserted "calls neither kernel", the refactor made it false, and it failed. That is what
item 4.4 bought — the claim had been made executable, so restructuring the dispatch
could not silently invalidate the paragraph describing it.

A `pool_sd` study reusing study 08's DGP and grid with a new `estimate()` would take
pre/post from **2 kernels to 3**. It cannot be called "study 08b": study 08 already emits
`08a_pre_post_to_smd_d` and `08b_pre_post_to_smd_g`, both shipped in `data/aggregated/`.

One correction to an earlier claim. `pool_sd = TRUE` was described here as "the route carrying the
known docblock defect". That is stale: the misattribution of d_av's leading variance term
to Bonett (2008) eq. 19 was corrected in `4955631` (2026-08-13), *before* this paragraph
was first tracked. `R/internal_multiple_formulas.R:1465-1479` now states exactly which
part of eq. 19 the code does use (the fourth-moment g^2 coefficient, reproduced to 1e-14)
and quantifies the departure of the part it does not: ~2% at n = 50/50, ~3% at 30/30,
~10% at 12/11, ~32% at 100/4, and ~38% at 100/10 under heteroscedasticity. That is a
documented departure with a stated calibration range, not a defect.

Pinned by `tests/test-prepost-kernel-coverage.R`, which installs the counters above and
asserts the dispatch in both directions, the 7/10/9 route split, and which studies touch
which path. Encoding the earlier claim in it instead — `single_group = 0`, and no fourth
path — turns the file red. Prose is what rotted here; this is the same statement made
executable.

### Compute budget

Earlier measurements at `nrep = 1000` on 26 cores found `run_04` taking 41 minutes
(estimraw reconstruction) and `run_05` 26 minutes. These measurements do not
establish the runtime at `nrep = 10000`. Choose the replication count from the
Monte Carlo precision needed for the planned contrasts, and measure runtime on
the intended environment. Additional replications do not cover missing design
factors.

### Package fixes that landed during this work

The earlier optimization work below was checked with a 1,304-assertion subset
and the then-current 7,189-assertion archived suite. These are historical counts;
the current release suites and baselines are defined in [`checks.R`](../checks.R).
The archived command must set `NOT_CRAN=true` to include its production checks.

- `.mapply_memo()` — memoises the tetrachoric solve. 10.8× on `es_from_2x2`, bit-exact
- `.cor_to_smd_vec()` — vectorises the `cor_to_smd` routes. 29×, estimates bit-exact
- two crash guards in the Di Pietrantonj reconstruction (it aborted a whole
  `convert_df()` run on common-outcome data)
- `reverse_2x2`/`reverse_phi`/`reverse_chisq` now **reflect** the tetrachoric CI
  instead of negating it in place
- `or_to_cor = "bonett"` derives `small_margin_prop` from the margins instead of
  silently falling back to `lipsey_cooper` (it was the `convert_df()` default and
  usually did not run)
- the ANCOVA `@note` and `CLAUDE.md` now state that the point estimate is **not**
  unbiased on the 8 statistic-inverting routes
- new `[INFO]` flag B1b when a correlation CI bound escapes [-1, 1]

---

## Why this is not Poom (2022) or Jacobs & Viechtbauer (2017)

Both are in `papers/` and both must be cited prominently — they are the closest
prior art and they overlap parts of this design.

| | Prior work | This programme |
|---|---|---|
| **Poom & af Wåhlberg 2022** (*RSM* 13:508-519) | Conversion accuracy of formulas *in the abstract*, same-sample benchmark, point estimates | — |
| **Jacobs & Viechtbauer 2017** (*RSM* 8:161-180) | Biserial *r* and its sampling variance: bias, variance, coverage | — |
| **Object of study** | a formula as written in a paper | a formula **as implemented in a package**, reachable through a documented argument |
| **Nuisance parameters** | assumed known | **crossed: true value × the value the analyst guesses** |
| **Coverage target** | population parameter | both population parameter **and** same-sample statistic, reported separately |
| **Output** | a table | a table + the package defaults it does or does not support |

The framing is therefore **software validation and decision support**, not formula
discovery. That makes the prior art an asset: reproducing Jacobs & Viechtbauer's
biserial results is positive evidence that `smd_to_cor = "viechtbauer"` is
implemented correctly, which is exactly what a package paper needs to show.

The genuinely unoccupied ground, in decreasing order of strength:

1. **Nuisance-parameter misspecification surfaces.** No published simulation
   crosses the *true* baseline risk (or pre-post correlation, or covariate-outcome
   correlation) against the value the analyst *guesses*. This is the situation
   every meta-analyst converting an OR to an RR is actually in.
2. **Reconstruction algorithms that exist only in software.** `metaumbrella`'s
   grid searches for recovering a 2×2 table from an OR have no closed form and no
   published accuracy characterisation anywhere.
3. **Calibrating metaDETECT's Discordant checks.** Category E asserts thresholds
   (`dispersion_max`, `direction_disagreement_min`, `outlier_min_deviation`, …)
   that cannot currently distinguish "flag fired because the extraction was wrong"
   from "flag fired because two correct formulas legitimately disagree that much".
   Running every applicable route on *error-free* simulated data gives the null
   distribution of cross-method disagreement — i.e. the false-positive rate of
   every one of those checks. This single analysis serves all three projects.

---

## The two design decisions that define this rebuild

### 1. Two targets, always reported separately

Every replication records **both**:

| column | meaning |
|---|---|
| `theta_pop` | the population parameter the data were generated from |
| `theta_sample` | the same statistic recomputed on that replication's own sample — what the trialist would have reported had they analysed the other metric on the same participants |

The previous pipeline used `theta_sample` only. That is a defensible choice for
**bias** — it is the meta-analyst's question, and it is the same device the
[PETRA IPD paper](../papers/pre_post_ipd/) uses deliberately. But it makes
**coverage and variance calibration meaningless**, because a nominal 95% interval
is not built to cover a random quantity. Coverage of `theta_sample` equals 0.95
only when the conversion discrepancy happens to equal the sampling SE, so ranking
on `|coverage - 0.95|` **rewards miscalibration**. In the old shipped files, 6,706
of 9,330 rows have that statistic at exactly 1.0000, and the Shiny ranking put
Cooper first precisely because its SE was ~2.7× too wide.

So: bias against `theta_sample` (argued, not assumed), coverage and SE
calibration against `theta_pop`. Where the two disagree, **the gap is estimand
mismatch and must be named as such, not called bias**. Lipsey–Cooper's apparent
bias in the old SMD→r file is entirely this: it targets the point-biserial while
the benchmark was the latent correlation, which is why its "bias" is flat in *n*
(−0.189, −0.189, −0.183, −0.185, −0.182 from n=25 to 300). Estimand gaps do not
shrink with sample size; that flatness is the diagnostic signature.

#### Consequence: on a `*_sample` target, `RMSE² ≠ bias² + EmpSE²`

Bias Monte Carlo uncertainty uses `sd(est - target) / sqrt(n_valid)`.
This preserves the covariance when both quantities come from the same
simulated sample; it reduces to `sd(est) / sqrt(n_valid)` for a fixed target.
EmpSE continues to describe the estimator's dispersion.

There is a related distinction when reading `emp_se` and `rmse` side by side.
The familiar decomposition

```
RMSE² = bias² + EmpSE²
```

holds **only when the target is a fixed constant**. `EmpSE` is defined by ADEMP as
the dispersion of the *estimator*, `sd(est)`, which is what `performance()`
computes — correctly. But `RMSE` is `sqrt(mean((est − target)²))`, and against a
random target that expands to

```
bias² + var(est) + var(target) − 2·cov(est, target)
```

`theta_sample` is recomputed on the *same* simulated participants as the estimate,
so the two are strongly positively correlated and the covariance term is large.
The deviation is therefore much less variable than the estimate itself, and RMSE
can sit well **below** EmpSE without anything being wrong.

Measured on study 01a, `n = 25`, `rho = 0`, `p_exp = 0.5` (nrep = 1000):

| method | cor(est, target) | sd(est) | sd(est − target) | RMSE |
|---|---|---|---|---|
| `viechtbauer` | 0.802 | 0.2547 | 0.1522 | 0.1522 |
| `lipsey_cooper` | 0.801 | 0.1932 | 0.1261 | 0.1261 |

RMSE equals `sd(est − target)`, not `sd(est)`. Against the fixed `theta_pop` in
the same cell the identity is restored exactly: RMSE 0.2550 vs
`sqrt(bias² + sd(est)²)` 0.2551 for `viechtbauer`, and 0.1934 vs 0.1935 for
`lipsey_cooper`.

**Practical rule.** Compare `rmse` only with other `rmse` values on the same
target. Do not reconstruct it from `bias` and `emp_se` unless the target is
`theta_pop`, and do not read `rmse < emp_se` as a defect.

#### Worked example: why two methods can look equally good and not be

Scored against `biserial_sample`, `viechtbauer` and `lipsey_cooper` cross at
around `rho ≈ 0.35` at n = 25 and `rho ≈ 0.15` at n = 300, and near the crossing
their RMSEs are nearly equal. That similarity is an artefact, produced by two
opposing forces that happen to cancel:

1. **`lipsey_cooper` carries a growing estimand bias.** It targets the
   point-biserial, which at `p_exp = 0.5` is `0.7979 × biserial`, so against the
   biserial its bias is forced to be `−0.2021 × rho`. Observed at n = 300:
   −0.0196, −0.0509, −0.1041, −0.1523 at rho = 0.10, 0.25, 0.50, 0.75, against
   −0.0202, −0.0505, −0.1011, −0.1516 predicted. None of it is computational error.
2. **`viechtbauer` has ~1.25× the dispersion, purely because its estimand is
   ~1.25× larger.** The EmpSE ratio at n = 300 is 1.258, 1.258, 1.259, 1.258,
   1.255 across rho, against `1/0.7979 = 1.253`. Relative precision is identical.

The bias term is constant in *n* while the noise term shrinks, so the crossing
moves left as *n* grows and the estimand gap always wins eventually. Scored on
`own`, both are unbiased (|bias| ≤ 0.004 at every rho, n = 300) and their RMSEs
differ by exactly that 1.25 scale factor. **Equal RMSE against a foreign estimand
is not evidence of equal performance** — which is what the app's *Estimand check*
panel is for, and why it defaults to `own`.

### 2. Call the package, never re-type the formula

The old scripts contained zero calls to `metaConvert`. Every formula was retyped
inline, and the copy had already drifted:

| location | simulation computed | package ships |
|---|---|---|
| `archive/legacy_scripts/1_SIM_SMD_to_COR.R:56` | `vd / (vd + a)` | `vd / (d² + a)` — and `R/internal_multiple_formulas.R` documents that the first form is `esc`'s and is *intentionally rejected* as Fisher-inconsistent |
| `archive/legacy_scripts/8_COR_to_SMD.R:38` | `4 * sqrt(r_se)` | `4 * r_se²` |

A study whose thesis is "here is evidence for our package's defaults" cannot
compute something other than what the package does. Each study calls `es_from_*()`
directly, and the harness loads the package from **source**
(`pkgload::load_all`), never an installed build.

---

## The speed problem, and why it is solved

Calling `metaConvert` used to be slower than the inline reimplementation. It was,
but for two fixable reasons — neither of them intrinsic to the package.

**(a) The functions are vectorised; the old code called them one row at a time.**
Measured on `es_from_means_sd`, 10,000 replications:

| | elapsed |
|---|---|
| per-replication loop | 9.00 s |
| **one vectorised call** | **0.15 s** |
| the DGP itself (mvrnorm + summaries) | 1.09 s |

So the ES layer costs ~14% of data generation. The harness enforces this split:
`generate()` loops over replications, `estimate()` never does.

**(b) `es_from_2x2()` spent 99.8% of its time in the tetrachoric ML solve**
(`escalc` → `.rtet` → `optim` + `mvtnorm::pmvnorm`), ~20 ms per row, mapped row by
row. Count data repeats heavily — 251 distinct tables in 1,500 draws at n=50/arm —
so identical argument tuples are now solved once and expanded back, via
`.mapply_memo()` in `R/internal_multiple_formulas.R`.

| n per arm | distinct tables / 10k | speedup |
|---|---|---|
| 25 | 202 | ~50× |
| 50 | 363 | ~28× |
| 100 | 645 | ~17× |
| 300 | 1,516 | ~7× |

Measured end to end: **4,000 rows at n=50/arm went from ~88 s to 8.1 s, bit-exact.**
This is a package-level fix, so every `convert_df()` user gets it, not just this
folder. Covered by `tests/testthat/test-mapply-memo.R`; the five archived suites
touching these paths (`test-2x2`, `test-ES-OR`, `test-ES-COR`, `test-PHI-CHISQ`,
`test-ES-RR`) pass 587/587 unchanged.

---

## Layout

```
simulations/
├── README.md              this file
├── run_all.R              entry point: source it, then run_03(), run_everything()
├── R/                     the harness
│   ├── 00_config.R          paths (no absolutes), seed policy, defaults
│   ├── 03_performance.R     ADEMP measures + MCSE, dual targets
│   ├── 04_runner.R          run_study(): grid × reps, seeded, parallel, saves raw
│   ├── 05_latent_2x2.R      the latent 2×2 tables of studies 03 and 09
│   ├── 06_sparsity.R        the sparsity diagnostics of studies 04 and 05 (write-up only)
│   ├── 07_provenance.R      which code produced each aggregate (PROVENANCE.csv)
│   ├── 08_published_numbers.R  README tables recomputed from their CSV (pinned)
│   ├── 09_reliability_dgp.R    the reliability data-generating mechanisms (studies 10-14)
│   ├── 10_meta_runner.R        run_meta_study(): a whole meta-analysis per replication
│   └── 11_reliability_tables.R the reliability tables of this README, and the paired
│                               differences read from data/raw/
├── studies/               one file per conversion area (see table below)
├── tests/                 the simulation test suite: Rscript tests/run_tests.R
├── data/
│   ├── raw/                 per-replication output (large; regenerable, seeded)
│   └── aggregated/          summary tables — the shipped result
├── app/                   Shiny explorer (app.R, rsconnect deployment record)
├── papers/                Jacobs & Viechtbauer 2017, Poom & af Wåhlberg 2022
└── archive/               everything superseded — kept, not deleted
    ├── legacy_scripts/      the 11 original MonteCarlo scripts + save/ + cancel/
    └── app_versions/        app2.R
```

`data/aggregated/` currently still holds the nine **legacy** `*_AGG*.txt` files.
They are kept only so the app keeps running and so the defects below can be
checked against them; they are superseded and must not be quoted.

### Seeding and reproducibility

`SIM_BASE_SEED = 20260729`. Each `(study, condition)` derives a deterministic
L'Ecuyer-CMRG stream from it, so any single condition re-runs bit-for-bit in
isolation, sequentially or in parallel. The old scripts had **no `set.seed`
anywhere**, wrote raw output to `D:/simulations/data/` which is not in the repo,
and read filenames they never wrote — none of the nine shipped aggregate files can
be regenerated by anyone, including their author.

---

## The study areas

All are implemented and run: `source("run_all.R")` registers `run_01` … `run_14`, plus
`run_99` (a deterministic wiring check, not a Monte Carlo study). Studies 01–09 cover the
conversion routes; studies 10-11 cover the reliability family, which had no coverage at all
until roadmap item 3.1; study 12 measures what I² reports in a reliability meta-analysis
against SMD and log-OR meta-analyses of the same practical heterogeneity; study 13 covers the
standard error of measurement and the smallest detectable change (`measure = "sem"`), and
study 14 the prediction interval of a new population's reliability (both added in lot 3 of
the COSMIN audit, 2026-09-28, with study 10's part `10c`).

| # | Area | Package argument(s) | File |
|---|---|---|---|
| 01 | SMD → *r* / *z* | `smd_to_cor` | `studies/01_smd_to_cor.R` |
| 02 | *r* → SMD | `cor_to_smd` | `studies/02_cor_to_smd.R` |
| 03 | 2×2 → *r* / *z* | `table_2x2_to_cor` | `studies/03_2x2_to_cor.R` |
| 04 | OR → RR | `or_to_rr` | `studies/04_or_to_rr.R` |
| 05 | RR → OR | `rr_to_or` | `studies/05_rr_to_or.R` |
| 06 | OR standard-error imputation | (`es_from_or`) | `studies/06_or_se_imputation.R` |
| 07 | ANCOVA means → SMD | `cov_outcome_r` guess | `studies/07_ancova_to_smd.R` |
| 08 | pre/post → SMD | `pre_post_to_smd` | `studies/08_pre_post_to_smd.R` |
| 09 | OR → *r* / *z* | `or_to_cor` | `studies/09_or_to_cor.R` |
| 10 | reliability (ICC, alpha), and `10c` Bonett against Fisher TF | `icc_to_es`, `icc_agreement_se` | `studies/10_reliability.R` |
| 11 | reliability **standard errors** (alpha vs omega) + the floor-effect detector | `alpha_to_es`; the omega SE that is *not* shipped | `studies/11_reliability_se.R` |
| 12 | the **I² paradox**: equal practical heterogeneity, opposite I² (alpha vs SMD vs log OR) | none -- it measures what a heterogeneity statistic reports | `studies/12_i2_paradox.R` |
| 13 | the **SEM and the SDC**: per-study calibration (test-retest, internal consistency) and a pooled SDC | `measure = "sem"`, `sem_df`, `retest_mean_diff` | `studies/13_sem_sdc.R` |
| 14 | the **prediction interval** of a new population's reliability, and P(alpha ≥ 0.70) | `pi_type`; `reliability_heterogeneity()` | `studies/14_pi_coverage.R` |

### Study 10: the reliability family had zero coverage, and it mattered

Nine studies covered the conversion routes. `grep -i "alpha|icc|omega"` over `studies/`
and `R/` returned **nothing**. That is worse than a missing row in a table, because the
reliability audit produced several numbers that lived only in commit messages and code
comments — each one a simulation run once and thrown away. A number recorded that way
cannot be re-checked when the code moves underneath it, which is exactly what happened
to the *"coverage around 0.74–0.76"* claim that shipped in `?es_from_icc` and was wrong
at every *n*.

Study 10 makes three of those numbers re-runnable at a fixed seed.

**10a — the ICC(2,1) coverage table.** A two-way random-effects DGP, which is what an
absolute-agreement ICC assumes and what the package's shared SE formula does *not*: the
formula is a one-way approximation that drops the between-rater term. At `nrep = 1000`,
`k = 2`, ICC = 0.80, rater variance 50% of the non-subject budget (empirical SD on the
Bonett scale; the last column is the control without rater variance):

<!-- pinned: study10a-coverage -->
| n | empirical SD | 95% coverage | SE ratio | coverage, no rater variance |
|---|---|---|---|---|
| 20 | 0.573 | 0.825 | 0.721 | 0.939 |
| 50 | 0.459 | 0.654 | 0.563 | 0.953 |
| 200 | 0.421 | 0.295 | 0.305 | 0.944 |
| 1000 | 0.393 | 0.142 | 0.146 | 0.959 |

Coverage **degrades as n grows**, because ICC(2,1) inherits the between-rater mean
square (k−1 df) while the reported SE shrinks like 1/√n. The grid also contains
`rater_share = 0`, and that control is the point of the design: there the formula's own
assumption holds and coverage returns to nominal (last column), so the
degradation is attributable to rater variance rather than to a broken DGP. The
comparison is internal and does not rest on trusting this study's data generation.

A design question is settled by demonstration rather than assertion: `icc_type` moves
neither the estimate nor the SE, by **exactly 0** (`icc_type_is_inert()`, pinned by the
study's tests), which is why flipping the default `icc_type` was rejected as a remedy —
it relabels rows and changes no number. The aggregate therefore scores the agreement
type only.

**`v36_false_positive_rate()`** and **`icc_se_by_k()`** are standalone deterministic
functions rather than `run_study()` calls, in the style of `99_route_equivalence.R`:
they measure a *flag's* behaviour, not an estimator's, so they have no target column and
do not fit the generate/estimate contract. The first refutes tightening V36's decimal
gate (a 100-study pool still flags 95.8% of the time at 4 decimals — the driver is pool
size, not precision); the second quantifies V42's premise.

**10c — Bonett against Fisher TF** (lot 3, 2026-09-28). Roadmap 3.1 also asked for the
low-ICC Bonett-vs-Fisher-TF comparison (item 1.5). It waited until `icc_to_es =
"fisher_tf"` shipped, since simulating it earlier would have meant scoring the package
against a private copy of a formula it did not ship; it now calls the real route for the
estimates **and** for the targets (the transform of a true ICC is taken from
`es_from_icc()` itself). The mean squares of the balanced two-way design are drawn from
their exact scaled chi-square distributions, which the study's tests check against 10a's
raw-data generator. Two parts, run by `run_10` (1.3 min for the whole study on 26 workers):

- **Per study** (`10c_icc_scale_calibration_nrep1000.csv`; n ∈ {20, 50, 200, 1000},
  k ∈ {2, 3}, ICC ∈ {0.2, 0.5, 0.8}, rater share ∈ {0, 0.2, 0.5}; the agreement estimator
  ICC(A,1) scored against the agreement ICC, the consistency estimator ICC(C,1) against the
  consistency ICC). A **consistency** ICC's 95% interval covers **0.932–0.965 on the
  Fisher scale and 0.914–0.961 on Bonett's**; paired over the same replications, Fisher
  minus Bonett is +0.004 on average (MCSE 0.0004) and up to +0.02 at n = 20
  (`reliability_paired("10c_icc_scale_calibration_raw_nrep1000.rds",
  "fisher_tf_consistency", "bonett_consistency")`). The
  **agreement** estimator loses coverage identically on both scales once the occasions
  carry variance: 0.411 (Bonett) and 0.409 (Fisher) at n = 1000, ICC 0.8, rater share
  0.2; 0.133 on both at a share of 0.5. No non-estimable replication on either scale.
- **Pooled** (`10c_icc_scale_pooling_reps1000.csv`, run by `run_meta_study()`; 1,000
  meta-analyses per cell, K ∈ {5, 20}
  test-retest studies of log-uniform size 30–500, true ICCs Beta on the coefficient scale
  with SD τ ∈ {0, 0.05}, REML + Knapp–Hartung, `reliability_backtransform(pi_type =
  "riley")`; the Fisher − Bonett differences are the rows whose `vs` is `bonett`).
  Without occasion variance, Bonett's variance, which grows with the estimate,
  pulls the pooled ICC **down by 0.006 at ICC 0.2** (0.003–0.004 at 0.5, under 0.001 at
  0.8) where the Fisher scale stays within 0.002 at τ = 0; the paired difference is
  0.0055–0.0066 (MCSE ≤ 0.0002). The confidence intervals cover 0.935–0.957 on both
  scales (paired differences −0.001 to +0.010), and the prediction intervals cover a new
  study's true ICC 0.96–0.97 at τ = 0 but only 0.83–0.93 at τ = 0.05 on both. With a
  fifth of the non-subject variance on the occasions (agreement estimator), both scales
  under-cover (0.89–0.94), the Fisher one by up to 0.03 more at ICC 0.2 and K = 20.

So the Fisher scale is the better calibrated for a consistency ICC at small n and gives
the unbiased pooled value at a low ICC, which is what Bhat & Beretvas report for the
one-way ICC; neither scale can repair an agreement ICC, which is why V31 stays on it.
`?es_from_icc` quotes these numbers.

### Study 12: the I² paradox — equal practical heterogeneity, opposite I²

Reliability generalisations report I² of 90–99% as a matter of routine (mean 91.7% over the
138 RG datasets re-analysed by López-Ibáñez et al. 2024), and the RG methods literature reads
it as "true heterogeneity" and as the switch between fixed-effect and random-effects models.
I² = τ²/(τ² + v) says otherwise: at a fixed τ it is driven by v, which shrinks like 1/n. Study 12
turns that algebra into a measurement, with the package's routes producing the effect sizes.

**Design.** 12a: K = 20 studies per meta-analysis, all of size n ∈ {50, 100, 400, 1000, 5000},
1,000 meta-analyses per cell. True effects are normal on the analysis scale, with (μ, τ) solved
so the central 95% of the **true natural-scale values** is exactly a stated range: none /
narrow / wide = α .85 / .83–.87 / .80–.90 (Bonett scale, k = 10 parallel items, Wishart item
covariances); d 0.5 / 0.4–0.6 / 0.2–0.8 (Hedges' g from `es_from_means_sd()`); OR 1.5 /
1.25–1.80 / 0.75–3.0 (control risk 20%; the log OR through `metafor::escalc("OR")`, which the
study's own tests prove equal to `es_from_2x2()` on its tables, zero cells included — the
tetrachoric solve `es_from_2x2()` also runs would multiply the runtime ~50-fold). REML with
Knapp–Hartung; 95% prediction interval with t_{K−2}, back-transformed. 12b: τ = 0 exactly, alpha
on ordinal items drawn by `.rel_draw()` (study 11's generator, `R/09_reliability_dgp.R`), 500
meta-analyses per cell. 12c: the analytic I² = τ²/(τ² + v) with the package's closed-form
variances. 12a and 12b run through `run_meta_study()`, which writes one row per condition and
measure, each mean with its Monte Carlo SE. Runtime 1.4 min on 26 workers.

**12a — I² ranks practical heterogeneity backwards** (`12a_i2_paradox_reps1000.csv`; mean I²,
10th–90th percentile):

<!-- pinned: study12a-i2 -->
| true 95% range | n = 100 | n = 400 | n = 1000 | n = 5000 |
|---|---:|---:|---:|---:|
| α .83–.87 (negligible) | 17 (0–42) | 40 (10–61) | **65** (49–77) | 90 (86–94) |
| α .80–.90 (all "sufficient") | 53 (30–70) | **83** (75–90) | 93 (89–95) | 98 (98–99) |
| d 0.2–0.8 (small to large) | **31** (0–55) | 66 (50–79) | 83 (75–89) | 96 (94–98) |
| OR 0.75–3.0 (harm to strong benefit) | **27** (0–52) | 65 (49–78) | 83 (74–89) | 96 (94–98) |
| none (τ = 0), any measure | 6–9 | 8–9 | 8–9 | 9 |

A negligible spread of alpha at n = 1000 (65%) reads as twice as heterogeneous as an OR
ranging from harm to strong benefit in 100-patient trials (27%). At each field's typical study
size — about 400 for a validation study, about 100 for a trial — the wide spreads give 83% vs
31% vs 27%. The Q test rejects in 100% of the alpha-wide meta-analyses from n = 400, against
44% (d) and 40% (OR) at N = 100. Simulated mean I² sits within 3.3 points of the analytic value
at the median cell (9.6 at worst, small n and small τ, where I²'s truncation at zero bites).

**What does track the practical spread: the natural-scale prediction interval.** For the wide
spreads its mean width is 1.01–1.14 times the true 95% range at every n from 50 to 5000 (alpha:
1.08–1.11 while I² moves from 36% to 98%). For the narrow spreads it is too wide at small n
(×1.5–2.4 at n = 50), which is estimation uncertainty honestly reported, and converges by
n ≈ 400–1000. REML's τ̂ is 0.86–0.99 of τ from n = 400 on (0.58–1.43 at n = 50–100, where τ
is hard to separate from sampling error): it does not climb with n the way I² does.

**12b — I² manufactured by the within-study variance** (`12b_i2_misspecified_reps500.csv`,
τ = 0, k = 8, K = 20):

<!-- pinned: study12b-i2 -->
| response format | c (measured) | mean I² | Q rejects at 5% |
|---|---:|---:|---:|
| continuous normal (control) | 0.95–0.98 | 7–9% | 3–5% |
| 5-point, floor-skewed (BAT-like) | 1.08–1.09 | 12–13% | 7–9% |
| 5-point, severe floor (65% bottom) | 1.54–1.58 | **30–32%** | **41–46%** |
| binary, 10% endorsement | 2.39–2.50 | **53–55%** | **84–88%** |

With no heterogeneity at all, a severe floor makes the Q test "detect" heterogeneity in almost
half of the meta-analyses, and binary items in six out of seven; the inflation does not shrink
with n, because c does not (study 11c's 1 − 1/c, observed slightly below the asymptotic value at
K = 20).

**What it licenses.** I² in a reliability meta-analysis reports the studies' size and the
calibration of the closed-form variance at least as much as how much reliability varies; the
Cochrane 25/50/75% labels and an "I² < 25% → fixed effect" rule cannot be applied to it. Report
τ and the back-transformed prediction interval. **What it does not license**: it does not say
heterogeneity is absent from reliability — it is present by theory — nor that the prediction
interval is calibrated under a non-normal distribution of true reliabilities: study 14 measures
that (below).

### Study 13: the SEM and the smallest detectable change

`measure = "sem"` (2026-09-24) pools the SEM on the log scale with the df-based variance
`1/(2 df)`, `df = n − 1` by default and `(n − 1)(k − 1)` under `sem_df = "nk"`, and derives
the SDC as a known multiple. Every number behind those choices came from audit scripts run
once (`audit/2026-09-24-reliability-meta/scripts/05`, `audit/2026-09-27-cosmin-rcads-coverage/
scripts/31`, `62`, `63`); study 13 makes them re-runnable, with the package's routes
producing every estimate and `sem_backtransform()` every pooled number. 2.1 min on 26 workers.

**13a — test-retest SEMs** (`13a_sem_retest_nrep1000.csv`; two occasions, var(p) = 0.80, an
occasion share s ∈ {0, 0.05, 0.10} of the total variance, random or fixed, n ∈ {30, 100,
400, 1000}; log-scale estimates scored against the SEM each route targets). Each cell gives the
95% coverage at n = 30 → n = 1000, and the log-scale bias at n = 1000:

<!-- pinned: study13a-retest -->
| route (target) | fixed shift, s = 0.10 | random occasions, s = 0.05 | random occasions, s = 0.10 |
|---|---|---|---|
| SD x sqrt(1 - ICC_C), consistency (SEM_C) | 0.94 → 0.95 (bias -0.002) | 0.94 → 0.94 (bias 0.001) | 0.94 → 0.95 (bias 0.000) |
| SD of the differences / sqrt(2) (SEM_C) | 0.94 → 0.95 (bias -0.002) | 0.94 → 0.94 (bias 0.001) | 0.94 → 0.95 (bias 0.000) |
| SD x sqrt(1 - ICC_A), agreement (SEM_A) | 0.97 → **0.28** (bias -0.054) | 0.88 → **0.20** (bias -0.044) | 0.62 → **0.11** (bias -0.130) |
| sqrt(SD^2 + dbar^2 / 2) x sqrt(1 - ICC_A) (SEM_A) | 0.98 → 0.98 (bias -0.001) | 0.84 → 0.19 (bias -0.019) | 0.55 → 0.09 (bias -0.083) |

The consistency route and the SD-of-differences route return the same number exactly: with
the SD pooled over both occasions, SD²(1 − ICC_C) is MSE, which is SD_diff²/2. The mean
retest difference (`retest_mean_diff`) repairs the agreement SEM for a **fixed** shift — the
paired bias difference is +0.054 on the log scale at s = 0.10 (MCSE < 0.001) and coverage
rises by 0.25 (`reliability_paired("13a_sem_retest_raw_nrep1000.rds", "icc_agreement_dbar",
"icc_agreement", by = c("frame", "share"))`) — but not for **random** occasions, whose variance rests on k − 1 = 1 degree of
freedom: there it halves the bias and coverage stays as poor (paired difference −0.03). That is
what C12's two messages say.

**13b — internal-consistency SEMs** (`13b_sem_alpha_nrep1000.csv`; SD × √(1 − alpha), study 11's
one-factor congeneric model and formats, k ∈ {5, 10}, n ∈ {30, 100, 400, 1000}; se_ratio =
reported SE / Monte Carlo SD; ranges over k and n):

<!-- pinned: study13b-alpha -->
| response format | `sem_df = "n"` se_ratio (coverage) | `sem_df = "nk"` se_ratio (coverage) |
|---|---|---|
| continuous normal | 1.87–2.83 (0.999–1.000) | 0.92–0.95 (0.925–0.948) |
| 5-point symmetric | 1.92–3.03 (1.000) | 0.96–1.01 (0.930–0.955) |
| 5-point skewed | 1.61–2.25 (0.997–1.000) | 0.71–0.83 (0.833–0.897) |
| 5-point, severe floor | 1.13–1.52 (0.973–0.998) | 0.48–0.59 (0.643–0.749) |
| binary, 10% endorsement | 0.86–1.12 (0.913–0.969) | 0.34–0.46 (0.520–0.659) |

The estimate itself is right (log-scale bias −0.021 to +0.016); only the variance is in
question. The strict model behind `"nk"` holds for normal and symmetric items and fails as
the item distribution piles up at an end; df = n − 1 is conservative on every Likert format
and slightly anti-conservative for five binary items (0.86–0.91, coverage 0.913–0.930). Paired
over the same replications, `"nk"` loses 0.056 (symmetric) to 0.365 (binary) of coverage
against `"n"` (`reliability_paired("13b_sem_alpha_raw_nrep1000.rds", "alpha_df_nk",
"alpha_df_n", by = "response")`).

**13c — a pooled SDC, the BMJ case** (`13c_sem_pooling_reps1000.csv`; K ∈ {10, 40} samples of
nine 4-point items, symmetric or under a floor, and the continuous control; n log-uniform on
[50, 1000]; τ ∈ {0, 0.10} on the log SEM; 1,000 meta-analyses per cell, pooled three ways
from the same estimates: df = n − 1, (n − 1)(k − 1), and the oracle, the estimator's true
variance). The true variance is 0.13–0.14 of the df = n − 1 one for continuous and symmetric
items and 0.49 of it under the floor (`c_ratio`, a column of the file). Every condition:

<!-- pinned: study13c-pooled-sdc -->
| format, K, τ | CI coverage n / nk / oracle | PI coverage n / nk / oracle | I² n / nk / oracle |
|---|---|---|---|
| continuous, K = 10, τ = 0 | 0.953 / 0.953 / 0.955 | 0.955 / 0.965 / 0.962 | 0 / 15 / 11 |
| continuous, K = 10, τ = 0.1 | 0.933 / 0.940 / 0.938 | 0.898 / 0.955 / 0.955 | 75 / 97 / 97 |
| continuous, K = 40, τ = 0 | 0.942 / 0.957 / 0.943 | 0.942 / 0.980 / 0.963 | 0 / 10 / 6 |
| continuous, K = 40, τ = 0.1 | 0.951 / 0.957 / 0.955 | 0.908 / 0.941 / 0.941 | 82 / 98 / 98 |
| 4-point symmetric, K = 10, τ = 0 | 0.943 / 0.944 / 0.942 | 0.946 / 0.954 / 0.947 | 0 / 11 / 10 |
| 4-point symmetric, K = 10, τ = 0.1 | 0.939 / 0.952 / 0.952 | 0.905 / 0.948 / 0.947 | 75 / 97 / 97 |
| 4-point symmetric, K = 40, τ = 0 | 0.929 / 0.957 / 0.928 | 0.930 / 0.971 / 0.951 | 0 / 7 / 6 |
| 4-point symmetric, K = 40, τ = 0.1 | 0.945 / 0.947 / 0.943 | 0.910 / 0.954 / 0.954 | 82 / 98 / 98 |
| 4-point floor, K = 10, τ = 0 | 0.943 / 0.962 / 0.944 | 0.943 / 0.988 / 0.948 | 1 / 71 / 10 |
| 4-point floor, K = 10, τ = 0.1 | 0.935 / 0.947 / 0.941 | 0.900 / 0.946 / 0.935 | 76 / 97 / 89 |
| 4-point floor, K = 40, τ = 0 | 0.930 / 0.957 / 0.935 | 0.930 / 1.000 / 0.948 | 0 / 78 / 6 |
| 4-point floor, K = 40, τ = 0.1 | 0.950 / 0.953 / 0.952 | 0.923 / 0.949 / 0.938 | 83 / 98 / 92 |

The pooled SDC is unbiased under every choice (relative bias < 0.5%) and its Knapp–Hartung
interval covers 0.93–0.96: the variance choice does not touch the headline number, as 11c's
algebra predicts. It moves everything around it. Under a floor, `"nk"` understates each
study's variance 4-fold, so a pool with **no** heterogeneity reads I² = 71–78%, τ̂ ≈ 0.028 and
a prediction interval that covers 0.99–1.00; df = n − 1 overstates it (2- to 8-fold), so I² sits
at 0 without heterogeneity and 9–22 points below the oracle's with it, and the prediction
interval runs slightly short (0.90–0.92) when the SEMs do vary. Paired differences are in the
aggregate. A reviewer pooling an SDC should report the pooled value and its CI with either
choice, and read I², τ and the PI only against the item format.

### Study 14: the prediction interval of a new population's reliability

The prediction interval is what the reliability vignette and the COSMIN RCADS synthesis tell a
reader to report, because I² tracks the studies' size (study 12). Its coverage had not been
measured: study 11c's `pi_contains_population_mean` scores the interval against the population
**mean** (see "Release corrections") and is not reused. 4.4 min on 26 workers.

**Design** (`14_pi_coverage_reps1000.csv`; 64 cells × 1,000 meta-analyses). K ∈ {5, 10, 20, 40}
studies of k = 10 items, n log-uniform on [100, 300] (narrow) or [30, 3000] (dispersed, after
Partlett & Riley 2017). True alphas from a super-population with mean 0.75 and SD 0.03 or 0.06,
either normal on the Bonett scale (the model's assumption) or Beta on the alpha scale (Bonett
2010's non-normal case). The within-study error is drawn on the analysis scale with variance
c × the (n, k) variance the package reports, c ∈ {1, 2}, and the reported alpha goes through
`es_from_cronbach_alpha()`. Four methods on the same studies: REML or Paule–Mandel, with a z
interval (metafor's default under `test = "z"`) or Knapp–Hartung with a t(K − 2) prediction
interval (`pi_type = "riley"`, the package default), back-transformed by
`reliability_backtransform()`. Coverage is the conditional coverage F(PI_up) − F(PI_lo) of a new
population's alpha under the known super-population (exact given the interval), averaged over
the meta-analyses; differences carry paired Monte Carlo SEs (the rows whose `vs` is
`REML_HK_t`; the last column gives their range over the 16 cells of each K, and the largest
MCSE among them).

<!-- pinned: study14a-pi-coverage -->
| K | REML, z | REML + HK, t(K − 2) | PM, z | PM + HK, t(K − 2) | paired z − t(K − 2) |
|---:|---:|---:|---:|---:|---:|
| 5 | 0.837 | **0.916** | 0.843 | 0.919 | −0.057 to −0.090 (MCSE 0.003) |
| 10 | 0.898 | **0.929** | 0.902 | 0.932 | −0.021 to −0.037 (MCSE 0.001) |
| 20 | 0.935 | **0.948** | 0.937 | 0.950 | −0.008 to −0.016 (MCSE 0.0004) |
| 40 | 0.950 | **0.956** | 0.952 | 0.958 | −0.003 to −0.008 (MCSE 0.0001) |

(mean over the 16 cells of each K; the largest MCSE of a cell is 0.008). The t(K − 2)
interval earns its default at small K: the z interval misses a new population's alpha one time
in six at five studies. REML and Paule–Mandel agree within 0.006, except under c = 2 with
dispersed sizes, where Paule–Mandel covers up to 0.014 more. **Neither the super-population's shape (Beta: 0.915 at
K = 5, 0.957 at K = 40; normal on the Bonett scale: 0.916 and 0.956) nor the size dispersion
(within 0.01 at every K) moves it.** What does is the spread and c: with
a calibrated variance and a small spread (SD 0.03) the interval runs short even at K = 10
(0.87–0.91), and a variance half the true one (c = 2) pushes it above nominal from 20 studies
(0.96–0.99), the excess going into τ̂. The interval is wide at small K: 1.7–2.5 times the true 95% range at
K = 5, 1.0–1.5 times at K = 40.

**14b — the three shares P(alpha ≥ 0.70)** of `reliability_heterogeneity()` on the REML + HK
fit (true shares 0.78–0.95). Mean over cells:

<!-- pinned: study14b-shares -->
| K | `p_above` bias (RMSE) | `p_above_new` bias (RMSE) | `p_above_calibrated` bias (RMSE) |
|---:|---:|---:|---:|
| 5 | −0.026 (0.155) | −0.071 (0.159) | −0.024 (0.184) |
| 10 | −0.022 (0.109) | −0.046 (0.114) | −0.021 (0.130) |
| 20 | −0.021 (0.078) | −0.034 (0.082) | −0.022 (0.093) |
| 40 | −0.019 (0.059) | −0.026 (0.061) | −0.020 (0.070) |

None is precise below about 20 studies. The parametric and calibrated shares are nearly
unbiased when the variance is calibrated (−0.01 to +0.01 at SD 0.06) and biased low by
0.04–0.09 when c = 2 and the true share is near 0.95 (the excess variance goes into τ);
`p_above_new` adds the uncertainty of the mean, so it is pulled towards 0.5 by design and sits
0.01–0.05 below the other two (less as K grows). The calibrated share has the largest RMSE at small K (it moves in
steps of 1/K). `?reliability_heterogeneity` and `?reliability_backtransform` quote these
numbers.

### Study 11: the standard error metaConvert refuses to compute

`es_from_cronbach_alpha()` computes an SE from a closed form in `(n, k)` alone — Bonett's
`2k/((k−1)(n−2))`. `es_from_omega()` **refuses to**, and returns `se = NA` unless the
primary study reported an SE or a CI. The rationale in `?es_from_omega` is that Bonett's
variance descends from the Feldt (1965) / Kristof (1963) *F* result, which assumes
essential tau-equivalence — the assumption omega exists to drop.

The applied literature ignores the distinction. Villacura-Herrera et al. (2025,
*Work & Stress* 39(2) 169–196) ran 13 omega reliability generalisations through
`escalc(measure = "ABT", ai = omega, mi = n_items, ni = n)` — Bonett's *alpha* variance,
applied to omega. No primary study reported an omega SE. So metaConvert cannot reproduce
any published omega RG meta-analysis, and the question is whether the refusal is earned.

**No package change was needed to find out.** Feeding `omega_hat` to
`es_from_cronbach_alpha()` is bit-identical to metafor's `ABT` up to metaConvert's
deliberate sign flip, so the candidate is scored as *shipped code* — honouring the same
rule that keeps study 10's `fisher_tf` comparison out of the tree.

**11a — the head-to-head.** Both coefficients from **one covariance matrix per
replication** (the fairness rule; see below), 42 cells, `nrep = 1000`. The primary measure
is *self-centred* coverage — a descriptive calibration diagnostic about the estimator's
mean in this same Monte Carlo run. Its bias is zero by construction. Generic bias and
coverage MCSEs, and the paired centred-coverage MCSE, omit estimation of that shared
reference, so they are not written: the centred rows of the aggregates carry no bias and
no bias or coverage MCSE, and the paired table no MCSE, because a number in those files is
read as calibrated uncertainty.
Population-target results use a large finite reference sample; their reported Monte
Carlo error also excludes uncertainty in that reference. Δ = omega − alpha, paired over
replication index; the following differences are descriptive:

<!-- pinned: study11a-by-k -->
| k | max &#124;Δ se_ratio&#124; | max &#124;Δ coverage&#124; | mean paired *r* |
|---:|---:|---:|---:|
| 3 | 0.105 | 0.083 | 0.831 |
| 8 | 0.026 | 0.021 | 0.990 |
| 20 | 0.030 | 0.024 | 0.997 |

At k ≥ 8 the two coefficients **fail and succeed together**, against per-coefficient
`se_ratio` levels spanning **0.468 to 1.095**. The asymmetric treatment in the package is
not supported by these selected scenarios at the larger item counts. At k = 3 the observed
differential runs in *both* directions across cells and the coefficient correlation is
lower (*r* = 0.83 vs 0.99). These self-centred differences do not establish formal
Monte Carlo significance or a universal item-count rule.

**Response format is the axis, not the coefficient.** Exact marginal moments, so these are
arithmetic rather than measurement:

All rows below are k = 8, n = 200, from `11a_delta_paired_reps1000.csv`:

<!-- pinned: study11a-by-format -->
| format | excess kurtosis | `se_ratio` (α / ω) | centred coverage (α / ω) |
|---|---:|---:|---:|
| continuous normal (bound) | 0.00 | 1.064 / 1.053 | .962 / .958 |
| 5-pt symmetric | −0.50 | 1.045 / 1.042 | .961 / .958 |
| 7-pt floor-skew | −0.42 | 0.980 / 0.986 | .943 / .944 |
| **5-pt floor-skew (BAT-like)** | **−0.32** | **0.948 / 0.941** | **.941 / .936** |
| 5-pt severe floor (65% bottom) | +2.10 | 0.783 / 0.768 | .889 / .882 |
| binary, 10% endorsement | +5.11 | 0.632 / 0.614 | .784 / .777 |
| continuous χ²(1.5) (bound) | +8.00 | 0.520 / 0.494 | .686 / .665 |

Five-point categorisation **caps** the reachable excess kurtosis near 2, so the continuous
cell — where the formula is worst — has no empirical referent in RG data and is labelled a
bound, not a condition. Response format is also the only candidate gate a data extractor
can actually read off a primary study; kurtosis is not reported by anyone.

**The benchmark gate.** `bin_10` is Maydeu-Olivares, Coffman & Hartmann (2007) Table 5,
where normal-theory alpha coverage is ≈ 0.79 and **flat in n**. Measured **0.784 / 0.783**
at n = 200 / 1000. `run_11()` asserts this before any omega number is quoted and warns
loudly if it fails: the decision turns on a differential of 0.03 against levels spanning
0.47 to 1.10, so a generator bug would be invisible in the differential and decisive in
the level.

**11b — the shipped rationale, tested directly.** If tau-equivalence were the operative
mechanism, the omega arm would degrade as the loadings spread. It does not:

<!-- pinned: study11b-loadings -->
| loadings | `se_ratio` ω | coverage ω |
|---|---:|---:|
| tau-equivalent (all .70) | 0.984 | .952 |
| congeneric (.40–.90) | 1.039 | .961 |
| extreme (.25–.95) | 1.008 | .959 |

The tau-equivalent cell — where the rationale says the formula *is* valid — is marginally
the least well calibrated of the three. **The argument shipped in `?es_from_omega` predicts
nothing that happens.**

**11c — propagation into a pooled RG, reusing the coefficient fits.** It resamples 11a's raw
frame and refits the meta-analytic models. The resulting Monte Carlo SEs are conditional
on this finite resampling bank; they do not include uncertainty in the bank itself.
The experiment varies study count, heterogeneity, response format and confounding.
Its findings are specific to those scenarios:

- **Pooled mean intervals.** Coverage with the Bonett variance vs coverage with
  **oracle** variances differs by at most **0.0095** across the unconfounded cells, a
  difference paired over the same meta-analyses whose Monte Carlo SE is at most 0.005
  (the rows `reml_hk` vs `oracle_hk` of the aggregate).
  Fixed-effect coverage spans 0.082–0.935 in the evaluated scenarios.
- **The heterogeneity statistics do not.** I² inflation tracks the predicted `1 − 1/c`
  almost exactly: for binary items, predicted 62.3%, **measured 55.5% (K=10) and 62.7%
  (K=30) against a true I² of exactly zero.** A homogeneous pool reports substantial
  heterogeneity out of nothing. For the BAT-like format, predicted 11.5%, measured 12.9 /
  10.1.
- **PI containment of the population mean.** The field `pi_contains_population_mean`
  tests containment of `mu_true`, rather than a newly drawn future-study true effect;
  future-study effect coverage was not evaluated here (study 14 measures it).
  This diagnostic has no nominal 95% prediction-coverage interpretation and does not
  establish PI overcoverage or correct a small-study prediction-interval shortfall.
- **Spearman–Brown weighting can induce bias.** `v ∝ k/(k−1)` decreases in k, so
  longer instruments get more weight *and* have higher alpha — a confound the formula
  creates in these scenarios. Measured |bias| reaches **0.032 log units**.

These results motivate sensitivity analysis for heterogeneity under the specified
response formats. They do not establish the validity of every published reliability
generalisation or a universal correction from REML or Hartung–Knapp.

**The fairness rule, and why it has its own test.** A pilot comparing a Pearson-covariance
alpha against a WLSMV/polychoric omega measured Δ = −0.107 and would have concluded the
formula is materially worse for omega. On the *same* covariance matrix the same contrast is
−0.010. The estimator swap manufactures the entire effect the study exists to detect, so
`.rel_coefficients()` computes both from one `S` and
`tests/test-study-11-reliability-se.R` asserts it.

**Why `se_ratio` is secondary and coverage is primary.** The sample SD of a transformed
reliability is a fourth-moment quantity, so its Monte Carlo error is
`sqrt((κ+2)/(4R))`, not the `sqrt(1/(2(R−1)))` every normal-theory formula quotes.
`rel_stability()` records κ per cell and blanks `se_ratio` where it exceeds 2, and reports
the robust IQR/1.349 spread beside the SD — where they disagree, the SD is the broken one.

**11d — deterministic audit of the claims in `?es_from_omega`.** Seconds, no Monte Carlo,
and it settles shipped documentation outright. `sqrt(2k/((k−1)(n−2)))` at k = 3, n = 200 is
**0.12309** — finite, and the **largest** value in the k-sweep, decreasing monotonically to
`sqrt(2/(n−2))` = 0.10050. **The shipped sentence "it diverges at k = 3" is false as
written.** The block also reproduces the bifactor 14–24% figure as pure arithmetic and
flags its unstated denominator mismatch (`n` vs `n−2`), and pins that Bonett's variance is
coefficient-*free* (identical `(n, k)` ⇒ identical weight whether α = .70 or .98) where
Hakstian–Whalen's spreads the weight by more than 3×.

**11e — can a *reported* number identify the regime?** 11a leaves the practical question
open: response format drives the variance error, but the **number of categories does not
identify it** — the three five-point formats span c = 0.92 to 1.69, because what matters is
where the item mass sits, not how many bins it is cut into. Item skew is never reported, so
that looked like the end of the road.

It is not. A floor effect is visible in the **total-score mean**, which RG extractors
routinely have. On a *C*-point scale of *k* items, rescale it to

```
floor_position = (scale_mean / k − 1) / (C − 1)      ∈ [0, 1]
```

— 0 at a hard floor, 0.5 when symmetric, and comparable across scales of different length
*and* different *C*. 11e sweeps 20 distributions (C ∈ {2,3,5,7} × five degrees of floor) and
asks which reported quantity actually predicts c (Spearman's ρ within each coefficient and
n, averaged over the four; R² of one regression of log c over the 80 cells):

<!-- pinned: study11e-predictors -->
| predictor | Spearman ρ with c | R² (log c) |
|---|---|---|
| number of response categories | −0.16 | 0.04 |
| **floor_position** | **−0.96** | **0.79** |
| + total-score SD (Bhatia–Davis normalised) | — | 0.79 (**+0.004**) |
| + category count on top of floor_position | — | 0.81 (+0.02) |

**The mean carries the signal; the SD adds nothing measurable.** That is a useful negative
result — the extraction sheet needs *one* new number per study, not two. And the rule holds
across every category count, which is what makes it shippable (each coefficient over both n;
these are the ranges V44's message quotes):

<!-- pinned: study11e-bands -->
| floor_position | c, alpha | c, omega | centred coverage, alpha | centred coverage, omega | category counts in band |
|---|---|---|---|---|---|
| < 0.20 | 1.48 – 3.79 | 1.56 – 4.28 | .665 – .886 | .653 – .876 | 2, 3, 5, 7 |
| 0.20 – 0.28 | 1.06 – 1.42 | 1.08 – 1.44 | .896 – .937 | .895 – .941 | 2, 3, 5, 7 |
| 0.28 – 0.40 | 0.90 – 1.04 | 0.88 – 1.03 | .936 – .957 | .939 – .960 | 2, 3, 5, 7 |
| > 0.40 | 0.86 – 1.03 | 0.84 – 1.01 | .945 – .965 | .952 – .966 | 2, 3, 5, 7 |

Each band contains all four scale types. The only residual *C* effect is at the extreme
floor, where a dichotomous item is worse than a 7-point one at about the same position
(omega at n = 200: c = 4.28 at floor_position 0.05, against 2.21 at 0.10) — which is why the category count is worth
collecting as well, but as an *ingredient* of floor_position rather than as the gate.

**One fitter caveat worth knowing.** The production fitter is `factanal(covmat = )`, pinned
against lavaan to 1e-5 and 30× faster — which is what makes 11c free. But `factanal` floors
uniquenesses at `lower = 0.005`, so it cannot produce a Heywood case; an unregularised
lavaan fit at k = 3 does, with a much heavier tail. The k = 3 numbers here are therefore
those of a *regularised* estimator, and that is a property of the fitter, not of the data.

### Study 09: why `or_to_cor` needed a study of its own

`or_to_cor` was the last conversion argument with no simulation evidence, and it
is the one whose behaviour changed most recently: before 2.0.1 the documented
default `"bonett"` never actually ran — it requires `small_margin_prop`, that
column had no auto-derivation, and a blank value fell through to the
`lipsey_cooper` result. The fix moves |*r*| by +8% to +58% (see the package
`NEWS.md`), a larger shift than several arguments that already had studies.

Its four options do not share an estimand, which is the whole design problem:

| option | estimand |
|---|---|
| `pearson`, `digby`, `bonett` | the **tetrachoric** correlation — the correlation of the two latent continuous normals that were dichotomised |
| `lipsey_cooper` | the **point-biserial** correlation between the binary grouping variable and a latent continuous *outcome*, reached through the Cox logit transform |

Neither equals **phi**, the correlation of the two observed binary variables. At
ρ = 0.5, `p_exp` = 0.3, `p_case` = 0.1 the three quantities are 0.500, 0.379 and
0.257. Scoring all four options against one reference therefore reports estimand
mismatch as bias — the error study 01 documents for `smd_to_cor` — so the study
records a per-method scale- and estimand-matched target (`own`) alongside
`population` and `sample`. The gap between `own` and `population` **is** the
estimand mismatch and must be reported as such.

Two data-generating mechanisms, mirroring study 03: `CONT` (bivariate normal,
both variables dichotomised — the tetrachoric methods are on home ground) and
`CAT` (a genuine 4-cell multinomial — nothing was dichotomised and phi is the
estimand). `es_from_2x2(table_2x2_to_cor = "tetrachoric")` is carried alongside
as a reference route, so the practical question "if I have the full 2×2, should I
convert the OR at all?" is answerable from the same output.

#### Study 09 result: comparisons on common conditions

The following table scores the CONT mechanism on each method's own estimand.
Every performance column uses the same conditions: all five methods must have
finite bias/coverage and `se_ratio <= 2`. This is an exploratory restriction to
conditions with usable variance summaries, not a formal identification test.
The last column separately reports each method's ineligible cells over the full grid.
Whole-grid results remain available in the CSV and viewer.

<!-- pinned: study09a-result -->
| method | mean \|bias\| | worst \|bias\| | coverage | SE ratio | ineligible/full grid |
| --- | --- | --- | --- | --- | --- |
| `2x2_tetrachoric` | 0.0035 | 0.0260 | 0.951 | 0.990 | 67/120 |
| **`bonett`** | 0.0065 | 0.0317 | 0.952 | 0.988 | 0/120 |
| `digby` | 0.0098 | 0.0559 | 0.950 | 0.989 | 1/120 |
| `pearson` | 0.0115 | 0.0812 | 0.949 | 0.989 | 1/120 |
| `lipsey_cooper` | 0.0171 | 0.0499 | 0.938 | 0.985 | 1/120 |

The earlier table compared coverage over different condition sets: 53 for the
tetrachoric method and 119-120 for its competitors. That comparison confounded
method with case mix and reversed the ordering obtained on common conditions.
All columns now use the intersection, including the bias columns. In sparse
conditions a boundary tetrachoric estimate can carry an enormous variance; the
ineligible count keeps that limitation visible instead of averaging it away.

These descriptive summaries do not establish a best method. The `own` targets
differ across methods, the restriction was chosen after examining the results,
and close coverage differences require paired Monte Carlo contrasts. The ranking
illustration below reports marginal Monte Carlo SEs and common-condition counts.
Use the population-target results and the method's assumptions to choose a
conversion for a particular review.

The averages understate the case, because Bonett's correction is a *margin*
correction and averaging over balanced and unbalanced conditions dilutes it. At
ρ = 0.5, n = 300 (MCSE ≈ 0.003 throughout):

| `p_exp` | `p_case` | `bonett` | `digby` | `pearson` |
|---|---|---|---|---|
| 0.5 | 0.5 | −0.005 | −0.025 | −0.003 |
| 0.3 | 0.3 | −0.007 | −0.009 | +0.014 |
| 0.3 | 0.1 | −0.012 | +0.056 | +0.081 |
| 0.5 | 0.1 | +0.007 | +0.096 | **+0.122** |

At perfectly balanced margins `bonett` and `pearson` agree to within Monte Carlo
noise — as they must, since Bonett's exponent *c* reduces to 1/2 there and the two
formulas become identical. As the outcome becomes rare the gap opens to a factor
of roughly 17. **The cost of the pre-2.0.1 behaviour was therefore concentrated
exactly where meta-analyses of binary outcomes usually sit: rare events.**

For `lipsey_cooper` the two targets separate cleanly. At ρ = 0.5, n = 300 its bias
against its **own** estimand ranges −0.044 to +0.055, while its bias against the
**population** tetrachoric ranges −0.047 to −0.159. Almost all of the latter is
estimand mismatch, not computational error, and reporting it as bias — which a
single-reference benchmark would do — would be wrong.

### Study 08 result: the simulation and the IPD paper agree, independently

`q = SD_baseline / SD_endpoint`. True SMD on the endpoint-SD scale = 0.5, correct
`r_pre_post`, no baseline imbalance, n = 100, nrep = 1200, *g* scale, vs the
population parameter:

| q | **bonett** (default) | cooper / morris_drm | morris_dav | endpoint |
|---|---|---|---|---|
| 0.5 | **+0.501 (cov 0.52)** | +0.076 (0.92) | +0.133 (0.88) | −0.001 (0.95) |
| 0.7 | **+0.215 (0.82)** | +0.060 (0.93) | +0.079 (0.92) | −0.001 (0.95) |
| 1.0 | +0.000 (0.95) | −0.002 (0.95) | −0.000 (0.94) | −0.001 (0.95) |
| 1.4 | **−0.143 (0.81)** | −0.101 (0.90) | −0.089 (0.91) | −0.001 (0.95) |

Two things. **At q = 1 every method is unbiased with nominal coverage** — that was
the legacy DGP's only cell, so the old design was structurally incapable of
finding anything. And **`pre_post_to_smd = "bonett"`, the shipped default, is the
worst performer at both ends**: at q = 0.5 it doubles a true SMD of 0.5.

The PETRA IPD paper finds median q = 0.64 in real ADHD trials and indicts Bonett
as the most divergent estimator. That is the same conclusion from a completely
independent evidence stream — which is exactly the division of labour argued
above: the IPD establishes that q ≈ 0.64 exists in the world, the simulation
establishes what it costs. Together they make the case for changing the default
that neither makes alone. See open item 5.

### Study 02: `cor_to_smd`, verified against its source papers

The three options are three **different estimands**, each correctly implemented.
Sources in `../data-raw/R to SMD/`.

> **One half of this section is out of date since 2.0.1, and the study's target
> followed it on 2026-09-08.** `cor_to_smd = "viechtbauer"` now hands supplied
> `n_exp`/`n_nexp` to `metafor::transf.rtod()` (NEWS 2.0.1), so with arm sizes the
> shipped route *is* the `metafor_rtod_np` candidate and inverts at the observed
> split; `cooper` still hard-codes p = 0.5, and so does `viechtbauer` given
> `n_sample` alone. The study supplies arms throughout and had kept scoring
> `viechtbauer` against the p = 0.5 biserial map, which reported the estimand gap
> as bias once the 2.0.1 code reached the aggregate: mean |bias| 0.042 at p = 0.15
> in `02a` against 0.003 split-matched (0.026 against 0.010 over the grid). Both
> `viechtbauer` rows are now scored against the biserial inverse at the observed
> split, whereupon `viechtbauer_g`'s bias equals `metafor_rtod_np`'s to the digit
> (0.0059 in `02a`, 0.0119 in `02b`) — they are the same computation. The
> Pustejovsky caveat below is unchanged and now describes the shipped default: on
> the GROUPS mechanism the split is an allocation ratio, and the route reads it as
> information about the differential.

**Mathur MB & VanderWeele TJ (2020)**, *Epidemiology* 31(2):e16–e18 — its two
equations *are* two of the shipped routes:

| paper | code |
|---|---|
| Eq (1.1) `d = 2r/√(1−r²)` | `cor_to_smd = "cooper"` |
| Eq (1.2) `d = rΔ/(s_x√(1−r²))`, `SE = abs(d)·√(1/(r²(N−3)) + 1/(2(N−1)))` | `cor_to_smd = "mathur"` — term for term, SE included; at `unit_type = "sd"` the `1/(2(N−1))` term is left out, as the paper says to do when s_x is not estimated (s_x cancels from d there; since 2026-11-02, which moved only `mathur_2sd`'s SE columns in `02a`/`02b`: median SE ratio 1.038 -> 1.022 and 1.038 -> 1.001) |

The paper states plainly that Eq (1.1) "was derived for a Pearson correlation
computed between a **binary** exposure X and a continuous outcome Y, also called a
point-biserial correlation". So `cooper` is scoped to genuine two-group data, and
`viechtbauer` (`metafor::transf.rtod`, the *biserial* map) is the route for a
dichotomised continuous exposure. Neither approximates the other.

It also supplies an exact consistency check worth asserting: applying Eq (1.1) to a
continuous-X correlation "coincides with the effect size associated with an increase
in X of two standard deviations", so `mathur` at `unit_type = "sd"`,
`unit_increase_iv = 2` must reproduce `cooper`'s point estimate exactly
(`r·2s_x/(s_x√(1−r²)) = 2r/√(1−r²)`) — while the two SEs "will, in general, still
not coincide".

**Correction to the note further down this file:** `unit_type = "raw_scale"` is
*not* a silent arithmetic error. With `unit_type != "sd"` the code sets Δ to raw
units of X, which is exactly the paper's Δ. The defect is **documentation only** —
`?convert_df` says the argument "must be either 'sd' or 'value'" while the shipped
default is a third spelling and nothing validates it, so a typo silently selects
raw units. Fix the docs or the default; the arithmetic is right.

**Group balance — a scope limit, not a bug.** Both routes are written at p = 0.5.
At the population value (no sampling noise), true two-group d = 0.8 with r the
matching point-biserial:

| split | `cooper` | general inverse `r/√((1−r²)p(1−p))` |
|---|---|---|
| p = 0.50 | **0.800** | 0.800 |
| p = 0.15 | **0.571** | 0.800 |

For `cooper` that is faithful to Eq (1.1) as published.

**Do not "fix" this by exposing p without reading Pustejovsky first.** My initial
recommendation — forward `n1i`/`n2i` to `transf.rtod`, since
`es_from_pearson_r()` already takes `n_exp`/`n_nexp` — is a *design-dependent*
methodological choice, not a bug fix, and Pustejovsky disputes it.
`data-raw/Converting-from-d-to-r-to-z PUSTEJOVSKY.pdf` identifies the balanced case
exactly: "The minimum possible value of the factor `a = (n1+n2)²/(n1n2)` is achieved
when the two groups are of equal size. In this case, **a = 4**, which is equivalent
to assuming that the absolute value of the treatment-control differential is w = 2."
(`a = 4` ⇔ `d = 2r/√(1−r²)` ⇔ `cooper`.) But he then argues against the
`a`-based generalisation for experiments: the Borenstein and Hunter–Schmidt formulas
"replace w² with the factor `a`… **However, in controlled experiments, these
proportions are arbitrary (and often equal) and do not provide any information about
the magnitude of the treatment-control differential** on the continuous variable X."

So the right split is by design, and it is a genuine open question, not a defect:
- **dichotomisation / extreme-groups** (groups formed by cutting a continuous X):
  the proportions carry real information, and using p is appropriate.
- **controlled experiment** (allocation ratio is an arbitrary design choice): using
  p imports information that is not there; Pustejovsky parameterises by `w`, the
  treatment–control differential on X, instead.

Note metaConvert already handles unequal groups in the **reverse** direction —
`smd_to_cor = "lipsey_cooper"` computes `a <- ((n_exp+n_nexp)^2)/(n_exp*n_nexp)` and
uses `r = d/√(d²+a)`. So the asymmetry is r→d only. Study 02 should measure the cost
of `a = 4` under each mechanism and report it as a design-conditional
recommendation, with Pustejovsky's `w` parameterisation as a third candidate — not
declare a winner.

(The author was already aware of this: `data-raw/R to SMD/R to D.docx` bookmarks
"convert correlation r to cohens d unequal groups of known size".)

### Study 06 result: the shipped OR-SE imputation is systematically too wide

When a paper reports an OR and the case/control margins but no CI, `es_from_or()`
enumerates every compatible 2×2 and averages the logOR **variance**. The variance
is convex in the cell counts, so the mean is dragged up by near-degenerate tables.
Measured against the SE the realised table would have given (br = 0.5, OR = 1,
n = 400):

| estimator | median imputed/true SE |
|---|---|
| shipped mean-of-variance | **1.72×** |
| median-of-variance (one-word change) | **1.15×** |

An SE 1.7× too wide under-weights that study by ~3× in an inverse-variance
meta-analysis. The ordering reverses in very thin cells, so this is a region map
rather than a drop-in replacement — but the default is clearly not the right
choice in the data-rich regime. Study 06 also shows the `4/√N` constant that
**D2's cross-row SE-outlier fallback divides by** is off by ~4× at br = 0.02, so
rare-outcome pools remain bimodal under the current normalisation.

### Study 01 result: both `smd_to_cor` routes are correct — the difference is estimand

`viechtbauer` targets the **biserial** correlation (the latent continuous variable);
`lipsey_cooper` targets the **point-biserial** (the binary grouping variable).
Scored against each route's own estimand (nrep = 400, ρ = 0.5, n = 100, p = 0.5):

| scale | method | bias | MCSE | se_ratio | coverage |
|---|---|---|---|---|---|
| r | lipsey_cooper | −0.003 | 0.004 | 0.99 | 0.94 |
| r | viechtbauer | +0.002 | 0.005 | 0.98 | 0.94 |
| z | lipsey_cooper | −0.001 | 0.005 | 0.99 | 0.96 |
| z | viechtbauer | +0.005 | 0.005 | 0.97 | 0.96 |

Both are unbiased with nominal coverage. Scored against the *other* estimand,
each picks up ~0.10 of apparent bias — which is what the legacy pipeline reported
as Lipsey-Cooper "bias". Consistent with Jacobs & Viechtbauer (2017), so this
doubles as an implementation check.

**The two `z` outputs are on one transform but remain two estimands.** Both
routes return Fisher's z of their own correlation: `lipsey_cooper` returns
`atanh(r)` of the point-biserial, `viechtbauer` returns `atanh(r_bis)` of the
biserial, with metafor's `ZBIS` variance. So under `measure = "z"` every row
holds Fisher's z, but a review that mixes the two `smd_to_cor` settings still
pools a biserial with a point-biserial correlation.

### Study 04/05 result: a no-go map for OR ⇄ RR

Scored against the population log RR (nrep = 1000, n = 300, correct baseline risk),
**after the 1.1 / 1.8 / 1.9 / 1.10 fixes**:

| | br = 0.50 (common) | br = 0.15 |
|---|---|---|
| metaumbrella_cases | **−0.011** (cov 0.95) | **−0.018** (cov 0.96) |
| metaumbrella_exp | **−0.011** (0.95) | **−0.018** (0.96) |
| metafor conv.2x2 | −0.011 (0.95) | −0.016 (0.96) |
| dipietrantonj | −0.012 (0.95) | −0.018 (0.96) |
| grant / Zhang-Yu | −0.018 (0.95) | −0.025 (0.96) |
| **vanderweele √OR** | **+0.141 (0.94)** | +0.153 (0.90) |
| transpose (OR as RR) | **−0.311 (0.73)** | −0.030 (0.95) |

Three headlines, and the first two are changes from the pre-fix table.

**`metaumbrella_exp` is no longer the worst performer; it is now identical to
`metaumbrella_cases`.** Both previously searched for the 2x2 table; both now solve it,
so they return the same table and the same answer. `metaumbrella_exp`'s old coverage of
0.22 at br = 0.15 was the non-identified rotation (roadmap 1.1/1.8), and its residual
bias after that fix was continuity-corrected tables being rounded to integers
(roadmap 1.10). The sentence this README used to carry — "the package offers two
`metaumbrella` variants with very different reliability and says nothing about it" —
no longer describes the package.

**VanderWeele's √OR still needs no baseline risk, but its interval is now the
conservative one the paper actually prescribes** (roadmap 1.9): the previous arm built
a symmetric interval, which VanderWeele (2020, p.748) explicitly rules out. Its point
estimates are unchanged. Within the band the method is defined for — both outcome
probabilities in [0.2, 0.8] — coverage is **0.996** at width 1.299; outside it,
**0.941**. Read its coverage in those two regions separately, never pooled.

**`transpose` remains the one clearly disqualifying choice for a common outcome**
(bias −0.311, coverage 0.73 at br = 0.50).

On misspecification (true br = 0.15, analyst guesses 0.50), **only Grant moves**
(bias −0.033 → −0.293); `metaumbrella_*` and `dipietrantonj` are unchanged because
they never read `baseline_risk`. The legacy design had the same property but
presented all lines as if they were being stress-tested.

⚠️ **Read this table with 2c above.** The bias column is allocation-free — the 2×2
solve is exact at every `p_exp` — but the coverage figures beside it are not: both
studies run at 1:1 only, which is the allocation where zero cells are rarest.

### Reference result from study 03 (nrep = 2,000; ρ = φ = 0.5, n = 100, event rate 0.3)

Each method is near-unbiased under its own data-generating mechanism and badly
wrong under the other. Bias is against the population parameter; MCSE ≈ 0.002–0.005
throughout, so every contrast below is resolved by two orders of magnitude.

| mechanism | method | route | bias | se_ratio | coverage | RMSE |
|---|---|---|---|---|---|---|
| **CAT** (φ is the estimand) | phi (r) | candidate | **−0.002** | 1.21 | **0.983** | 0.079 |
| | tetrachoric (r) | package | **+0.260** | 0.99 | **0.262** | 0.277 |
| **CONT** (latent ρ is the estimand) | tetrachoric (r) | package | **−0.002** | 0.97 | **0.918** | 0.140 |
| | phi (r) | candidate | **−0.188** | 1.02 | **0.448** | 0.211 |

The separation the dual-target design was built to expose is visible here:
`se_ratio ≈ 0.97–0.99` for tetrachoric under **both** mechanisms — its standard
error is well calibrated — while coverage collapses to 0.26. The failure is
purely estimand, not variance estimation. A single-target design reports this as
"bias" and cannot tell the two apart.

**The actionable consequence:** metaConvert offers only `"tetrachoric"`, and gives
the user no way to signal which mechanism applies. Either re-open
`table_2x2_to_cor` with a correct φ implementation, or document plainly that the
route assumes a continuous latent variable and should not be used for genuinely
dichotomous outcomes.

⚠️ **If you un-comment the `# TO DO` Lipsey block** in
`R/internal_multiple_formulas.R:484-508`, note that its φ denominator has the same
error as the legacy simulation: the last factor is `(n_controls_exp + n_cases_nexp)`
where φ requires the controls margin `(n_controls_exp + n_controls_nexp)`.
`phi_candidate()` in `studies/03_2x2_to_cor.R` is the corrected version.

### Package bugs found by building these studies

Both were found by running real data through the package rather than a
reimplementation of it — the argument for the "call the package" rule.

1. **`dipietrantonj` aborted the entire `convert_df()` run** on common-outcome
   data (fixed, `R/internal_multiple_formulas.R`). When `estimraw::estim_raw()`
   cannot reconstruct a 2×2 (negative discriminant → NaN cells, routine at
   br ≈ 0.5), `which.min()` returned `integer(0)` and `estim[[integer(0)]]` raised
   *"attempt to select less than one element"*. One unreconstructable row killed
   the whole dataset. Now returns NA for that row. Present in **both** the
   `or_to_rr` and `rr_to_or` branches; both guarded.
2. **The `table_2x2_to_cor = "lipsey"` `# TO DO` block carries a φ denominator
   error** (comment corrected in place, code still disabled). Its last factor was
   `(n_controls_exp + n_cases_nexp)` — a diagonal — where φ requires the controls
   margin `(n_controls_exp + n_controls_nexp)`. Not live, so no user is affected,
   but it would have shipped the moment someone un-commented it. The same error is
   in the legacy simulation and is what produced the "Lipsey bias" in the archived
   aggregates.

### `cor_to_smd`: performance fixed, and one slot-assignment change awaiting a decision

**Performance (done, no behaviour change).** `.cor_to_smd()` was reached through a
per-row `mapply()` at four call sites, and its `"viechtbauer"` branch — the
**default** — built a fresh `metafor::conv.delta()` call per row although
`conv.delta` is vectorised. Memoisation does not help here (correlations are
continuous, so rows are all distinct), so `.cor_to_smd_vec()` groups rows by
method and computes each group in one call: **3.22 s → 0.11 s per 4,000 rows
(29×)**. Estimates bit-identical; SEs agree to ~1e-15 (`conv.delta` differentiates
numerically, so a vectorised call lands ~1 ULP away).

**Slot assignment: investigated, and the shipped convention is correct.** It looks
inconsistent — `cooper` puts its map value in `d` and derives `g = J·d`, while
`viechtbauer` puts `transf.rtod` in `g` and backs out `d = g/J`. The tempting
argument is that `transf.rtod` takes no `n`, so it is a population map and its
output "must" be an uncorrected `d`.

That argument is wrong, and simulation settles it. Which slot a value belongs in
is a question about **estimator bias**, not about the algebra of the transform.
Bivariate normal, ρ = 0.5, median split, true δ = 0.870126, nrep = 2×10⁵ — bias of
the reported *g* against δ:

| n | Hedges *g* from raw data (truth) | `g = transf.rtod` (shipped) | `g = J·transf.rtod` |
|---|---|---|---|
| 10 | −0.004 | **+0.033** | −0.055 |
| 15 | −0.002 | **+0.019** | −0.034 |
| 25 | −0.000 | **+0.012** | −0.017 |
| 50 | −0.001 | **+0.005** | −0.008 |
| 200 | −0.000 | **+0.002** | −0.002 |

The shipped convention is closer to unbiased at every n. The reason: this route's
small-sample bias is **not** the Hedges bias. `E[r̂]` is biased downward, which
partly cancels the upward bias the pooled-SD denominator induces in a directly
computed *d*, so applying J on top over-corrects. Neither convention is exactly
unbiased — the residual is the uncancelled remainder, and it is small (< 0.02 for
n ≥ 25).

Two consequences. `tests_save/checked/test-ES-COR.R` (VIECHT block), which
asserts `g == conv.delta(transf.rtod)`, is **right** and was worth trusting. And
the `d`/`g` pair is internally consistent (`g = J·d`) on every route, so
`measure = "d"` and `measure = "g"` both return what they should. Recorded in
`R/internal_multiple_formulas.R` and locked by
`tests/testthat/test-cor-to-smd-d-g.R` (38 assertions) so the same "obvious" fix
is not attempted again.

### Method-set gaps a referee will find immediately

- **OR → RR omits VanderWeele's √OR and Zhang–Yu.** Grep the legacy scripts for
  `vanderweele|zhang|yu`: nothing. VanderWeele's is designed precisely for readers
  who lack the baseline risk — i.e. the novelty claim of area 04.
- **No `metafor::conv.2x2`**, the CRAN-standard reconstruction, even though
  metaConvert already depends on metafor. Adding it turns a weakness into the
  selling point: *metaumbrella*'s bespoke grid search vs the established
  implementation is a question every user of both packages has.
- In the legacy OR→RR design `br_guess` perturbs **only** Grant; every other line
  is pure replication being read as robustness.

---

## Defects inventory (legacy code, before the rebuild)

Recorded so the rebuild does not silently reproduce them, and so no number from
`archive/` is quoted without knowing what is wrong with it.

**Manufacture the conclusions — no legacy 2×2/OR→COR number is usable:**
- Lipsey phi uses the margin `(b+c)` where phi needs `(b+d)`
  (`6_SIM_2x2_to_COR_CAT.R:99-101`, `_CONT.R:62-64`). In the CAT script the
  benchmark *is* phi, so a correct Lipsey would be near-unbiased — the bug creates
  the reported bias.
- Cooper's `vd = sqrt(or_se² · 3/π²)` (`CAT:83`) takes the square root of a
  variance. This *is* the `bias_var` of 3.36–7.39, and hence Cooper's spurious win.
- z-coverage compares the lower bound to `z_raw_data` and the upper to
  `r_raw_data` (`CAT:292-293`, `CONT:248-249`).
- `psych::phi()` defaults to `digits = 2`, quantising the CAT benchmark to ±0.005
  against an r-grid of step 0.1.
- The `uniroot` escape hatch returning `9e9` (`CAT:45-53`) makes `rbinom` draw with
  prob > 1 and return NA for **100%** of replications in the (r=0.5, br=0.7) block —
  the 30 rows missing from the shipped CAT file. Study 03 replaces it with a
  closed-form attainability check that *reports* dropped conditions.

**Structural:**
- `8_COR_to_SMD.R` is non-runnable *and* dangerous: its export lines still write
  `MEANS_ADJ_to_SMD_sim2500d.txt` and `MEANS_ADJ_to_SMD_AGG10000.txt` — the file the
  app serves. It also correlates `grp_exp` against `grp_nexp`, two independent
  samples, so its benchmark is noise.
- `7_SIM_MEANS_PRE_POST_to_SMD.R` never ran (nrep = 100, no output). Its benchmark
  divides by the residual SD with the marginal back-transform commented out
  (`:45`), so it is on a different scale from every competitor. Prefer the
  `_SAVE` variant, which is despite its name the **newer, corrected** file.
- That DGP also draws both timepoints with unit variance in both arms, so
  **q = SD_baseline/SD_endpoint ≡ 1 by construction** — and Bonett's and d_av's
  deviation factors are both exactly 1 at q = 1. It asks the IPD paper's question
  in the one cell where the answer vanishes. Any rebuild must vary q.
- Silent method-specific missingness: Grant's transform is undefined whenever
  `rr · br_guess ≥ 1`, dropped by a bare `na.rm = TRUE`. Non-estimability is now a
  reported performance measure (`nonest_rate`), not a hidden NA.
- Variance denominators pooled over `p`, which is absent from the `group_by`
  (`2_SIM:396-397` and four others), inflating the `bias_var` denominator.

**App (`app/app.R`) — replaced.** The defects below were in the legacy app that
had been copied into `app/` and deployed at `ebiact.shinyapps.io/simulations`.
That file read none of the rebuilt aggregates and has been rewritten (see
"The results viewer" below); the list is kept as the record of what was wrong.
- Ranked on `abs(bias_ci - 0.95)`, which rewards miscalibration (see above).
- Axis label said "converted − generated"; the generated parameter is the one
  quantity the code never used.
- `:445` read `MEANS_PRE_POST_to_SMD_AGG2500a.txt`, which does not exist.
- Four `(z)` branches omitted `res$es` while offering `es` as a grouper — a crash path.
- `www/` was empty, so the hero image 404'd on every load.
- No LICENSE, CITATION, DOI, or link back to metaConvert; a paper could not cite it.

### The results viewer (`app/app.R`)

Rewritten against the rebuilt aggregates. Run it from the `simulations/` root:

```r
shiny::runApp("app")
```

It is **generic**: every file matching `data/aggregated/*_nrepN.csv`, and every
`*_repsN.csv` written by `run_meta_study()`, is discovered
at start-up, and each study's condition columns, methods, targets and available
replication counts are read from the file itself. A new study appears in the app
as soon as it has been run — nothing in the app is hard-coded to a study. (The
one exception is the table of human-readable study titles, and a study missing
from it still works; it simply shows its file stem.)

A meta-analysis-level study (10c pooling, 11c, 12a, 12b, 13c, 14) is read the same way,
with two differences. Its measures come from the file itself (`metric_label`, `ideal`)
rather than from the ADEMP list, so the measure selector shows, say, the prediction
interval's coverage and I² for study 14. And its paired differences appear as a second
view in the strip where the other studies offer their targets, "paired difference from
<method>", with a reference line at 0. The ledger, which reads estimands, is not shown
for these studies, and the scorecard summarises the selected measure only.

The page reads top-down as **study → answer → evidence**.

The study header describes the conversion and the scenario grid. A route ledger
shows the methods and their estimands; the plot retains every condition selected
by the filters, including conditions where a method fails.

The scorecard compares methods on the intersection of conditions with evaluable
values for its reported performance columns. It reports the retained count over
the full filtered grid. The maximum non-estimable rate is calculated over that
full grid, so restricting a comparison cannot hide a method's failures. Tables
are restricted to one target and one reported scale; coverage and SE calibration
are suppressed against random sample targets. Own-target summaries remain
diagnostics of each method's calibration, since their estimands can differ.

Three things carry across the whole page. Method **colours are fixed by the
study, not by the current selection** — they come from the full method list, so
unticking one does not recolour the others and two screenshots of the same study
are comparable. The same swatch appears in the sidebar checkboxes, in the key
above the plot, and as the left edge of each ranking row, so the ggplot legend is
switched off and its space returned to the panels. And a **provenance footer**
names the source CSV, its aggregation date, and the fact that every number came
from calling the package rather than from a re-implemented formula.

The long reading guide — what the targets mean, why coverage is the default, how
the resolution band is built — sits behind the **How to read this** button rather
than permanently in the sidebar, where it cost about 200px of scroll on every
visit and was read once.

#### Why coverage is the default measure, and why the ranking shows everything

Bias alone is a poor summary, because a conversion can be nearly unbiased in the
point estimate and badly miscalibrated in its standard error — which matters more
in meta-analysis than almost anywhere else, since the standard error sets the
inverse-variance weight. **Coverage is the only ADEMP measure that degrades under
either failure**, so it is the app's default.

Study 09a's orderings below use the same eligible conditions for every method.
Coverage rank is the descriptive ordering of `abs(mean coverage - .95)`;
it is not a superiority test. Coverage MCSE describes each method's mean over
independently seeded conditions. It does not include between-method covariance
from their shared simulated samples, which requires the raw paired replications.

<!-- pinned: study09a-ranking -->
| method | rank by \|bias\| | coverage | coverage MCSE | common conditions | descriptive coverage rank |
| --- | --- | --- | --- | --- | --- |
| `digby` | 3rd | 0.950 | 0.0009 | 53 | 1st |
| `pearson` | 4th | 0.949 | 0.0010 | 53 | 2nd |
| `2x2_tetrachoric` | 1st | 0.951 | 0.0009 | 53 | 3rd |
| `bonett` | 2nd | 0.952 | 0.0009 | 53 | 4th |
| `lipsey_cooper` | 5th | 0.938 | 0.0010 | 53 | 5th |

Marginal Monte Carlo SEs alone cannot establish whether a difference between
methods exceeds simulation uncertainty: shared replications can make the paired
difference much more precise. `R/08_published_numbers.R::.pub_09a_paired()`
computes signed coverage contrasts from the raw paired indicators, averages
them with equal weight across common conditions, and reports their Monte Carlo
SEs and pair-complete counts. These intervals condition on the selected cells;
they do not adjust for exploratory selection or multiple comparisons and do
not test which method is closer to nominal coverage.

The broader diagnostic below also uses common evaluable conditions and separates
reported scales. Each row compares mean absolute bias with mean per-condition
absolute coverage deviation, using the highest available replicate count. Only
groups with at least three methods are shown. An `own` target can still differ
between methods; these descriptive correlations do not identify a best method.
The final column is "yes" when the two sets of best methods overlap, including ties.

<!-- pinned: rank-disagreement -->
| study | scale | methods | common conditions | full grid | Spearman rho | best on bias = best on coverage? |
| --- | --- | --- | --- | --- | --- | --- |
| `02a_cor_to_smd_GROUPS` | reported | 9 |  60 |  60 | 0.60 | no |
| `02b_cor_to_smd_CONT` | reported | 9 |  60 |  60 | 0.06 | no |
| `07a_ancova_to_smd_d` | reported | 4 | 480 | 480 | 0.60 | no |
| `07b_ancova_to_smd_g` | reported | 4 | 480 | 480 | 0.80 | yes |
| `08a_pre_post_to_smd_d` | reported | 6 | 432 | 432 | -0.40 | no |
| `08b_pre_post_to_smd_g` | reported | 6 | 432 | 432 | 0.34 | yes |
| `09a_or_to_cor_CONT` | r | 5 | 120 | 120 | 0.60 | no |
| `09a_or_to_cor_CONT` | z | 5 | 120 | 120 | 0.30 | no |
| `09b_or_to_cor_CAT` | r | 5 |  99 | 100 | 0.30 | yes |
| `09b_or_to_cor_CAT` | z | 5 |  99 | 100 | 0.60 | no |

**The sort column is shown explicitly**, because it is not the deviation of the
mean beside it. It is the mean deviation *per condition* — a method covering 0.90
in half the conditions and 1.00 in the rest averages to a flawless 0.95 while
being miscalibrated in every one of them. Averaging the per-condition deviation
catches that; deviating the average does not.

Coverage and the SE ratio are meaningless against a `*_sample` target (a nominal
95% interval is not built to cover a random quantity), so the panel says so rather
than printing a number that cannot be read.

Three defaults are deliberate, because each prevents a misreading:

- **The Monte Carlo uncertainty guide.** Each panel shows a shaded region around
  the reference, with half-width twice the median cell MCSE. It describes typical
  marginal simulation precision in that panel. It is neither a simultaneous
  confidence band nor a test of differences between methods. Each point also
  carries its own one-MCSE error bar.
- **A shared vertical scale.** Free scales let each panel pick its own range, so
  the axis labels collide and panels cannot be compared. There is a checkbox for
  the rare case where free scales are what you want.
- **One reported scale at a time.** Several studies encode the output scale in
  the method name (`bonett (r)` and `bonett (z)` are one formula on two scales).
  Plotting both against one axis compares quantities that are not on the same
  scale, and the larger *z* values flatten the *r* values. Where such suffixes
  exist the app offers them as a switch and shows one group at a time.

MCSEs also carry assumptions. The empirical-SE MCSE uses a normal-sampling
approximation, and the SE-ratio MCSE approximates uncertainty from its empirical-SE
denominator. They can be inaccurate for heavy-tailed estimator distributions;
Study 11's stability diagnostics examine that limitation. Coverage summaries are
conditional on evaluable intervals and should be read with their retained counts.

The target selector is populated from the file rather than assumed, because the
target names are study-specific: most studies record `own` / `population` /
`sample`, but study 01 records `biserial_*` and `pointbiserial_*` separately and
study 08 adds `own_true_r`.

#### `own` is a diagnostic, not a ranking basis

The targets are two different kinds of thing, and listing them as one flat set of
options invites a real mistake:

- a **shared** target (`population`, `sample`) is *one* quantity applied to every
  method, which is how methods are compared against each other;
- **`own`** is a *different* quantity per method. Scoring on it answers "does this
  method compute its own value correctly?" and never "is that the value I want?".
  Two methods scored on `own` are being held to two different standards.

So the app defaults to the population parameter, groups `own` separately, and
labels it "Each method's own estimand". Ranking on `own` is not wrong, it just
answers a different question, and the panel says so when it is selected.

The difference is not cosmetic. In study 09a, `lipsey_cooper` has a mean absolute
bias of **0.021 against `own`** and **0.086 against the population parameter**,
with worst-case coverage falling from 0.897 to 0.482 — because it is computing a
point-biserial correctly while the analysis asked for a tetrachoric. Both numbers
are true and they answer different questions; only the second one tells you not to
use it here.

Estimand gaps are the norm rather than the exception, which is why `own` earns its
place: 10/10 methods in `09b_or_to_cor_CAT`, 6/6 in `08a`/`08b_pre_post_to_smd`,
8/9 in `02a_cor_to_smd_GROUPS`, 6/10 in `09a_or_to_cor_CONT`.

Visual identity follows metaconvert.org: rose accent, indigo for data, warm
neutrals, Work Sans with Cascadia Code for every number. The brand contains no
green, so the categorical scale for methods is green-free by construction and is
ordered so that neighbouring slots are far apart in hue (methods are taken
alphabetically, and study 09's `2x2_tetrachoric` and `lipsey_cooper` otherwise
landed on two near-identical reds).

Requires `shiny`, `bslib`, `ggplot2` and `DT`. No `plotly`, no `tidyverse`.

Dashboard headline numbers do not reconcile: the "41,000,000 datasets" card traces
to `archive/legacy_scripts/summary_files.xlsx`, whose two component errors are each
exactly 6,750,000 and cancel — the total is right by accident. "10 simulations" and
"33 formulas" match neither the registry (7 studies with output) nor the files
(48 distinct method labels).

---

## Running it

```r
setwd("simulations")
source("run_all.R")          # loads harness + studies, prints what is available

run_03(nrep = 300, cores = 1)              # quick check of one study
run_03()                                   # production: nrep = 10000, all cores
run_everything(nrep = 10000)               # everything
```

Outputs: `data/raw/<study>_raw_nrep<N>.rds` (per replication) and
`data/aggregated/<study>_nrep<N>.csv` (one row per condition × method × target,
with `bias`, `bias_mcse`, `emp_se`, `mod_se`, `se_ratio`, `rmse`, `coverage`,
`coverage_mcse`, `nonest_rate`, `n_valid`, `n_valid_se`, `n_valid_ci`).

The meta-analysis-level studies write `data/aggregated/<study>_reps<N>.csv`, N being the
number of simulated meta-analyses per condition, in `run_meta_study()`'s long format: one
row per condition × method × metric, with `value` (the mean over the meta-analyses), `mcse`
and `n_valid`; `metric_label` says what the metric is and `ideal` what a perfect method would
give (0.95 for a coverage, 0 for a bias, NA for an I²); `vs` is empty on a method's own value
and names the other method on a paired difference (`value` = method − `vs`, taken over the
same simulated studies). Columns after `n_valid` are constants of the condition (a true range,
a target value). The other `_reps<N>` files are tables a study derives (a gate, a diagnostic,
a deterministic check), described in the study's header.

To read one result in R:

```r
d <- read.csv("data/aggregated/14_pi_coverage_reps1000.csv")
subset(d, metric == "pi_cov" & is.na(vs) & K == 5)               # each method's coverage
subset(d, metric == "pi_cov" & vs == "REML_HK_t" & K == 5)        # paired differences
published_table("study14a-pi-coverage")                            # the README table
reliability_paired("13b_sem_alpha_raw_nrep1000.rds", "alpha_df_nk", "alpha_df_n",
                   by = "response")                                # from data/raw/
```

### Writing a meta-analysis-level study

`run_meta_study()` (`R/10_meta_runner.R`) needs a grid of conditions and one function that
simulates ONE meta-analysis and returns one row per method, with one column per quantity
measured on that meta-analysis. The means, their Monte Carlo SEs, the paired differences,
the seeds (one stream per condition, bit-for-bit reproducible in parallel), the CSV and its
provenance record are the runner's job. The data-generating mechanisms of the reliability
studies are in `R/09_reliability_dgp.R`; a new study draws from them rather than re-typing
them, and calls the package for every estimate.

```r
## studies/15_my_question.R
build_grid_15 <- function() expand.grid(K = c(5L, 20L), spread = c(0.03, 0.06))

## one simulated meta-analysis: K studies, two confidence intervals, one row each
.my_one <- function(cond, ctx) {
  K <- cond$K; n <- rep(200, K); target <- ctx$report[["median_alpha"]]
  alpha <- ctx$sp$draw(K)                                   # R/09: a super-population
  v <- es_from_cronbach_alpha(rep(0.75, K), n_sample = n, n_items = 10)$alpha_se^2
  y <- log(1 - alpha) + rnorm(K, 0, sqrt(v))                # within-study error, Bonett scale
  e <- es_from_cronbach_alpha(1 - exp(y), n_sample = n, n_items = 10)
  do.call(rbind, lapply(c(REML_z = "z", REML_HK = "knha"), function(tst) {
    m <- if (tst == "z") "REML_z" else "REML_HK"
    f <- try(metafor::rma(yi = e$alpha, sei = e$alpha_se, method = "REML", test = tst),
             silent = TRUE)
    if (inherits(f, "try-error")) return(data.frame(method = m, bias = NA, ci_cov = NA))
    b <- reliability_backtransform(f, method = "bonett")
    data.frame(method = m,
               bias = b$reliability - target,               # an error: its mean is a bias
               ci_cov = as.numeric(b$reliability_ci_lo <= target &
                                   target <= b$reliability_ci_up))
  }))
}

## the condition's constants, computed before its seed is set
.my_setup <- function(cond, shared) {
  sp <- .pi_superpop("beta", cond$spread)
  list(sp = sp, report = c(median_alpha = sp$q(0.5)))
}

run_15 <- function(nrep = SIM_DEFAULTS$nrep, cores = SIM_DEFAULTS$cores) {
  load_metaconvert()
  run_meta_study("15_my_question", build_grid_15(), .my_one, nrep = nrep, cores = cores,
                 setup = .my_setup, contrasts = list(c("REML_HK", "REML_z")),
                 metrics = list(bias = list(label = "Bias of the pooled alpha", ideal = 0),
                                ci_cov = list(label = "CI coverage", ideal = 0.95)))
}
```

`source("run_all.R")` registers `run_15` automatically, the viewer shows its file as soon as
it exists, and `tests/test-study-files-standalone.R` checks that it needs nothing but `R/`.
A `setup()` that draws must set its own seed: it runs before the condition's stream is set.
Write a test file beside it in `tests/` (the existing `test-study-1*.R` are the models: grid
controls, the DGP's properties, the package calls), and give a new study its own number so
its aggregates never overwrite another study's. Editing a file a study depends on (its
study file, a library in `R/`, a package file it reaches) marks its aggregates stale in
`tests/test-aggregates-fresh.R` until the study is re-run.

**Read `n_valid_se` and `n_valid_ci`, not just `n_valid`.** A row's columns rest on
three different subsets of the replications: `bias`/`emp_se`/`rmse` on those whose
point estimate is finite, `mod_se`/`se_ratio` on those whose standard error is, and
`coverage`/`ci_width` on those whose interval is. A method can return a perfectly
good point estimate with a non-finite variance for most of a cell — `grant` does,
whenever `rr × br_guess ≥ 1` — so these counts differ, and only the first used to be
reported. Statistics resting on fewer than `SIM_DEFAULTS$min_valid` (30) valid
replications are now withheld as `NA`, per family, keyed on that family's own count;
the counts are always reported, so a withheld cell is explainable and a reader can
apply a different floor. Note also that the surviving replications are in general a
*selected* subset, so a statistic computed over a handful of them is conditional on
the estimator not having failed.

**Choose precision for the stated comparison.** A single coverage proportion near
0.95 has MCSE about 0.0069 at 1,000 replications, 0.0044 at 2,500 and 0.0022 at
10,000. A difference between methods needs its paired MCSE; it can be more precise
than those marginal values. Extra replications may resolve a close contrast,
while design extensions are needed to study unequal arm SDs, q ≠ 1 or non-normal
outcomes.

**Requirements:** R ≥ 4.5, `pkgload`, `MASS`, `parallel`, and metaConvert's own
dependencies. The archived scripts additionally need `MonteCarlo`, which was
archived from CRAN in 2019 and is not installable — another reason the rebuild
does not use it.

---

## Open items before this becomes a paper

**Ordered, with the blocking one first.**

0. **The reporting plan (≤6 display objects) is still unwritten, and it blocks the
   production run.** 40k rows at `nrep = 1000` is already untabulatable; a production
   run without a plan produces the same pile at 10× the cost. Decide the displays
   *first*. The genre standards are nested-loop plots for bias and zip plots for
   coverage.
0b. Regenerate study 03 (stale, see STATE OF PLAY), then diagnose the binary
   `se_ratio > 1` pattern, then build a `pool_sd` study for the ONE unsimulated
   kernel (not two — see THREE THINGS #3; and not "study 08b", an id study 08
   already uses).
0c. The app is **broken**: all 16 of its reads point at `./data_agg/`, which the
   restructure moved to `data/aggregated/`, and it still ranks on
   `abs(bias_ci - 0.95)` at two sites and reads a schema the new studies do not
   produce. Retire it or rebuild against the new CSV after the production run.
0d. `simulations/` is still in `.gitignore:30` — **this work is unversioned**.
   Un-ignore it; keep `^simulations$` in `.Rbuildignore`.


1. **Reporting plan.** Nothing yet specifies the ≤6 display objects. 9,330 legacy
   rows are untabulatable; decide on nested-loop plots / zip plots for coverage
   **before** the production run, or it produces the same unpublishable pile.
2. **Pre-specify** the primary comparison per area and split confirmatory from
   exploratory. The IPD paper's reviewer raised exactly this at ~200× smaller scale.
3. **Declare the COI**: this evaluates the authors' own packages (metaConvert,
   metaumbrella). That is legitimate and interesting, but must be stated.
4. **Verify every citation against the PDF.** The sibling paper's review found a
   fabricated reference; the same referee pool applies here.
5. **Two shipped defaults are in tension with the evidence** and need resolving
   either way: `pre_post_to_smd = "bonett"` (which the IPD paper indicts as the most
   divergent estimator in a realistic evidence base) and `table_2x2_to_cor`
   accepting only `"tetrachoric"` (whose assumption the CAT/CONT split shows is
   consequential, with no argument exposed to the user to act on it).
6. **Doc inconsistencies to fix regardless**:
   - `prop_to_es = "raw"` vs `vignettes/Psychometrics.Rmd` calling `freeman_tukey`
     "recommended".
   - `or_to_cor` defaults to `"bonett"` in `convert_df()` but `"pearson"` in the
     exported `es_from_or_se()`, so the same data converts differently depending on
     the entry point.
   - `unit_type` (verified): `?convert_df` says it *"Must be either 'sd' or
     'value'"*, the default is `"raw_scale"` — neither — and the only use anywhere
     is `ifelse(unit_type == "sd", ...)` (`R/internal_multiple_formulas.R:1259`)
     with **no validation**. So the default happens to behave as `"value"`, and any
     typo silently does too. Either validate the argument or make the default one
     of the two documented values.
