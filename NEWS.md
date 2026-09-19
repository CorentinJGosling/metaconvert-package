# metaConvert 2.0.1

## Formula-review corrections (2026-09-19)

Fixes for the nine confirmed findings of `audit/2026-09-19-review/REPORT.md` and its
numerical-stability item. Pinned by `tests/testthat/test-audit-2026-09-19-fixes.R`,
whose expected values are the review's independent references. Re-run any analysis
that used `pool_sd = TRUE` with `pre_post_to_smd = "morris_dav"`, or `pool_arms()`.

- **Pooled `morris_dav` variance** (`pool_sd = TRUE`): the leading term is now each
  arm's own change variance over its own n, in standardizer units, as the pooled
  Bonett branch already had it since 2026-09-12; the former pooled change variance
  times `(1/n1 + 1/n2)` gave the arms the wrong weights (2.9x the inverse-variance
  weight at n = 20/80 with r = .1/.9; 74.9% coverage of the nominal 95% interval).
  The `d^2` coefficient is now the delta-method term of the actual df-weighted
  standardizer, `sum_j df_j fm_j / (8 m^2 S^4)` (= `(1 + rho^2)/(4m)` at equal SDs),
  instead of an equal-weight expression that was right only for equal arms. The
  default `pool_sd = FALSE` and the other branches are unchanged.
- **`pool_arms(method = "split")`** keeps the shared arm's mean and SD (Cochrane
  Handbook 23.3.4): its standard errors, confidence limits and plot error bars are
  rescaled by `sqrt(n_old / n_new)` (the old SE beside the halved n implied an SD
  of `sqrt(2)` instead of 2, d = 1.155 instead of 1, and 33% too much weight on the
  MD); comparison-level statistics whose formula contains the shared n
  (`student_t`, `anova_f`, p-values, `md_se`, `or_ci_*`, `chisq`, ...) are set to
  NA with a warning, since a t computed on the original n cannot be inverted with
  the divided one; n-free point estimates are kept. The shared arm's 2x2 counts are
  now allocated coherently -- events with floor/remainder, non-events as
  `n - events` -- so every row's cells add to its n (independent remainders gave
  n = 10 with 5 events and 6 non-events, which `convert_df()` then refused).
- **`pool_arms(method = "pool")`** requires every arm's input for each pooled
  statistic: an arm with an unreported event count no longer enters the pooled
  count as zero events (10/20 + NA/80 became 10/100 with an ordinary SE and no
  flag), and an arm without an SD no longer lends the other arm's SD to the full
  pooled n; means, SE-recovered SDs, person-time and plot bars follow the same
  rule. The pooled value is NA and the column is named in the existing warning.
  The Cochrane SD formula uses `(m1 - m2)^2` instead of the expanded form, which
  cancelled at a large common offset (means of 1e9 + 12 vs 1e9 + 14 gave a pooled
  SD of 8.34 instead of 2.22).
- **`es_from_spearman_rho()`** evaluates the Fisher-z derivative `1/(1 - r^2)` at the
  actual converted correlation; clamping r to 0.9999 in that denominator alone
  understated the z SE 9x at r = 0.99999 (84x the weight). Only |r| = 1 exactly has
  no finite SE.
- **V41** applies the estimator's own floor: `-1/(k-1)` to a consistency ICC, and
  `-1/(k - 1 - k/n)` (which needs `n_sample`; only V11's [-1, 1] applies without it)
  to an absolute-agreement ICC(2,1), whose denominator carries `k(MSC - MSE)/n`. A
  valid ICC(2,1) = -0.55 from ten subjects and three raters (psych::ICC agrees) with
  its F interval was deleted as impossible against -0.5.
- **`es_from_rr_se()` / `_ci()` / `_pval()`** recycle a scalar `rr` before the
  row-wise arithmetic (a length-1 reversal flag truncated `ifelse()` to row 1 and the
  later rows received row 1's RD, NNT and limits); **`es_disattenuate()`** recycles a
  scalar `r` beside a vector `n_sample` (the second row's SE and intervals were NA).
- **`reliability_backtransform()`** refuses a regression through the origin
  (`mods = ~ x - 1`): metafor's `int.only` is required, not a coefficient count, since
  `1 - exp(slope)` changes with the moderator's units (0.503 vs 0.068 for one fit).

## Targeted-audit corrections (2026-09-13)

Fixes for the reproducible findings of `audit/2026-09-13-targeted/REPORT.md` (the
never-audited surface: `compare_df()`, `es_formulas()`, the median routes, the
archived-only routes, and the 2026-09-12 code). Pinned by
`tests/testthat/test-audit-2026-09-13-fixes.R`.

- **`es_from_means_sd()` guards its arm SDs.** A negative or non-finite arm SD is
  refused as `NA` (an infinite SD returned d = 0 with an ordinary finite SE, a negative
  one was squared away inside the pooled SD), and a pooled SD of exactly 0 is refused
  as `es_from_means_sd_pooled()` already did: a floor-effect IQR of 0 in both arms
  reached `summary()` from `es_from_med_quarts()` as `es = -Inf`, `se = Inf`. A zero
  SD in one arm only is kept, as metafor keeps it. The same guard makes
  `es_from_med_min_max_quarts()` refuse a transposed q1/q3, whose recreated SD is
  negative, instead of returning a plausible d built on it.
- **The OR routes recycle a length-1 `or`** (`es_from_or_se()`, `es_from_or_ci()`,
  `es_from_or_pval()`, `es_from_or()`, `es_from_logreg_t()`): a scalar `or` beside a
  vector SE / CI / p-value / t-statistic stopped with an internal message naming
  `d_se`. `.recycle_present_args()` in `R/internal_guards.R` is the helper.
- **`es_formulas()`** now resolves every spelling `convert_df()` accepts (`"Glass"`,
  `"hedges-olkin"`, `"BORENSTEIN"`, a capitalised per-row cell) to the applied
  formula, and reports a one-unit spread at the displayed precision whatever its
  binary representation (`0.070` vs `0.071` printed the all-clear).
- **`compare_df()`** refuses an `NA` ordering key (the row was silently dropped from
  both sheets), treats a column that differs in type but not in value as the
  documented agree case instead of raising compareDF's "similar after reordering"
  error, and refuses user columns named `rowname` / `ID_metaConvert` (they were
  overwritten, so a difference in them was invisible).
- **`aggregate_df()` / `pool_arms()`** treat a blank or whitespace-only cluster ID as
  missing: two blank-ID studies (what `read.csv()` gives an empty cell) were merged
  into one cluster and relabelled `"1"`.
- **`convert_df(max_asymmetry = )` is validated** (a single non-negative number): a
  string silently disabled the asymmetric-CI check and `NA` aborted the run with an
  internal error. **`data_extraction_sheet(type_of_measure = )`** refuses a misspelt
  value instead of returning the natural+converted sheet.
- **A6 and the partial-r interval agree at residual df = 1**: the route returns
  `[-1, 1]` there (infinite Fisher SE) and A6 now expects the same width instead of
  flagging the package's own row.
- **`es_formulas()` re-runs under the object's own `split_adjusted`** and reports the
  crude and the adjusted estimate of a comparison on separate rows, told apart by a
  new `scope` column (`"crude"` / `"adjusted"`, or `"all"` for an unsplit object).
  It used to force `split_adjusted = FALSE`, so when a formula made the selected
  crude route unestimable the next route of the combined ordering took over and an
  adjusted ANCOVA estimate was tabulated as the result of a crude `cor_to_smd`
  formula; under `selection_auto = "adjusted"` the crude column's sensitivity was not
  reported at all. `summary(formulas = TRUE)` attaches each scope's `[FORMULA]` note
  to its own flags column (`flags_crude` / `flags_adjusted`, or per row in the long
  format).
- Documentation: `?convert_df`'s automatic hierarchies now list the routes in the
  order the code uses (pre/post means, then paired t/F, then mean change; no
  "Paired SMD value" item; the adjusted routes' position in the paired ordering);
  `?summary.metaConvert` documents all 42 `flag_options`, the flag categories F/G/H,
  the severity tags, and the `es_summary*` / `es_consistency*` / `adjusted_input`
  columns; `?aggregate_df` says what `na.rm` does and does not govern; `?compare_df`
  describes each output's actual return value and the reserved column names; the
  three CI routes whose `max_asymmetry` argument is unused say so.
- Documentation corrected where the code was right: the J-shrink of the pre/post SEs
  is about 8% at n = 10 and 1.5% at n = 50 (not 3% / under 1%); 19 pre/post and paired
  routes read `smd_var` (not 17); the empty-cell RD example gives metafor 0.0486 (not
  0.0490); `morris_drm` matches metafor SMCR only at equal pre/post SDs; `?es_from_2x2`
  now says the RD/NNT use the corrected cells; `?es_from_cohen_d`'s biserial block
  uses `df = N - 2`; `?es_from_or_se`'s Bonett fallback is Digby; `?es_from_omega`
  says HW returns 1 (not NA) at omega = 1; stale comments in `es_from_USER.R` and
  `internal_es_from_d.R` removed. Not changed: the Wan (2014) IQR constant is still
  read at `ceiling((n - 1)/4)` for n not of the form 4Q+1 (the paper is silent, `meta`
  uses the same lookup); see the audit report.

## Final pre-release corrections (2026-09-12)

This patch includes the earlier development fix rounds below. Re-run analyses
made with 2.0.0 or an earlier development build when they use an affected route.

- **Pooled pre/post Bonett uncertainty:** `pool_sd = TRUE` continues to use the
  pooled baseline SD for the effect size. Its numerator variance now adds each
  independent arm's change variance divided by that arm's sample size. It no
  longer substitutes a pooled change variance. The point estimate is unchanged;
  the SE is corrected when arm covariance structures differ. In the audit's
  unequal-arm null example, variance changes from 0.207908 to 0.6625.
- **Mathur correlation-to-SMD conversion:** the SE is continuous at zero
  correlation and retains the requested contrast's scale instead of falling
  back to an unrelated two-group SE.
- **Partial correlations:** confidence intervals are back-transformed from the
  existing Fisher interval, keeping endpoints within [-1, 1].
- **Reliability:** Hakstian-Whalen intervals may end at 1; valid reported CIs
  take precedence over closed-form SEs. Average-measures ICC values below -1
  are validated on their appropriate scale before conversion to single measures.
- **Risk difference direct calls:** scalar arguments recycle across vector
  inputs, so each row gets its own converted effect and uncertainty.
- **Aggregation:** explicitly selected effect/SE columns take precedence;
  weighted moderators omit missing value-weight pairs together; missing group
  IDs are refused with row numbers; invalid SEs cannot cancel covariance;
  correlation matrices must satisfy the relevant covariance constraints.
  `pool_arms()` likewise refuses missing IDs on tagged arms while retaining
  untagged rows independently.
- **V44:** floor and ceiling effects receive the same diagnostic, and its
  closed-form warning follows the requested reliability coefficient's actual
  uncertainty source.
- **Development validation:** bias MCSE uses paired estimation errors;
  dependency tracking includes functions passed to higher-order calls; method
  comparisons use common eligible conditions. Release checks propagate failures,
  discover nested archived tests, and use deterministic ANCOVA boundary fixtures.
- **Local application:** aggregation uses the selected correlation; exported R
  code uses the same arguments and produces the same result.

## Earlier pre-release corrections (2026-09-07)

A pre-release audit of the development tree (2026-09-07: 26 subsystem auditors, every
finding re-run by hand against metafor, esc, compute.es or a hand-coded formula) found
2 blockers and 43 distinct majors. All are fixed in this release, each with a test that
fails on the earlier development tree (`tests/testthat/test-audit-2026-09-07-*.R`). Nothing here
requires a change to your code or your data, but several default-path numbers move:

- **A Hedges' g entered through `user_es_*` with `n_sample` only** (or `n_sample` with
  one arm) was multiplied by Hedges' J a second time: 0.5 came back as 0.4788, and the
  `d` slot held g instead of g / J. The arms are now completed from `n_sample` before
  J is formed, by the same rule `.es_from_d()` applies (`.fill_arms()`). The user `r`/`z`
  branches and `es_from_linreg_*()` back-filled the missing arm as `n_sample / 2` on
  top of a known arm and now use the same rule, so the earlier "every d/g route"
  sentence is true.
- **`cor_to_smd = "viechtbauer"` with `n_sample` alone** (the default, on
  `es_from_pearson_r()`, `es_from_fisher_z()`, `es_from_spearman_rho()`, the
  `es_from_linreg_*()` routes and a `user_es_*` correlation) now inverts the biserial at
  the balanced split `n1i = n2i = n_sample / 2`, the assumption `.es_from_d()` already
  makes for J and the CI df. It used to reach `metafor::transf.rtod()` with no arm
  sizes, whose balanced form lacks the finite-sample factor of the arm-aware one, so the
  same balanced study gave a g 5.4% higher entered as `n_sample = 20` than as
  `n_exp = n_nexp = 10` (11.8% at N = 10, 1% at N = 100). The `es_from_linreg_*()`
  routes had also left supplied arm sizes out of that inversion altogether (the earlier notes
  named `es_from_pearson_r()` only): a partial r at 20/80 came back 6.7% low. Both
  now agree with `es_from_pearson_r()` on the same r and arms.
- **A zero-cell 2x2 table's g and d/g intervals** read the study's real arm sizes for
  Hedges' J and the t critical value. The +0.5 correction adds one participant to each
  arm, and those corrected arms reached `.es_from_d()`, so g carried J(N) where the
  same table entered as an OR with its true arm sizes (`es_from_or_se()`) carried
  J(N − 2): 2.2% apart at N = 10, 0.45% at N = 20. The OR/RR/RD arithmetic still runs
  on the corrected table.
- **A reliability coefficient of exactly 1 on the raw scale** now leaves the pool on
  every route. `es_from_cronbach_alpha(alpha_to_es = "raw")` returned es = 1 with
  se = 0, which Tier-2 flagged `[INVALID] SE is zero` and `metafor::rma()` refuses; it
  returns se = NA, as `es_from_omega()` and `es_from_icc()` did, and V40 explains the
  drop on every scale instead of recommending the raw one. `es_from_omega()` keeps
  es = 1 with se = NA on `hakstian_whalen` as the alpha route does (it dropped it).
- **`pool_arms(method = "pool")`** kept the FIRST arm's comparison-level statistics
  (`student_t`, `md`, `or`, `cohen_d`, `chisq`, `pearson_r`, the `user_es_*` inputs, ...)
  beside the pooled sample sizes, so a pooled study returned g = 0.951 where its composite
  arm implies 1.292, and raised a false `[DISCORDANT]` against itself. Those statistics
  are now set to NA (and listed in the existing "cannot be pooled" warning); the overall
  `n_cases` / `n_controls` margins are recomputed from the pooled cells; a study reporting
  means and standard ERRORS (no SDs) is recovered (SD = SE sqrt(n), Cochrane-pooled)
  instead of dropped; and `method = "split"` now divides the shared arm's person-time
  with its counts, which used to double every incidence rate ratio.
- **Risk ratio to odds ratio** (`rr_to_or = "metaumbrella"`, the default): the returned
  OR standard error was the selected table's Woolf SE, so a reported `logrr_se` of 0.05
  and one of 0.10 gave the same OR SE (weight understated up to 4.8x). It is now the
  reported SE rescaled by the table's Woolf / Katz ratio (the mirror of the earlier OR-to-RR
  fix), and with all four margins the table is solved exactly without the reported
  variance. **`es_from_or()`** likewise uses the exact Woolf SE of the identified table
  when `n_exp` / `n_nexp` are supplied (the enumeration average was 1.08-1.61x too
  wide there), which also removes the false low-CI-overlap flag every `or + or_pval` row
  carried. `or_to_rr = "metaumbrella_cases"` accepts `n_nexp` as closing the margins,
  and any three margins determine the fourth on the OR routes.
- **User-entered `logor` / `logrr` / `logirr` / `loghr` with a CI containing a
  non-positive bound** lost its SE (the earlier natural-scale guard matched the log-scale
  types); the SE is back. A **user NNT interval** is now read on the risk-difference
  scale (NNT 10 [6, 30] gives se 3.40, not 6.12, and a CI-only entry returns 10, not 18).
  An **unrecognised or blank `user_es_original_measure_*` under `measure = "or"/"rr"/
  "irr"/"hr"`** is refused with a warning instead of being copied unconverted into the
  log column (2.5 used to come back as OR = 12.18).
- **`measure = "nnt"`** selects the first route carrying BOTH an estimate and a
  standard error before falling back to an SE-less one, so an OR with a CI or p-value
  and an RR with an SE now carry `nnt_se`.
- **`icc_type`**: psych::ICC()'s six row labels and the Shrout-Fleiss / McGraw-Wong codes
  (`ICC(1)`, `ICC(A,1)`, `ICC(C,k)`, ...) are mapped; a label the package cannot read
  is flagged `[UNUSUAL]` (V49) instead of being silently read as single-measures
  agreement (an `Average_random_raters` ICC(2,k) was pooled un-stepped).

## Crashes removed

- One row with `n_exp > n_sample` (any measure, no phi or chi-square in the data) or,
  under `correct_inputs = FALSE`, a negative count aborted the whole `convert_df()` run
  inside `metafor::conv.2x2()`. The phi / chi-square routes now blank impossible margins
  per row and the call is wrapped; the part-total check gains the `n_exp` / `n_sample`
  and `n_nexp` / `n_sample` pairs. A phi (or chi-square) its margins cannot attain is NA
  and flagged `[INVALID]` (V48) instead of being converted as a Pearson r under a
  message claiming the margins were missing.
- A `NaN` cell aborted the run as a "non-numeric character"; it is now missing. `+Inf`
  is no longer silently blanked: it is flagged `[INVALID] Non-finite input` (V51), and
  the infinity spellings are no longer applied to label columns (a `study_id` of "inf"
  survives).
- `compare_df()` errored when the two sheets agreed; it returns an empty result with
  a message. A repeated token in `hierarchy` crashed `summary()`; a typo in it was
  silently ignored (a different route selected) and now errors.
- `reverse_*` / `discard` columns coded 1/0 or yes/no were read as all-FALSE; they are
  honoured, and an unreadable value warns.

## Diagnostics that fired on correct data

Round 2 (2026-09-08), from re-running the audit's minor findings on the fixed tree:

- **F1 on ANCOVA-adjusted rows**: Cooper eq. 12.26 shrinks every adjusted SE by
  `sqrt(1 − R²)`, so the floor shrinks with it; a flat floor fired on correct adjusted
  d/g from `cov_outcome_r = 0.97` and on z from 0.955.
- **V47 on an agreement ICC** keeps only the assumption-free bound `1 − ICC`: the
  `(n, k)` ceiling is built on the one-way closed form V31 documents as
  anti-conservative, so a correct study-reported ICC(2,1) SE (or an exact F interval)
  was called a scale error. Consistency ICCs, alpha and omega keep both tiers, and a
  reported interval is now read through the same gate as a reported SE (half-width /
  1.96, consulted only where no SE column is given), so the verdict no longer depends
  on which column was filled.
- **A recurrent-event IRR row** (events exceeding participants, `time_*` present) is
  no longer voided by the `n_cases_* > n_*` part-total check: with 300 events in 100
  persons the only two columns `es_from_cases_time()` needs were set to missing on the
  default path.
- Two Tier-1 checks added: **V52** `[INVALID]` on `n_exp`, `n_nexp` or `n_sample`
  equal to 0 (an arm with no participants used to reach `es_from_2x2_sum()` as a 0/0
  arm and return a null effect with a finite SE and no flag at all); **V53**
  `[INVALID]` on `n_cov_ancova >= n_exp + n_nexp − 2` on a row carrying adjusted input
  (the adjusted estimate was NA with nothing said).
- Guidance for `means_plot` / `ancova_means_plot` names one error-bar column per arm
  (`plot_mean_sd_up_exp`, standing for any bar type); it named only the two means, so
  following it exactly still gave es = NA.

- A6 takes its t df from the arm sizes the CI was built on, not from `n_sample`, and
  accepts the routes' smallest n (n_exp = 2, N = 4, an arm of 2 in the md band).
- `format_adjusted = "long"` (and `main_es = FALSE` with `split_adjusted = TRUE`) ran
  every cross-row check on one pool mixing crude and adjusted estimates (Category H
  fired on 100% of rows); the checks are now scoped by estimation scope.
- `flag_options$outlier_min_deviation` (numeric) and every infinite threshold
  (`direction_conflict_lone_pct = Inf`) were rejected by the validator and dropped.
- D2 keeps one normalisation scale per pool (solved-table rows and sqrt(N)-fallback rows
  were mixed, flagging exact data on the SAFE validation pool 40866729) and normalises
  `r` by its true SE `(1 - r^2)/sqrt(n - 1)`. E1/E3 no longer judge `md`, `mdw` and
  `nnt` against SD-unit thresholds; E2/E2b are skipped when the min and max routes give
  the same point estimate (their intervals are concentric and the Jaccard ratio was the
  SE ratio); the CI overlap is computed on the log scale for the ratio measures and is
  unknown, not zero, on an infinite bound; the E2b percentage prints at 2 dp.
- V44's arithmetic range check runs whatever the SE source. `pt_bis_r`, `or`, `rr` and
  their CI bounds, and the alpha / omega CI bounds are range-checked by V11. `n_items <
  2`, `n_measurements < 2` and `n_sample` below the closed form's minimum on a
  reliability row are named (V50) instead of leaving the pool in silence.

## Direct calls

Round 2 (2026-09-08):

- `es_from_2x2()` refuses an arm with zero participants (both cells 0) instead of
  correcting it to 0.5/0.5 and returning a null effect.
- `es_from_linreg_t()` and the three `linreg_b` routes hand supplied arm sizes to the
  viechtbauer inversion as `es_from_pearson_r()` does (a partial r at 20/80 came back
  6.7% low); see "Results change" for the `n_sample`-only rule that goes with it.
- `es_from_plot_means()` / `es_from_plot_ancova_means()` resolve the error bar per
  ARM (SD bar, else SE bar, else CI bar), so a figure with SD whiskers on one arm and
  SE whiskers on the other is usable; it returned NA. Same-type rows are unchanged.
- `es_from_cronbach_alpha()` / `es_from_omega()` refuse a CI bound above 1 (below 0 for
  omega) as `es_from_icc()` does; it was read as the SE and handed back, and B7b then
  blamed the package's own Wald interval for it.
- `es_from_cases_time()` returns NA on a non-positive person-time, a negative count or
  a non-positive baseline rate (it returned Inf, NaN and a stray base-R warning).
- A negative covariate count (`n_cov_ancova`, `n_covariates`) is refused on every
  ANCOVA and regression route; it silently ADDED degrees of freedom. (On
  `es_from_ancova_means_sd()` / `es_from_ancova_means_se()`, whose estimate and SE do
  not depend on the count, the row is kept with a normal-quantile interval; the other
  eleven ANCOVA routes return `NA`. `convert_df()` flags it `[INVALID]` either way.)
- The guard sweep in `tests/testthat/test-input-guards.R` now corrupts the twelve
  dispersion / interval arguments it never reached (`sd_dv`, `sd_iv` on the mathur
  branch, the reliability SEs and intervals, the variability routes).

- A length-1 per-row argument is recycled on every route (`.recycle_rows()`): the
  means / medians / plot / proportion family (a scalar n blanked d/g from row 2 on), the
  two-group pre/post and paired routes (a scalar first argument collapsed every row onto
  row 1), `es_from_paired_t_single_group()` (a scalar reverse flag), the user routes and
  `es_from_cases_time()` (a scalar `baseline_rate`). An incompatible length errors.
- The Glass standardisers (`smd_denom = "glass"` / `"glass_robust"`) neutralise a
  negative control SD/SE or a transposed control CI instead of sign-flipping d, g, r, z
  and logOR; `cor_to_smd = "mathur"` does the same for `sd_iv`; `es_from_pt_bis_r()`
  refuses |r| >= 1. The guard sweep in `test-input-guards.R` now covers the Glass rows.

## Minor findings of the same audit, fixed here

- Tier-1: `ancova_f`, `paired_f_exp/nexp`, `n_response_categories`, `n_covariates` and
  `n_cov_ancova` are sign-checked; an absent point estimate no longer shrinks the
  rounding pad of the CI checks; V22 names a supplied out-of-range `cov_outcome_r`
  instead of calling it missing; V36-V39, V44 and V45 are scoped to the measure
  analysed (a COSMIN sheet run for the ICC no longer collects alpha/omega advice); the
  V45 and average-measures messages carry a quoted column and stay in the crude
  scope; a user NNT interval is checked for asymmetry on the risk-difference scale.
- Tier-2: E4 honours `enable_cross_row`; D2b words its message from the normalised
  ratio it decided on; B6b is `[UNUSUAL]` like B7b/B8b; the omega raw-scale CI escape
  has its own flag (B9b); F3 applies to `loghr` only (recurrent-event IRRs legitimately
  sit below the person-count floor); the F2 d/g ceiling is 2.5x the achievable SE when
  both arm sizes are known (an SD entered as the SE at 20/20 is now caught) and
  `max(0.6, 8/sqrt(N))` otherwise, unchanged for binary-derived d; Category H and the SD
  outlier no longer fire in a scope that holds no estimate; V46 explains a closed-form
  omega row missing `n_sample`/`n_items`.
- Routes: `md_se` / `mdw_se` refuse an impossible pre-post correlation like the SMD
  half of the row; the variability routes honour the interval and dispersion guards;
  `.positive_or_na()` requires finiteness (an infinite SD gave d = 0 with a finite
  SE); a d from an OR with no sample size gets a normal-quantile interval; a negative
  chi-square is refused on a direct call; a blank `user_es_original_measure_*` with
  es + CI keeps its SE; `or_to_rr = "dipietrantonj"` uses a supplied case margin to
  choose between candidate tables; an omitted `n_cov_ancova` on an adjusted row is
  read as q = 0 (and said so) instead of NA-ing the adjusted df.
- `aggregate_df()` returns the documented columns when no `agg_fact` value repeats, and
  a time cluster with a bad SE or a singular covariance matrix is dropped or returned
  as NA instead of aborting the call. The `smd_denom` note obeys `verbose`.

## Other

- `es_formulas()` evaluates `yates_chisq`, `pool_sd` and `unit_type`, which move the
  point estimate (up to 19%, 24% and the scale) and were absent from its all-clear.
- `data_extraction_sheet()`: 12 columns of the baseline-means and ANCOVA-means blocks
  carried a neighbour's description (the two vectors were zipped in different orders);
  the `irr` sheet now offers `n_cases_exp` / `n_cases_nexp`, without which it could not
  produce an IRR; the natural `dw`/`gw`/`mdw` sheet carries the endpoint means.
- `summary()`'s `measure*` column is documented as it behaves: the requested measure,
  except on `user_input_*` rows where it is the measure the value was entered as.

## Results change: re-run analyses produced with 2.0.0

This release fixes conversion formulas, so a dataset re-run under 2.0.1 can return
different effect sizes, different standard errors, or a different estimation route than
it did under 2.0.0. **If you have results from 2.0.0 that are not yet published, re-run
them.** Nothing here requires a change to your code or your data.

What moves, and roughly by how much:

- **Risk ratio from an odds ratio** (`or_to_rr = "metaumbrella_cases"`/`"_exp"`, the
  default): the reported log-OR standard error was ignored whenever all four margins were
  known, so the RR carried the precision of the reconstructed table instead of the
  study's own. A reported SE of 0.05 and one of 1.5 returned the same RR standard error.
  It is now delta-propagated. Non-significant odds ratios could previously be returned as
  significant risk ratios.
- **Odds ratio route ranking**: an OR reported with a p-value now uses the p-value
  (an exact standard error) rather than one imputed from the margins, which was about
  2.2x too wide.
- **Adjusted SMD route ranking**: an adjusted mean difference with its residual SD now
  outranks adjusted means with standard errors, which attenuate (measured ratio 0.94).
- **Correlations from a 2x2 table with a zero cell**: the +0.5 continuity correction is no
  longer applied to the tetrachoric route, which is documented as OR/RR only. Such a row
  now matches `metafor`'s boundary estimate and its large variance instead of an interior
  estimate whose standard error was 17x to 27,000x too small.
- **Fisher's z from a large standardised mean difference** (`smd_to_cor = "viechtbauer"`,
  the default): above roughly |d| = 2.6 the biserial correlation leaves [-1, 1] and z used
  to saturate at a constant that depends only on the group-size split, so two unrelated
  studies could report the same value. Such rows now return a Fisher's z of `NA` (the correlation itself is kept and flagged `[INVALID]` at `measure = "r"`) with a message naming
  `smd_to_cor = "lipsey_cooper"`, which is bounded and keeps every study.
- **`cor_to_smd = "mathur"`**: the documented default `unit_type = "raw_scale"` was never
  applied, so omitting the argument silently returned NA effect sizes. Seven entry points.
- **Correlations and z from phi or chi-square when `mvtnorm` is absent**: d and g were
  overwritten with values from the phi fallback even though they had been computed
  correctly, and the message named a false cause. d moved by up to 44%.
- **Pre-post `morris_dz`**: returned NA when `|r_pre_post| >= 1` although d_z does not
  depend on r. `es_from_mean_change_sd()` with r = 1 now also returns a finite d_z.
- **Per-row `pre_post_to_smd`**: the column was ignored by the mean-change and paired t/F
  routes, which silently used a different standardiser.
- **Standard errors and confidence bounds** are now `NA` rather than a wrong finite number
  in several degenerate cases: a negative `sd_dv` in the standardised-regression route, a
  non-positive `or`/`rr`, `baseline_risk = 0`, an impossible 2x2 cell derived from
  proportions, and a risk-difference confidence limit of exactly 0 (which returned Inf).
  (On a direct call with a non-positive `or`/`rr` the estimate is `NA` and the SE
  argument is echoed back unchanged; through `convert_df()` both are `NA`.)
- **Risk-ratio standard error converted from an odds ratio** (`or_to_rr =
  "metaumbrella_cases"`/`"_exp"`, the default): the reported log-OR standard error was
  carried onto the log RR by differentiating through the table reconstruction with all
  four margins held *fixed*. That is the conditional standard error, and the case margin
  is an observed statistic rather than a design constant -- unlike for the odds ratio, it
  is not ancillary for the risk ratio, so conditioning on it discards real variability.
  The multiplier is now the ratio of the two *marginal* standard errors at the
  reconstructed table (Katz over Woolf), which is the product-binomial model
  `es_from_2x2()`, `metafor::escalc(measure = "RR")` and the Cochrane Handbook all use.
  On a 90/10 versus 60/40 table the old form returned 0.0711 against 0.0882: a 1.54x
  inflation of the study's inverse-variance weight, and the same study disagreeing with
  itself when entered as a 2x2 table instead. The two forms agree to within a fraction of
  a percent at ordinary 2-25% event rates and separate as events become common.
- **Hedges' g standard error from an odds ratio reported with one standard error**:
  `es_from_or_se()`/`es_from_or_ci()` pass a single standard error for a whole vector of
  d, and the variance selection is an `ifelse()`, which returns a result the length of
  its *test*. `g_se` was silently `NA` for every row after the first.
- **Cronbach's alpha and McDonald's omega with a self-contradictory interval**: a
  confidence interval that does not bracket its own point estimate no longer yields a
  standard error. `es_from_icc()` already refused it, so the same input previously
  produced a standard error from two routes and `NA` from the third.
- **A ratio effect size entered through `user_es_*` with a non-positive confidence
  bound**: `log(0)` is not finite, so no log-scale standard error exists -- but the
  natural-scale half-width was being exported in its place, and nothing downstream told
  the two apart. `or = 2` with a CI of `[0, 4.5]` was returned as `se = 1.148` with a CI
  of `[0.211, 18.98]`, and no quality flag fired on it. The standard error is now `NA`,
  leaving the row visible and unpooled.
- **Within-group `gw` through `user_es_*` with a sample size supplied and `df <= 1`**:
  Hedges' J is undefined there and the route warns that the row yields `NA`; it was
  returning an *uncorrected* `gw` instead.
- **Person-time risk difference and NNT at `baseline_rate = 0`**: the derived standard
  error collapses to exactly 0 -- an infinite inverse-variance weight. Both are now `NA`.
  A genuinely null rate difference with a usable standard error is unaffected.
- **`r_pre_post` rejected by input validation** is re-filled with the value passed to
  `convert_df()` rather than falling through to each route's own default of 0.8, and is
  treated as defaulted by the V6 note and the r-sensitivity annotations. Measured on one
  row: `g = 0.0727` under the route default against `0.2887` for the requested `r = 0.3`.
- **`or_pval` of exactly 1** joins 0 as unusable: `qnorm(1/2)` is 0, so the recovered
  standard error is infinite and the interval unbounded.
- **A correlation entered through `user_es_*` with a confidence interval**: the
  precision is now read on the Fisher-z scale, not the r scale. A correlation CI is
  almost always `tanh(z +/- 1.96/sqrt(n - 3))` -- asymmetric on the r scale -- and taking
  its r-scale half-width as the SE and delta-mapping that to z did not return
  `1/sqrt(n - 3)`: at n = 30 the Fisher's z standard error came out 0.966x (r = .3) to
  1.067x (r = .9) of the correct value, inverse-variance weights 7% too large to 12%
  too small, and the z interval was shifted. Transforming the bounds first reproduces
  `1/sqrt(n - 3)` exactly; the r-scale SE is its delta-method image, and a CI-only
  point estimate is the centre on the z scale rather than the arithmetic midpoint of
  the r bounds. A user-supplied SE is untouched.
- **Incidence rate ratio with zero events in either arm**: `es_from_cases_time()`
  returned `logirr = -Inf` (or `+Inf`) with `se = Inf`, so the row reached `summary()`
  as an estimate of 0 with an infinite standard error and was lost. Both counts now
  receive +0.5 when either is zero, the `metafor::escalc(measure = "IRR")` default and
  the rate analogue of the correction the 2x2 route already applies: 0 versus 14 events
  over equal person-time now returns `-3.367 (se 1.438)`, matching metafor. The rate
  difference and the person-time NNT use the same corrected counts, matching
  `metafor::escalc(measure = "IRD")`: on the raw counts a zero arm contributed exactly
  0 to the Poisson variance (the single-zero SE was 3.4% small) and a double-zero table
  was dropped where the corrected 2x2 risk difference keeps it.
- **`es_from_pearson_r()` / `es_from_fisher_z()` / `es_from_spearman_rho()` with arm
  sizes**: under `cor_to_smd = "viechtbauer"` (the default) the r -> d map inverted the
  biserial correlation at a 50/50 split even when `n_exp` and `n_nexp` were supplied
  (they reached only the standard error and Hedges' J). A d of 0.5 converted to r at
  20/80 and back came out 0.467 (-6.6%), and 0.421 (-15.9%) at 10/90. Supplied arm sizes
  are now handed to `metafor::transf.rtod()`, whose inversion is then exact; rows with
  `n_sample` alone are unchanged. The same applies to a `user_es_*` correlation.
- **`n_sample` together with one arm size**: the other arm is `n_sample - n_exp`, and
  was back-filled as `n_sample / 2` instead, so the arms did not sum to `n_sample` and
  the error df was wrong. `n_sample = 100, n_exp = 20` was inverted at 50/50 with
  df = 78 rather than at 20/80 with df = 98: d was 7% low at that split (2% at 30/70),
  and the same design entered as `n_exp = 20, n_nexp = 80` gave a different answer.
  Affects `es_from_pearson_r()` / `es_from_fisher_z()` / `es_from_spearman_rho()`, the
  `user_es_*` correlation branch, and every d/g route that receives `n_sample` with a
  single arm. Rows with `n_sample` alone, or with both arms, are unchanged.
- **`compute_sem()` scale guard was blind on large samples.** The only gate was
  `icc_se > 1 - rho`; a Bonett-scale SE (of `ln(1 - rho)`, what `es_from_icc()`,
  `es_from_cronbach_alpha()` and `es_from_omega()` return by default) shrinks like
  `1/sqrt(n)` while `1 - rho` does not, so at `rho = 0.94` it dropped below the gate
  from about n = 1200 and the SEM standard error came out 17.8x too large with no
  warning. When `n_sample` is known the gate is now `3 (1 - rho)/sqrt(n - 2)`, the
  ceiling of a raw-scale SE from that sample (`se_raw <= 2 (1 - rho)/sqrt(n - 2)` for
  alpha and for a k-measurement ICC alike), which the Bonett SE exceeds for any
  `rho > 0.53`. New `icc_se_scale = "bonett"` converts such an SE instead of guessing.
- **`compute_sem(reliability = , reliability_se = )`** are aliases of `icc` / `icc_se`:
  `SEM = SD sqrt(1 - rho)` holds for alpha and omega too. Its documentation now says
  which k an alpha needs: `n_measurements = n_items`, since `SD^2 (1 - alpha) = k MSE`
  with `(n - 1)(k - 1)` residual df; the default 2 (test-retest) leaves the SEM SE
  `sqrt(k - 1)` times too large on an alpha, 6.8x for a 47-item scale. It also says
  not to pass `icc_se` when alpha and SD come from the same table (that is the
  same-sample regime; the delta method overstated the SE by 42% on a real row).
- **`compute_sdc(level = )`**: the SDC's own confidence level (default 0.95). `0.90`
  gives the MDC90 and `2 * pnorm(1) - 1` the MDC67 (`sqrt(2) SEM`), both previously
  unreachable. The SE and the rescaled interval carry the same multiplier; the 95%
  Wald fallback on the SDC estimate is unchanged.
- **`es_from_cronbach_alpha()` and `es_from_omega()` hand a reported interval back at
  its own bounds** and report `alpha_se_source` / `omega_se_source`, exactly as
  `es_from_icc()` now does: the symmetric rebuild (`0.74-0.92` returned as
  `0.76-0.94`) had been fixed on the ICC route only.
- **A reported reliability SE above its raw-scale ceiling is flagged** (new
  `[UNUSUAL]` flag V47, data preserved). `cronbach_alpha_se`, `omega_se` and `icc_se`
  are read on the natural scale and were only sign-checked, so an SE of 0.20 at
  alpha = 0.90, n = 500 -- 30x the closed form, larger than `1 - alpha`, the
  signature of a Bonett-scale SE, a CI half-width or a variance in the SE column --
  went through with an empty flag string and a 900x-deflated weight. The gate is the
  one `compute_sem()` uses: `1 - rho`, or `3 (1 - rho)/sqrt(n - 2)` when `n_sample`
  is known.
- **Near-perfect omega** (new flag C9, threshold `omega_max = 0.99`): the third
  reliability measure had no magnitude check at all; alpha = 0.995 was flagged,
  omega = 0.995 was not.
- **A bare omega no longer leaves the pool silently** (new `[INFO]` flag V46). Under
  the default `omega_se_source = "reported"` an omega with neither `omega_se` nor a
  CI keeps its estimate and is dropped by `summary()` with no weight; that convention
  stands, but the row now carries a flag naming both ways out (report the SE/CI, or
  `omega_se_source = "closed_form"`), and the `guidance` text names the second one
  too. Measured on a real reliability-generalisation sheet: 28 of 285 rows were
  leaving this way with nothing said.
- **`es_from_icc()` hands a reported interval back at its own bounds** (mapped onto
  the analysis scale; on the Bonett scale they swap). It used to collapse the CI to
  one SE and rebuild a symmetric interval, so `0.85 (0.74-0.92)` came back as
  `0.76-0.94`. The width, hence the SE and the weight, is unchanged. A new
  `icc_se_source` column names the regime that set the SE (`reported_se`,
  `reported_ci`, `closed_form`), which `info_used = "icc"` did not reveal.
- **Pre/post and paired standard errors now follow `smd_var` on every branch.** The
  `morris_drm` branch of the single-group kernel (the default for mean-change and paired
  t/F data) applied Hedges' J-squared to its whole variance (Borenstein) while the
  `morris_dz`, `bonett` and `morris_dav` branches used metafor's form, so at
  `r_pre_post = 0.5` the two raw-score branches returned the same estimate with standard
  errors differing by 19% at n = 5 and 3% at n = 25, and the documented identity
  `Var(d_rm) = 2(1 - r) Var(d_z)` did not hold. All four branches, single-group, two-group
  and pooled, and all 19 pre/post and paired routes now read `smd_var`, as the two-group
  routes already did: under the default `"borenstein"` every branch is
  `J^2 (L + d^2 C)`, so the `morris_dz`/`bonett`/`morris_dav` standard errors shrink by J
  (about 8% at n = 10, 1.5% at n = 50); under `"hedges_olkin"` `morris_dz`, `bonett` and
  `morris_dav` are bit-exact with `metafor::escalc(measure = "SMCC"/"SMCRH"/"SMCRPH")`, and
  `morris_drm` equals `"SMCR"` when the pre and post SDs are equal.
- **Confidence intervals of correlations** are the back-transformed Fisher-z interval
  on every route (`tanh(z +/- 1.96 z_se)`, the construction of `cor.test()`, metafor
  and CMA). `es_from_pearson_r()`, `es_from_fisher_z()`, `es_from_spearman_rho()`, a
  `user_es_*` correlation and the `smd_to_cor = "lipsey_cooper"` branch returned
  `r +/- t se` on the r scale, which leaves [-1, 1] at small n: `r = -0.226, n = 5`
  gave `[-1.74, 1.28]`, `r = 0.85, n = 8` gave `[0.59, 1.11]`. The other correlation
  routes already back-transformed. The `[INFO]` "interval escapes the parameter
  space" flag now fires on a user-supplied interval (handed back as entered) and on
  the default `smd_to_cor = "viechtbauer"` branch, whose inverse `tanh(z/a)/a` is
  bounded by `1/a` (1.12 at a 50/50 split), not by 1: it escapes above roughly
  d = 2 at n = 20 and on four rows of `df.haza` at `measure = "r"`. Its message no
  longer calls that construction a symmetric Wald interval, and names
  `smd_to_cor = "lipsey_cooper"` as the bounded alternative.
- **Odds ratio to risk ratio: the reconstructed 2x2 table is no longer rounded to whole
  counts unconditionally.** A reported OR of 2.00 on margins 40/60 and 30/70 admits no
  integer table; rounding replaced it with 16/24/14/46, whose odds ratio is 2.19, and
  the risk ratio inherited the error (log RR 0.539 against 0.477). A whole-count table
  is now taken only when its odds ratio rounds back to the reported one at the reported
  precision -- so a table printed to 2 or 3 decimals is still recovered exactly (97% and
  100% of the time), a continuity-corrected table still comes back with its
  half-integer cells, and an adjusted or otherwise non-integer OR keeps the exact root.
- **Risk difference from a 2x2 table with an empty cell** takes the same +0.5 correction
  as the odds ratio and the risk ratio, matching `metafor::escalc(measure = "RD")`
  (`add = 1/2, to = "only0"`). On the raw counts the empty arm contributed exactly 0 to
  the variance (`0/59` vs `8/48` returned se 0.0468 against metafor's 0.0486), and a
  double-zero table returned `NA` where metafor returns a finite estimate. Tables
  without an empty cell are unchanged.
- **Degenerate p-values on every p-value route**, not only `or_pval`: `p <= 0` (the
  numeric transcription of "p < .001") inverted to an infinite statistic -- `d = Inf`
  with `se = Inf` on the t/F/point-biserial/paired-t/chi-square routes -- and `p >= 1`
  to an infinite standard error on the `rr`, `rd`, `md`, `ancova_md`, `mean_change`
  and `linreg_b` routes. Both now return `NA`. A `p` of exactly 1 is kept where it is
  the ordinary boundary `t = 0` / `chi-square = 0` (a null estimate with a finite
  standard error), but `p > 1` is refused everywhere: on the statistic-inverting
  routes `qt(p/2, df, lower.tail = FALSE)` is negative above 1, so `p = 1.5` came back
  as a sign-flipped effect size with an ordinary standard error (`d = -0.175`,
  `se = 0.259` at n = 30/30), which `convert_df(correct_inputs = FALSE)` flagged
  `[INVALID]` and pooled regardless. The guard lives in the routes, so direct callers
  get the same behaviour as `convert_df()`.

Diagnostic checks that now behave differently (metaDETECT):

- A6 (CI width versus standard error) now runs for `or`/`rr`/`irr`/`hr`, so new flags will
  appear where none did; it no longer false-fires on package-computed correlations.
- B3/B5/B6 no longer fire on person-time NNT rows; B5 uses the correct harm-side bound,
  and no longer fires on an NNT that exactly attains its floor (a zero-event exposed
  arm is 100% elimination, `NNT = 1/BR` to the ulp; `summary()` carried it two ulp
  below, and on any non-dyadic rate the bare `<` stamped the boundary `[INVALID]`).
- D1 gained minimum-deviation floors for `dw`/`gw`/`rp`/`zp`; D2's risk-ratio
  normalisation and D3's spread scale were re-derived; V29's ceiling is now sample-size
  aware.
- V26 stands down where the supplied `r_pre_post_exp`/`r_pre_post_nexp` (or the
  `r_pre_post` argument) explains the reported interval; an interval that matches the
  independent-groups SE still fires. Its previous claim to need no assumed
  pre-post correlation was incorrect and is retracted: it false-fires on correctly
  computed paired intervals when that correlation is below roughly 0.15 to 0.35.
- E1's dispersion statistic for the exponentiated ratio measures is computed exactly on
  the log scale instead of through a natural-to-log approximation. The approximation is
  attained at a different element from the exact statistic in about a fifth of rows, so
  no scalar divisor repairs it; it flipped roughly 11% of E1 decisions.
- V29 reports the sample-size-inflated ratios as `[INVALID]` "arithmetically impossible"
  rather than `[UNUSUAL]` "implausible" when they fall outside the assumption-free
  bounds -- a strictly stronger statement about the same rows.
- `flag_group` and `enable_cross_row` now reach the Tier-1 cross-row checks (V35-V43) as
  well as the Tier-2 ones. Passing either to `summary()` alone therefore retunes only
  half of them, and `summary()` now says so.
- Invalid `flag_options` values fall back to the documented default. A character
  threshold previously made every comparison against it `NA`, silently disabling the
  check the user was trying to tighten, while `NA`, `NULL` or a longer vector aborted the
  run inside a comparison naming neither the option nor the value.
- The six per-arm direction columns of the paired t and F routes
  (`reverse_paired_t_pval_exp`, `reverse_paired_f_exp` and their siblings) are registered
  inputs and reachable from `convert_df()`. Those routes' own documentation named them as
  the remedy for two arms moving in opposite directions, but they could previously be
  reached only by calling the route directly.
- New input column `alpha_type`, recording whether a reported Cronbach's alpha is the
  raw (covariance-matrix) or standardised (correlation-matrix) coefficient, with a new
  `[INFO]` flag (V45) when a pool mixes the two. They are different coefficients, equal
  only when the item variances are, and `alpha_type` enters neither the estimate nor the
  (n, k) standard error -- so nothing numeric could reveal the mix. Accepts `"raw"` /
  `"std.alpha"` and similar as synonyms for `"covariance"` / `"correlation"`; the stored
  values name the computation because `alpha_to_es = "raw"` already means the
  untransformed Bonett scale, an unrelated sense of the same word. Provenance only: it
  changes no existing result, and a blank is not treated as a level.
- New opt-in cross-row check `se_outlier_missing_n` (D2c), off by default. The
  sample-size-normalised SE-outlier checks drop a row that reports a standard error but
  no sample size, silently -- nothing separated "checked and found fine" from "never
  checked", and no threshold reached such a row. When enabled, a dropped row whose raw
  standard error is more than `se_missing_n_ratio`-fold (default 5) tighter than the
  pool median is flagged. Confined to rows the normalised checks could not see, so it
  can add a flag but never change one they raised.
- `es_guidance` no longer names columns that cannot produce an estimate: `es_from_or()`
  reconstructs from the case margin rather than the arm sizes, an NNT or risk difference
  from a ratio also needs `baseline_risk`, and `dw`/`gw`/`mdw`/`prop`/`alpha`/`omega`/
  `icc` have no adjusted scope at all.

- Added the `flag_group` option to group across multiple rows the checks
performed by metaDETECT
- Added and refined metaDETECT quality flags for reliability pools, mixed transforms, and 2x2 table margins
- Added `es_formulas()` to evaluate impact of choice of formula on effect size estimates 
- Improved speed performance of the convert_df() 
- Improved the reliability paths (alpha/ICC) 
- Corrected formulas and conversion explanations in the documentation
- `compare_df()` validates its `output` argument, and refuses a non-unique
  `ordering_columns` key rather than silently dropping the duplicated rows behind a
  base-R replacement warning.
- `summary()` resets row names, so the positions cited in flag messages ("row 52") match
  the rows as printed.
- Documentation corrections where the text described code the package no longer runs --
  chiefly the scope of the +0.5 continuity correction in `es_from_2x2()`, the risk-ratio
  standard error in `es_from_or_se()`, and the magnitude of the bias the paired t/F
  routes carry when the two arms move in opposite directions (biased *by* `2|d_nexp|` is
  not the same as *halved*: the estimate collapses to exactly zero when the two arms'
  magnitudes are equal).

# metaConvert 2.0.0
- Implemented the metaDETECT framework of automated checks
- Added new effect size measures
- Added psychometric and regression effect size conversions
- Added a guidance system in summary() ('guidance' argument) that indicates which columns are missing when an effect size cannot be estimated
- A few other improvements in various functions

# metaConvert 1.1.0
- Added single-group pre/post converters and the within-group measures dw, gw and mdw
- Added the `pool_sd` argument to the two-group pre/post converters (SD pooled across arms)
- Improved the handling of paired/pre-post designs

# metaConvert 1.0.3
- Updated the citation
- Improved the checkings for the 95% CI asymmetry

# metaConvert 1.0.2
- Fixed a bug for the online app
- Updated the vignette
- Corrected typos in the documentation

# metaConvert 1.0.1
- Added an 'auto' argument in the hierarchy of convert_df()
- Improved the way Chi-sq and Phi are converted to other measures
- Improved the compareDF function to handle different rows ordering
- Improved the aggregate_df() function to handle different time-points
- Corrected typos in the documentation

# metaConvert 1.0.0
- First version released on CRAN
