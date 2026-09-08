# metaConvert pre-release audit — findings (2026-09-07)

Branch dev/2.1.0, working tree including the uncommitted psychometric changes.

**Method.** 26 of 41 planned subsystem auditors ran (the rest were cut by usage limits; see 'Coverage of this audit'). Every blocker and major finding, and every minor one from the first ten auditors, was then re-run by hand on the current tree from the auditor's reproduction script and checked against the documented conventions in NEWS.md and CLAUDE.md. That is one verification pass, not the three-lens adversarial pass originally planned; doc findings were not re-verified. Ten findings were filed independently by two or three auditors; each is kept in place, marked as a duplicate, and counted once in the distinct totals. Five majors from the last wave carry their own auditor's reproduction only and say so.

## Bottom line

- **Not ready to ship as is.** 2 blockers and 43 distinct majors. Blocker 1: a Hedges' g entered through `user_es_crude` with only `n_sample` is multiplied by Hedges' J a second time (0.5 comes back as 0.4788). Blocker 2: `pool_arms(method = 'pool')` updates the arm sizes but keeps the FIRST arm's comparison-level statistics (`student_t`, `md`, `or`, `cohen_d`, `chisq`), so a pooled two-arm study returns g = 0.9514 where its own composite arm implies 1.2919, silently and with no stale-value marker.
- **Wrong numbers or silent drops on default `convert_df()` paths**: `rr_to_or` discards a reported log-RR standard error (the mirror image of the OR-to-RR blocker fixed in 2.0.1); `es_from_or()` imputes a standard error 1.08x to 1.61x too wide even when the margins identify the table, and then flags the resulting disagreement against itself; log-scale user CIs with a negative bound are dropped; `or_to_rr` fails when `n_nexp` rather than `n_exp` closes the margins; unrecognised `icc_type` labels are silently treated as single-measures agreement; NNT standard errors are NA on some uncertainty routes and present on others.
- **Two crashes** abort an entire `convert_df()` run on one bad row: `n_exp > n_sample`, and `n_cases > n_sample` under `correct_inputs = FALSE`. Both come from `metafor::conv.2x2()` being called without an input gate.
- **Diagnostics that fire on correct data**: A6 takes its t degrees of freedom from `n_sample`, so a legitimate multi-arm total makes the package flag its own interval; every OR-with-p-value row gets a false low-CI-overlap flag; `format_adjusted = "long"` pools crude and adjusted estimates into one cross-row group, so duplicate-study flags fire on 100% of rows and genuine outliers are masked; `outlier_min_deviation` is rejected by its own validator.
- **The rest of the picture is good.** All three suites pass (tests/testthat 5599, tests_save/checked 7227, simulations 1016 with one staleness failure), `R CMD check --as-cran` is clean (0/0/0), and the audited areas report the verified-clean items listed at the end, checked against metafor, esc, compute.es and the source papers.
- **Two findings outside the auditors' scope**: `tests/testthat/test-psychometric-colive-audit.R:155` reads `R/psychometric_utils.R` from disk and errors (instead of skipping) when the tests run against an installed package, which is what broke the first covr run; and the simulation aggregates under `simulations/data/aggregated/` predate the current R/ edits (the provenance test fails on 560 records), so numbers quoted from them are not guaranteed to describe the code as it stands.

## Suites, check and coverage (current working tree)

| Suite | Result | Reference in checks.R |
|---|---|---|
| tests/testthat, NOT_CRAN=true | 5599 pass, 0 fail, 0 skip, 23 warnings (all intended messages) | 4538 |
| tests/testthat, CRAN condition | 5616 pass, 0 fail, 2 skip | |
| tests_save/checked | 7227 pass, 0 fail, 0 error | 7223 |
| simulations/tests | 1016 pass, 1 fail (test-aggregates-fresh.R: aggregates older than R/) | 957 |
| R CMD check --as-cran | 0 errors, 0 warnings, 0 notes | |
| covr, shipped suite only | 84.4% lines; 0% on es_disattenuate.R, estimate_n_from_es.R, main_compare_df.R, main_pool_arms.R; 27% on main_aggregate_df.R; 0% on .pooled_pre_post_to_smd and .rows_all_reversed | |

The four 0%-coverage files and the pooled two-group pre/post kernel are exercised only by tests_save/checked, which is not shipped; on CRAN they have no test at all.


## BLOCKER (2 filed, 2 distinct) — all reproduced on the current tree

### User-entered Hedges g with n_sample (no both arms) is re-corrected by J: g = 0.4788 instead of 0.5 (default path, reaches the pool silently)
`R/es_from_USER.R` (line 231) — wrong-number — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced). Mechanism: in the 'g' case of .dispatch_user_conversion() (R/es_from_USER.R:231-240) df = n_exp + n_nexp - 2 is NA when only n_sample is given, so J is set to 1 and the entered g is handed to .es_from_d() as a d, which then multiplies it by J(n_sample - 2). With both arms supplied the route is correct. Independent check: J(18) = 0.95765 and 0.5 x J(18) = 0.47882, the returned value.

**Claim.** In the 'g' branch of .dispatch_user_conversion(), J is built from n_exp + n_nexp - 2 only. When the row carries n_sample (alone, or with one arm) that df is NA, J falls back to 1, d = g is handed to .es_from_d(), which back-fills the arms from n_sample and multiplies by J(n_sample - 2) a second time. The entered g and its SE are shrunk by J, and the d slot is not un-corrected (d = g instead of g/J).

**Evidence.** es_from_user_crude(user_es_original_measure_crude='g', user_es_crude=0.5, user_se_crude=0.2, user_es_target_measure_crude='g', n_sample=20) -> d=0.5 d_se=0.2 g=0.4788232 g_se=0.1915293; 0.5*J(18)=0.4788232. Same with n_sample=20, n_exp=8 -> g=0.4788232. With n_exp=10, n_nexp=10 -> d=0.5221 g=0.5 (correct). convert_df(measure='g'): row with n_sample=20 es_crude=0.4788232, row with 10/10 es_crude=0.5. convert_df(measure='d'): n_sample row es_crude=0.5 where 0.5/J(18)=0.5221134 is expected (the 10/10 row gives 0.5221134).

**Expected.** g = 0.5 and g_se = 0.2 unchanged (a Hedges g is entered already corrected), d = 0.5/J(18) = 0.5221134, i.e. the same numbers the identical row returns when both arms are given (Hedges & Olkin J applied once).

**Fix.** In the 'g' branch derive df exactly as .es_from_d() does before forming J: fill the missing arm from n_sample (n_sample - known arm, or n_sample/2 when both are missing) so df = n_sample - 2, then d = g/J, d_se = se/J; mirror nothing else (the adj route shares the dispatcher). Add a test for g + n_sample and g + n_sample + one arm.

Repro: `audit/repro-2026-09-07/user-input-route/probe_g_nsample.R`

### pool_arms(method='pool') silently keeps the FIRST arm's comparison-level statistics (student_t, md, or, cohen_d, chisq, pearson_r, ...) beside the pooled sample sizes, producing a wrong effect size and a false [DISCORDANT] flag with no warning
`R/main_pool_arms.R` (line 238) — wrong-number — found by `aggregate-pool-compare-formulas`

**Verdict.** CONFIRMED (reproduced: after pooling two experimental arms into one, n_exp is updated to 55 but student_t stays at arm 1's 4.1366, and summary() returns g = 0.9514 where the composite arm implies 1.2919, a 36% error; the means/SDs of the same composite arm give 1.2919 as well). Silent, and the surviving statistic is not marked stale.

**Claim.** .pool_one_group() starts from `result <- grp[1, , drop = FALSE]` and then overwrites only the arm-suffixed families listed in .pool_cols() (n_, means, SDs, SEs, CIs, counts, prop, time, plot bars, quantiles, paired stats). Every UN-suffixed, comparison-level statistic survives untouched from the first arm: student_t, student_t_pval, anova_f, etasq, md, md_se, md_ci_lo/up, md_pval, cohen_d, hedges_g, chisq, chisq_pval, phi, or/logor/or_se/or_ci, rr/logrr, rd, pearson_r, fisher_z, spearman_r, linreg_b, ancova_t/f/md, n_cases, n_controls, baseline_risk, prop. Those statistics describe arm-1-vs-control, but the row now carries the COMPOSITE arm's n, so convert_df() combines a statistic from one comparison with the sample size of another. Nothing warns: the 'Shared-side column differs across arms' warning only scans columns ending in `_<other_side>`, and the na_warned list covers only the CI and quantile/paired blocks.

**Evidence.** set.seed(7); a<-rnorm(30,12.5,3.1); b<-rnorm(25,14.2,2.8); ctl<-rnorm(28,10.1,3.0)
t(arm1 vs ctl)=4.136575, t(arm2 vs ctl)=6.063912, t(composite vs ctl)=5.616958.

(A) statistic-only input:
d <- data.frame(study_id=c('S1','S1'), pool_side=c('exp','exp'), n_exp=c(30,25), n_nexp=c(28,28), student_t=c(4.136575, 6.063912))
pool_arms(d, study_id='study_id', pool_side='pool_side', method='pool', verbose=TRUE)
  -> n_exp = 55, n_nexp = 28, student_t = 4.136575 ; WARNINGS: NONE
summary(convert_df(pooled, measure='g')) -> info_used = 'student_t', g = 0.951404, se = 0.2415614.
The composite arm's true g is 1.291889 (se 0.2509047), reproduced identically from the composite t (n_exp=55, n_nexp=28, student_t=5.616958) AND from the composite means/SDs. g is understated by 26%.

(B) false [DISCORDANT] on the same row: with BOTH per-arm means/SDs and the per-comparison student_t present, the two input rows are clean (only the [INFO] duplicate-study_id note). After pool_arms(method='pool') the row carries the correctly pooled means/SDs beside arm 1's stale t, and summary(flags=TRUE) raises
  '[DISCORDANT] Low CI overlap between min/max estimates: 48.4% (threshold: 85%) - min: student_t, max: means_sd'
so the user is told their extraction is inconsistent on data that pool_arms itself made inconsistent.

(C) ratio inputs: or = c(2,4), or_se = c(.4,.4) -> the pooled row keeps or = 2, or_se = 0.4 beside n_exp = 55, silently.

**Expected.** A statistic that belongs to a single comparison cannot survive the pooling of the arms that comparison was built from. It must be set to NA and reported through the existing na_warned warning, exactly as the CIs and paired statistics already are; only quantities recomputable from the pooled arms may be kept. Cochrane Handbook Table 23.3.a pools summary statistics, not test statistics.

**Fix.** Extend the na_cols mechanism to the comparison-level statistic block: after building `result`, set to NA every column that is neither an arm-suffixed column that was recomputed nor a study-level identifier/moderator - i.e. all of student_t*, anova_f*, etasq*, md*, cohen_d, hedges_g, chisq*, phi, or*/logor*, rr*/logrr*, rd*, irr*, pearson_r, fisher_z, spearman_r, linreg_b*, ancova_* - and list them in the existing 'cannot be pooled and were set to NA' warning.

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p15_pool_stats.R (and p25_discordant.R for the false flag)`


## MAJOR (53 filed, 43 distinct) — all reproduced on the current tree

### data_extraction_sheet(): the ANCOVA-means and baseline-means blocks zip column names to descriptions in DIFFERENT orders, so 12 columns of every generated sheet carry another column's description
`R/data_extraction.R` (line 350) — doc-mismatch — found by `columns-registration`

**Verdict.** CONFIRMED (reproduced: in every sheet carrying the block, mean_pre_se_nexp is described as the experimental arm's lower CI bound, mean_pre_ci_up_exp as the control arm's mean, and mean_pre_nexp as a standard deviation; the same offset affects the ANCOVA-means block). A user filling the sheet by its own descriptions puts means where SDs are expected.

**Claim.** data_extraction_sheet() builds each sheet as data.frame(t(c(inf_...))) followed by colnames(dat) <- c(cols_...), i.e. the description vector is matched to the name vector POSITIONALLY. cols_ancova_mean is ordered by statistic (mean_exp, mean_nexp, sd_exp, sd_nexp, se_exp, se_nexp, ci_lo_exp, ci_up_exp, ci_lo_nexp, ci_up_nexp) while inf_ancova_mean is ordered by arm (mean/sd/se/ci_lo/ci_up for exp, then the same for nexp); cols_pre_means puts 'mean_pre_se_nexp' in position 5 where inf_pre_means has the exp lower CI bound. The two vectors have the same LENGTH, so nothing errors -- the descriptions simply slide by one to five positions.

**Evidence.** data_extraction_sheet(measure='dw', extension='data.frame')[['mean_pre_nexp']] == 'standard deviation of the non-experimental/non-exposed group at baseline - numeric' (it is the control arm's baseline MEAN). Also mean_pre_ci_up_exp -> 'mean of the non-experimental/non-exposed group at baseline'; mean_pre_sd_nexp -> 'standard error ...'; mean_pre_se_nexp -> 'lower bound of the 95% CI ... experimental ...'; mean_pre_ci_lo_exp -> 'upper bound ...'. ANCOVA block: ancova_mean_nexp -> 'adjusted standard deviation of participants in the experimental/exposed group'; ancova_mean_sd_exp -> 'adjusted standard error ... experimental'; ancova_mean_sd_nexp -> 'lower bound of the adjusted 95% CI ... experimental'; ancova_mean_se_exp -> 'upper bound of the adjusted 95% CI ...'; ancova_mean_se_nexp -> 'adjusted mean of participants in the non-experimental ... group'; ancova_mean_ci_lo_exp -> 'adjusted standard deviation ... non-experimental'; ancova_mean_ci_up_exp -> 'adjusted standard error ... non-experimental'. Identical in the d, g, md, or and dw sheets (every sheet carrying those blocks). Systematic scan: scan_sheet_labels.R over all 274 sheet columns.

**Expected.** Each generated column's single row must describe THAT column. CLAUDE.md calls the sheet 'the definitive guide to the expected input data format'; a user who fills it by its own descriptions puts an SD where a mean is expected and a mean where an SD is expected, producing a silently wrong effect size.

**Fix.** Reorder inf_ancova_mean to match cols_ancova_mean (statistic-major) and move 'mean_pre_se_nexp' in cols_pre_means beside the other nexp entries so it matches inf_pre_means. Structurally better: build each block as one named vector c(col = description) so the two halves cannot drift, and add a test asserting that every sheet column's description names the right arm and the right statistic (scan_sheet_labels.R is such a test).

Repro: `audit/repro-2026-09-07/columns-registration/repro_sheet_labels.R`

### data_extraction_sheet(measure = 'irr') omits n_cases_exp / n_cases_nexp -- the only two columns the sole IRR route needs, so the generated sheet cannot produce an IRR
`R/data_extraction.R` (line 585) — other — found by `columns-registration`

**Verdict.** REPRODUCED by its own auditor; not independently re-run in this pass.

**Claim.** cols_irr = c('reverse_irr','time_exp','time_nexp','baseline_rate') and the measure=='irr' branch (R/data_extraction.R:744) assembles only cols_req + cols_exposed + cols_irr + the two user-input blocks, identically for both type_of_measure values. The one non-user method in the IRR hierarchy is cases_time (es_from_cases_time()), whose event counts are n_cases_exp / n_cases_nexp -- absent from the sheet. The package's own guidance contradicts its own sheet.

**Evidence.** names(data_extraction_sheet(measure='irr', extension='data.frame')) contains no n_cases_exp/n_cases_nexp under either type_of_measure (18 columns, listed in the repro output). Filling EVERY column the sheet offers (n_exp=100, n_nexp=100, reverse_irr=FALSE, time_exp=500, time_nexp=500, baseline_rate=0.04) gives es_crude = NA with es_guidance_crude = "Cases + person-time (IRR): add 'n_cases_exp' + 'n_cases_nexp'". Adding those two columns gives es_crude = 0.5714286, info_used = cases_time.

**Expected.** The IRR sheet must offer n_cases_exp and n_cases_nexp; both already exist in cols_2x2 and in .check_data()'s expected_cols, so nothing new has to be registered.

**Fix.** Add 'n_cases_exp','n_cases_nexp' (with their existing descriptions from inf_2x2) to cols_irr/inf_irr, or include cols_cases/cols_2x2 in the measure=='irr' branch at R/data_extraction.R:744.

Repro: `audit/repro-2026-09-07/columns-registration/repro_sheet_irr_dw.R`

### es_formulas() prints the affirmative all-clear 'No conversion formula altered any effect size in this dataset' on a row whose estimate yates_chisq moves by 19%
`R/es_formulas.R` (line 36) — false-flag — found by `aggregate-pool-compare-formulas`

**Verdict.** REPRODUCED by its own auditor; not independently re-run in this pass.

**Claim.** .formula_parameters() omits three convert_df() arguments that select between alternative analytical conversions and move the point estimate - yates_chisq (chi-square -> 2x2 back-transform), pool_sd (pre-post standardiser) and unit_type (regression-coefficient scale) - plus r_pre_post, which moves the SE. Because es_formulas() never varies them it reports 'No conversion formula altered any effect size in this dataset', or a spread that silently omits them. That is exactly the unwarranted all-clear the file guards against elsewhere ('A parameter whose re-evaluations aborted has not been examined; reporting it as having changed nothing would be an unwarranted all-clear'), and the @param text overclaims: 'evaluates every conversion parameter that can influence the requested effect size measure'. NOTE: this is a DIFFERENT defect from the 2026-08-28 finding about .parameters_for_measure() dropping a listed parameter for a given measure - that one is fixed in the working tree (verified: the ratio branch now carries cor_to_smd/pre_post_to_smd/smd_denom/smd_var, cor_like carries smd_denom/or_to_rr/rr_to_or, and an omega branch exists). These four parameters are absent from .formula_parameters() itself.

**Evidence.** (1) d <- data.frame(chisq=4.2, n_cases=40, n_exp=50, n_sample=100); measure='or'.
    yates_chisq=FALSE -> info_used='chisq', OR = 2.333333, se = 0.4186145
    yates_chisq=TRUE  -> info_used='chisq', OR = 2.785714, se = 0.4234791   (+19.4% on the ratio, +0.177 on the log scale)
    es_formulas(convert_df(d, measure='or', verbose=FALSE)) -> nrow = 0 and the message 'No conversion formula altered any effect size in this dataset.'
(2) pre-post row (n=40/40, hierarchy='means_sd_pre_post'):
    pool_sd=FALSE -> g = 0.7354682 (se 0.191759); pool_sd=TRUE -> g = 0.5602257 (se 0.1590735), a 24% shift.
    es_formulas() on that object reports only pre_post_to_smd (es range 0.655-1.035) and smd_var; pool_sd never appears, so the reported methodological range excludes the second-largest source.
(3) same row, r_pre_post 0.8 -> 0.4 leaves g at 0.7354682 but moves se from 0.191759 to 0.2863146 (+49%), i.e. the inverse-variance weight by a factor 2.2 - precisely the 'estimate unchanged, precision changes' case es_formulas() documents itself as reporting through se_min/se_max.
Control: on df.haza at measure='g' all four parameters really do change 0/170 estimates, so the all-clear there is correct; the defect is that the function cannot distinguish 'checked and unchanged' from 'never checked'.

**Expected.** Either these parameters are evaluated (yates_chisq = c(FALSE, TRUE), pool_sd = c(FALSE, TRUE), unit_type = c('raw_scale','sd'), with r_pre_post handled as a documented sensitivity range), or the closing message and the @param text name the parameters that were NOT examined instead of issuing a blanket all-clear.

**Fix.** Add yates_chisq, pool_sd and unit_type to .formula_parameters() and route them in .parameters_for_measure() (yates_chisq -> ratio/cor_like/smd_like, pool_sd and r_pre_post -> smd_like/cor_like, unit_type -> smd_like/cor_like); the existing per-row differ-filter makes over-inclusion false-positive-free. Alternatively, downgrade the closing message to a list of the parameters actually varied.

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p10_allclear.R`

### es_from_means_sd / means_se / means_ci / plot_means: a length-1 n_exp/n_nexp (or SD) beside a vector of means silently returns NA for d/g/r/z/logor on rows 2..k while md/md_se are populated
`R/es_from_ANOVA_means.R` (line 118) — vectorisation — found by `wave-1`

**Verdict.** CONFIRMED (reproduced twice, independently, by the endpoint and cross-route auditors; hand-coded Cohen d and metafor SMD agree with the repeated-n call). Direct-call only: convert_df() columns are always full length. es_from_means_sd_pooled and es_from_cohen_d recycle correctly, so the family is inconsistent.

**Claim.** The smd_denom loop in es_from_means_sd() subsets n_exp[sel], n_nexp[sel], mean_sd_exp[sel], mean_sd_nexp[sel] by row index without first recycling length-1 arguments, so a scalar arm size or SD beside a vector of means yields NA for every SMD-derived output from row 2 onward, while md and md_se (plain vector arithmetic) are populated for all rows. es_from_means_se, es_from_means_ci and es_from_plot_means inherit it. Every sibling route (cohen_d, hedges_g, md_sd/se/ci/pval, student_t, etasq, means_sd_pooled) recycles correctly on the same call shape, and CLAUDE.md states the package convention is to recycle length-1 values and error on incompatible lengths (the es_from_pearson_r idiom, applied to es_from_cronbach_alpha/es_from_icc for exactly this defect). convert_df() is not affected (full-length columns); direct callers and downstream packages are.

**Evidence.** es_from_means_sd(mean_exp=c(2.3,2.5,2.0), mean_sd_exp=1.2, mean_nexp=1.9, mean_sd_nexp=0.9, n_exp=20, n_nexp=25)[,c('d','g','md','md_se')] -> row1 d=0.3834 g=0.3767 md=0.4 md_se=0.323; row2 d=NA g=NA md=0.6 md_se=0.323; row3 d=NA g=NA md=0.1 md_se=0.323. With all-vector SDs and scalar n only: rows 2-3 NA. es_from_means_se(mean_exp=c(2.3,2.5), mean_se_exp=.3, mean_nexp=1.9, mean_se_nexp=.2, n_exp=20, n_nexp=25): row 2 NA. es_from_plot_means(n_exp=20, n_nexp=25, plot_mean_exp=c(89,90), ...): row 2 all NA. Contrast es_from_cohen_d(cohen_d=c(.2,.5,.8), n_exp=20, n_nexp=25): three populated rows (d_se 0.3007/0.3046/0.3116); es_from_means_sd_pooled(mean_exp=c(2.3,2.5), mean_nexp=1.9, mean_sd_pooled=1, n_exp=20, n_nexp=25): both rows populated.

**Expected.** Rows 2 and 3 should equal es_from_means_sd(2.5,1.2,1.9,.9,20,25) and es_from_means_sd(2.0,1.2,1.9,.9,20,25), or the call should stop() on an incompatible length as .es_from_d() does for d_se. Reference: the sibling routes above and the recycling convention in CLAUDE.md ('Reliability path - invariants', item 1).

**Fix.** At the top of es_from_means_sd(), set n_row <- max(lengths of the six numeric inputs), rep() every length-1 numeric argument to n_row and stop() on any other length mismatch, before the smd_denom loop. means_se / means_ci / plot_means then inherit the fix; add a scalar-n row to the route parity tests.

Repro: `audit/repro-2026-09-07/endpoint-two-group/probe3_recycle.R`

### es_from_means_sd() silently NAs d/g/r/z/logor on rows 2..k when n_exp/n_nexp (or an arm SD) is passed as a length-1 scalar — regression from the 2.0.0 smd_denom refactor; propagates to es_from_means_se(), es_from_means_ci() and es_from_plot_means()
`R/es_from_ANOVA_means.R` (line 110) — vectorisation — found by `cross-route-consistency-continuous`

**Verdict.** CONFIRMED; same defect as the es_from_means_sd recycling finding above (filed by two auditors). Fix once.

**Claim.** Since the 2.0.0 smd_denom feature the pooled standardiser is computed inside a per-denominator loop, `sel <- which(smd_denom == dn)` followed by `sqrt(((n_exp[sel]-1)*mean_sd_exp[sel]^2 + (n_nexp[sel]-1)*mean_sd_nexp[sel]^2)/(n_exp[sel]+n_nexp[sel]-2))` (R/es_from_ANOVA_means.R:110-115). `smd_denom`, `smd_var`, `smd_to_cor` and `reverse_means` are explicitly recycled to n_row just above, so `sel` is 1:k, but `n_exp`, `n_nexp`, `mean_exp`, `mean_sd_exp`, `mean_nexp` and `mean_sd_nexp` are NOT recycled — subsetting a length-1 vector by 1:k gives c(x, NA, ..., NA). Every standardised output (d, d_se, d_ci_lo/up, g, g_se, g_ci_lo/up, r, r_se, r_ci_lo/up, z, z_se, z_ci_lo/up, logor, logor_se, logor_ci_lo/up) is therefore NA on rows 2..k, while md/md_se/md_ci — computed after the loop on the full vectors — stay populated, so the row looks half-healthy rather than absent. In metaConvert 1.1.0 (git f557dd5) the same line was fully vectorised and R's ordinary recycling made a scalar n work, so this is a regression. The three routes that delegate here (es_from_means_se, es_from_means_ci, es_from_plot_means) inherit it; es_from_plot_means loses md as well. This is exactly the failure mode the package already fixed and documents as an invariant for es_from_means_sd_pre_post_single_group()/es_from_cronbach_alpha() (CLAUDE.md, "Reliability path — invariants that must not regress", item 1: a length-1 argument "leaves mdw_se and the mdw CI NA on every row but the first ... so rma() thins the pool without comment"). convert_df() is unaffected (data.frame columns are always full length); the harm is confined to direct callers — the exported/documented API, the examples path, and metaumbrella.

**Evidence.** R> es_from_means_sd(c(5,2.2,-1), c(2,1.1,0.8), c(4,2.6,-1.4), c(2.4,1.3,0.9), n_exp = 40, n_nexp = 40)
          d      d_se         g      g_se         r     logor   md     md_se
1 0.4526787 0.2264525 0.4483097 0.2242669 0.2800256 0.8210684  1.0 0.4939636
2        NA        NA        NA        NA        NA        NA -0.4 0.2692582
3        NA        NA        NA        NA        NA        NA  0.4 0.1903943

R> es_from_means_sd(<same>, n_exp = rep(40,3), n_nexp = rep(40,3))
           d      d_se          g      g_se          r      logor   md     md_se
1  0.4526787 0.2264525  0.4483097 0.2242669  0.2800256  0.8210684  1.0 0.4939636
2 -0.3321819 0.2251436 -0.3289759 0.2229707 -0.2078955 -0.6025114 -0.4 0.2692582
3  0.4697762 0.2266700  0.4652421 0.2244823  0.2900454  0.8520797  0.4 0.1903943

Independent references for the three rows:
  hand-coded (m1-m2)/sqrt(((n1-1)s1^2+(n2-1)s2^2)/(n1+n2-2)) = 0.4526787302 -0.3321819194 0.4697761756  (matches the d column)
  metafor::escalc(measure="SMD", n1i=rep(40,3), n2i=rep(40,3))$yi = 0.4483097074 -0.3289758700 0.4652421370  (matches the g column)

Propagation to the delegating routes (same scalar n):
  es_from_means_se(...)$d   -> 0.4294488 NA NA
  es_from_means_ci(...)$d   -> 0.3198155 NA NA
  es_from_plot_means(40,40,...)$d -> 0.4526787 NA NA   and $md -> 1 NA NA

Controls that bypass the smd_denom loop recycle correctly:
  es_from_md_sd(md, sp, n_exp=40, n_nexp=40)$d   -> 0.4526787302 -0.3321819194 0.4697761756
  es_from_cohen_d(d, n_exp=40, n_nexp=40)$d      -> 0.4526787302 -0.3321819194 0.4697761756

A length-1 arm SD does the same: es_from_means_sd(m1, s1, m2, mean_sd_nexp = 2, n_exp = rep(40,3), n_nexp = rep(40,3))$d -> 0.5 NA NA.

A systematic recycle sweep over 40 routes (scratchpad 09_recycle.R and 21_recycle_all.R) flags exactly these four routes and no others; a matching vector-vs-scalar sweep over 35 routes (08_vectorise.R) shows no other route misbehaves when all arguments are the same length.

**Expected.** All k rows computed, i.e. the values returned when n is repeated — which the hand-coded Cohen's d and metafor::escalc(measure="SMD") both confirm. The package's own stated convention (CLAUDE.md invariant 1, implemented in es_from_means_sd_pre_post_single_group() at R/es_from_PAIRED_SINGLE_GROUP.R and in es_from_cronbach_alpha()) is to recycle length-1 arguments before any row-indexed use and to stop() on an incompatible length — never to emit NA.

**Fix.** Recycle every per-row numeric argument to n_row at the top of es_from_means_sd(), beside the existing reverse_means / smd_denom / smd_var / smd_to_cor recycling, using the rec() idiom already present in es_from_means_sd_pre_post_single_group(): for each of mean_exp, mean_sd_exp, mean_nexp, mean_sd_nexp, n_exp, n_nexp — length 1 -> rep(., n_row); any other mismatched length -> stop() naming the argument. Output is byte-identical for correct-length inputs. Add a regression test calling es_from_means_sd() with length-3 means and a scalar n.

Repro: `audit/repro-2026-09-07/cross-route-consistency-continuous/REPRO_means_sd_recycling.R`

### n_measurements = 1 (ICC), n_items = 1 (alpha) and n_sample <= 2 (alpha/omega closed form) give es = NA in summary() with no flag, and guidance = TRUE calls the input '[complete input]'
`R/es_from_ICC.R` (line 300) — silent-na — found by `wave-1`

**Verdict.** CONFIRMED as a diagnostics gap (reproduced: es = NA in summary() with an empty flag string and a guidance text asking for a reported SE). The NA itself is the documented direct-call guard, so a downgrade to minor is defensible; what is missing is the flag.

**Claim.** The closed-form gates (n_measurements >= 2, n_items >= 2, n_sample > 2 for alpha/omega, > 1 for icc) return se = NA with *_se_source NA, and summary() drops the row's es. These are impossible inputs (an ICC needs >= 2 measurements; a 1-item scale has no alpha; alpha's (n, k) variance needs n > 2) yet, unlike alpha = 1 (V40, explained) or icc below -1/(k-1) (V41), no Tier-1 check names them: n_measurements and n_items are only sign-checked (CLAUDE.md V37/V42). The guidance text then reports '[complete input]: only add icc_se + icc_ci_lo + icc_ci_up', which misattributes the drop to a missing SE.

**Evidence.** repro_F2_k1_n2_silent_na.R: data.frame(icc = 0.8, n_sample = 50, n_measurements = c(1, 2), icc_type = 'consistency') -> summary(flags = TRUE, guidance = TRUE): row k1 es_crude NA, se_crude NA, flags_crude '', es_guidance_crude 'ICC (...) [complete input]: only add icc_se + icc_ci_lo + icc_ci_up'. Same for cronbach_alpha with n_items = c(1, 5) and with n_sample = c(2, 50). Route level: es_from_icc(0.8, 50, 1) -> icc -1.609, icc_se NA, source NA. Contrast: cronbach_alpha = 1 in the same position is flagged '[UNUSUAL] ... this row yields no effect size and drops out of the pool'.

**Expected.** A Tier-1 flag on the row ([INVALID] n_measurements = 1: an ICC needs at least two measurements; [INVALID] n_items = 1; [UNUSUAL] n_sample <= 2: no closed-form variance, supply a reported SE/CI) and guidance that names the real cause.

**Fix.** In .validate_input_data() flag n_measurements < 2 when icc is present, n_items < 2 when cronbach_alpha/omega is present, and n_sample <= 2 (alpha/omega, closed-form regime) / <= 1 (icc) when no reported SE/CI is present; in .diagnose_missing_data() classify a row whose required columns are all present but out of gate as 'invalid input' rather than 'complete input'.

Repro: `audit/repro-2026-09-07/psychometrics-routes/repro_F2_k1_n2_silent_na.R`

### Length-1 first argument with vector siblings truncates d/g/md to row 1 on the two-group pre/post, mean-change and paired routes (SEs stay per-row)
`R/es_from_PAIRED_MEANS.R` (line 95) — vectorisation — found by `prepost-two-group`

**Verdict.** CONFIRMED (reproduced on es_from_means_sd_pre_post, es_from_mean_change_sd, es_from_paired_t, es_from_paired_f_pval). Direct-call only (ifelse() returns the length of its test).

**Claim.** es_from_means_sd_pre_post() sizes every internal vector (reverse flag, d/g/md accumulators) from length(mean_pre_exp) and then applies ifelse(reverse_means_pre_post, -d, d) and ifelse(reverse, md_nexp - md_exp, md_exp - md_nexp). ifelse() returns a result the length of its TEST, so when the first argument is length 1 and any other argument is a vector, d, g, md and their CIs collapse to row 1's value on every row while d_se/g_se/md_se stay per-row (the internal data.frame() recycles them for the kernel). The same shape is inherited by es_from_mean_change_sd/se/ci/pval (they pass rep(0, length(mean_change_exp)) into the wrapper), by es_from_means_se_pre_post/ci_pre_post, and by es_from_paired_t (es$g <- ifelse(reverse_paired_t, g_nexp - g_exp, g_exp - g_nexp) truncates g while d, built through .es_from_d() which recycles, is right -- so g/d on row 2 is 1.60 instead of J(n-1)); es_from_paired_t_pval / es_from_paired_f_pval return ONE row for a two-row request. No error, no warning. The package's own contract elsewhere is scalar recycling (es_from_pearson_r(0.3, n_sample = c(50,60,70)) returns 3 correct rows; .arm_direction_flag() and .es_from_d() recycle length-1 arguments). Not reachable from convert_df(), whose columns are always full length; reachable from every direct call and from metaumbrella-style callers.

**Evidence.** es_from_means_sd_pre_post(c(10,10), c(12,13), 5, 6, c(10,10), c(11,11), 5, 5, 40, 35, .5, .4)[, c('d','g','md','d_se')] -> row2: d=0.4 g=0.39282 md=2 d_se=0.26887 (reference, all arguments full length)
es_from_means_sd_pre_post(10, c(12,13), 5, 6, c(10,10), c(11,11), 5, 5, 40, 35, .5, .4) -> row2: d=0.2 g=0.19670 md=1 d_se=0.26887 (d, g, md are row 1's values; the SE is row 2's)
es_from_mean_change_sd(2, 5, c(1,1.5), 5, .5, .4, 40, 35) -> row2 d=0.18091 md=1 (reference row2: d=0.071366 md=0.5)
es_from_paired_t(2.5, c(1.1,1.5), 40, 35, .5, .4) -> row2 d=0.11754 (right) g=0.18848 (wrong; reference 0.11606); g/d per row = 0.9837, 1.6035
es_from_paired_t_pval(.01, c(.3,.05), 40, 35, .5, .4) and es_from_paired_f_pval(.01, c(.3,.05), ...) -> a single row (reference: two rows, d = 0.23328, 0.05186)
es_from_means_se_pre_post(10, c(12,13), 1, 1.2, c(10,10), c(11,11), 1, 1, 40, 35, .5, .4) -> d = 0.14720 on both rows, d_se = 0.26228, 0.26532

**Expected.** Either recycle every length-1 argument to the common length before use (the es_from_pearson_r()/.arm_direction_flag() idiom, and what the route's own data.frame() already does for the SMD kernel) or stop() on incompatible lengths. Reference values are the same calls with every argument written out at full length (repro script prints both).

**Fix.** In es_from_means_sd_pre_post/se/ci and es_from_paired_t/_pval/_f/_f_pval: compute k <- max(lengths of the per-row arguments), rep_len() every per-row argument (means, SDs/SEs/CIs, n, r, reverse flags) to k before the nn_miss/accumulator construction, and error when a length is neither 1 nor k. Alternatively replace the ifelse() sign flips by arithmetic ((-1)^reverse * d with reverse already recycled) so the output length follows d rather than the flag. Add the mixed-length case to tests/testthat/test-audit-pre-post.R beside AUDIT-892.

Repro: `audit/repro-2026-09-07/prepost-two-group/repro_scalar_first_arg.R`

### es_from_paired_t_single_group(): a scalar reverse_paired_t collapses every row onto row 1's effect size while the SEs stay per-row
`R/es_from_PAIRED_SINGLE_GROUP.R` (line 885) — vectorisation — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED; the same ifelse()-truncation family as the pre/post and means findings above, on a further route.

**Claim.** Passing reverse_paired_t as a length-1 logical — the natural 'no row is reversed' call, and exactly what the @param text invites ('a logical value indicating whether the direction of generated effect sizes should be flipped') — makes ifelse(reverse_paired_t, -d, d) return a length-1 vector, which is then recycled over the data.frame so d / d_ci_lo / d_ci_up / g / g_ci_lo / g_ci_up of EVERY row become row 1's values. d_se and g_se are assigned directly and stay per-row, so the returned rows pair one study's estimate with another study's standard error. Omitting the argument, or passing a full-length vector, is correct. The other 92 exported routes are unaffected (swept: sweep_reverse_scalar.R compares omitted vs scalar-FALSE vs vector-FALSE on every route; only this one differs).

**Evidence.** es_from_paired_t_single_group(paired_t_exp=c(1.5,-5.314891862,2.2), n_exp=c(50,135,80), r_pre_post_exp=c(.30,.7198391935,.50))$d
  ->  0.250998 -0.3424098  0.2459675      (correct)
same call + reverse_paired_t = FALSE
  ->  0.250998  0.250998   0.250998       (rows 2-3 wrong)
d_se in the second call is still 0.169204 0.06771092 0.1134818, i.e. row 2 now carries row 1's d beside row 2's SE.
Hand check (Morris & DeShon 2002, the route's own @details, d_rm = t*sqrt(2(1-r)/n)):
  t7*sqrt(2*(1-r7)/n7) = 0.250998 -0.3424098 0.2459675 — the omitted-flag answer, not the scalar-flag one.
Sweep output (sweep_rev.out): 'AFFECTED ROUTES (1): es_from_paired_t_single_group'.

**Expected.** The result must not depend on whether the all-FALSE reverse flag is supplied; d = 0.250998 / -0.3424098 / 0.2459675 in both calls.

**Fix.** Recycle the flag before use, as .arm_direction_flag() in R/internal_guards.R already does for the per-arm flags: reverse_paired_t <- .arm_direction_flag(if (missing(reverse_paired_t)) NULL else reverse_paired_t, length(paired_t_exp), 'reverse_paired_t') — or add the 'if (length(x) == 1) x <- rep(x, n)' line that every sibling route (es_from_paired_t, es_from_means_sd, es_from_linreg_t, ...) already has and this one lacks.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/repro_reverse_scalar.R`

### es_from_phi()/es_from_chisq() crash the whole call (and abort convert_df(correct_inputs = FALSE)) when any row has n_cases > n_sample or n_exp > n_sample
`R/es_from_PHI_CHISQ.R` (line 147) — crash — found by `binary-2x2-phi-chisq-prop`

**Verdict.** CONFIRMED (reproduced: direct call errors; convert_df(correct_inputs = FALSE) aborts the whole run; correct_inputs = TRUE survives only because V7 NAs the pair first).

**Claim.** The metafor::conv.2x2() call at R/es_from_PHI_CHISQ.R:147 (es_from_phi) and :250 (es_from_chisq) is wrapped only in suppressWarnings(). conv.2x2 raises an ERROR ('One or more marginal counts are larger than the sample sizes.') when n1i > ni or n2i > ni, so a single impossible row aborts the entire vector call, contrary to the package's one-bad-cell-cannot-abort contract that es_from_2x2_sum() and es_from_prop_single_group_counts() honour for the same inconsistency. Through convert_df(correct_inputs = FALSE) -- the documented mode that preserves flagged values -- the whole run aborts; under the default correct_inputs = TRUE the Tier-1 part-total check NAs the pair first, which is why it has gone unnoticed.

**Evidence.** es_from_phi(phi=c(0.3,0.3), n_sample=c(100,100), n_cases=c(150,50), n_exp=c(50,50))
  -> ERROR: One or more marginal counts are larger than the sample sizes.
es_from_chisq(chisq=c(9,9), n_sample=c(100,100), n_cases=c(50,50), n_exp=c(150,50))
  -> ERROR: One or more marginal counts are larger than the sample sizes.
(contrast) es_from_2x2_sum(n_cases_exp=c(41,10), n_exp=c(40,40), n_cases_nexp=c(25,25), n_nexp=c(47,47))
  -> row 1 NA, row 2 logor -1.226 (per-row degradation)
convert_df(data.frame(study_id=c('bad','good'), phi=c(0.3,0.3), n_sample=c(100,100), n_cases=c(150,50), n_exp=c(50,50)), measure='d', correct_inputs=FALSE)
  -> ERROR: One or more marginal counts are larger than the sample sizes.   (the 'good' row is lost too)
convert_df(same, correct_inputs=TRUE) -> row bad NA with '[INVALID] Inconsistent input: n_cases > n_sample', row good d = 0.634

**Expected.** Per-row NA for the offending row with the rest of the vector computed (the contract es_from_2x2() documents in its negative-cell guard and es_from_prop_single_group_counts() implements for n_cases > n_sample); convert_df(correct_inputs = FALSE) should return the flagged row preserved and the other rows converted.

**Fix.** In es_from_phi() and es_from_chisq(), before calling conv.2x2, NA the margins of rows where n_cases > n_sample or n_exp > n_sample (and n_cases < 0 / n_exp < 0), mirroring es_from_prop_single_group_counts(): bad <- !is.na(n_sample) & ((!is.na(n_cases) & n_cases > n_sample) | (!is.na(n_exp) & n_exp > n_sample)); n_cases[bad] <- n_exp[bad] <- NA_real_ (optionally with a once-per-call warning). Then exclude those rows from the fallback gate (see F2) so they do not silently become phi-as-Pearson rows. Alternatively wrap the conv.2x2 call in tryCatch per row.

Repro: `audit/repro-2026-09-07/binary-2x2/repro_F1_phi_chisq_crash_margin_gt_n.R`

### A phi/chi-square that is impossible under its own margins is silently converted as phi-as-Pearson-r, under a message asserting the margins are missing, with no flag
`R/es_from_PHI_CHISQ.R` (line 172) — silent-na — found by `binary-2x2-phi-chisq-prop`

**Verdict.** CONFIRMED (reproduced: phi = 0.6 with margins admitting at most 0.333 is converted as a Pearson r under a message claiming the margins are missing; no flag; same via es_from_chisq).

**Claim.** The fallback gate `miss <- which(!rebuilt & !is.na(phi) & !is.na(n_sample) & abs(phi) < 1)` (es_from_phi :172; es_from_chisq :273) keys on 'the table was not rebuilt', but conv.2x2 also returns NA cells when the supplied phi exceeds the maximum attainable under the supplied margins (it warns 'negative cell frequencies'). Such a row -- a (phi, n_exp, n_cases, n_sample) quadruple that cannot describe any 2x2 table, i.e. the transcription-error signature V7 catches for cell triples -- is then (i) converted with a DIFFERENT estimand (phi treated as a Pearson r via es_from_pearson_r), (ii) announced by .phi_family_fallback() with the false statement 'n_cases / n_exp are missing', and (iii) reaches summary() as an ordinary d with info_used = 'phi', no flag and an empty input_validation attribute. The same happens via es_from_chisq(). Because the impossible phi is typically LARGE, the substituted d is large with a small SE (here d = 1.099, se 0.153), so the row takes high weight.

**Evidence.** Max attainable phi for N=100, n_exp=10, n_cases=50 is 0.3333 (table 10/0/40/50).
metafor::conv.2x2(ri=0.6, ni=100, n1i=10, n2i=50) -> ai bi ci di all NA
es_from_phi(phi=0.6, n_sample=100, n_cases=50, n_exp=10)
  MESSAGE: es_from_phi(): n_cases / n_exp are missing, so the 2x2 table could not be reconstructed ...   <- margins ARE supplied
  logor NA | d 1.098986 | d_se 0.1528453 | g 1.09055 | r 0.6 | r_se 0.06432242 | z 0.6931472 | info_used phi
  == es_from_pearson_r(0.6, n_sample=100): d 1.098986, d_se 0.1528453, r 0.6, r_se 0.06432242 (identical)
es_from_chisq(chisq=36, n_sample=100, n_cases=50, n_exp=10) -> same numbers, same false message.
convert_df(data.frame(study_id=c('impossible_phi','attainable_phi'), phi=c(0.6,0.25), n_sample=100, n_cases=50, n_exp=10), measure='d') |> summary(flags=TRUE):
  impossible_phi  phi  es_crude 1.098986  se_crude 0.1528453  flags_crude ''      attr(res,'input_validation') = '' ''
(contrast) the same kind of inconsistency as a cell triple: n_cases_exp=60, n_controls_exp=10, n_exp=50 -> '[INVALID] Inconsistent input: n_cases_exp > n_exp, both set to missing'

**Expected.** A row whose phi is unattainable under its margins should return NA for every output (the quadruple is inconsistent; which member is wrong cannot be inferred, exactly V7's reasoning) and, in convert_df(), receive a Tier-1 [INVALID] flag ('phi/chi-square inconsistent with n_exp/n_cases/n_sample: max attainable |phi| = 0.333'). The fallback message must only claim missing margins when they are missing.

**Fix.** Key the fallback on the CAUSE it names: miss <- which((is.na(n_cases) | is.na(n_exp)) & !is.na(phi) & !is.na(n_sample) & abs(phi) < 1); rows with both margins present but !rebuilt stay all-NA. Add a Tier-1 check in .validate_input_data(): with p1 = n_exp/n_sample, p2 = n_cases/n_sample, |phi| (or sqrt(chisq/n_sample)) must not exceed sqrt(min(p1,p2)*(1-max(p1,p2))/((1-min(p1,p2))*max(p1,p2))) (the phi-max bound; equivalently, test conv.2x2 for NA cells while margins are present); flag [INVALID] and NA the phi under correct_inputs = TRUE.

Repro: `audit/repro-2026-09-07/binary-2x2/repro_F2_phi_impossible_for_margins_silent_fallback.R`

### Any row with n_exp > n_sample aborts the whole convert_df() run (metafor::conv.2x2 error from es_from_chisq, even with chisq = NA); Tier-1 does not validate the n_exp/n_sample pair
`R/es_from_PHI_CHISQ.R` (line 250) — crash — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: pearson_r, cohen_d and means_sd rows all abort convert_df() when n_exp > n_sample, any measure, both correct_inputs settings). n_exp/n_sample and n_nexp/n_sample are not among V7's part-total pairs.

**Claim.** convert_df() calls es_from_chisq() on every row; that route passes ni = n_sample, n1i = n_exp to metafor::conv.2x2(), which validates the margins BEFORE looking at x2i, so a row with n_exp > n_sample raises 'One or more marginal counts are larger than the sample sizes.' and the entire run stops -- with chisq absent, under correct_inputs = TRUE or FALSE, for cohen_d / means_sd / pearson_r rows alike. .validate_input_data() checks six part-total pairs but not n_exp/n_sample or n_nexp/n_sample, so nothing neutralises the cell first. This violates the package rule that one bad cell cannot abort a convert_df() run. Pre-existing (PHI_CHISQ.R is not in the diff), but the diff's new n_sample-with-one-arm back-fill makes (n_sample, n_exp) an input pair the routes now actively read, and the same input class on a direct es_from_pearson_r() call silently returns the balanced answer with n_nexp = -20.

**Evidence.** convert_df(data.frame(study_id='A', pearson_r=0.28, n_sample=100, n_exp=120), measure='g') -> Error in metafor::conv.2x2(x2i = chisq, ni = n_sample, n1i = n_exp, n2i = n_cases, ...): One or more marginal counts are larger than the sample sizes. Same with cohen_d=0.5; with means_sd (n_exp=120, n_nexp=50); and with correct_inputs=FALSE. Direct: es_from_chisq(chisq=NA, n_sample=100, n_exp=120, n_cases=40), es_from_phi(...), es_from_chisq_pval(...) all error. Traceback: convert_df -> with -> es_from_chisq -> metafor::conv.2x2 -> stop. By contrast n_exp=90, n_nexp=80, n_sample=100 runs and gets the V15 [UNUSUAL] flag.

**Expected.** The run completes; the offending row gets a Tier-1 '[INVALID] Inconsistent input: n_exp > n_sample' (NA under correct_inputs = TRUE, preserved + flagged otherwise) and the chi-square/phi routes return NA cells for that row instead of erroring.

**Fix.** (1) Add n_exp/n_sample and n_nexp/n_sample to the part-total pairs in .validate_input_data(). (2) In es_from_chisq()/es_from_chisq_pval()/es_from_phi(), call metafor::conv.2x2() only on rows with a non-NA statistic and n_exp <= n_sample & n_cases <= n_sample (or wrap the call in tryCatch returning NA cells), so direct callers cannot crash either.

Repro: `audit/repro-2026-09-07/diff-uncommitted/s8b_crash_nexp_gt_nsample.R`

### convert_df() aborts the entire run when n_exp (or n_nexp) exceeds n_sample: metafor::conv.2x2() raises a hard error from es_from_phi/es_from_chisq even when phi and chisq are all-NA
`R/es_from_PHI_CHISQ.R` (line 147) — crash — found by `convert-df-smoke-fuzz`

**Verdict.** CONFIRMED; the same crash as the n_exp > n_sample finding above, found independently by the pipeline fuzz auditor.

**Claim.** es_from_phi(), es_from_chisq() and es_from_chisq_pval() pass n_sample / n_exp / n_cases straight to metafor::conv.2x2(), which stop()s with 'One or more marginal counts are larger than the sample sizes.' whenever n_exp > n_sample or n_cases > n_sample. convert_df() calls these routes unconditionally for every measure, so a single row with n_exp > n_sample aborts the whole data.frame - including rows that are perfectly valid, and including datasets that contain no phi and no chi-square column at all. The code already guards the sibling case (|phi| > 1) with the comment 'raises a HARD ERROR that would abort the whole convert_df() run (violating the one-bad-cell-cannot-abort rule)'; the marginal-count case was left unguarded. n_exp > n_sample is not one of the six part/total pairs Tier-1 validation NA's, and CLAUDE.md documents n_exp + n_nexp != n_sample as legitimate (V15, [UNUSUAL], warn only, data preserved) - so the package deliberately preserves the input that then crashes it. correct_inputs = FALSE does not help; under that mode a plain negative sample size aborts the run the same way.

**Evidence.** d <- data.frame(study_id='S1', n_exp=174, n_nexp=368, mean_exp=16.6, mean_sd_exp=11.6,
                mean_nexp=16.7, mean_sd_nexp=6.9, n_cases=62, n_sample=153)
convert_df(d, measure='g', verbose=FALSE)
#> Error in metafor::conv.2x2(...): One or more marginal counts are larger than the sample sizes.
# with a second, entirely ordinary row appended the whole run still dies with the same message
# correct_inputs = FALSE: same abort
# direct route calls:
es_from_phi(phi=0.3, n_sample=100, n_cases=20, n_exp=150)    #> same error
es_from_chisq(chisq=4.21, n_sample=78, n_cases=51, n_exp=90) #> same error
# and the raising call is made with an all-NA statistic:
metafor::conv.2x2(x2i=NA_real_, ni=153, n1i=174, n2i=62, correct=FALSE) #> same error
# contrast: n_cases > n_sample IS caught (part>total -> NA) and the run completes.

# Second manifestation, correct_inputs = FALSE (documented as 'values are flagged but PRESERVED'):
d <- data.frame(study_id=c('S1','S2'), n_exp=c(-5,60), n_nexp=c(50,60), mean_exp=c(10,11),
                mean_sd_exp=c(2,2), mean_nexp=c(12,13), mean_sd_nexp=c(2,2),
                n_cases=c(20,25), n_sample=c(100,120))
convert_df(d, measure='g', correct_inputs=TRUE)  #> ran OK
convert_df(d, measure='g', correct_inputs=FALSE) #> Error: One or more sample sizes or marginal counts are negative.
# (repro: .../t_negn.R)
# In the random fuzz this single defect produced 108 of the 152 incidents in the first sweep,
# across 24 of the 26 measures, i.e. it is reachable from any measure.

**Expected.** A row with inconsistent margins should degrade to NA for the phi/chisq routes (the contract stated in R/es_from_PHI_CHISQ.R:137-141 and R/internal_flags.R:682-685), leaving every other route and every other row untouched. metafor::conv.2x2 is behaving as documented; the defect is the missing guard in metaConvert.

**Fix.** In es_from_phi(), es_from_chisq() and es_from_chisq_pval(), before the conv.2x2() call, NA out the margins of any row where n_exp > n_sample, n_cases > n_sample, or any of them is negative (mirror the existing phi_valid guard): bad <- !is.na(n_sample) & ((!is.na(n_exp) & (n_exp > n_sample | n_exp < 0)) | (!is.na(n_cases) & (n_cases > n_sample | n_cases < 0))); n_exp[bad] <- n_cases[bad] <- NA. Better still, wrap the conv.2x2() call in tryCatch() returning all-NA cells so no future metafor stop() can abort a convert_df() run.

Repro: `audit/repro-2026-09-07/convert-df-smoke-fuzz/repro_conv2x2_abort.R`

### user_es correlation branch still back-fills the missing arm as n_sample/2 (NEWS says it was fixed; the pinning test is vacuous)
`R/es_from_USER.R` (line 303) — wrong-number — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: user r with n_sample = 100, n_exp = 20 gives d = 0.4969 vs 0.5356 from es_from_pearson_r() on the same design). Filed twice; fix once.

**Claim.** In .dispatch_user_conversion() the 'r' (lines 302-304) and 'z' (lines 345-347) cases compute n_e/n_ne as n_s/2 when one arm is NA, and hand transf.rtod() arm sizes only when BOTH arms are supplied. A user r with n_sample=100, n_exp=20, n_nexp=NA is therefore inverted at 50/50 with df = 20+50-2 = 68, giving g = 0.4619 (se 0.1590) where the same design entered as 20/80 gives g = 0.5000 (se 0.1701). NEWS.md 2.0.1 states the n_sample-with-one-arm fix 'Affects ... the user_es_* correlation branch'. The test added for it (tests/testthat/test-audit-round3-fixes.R, df3 block) passes only because without user_se_crude both rows come back NA and expect_equal(NA, NA) succeeds.

**Evidence.** df <- data.frame(study_id=c('A','B'), user_es_original_measure_crude='r', user_es_crude=0.2829377771, user_se_crude=(1-0.2829377771^2)/sqrt(99), n_sample=100, n_exp=c(20,20), n_nexp=c(NA,80)); summary(convert_df(df, measure='g')) -> es_crude 0.4618794 / 0.5000000, se_crude 0.1590376 / 0.1700584. Same with original measure 'z': 0.4618794 vs 0.5000000. Without user_se_crude (the test's df3) both rows are NA. Reference: es_from_pearson_r(pearson_r=r, n_exp=20, n_nexp=80)$g = 0.5 = metafor::transf.rtod(r, n1i=20, n2i=80); es_from_pearson_r(pearson_r=r, n_sample=100, n_exp=20)$g = 0.5 after this diff.

**Expected.** g = 0.5000, se = 0.1701 (metafor::transf.rtod at the 20/80 split, J on df = 98), identical to the row entered with both arms and to es_from_pearson_r() after the same fix.

**Fix.** In both the 'r' and 'z' cases of .dispatch_user_conversion(), before n_e/n_ne are built: n_nexp <- ifelse(is.na(n_nexp) & !is.na(n_sample) & !is.na(n_exp), n_sample - n_exp, n_nexp); n_exp <- ifelse(is.na(n_exp) & !is.na(n_sample) & !is.na(n_nexp), n_sample - n_nexp, n_exp) (the two lines added to es_from_pearson_r() and .es_from_d()). Give the df3 test a user_se_crude so it can fail.

Repro: `audit/repro-2026-09-07/diff-uncommitted/s2c_user_r_branch.R`

### logor/logrr/logirr/loghr entered with a log-scale CI containing a non-positive bound: SE silently set to NA, row dropped from the pool
`R/es_from_USER.R` (line 771) — silent-na — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced: logor/logrr/logirr/loghr with CI [-0.2, 0.8] returns se = NA and the row is dropped; expected 0.2551). The NEWS 2.0.1 non-positive-bound guard is meant for the natural-scale ratios and was applied to the log-scale types, where a negative bound is normal.

**Claim.** ratio_ci_bad includes the log-scale types logor/logrr/logirr/loghr and refuses the SE whenever a CI bound is <= 0. On the log scale a negative bound is the ordinary non-significant case, so every logOR/logRR/logIRR/logHR entered with a CI crossing 0 and no SE leaves the pool with no flag. The 2.0.1 fix this block implements targets NATURAL-scale ratios with a bound at 0.

**Evidence.** es_from_user_crude(user_es_original_measure_crude='logor', user_es_crude=0.3, user_ci_lo_crude=-0.2, user_ci_up_crude=0.8, user_es_target_measure_crude='logor') -> logor_se = NA (identical for logrr, logirr, loghr, for CI-only, and for es_from_user_adj). With bounds [0.1, 0.9] -> se = 0.2040854 (correct). convert_df(measure='or') on the [-0.2, 0.8] row: es_crude = NA, 'Missing ES in input rows: 1'. The same interval entered as 'or' with exp() bounds returns es = 1.3499, se = 0.2551067.

**Expected.** se = (0.8 - (-0.2)) / (2 * 1.96) = 0.2551067 on the log scale; NEWS 2.0.1 ('A ratio effect size entered through user_es_* with a non-positive confidence bound') describes log(0) on natural-scale bounds only.

**Fix.** Restrict ratio_ci_bad to the NATURAL-scale types as entered (keep a copy of tolower(user_es_original_measure_*) before the ratio_from_ci relabelling and test that copy %in% c('or','rr','irr','hr')), in both es_from_user_crude() (line 771) and es_from_user_adj() (line 1149); add a regression test with a log-scale CI crossing 0.

Repro: `audit/repro-2026-09-07/user-input-route/probe_logor_ci.R`

### User r/z with n_sample + one arm size still inverts at a balanced split (d 7% low, CI on df 68 not 98) although NEWS 2.0.1 states the user_es_* correlation branch was fixed
`R/es_from_USER.R` (line 299) — doc-mismatch — found by `user-input-route`

**Verdict.** CONFIRMED; same defect as the user_es correlation-branch finding above.

**Claim.** The 'r' and 'z' branches back-fill the missing arm as n_sample/2 (n_ne <- ifelse(!is.na(n_nexp), n_nexp, n_s/2)) instead of n_sample - n_exp, and hand arm sizes to .cor_to_smd_vec() only when both were supplied. A row with r + n_sample = 100 + n_exp = 20 is therefore inverted at 50/50 (d = 0.4969) with the CI built on 20 + 50 - 2 = 68 df, while es_from_pearson_r() with the same inputs now returns the 20/80 inversion (d = 0.5356, df 98). NEWS.md (2.0.1, 'n_sample together with one arm size') lists 'the user_es_* correlation branch' among the fixed routes.

**Evidence.** r_se <- (1-0.09)/sqrt(99). es_from_user_crude('r', 0.3, r_se, target='d', n_sample=100, n_exp=20) -> d=0.4968783 d_se=0.1606857 d_ci_lo=0.1762351; same with n_exp=20, n_nexp=80 -> d=0.5356126 d_ci_lo=0.1966284; es_from_pearson_r(0.3, n_sample=100, n_exp=20) -> d=0.5356126 d_ci_lo=0.1966284. 'z' branch: 0.4968783 vs 0.5356126. convert_df(measure='d'): row (n_sample=100, n_exp=20) es_crude=0.4968783, row (20/80) es_crude=0.5356126.

**Expected.** d = 0.5356126 (metafor::transf.rtod with n1i = 20, n2i = 80, the .rtod_delta() path) with the CI on n_sample - 2 df, identical to es_from_pearson_r() and to the both-arms entry, as NEWS.md claims.

**Fix.** In the 'r' and 'z' branches, fill the missing arm as .es_from_d() does (n_nexp <- n_sample - n_exp when one arm is known; n_sample/2 only when both are missing) and pass the filled arms to .cor_to_smd_vec() whenever both are then known; or correct NEWS.md to say the user branch is not covered.

Repro: `audit/repro-2026-09-07/user-input-route/probe_r_arm.R`

### User NNT with a CI: SE and CI-only point estimate are read on the NNT scale (arithmetic half-width / midpoint), not on the RD scale the package itself uses to build NNT intervals
`R/es_from_USER.R` (line 671) — scale — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced: NNT = 10 with CI [6, 30] yields nnt_se 6.12 and rd_se 0.0612, where reading the interval on the RD scale gives rd_se 0.0340 and nnt_se 3.40; the CI-only point estimate 18 is the arithmetic midpoint). Kept major because it is the default user-input path for measure = 'nnt'.

**Claim.** An NNT interval is the inverse of an RD interval (Altman 1998) and is asymmetric on the NNT scale. The generic CI block takes (up - lo)/(2*1.96) as nnt_se and (up + lo)/2 as the point estimate, so NNT 10 [6, 30] gets nnt_se = 6.12 (rd_se = 0.061, rd CI [-0.02, 0.22]) where the RD-scale reading gives 3.40 (rd_se 0.034), and a CI-only entry returns NNT = 18 instead of 10. The package's own es_from_rd_se(rd = 0.1, rd_se = 0.034) builds exactly NNT 10 [6, 30], so the round trip is broken. The or/rr/irr/hr block already applies the analogous log-scale reading.

**Evidence.** es_from_user_crude('nnt', user_es_crude=10, user_ci_lo_crude=6, user_ci_up_crude=30, target='nnt') -> nnt=10 nnt_se=6.122561 rd=0.1 rd_se=0.06122561 rd_ci=[-0.02, 0.22]. CI-only -> nnt=18 nnt_se=6.122561 rd=0.05555556 rd_se=0.01889679. Reference: rd bounds [1/30, 1/6] -> rd_se=(1/6-1/30)/3.92=0.03401423, centre 0.1 -> nnt=10, nnt_se=rd_se/rd^2=3.401423; es_from_rd_se(0.1, 0.03401423) -> nnt=10 nnt_se=3.401423 nnt_ci=[6, 30]. convert_df(measure='nnt'): es+CI row se_crude=6.12, CI-only row es_crude=18; measure='rd': CI-only row es_crude=0.0556 se_crude=0.0189.

**Expected.** nnt_se = 3.401423 and, for a CI-only entry, nnt = 10 (RD-scale centre), matching es_from_rd_se(); the reported bounds [6, 30] kept.

**Fix.** Add an 'nnt' block beside ratio_from_ci in both routes: when both bounds share a sign, rd_lo = 1/up, rd_up = 1/lo; se_val (when user_se is NA) = (rd_up - rd_lo)/(2*1.96) * nnt^2 with nnt = user es or 2/(rd_lo + rd_up); leave the preserved-CI logic as is. Add a test asserting the es_from_rd_se() round trip.

Repro: `audit/repro-2026-09-07/user-input-route/probe_nnt_ci.R`

### measure = or/rr/irr/hr: an unrecognised or blank user_es_original_measure_* writes the natural-scale value into the log column; summary() reports OR 12.18 for an entered 2.5, and a blank type raises no warning at all
`R/es_from_USER.R` (line 834) — scale — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced: an unrecognised type 'ror' under measure = 'or' writes 2.5 into the log column and summary() shows OR = 12.18; a warning is printed but the number reaches the pool).

**Claim.** convert_df() normalises measure = 'or' to 'logor' (and rr/irr/hr likewise) before calling es_from_user_crude(), so the passthrough target column is the log-scale one. A value with a misspelt type ('ror') or a blank type is copied unconverted into logor (2.5) together with the additive-scale CI-derived SE (5.2 - 1.2)/3.92 = 1.02, and summary() exponentiates: es = 12.18, CI [3.32, 181.27]. The unknown-type warning says 'No conversion applied' (read as 'exported unchanged'), and a blank type produces no warning whatsoever (has_unknown_type is FALSE for NA).

**Evidence.** d <- data.frame(study_id=c('a','b','c'), user_es_original_measure_crude=c('ror',NA,NA), user_es_crude=2.5, user_ci_lo_crude=c(1.2,1.2,NA), user_ci_up_crude=c(5.2,5.2,NA), user_se_crude=c(NA,NA,0.3)); x <- convert_df(d, measure='or'); attr(x,'measure') = 'logor'; summary(x, flags=TRUE): row a es_crude=12.18249 se=1.020427 ci=[3.320117, 181.2722] (only an [INFO] asymmetric-CI note); row c (blank type, es 2.5 + se 0.3) es_crude=12.18249 se=0.3 with no warning or flag. Direct: es_from_user_crude(c('ror',NA), 2.5, ci 1.2/5.2, target='logor') -> logor = 2.5, logor_ci = [1.2, 5.2].

**Expected.** For a log-scale target and a non-log entered type the passthrough cannot be right on any scale: refuse it (NA + warning, as .user_passthrough_blocked() does for alpha/icc/prop/omega under a non-identity transform) or log-transform when the requested measure is the natural-scale or/rr/irr/hr; warn on a blank type carrying a value.

**Fix.** Extend .user_passthrough_blocked() (or a sibling) to targets logor/logrr/logirr/loghr when orig_type is not a known type: set NA and warn that the value must be typed 'or'/'logor' etc.; include NA types in the unknown-type warning when es_val is non-NA. Both routes.

Repro: `audit/repro-2026-09-07/user-input-route/probe_passthrough2.R`

### es_from_user_crude()/_adj() discard the standard error of any logor/logrr/logirr/loghr row whose log-scale CI has a bound <= 0
`R/es_from_USER.R` (line 775) — silent-na — found by `diff-committed-routes`

**Verdict.** CONFIRMED; the same defect as the user-input log-scale CI finding above, found independently by a second auditor working from the committed diff, which additionally identifies the introducing commit (251ce3f) and the twin in es_from_user_adj(). All three test intervals have width 1.4 and only the all-positive one keeps its SE of 0.3571494.

**Claim.** The `ratio_ci_bad` guard added in commit 251ce3f (intended to refuse a NATURAL-scale ratio CI containing a non-positive bound, where log() is undefined) also matches the four LOG-scale measures logor/logrr/logirr/loghr, whose ES and CI are entered on the log scale, where bounds <= 0 are entirely ordinary (any non-significant or protective effect). Such a row loses its standard error, so es and se come back NA and the study is dropped from the pool with no flag saying why. This is a regression: before this commit the generic CI->SE fallback produced the correct log-scale SE for these rows. The same code exists verbatim in es_from_user_adj().

**Evidence.** es_from_user_crude(user_es_original_measure_crude = rep('logor',3), user_es_target_measure_crude = rep('logor',3), user_es_crude = c(0.5,0.5,-0.7), user_se_crude = c(NA,NA,NA), user_ci_lo_crude = c(-0.2,0.1,-1.4), user_ci_up_crude = c(1.2,1.5,0.0), n_exp = rep(100,3), n_nexp = rep(100,3))
  logor  logor_se logor_ci_lo logor_ci_up
1   0.5        NA        -0.2         1.2
2   0.5 0.3571494         0.1         1.5
3  -0.7        NA        -1.4         0.0
All three intervals have identical width 1.4, so the correct SE is 1.4/(2*qnorm(.975)) = 0.3571494 for all three; only row 2 (both bounds > 0) keeps it.
Through convert_df(measure = 'logor'):
    es_crude  se_crude info_used_crude        study   flags_crude
1         NA        NA            <NA>   spans_zero   (empty)
2  0.5000000 0.3571494 user_input_crude all_positive  [INFO] Asymmetric CI ...
es_from_user_adj() with logrr and CI [-0.9, 0.3] likewise returns logrr_se = NA while [0.1, 0.5] returns 0.1020427.

**Expected.** logor/logrr/logirr/loghr rows carry ES and CI on the log scale -- the route's own behaviour on row 2 confirms it, since no log() is applied to the bounds and the generic (up-lo)/(2*1.96) fallback is used as-is. A bound <= 0 is therefore legal there and the SE is 0.3571494. Only the natural-scale ratio types or/rr/irr/hr can have a non-positive bound that makes the log-scale SE undefined, which is exactly what the commit message and the surrounding source comment describe ('or = 2 with CI [0, 4.5]'). ?es_from_user_crude states the automatic log-transformation applies to 'the or/rr/irr/hr measures'.

**Fix.** Restrict `ratio_ci_bad` to the natural-scale types: `orig_type %in% c('or','rr','irr','hr')`, dropping 'logor','logrr','logirr','loghr' from the list (both in es_from_user_crude() and es_from_user_adj()). Rows entered as or/rr/irr/hr with a valid positive CI have already had orig_type rewritten to logor/... by the ratio_from_ci block above, and their user_ci_lo/up are positive, so they are not re-matched anyway.

Repro: `audit/repro-2026-09-07/diff-committed-routes/repro_logor_ci.R`

### es_from_cases_time(): a scalar baseline_rate is not recycled -- every row gets row 1's rate difference, SE and NNT
`R/es_from_stand_IRR.R` (line 101) — vectorisation — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: rows 2-3 get row 1's rate difference, SE and NNT). Direct-call only; es_from_rr_se recycles a scalar baseline_risk correctly.

**Claim.** provided_baseline <- !is.na(baseline_rate) has length 1 when baseline_rate is a scalar, and ird / ird_se are built with ifelse(provided_baseline, ...), which returns a result the length of its TEST. With vector counts and a scalar baseline_rate, ird and ird_se are therefore length 1 and get recycled by the data.frame assignment, so rows 2..n silently receive row 1's IRD, SE and NNT. Same bug class as the g_se defect fixed in 2.0.1 (NEWS: 'the variance selection is an ifelse(), which returns a result the length of its test'). convert_df() is unaffected (columns are full length); direct callers (the route is exported and documented, and metaumbrella calls routes directly) get wrong numbers with no warning.

**Evidence.** es_from_cases_time(n_cases_exp = c(20, 10, 30), n_cases_nexp = c(40, 40, 40), time_exp = 100, time_nexp = 100, baseline_rate = 0.4) returns rd = 0.2 / 0.2 / 0.2, rd_se = 0.0548 / 0.0548 / 0.0548, nnt = 5 / 5 / 5, while the same call with baseline_rate = rep(0.4, 3) returns rd = 0.2 / 0.3 / 0.1, rd_se = 0.0548 / 0.0354 / 0.0725, nnt = 5 / 3.33 / 10, which equal the hand formulas ird = br(1 - IRR), se = br * IRR * sqrt(1/a + 1/c) for every row. logirr is correct on all three rows (-0.693 / -1.386 / -0.288), so only the rate-difference/NNT block is broken. es_from_rr_se(rr = c(0.5, 0.25, 0.75), logrr_se = 0.2, baseline_risk = 0.4) recycles correctly (rd 0.2 / 0.3 / 0.1).

**Expected.** Row-wise ird = baseline_rate * (1 - IRR_i) and ird_se = baseline_rate * IRR_i * logirr_se_i for every row (Mayne et al. 2006 delta method, as documented in @details), i.e. the rep(0.4, 3) output.

**Fix.** Recycle baseline_rate to length(n_cases_exp) before use, e.g. if (length(baseline_rate) == 1L) baseline_rate <- rep(baseline_rate, length(n_cases_exp)) and stop on any other mismatched length (the es_from_or_se() reverse_or idiom), so provided_baseline is full length. Add a test with vector counts and a scalar baseline_rate.

Repro: `audit/repro-2026-09-07/or-rr-rd-irr-standalone/repro_cases_time.R`

### es_from_cases_time(): a scalar baseline_rate collapses rd, rd_se, nnt and nnt_se onto row 1 for every row
`R/es_from_stand_IRR.R` (line 106) — vectorisation — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED; the same defect as the es_from_cases_time recycling finding above, filed independently by the fuzz auditor.

**Claim.** provided_baseline <- !is.na(baseline_rate) is length 1 when baseline_rate is supplied as a scalar (the natural call: one externally known control-arm incidence rate for a whole review). The two ifelse() calls that select on it — ird <- ifelse(provided_baseline, baseline_rate*(1-irr), ...) and ird_se <- ifelse(provided_baseline, ...) — therefore return LENGTH-1 vectors, recycled into es$rd / es$rd_se / es$nnt / es$nnt_se. Every row is given row 1's rate difference and NNT while logirr and logirr_se stay correctly per-row, so the row looks healthy and the person-time NNT is wrong for every study but the first. No test passes a scalar baseline_rate with vector counts.

**Evidence.** B <- list(n_cases_exp=c(10,12,14,16,18), n_cases_nexp=c(20,25,30,35,40),
          time_exp=c(500,600,700,800,900), time_nexp=c(500,600,700,800,900))
do.call(es_from_cases_time, c(B, list(baseline_rate = rep(.04,5))))   # length-5 vector
  nnt    50.000000 48.076923 46.875000 46.052632 45.454545
  nnt_se 19.364917 15.585287 13.275504 11.703396 10.555405
  rd     0.0200000 0.0208000 0.0213333 0.0217143 0.0220000
do.call(es_from_cases_time, c(B, list(baseline_rate = .04)))          # same value, scalar
  nnt    50 50 50 50 50
  nnt_se 19.364917 19.364917 19.364917 19.364917 19.364917
  rd     0.02 0.02 0.02 0.02 0.02
logirr is identical and correct in both calls (-0.69315 -0.73397 -0.76214 -0.78276 -0.79851).
Hand check of row 2 against the route's own @details (Mayne et al. 2006): IRD = baseline_rate*(1-IRR) = .04*(1-exp(-0.73396918)) = 0.0208, NNT = 1/0.0208 = 48.0769 — the vector answer.

**Expected.** IRD = baseline_rate * (1 - IRR) per row and NNT = 1/IRD, so rows 2-5 must be 48.0769 / 46.875 / 46.0526 / 45.4545. A scalar argument must recycle, which is the package's own convention (.arm_direction_flag(), es_from_pearson_r(), and the scalar-baseline_risk behaviour of es_from_or_se/es_from_rr_se/es_from_rd_se, all of which recycle correctly).

**Fix.** Recycle immediately after the missing() branch: baseline_rate <- rep_len(baseline_rate, length(n_cases_exp)) (erroring on a length that is neither 1 nor n), so provided_baseline and both ifelse() selectors are full length.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/recycle_cases2.R`

### es_from_or() imputes logor_se from the flat case/control enumeration (1.08x-1.61x too wide) even when n_exp/n_nexp make the 2x2 exactly identified — the same call already solves that table for its own logrr
`R/es_from_stand_OR.R` (line 792) — wrong-se — found by `cross-route-consistency-binary-cor`

**Verdict.** CONFIRMED (reproduced on five tables: the imputed SE is 1.08x to 1.61x the exact SE of the very table the RR conversion solves for, so the same row carries two mutually inconsistent precisions).

**Claim.** es_from_or() builds its imputed SE with .se_from_or(), which reads only (or, n_cases, n_controls) and averages Var(logOR) over every table compatible with that ONE margin pair. When the caller also supplies n_exp/n_nexp the table is uniquely determined, and the same function call already solves it exactly (via .or_to_rr -> .estimate_n_from_or_and_n_cases -> .solve_2x2_from_or) to produce a logrr correct to 10 digits. The SE nonetheless comes from the enumeration and is 1.08x-1.61x too wide, so the study receives 39%-86% of its correct inverse-variance weight. The @note presents the inflation as inherent to having 'no reported uncertainty to work from'; on these rows it is not inherent, and the correct SE is already computed inside the call.

**Evidence.** es_from_or(or, n_cases, n_controls, n_sample, n_exp, n_nexp) with all four margins (s16_orse.R):
 table          true SE(logOR)  es_from_or SE  ratio   logrr    solved table -> its exact SE
 30/70/15/85      0.355036       0.531513      1.497   OK      30/15/70/85   -> 0.3550358012
 40/160/20/80     0.306186       0.444515      1.452   OK      40/20/160/80  -> 0.3061862178
 25/75/30/270     0.300617       0.459500      1.529   OK      25/30/75/270  -> 0.3006166502
 180/20/140/60    0.281718       0.452978      1.608   OK      180/140/20/60 -> 0.2817180849
 5/495/2/498      0.839064       0.907812      1.082   OK      5/2/495/498   -> 0.8390639035
The 'solved table' column is metaConvert:::.solve_2x2_from_or(or, n_exp, n_nexp, n_cases) — exactly the table the same es_from_or() call uses for its risk ratio (its logrr matches the truth to machine precision in all five cases); sqrt(sum(1/cells)) on it reproduces the true SE to 10 significant digits.

**Expected.** logor_se = sqrt(1/a + 1/b + 1/c + 1/d) on the solved table: 0.355036 / 0.306186 / 0.300617 / 0.281718 / 0.839064. The enumeration average should be the fallback used only when the table is NOT identified.

**Fix.** In es_from_or(), before calling .se_from_or(), try .solve_2x2_from_or(or, n_exp, n_nexp, n_cases_use) with n_cases_use from n_cases (or n_exp + n_nexp - n_controls); when it returns a table set logor_se = sqrt(sum(1/cells)). Fall back to .se_from_or() only when the solve returns NULL, and scope the @note to unidentified rows.

Repro: `audit/repro-2026-09-07/cross-route-binary-cor/s16_orse.R`

### format_adjusted = "long" (and main_es = FALSE with split_adjusted = TRUE): every cross-row flag runs on ONE pool mixing crude and adjusted estimates — Category H false-fires on 100% of rows and D1 outliers are masked
`R/functions_summary.R` (line 584) — false-flag — found by `convert-df-wiring`

**Verdict.** CONFIRMED (reproduced: 6 of 6 long-format rows carry a duplicate-study_id flag against 0 of 3 in wide format, and a genuine ES outlier flagged in wide format is silently missed in long). The flags a user sees must not depend on a presentation argument.

**Claim.** With split_adjusted = TRUE and format_adjusted = "long", summary() row-binds the crude frame (res1_sub) and the adjusted frame (res2_sub) and then calls .flag_es_quality() ONCE with suffix = "" on the stacked 2n-row result, whereas the wide format calls it twice, once per scope. Every cross-row check (H, D1/D2/D3, G, E4/E6/E7/E8) therefore treats a comparison's crude estimate and its adjusted estimate as two peer studies. Two demonstrated consequences: (a) Category H fires on EVERY row — each comparison's crude row and adjusted row share a study_id, so three studies with three DISTINCT study_ids are each reported as a duplicate of themselves; (b) the D1 IQR pool is widened by the second cluster, so a genuine ES outlier that the wide format flags is silently missed. The cmp_key at internal_flags.R:4515 puts the two scopes into two representatives rather than merging them — right for the main_es = FALSE route view, wrong for a scope split. The same defect appears under main_es = FALSE + split_adjusted = TRUE (9/9 rows flagged) and disappears under split_adjusted = FALSE (0/9).

**Evidence.** (a) d <- data.frame(study_id=c('A','B','C'), n_exp=c(30,40,50), n_nexp=c(30,40,50), mean_exp=c(5,6,7), mean_nexp=c(4,5,6), mean_sd_exp=1, mean_sd_nexp=1, cohen_d_adj=c(0.9,0.8,0.7), n_cov_ancova=2, cov_outcome_r=0.5)
   summary(convert_df(d, measure='g'))                          -> WIDE duplicate-study_id flags: 0 of 3
   summary(convert_df(d, measure='g', format_adjusted='long'))  -> LONG duplicate-study_id flags: 6 of 6
     row 1: "[INFO] Duplicate study_id 'A': row shares study_id with A (row 2) - verify these are independent observations..."
(b) 8 studies, crude g = 1.789, 0.199, 0.207, 0.215, 0.224, 0.232, 0.240, 0.248 and adjusted g ~ 2.0 (cohen_d_adj):
   WIDE  ES-outlier flags: 1 -> "[UNUSUAL] ES outlier, IQR method: g = 1.789 (from means_sd)"
   LONG  ES-outlier flags: 0
(c) main_es=FALSE split_adjusted=TRUE  nrow=9  Duplicate-study_id flags=9
   main_es=FALSE split_adjusted=FALSE nrow=9  Duplicate-study_id flags=0

**Expected.** format_adjusted is a presentation choice. The same comparison seen crude and adjusted is one study, and the two estimates are different estimands that must not share an outlier pool — which is exactly what the wide format does (two calls, one per suffix). The flags a user receives should not change with format_adjusted.

**Fix.** In the long branch, either (i) call .flag_es_quality() separately on res1_sub and res2_sub before the rbind (mirroring the wide branch), or (ii) fold `adjusted_input` into the cross-row group key so H, D1, D2, D3, G and E4 pool within scope — i.e. pass it through .build_group_key()/.by_group() — while leaving cmp_key as it is for the main_es = FALSE route view.

Repro: `audit/repro-2026-09-07/convert-df-wiring/repro_long_crossrow.R`

### Dead guard: a typo'd element in `hierarchy` is silently ignored and a different estimation route is selected
`R/functions_summary.R` (line 400) — missed-flag — found by `convert-df-wiring`

**Verdict.** CONFIRMED (reproduced: 'banana > apple' as a hierarchy selects means_sd silently; the guard evaluates to FALSE because it tests hierarchy == 'hierarchy' and mis-parenthesises length(v > 0)).

**Claim.** The check meant to stop() when `hierarchy` names an input type that does not exist can never fire. It is guarded on `hierarchy == "hierarchy"` — but `hierarchy` holds the hierarchy STRING (e.g. "means_sd > means_se"), never the literal "hierarchy" — and its second conjunct is mis-parenthesised as `length(v > 0)` (the length of a logical vector, always a positive integer) instead of `length(v) > 0`. A user who mistypes a route name therefore silently gets a different effect size, with no error, no warning and no message. The code's own comment states the intent: "warn users if wrong inputs have been indicated in the hierarchy".

**Evidence.** d <- data.frame(study_id='s1', n_exp=20, n_nexp=20, mean_exp=5, mean_nexp=4, mean_sd_exp=1, mean_sd_nexp=1, student_t=3.16)
 summary(convert_df(d, measure='g', es_selected='hierarchy', hierarchy='student_t > means_sd')) -> es_crude = 0.9794045, info_used_crude = 'student_t'
 summary(convert_df(d, measure='g', es_selected='hierarchy', hierarchy='studnt_t > means_sd'))  -> es_crude = 0.9801104, info_used_crude = 'means_sd'   (no condition signalled)
 summary(convert_df(d, measure='g', es_selected='hierarchy', hierarchy='banana > apple'))       -> es_crude = 0.9801104, info_used_crude = 'means_sd'   (no condition signalled)
Direct evaluation of the guard: hierarchy <- 'banana > apple'; ordering_full <- c('banana','apple','means_sd'); list_order <- c('means_sd','student_t');
  isTRUE(hierarchy == 'hierarchy' & length(ordering_full[!ordering_full %in% list_order] > 0))  -> FALSE
  length(v > 0) = 2   vs   length(v) > 0 = TRUE

**Expected.** The stop() message "Watch out! You have indicated elements that do not exist in the hierarchy. Please discard and replace the following elements: ..." should fire whenever an element of the user hierarchy is absent from list_order.

**Fix.** Inside the non-auto branch (where `ordering_raw` is defined), replace the guard with `bad <- setdiff(ordering_raw, list_order); if (length(bad) > 0) stop(...paste(bad, collapse = ' + '))`. Report `ordering_raw`, not `ordering_full` — the latter legitimately contains every route.

Repro: `audit/repro-2026-09-07/convert-df-wiring/p15_hiertypo.R`

### reverse_* / discard / yates_chisq logical columns coded 1/0 or yes/no are silently read as FALSE (sign flip lost, no warning)
`R/internal_check_data.R` (line 305) — sign — found by `columns-registration`

**Verdict.** CONFIRMED (reproduced: reverse_means = TRUE reverses the sign, while 1 and 'yes' leave it unchanged and produce exactly the no-column result, with no warning; the cause is as.logical(as.character(1)) being NA where R's own as.logical(1) is TRUE).

**Claim.** .check_data() casts every registered column to character before as.logical(); as.logical(as.character(1)) is NA, and NA is then set to FALSE. A reverse_means/reverse_d/... column coded 1/0 (the usual Excel/CSV coding) or yes/no therefore drops every requested sign reversal with no message. discard = 1 likewise keeps a row the user asked to drop.

**Evidence.** reverse_means = TRUE -> g = -0.98011 ; reverse_means = 1 -> g = +0.98011 ; reverse_means = "yes" -> g = +0.98011 ; no column at all -> g = +0.98011. convert_df() emits no warning (withCallingHandlers caught none). Root cause shown side by side: as.logical(1) = TRUE but as.logical(as.character(1)) = NA.

**Expected.** A reversal flag written as 1 should reverse the sign (R's own as.logical(1) is TRUE), or the run should warn/stop. The package already accepts "yes"/"Yes"/"remove" for the discard column, so the two vocabularies are inconsistent within one function.

**Fix.** In the logical branch of .check_data() (R/internal_check_data.R:305-313), map the character values case-insensitively: c("1","y","yes","true","t") -> TRUE, c("0","n","no","false","f") -> FALSE, and warn on any other non-NA value instead of silently coercing it to FALSE.

Repro: `audit/repro-2026-09-07/columns-registration/repro_reverse_numeric.R`

### A single NaN cell aborts the whole convert_df() run with "Non-numeric characters ('NaN')"; +Inf is silently dropped with no flag while -Inf is flagged
`R/internal_check_data.R` (line 275) — crash — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED (reproduced: NaN in any registered numeric column aborts with 'Non-numeric characters', under both correct_inputs settings, while NA and Inf in the identical position are handled as missing. is.na(NaN) is TRUE, so the check is testing the wrong predicate).

**Claim.** .check_data() normalises non-finite input through a literal string list — x[x == "inf" | x == "Inf" | x == "INF" | x == "Infinity" | ...] <- NA — which contains "Inf" but not "NaN". A NaN therefore survives to the numeric type check at line 299, where as.numeric("NaN") is NA, so the column is declared to hold non-numeric characters and the run stop()s. That is a hard abort of the entire data frame for one cell, against the convention the package states repeatedly elsewhere (R/es_from_REGRESSION.R: 'a hard stop() would abort the entire run because of one bad cell, against the package's convention that one bad cell cannot abort a convert_df() run'). NaN is what ordinary preprocessing produces (sqrt of a negative variance, 0/0), and the identical sheet with NA in that cell runs fine. The same list also gives the three non-finite doubles three different behaviours: +Inf silently set to NA with NO flag and no warning, -Inf preserved and correctly flagged [INVALID], NaN aborts.

**Evidence.** d <- data.frame(study_id=c("a","b","c"), mean_exp=c(10,10,12), mean_nexp=c(6,6,7),
                mean_sd_pooled=sqrt(c(4,-1,9)), n_exp=c(50,50,60), n_nexp=c(50,50,60))
# sqrt(c(4,-1,9)) = 2 NaN 3
convert_df(d, measure="g", verbose=FALSE)
  Error in .check_data(...) : Non-numeric characters ('NaN') in column 'mean_sd_pooled '. //
the same sheet with NA in place of the NaN:
  study_id es_crude
1        a 1.984648
2        b       NA
3        c 1.656047     <- runs; row 2 is simply unestimated

+Inf / -Inf asymmetry, same sheet, correct_inputs = FALSE:
  mean_sd_pooled[2] = Inf   ->  es NA, flags_crude ""                                     (silent)
  mean_sd_pooled[2] = -Inf  ->  es NA, flags_crude "[INVALID] Negative input: 'mean_sd_pooled' = -Inf"

**Expected.** A NaN cell must behave exactly as an NA cell: the row is left unestimated and the rest of the sheet computes. A +Inf standardiser should raise the same class of [INVALID] flag -Inf raises rather than vanishing without a trace.

**Fix.** Replace the string-equality list with a numeric test applied to the numeric columns after coercion — x[[col]][!is.finite(x[[col]])] <- NA — or at minimum add "NaN"/"nan" to the list and make the line-299 check ignore cells that are already NaN. Emit the existing non-finite flag for +Inf as for -Inf.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/repro_nan_stop.R`

### convert_df() aborts on a NaN cell, reporting it as a 'non-numeric character' - while Inf in the same cell is handled as missing
`R/internal_check_data.R` (line 286) — crash — found by `convert-df-smoke-fuzz`

**Verdict.** CONFIRMED; the same defect as the NaN abort finding above, filed by a second auditor.

**Claim.** .check_data() blanks a documented list of missing-value spellings ('', ' ', 'na', 'NA', 'n/a', 'N/A', 'inf', 'Inf', 'INF', 'infinity', ...) but NOT 'NaN'. A NaN in any registered numeric column therefore survives to the non-numeric-character test, where as.numeric('NaN') is NaN and is.na(NaN) is TRUE, so the column is declared to contain non-numeric characters and the ENTIRE convert_df() run stops. NaN is R's own numeric missing value (is.na(NaN) is TRUE) and arises routinely from user preprocessing (0/0, sqrt of a negative variance, mean of an empty subset); it is not a typo the user can be expected to see. The inconsistency is self-evident: Inf in the same cell is explicitly recognised and treated as missing, and NA in the same cell gives the intended per-row NA - only NaN kills the run. correct_inputs = FALSE does not help.

**Evidence.** d <- data.frame(study_id=c('S1','S2'), n_exp=c(50,60), n_nexp=c(50,60), mean_exp=c(10,11),
                mean_sd_exp=c(NaN,2), mean_nexp=c(12,13), mean_sd_nexp=c(2.2,2.2))
convert_df(d, measure='g', verbose=FALSE)
#> Error: Non-numeric characters ('NaN') in column 'mean_sd_exp '. //
convert_df(d, measure='g', correct_inputs=FALSE)   #> same error

# identical data with NA:  row 1 -> NA, row 2 -> g = -0.9452 (means_sd)   [intended]
# identical data with Inf: row 1 -> NA, row 2 -> g = -0.9452              [intended]
# NaN in n_exp instead:  Error: Non-numeric characters ('NaN') in column 'n_exp '. //
# is.na(NaN) is TRUE, so the user has no signal that NaN differs from NA here.

**Expected.** A NaN cell should behave exactly as NA does (that row's routes return NA, the rest of the dataset unaffected) - the same treatment .check_data() already gives Inf. Aborting a 170-row extraction because one computed cell is NaN also violates the package's stated one-bad-cell-cannot-abort rule (R/es_from_PHI_CHISQ.R:137-141, R/internal_flags.R:682-685).

**Fix.** Add 'NaN' / 'nan' / 'NAN' to the blanking vector in .check_data() (the x[x == '' | x == 'na' | ... ] <- NA line). Equivalently, after coercion treat any value for which is.nan() is TRUE as NA rather than as a parse failure.

Repro: `audit/repro-2026-09-07/convert-df-smoke-fuzz/repro_nan_abort.R`

### Glass's delta (smd_denom = 'glass'/'glass_robust') sign-flips on a negative control-arm SD/SE or a transposed control-arm CI with a healthy positive SE; the input guards protect only the pooled branch and the guard sweep never exercises smd_denom
`R/internal_es_from_d.R` (line 86) — sign — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: Glass d/g sign-flip on a negative control SD/SE or transposed control CI, with a positive SE; reaches summary() under correct_inputs = FALSE with the row flagged [INVALID] but pooled). The pooled-SD path is guarded; the Glass path is not.

**Claim.** .glass_from_means() divides by mean_sd_nexp without .positive_or_na(); es_from_means_ci() computes each arm SE as (ci_up - ci_lo)/(2*qt) instead of via .ci_width(); es_from_means_se() multiplies a raw (possibly negative) SE by sqrt(n). Under the pooled standardiser the SD is squared so all three are harmless, but under smd_denom='glass' or 'glass_robust' a negative control SD, a negative control SE or a transposed control CI returns d, g, r, z and logOR with the wrong sign while g_se, the CI width and md are exactly those of the correct row. This is the failure mode R/internal_guards.R and CLAUDE.md ('Input guards') describe as closed ('md = +4 -> d = -2 with a perfectly healthy-looking positive d_se'), and it survives convert_df(correct_inputs = FALSE, smd_denom = 'glass'), the mode documented as keeping the raw value beside a correct effect size. tests/testthat/test-input-guards.R sweeps es_from_means_sd/se/ci at the default smd_denom only and passes on the current tree.

**Evidence.** Reference es_from_means_sd(2.3,1.2,1.9,0.9,18,31, smd_denom='glass'): d=+0.4444, g=+0.4332, g_se=0.2940, g CI [-0.167, 1.034] (= metafor SMD1). Transposed control CI: es_from_means_ci(2.3, cil1, ciu1, 1.9, ciu2, cil2, 18, 31, smd_denom='glass') -> d=-0.4444, g=-0.4332, g_se=0.2940, g CI [-1.034, +0.167], r=-0.2735, z=-0.2180, logor=-0.8061, md=+0.40 (md keeps its sign). Negative control SE: es_from_means_se(2.3, 1.2/sqrt(18), 1.9, -0.9/sqrt(31), 18, 31, smd_denom='glass') -> d=-0.4444. Negative control SD: es_from_means_sd(2.3,1.2,1.9,-0.9,18,31, smd_denom='glass') -> d=-0.4444. Same three under 'glass_robust' (g_se 0.3755 both ways). Pooled branch on the same transposed CI: d=+0.3926 = reference. Pipeline: convert_df(dat, measure='g', smd_denom='glass', correct_inputs=FALSE) then summary(flags=TRUE): rows 'inverted_ci' and 'neg_sd' give es_crude=-0.43322417, se_crude=0.29404577, CI [-1.034, 0.167] beside the correct row's +0.43322417; the [INVALID] flag names the input but the pooled ES is wrong-signed. test-input-guards.R: all assertions pass on this tree.

**Expected.** The transposed-CI row should return the same Glass delta as the correctly ordered interval (+0.4444 / +0.4332; .ci_width contract: 'a transposed interval is the same interval') and the negative SD/SE rows should return NA (.positive_or_na contract), as the pooled branch and every route in the guard sweep already do. Reference: R/internal_guards.R contract; metafor escalc(measure='SMD1') on the correct inputs = +0.4332.

**Fix.** (1) es_from_means_ci(): se_exp <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp)/(2*qt(.975, n_exp-1)), same for nexp. (2) es_from_means_se(): apply .positive_or_na() to mean_se_exp / mean_se_nexp before sqrt(n). (3) .glass_from_means() (or the top of es_from_means_sd()): apply .positive_or_na() to mean_sd_nexp (and mean_sd_exp for the SMD1H variance). (4) Add smd_denom='glass' and 'glass_robust' variants of es_from_means_sd/se/ci to the B list in tests/testthat/test-input-guards.R.

Repro: `audit/repro-2026-09-07/endpoint-two-group/probe6_glass_guard.R`

### Tier-1 bounded-column check (V11) omits pt_bis_r: an out-of-range point-biserial correlation (|r| > 1) is silently dropped to NA with no flag, no input_validation entry and a misleading 'No partial input data found' guidance, while pearson_r / spearman_r / phi are caught
`R/internal_flags.R` (line 681) — missed-flag — found by `correlations-regression`

**Verdict.** CONFIRMED (reproduced: pt_bis_r = 1.2 gives es = Inf with a generic non-finite flag instead of the out-of-range flag pearson_r/spearman_r get; pt_bis_r is missing from .bounded_columns).

**Claim.** .bounded_columns lists pearson_r, spearman_r, phi, r_pre_post_* and cov_outcome_r with [-1, 1] bounds but not pt_bis_r. es_from_pt_bis_r() computes d = r sqrt(h)/sqrt(1 - r^2), so |r| > 1 gives NaN (an R warning only). In convert_df() the row loses its ES with an empty flags column and an empty attr(res, 'input_validation'); under correct_inputs = FALSE the value is neither preserved nor flagged either. The identical value entered as pearson_r raises '[INVALID] Out-of-range correlation ... set to missing'.

**Evidence.** d <- data.frame(study_id=c('A','B','C'), pt_bis_r=c(1.2, -1.5, 0.3), n_exp=30, n_nexp=30)
r <- convert_df(d, measure='d'); attr(r,'input_validation') -> c('', '', '')
summary(r, flags=TRUE, guidance=TRUE): A es NA, flags '', guidance 'No partial input data found. See data_extraction_sheet() for required columns.'; B same; C 0.618.
Same values as pearson_r: '[INVALID] Out-of-range correlation: 'pearson_r' = 1.2 (valid: [-1, 1]), set to missing'.
correct_inputs = FALSE: es NA, flags '' (value neither preserved nor flagged).

**Expected.** '[INVALID] Out-of-range correlation: 'pt_bis_r' = 1.2 (valid: [-1, 1]), set to missing' under correct_inputs = TRUE, or the value preserved and flagged under correct_inputs = FALSE, exactly as V11 does for pearson_r / spearman_r / phi.

**Fix.** Add list(col = 'pt_bis_r', lo = -1, up = 1, label = 'correlation') to .bounded_columns in R/internal_flags.R, and a direct-call guard in es_from_pt_bis_r() (|r| >= 1 -> NA; r = 1 currently returns d = Inf, se = Inf).

Repro: `audit/repro-2026-09-07/correlations-regression/probe8_ptbis_bounds.R`

### A6 takes its t-df from n_sample, not from the arm sizes the d/g CI was built on: a legitimate multi-arm n_sample makes A6 fire [DISCORDANT] on the package's own interval
`R/internal_flags.R` (line 2833) — false-flag — found by `flags-tier2-a`

**Verdict.** CONFIRMED (reproduced: the identical g row with identical CI is silent without n_sample and [DISCORDANT] with n_sample = 100 from a multi-arm trial; A6 expects 2*qt(.975, 98)*se = 2.403 where the route built 2*qt(.975, 8)*se = 2.793). Fires alongside the legitimate V15 note, so it reads as corroboration of a real problem when it is an artefact.

**Claim.** .flag_es_quality() builds n_total as ifelse(!is.na(n_sample), n_sample, n_exp + n_nexp), and A6 uses n_total - 2 as the t df for d/g. But .es_from_d() builds the two-group d/g interval on qt(.975, n_exp + n_nexp - 2). Tier-1 V15 explicitly documents that n_exp + n_nexp != n_sample is 'routinely legitimate' (a two-arm comparison out of a multi-arm trial, or an ITT n_sample beside a per-protocol arm pair). On exactly those rows A6 compares a correct interval against a df it was never built on and emits [DISCORDANT]. md is protected by the P6 Welch band (which reads n_exp/n_nexp) and dw/gw by the within-measure branch (which reads n_exp); d and g are not.

**Evidence.** Same two arms (5 + 5, means 5 vs 3, SDs 2), three rows differing only in n_sample:
  no n_sample   es=0.90270 se=0.60555 ci=[-0.49370, 2.29911] -> (none)
  n_sample = 10 es=0.90270 se=0.60555 ci=[-0.49370, 2.29911] -> (none)
  n_sample = 100 es=0.90270 se=0.60555 ci=[-0.49370, 2.29911] ->
    [UNUSUAL] Sample size mismatch: n_exp + n_nexp = 10 != n_sample = 100. Often legitimate (multi-arm trial, or n_sample is an analysis subset) ... ;
    [DISCORDANT] CI width inconsistent with SE: expected 2.403, actual 2.793 (from means_sd)
The CI width is byte-identical (2.7928099341) in all three; only the flag changes.
The route's own construction confirms the emitted width is right:
  es_from_means_sd(mean_exp=5, mean_nexp=3, mean_sd_exp=2, mean_sd_nexp=2, n_exp=5, n_nexp=5)
  g = 0.902703, g_se = 0.605552, 2*qt(.975, 8)*g_se = 2.792810 (the emitted width)
  2*qt(.975, 98)*g_se = 2.403396 (what A6 expects once n_sample = 100)
measure="d" fires identically (expected 2.662, actual 3.094); measure="md" does not (P6 band).
False-positive window over a grid (f5b.R): fires for every arm total <= 12 at any n_sample >= 30, up to arm total 16 at n_sample >= 50, 20 at >= 100, 24 at >= 200.

**Expected.** Silence. A6 must expect the df the route actually used; for the two-group SMD measures that is n_exp + n_nexp - 2 whenever both arm sizes are present, regardless of n_sample (see .es_from_d in R/internal_es_from_d.R).

**Fix.** In .flag_numeric_integrity(), for measure in c("d","g") (and the "r" qt branch) prefer the arm total for the t df: n_arm <- n_exp_i + n_nexp_i; if (!is.na(n_arm) && n_arm > 4) { t_df <- n_arm - 2; n_eff <- n_arm } else if (!is.na(n_i) && n_i > 4) ... . Alternatively accept both df as a band, as P6 already does for md. This changes only the EXPECTATION, never an emitted number.

Repro: `audit/repro-2026-09-07/flags-tier2-a/f5_a6_nsample.R`

### flag_options validation types outlier_min_deviation against its NULL default, so the documented numeric override is rejected and a character value is accepted
`R/internal_flags.R` (line 170) — api — found by `flags-tier2-a`

**Verdict.** CONFIRMED (reproduced: outlier_min_deviation = 0.2 is rejected with a wrong-type warning and the default is used; injecting 0.2 directly into .flag_cross_row_outliers() produces the intended flag, so the option works and only the validator refuses it).

**Claim.** outlier_min_deviation is the only numeric threshold whose default is NULL. .validate_flag_options() branches on the DEFAULT's type: is.numeric(NULL) is FALSE, so it falls through to the `is.character(dflt) || is.null(dflt)` arm, which requires a length-1 character. The test is therefore exactly inverted for this option: a valid numeric (the documented use) is warned about as 'the wrong type or length' and DROPPED by the caller, so D1 keeps the measure default and the user's tuning silently has no effect; a character is accepted and reaches the D1 comparison, where `abs(dev) >= "nonsense"` is a string comparison that silently disables D1.

**Evidence.** 8-study g pool (7 rows near 0.30, one at 0.90, se 0.14).
  metaConvert:::.validate_flag_options(list(outlier_min_deviation = 0.2))        -> rejected: outlier_min_deviation
  metaConvert:::.validate_flag_options(list(outlier_min_deviation = "nonsense")) -> rejected: (none)
  metaConvert:::.validate_flag_options(list(smd_max = 0.2))                      -> rejected: (none)
End-to-end summary(flags = TRUE, flag_options = list(outlier_min_deviation = 0.2)):
  WARNING: flag_options value(s) of the wrong type or length: 'outlier_min_deviation'. ... The default is used instead.
  D1 outlier flag on row 8? FALSE     flags row8: (none)
The option demonstrably works once it reaches the check, so the loss is entirely in validation:
  o <- metaConvert:::.default_flag_options(); o$outlier_min_deviation <- 0.2
  metaConvert:::.flag_cross_row_outliers(es, se, o, info_used, measure="g", n_total)[[8]]
  -> "[UNUSUAL] ES outlier, IQR method: g = 0.9 (from user_input_crude)"
  with the default opts -> character(0)

**Expected.** A length-1 finite numeric must be accepted (it is the documented use: CLAUDE.md Category D, and the code comment at R/internal_flags.R:3544 says 'Override per analysis with flag_options$outlier_min_deviation'). A character must be rejected.

**Fix.** Branch on the option, not on the type of its default. Add an explicit arm beside the flag_group one: `else if (identical(nm, "outlier_min_deviation")) is.null(v) || (is.numeric(v) && length(v) == 1L && !is.na(v) && is.finite(v))`. More robustly, keep a small named map of expected types instead of inferring it from the values in .default_flag_options().

Repro: `audit/repro-2026-09-07/flags-tier2-a/f4_outlier_min_dev.R`

### D2 logRR: solved-table and sqrt(N)-fallback rows are mixed in ONE IQR pool, producing false SE-outlier flags on arithmetically exact data (2 of 9 rows on a SAFE pool)
`R/internal_flags.R` (line 3651) — false-flag — found by `validation-set-regression`

**Verdict.** CONFIRMED (reproduced on the SAFE validation pool 40866729, forest pass: two rows carry [UNUSUAL] SE-outlier flags on arithmetically correct data, because rows normalised by the solved table sit at ~1.0 while fallback rows sit on a different scale in the same IQR pool).

**Claim.** In the logRR branch of .flag_cross_row_outliers(), a row whose closed-form Katz solve fails (a >= n_exp or c >= n_nexp, or a missing case margin) falls back to se*sqrt(N)/2. That fallback is on a different scale from the solved rows: se/Katz_SE is ~1.0 by construction, while se*sqrt(N)/2 equals sqrt((1-p)/p) at balanced arms (the code's own comment says so). In a high-event-rate pool the fallback rows land at ~0.09-0.12 while the solved rows sit at ~1.0, so the fallback rows are flagged as SE outliers even when their SE is exactly right. Demonstrated (a) synthetically on seven studies whose SE equals the exact Katz SE of their own 2x2 to 1.2e-15, where the one row with a 100%-event control arm (54/54) is flagged; and (b) on the SAFE validation pool 40866729-SAFE-RR, forest pass, rows 4 (Liu) and 7 (Wang) and team pass row 7, none of which carried any flag in the pool's own saved results/pass_a.xlsx. Liu's reported SE (0.02333) is 1.32x its own Katz SE (0.01772) - entirely ordinary.

**Evidence.** $ Rscript d2_rr_synthetic.R   (spreadsheet-independent; every SE is the exact Katz SE of its own table)
 row            table      rr   se_pkg se_exact D2_solved D2_normalised_se  flag
   1 90/100 vs 92/100 0.97826 0.044505 0.044505      TRUE           1.0000
   5   29/31 vs 26/27 0.97146 0.060409 0.060409      TRUE           1.0000
   6   53/55 vs 46/47 0.98458 0.033892 0.033892      TRUE           1.0000
   7   56/57 vs 54/54 0.98246 0.017700 0.017700     FALSE           0.0932  [UNUSUAL] SE outlier, IQR method: SE = 0.018
package SE == exact Katz SE on every row (max diff = 1.2e-15)

$ Rscript d2_rr_scale_mix.R   (validation pool 40866729-SAFE-RR, forest)
 row author   rr      se     flag
   4    Liu 0.98 0.02333  [UNUSUAL] SE outlier, IQR method: SE = 0.023 (from user_input_crude)
   7   Wang 1.00 0.03065  [UNUSUAL] SE outlier, IQR method: SE = 0.031 (from user_input_crude)
hand recomputation of se_for_iqr reproduces the package exactly:
  Chang 1.00168 | Fu 1.01911 | Gwon 1.00047 | Liu 0.12287(fallback) | Shim 1.02302 |
  Teng 1.00063 | Wang 0.12450(fallback) | Yin 0.84047 | Zhang 0.99633
  median 1.000473, IQR 0.161  -> IQR rule flags rows 4 and 7

Regression date: the closed-form logRR Katz solve landed in commit 2962f4f (2026-09-02 17:51), after the pool's saved results/pass_a.xlsx (2026-08-30 17:39), which carries no flag on rows 4 or 7.

**Expected.** No SE-outlier flag on a row whose SE is the exact Katz SE of its own table. CLAUDE.md's own D2 doctrine: 'rows that cannot be normalized the same way as their peers ... are excluded from the SE-outlier checks rather than entering as raw SEs'. The saved baseline for this SAFE pool has no flag on either row.

**Fix.** In the logRR (and logOR) branch, when the closed-form/solved expected SE is unavailable for a row while ANY other row in the pool did solve, set se_for_iqr[j] <- NA_real_ (exclude it), exactly as the d/g branch does for rows without arm sizes; use the sqrt(N) fallback only when NO row in the pool solved, so the whole pool sits on one scale. Separately, relax the Katz guard from a_j < n_exp / c_j < n_nexp to <=: a 100%-event arm contributes 1/c - 1/n2 = 0, which is finite and correct.

Repro: `audit/repro-2026-09-07/validation-set-regression/d2_rr_synthetic.R (synthetic) and .../d2_rr_scale_mix.R (validation pool 40866729-SAFE-RR)`

### V11 bounds icc_ci_lo/icc_ci_up but not omega_ci_* or cronbach_alpha_ci_*: an impossible reliability CI bound survives Tier-1 and sets a 28x-wrong SE
`R/internal_flags.R` (line 667) — missed-flag — found by `flags-tier1-a`

**Verdict.** CONFIRMED (reproduced: omega with a CI bound of -3 keeps its estimate, takes an SE of 0.9411 against 0.1768 for the correct interval, carries +1.386 into the reported bound -- an omega of -3 back-transformed -- and raises no [INVALID]; the identical typo on icc_ci_lo IS caught). Found independently by both Tier-1 auditors.

**Claim.** The .bounded_columns list in .validate_input_data() adds 'icc_ci_lo'/'icc_ci_up' under the comment "Reliability CI bounds. The point estimate is bounded here; the bounds it is read between were not, so a mistyped bound reached the SE cascade unchecked" - but omits the matching 'omega_ci_lo'/'omega_ci_up' and 'cronbach_alpha_ci_lo'/'cronbach_alpha_ci_up'. omega is bounded [0,1] and alpha (-Inf,1] by that very list, so a bound outside those ranges is arithmetically impossible; yet it passes Tier-1 with no [INVALID], is read at its own bounds by es_from_omega()/es_from_cronbach_alpha() (audit M7 precedence: a reported CI beats the closed form even under alpha_se_source='closed_form'), and yields a standard error 5.3x too large plus an output interval carrying the impossible value. The identical typo on icc_ci_lo IS caught, NA'd, and the row falls back to the closed-form SE.

**Evidence.** omega = 0.85, n_sample = 100, n_items = 10, ci = [-3, 0.90] beside the correct [0.80, 0.90]:
  study_id es_crude  se_crude es_ci_lo_crude es_ci_up_crude
1     good -1.89712 0.1768265      -2.302585      -1.609438
2      bad  -1.89712 0.9410580     -2.302585      +1.386294
  any [INVALID] flag?  FALSE FALSE      weight ratio bad/good = 0.0353
(+1.386 on the ln(1-omega) scale back-transforms to omega = -3, i.e. the impossible input is carried into the reported interval.)
cronbach_alpha_ci_lo = -3 behaves identically: se 0.9411 vs 0.1768, no [INVALID].
Same typo on icc_ci_lo = -3:
2      bad -1.89712 0.1859320 ...   any [INVALID] flag? TRUE   (CI dropped, closed-form SE used)
omega_ci_up = 1.5 is worse: log(1 - 1.5) is NaN, so the ES becomes NA and the row leaves the pool with no [INVALID] at all, only an [INFO] Asymmetric CI.
No Tier-2 check covers it: B7b/B8b are raw-scale-only and alpha/ICC-only, and nothing bounds the Bonett-scale output interval.

**Expected.** omega_ci_lo/omega_ci_up bounded to [0, 1] and cronbach_alpha_ci_lo/cronbach_alpha_ci_up bounded to (-Inf, 1] in .bounded_columns, exactly as icc_ci_lo/icc_ci_up already are. The bad row then loses its interval, keeps its coefficient, and is weighted by the (n, k) closed form (alpha) or reported bare (omega, V46).

**Fix.** Add list(col='omega_ci_lo', lo=0, up=1, label='omega CI bound'), the same for 'omega_ci_up', and list(col='cronbach_alpha_ci_lo', lo=-Inf, up=1, label='alpha CI bound') plus its _ci_up twin to .bounded_columns in R/internal_flags.R (~line 667).

Repro: `audit/repro-2026-09-07/flags-tier1-a/12_relci3.R`

### No Tier-1 positivity check on 'or'/'rr' or their CI bounds: a non-positive ratio input drops the study with no flag and misleading es_guidance
`R/internal_flags.R` (line 647) — silent-na — found by `flags-tier1-a`

**Verdict.** CONFIRMED (reproduced: or = -2 and or = 0 both drop to NA with an empty flag string, an empty input_validation entry, and an es_guidance line calling the row '[complete input]'; rr behaves the same). Tier-2 Category B cannot reach it because it inspects the computed ES, which is already NA.

**Claim.** Neither .positive_columns() nor .bounded_columns contains 'or', 'rr', 'or_ci_lo', 'or_ci_up', 'rr_ci_lo' or 'rr_ci_up', although a ratio is strictly positive by construction (every route takes log() of it). An or/rr of 0 or a negative value therefore passes Tier-1 untouched, log() returns NaN, the effect size becomes NA, and the row leaves the pool with an EMPTY flag string, an empty input_validation entry, and nothing on the verbose console. Tier-2 Category B ("non-positive OR/RR/IRR/HR, point estimate and CI bounds") cannot reach it, because B inspects the COMPUTED es, which is already NA. es_guidance then reports the row as complete: "Odds ratio (direct input) [complete input]: only add 'n_cases' + 'n_controls'". A negative or_ci_lo additionally leaks a bare R warning 'In log(or_ci_lo): NaNs produced' with no flag.

**Evidence.** d <- data.frame(study_id=c('ok','neg','zero'), or=c(2,-2,0), logor_se=0.2, n_exp=100, n_nexp=100)
summary(convert_df(d, measure='or', verbose=FALSE), flags=TRUE, guidance=TRUE)
  study_id es_crude se_crude info_used_crude
1       ok        2      0.2              or
2      neg       NA       NA            <NA>
3     zero       NA       NA            <NA>
  row 2 flags:[  ] guidance:[ Odds ratio (direct input) [complete input]: only add 'n_cases' + 'n_controls'; ... ]
  row 3 flags:[  ] guidance:[ same ]
attr(convert_df(d, measure='or', verbose=TRUE), 'input_validation') == c('', '', '')
Same for rr = -2 with logrr_se, for or_ci_lo = -1 (raw 'Production de NaN' warning, empty flags, empty $issues), and for user_es_crude = -2 with user_es_original_measure_crude = 'or'.

**Expected.** An impossible ratio input should raise an [INVALID] Tier-1 flag, as every other impossible input in .validate_input_data() does (negative SD, p-value above 1, ICC below -1/(k-1), eta-squared >= 1), and under correct_inputs = TRUE be set to NA so the flag and the drop are consistent.

**Fix.** Add list(col='or', lo=0, up=Inf, open_lo=TRUE, label='odds ratio') and the same for 'rr', 'or_ci_lo', 'or_ci_up', 'rr_ci_lo', 'rr_ci_up' to .bounded_columns (the open_lo machinery already exists for small_margin_prop). Consider also gating 'user_es_crude'/'user_es_adj' at runtime when user_es_original_measure_* is a ratio type, reusing the ratio_types vector V4 already builds.

Repro: `audit/repro-2026-09-07/flags-tier1-a/15_neg_or2.R`

### 'pt_bis_r' is missing from .bounded_columns: |pt_bis_r| > 1 drops the row silently with a raw NaN warning, while pearson_r / spearman_r / phi are bounded
`R/internal_flags.R` (line 681) — silent-na — found by `flags-tier1-a`

**Verdict.** CONFIRMED; the same defect as the pt_bis_r bounds finding above, filed independently by a third auditor (the correlation, Tier-1a and Tier-1b passes each found it).

**Claim.** .bounded_columns bounds every other correlation the extraction sheet accepts to [-1, 1] - 'pearson_r', 'spearman_r', 'phi', 'r_pre_post_exp', 'r_pre_post_nexp', 'cov_outcome_r' - but not 'pt_bis_r', which is a point-biserial correlation and equally bounded. An out-of-range value reaches es_from_pt_bis_r(), whose sqrt(1 - pt_bis_r^2) returns NaN, so the effect size becomes NA with an empty flag string, an empty input_validation entry, and a bare R warning on the console. The 'phi' entry's own comment gives the rationale that applies verbatim here.

**Evidence.** d <- data.frame(study_id=c('ok','bad'), pt_bis_r=c(0.3,1.5), n_exp=50, n_nexp=50)
summary(convert_df(d, measure='r', verbose=FALSE), flags=TRUE)
  study_id  es_crude  se_crude info_used_crude
1       ok 0.3759942 0.1117968        pt_bis_r
2      bad        NA        NA            <NA>
row 2 flags: [  ]
Warning: In sqrt(1 - pt_bis_r^2) : NaNs produced
metaConvert:::.validate_input_data(d, verbose = FALSE)$issues  ==  c('', '')
Contrast pearson_r = 1.5, which gives "[INVALID] Out-of-range correlation: 'pearson_r' = 1.5 (valid: [-1, 1]), set to missing".

**Expected.** list(col = 'pt_bis_r', lo = -1, up = 1, label = 'correlation') present in .bounded_columns, giving the same [INVALID] flag and NA-ing the value as for pearson_r.

**Fix.** Add the 'pt_bis_r' entry to .bounded_columns beside 'pearson_r' and 'spearman_r' in R/internal_flags.R.

Repro: `audit/repro-2026-09-07/flags-tier1-a/19_ptbis.R`

### V11 .bounded_columns bounds icc_ci_lo/icc_ci_up but not omega_ci_lo/up or cronbach_alpha_ci_lo/up, so an impossible omega CI bound yields an 8.3x inflated SE with no [INVALID]
`R/internal_flags.R` (line 667) — wrong-se — found by `flags-tier1-b`

**Verdict.** CONFIRMED; the same defect as the reliability-CI-bounds finding above, filed independently by the second Tier-1 auditor.

**Claim.** The reliability CI bounds were added to .bounded_columns with the comment 'The point estimate is bounded here; the bounds it is read between were not, so a mistyped bound reached the SE cascade unchecked' -- but only for the ICC. omega_ci_lo/omega_ci_up (parameter space [0,1], as the omega point estimate already is in that same list) and cronbach_alpha_ci_lo/cronbach_alpha_ci_up (upper bound 1) are still unbounded. Under the DEFAULT omega_se_source = 'reported' the omega SE is read off the reported CI, so an out-of-parameter-space bound goes straight into the meta-analytic weight. The symmetric ICC case is caught and NA-ed.

**Evidence.** omega = 0.90, omega_ci_lo = -0.85 (a sign typo; omega cannot be negative), omega_ci_up = 0.94, n_sample = 200, n_items = 10, measure = 'omega'. Tier-1 emits only "[INFO] Asymmetric CI for 'omega' (>50% asymmetry)"; summary(flags=TRUE) returns se_crude = 0.8746580 against the closed-form Bonett SE sqrt(2*10/(9*198)) = 0.1059403 for the same (n, k) -- 8.26x too large, i.e. a 68.2x deflated inverse-variance weight -- and es_ci_up_crude = +0.6152 on the Bonett scale, which back-transforms to a reliability of 1 - exp(0.6152) = -0.85. The identical typo on icc_ci_lo = -1.5 gives "[INVALID] Out-of-range ICC CI bound: 'icc_ci_lo' = -1.5 (valid: [-1, 1]), set to missing" and the row still computes. Second instance (p21.R): omega_ci_up = 9.5 (typo for 0.95) makes es_from_omega() return se = NA, so the row silently leaves the pool (es_crude = NA) with no [INVALID], and V46 is suppressed because its own_se gate counts the present-but-impossible bound as a reported SE; the identical icc_ci_up = 9.5 is caught by V11 and that row keeps a valid closed-form SE.

**Expected.** list(col = 'omega_ci_lo', lo = 0, up = 1), list(col = 'omega_ci_up', lo = 0, up = 1) and cronbach_alpha_ci_lo/up with lo = -Inf, up = 1 in .bounded_columns, matching the point-estimate bounds already present for 'omega' ([0,1]) and 'cronbach_alpha' ((-Inf,1]) and mirroring the two icc_ci_* entries.

**Fix.** Add the four entries to .bounded_columns beside the icc_ci_lo/icc_ci_up ones, using the same lo/up as the corresponding point estimate.

Repro: `audit/repro-2026-09-07/flags-tier1-b/p27.R`

### V44's [INVALID] implied-item-mean check is suppressed on any row that reports its own reliability SE/CI, contradicting its own comment
`R/internal_flags.R` (line 1879) — missed-flag — found by `flags-tier1-b`

**Verdict.** CONFIRMED (reproduced: the row whose implied item mean of 0.500 falls outside its own [1, 5] scale range is flagged [INVALID] when no reliability SE is reported and silent when one is; the arithmetic impossibility does not depend on where the SE came from).

**Claim.** The V44 'checkable' index requires !se_reported (no cronbach_alpha_se/ci and no omega_se/ci on the row) before ANY part of the check runs, including the [INVALID] 'Scale mean outside its own range' branch. The code's own comment at the band gate says the opposite: 'The out-of-range check above is arithmetic and applies whatever the SE comes from; the band below is a statement about the closed-form variance only.' A study reporting alpha with its own SE and a scale_mean that is actually an item mean (or a wrong scale_min) therefore gets no flag at all -- and those are exactly the rows that ARE pooled with a weight.

**Evidence.** Same 4-row alpha sheet run twice (n_items = 10, n_response_categories = 5, scale_min = 1, scale_mean = c(16, 20, 26, 5)). Without cronbach_alpha_se, row 4 gets "[INVALID] Scale mean outside its own range: 'scale_mean'/'n_items' = 0.500 is not within [1, 5] implied by 'scale_min' and 'n_response_categories' ...". Adding cronbach_alpha_se = 0.02 on rows 1 and 4 only (nothing else changed) makes row 4 silent (<none>) while row 2's [INFO] band flag is unchanged. Both runs are printed side by side by p5.R.

**Expected.** The arithmetic [INVALID] should fire regardless of where the SE comes from; only the floor_position band (the [UNUSUAL]/[INFO] tier) is conditional on the closed-form SE, which is what the uses_closed_form[i] guard one line later already implements.

**Fix.** Drop !se_reported from the 'checkable' index (uses_closed_form already gates the band branch), so the out-of-range branch runs on every row carrying the four required columns.

Repro: `audit/repro-2026-09-07/flags-tier1-b/p5.R`

### flag_options$outlier_min_deviation (numeric D1 override) is rejected as "wrong type" and silently dropped, so it is a no-op in both convert_df() and summary() — a regression from 2962f4f
`R/internal_flags.R` (line 168) — regression — found by `flags-tier2-b`

**Verdict.** CONFIRMED; the same defect as the flag_options validator finding above, filed independently by the Tier-2 cross-row auditor.

**Claim.** .validate_flag_options() types each user option against the class of the DEFAULT value. outlier_min_deviation's default is NULL (R/internal_flags.R:41), so the is.numeric(dflt) branch is skipped and it falls through to `is.character(dflt) || is.null(dflt)`, which requires a character scalar. A numeric value — the only type D1 can use (`min_dev <- opts$outlier_min_deviation`, R/internal_flags.R:3520-3521) — is therefore classed as bad, a misleading warning is raised, AND the entry is deleted from flag_options by both callers (R/functions_summary.R:539, R/main_convert_df.R:529). The documented per-analysis override of D1's floor (CLAUDE.md Category D; the code's own comment at R/internal_flags.R:3544 'Override per analysis with flag_options$outlier_min_deviation') cannot be exercised at all. This is a REGRESSION introduced by commit 2962f4f (2026-09-02), which added the value-type block: the 2026-08-28 audit's own verification of D1's min_dev used `flag_options = list(outlier_min_deviation = 0.3)` and reported it silenced the flag, so the option worked before that commit.

**Evidence.** 20-study g pool, 19 rows ~N(0.50, 0.05) and row 20 = 1.20 (deviation 0.70, below g's measure default floor of 1.0):

> summary(r, flags=TRUE)                                  # default -> silent (correct)
flagged rows: 
> summary(r, flags=TRUE, flag_options=list(outlier_min_deviation=0.3))
Warning: flag_options value(s) of the wrong type or length: 'outlier_min_deviation'.
         Each threshold must be a single finite number ... The default is used instead.
flagged rows:                                            # <- EXPECTED row 20
> convert_df(df, measure='g', flag_options=list(outlier_min_deviation=0.3)); summary(...)
same warning; flagged rows: 

# the check itself works once the value reaches it:
> o <- metaConvert:::.default_flag_options(); o$outlier_min_deviation <- 0.3
> f <- metaConvert:::.flag_cross_row_outliers(g, se, o, ..., measure='g')
direct call flags rows: 20

**Expected.** outlier_min_deviation = 0.3 should lower the D1 minimum-absolute-deviation floor and flag row 20, with no warning. Source: CLAUDE.md Category D ('D1 (ES outlier) uses a measure-aware minimum absolute deviation (outlier_min_deviation)'), the code comment at R/internal_flags.R:3544, and AUDIT-2026-08-28-findings.md:1020 which used the option successfully.

**Fix.** In .validate_flag_options(), type-check by option identity when the default is NULL rather than by class(default). Add outlier_min_deviation to the numeric branch explicitly: `} else if (is.numeric(dflt) || identical(nm, "outlier_min_deviation")) {`. (flag_group is already special-cased the same way one line below, so the pattern exists.)

Repro: `audit/repro-2026-09-07/flags-tier2-b/f01_outlier_min_deviation.R`

### D2 (SE outlier) normalises correlation SEs by sqrt(N) only, ignoring the (1-r^2) factor F1 already corrects for, so a correct r = 0.92 study in an r ~ 0.70 pool is flagged "[UNUSUAL] SE outlier"
`R/internal_flags.R` (line 3730) — false-flag — found by `flags-tier2-b`

**Verdict.** CONFIRMED (reproduced: a correct r = 0.92 row in a pool of r ~ 0.3 studies is flagged [UNUSUAL] SE outlier, its SE matching metafor COR exactly; the normalised values show the (1 - r^2) factor F1 already corrects for. The same class fires on a correct low proportion under measure = 'prop').

**Claim.** In .flag_cross_row_outliers(), every measure that is neither d/g nor logor/logrr falls to the generic branch `se_for_iqr[has_n] <- se[has_n] * sqrt(n_total[has_n])` (R/internal_flags.R:3729-3735). For measure = "r" the true SE is (1 - r^2)/sqrt(n - 1), so that normalisation leaves the whole (1 - r^2) factor in the pool: the normalised value is ~1.00 at r = 0 but 0.15 at r = 0.92. A pool with ordinary correlation heterogeneity therefore shows a 3.5x spread in "normalised" SE with every row arithmetically exact, and the high-|r| row trips the IQR gate plus the 3x se_outlier_min_ratio. The package's own F1 check applies exactly this correction (`se_floor <- se_floor * (1 - es[i]^2)`, R/internal_flags.R:4249-4252) with the comment 'true SE ~ (1 - r^2)/sqrt(n - 1)', so D2 contradicts F1 on the same measure. The window is covered by no sibling check: at |r| = 0.92 the C4 high-correlation flag (r_max = 0.95) is silent and D1's min_dev for r (0.3) is silent for a deviation of 0.23.

**Evidence.** 20-study Pearson-r pool, n = 150 each, 19 rows uniform in [0.66, 0.74] and row 20 = 0.92; every SE is the package's own and is bit-identical to metafor:

> sqrt(metafor::escalc(measure="COR", ri=0.92, ni=150)$vi)
[1] 0.0125834
> s$se_crude[20]
[1] 0.0125834

> summary(convert_df(df, measure="r"), flags = TRUE)$flags_crude
row 20 : [UNUSUAL] SE outlier, IQR method: SE = 0.013 (from pearson_r)
(all other rows empty; no ES-outlier flag, no high-correlation flag)

> round(s$se_crude * sqrt(n), 4)      # the quantity D2 compares
 [1] 0.5421 0.5636 0.5435 0.5435 0.5187 0.5516 0.5243 0.5257 0.4933 0.4554
[11] 0.5543 0.5650 0.4672 0.5339 0.5131 0.5117 0.5229 0.4569 0.5270 0.1541
#                                                                  ^ row 20
# = (1 - r^2) sqrt(N/(N-1)) -- pure r dependence, no SE error anywhere.

**Expected.** Normalising by the EXPECTED SE, as the d/g and logOR/logRR branches already do, puts every row of this pool at ~1.000 and D2 stays silent. The expected SE for r is (1 - r^2)/sqrt(n - 1) — the same expression F1 uses at R/internal_flags.R:4249-4252, and metafor's measure = "COR". For z the sqrt(N) normalisation is already correct (SE = 1/sqrt(n - 3)), so only r/rp need changing.

**Fix.** Add an r/rp branch to the D2 normalisation before the generic sqrt(N) fallback:

} else if (measure %in% c("r", "rp") && !is.null(n_total)) {
  ok <- !is.na(n_total) & is.finite(n_total) & n_total > 3 &
        !is.na(es) & is.finite(es) & abs(es) <= 1 & !is.na(se) & is.finite(se)
  se_for_iqr[ok] <- se[ok] / ((1 - es[ok]^2) / sqrt(n_total[ok] - 1))
  se_for_iqr[!ok] <- NA_real_
}

(rows that cannot be normalised are excluded, matching the branch policy of the d/g and logOR branches.)

Repro: `audit/repro-2026-09-07/flags-tier2-b/f02_r_se_outlier.R`

### E1/E3 judge arbitrary-unit measures (md, mdw, and nnt via the fallback) with the SMD thresholds 0.5 / 1.0 SD units, so two routes agreeing to 0.35% (md) or 6% (nnt) get two false [DISCORDANT] flags
`R/internal_flags.R` (line 4300) — false-flag — found by `flags-tier2-b`

**Verdict.** CONFIRMED (reproduced: a 0.354% discrepancy between two md routes is flagged [DISCORDANT] on a scale of ~1130 and silent on the identical relative discrepancy at 1/1000 the scale; an NNT row is flagged for a 5-patient spread against a 0.5-SD-unit threshold).

**Claim.** .flag_internal_consistency() maps md and mdw into the SMD branch for both thresholds (`if (measure %in% c("d","g","dw","gw","md","mdw")) opts$diff_max_smd`, R/internal_flags.R:4300 and 4315), i.e. it compares a difference expressed in the study's own arbitrary units against 1.0 and 0.5 SD units. D1 in the same file already refuses to do this — its min_dev switch ends with `0 # no floor for md, nnt, prop`, commented 'whose units are arbitrary' (R/internal_flags.R:3546) — so the two cross-check families contradict each other about whether an md is on an interpretable scale. The consequence is scale-dependent: E1/E3 are unreachable for an instrument scored 0-1 and fire on rounding noise for anything scored in the hundreds or thousands. The same happens for nnt through the `else { opts$diff_max_smd  # fallback }` arm: an NNT is a count of patients, and 'Large min-max difference: 5.079 (threshold: 1)' asserts that two routes may not differ by more than one patient however large the NNT.

**Evidence.** (a) md. One row, cost in euros, group means rounded to the nearest 10 in the source and the paper's own MD rounded to the unit; the two routes agree to 0.354% and their CIs overlap 99.5%:
  mean_exp=15230, mean_nexp=14100, sd 4200/4100, n 180/175, md=1134, md_se=440.5
  (440.5 is the exact Welch SE of the means_sd route, so the SEs are consistent)

> summary(convert_df(df, measure="md"), flags = TRUE)
n_estimations: 2   min: 1130   max: 1134   dispersion: 2   overlap: 0.995
FLAGS:
 [DISCORDANT] High dispersion across estimates: max|ES - median| = 2 (threshold: 0.5);
 [DISCORDANT] Large min-max difference: 4 (threshold: 1) - min: means_sd, max: md_se

Dividing every input by 1000 (same numbers, same 0.354% discrepancy, same 99.5% overlap):
dispersion: 0.002   overlap: 0.995
FLAGS:            <- completely silent

(b) nnt, same root cause through the fallback arm. One row, 44/500 vs 50/500 events plus the paper's own rounded OR = 0.86 (se 0.20) and baseline_risk = 0.10; the two routes give NNT 78.25 and 83.33, 6.5% apart, entirely explained by the OR being reported to two decimals:

> summary(convert_df(dn, measure="nnt"), flags = TRUE)
min: 78.254   max: 83.333   dispersion: 5.079
FLAGS: [DISCORDANT] High dispersion across estimates: max|ES - median| = 5.079 (threshold: 0.5);
       [DISCORDANT] Large min-max difference: 5.079 (threshold: 1) - min: or_se, max: 2x2

**Expected.** A cross-method consistency check on a raw mean difference or an NNT must be scale-free (relative to |ES|, to the pooled SD, or to the routes' SEs) or must not run at all — which is precisely the position the same file takes for D1. Two routes overlapping 99.5% and differing by 0.35% are consistent by any standard; [DISCORDANT] is reserved in this package for a row whose several input sources disagree with one another.

**Fix.** Either (a) give md/mdw/nnt/prop a scale-free E1/E3 rule, e.g. compare `diff_mm / max(abs(es), eps)` against a relative threshold, or compare `dispersion` against the row's own SE; or (b) drop md/mdw from the SMD branch at R/internal_flags.R:4300 and 4315 and skip E1/E3 for the arbitrary-unit measures, matching D1's `0 # no floor for md, nnt, prop`. Option (a) preserves detection; option (b) at least removes the false positives. Whichever is chosen, document it beside D1's comment so the two families agree.

Repro: `audit/repro-2026-09-07/flags-tier2-b/f05_md_scale.R`

### omega_ci_lo/up and cronbach_alpha_ci_lo/up are absent from .bounded_columns() (only icc_ci_* is bounded): an out-of-range reliability CI bound gives a 4.7x wrong SE, or NAs the row, with no [INVALID] flag
`R/internal_flags.R` (line 669) — missed-flag — found by `columns-registration`

**Verdict.** REPRODUCED by its own auditor; not independently re-run in this pass.

**Claim.** V11's .bounded_columns() list carries icc_ci_lo/icc_ci_up ([-1, 1]) but no entry for omega_ci_lo/omega_ci_up or cronbach_alpha_ci_lo/cronbach_alpha_ci_up, although the code comment beside the ICC entry justifies bounding reliability CI bounds precisely because 'a mistyped bound reached the SE cascade unchecked'. For omega the reported interval is the ONLY SE source under the default omega_se_source = 'reported' (CLAUDE.md: 'there is no (n, k) variance for it'), so the unchecked bound goes straight into the meta-analytic weight; for alpha it corrupts the returned interval and the weight whenever a CI is supplied (the SE precedence is reported_se -> reported_ci -> closed_form, so a CI beats the closed form even at the default alpha_se_source).

**Evidence.** convert_df(data.frame(n_sample=100, n_items=10, omega=.85, omega_ci_lo=.80, omega_ci_up=.92), measure='omega') -> es=-1.89712, se=0.2337519. Replacing omega_ci_lo by -5: es=-1.89712, se=1.10142 (4.712x the SE, i.e. 1/22 of the inverse-variance weight), CI [-2.52573, 1.79176], flags only '[INFO] Asymmetric CI for omega'. Replacing omega_ci_up by 15: es=NA, se=NA, entire row silently lost, same lone [INFO]. The identical corruption on ICC IS caught: icc_ci_lo=-5 -> "[INVALID] Out-of-range ICC CI bound: 'icc_ci_lo' = -5 (valid: [-1, 1]), set to missing" and the row survives on the closed form (se=0.185932). Alpha: cronbach_alpha_ci_lo=-5 turns se 0.2337519 into 1.10142 with no [INVALID]. Arithmetic check: log(1-.92)=-2.52573, log(1-.80)=-1.60944, width/3.91993 = 0.23375; with lo=-5, log(6)=1.79176, width 4.31749/3.91993 = 1.10142.

**Expected.** A reliability coefficient's CI bound is a reliability coefficient: alpha and omega bounds should be range-checked exactly as icc_ci_lo/icc_ci_up are, so the row falls back to the closed form (alpha) or to se = NA (omega) with an [INVALID] flag naming the column. tests/testthat/test-reliability-route-parity.R's 'out_of_range' family exercises the coefficient only, never its bounds, which is why this asymmetry survived the sweep that exists to catch exactly this shape of defect.

**Fix.** Add to .bounded_columns(): list(col='cronbach_alpha_ci_lo', lo=-Inf, up=1, label='alpha CI bound'), list(col='cronbach_alpha_ci_up', lo=-Inf, up=1, label='alpha CI bound'), list(col='omega_ci_lo', lo=0, up=1, label='omega CI bound'), list(col='omega_ci_up', lo=0, up=1, label='omega CI bound') -- mirroring each coefficient's own bounds -- and add a CI-bound row to the parity sweep's family list.

Repro: `audit/repro-2026-09-07/columns-registration/repro_reliability_ci_bounds.R`

### convert_df(measure = "nnt") returns nnt_se = NA for rows whose uncertainty is reported as a CI, a p-value or an RR SE: the SE-less or_se/logreg_t route wins the hierarchy on the point estimate alone
`R/internal_generate_df.R` (line 342) — silent-na — found by `cross-route-consistency-binary-cor`

**Verdict.** CONFIRMED (reproduced: nnt_se is NA on the or_se, or_pval and logreg_t routes and present on or_ci, inconsistently across rows of the same pool).

**Claim.** For measure = "nnt", .generate_df() fills a row from the first hierarchy route with a non-NA point estimate WITHOUT requiring a non-NA SE (the deliberate NNT SE exemption at internal_generate_df.R:342-345), and never revisits a row whose es is already set. Because es_from_or_se() and es_from_logreg_t() return an NNT point estimate from `or`/`rr` + `baseline_risk` alone even when their SE argument is missing, and both rank ABOVE es_from_or_ci / es_from_or_pval / es_from_rr_se in or_list_L2 and in the nnt hierarchy, every row that reports an OR with a CI, an OR with a p-value, or an RR with an SE is returned with nnt_se = NA and no CI. The lower-ranked route in the SAME group computes a valid SE and CI for exactly those rows.

**Evidence.** Single-row case (the commonest real extraction: OR with a 95% CI):
  r$or<-2.43; r$or_ci_lo<-1.21; r$or_ci_up<-4.87; r$baseline_risk<-0.15; margins supplied
  summary(convert_df(r, measure="nnt")):
    study_id  es_crude se_crude es_ci_lo_crude es_ci_up_crude info_used_crude
    X        -6.661182       NA             NA             NA           or_se
  but the same object's or_ci frame:  nnt = -6.661182  nnt_se = 3.3107996  ci = [-257.77206, -3.3741878]

Three-row case (s07_nnt.R): row1 = or + or_ci, row2 = or + or_pval, row3 = rr + logrr_se
  summary -> se_crude NA for all three; info_used = or_se, or_se, logreg_t
  obj$es_odds_ratio_ci   row1: nnt_se = 3.3136675, ci [-258.40, -3.3769]
  obj$es_odds_ratio_pval row2: nnt_se = 3.3136675, ci [-258.40, -3.3769]
  obj$es_rr_se           row3: nnt_se = 3.7712362
  direct calls agree: es_from_or_ci(...)$nnt_se = 3.3136675 ; es_from_rr_se(...)$nnt_se = 3.7712362
Note also that es_logreg_t emits an NNT for all three rows although no logreg_t was supplied (its logor_se/logrr_se are NA), so it acts as a pure SE-destroying passthrough at the bottom of or_list_L2.

**Expected.** nnt = -6.6667 with se = 3.3137 (OR-CI / OR-p routes) or 3.7712 (RR-SE route) and the corresponding CI, from es_odds_ratio_ci / es_odds_ratio_pval / es_rr_se. With se = NA the study is silently dropped by any inverse-variance NNT meta-analysis.

**Fix.** In the measure == "nnt" branch of .generate_df(), run the hierarchy in two passes: accept only routes with BOTH a non-NA value and a non-NA se_value on the first pass, and allow an SE-less estimate only on a second pass for rows still empty. (Equivalently: keep filling a row whose se is still NA when a later route supplies one.) Separately, es_from_logreg_t() should not emit ratio/NNT/RD point estimates on rows where logreg_t is NA.

Repro: `audit/repro-2026-09-07/cross-route-binary-cor/s07_nnt.R`

### summary()'s 'measure_crude'/'measure_adjusted' column reports the ORIGINAL measure on user-input rows, so a converted value is labelled with the wrong units
`R/internal_generate_df.R` (line 356) — doc-mismatch — found by `columns-registration`

**Verdict.** REPRODUCED by its own auditor; not independently re-run in this pass.

**Claim.** internal_generate_df.R:355 sets measure<suffix> to the requested measure, then :356-358 overrides it for every user_input row with attr(df_temp,'measure'), which es_from_USER.R:903/1273 sets to user_es_original_measure_crude/_adj. The effect size itself IS converted to the requested measure; only the label is wrong. man/summary.metaConvert.Rd:103 documents the column as 'effect size measure requested by the user', and every non-user route reports exactly that, so the same column means two different things within one pool.

**Evidence.** convert_df(measure='g') on rows differing only in user_es_original_measure_crude: original='d' -> es=0.495174 labelled 'd'; original='r' with user_es_crude=0.5 -> es=0.85918 (a Hedges' g) labelled 'r'; original='or' with user_es_crude=2 -> es=0.378464 (a Hedges' g) labelled 'or'; original='md' -> es=0.553622 labelled 'md'; original='z' -> es=0.783349 labelled 'z'. The native means_sd route on the same requested measure reports measure_crude='g'.

**Expected.** Either measure<suffix> is the requested/target measure on every row (matching the Rd and the native routes), or the entered measure is exposed under its own name and the Rd is corrected. As shipped, a user filtering or splitting on measure_crude treats Hedges' g values as odds ratios and correlations.

**Fix.** Drop the user_input override at R/internal_generate_df.R:356-358 (the requested measure is already assigned on line 355) and, if the provenance is wanted, add a separate column carrying attr(df_temp,'measure'); or, if the current behaviour is intended, correct man/summary.metaConvert.Rd:103 to say the column is the ENTERED measure on user-input rows and the requested one everywhere else.

Repro: `audit/repro-2026-09-07/columns-registration/repro_measure_label.R`

### E2b fires [DISCORDANT] 'Low CI overlap' on rows where the min and max estimates are numerically IDENTICAL - the Jaccard overlap degenerates to the ratio of the two SEs
`R/internal_generate_df.R` (line 486) — false-flag — found by `convert-df-smoke-fuzz`

**Verdict.** CONFIRMED (reproduced: a row whose min and max estimates are both 0.150, difference exactly 0, carries '[DISCORDANT] Low CI overlap between min/max estimates: 83.9%'. The Jaccard ratio compares intervals of different widths around the same point, so agreeing routes are reported as discordant).

**Claim.** overlap_min_max is intersection/union of the min-route and max-route 95% CIs. When two routes return the SAME point estimate (diff_min_max = 0, dispersion_es = 0) the CIs are concentric, so the Jaccard ratio collapses to width_narrow/width_wide = se_narrow/se_wide. Any pair of routes whose SEs differ by more than ~18% therefore trips the 0.85 threshold and the row is labelled '[DISCORDANT] Low CI overlap between min/max estimates'. Routes routinely and legitimately differ in SE while agreeing exactly on the estimate - the 2x2 route (binomial RD variance) versus the or_se route (delta method through the OR), and, most sharply, es_from_means_sd's Welch MD variance versus es_from_md_sd's pooled one, which CLAUDE.md documents as a deliberate difference. Measured on 200 arithmetically exact 2x2 studies, every row has min_es == max_es exactly and 20% (rd) / 32% (nnt) are flagged DISCORDANT, with overlaps down to 0.045; 100% of the E2/E2b flags raised in those pools are on identical-estimate rows.

**Evidence.** n1<-200; n2<-200; a<-40; c0<-70
or <- (a/(n1-a))/(c0/(n2-c0)); se <- sqrt(1/a+1/(n1-a)+1/c0+1/(n2-c0))
d <- data.frame(study_id='S1', n_exp=n1, n_nexp=n2, n_cases_exp=a, n_controls_exp=n1-a,
                n_cases_nexp=c0, n_controls_nexp=n2-c0, or=or, logor_se=se, baseline_risk=c0/n2)
s <- summary(convert_df(d, measure='rd', verbose=FALSE), flags=TRUE)
#  es_crude 0.150 | min_es_value 0.150  max_es_value 0.150  (identical() TRUE, difference exactly 0)
#  min_es_se 0.044  max_es_se 0.037 | diff_min_max 0  dispersion_es 0 | overlap_min_max 0.839
#  flags_crude: [DISCORDANT] Low CI overlap between min/max estimates: 83.9% (threshold: 85%) - min: 2x2, max: or_se
#  arithmetic: min CI [0.064,0.236] width 0.172; max CI [0.078,0.222] width 0.144 (NESTED);
#              Jaccard = 0.144/0.172 = 0.8372 = the width ratio, because the estimates coincide.
#  same row at measure='nnt': overlap 0.731, flag fires, min_es == max_es == 6.667, diff = 0.

# rate over 200 arithmetically exact 2x2 studies (quant_e2b.R):
#   measure=rd  rows=200  identical min==max: 200  flagged: 39 (20%)  overlap range [0.587, 0.842]
#   measure=nnt rows=200  identical min==max: 200  flagged: 63 (32%)  overlap range [0.045, 0.848]
#   rows where min != max AND flagged: 0 in both pools.

# Strongest case - the package flags its OWN two documented variance conventions:
n1<-20; n2<-200; s1<-12; s2<-2; sp <- sqrt(((n1-1)*s1^2+(n2-1)*s2^2)/(n1+n2-2))
d <- data.frame(study_id='S1', n_exp=n1, n_nexp=n2, mean_exp=10, mean_sd_exp=s1,
                mean_nexp=12, mean_sd_nexp=s2, md=-2, md_sd=sp)   # ONE study, entered both ways
s <- summary(convert_df(d, measure='md', verbose=FALSE), flags=TRUE)
#  min_info means_sd  max_info md_sd | min_es -2  max_es -2 | diff_min_max 0  dispersion_es 0
#  min_es_se 2.687 (Welch)  max_es_se 0.944 (pooled) | overlap_min_max 0.331
#  flags_crude: [DISCORDANT] Low CI overlap between min/max estimates: 33.1% (threshold: 85%) - min: means_sd, max: md_sd
# (repro: .../repro_e2b_welch.R)

**Expected.** E2/E2b belong to the 'Cross-method consistency' family, whose stated job is to detect methods that DISAGREE. Two nested intervals around one common point estimate are the strongest possible agreement; the row should raise no DISCORDANT flag (E1 and E3 correctly report 0 for it in the same output). The package's own documentation makes the semantics explicit: ?summary.metaConvert (formulas argument, man/summary.metaConvert.Rd:50) says '...unlike the [DISCORDANT] flags, a discrepancy between conversion formulae reflects differing statistical assumptions rather than an extraction error' - so [DISCORDANT] is reserved for extraction errors, and the Welch-vs-pooled MD variance and the binomial-vs-delta RD variance are exactly 'differing statistical assumptions', both deliberate and both documented.

**Fix.** Either (a) in .flag_internal_consistency(), skip E2/E2b when the min and max estimates coincide (diff_min_max == 0, or |max-min| below a tolerance) - an SE-only disagreement is what D2/F1/F2 exist for; or (b) score containment instead of Jaccard: intersection / min(width_min, width_max), which is 1 for nested intervals and still 0 for disjoint ones, keeping the property the current formula was introduced for (nesting no longer scoring >1) without labelling identical estimates discordant.

Repro: `audit/repro-2026-09-07/convert-df-smoke-fuzz/repro_e2b_identical.R`

### rr_to_or = 'metaumbrella' (default) discards the reported logrr_se: OR SE is the searched table's Woolf SE, and with an SE inconsistent with the margins the OR point estimate moves too
`R/internal_multiple_formulas.R` (line 1033) — wrong-se — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: two rows with reported logrr_se 0.05 and 0.20 come out with identical logor_se 0.1218 through convert_df(measure = 'or')). This is the mirror image of the OR->RR blocker fixed in 2.0.1.

**Claim.** .metaumbrella_rr_se_to_or() selects the 2x2 table whose Katz var(logRR) is closest to logrr_se^2 and returns that table's Woolf SE as logor_se (es$se <- cont_table$logor_se) and that table's OR as the point estimate. The reported precision enters only through table selection: whenever logrr_se lies below the smallest var any table on those margins admits (adjusted RR, model/clustered SE, margins from a subset) or between two integer tables, the returned OR SE is the table's, not the study's, and the point estimate drifts to whatever table best matches the var. This is the exact mirror of the OR->RR defect fixed in 2.0.1 (NEWS: 'the reported log-OR standard error was ignored ... A reported SE of 0.05 and one of 1.5 returned the same RR standard error'), which now propagates via the Katz/Woolf ratio in .rr_from_or_se() and solves the table exactly when all four margins are known; the RR->OR direction received neither. Default path: es_from_rr_se/_ci/_pval and convert_df default rr_to_or = 'metaumbrella', and the RR routes are the OR source for measure = 'or'/'logor' when a study reports an RR.

**Evidence.** es_from_rr_se(rr = 0.8, logrr_se = s, n_cases = 300, n_controls = 2700) for s = 0.05 / 0.067 / 0.10 / 0.12 / 0.20 returns logor_se = 0.1218 / 0.1218 / 0.1218 / 0.1323 / 0.2182; the Katz/Woolf-propagated SE at the selected table (the 2.0.1 convention) is 0.0557 / 0.0746 / 0.1113 / 0.1322 / 0.2182, i.e. returned/propagated = 2.19 / 1.63 / 1.09 / 1.00 / 1.00 (inverse-variance weight understated x4.79 / x2.67 / x1.20). The minimum Katz SE any table on 300/2700 admits is 0.1095. Known table a=40,b=160,c=20,d=380 (RR 4, OR 4.75, Woolf 0.2896): reported logrr_se = k x Katz for k = 0.25/0.5/1/2/3 returns logor = 1.636/1.636/1.558/1.480/1.517 (true 1.558) and logor_se = 0.290/0.290/0.290/0.527/1.232 (expected k x Woolf = 0.072/0.145/0.290/0.579/0.869) -- IDENTICAL when all four margins (n_exp = 200, n_nexp = 400) are also supplied, although the table is then exactly identified (a = RR*n1*n_cases/(n2 + RR*n1) = 40.0000). The OR->RR direction on the same inputs propagates: es_from_or_se(or = 0.75, logor_se = 0.05/0.10/0.20, n_cases = 300, n_controls = 2700) gives logrr_se = 0.0449 / 0.0899 / 0.1754. End to end: summary(convert_df(data.frame(study_id = c('tight','loose'), rr = 0.8, logrr_se = c(0.067, 0.10), n_cases = 300, n_controls = 2700), measure = 'or')) returns se_crude = 0.121841 for BOTH rows (es_crude 0.7806, info_used rr_se); the one-row rr_ci form (rr 0.8, CI 0.70-0.914) gives the same 0.121841. No flag fires.

**Expected.** logor_se = logrr_se * (Woolf SE / Katz SE) at the reconstructed table (the marginal-ratio propagation .rr_from_or_se() applies in the OR->RR direction, NEWS 2.0.1), e.g. 0.0746 for logrr_se = 0.067 on 300/2700 and k x 0.2896 on the 40/160/20/380 table; with all four margins the point estimate should be the exactly solved table's OR (1.558 for every k), as .solve_2x2_from_or() does for OR->RR.

**Fix.** In .rr_to_or()'s 'metaumbrella' branch (R/internal_multiple_formulas.R ~866-874) mirror .rr_from_or_se(): keep the selected table for the point estimate, set logor_se <- logrr_se * (cont_table$logor_se / cont_table$logrr_se) (fall back to the table SE only when either table SE is non-finite/non-positive) and rebuild the CI from it. Add the exact closed-form solve when n_exp/n_nexp are supplied (a = RR*n1*n_cases/(n2 + RR*n1); refuse cells < 0.5 as .solve_2x2_from_or does) so the reported var is not used at all there. Add the RR->OR twin of test-audit-or-rr.R's linearity test (logor_se linear in logrr_se on fixed margins, and equal to metafor's OR SE when logrr_se is the table's own Katz SE).

Repro: `audit/repro-2026-09-07/or-rr-rd-irr-standalone/repro_rr_to_or_se.R`

### or_to_rr = 'metaumbrella_cases' (default): n_nexp alone never closes the four margins, so a fully identified table is searched (wrong RR when the SE is not the table's own) or returned NA with a 'not identified' warning when n_cases == n_controls, although the docs say n_nexp identifies it
`R/internal_multiple_formulas.R` (line 600) — silent-na — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: n_cases + n_exp + n_nexp gives logrr = NA; n_cases + n_controls + n_nexp gives a different point estimate from the same table entered with n_exp; through convert_df(measure = 'rr') the n_nexp row is NA).

**Claim.** .estimate_n_from_or_and_n_cases() rung 1 tests !is.na(n_exp) && !is.na(n_cases) and derives n_nexp from the others, but never the converse: with n_cases, n_controls and n_nexp supplied (n_exp = n_cases + n_controls - n_nexp is available) it falls through to the var-matching enumeration. Consequences: (a) whenever the reported logor_se is not exactly the table's Woolf SE (rounded, adjusted, or simply different) the searched table differs from the identified one and the RR point estimate moves; (b) when n_cases == n_controls the .rotation_tied() gate refuses the search and returns NA with a warning, even though the @param docs of es_from_or_ci()/es_from_or_pval() state that n_nexp 'also identifies the or_to_rr = "metaumbrella_cases" reconstruction when n_cases == n_controls'. A second gap of the same shape: the nn_miss gate in es_from_or_se() requires n_controls, so n_cases + n_exp + n_nexp (again fully identified) returns logrr NA under the default method.

**Evidence.** Table a=30,b=120,c=15,d=35 (true logrr -0.40547, Katz 0.27080). With reported logor_se = 1.3 x Woolf: es_from_or_se(or, se, n_cases = 45, n_controls = 155, n_exp = 150) -> logrr -0.40547 (exact), but n_nexp = 50 instead of n_exp -> logrr -0.42179 / se 0.39950 (searched table); at 2 x Woolf: -0.40547 vs -0.41599. n_cases = 45, n_exp = 150, n_nexp = 50 (no n_controls) -> NA. Tied margins a=40,b=80,c=60,d=20 (n_cases = n_controls = 100, true logrr -0.81093): n_exp = 120 -> -0.81093 / 0.14434 (matches metafor::escalc RR); n_nexp = 80 -> NA with the warning 'the 2x2 reconstruction is not identified when n_cases == n_controls'. convert_df(measure = 'rr') on those two rows: es_crude 0.4444 / se 0.1443 for the n_exp row, NA for the n_nexp row (summary reports 'Missing ES in input rows: 2').

**Expected.** n_exp and n_nexp carry the same information given n_cases + n_controls, so both rows should solve exactly to logrr -0.81093 (metafor RR on the true table), and n_cases + n_exp + n_nexp should solve as well (n_controls = N - n_cases). The documentation already promises this for n_nexp.

**Fix.** In .estimate_n_from_or_and_n_cases() rung 1, derive the missing arm from whichever is present: n_exp_use <- if (!is.na(n_exp)) n_exp else if (!is.na(n_nexp)) n_cases + n_controls - n_nexp else NA, and pass the corresponding n_nexp. In es_from_or_se()/es_from_rr_se() gates, back-fill n_controls <- n_exp + n_nexp - n_cases (and n_cases likewise) before evaluating the metaumbrella_cases gate, mirroring the small_margin_prop margin back-fill already done for the COR block. Add tests for the four three-margin combinations giving identical logrr.

Repro: `audit/repro-2026-09-07/or-rr-rd-irr-standalone/repro_solve_gate_asymmetry.R`

### cor_to_smd = "mathur": a negative sd_iv sign-flips d and g on 7 routes while d_se stays positive and the CI stays ordered (sd_iv = 0 gives d = Inf)
`R/internal_multiple_formulas.R` (line 2222) — sign — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED (reproduced on five routes: sd_iv = -2 returns the exact negative of the sd_iv = +2 effect size with an identical positive SE and an ordered CI; sd_iv = 0 gives Inf. It survives convert_df(correct_inputs = FALSE), where the row is preserved and pooled. sd_dv on the neighbouring routes IS guarded, so the guard exists and was not extended).

**Claim.** In .cor_to_smd_vec()/.cor_to_smd() the mathur branch is d <- r * increase / (sd_iv * sqrt(1 - r^2)) with SE abs(d) * (...). sd_iv is divided by and is never passed through .positive_or_na(): a negative value returns a sign-flipped d and g with a positive standard error and a correctly ordered confidence interval, and zero returns d = Inf with d_se = Inf. This is precisely the failure class R/internal_guards.R was written to close, and .positive_columns() names it in its own comment — but only the sibling column sd_dv was guarded at the route level (es_from_beta_std/es_from_beta_unstd return NA). Affected exported routes: es_from_pearson_r, es_from_fisher_z, es_from_spearman_rho, es_from_linreg_t, es_from_linreg_b_se, es_from_linreg_b_ci, es_from_linreg_b_pval. None is corrupted by tests/testthat/test-input-guards.R's sweep, whose baseline list omits sd_iv entirely.

**Evidence.** es_from_beta_unstd(beta_unstd=2, sd_dv= 5, n_exp=50, n_nexp=50)$d  ->  0.4062667   (guarded sibling)
es_from_beta_unstd(beta_unstd=2, sd_dv=-5, n_exp=50, n_nexp=50)$d  ->  NA

es_from_pearson_r(pearson_r=.4, n_sample=100, sd_iv= 2, unit_increase_iv=1, cor_to_smd="mathur") -> d=+0.2182179 d_se=0.0575216
es_from_pearson_r(pearson_r=.4, n_sample=100, sd_iv=-2, unit_increase_iv=1, cor_to_smd="mathur") -> d=-0.2182179 d_se=0.0575216
es_from_pearson_r(... sd_iv=0 ...)                                                              -> d=Inf       d_se=Inf
es_from_fisher_z    : +/-0.2053762 (se 0.0567907 both ways)
es_from_spearman_rho: +/-0.2286137 (se 0.0581385 both ways)
es_from_linreg_t    : +/-0.1530931 (se 0.0541970 both ways)
es_from_linreg_b_se(linreg_b=2, linreg_b_se=.5, n_sample=100, n_covariates=1, sd_iv=-1.5, unit_increase_iv=1, cor_to_smd="mathur")
  -> d=-0.2707590 d_se=0.0755509 ci=[-0.4207, -0.1208]  (vs +0.2707590, [0.1208, 0.4207] at sd_iv=+1.5)

Through the pipeline with correct_inputs = FALSE, which preserves the raw value on purpose:
d <- data.frame(study_id=c("ok","bad"), pearson_r=c(.4,.4), n_sample=c(100,100), sd_iv=c(2,-2), unit_increase_iv=c(1,1))
summary(convert_df(d, measure="g", cor_to_smd="mathur", correct_inputs=FALSE, verbose=FALSE), flags=TRUE)
  study_id   es_crude    se_crude
1       ok  0.21654287 0.057080098
2      bad -0.21654287 0.057080098   <- sign-flipped, pooled with a healthy-looking SE

**Expected.** A non-positive standard deviation must be neutralised to NA at entry (R/internal_guards.R: '.positive_or_na() blanks a non-positive dispersion ... Route new code through these helpers'), giving d = NA as es_from_beta_unstd() already does for sd_dv.

**Fix.** Apply sd_iv <- .positive_or_na(sd_iv) at the top of es_from_pearson_r(), es_from_fisher_z(), es_from_spearman_rho(), es_from_linreg_t(), es_from_linreg_b_se(), es_from_linreg_b_ci() and es_from_linreg_b_pval() — or once inside .cor_to_smd()/.cor_to_smd_vec() — and add sd_iv/sd_dv rows to the B list in tests/testthat/test-input-guards.R so the sweep covers them.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/repro_sd_iv.R`

### compare_df() throws an error when the two extraction sheets agree - the success case of double data extraction
`R/main_compare_df.R` (line 146) — crash — found by `aggregate-pool-compare-formulas`

**Verdict.** CONFIRMED (reproduced on all three output formats and on the package's own df.compare1 against itself: 'The two data frames are the same!' is raised as an error, so the success case of double data extraction aborts the caller's script).

**Claim.** compare_df() calls compareDF::compare_df(..., stop_on_error = TRUE) and does not trap the condition compareDF raises when the frames are identical (or identical within `tolerance`). Two blind extractors who agree - the outcome the whole workflow is designed to reach - get an error instead of an empty result, for every value of `output`. The documented @return says the opposite: 'This function returns a dataframe composed of the rows that include a difference (all identical rows are removed)', i.e. zero rows, not an abort. So this is simultaneously a crash on a normal path and a doc/code contradiction.

**Evidence.** d <- data.frame(author=c('A','B','C'), year=c(2000,2001,2002), mean_exp=c(1.2,2.5,3.1), n_exp=c(10,20,30))
compare_df(d, d, ordering_columns='author', output='wide')  -> Error: 'The two data frames are the same!'
compare_df(d, d, ordering_columns='author', output='long')  -> Error: 'The two data frames are the same!'
compare_df(d, d, ordering_columns='author', output='html')  -> Error: 'The two data frames are the same!'
compare_df(df.compare1, df.compare1, ordering_columns='author', output='wide') -> Error: 'The two data frames are the same!'
Also reachable with genuinely different data once tolerance absorbs the differences:
d1 <- data.frame(author=c('A','B','C','D'), x=c(100,0,1e-9,5)); d2 <- data.frame(author=c('A','B','C','D'), x=c(104,0.2,0,5))
compare_df(d1, d2, ordering_columns='author', tolerance=5, tolerance_type='difference', output='wide') -> Error: 'The two data frames are the same after accounting for tolerance!'

**Expected.** An empty result - a 0-row data.frame for output='wide'/'long', an empty table for 'html' - matching the documented return value.

**Fix.** Wrap the compareDF::compare_df() call in tryCatch() and, on the 'the two data frames are the same' condition, return an empty comparison (or pass stop_on_error = FALSE and handle the empty comparison_df), emitting a message rather than an error.

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p23_identical.R`

### convert_df() silently relabels unrecognised icc_type spellings (incl. psych::ICC()'s own labels) as single-measures 'agreement': an ICC(2,k) entered as 'Average_random_raters' is pooled un-stepped with no warning
`R/main_convert_df.R` (line 610) — wrong-number — found by `wave-1`

**Verdict.** CONFIRMED (reproduced: 'Average_random_raters' through convert_df() is treated as single-measures agreement with no warning; the direct route warns; consistency ICCs under an unrecognised label get the agreement-only V31 note and V43 never fires).

**Claim.** convert_df() calls .normalise_icc_type(x$icc_type, warn = FALSE) and es_from_icc() then receives the already-normalised value, so the route's own 'Unrecognised icc_type ... Treated as agreement' warning can never fire inside the pipeline. Any spelling not in the map (psych::ICC()'s 'Average_random_raters' / 'Single_fixed_raters', McGraw & Wong's 'ICC(C,1)' / 'ICC(A,1)', the one-way 'ICC(1)') is silently treated as single-measures absolute agreement. For an average-measures label that is a wrong point estimate (no Spearman-Brown step-down: -2.303 instead of -1.386, the ~0.9-log-unit error the Rd itself says 'nothing downstream reveals'); for a consistency label it is a wrong estimand (spurious V31 note, V43 mixing flag disarmed, and under icc_agreement_se = 'drop' the row loses its SE for no reason).

**Evidence.** repro_F1_icc_type_silent_relabel.R: data.frame(icc = 0.9, n_sample = 50, n_measurements = 3, icc_type = c('Average_random_raters','ICC(2,k)','ICC(C,1)','Single_fixed_raters')) -> convert_df(measure='icc'): warnings raised = 0; summary es_crude = -2.3025851 (row 1, un-stepped log(1-0.9)) vs -1.3862944 (row 2, stepped log(1-0.75)); icc_type column = 'agreement' for rows 1, 3, 4; flags rows 3/4 = '[INFO] ICC agreement-type SE ...'. Direct es_from_icc(0.9, 50, 3, icc_type = 'Average_random_raters') DOES warn.

**Expected.** A warning or Tier-1 flag naming the unrecognised value inside convert_df() (the route already produces the text), and for an average-measures label the stepped-down estimate -1.386 (R/es_from_ICC.R's own .icc_step_down).

**Fix.** In convert_df() detect the cells .normalise_icc_type() could not map (compare against the map keys, or call once with warn = TRUE) and emit the warning / a Tier-1 '[UNUSUAL] Unrecognised icc_type ... treated as agreement' flag on those rows; add psych::ICC()'s six labels (Single_raters_absolute, Single_random_raters, Single_fixed_raters, Average_raters_absolute, Average_random_raters, Average_fixed_raters), the ICC1/ICC1k codes and McGraw-Wong ICC(A,1)/ICC(C,1)/ICC(A,k)/ICC(C,k) to the map. The same warn = FALSE pattern applies to omega_type / omega_estimator / alpha_type (provenance flags only).

Repro: `audit/repro-2026-09-07/psychometrics-routes/repro_F1_icc_type_silent_relabel.R`

### Every row reporting an OR with a p-value gets a false [DISCORDANT] 'Low CI overlap' flag, because the SE-imputing es_from_or() route is deliberately left running beside es_from_or_pval() and produces a ~1.4x wider interval around the SAME point estimate
`R/main_convert_df.R` (line 779) — false-flag — found by `cross-route-consistency-binary-cor`

**Verdict.** CONFIRMED (reproduced: all 11 or_pval rows carry a Low-CI-overlap flag comparing the p-value SE against the imputed-SE route on the same data).

**Claim.** convert_df() suppresses the SE-imputing es_from_or() route on rows reporting an SE or a CI, but deliberately NOT on rows reporting a p-value (comment at R/main_convert_df.R:772-780). The Category-E cross-method check then compares es_from_or_pval() (exact SE from the p-value) with es_from_or() (marginal-enumeration SE, documented as ~1.4x too wide). The two share an identical point estimate, so one interval is strictly NESTED inside the other, yet the CI-overlap statistic scores the nesting at 38-61% and fires [DISCORDANT] on every such row. The data are arithmetically perfect; the flag is an artefact of the package's own imputation.

**Evidence.** 12 random 2x2 tables (arm sizes 60-400), each entered as `or` + its exact two-sided p-value + all four margins + baseline_risk, through convert_df(measure='or') + summary(flags=TRUE):
  rows flagged DISCORDANT: 11 of 11
  e.g. S1  or=5.685  se_crude=0.18565364 (== the exact SE)  ->
       "[DISCORDANT] Low CI overlap between min/max estimates: 50.9% (threshold: 85%) - min: or, max: or_pval"
       S9  or=92.33  se_crude=0.35611009 (exact)  -> "... 38.5% ... - min: or, max: or_pval"
SAME 11 rows with logor_se supplied instead of or_pval (identical information):
  rows flagged DISCORDANT: 0 of 11
CONTROL: the same 11 p-value rows with n_cases/n_controls removed, so es_from_or() cannot impute an SE at all:
  rows flagged DISCORDANT: 0 of 11, n_estimations_crude = 1, and es_crude/se_crude are byte-identical to the flagged run.
Also reproduced on a single 30/70 vs 15/85 study entered ten ways (s21_flags.R): only the or + or_pval row is flagged, and it is flagged for measure = or, rr, rd, d and r alike.

**Expected.** No flag. The selected estimate is or_pval with the exact SE; es_from_or() contributes only a wider interval around the same point estimate, which is a difference in imputed precision, not discordance between extractions.

**Fix.** Extend .or_uncertainty_reported at R/main_convert_df.R:794-800 to include !is.na(or_pval), keeping the .or_route_requested escape hatch that preserves the route when the user names 'or' in `hierarchy`. Alternatively exclude routes whose SE is imputed rather than reported from the E1/E2/E3 comparator set, or make the CI-overlap statistic ignore nested intervals whose point estimates agree.

Repro: `audit/repro-2026-09-07/cross-route-binary-cor/s22_falseflag.R`

### pool_arms(method='pool') silently destroys mean_se_*: an arm reported as mean + SE loses its dispersion and the study drops out of the meta-analysis
`R/main_pool_arms.R` (line 390) — silent-na — found by `aggregate-pool-compare-formulas`

**Verdict.** CONFIRMED (reproduced: two arms each estimable from mean + SE become one row with mean_se_exp = NA and no warning; the study drops out of the pool entirely, where the correct pooled SE is 0.3592).

**Claim.** In .pool_one_group(), the cols_info$ses loop recomputes every mean_se_* column as `pooled SD / sqrt(pooled n)` and sets it to NA whenever the matching SD column is absent. A multi-arm study that reports means and standard ERRORS but no SDs - a very common presentation - therefore comes back with mean_se_exp = NA and no warning, and convert_df() can no longer estimate anything for it. The plot-bar analogue in the same function (cols_info$plot_ses) already implements the correct recovery, with a comment giving exactly this rationale: 'otherwise recover per-arm SDs from the SE bars themselves (SD = SE * sqrt(n)), Cochrane-pool them, and recompute - so a study reporting only SE error bars (a very common case) keeps a usable pooled interval instead of being dropped'. The identical treatment is missing for the non-plot mean_se_*/mean_pre_se_*/mean_change_se_*/ancova_mean_se_* family. The archived test tests_save/checked/test-pool-arms.R:167 ('pool method: SE recomputed from pooled SD') always supplies mean_sd_exp beside mean_se_exp, so the SD-absent case is untested.

**Evidence.** set.seed(1); a<-rnorm(30,12.5,3.1); b<-rnorm(25,14.2,2.8)
dat2 <- data.frame(study_id=c('S1','S1'), pool_side=c('exp','exp'), n_exp=c(30,25), n_nexp=c(28,28),
                   mean_exp=c(mean(a),mean(b)), mean_se_exp=c(sd(a)/sqrt(30), sd(b)/sqrt(25)),
                   mean_nexp=c(10.1,10.1), mean_se_nexp=c(0.5,0.5))
BEFORE: summary(convert_df(dat2 without pool_side, measure='g')) -> info_used = means_se for both rows, g = 0.9487655 / 1.8282404.
pool_arms(dat2, method='pool', verbose=TRUE) -> mean_se_exp = NA ; warnings captured = NONE.
AFTER : summary(convert_df(pooled, measure='g')) -> 'Crude estimates: 0/1 (0%)', info_used = NA, es = NA, se = NA.
Supplying the value the plot_ses branch would have produced (SD_i = SE_i*sqrt(n_i); .pool_sd_cochrane_multi -> 2.664057; SE = 2.664057/sqrt(55) = 0.3592214) restores the row: g = 1.291081, se = 0.2508796.

**Expected.** mean_se_exp = 0.3592214 for the pooled composite arm, with SD_pooled the Cochrane Handbook 6.5.2.10 pooling of the per-arm SDs recovered as SE*sqrt(n) - the algorithm already coded for plot_mean_se_lo/up in the same function.

**Fix.** In the cols_info$ses loop, when result[[sdc]] is NA, fall back to deriving per-arm SDs from the SE column (sd_i = se_i*sqrt(n_i)), Cochrane-pool them with .pool_sd_cochrane_multi(), and use that. At minimum, add the affected column to na_warned so the loss is not silent.

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p02_pool_se_drop.R`

### pool_arms(method='split') divides the shared arm's event counts but NOT its person-time, doubling every incidence rate ratio
`R/main_pool_arms.R` (line 576) — wrong-number — found by `aggregate-pool-compare-formulas`

**Verdict.** CONFIRMED (reproduced: a control rate of 0.04 becomes 0.02 in both split rows, doubling every incidence rate ratio derived from them).

**Claim.** .split_one_group() divides n_<other>, n_cases_<other> and n_controls_<other> by k but leaves time_<other> untouched. For an incidence-rate design the shared control arm's rate becomes (n_cases/k)/time = rate/k, so every comparison's IRR is inflated by exactly k. The whole point of splitting is to keep the shared arm's rate/risk unchanged while reducing the information it contributes; halving the numerator alone breaks that. The pool branch handles time_ correctly (it is in .pool_cols()$time and is summed), so only the split branch is affected.

**Evidence.** d <- data.frame(study_id=c('S1','S1'), pool_side=c('exp','exp'), n_cases_exp=c(20,25), time_exp=c(500,600), n_cases_nexp=c(40,40), time_nexp=c(1000,1000), n_exp=c(100,120), n_nexp=c(200,200))
Reported control rate = 40/1000 = 0.04.
pool_arms(d, study_id='study_id', pool_side='pool_side', method='split') -> n_cases_nexp = 20, 20 with time_nexp = 1000, 1000, i.e. control rate 0.02.
summary(convert_df(split, measure='irr')) -> IRR = 2.000000 (se 0.3162278) and 2.083333 (se 0.3000000).
The correct per-arm IRRs against the intact control are 1.000000 and 1.041667 (verified by running arm 1 alone through convert_df: es_crude = 1, se = 0.2738613). Every rate ratio is exactly doubled (k = 2).
By contrast pool_arms(method='pool') keeps time_nexp = 1000 with n_cases_nexp = 40 (rate 0.04) and returns IRR = 1.022727 - correct.

**Expected.** IRR = 1.000 and 1.042 with widened SEs; the shared arm's rate must be preserved, so time_<other_side> must be divided by k alongside the counts.

**Fix.** Add time_<other_side> to the shared-side division block in .split_one_group() (simple division by k; it is continuous, so the floor/remainder handling used for counts is not needed).

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p13_pool_time.R`

### pool_arms() leaves the overall n_cases / n_controls margins at the first row's value, producing a row that trips the package's own [INVALID] V7 check and NAs three columns
`R/main_pool_arms.R` (line 238) — wrong-number — found by `aggregate-pool-compare-formulas`

**Verdict.** REPRODUCED by its own auditor; not independently re-run in this pass.

**Claim.** .pool_cols()$counts lists only n_cases_<side> and n_controls_<side>. The un-suffixed overall margins n_cases and n_controls are in no list, so .pool_one_group() inherits them from grp[1, ] while n_exp / n_cases_exp / n_controls_exp are summed and n_sample is recomputed. The output row is therefore arithmetically inconsistent. .split_one_group() has the same gap (it recomputes n_sample but not n_cases/n_controls). Cochrane Handbook Table 6.5.a requires cells AND margins to be summed.

**Evidence.** Two arms with n_cases_exp = 20, 25; n_controls_exp = 80, 95; shared n_cases_nexp = 40, n_controls_nexp = 160; n_cases = 60, 65; n_controls = 240, 255; n_sample = 300, 320.
Both input rows are clean under summary(convert_df(., measure='or'), flags=TRUE) (only the [INFO] duplicate-study_id note).
pool_arms(method='pool') -> n_cases = 60 (correct value 45 + 40 = 85), n_controls = 240 (correct 175 + 160 = 335), n_sample = 420.
summary(convert_df(pooled, measure='or'), flags=TRUE) then raises '[INVALID] 2x2 inconsistency: n_cases + n_controls != n_sample', and under the default correct_inputs = TRUE all three are set to NA: attr(convert_df(pooled,'or'),'raw_data')$n_cases == NA.
pool_arms(method='split') likewise returns n_cases = 60, 65 where the split tables imply 40 and 45, against a recomputed n_sample of 200 and 220.

**Expected.** n_cases = 85, n_controls = 335, n_sample = 420 for the pooled row, and no [INVALID] flag; for the split method, n_cases = n_cases_exp + n_cases_nexp per row.

**Fix.** Add n_cases and n_controls to the recomputation block beside n_sample in .pool_one_group() (n_cases = n_cases_exp + n_cases_nexp when both are available, else NA) and add the same recomputation to .split_one_group().

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p14_pool_margins.R`

### 42125682-ERROR-OR: the pool's documented D2 SE-outlier catch (Wang 2025) is silent on the default path - both passes now raise zero flags
`papers/errors_framework/validation_set/42125682-ERROR-OR/README-42125682.md` (line 147) — missed-flag — found by `validation-set-regression`

**Verdict.** CONFIRMED (reproduced: the default path raises 0 flags on that pool in both passes; the row is reached only with the opt-in se_outlier_missing_n = TRUE, i.e. by D2c). The package behaves as CLAUDE.md describes D2c; what is wrong is the pool README and the paper supplement, which present the catch as a default-path result.

**Claim.** README-42125682.md and notes.txt both state 'One flag per pass, on Wang only' and print the exact string `[UNUSUAL] SE outlier, ratio method: SE = 0.033 (9x tighter than the cohort median SE (0.291)) (from or_ci)` for Pass A and Pass B. On the current tree `summary(convert_df(df, measure = 'or'), flags = TRUE)` raises ZERO flags in either pass. The row is dropped from D2/D2b before comparison because it carries no n_sample, and no threshold reaches it (still silent at se_ratio_extreme = 2 and at iqr_mult = 1). The only route to the documented catch is D2c (`se_outlier_missing_n`), which is opt-in and defaults to FALSE. CLAUDE.md's D2c section acknowledges the new behaviour ('every check was silent'), but the pool's own README/notes.txt still document the old catch as current, so the meta-analysis error the pool exists to demonstrate now goes uncaught with the documented call.

**Evidence.** $ Rscript or_missed.R
#### pass forest  (documented: 'One flag per pass, on Wang only')
  flag_options=  -> total flags = 0 ; row5 = ''
  flag_options=se_ratio_extreme=2  -> total flags = 1 ; row5 = ''
  flag_options=se_ratio_extreme=1.5,iqr_mult=1  -> total flags = 2 ; row5 = ''
  flag_options=se_outlier_missing_n=TRUE  -> total flags = 1 ; row5 = '[UNUSUAL] SE outlier, no sample size: SE = 0.033 is 9.4x tig'
#### pass team
  flag_options=  -> total flags = 0 ; row5 = ''
  flag_options=se_outlier_missing_n=TRUE  -> total flags = 1 ; row5 = '[UNUSUAL] SE outlier, no sample size: SE = 0.033 is 9.4x tig'

The pool's own saved results/pass_a.xlsx and pass_b.xlsx (2026-09-02) also carry no flag on any row, so the stale artefact is the README/notes text, and the pool now contributes zero true positives at defaults.

**Expected.** Either (a) D2c defaults to TRUE so the documented Wang catch fires at defaults as README-42125682.md states, or (b) README-42125682.md, notes.txt and index.Rmd are updated to say the catch requires flag_options = list(se_outlier_missing_n = TRUE), and the pilot's sensitivity figures are recomputed accordingly.

**Fix.** Update README-42125682.md + notes.txt + index.Rmd to state that the catch is opt-in via se_outlier_missing_n = TRUE and re-render the supplement, or flip the D2c default. Do not ship a supplement asserting a flag string the package no longer emits.

Repro: `audit/repro-2026-09-07/validation-set-regression/or_missed.R`


## MINOR (57)

### data_extraction_sheet(measure = 'dw'/'gw'/'mdw', type_of_measure = 'natural') omits the endpoint mean columns needed by the top-ranked within-group route
`R/data_extraction.R` (line 641) — other — found by `columns-registration`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The dw/gw/mdw branch under type_of_measure = 'natural' assembles cols_pre_means + cols_paired_statistics only. cols_pre_means holds the BASELINE means (mean_pre_*) and the change scores, but not the ENDPOINT means (mean_exp, mean_sd_exp, mean_se_exp, mean_ci_lo_exp, mean_ci_up_exp and their nexp twins). The dw hierarchy's highest-ranked non-user methods -- means_sd_pre_post_single_group, means_se_pre_post_single_group, means_ci_pre_post_single_group -- all need a pre AND a post mean, so they cannot be filled from the sheet the package generates for that measure. (type_of_measure = 'natural+converted' does include them.)

**Evidence.** 'mean_exp' %in% names(data_extraction_sheet(measure='dw', extension='data.frame')) is FALSE while 'mean_pre_exp' %in% ... is TRUE. A dw row carrying the sheet's pre-means block alone gives es_crude = NA with guidance "Pre/post means + SDs (single group): add 'mean_exp' + 'mean_sd_exp'"; adding those two columns gives es_crude = 1, info_used = means_sd_pre_post_single_group.

**Fix.** Add cols_means_post/inf_means_post (or at least mean_exp, mean_sd_exp, mean_se_exp, mean_ci_lo_exp, mean_ci_up_exp and their nexp twins) to the type_of_measure == 'natural' arm of the dw/gw/mdw branch at R/data_extraction.R:641.

Repro: `audit/repro-2026-09-07/columns-registration/repro_sheet_irr_dw.R`

### Zero-cell 2x2 tables feed the +0.5-corrected arm sizes (N+2) to Hedges' J and the t critical value, so g, g_se and the d/g CIs differ from the same table entered as OR + SE
`R/es_from_2x2.R` (line 223) — wrong-number — found by `binary-2x2-phi-chisq-prop`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** es_from_2x2() adds 0.5 to all four cells in place for zero-cell rows (:196-200) and only afterwards computes n_exp <- n_cases_exp + n_controls_exp (:223-224), so each arm gains +1 and .es_from_d() receives df = N instead of N - 2 for Hedges' J and for qt(.975, df) in the d and g intervals. The @details say the correction feeds 'the OR, the RR, and the SMD (D/G) converted from the OR' and 'does not feed anything else'; the degrees of freedom are a property of the study's actual sample size. The same corrected table entered through es_from_or_se(or, logor_se, n_exp, n_nexp) with the true arm sizes returns a different g and different CIs. Magnitude: 2.2% on g and g_se at N = 10, 0.45% at N = 20, 0.1% at N = 40; d itself is unaffected.

**Evidence.** J <- function(df) exp(lgamma(df/2)-0.5*log(df/2)-lgamma((df-1)/2))
table 0/5/3/2  (N=10): es_from_2x2 d=-1.50754, g=-1.39107 = d*J(10);  es_from_or_se(same corrected OR 0.0733, se 1.7127, n_exp=5, n_nexp=5): g=-1.36086 = d*J(8); ratio 1.0222; g_se 0.86148 vs 0.84277; d_ci_lo -3.58775 vs -3.66044
table 0/10/5/5 (N=20): g -1.61466 = d*J(20) vs -1.60744 = d*J(18); ratio 1.0045
table 0/20/10/10 (N=40): g -2.00873 = d*J(40) vs -2.00668 = d*J(38); ratio 1.0010
Non-zero table 40/60/20/80: g(2x2) = 0.5387082 = d*J(198) (correct df, no discrepancy)

**Fix.** Compute n_exp/n_nexp for .es_from_d() from the raw cells (raw_cases_exp + raw_controls_exp, already saved at :186-189) rather than from the corrected ones: pass n_exp = raw_cases_exp + raw_controls_exp, n_nexp = raw_cases_nexp + raw_controls_nexp to .es_from_d(). Keep the corrected n_exp_rd/n_nexp_rd for the RD arithmetic only.

Repro: `audit/repro-2026-09-07/binary-2x2/repro_F3_zero_cell_hedges_J_df.R`

### A 2x2 arm with zero participants (0/0 vs c/d, e.g. n_exp = 0 through es_from_2x2_sum) is converted into a null effect with a finite SE and reaches summary() unflagged at measure = 'd'
`R/es_from_2x2.R` (line 196) — missed-flag — found by `binary-2x2-phi-chisq-prop`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The +0.5 correction at :196-200 turns an empty arm (both cells 0) into 0.5/0.5, so a study with no participants in one arm (a blank n_exp read as 0, or n_exp = n_sample handed to es_from_phi) returns logor = 0 (se 2.05), logrr = 0, rd = 0 (se 0.51), d = 0 (se 1.13), g = 0 -- a null effect with an ordinary-looking SE. Nothing declines the row: Tier-1's non-negative check accepts 0, V7 sees no inconsistency, and at measure = 'd' no Tier-2 flag fires at all (at 'or' only F2's 'Implausibly large SE' backstop trips by 0.047). The row enters the pool as a null study. metafor's escalc applies the same arithmetic on such a table, so this is an input-validation gap rather than a formula error, but an arm of size 0 cannot be a study and is a transcription-error signature.

**Evidence.** es_from_2x2(n_cases_exp=0, n_cases_nexp=10, n_controls_exp=0, n_controls_nexp=10)
  logor 0 | logor_se 2.047065 | logrr 0 | logrr_se 1.023533 | rd 0 | rd_se 0.5117663 | d 0 | d_se 1.128606 | g 0
convert_df(data.frame(study_id=c('empty_arm','ok'), n_cases_exp=c(0,5), n_exp=c(0,20), n_cases_nexp=c(10,4), n_nexp=c(20,20)), measure='d') |> summary(flags=TRUE):
  empty_arm  2x2_sum  es_crude 0.0000000  se_crude 1.1286062  flags_crude ''    input_validation: '' ''
(measure='or': es 1.0, se 2.047, only '[UNUSUAL] Implausibly large SE for N=20: SE=2.047 (ceiling ~2.00)')
Also reached from es_from_phi(phi=0.3, n_sample=100, n_cases=50, n_exp=100) -> logor 0, se 2.00988, d 0, d_se 1.1081.

**Fix.** In es_from_2x2(), extend the bad_cell guard: empty_arm <- (n_cases_exp + n_controls_exp) <= 0 | (n_cases_nexp + n_controls_nexp) <= 0 (NA-safe) and NA the four cells for those rows before the correction; in .validate_input_data() add n_exp/n_nexp/n_sample == 0 to the [INVALID] checks (a zero sample size is as impossible as a negative one).

Repro: `audit/repro-2026-09-07/binary-2x2/repro_F5_empty_arm_null_effect.R`

### A reported alpha/omega CI bound > 1 (arithmetically impossible) is accepted by es_from_cronbach_alpha()/es_from_omega() on the raw scale and then mis-flagged as the package's own Wald interval escaping; on the default Bonett scale it is silently discarded; es_from_icc() refuses it
`R/es_from_ALPHA.R` (line 258) — false-flag — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** es_from_icc() NAs any CI bound with |bound| > 1 before use (its comment: V11's .bounded_columns holds icc but not its CI columns). The alpha and omega routes have no such guard: on alpha_to_es = 'raw' a reported CI [0.90, 1.02] sets the SE and is handed back at its bounds, and B7b then reports '[UNUSUAL] Raw-scale alpha CI upper bound exceeds 1 (1.02) - the symmetric Wald interval escapes the parameter space, consider alpha_to_es = bonett', misdescribing a transcription error in a user-reported bound as an artefact of the package's Wald construction. On the default Bonett scale ci_usable refuses the bound (>= 1) and the row silently falls to the closed form with no flag, so the impossible reported value is never surfaced.

**Evidence.** repro_F5_raw_ci_bound_gt1.R: es_from_cronbach_alpha(0.95, 100, 10, ci = [0.90, 1.02], alpha_to_es = 'raw') -> alpha_se 0.0306, ci [0.9, 1.02], source reported_ci; es_from_omega(...) identical; es_from_icc(0.95, 100, 2, ci = [0.90, 1.02], icc_to_es = 'raw') -> closed_form 0.0098, ci [0.931, 0.969]. Pipeline raw: flag '[UNUSUAL] Raw-scale alpha CI upper bound exceeds 1 (1.02) - the symmetric Wald interval escapes ... consider alpha_to_es = bonett'; pipeline bonett: es -2.9957, se 0.1506 (closed form), flags_crude empty.

**Fix.** Add the out-of-range CI-bound NA-guard of es_from_icc() to es_from_cronbach_alpha() (bound > 1) and es_from_omega() (bound outside [0, 1]); add cronbach_alpha_ci_lo/up and omega_ci_lo/up (and icc_ci_lo/up) to V11's bounded columns; gate B7b/B8b on the *_se_source column.

Repro: `audit/repro-2026-09-07/psychometrics-routes/repro_F5_raw_ci_bound_gt1.R`

### A length-1 sample size is subset by row index without being recycled, silently blanking every row after the first in 9 routes
`R/es_from_ANOVA_means.R` (line 113) — vectorisation — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** es_from_means_sd() subsets n_exp[sel] / n_nexp[sel] with sel = seq_len(n_row) before any recycling, so a length-1 sample size yields c(n, NA, NA, ...). d, g, r, z, logor and all their SEs and CIs go NA for rows 2..k while md / md_se stay correct, so the returned column is partly populated and nothing warns. Same shape in es_from_means_se, es_from_means_ci, es_from_med_quarts, es_from_med_min_max, es_from_med_min_max_quarts, es_from_plot_means (n_exp/n_nexp) and es_from_prop_single_group, es_from_prop_single_group_counts (n_sample, which blanks prop_se and the CI while keeping prop). This is the exact defect CLAUDE.md records as already fixed for es_from_cronbach_alpha()/es_from_icc() ('A length-1 n_sample/n_items/n_measurements must be recycled BEFORE that subsetting, or every row after the first gets an NA SE while keeping a correct point estimate'), and es_from_pearson_r() — named there as the correct idiom — recycles properly.

**Evidence.** M <- list(mean_exp=c(10,11,12), mean_sd_exp=c(2,2,2), mean_nexp=c(8,8,8), mean_sd_nexp=c(2,2,2))
do.call(es_from_means_sd, c(M, list(n_exp=rep(50,3), n_nexp=rep(50,3))))
  d  1.0 1.5 2.0 ; d_se 0.21213203 0.22638463 0.24494897 ; g 0.99232 1.48849 1.98465
do.call(es_from_means_sd, c(M, list(n_exp=50, n_nexp=50)))   # identical numbers, one value
  d  1  NA  NA ; d_se 0.21213203 NA NA ; g 0.99232 NA NA ; md 2 3 4 (still right)
es_from_prop_single_group(prop=c(.2,.3,.4), n_sample=200) -> prop_se 0.0282843 NA NA
contrast: es_from_pearson_r(pearson_r=c(.2,.3,.4), n_sample=100) -> r_se 0.0964836 0.0914584 0.0844232 (recycles)
Full affected list printed by repro_scalar_n_family.R: es_from_means_ci, es_from_means_sd, es_from_means_se, es_from_med_min_max, es_from_med_min_max_quarts, es_from_med_quarts, es_from_plot_means, es_from_prop_single_group, es_from_prop_single_group_counts.

**Fix.** Recycle the sample sizes to n_row at the top of each affected route before any [sel] subsetting — n_exp <- rep_len(n_exp, n_row) etc., erroring when the length is neither 1 nor n_row — mirroring the fix already applied in es_from_cronbach_alpha()/es_from_icc().

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/repro_scalar_n_family.R`

### Route parity gap at coefficient = 1: on hakstian_whalen alpha returns es = 1 / se = NA while omega returns es = NA; on raw with the closed form alpha returns se = 0 (then flagged [INVALID] SE is zero) while omega returns se = NA
`R/es_from_OMEGA.R` (line 301) — other — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Two undocumented asymmetries between the twin routes. (1) es_from_cronbach_alpha() keeps alpha = 1 as a valid point estimate on the HW scale (valid_es excludes 1 only on bonett; the comment cites metafor AHW returning yi = 1) whereas es_from_omega()'s `transformable` excludes omega >= 1 on bonett AND hakstian_whalen. (2) On the raw scale with the closed form, alpha = 1 gives se = 0 (deliberately not passed through .positive_or_na, comment: 'documented boundary ... V40 stays silent about') whereas omega passes its result through .positive_or_na() and gets se = NA; the alpha row then reaches summary() with se = 0 and is flagged '[INVALID] SE is zero', so the route comment ('legitimately yields se = 0') and Tier-2 disagree about whether that row is usable (rma() aborts on a zero variance). Neither asymmetry is on the deliberate list in tests/testthat/test-reliability-route-parity.R, whose x = 1 assertion covers the Bonett scale only.

**Evidence.** repro_F4_hw_boundary_asymmetry.R: es_from_cronbach_alpha(1, 100, 10, alpha_to_es = 'hakstian_whalen') -> alpha 1, alpha_se NA; es_from_omega(1, n_sample = 100, n_items = 10, omega_to_es = 'hakstian_whalen', omega_se_source = 'closed_form') -> omega NA. es_from_cronbach_alpha(1, 100, 10, alpha_to_es = 'raw') -> alpha 1, alpha_se 0, source closed_form; es_from_omega(1, 100, 10, 'raw', closed_form) -> omega 1, omega_se NA, source NA. Pipeline (alpha_to_es = 'raw'): row flagged '[INVALID] SE is zero (from cronbach_alpha); [UNUSUAL] Near-perfect alpha'.

**Fix.** Make omega's `transformable` mirror alpha's valid_es on HW (omega == 1 kept with se = NA) or make alpha's valid_es exclude 1 on HW too; pass alpha's closed-form result through .positive_or_na() as omega/icc do (dropping the se = 0 special case), or exempt the row from C2. Extend the parity test's x = 1 assertions to the raw and hakstian_whalen scales.

Repro: `audit/repro-2026-09-07/psychometrics-routes/repro_F4_hw_boundary_asymmetry.R`

### md_se of es_from_means_sd_pre_post() uses the raw r_pre_post: an out-of-range r (|r| >= 1) NAs d_se/g_se but leaves md_se finite and wrong on a direct call
`R/es_from_PAIRED_MEANS.R` (line 183) — wrong-se — found by `prepost-two-group`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The SMD kernels pass r through .guard_r_pre_post() (|r| >= 1 -> NA), so d_se and g_se are NA for an impossible correlation; but the md block beside them (md_var_exp <- (sd_pre^2 + sd_post^2 - 2 * r_pre_post_exp * sd_pre * sd_post)/n_exp) applies .nonneg_or_na() to the SDs only and no guard to r. With r = 1.5 the cross term over-subtracts and md_se is 0.392 against 0.985 at r = 0.99 (inverse-variance weight 6.3x too large); with a small baseline SD (sd_pre = 1, sd_post = 5) the radicand stays positive and md_se = 1.1635 lies below the entire envelope [1.246, 1.534] that any valid r in [-1, 1] can produce; with r = 60 (a correlation typed as a percentage) the radicand is negative and the route emits NaN plus a base-R 'NaNs produced' warning instead of NA. Direct-call only: convert_df() is protected because V11 voids |r| > 1 and refills the default before the route runs (verified). This is the gap R/internal_guards.R documents for the exported routes, and the same shape as AUDIT-456 (single-group mdw), which was fixed for the SDs but not for r.

**Evidence.** es_from_means_sd_pre_post(10,14,4,5,11,12,6,5.5,25,40, 0.99,.45): d_se=0.22554 md_se=0.98476 md_ci=[1.032, 4.968]
es_from_means_sd_pre_post(10,14,4,5,11,12,6,5.5,25,40, 1.5, .45): d_se=NA g_se=NA md=3 md_se=0.39211 md_ci=[2.216, 3.784]
es_from_means_sd_pre_post(10,14,1,5,11,12,6,5.5,25,40, 1.5, .45): d=3.8333 d_se=NA md_se=1.16351 (valid-r envelope [1.246495, 1.534194])
r_pre_post_exp = 60: md_se = NaN with warning 'Production de NaN'
Through convert_df(measure='md') the same row gives se = 1.3252 (means_sd) with flags '[INVALID] Out-of-range correlation: r_pre_post_exp = 1.5 ... set to missing; [INFO] Default r_pre_post = 0.8 used'

**Fix.** In es_from_means_sd_pre_post() build the md variance from the guarded correlation and the zero-aware cross term: r_g_exp <- .guard_r_pre_post(r_pre_post_exp); md_var_exp <- (md_sd_pre_exp^2 + md_sd_exp^2 - .pre_post_cross(r_g_exp, md_sd_pre_exp, md_sd_exp)) / n_exp (same for nexp). Add a case to tests/testthat/test-input-guards.R (r in {1, 1.5, -1.5, 60}) asserting md_se is NA and no warning is emitted.

Repro: `audit/repro-2026-09-07/prepost-two-group/repro_md_se_invalid_r.R`

### mdw variance block uses the unguarded r_pre_post_exp: |r| > 1 gives dw = NA but a finite, inflated mdw_se (r < -1) or NaN plus a stray warning (r > 1)
`R/es_from_PAIRED_SINGLE_GROUP.R` (line 186) — wrong-se — found by `prepost-single-group`

**Verdict.** CONFIRMED, and it reaches convert_df(): the row with r_pre_post_exp = -1.5 is flagged [INVALID] yet keeps mdw_se 5.495 (the value the invalid r produces) instead of the default-r value.

**Claim.** The SMD kernel neutralises an impossible correlation with .guard_r_pre_post() (|r| >= 1 -> NA), so dw/gw come back NA. The mdw block at lines 184-189 recomputes the change variance from the RAW r_pre_post_exp[nn_miss]. For r = -1.5 it returns mdw_se = 5.495, above the largest arithmetically possible change SE at r = -1 (4.919), with a plausible-looking CI, while d_se is NA on the same row; for r = 1.5 the radicand goes negative and the route emits NaN with an unrelated 'NaNs produced' warning. This is the same gap M7 (2026-08-28 audit) closed for negative SDs with .nonneg_or_na(), left open for r. Reach: direct calls (metaumbrella) and convert_df(correct_inputs = FALSE), where the row keeps es = 5, se = 5.495 beside its [INVALID] V11 flag; under the default correct_inputs = TRUE V11 NAs r and refills the default, so the default path is unaffected.

**Evidence.** f <- es_from_means_sd_pre_post_single_group
f(50, 55, 10, 12, 20, r_pre_post_exp = -1.5): d=0.5 d_se=NA mdw=5 mdw_se=5.49545266561363 mdw_ci=[-6.502, 16.502]
f(50, 55, 10, 12, 20, r_pre_post_exp = -1.0): d=0.5 d_se=NA mdw=5 mdw_se=4.91934955049954   (upper bound: sqrt((10^2+12^2+2*10*12)/20) = 4.9193496)
f(50, 55, 10, 12, 20, r_pre_post_exp =  1.5): [warning] Production de NaN ; d=0.5 d_se=NA mdw=5 mdw_se=NaN mdw_ci=[NaN, NaN]
summary(convert_df(data.frame(study_id=c('bad_neg','bad_pos','ok'), n_exp=20, mean_pre_exp=50, mean_exp=55, mean_pre_sd_exp=10, mean_sd_exp=12, r_pre_post_exp=c(-1.5,1.5,0.5)), measure='mdw', correct_inputs=FALSE), flags=TRUE):
 bad_neg es=5 se=5.4954527 [INVALID] Out-of-range correlation: 'r_pre_post_exp' = -1.5
 bad_pos es=NA se=NA        [INVALID] Out-of-range correlation: 'r_pre_post_exp' = 1.5
 ok      es=5 se=2.4899799

**Fix.** In es_from_means_sd_pre_post_single_group(), before line 186 add `mdw_r <- .guard_r_pre_post(r_pre_post_exp[nn_miss])` and use `mdw_r` in the mdw_var expression instead of `r_pre_post_exp[nn_miss]` (keep .pre_post_cross()'s zero-SD behaviour: with sd_pre = 0 the cross term must stay 0 even when r is NA, e.g. `mdw_var <- (mdw_sd_pre^2 + mdw_sd_post^2 - .pre_post_cross(mdw_r, mdw_sd_pre, mdw_sd_post)) / n_exp[nn_miss]`). Add r = -1.5 / 1.5 rows to tests/testthat/test-input-guards.R asserting mdw_se is NA and no warning is emitted.

Repro: `audit/repro-2026-09-07/prepost-single-group/repro_mdw_r_out_of_range.R`

### Pre/post means routes build md/mdw and its SE from an unguarded r_pre_post while the SMD half of the same row is NA'd
`R/es_from_PAIRED_SINGLE_GROUP.R` (line 186) — wrong-se — found by `diff-committed-routes`

**Verdict.** CONFIRMED; the same family as the mdw/md_se r-guard findings above, filed a third time from the committed diff (it names the introducing commit and both entry points).

**Claim.** The mdw block of es_from_means_sd_pre_post_single_group() (and the md block of es_from_means_sd_pre_post()) computes Var = (sd_pre^2 + sd_post^2 - 2*r*sd_pre*sd_post)/n from the raw r_pre_post_exp/nexp, which .guard_r_pre_post() has already rejected for the SMD half. Commit 251ce3f added .nonneg_or_na() to the two SDs in exactly this expression but left r unguarded, so one row reports d = NA (correctly refused) beside a finite md/mdw SE derived from an impossible correlation, or a NaN with a 'NaNs produced' warning.

**Evidence.** es_from_means_sd_pre_post_single_group(mean_pre_exp=10, mean_exp=12, mean_pre_sd_exp=1, mean_sd_exp=5, n_exp=30, pre_post_to_smd='morris_drm'):
  r=0.8  d=0.2981424  mdw=2  mdw_se=0.7745967
  r=1.2  d=NA         mdw=2  mdw_se=0.6831301   <- SE built from |r| > 1
  r=5    d=NA         mdw=2  mdw_se=NaN         (+ 'NaNs produced' warning)
es_from_means_sd_pre_post(..., r_pre_post_exp = r_pre_post_nexp = 1.2, ...): d = NA but md = 1 with md_se = 0.9660918 (against 1.095445 at r = 0.8).
metaConvert:::.guard_r_pre_post(1.2) is NA, so the two halves of the same row disagree about the same input.

**Fix.** Apply .guard_r_pre_post() to r_pre_post_exp / r_pre_post_nexp before the mdw_var / md_var expressions in es_from_means_sd_pre_post_single_group() and es_from_means_sd_pre_post(), exactly as .nonneg_or_na() is already applied to the two SDs on the same line.

Repro: `audit/repro-2026-09-07/diff-committed-routes/repro_mdw_r_guard.R`

### es_from_chisq() silently reads the SIGN of a negative chi-square as the direction of association (metafor's signed x2i convention) when margins are present, but returns NA for the same input without margins; undocumented, and reverse_chisq then double-flips
`R/es_from_PHI_CHISQ.R` (line 250) — doc-mismatch — found by `binary-2x2-phi-chisq-prop`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** metafor::conv.2x2 documents x2i as '(signed) chi-square statistics' whose sign selects the direction. es_from_chisq() forwards chisq verbatim, so on a direct call a negative chi-square (an impossible statistic, and the only Tier-1 protection is convert_df's non-negative check) reconstructs a NEGATIVE-association table and converts it (logor -0.98, d -0.54) with no message; reverse_chisq = TRUE then flips it back to positive. Without margins the fallback computes sqrt(chisq/n) = NaN and returns NA. Neither ?es_from_chisq nor ?es_from_chisq_pval mentions that the sign is read, and the two branches of the same function treat the same input differently. Direct callers (all es_from_* are exported and used by metaumbrella) get no Tier-1 protection.

**Evidence.** es_from_chisq(chisq=c(9.52,-9.52), n_sample=c(200,200), n_cases=c(60,60), n_exp=c(100,100))
  row1: logor 0.9808293  d 0.5407595  r 0.3548452
  row2: logor -0.9808293 d -0.5407595 r -0.3548452     <- negative chi-square converted as a negative association
es_from_chisq(chisq=-9.52, n_sample=200, n_cases=60, n_exp=100, reverse_chisq=TRUE) -> logor +0.9808 (double flip)
es_from_chisq(chisq=-9.52, n_sample=200) -> all NA
convert_df(data.frame(chisq=-2, n_sample=100, n_cases=50, n_exp=50), measure='d') -> '[INVALID] Negative input: chisq set to missing' (pipeline protected; direct call not)

**Fix.** Either guard chisq <- ifelse(!is.na(chisq) & chisq < 0, NA_real_, chisq) at the top of es_from_chisq() (mirroring .pval_or_na's contract), or document the signed convention explicitly in @param chisq / @details of es_from_chisq and es_from_chisq_pval and make the fallback branch use sign(chisq)*sqrt(abs(chisq)/n) for consistency.

Repro: `audit/repro-2026-09-07/binary-2x2/repro_F6_signed_chisq_direct_call.R`

### es_from_plot_means returns NA for a row whose two arms carry different error-bar types (SD bar on one arm, SE bar on the other) although both arms have usable dispersion
`R/es_from_PLOTS.R` (line 163) — silent-na — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The SD -> SE -> CI fallback is resolved per row (row_miss <- which(is.na(es$d) & is.na(es$d_se))), not per arm. A row with plot_mean_sd_up_exp for the experimental arm and plot_mean_se_lo_nexp for the control arm has a complete SD for arm 1 and a complete SE for arm 2, but the SD-route result has sd_nexp = NA and the SE-route result has se_exp = NA, so both are NA and the row is silently dropped. Same structure in es_from_plot_ancova_means. The @details text ('always prioritizes information from the sd arguments, then se, then ci') does not say the bar type must match across arms.

**Evidence.** es_from_plot_means(n_exp=20, n_nexp=25, plot_mean_exp=89, plot_mean_nexp=104, plot_mean_sd_up_exp=109, plot_mean_se_lo_nexp=104-21/sqrt(25)) -> d=NA, g=NA, md=NA; es_from_means_sd(89, 20, 104, 21, 20, 25) -> d=-0.7294, g=-0.7166, md=-15, the value every same-type plot configuration in probe3 (one-sided bars, SE row, CI row) reproduces exactly.

**Fix.** Resolve the SD per arm: sd_exp <- first non-NA of (SD-bar SD, SE-bar SE*sqrt(n_exp), CI-bar width/(2*qt(.975, n_exp-1))*sqrt(n_exp)), likewise for nexp, then call es_from_means_sd() once; or add the per-row restriction to @details.

Repro: `audit/repro-2026-09-07/endpoint-two-group/probe3_recycle.R`

### es_from_linreg_* still back-fills the missing arm as n_sample/2, so Hedges' J uses the wrong df (NEWS: 'every d/g route that receives n_sample with a single arm')
`R/es_from_REGRESSION.R` (line 288) — wrong-number — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** es_from_linreg_b_se() (and its siblings, same block) computes n_exp/n_nexp <- ifelse(is.na(.), n_sample_calc/2, .) before calling .es_from_d(), so n_sample=100 with n_exp=20 gives arms 20/50 (df = 68) instead of 20/80 (df = 98). g and g_se differ from the both-arms call: g = 0.6273541 vs 0.6295116, g_se = 0.1597075 vs 0.1602567 (0.3%). d and logor are unaffected because the regression r->d map does not read arm sizes. NEWS.md claims the fix reaches 'every d/g route that receives n_sample with a single arm'.

**Evidence.** es_from_linreg_b_se(linreg_b=2, linreg_b_se=0.5, n_sample=100, n_covariates=1, sd_iv=1.5, n_exp=20)$g = 0.6273541 (g_se 0.1597075); with n_exp=20, n_nexp=80: 0.6295116 (0.1602567); with n_sample alone: 0.6295116.

**Fix.** Add the two n_sample-determines-the-other-arm lines before the n_sample_calc/2 back-fill at R/es_from_REGRESSION.R ~line 288 (or drop the route-local back-fill and let .es_from_d() do it), and qualify the NEWS sentence until then.

Repro: `audit/repro-2026-09-07/diff-uncommitted/s2c_user_r_branch.R`

### es_from_linreg_t() (and the three linreg_b routes) do not hand supplied n_exp/n_nexp to transf.rtod: d/g from a partial r is inverted at 50/50 even when the arms are given (-6.7% at 20/80), unlike es_from_pearson_r()
`R/es_from_REGRESSION.R` (line 318) — wrong-number — found by `correlations-regression`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The 2.0.1 fix that hands supplied arm sizes to metafor::transf.rtod() (NEWS: pearson_r / fisher_z / spearman_rho / user_es) was not applied to the four regression routes. es_from_linreg_t() accepts n_exp/n_nexp '(optional)', uses them for J and the d CI df, but calls .cor_to_smd_vec() without n_exp/n_nexp, so the viechtbauer inversion always uses the balanced h = 4. With n_covariates = 0 the partial r IS the plain r, and the two routes disagree on d and d_se for the same r and arms.

**Evidence.** r0 <- 0.4; n <- 100; t0 <- r0*sqrt(n-2)/sqrt(1-r0^2)   # rp = 0.4 exactly
es_from_linreg_t(linreg_t=t0, n_sample=n, n_covariates=0, n_exp=20, n_nexp=80)[,c('rp','d','d_se','g')] -> 0.4, 0.67874, 0.16031, 0.67353
es_from_pearson_r(pearson_r=r0, n_sample=n, n_exp=20, n_nexp=80)[,c('r','d','d_se','g')]              -> 0.4, 0.72731, 0.16656, 0.72173
es_from_linreg_t(linreg_t=t0, n_sample=n, n_covariates=0)  (no arms)                                   -> d 0.67874 (identical to the arms call: the arms are ignored by the inversion)

**Fix.** In es_from_linreg_t(), keep the supplied arms apart from the n_sample/2 back-fill (the n_exp_supplied / n_nexp_supplied idiom of es_from_pearson_r(), including the n_sample-with-one-arm recovery) and pass them to .cor_to_smd_vec(n_exp = , n_nexp = ). es_from_linreg_b_se/_ci/_pval inherit the fix.

Repro: `audit/repro-2026-09-07/correlations-regression/probe3_regression.R`

### es_from_linreg_b_pval() refuses p = 1 (NA) although the route inverts p to t = 0 and would yield rp = 0 with a finite SE, contradicting the CLAUDE.md rule that p = 1 -> NA applies only where the SE is |es/z|
`R/es_from_REGRESSION.R` (line 577) — silent-na — found by `correlations-regression`

**Verdict.** DECLINED: p = 1 -> NA on the linreg_b routes is the convention documented in NEWS 2.0.1 ('p >= 1 to an infinite SE on the rr, rd, md, ancova_md, mean_change and linreg_b routes'); the finder's alternative is defensible but this is a design choice, not a defect.

**Claim.** The route calls .pval_or_na(linreg_b_pval) with the default se_from_ratio = TRUE under the comment 'se = |b / t|: p <= 0 or p >= 1 is degenerate', but no such SE exists on this route: t = qt(1 - p/2, df) * sign(b) is handed to es_from_linreg_t(), whose rp_se^2 = (1 - rp^2)^2/df is finite at t = 0. p = 1 is the ordinary t = 0 boundary here, exactly the case CLAUDE.md says is kept on the statistic-inverting routes (es_from_pt_bis_r_pval() keeps it). Result: a discontinuity (p = 0.9999 -> rp = 1.3e-5, p = 1 -> NA) and, in convert_df(), the study leaves the pool with guidance that names other columns rather than the p-value.

**Evidence.** es_from_linreg_b_pval(linreg_b=1.5, linreg_b_pval=1, n_sample=100, n_covariates=2)[,c('rp','rp_se','d','d_se')] -> NA NA NA NA
es_from_linreg_t(linreg_t=0, n_sample=100, n_covariates=2)          -> rp 0, rp_se 0.10206, d 0, d_se 0.16413
es_from_linreg_b_pval(..., linreg_b_pval=0.9999, ...)                -> rp 1.28e-05, rp_se 0.10206, d 2.06e-05, d_se 0.16413
es_from_pt_bis_r_pval(pt_bis_r_pval=1, n_exp=30, n_nexp=30)          -> d 0, d_se 0.258 (kept)
convert_df(data.frame(linreg_b=1.5, linreg_b_pval=1, n_sample=100, n_covariates=2), measure='rp'): es NA, flags '', guidance 'Regression coefficient + standard error: add linreg_b_se; ...'.
CLAUDE.md (Input guards table): 'p = 1 -> NA only where the SE is |es / z| (or, rr, rd, md, ancova_md, mean_change, linreg_b)'.

**Fix.** Use .pval_or_na(linreg_b_pval, se_from_ratio = FALSE) in es_from_linreg_b_pval(), correct the inline comment, and remove 'linreg_b' from the |es/z| list in CLAUDE.md and from the NEWS sentence 'p >= 1 to an infinite standard error on the ... linreg_b routes'.

Repro: `audit/repro-2026-09-07/correlations-regression/probe7_edges.R`

### es_from_user_crude()/es_from_user_adj(): scalar n_exp/n_nexp/n_sample/baseline_risk are not recycled on direct multi-row calls, so rows 2..n silently lose their conversions
`R/es_from_USER.R` (line 658) — vectorisation — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The numeric companions are subset by row index (n_exp[idx] etc.) without being recycled to len first, so a length-1 value applies to row 1 only and rows 2..n get NA (g NA, nnt NA) with no error. es_from_cronbach_alpha()/es_from_icc() were fixed for exactly this in 2.0.1 ('Scalar recycling'); the user route was not. convert_df() is unaffected (full-length columns).

**Evidence.** es_from_user_crude(c('d','d','d'), user_es_crude=c(.2,.4,.6), user_se_crude=0.15, target='g', n_exp=30, n_nexp=30) -> g = 0.1974007, NA, NA; the full-length call gives 0.1974007, 0.3948014, 0.5922021. Two 'or' rows with scalar baseline_risk=0.2 -> nnt = -7.5, NA. es_from_cronbach_alpha(c(.8,.9), n_sample=100, n_items=10) recycles correctly (both SEs 0.1505847).

**Fix.** After the missing() defaults in both routes, recycle n_exp, n_nexp, n_sample, n_cases, n_controls, baseline_risk, small_margin_prop, user_se_*, user_ci_lo_*, user_ci_up_* with rep_len when length 1 and len > 1; stop() on any other mismatch.

Repro: `audit/repro-2026-09-07/user-input-route/probe_recycling.R`

### Blank user_es_original_measure_*: the CI-to-SE / SE-to-CI derivations are gated on a non-NA type, so a blank-type row with es + CI loses its SE silently, a CI-only row vanishes, and es + se rows carry no CI
`R/es_from_USER.R` (line 671) — silent-na — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** tests_save/checked/test-ES-USER-CONVERSION.R:21 pins that a blank type is a passthrough, but es_val, se_val, ci_lo and ci_up are computed with '& !is.na(user_es_original_measure_crude)', so the passthrough only works for es + se: es + CI gives se = NA (row reported as 'Missing ES'), CI-only gives es = NA, and es + se gives NA CI bounds in summary(). No message is emitted.

**Evidence.** probe_passthrough2.R: es_from_user_crude(c('ror',NA), user_es_crude=2.5, ci [1.2,5.2], target='logor') -> row 2 logor_se = NA; convert_df(measure='or') row b: es_crude NA, 'Missing ES in input rows'. probe_passthrough_or.R: blank type + es 0.5 + se 0.2, measure='g' -> es_crude 0.5, se_crude 0.2, es_ci_lo/up NA.

**Fix.** Drop the !is.na(user_es_original_measure_*) term from the four generic ifelse() gates in both routes, or warn on blank types that carry a value.

Repro: `audit/repro-2026-09-07/user-input-route/probe_passthrough2.R`

### Direct-call input guards missing on the ratio/rate routes: or_ci_lo = 0 and logreg_t = 0 return se = Inf (not NA); es_from_cases_time() returns finite plausible IRD/NNT for negative person-time or negative counts and nnt = 0 for time = 0
`R/es_from_stand_IRR.R` (line 84) — crash — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The 2.0.1 convention (NEWS: 'A ratio effect size entered through user_es_* with a non-positive confidence bound ... The standard error is now NA, leaving the row visible and unpooled'; 'Person-time risk difference and NNT at baseline_rate = 0 ... Both are now NA') is not applied on three exported routes. es_from_or_ci() takes log(0) = -Inf and .positive_or_na(Inf) keeps Inf, so logor_se, d_se, g_se are Inf; es_from_logreg_t() with t = 0 likewise gives |logOR/0| = Inf. es_from_cases_time() has no guard on time_exp/time_nexp or on the counts: time_exp = -10 yields a finite rate difference 0.55, se 0.2247, nnt 1.82 (the negative time flips the sign of the exposed rate); n_cases_exp = -1 yields rd 0.06, nnt 16.7; time_exp = 0 yields logirr = Inf, rd = -Inf and nnt = 1/-Inf = 0. Inside convert_df() Tier-1 blanks negative inputs and A1 flags the Inf SE, so this is a direct-call issue only, but CLAUDE.md's guard policy says the routes must contain such inputs themselves because they are exported and called by metaumbrella.

**Evidence.** es_from_or_ci(or = 2, or_ci_lo = 0, or_ci_up = 4.5)$logor_se -> Inf (d_se Inf, g_se Inf); es_from_logreg_t(or = 2, logreg_t = 0)$logor_se -> Inf; es_from_cases_time(n_cases_exp = c(5,5,5,-1,5), n_cases_nexp = c(5,5,5,5,-2), time_exp = c(100,0,-10,100,100), time_nexp = 100) -> rows: time_exp=0: logirr Inf, rd -Inf, nnt 0, nnt_se NaN; time_exp=-10: logirr NaN but rd 0.55, rd_se 0.2247, nnt 1.8182, nnt_se 0.7429; n_cases_exp=-1: rd 0.06, nnt 16.67; n_cases_nexp=-2: rd -0.07, nnt -14.29. Through convert_df the Inf rows are flagged '[INVALID] SE is non-finite or undefined' and reach the summary as es_crude = 2 with se_crude = Inf.

**Fix.** Route the CI-derived SE through a guard that maps non-finite to NA (extend .positive_or_na() to treat !is.finite as NA, or add .finite_positive_or_na()), apply it to logor_se in es_from_or_ci()/es_from_logreg_t() and to logrr_se/rd_se in the RR/RD twins; in es_from_cases_time() set time_exp/time_nexp <- .positive_or_na(time) and counts <- .nonneg_or_na(counts) before any arithmetic. Add the routes to tests/testthat/test-input-guards.R.

Repro: `audit/repro-2026-09-07/or-rr-rd-irr-standalone/repro_cases_time.R`

### es_variab_from_means_ci() takes the raw CI difference instead of .ci_width(), so a transposed interval blanks the row instead of giving the same answer
`R/es_variability_from_dispersion.R` (line 224) — silent-na — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** se_exp <- (mean_ci_up_exp - mean_ci_lo_exp) / (2 * qt(0.975, n_exp - 1)) is a signed difference, not .ci_width(). A transposed interval therefore produces a negative SE, hence a negative implied SD, hence log() of a negative number: logvr and logcvr come back NaN with their finite positive standard errors still filled in. R/internal_guards.R states the contract explicitly — 'a transposed interval describes the same interval, so its width is the same and it yields the same result as the correctly ordered one' — and tests/testthat/test-input-guards.R asserts it for every route in its list; the three es_variab_* routes are absent from that list. es_variab_from_means_sd()/_se() likewise do not route their dispersion through .positive_or_na(): a negative SD/SE gives NaN and an exact zero gives -Inf beside a finite SE.

**Evidence.** es_variab_from_means_ci(mean_exp=10, mean_nexp=8, mean_ci_lo_exp=9, mean_ci_up_exp=11,
                        mean_ci_lo_nexp=7, mean_ci_up_nexp=9, n_exp=50, n_nexp=60)
  logvr = -0.093709902  logvr_se = 0.13795123 ; logcvr = -0.31614039  logcvr_se = 0.15943594
same call with the exp bounds transposed (mean_ci_lo_exp=11, mean_ci_up_exp=9):
  logvr = NaN           logvr_se = 0.13795123 ; logcvr = NaN          logcvr_se = 0.15943594
contrast, the contract as honoured elsewhere:
  es_from_md_ci(md=4, md_ci_lo=3, md_ci_up=5, n_exp=50, n_nexp=50)$d ==
  es_from_md_ci(md=4, md_ci_lo=5, md_ci_up=3, n_exp=50, n_nexp=50)$d
Also: es_variab_from_means_sd(mean_exp=10, mean_nexp=8, mean_sd_exp=0, mean_sd_nexp=2, n_exp=50, n_nexp=60)
  -> logvr = -Inf with logvr_se = 0.13795123.

**Fix.** Use se_exp <- .ci_width(mean_ci_lo_exp, mean_ci_up_exp) / (2 * qt(0.975, n_exp - 1)) (and the same for the nexp arm), and pass mean_sd_* / mean_se_* through .positive_or_na() in es_variab_from_means_sd()/_se(). Add the three es_variab_* routes to the B list in tests/testthat/test-input-guards.R.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/uncovered.R`

### OR -> d without a sample size: d and d_se are returned but d_ci_lo/d_ci_up are silently NA (r, z and logor on the same row all carry a CI)
`R/internal_es_from_d.R` (line 219) — silent-na — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .es_from_d() builds the d interval as d +/- d_se * qt(.975, df) with df = n_exp + n_nexp - 2; when the OR route is called with or + logor_se only (no n_exp/n_nexp/n_sample) df is NA and the CI is NA although d and d_se are fully determined by the OR and its SE (d = logOR sqrt(3)/pi). The same row returns a logor CI, an r CI and a z CI (all z-based), so the d CI is the only NA. summary(convert_df(..., measure = 'd')) then reports es_crude = 0.505, se_crude = 0.165 with es_ci_lo/es_ci_up NA and no flag.

**Evidence.** es_from_or_se(or = 2.5, logor_se = 0.3) -> d 0.5051776, d_se 0.1653987, d_ci_lo NA, d_ci_up NA, r 0.3306956 with r_ci (0.1224948, 0.5110168), logor_ci_lo 0.3283015. summary(convert_df(data.frame(study_id = 'x', or = 2.5, logor_se = 0.3), measure = 'd')) -> es_crude 0.5051776, se_crude 0.1653987, es_ci_lo_crude NA, es_ci_up_crude NA, info_used or_se.

**Fix.** In .es_from_d(), use qnorm(.975) as the critical value where df is NA (crit <- ifelse(is.na(df), qnorm(.975), qt(.975, df))) for the d CI, and note the z-vs-t construction in A6's expectation for such rows.

Repro: `audit/repro-2026-09-07/or-rr-rd-irr-standalone/repro_minor_inf_se_and_recycling.R`

### A6 raises a false [DISCORDANT] on the package's own dw/gw/mdw interval at n_exp = 2: route builds qt(.975, n-1) = 12.706, A6 expects qnorm because its within-subject df branch requires n_exp > 2
`R/internal_flags.R` (line 2839) — false-flag — found by `prepost-single-group`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The single-group kernel and the mdw block build every within-group CI as es +/- qt(.975, n_exp - 1) * se and accept n_exp = 2 (d and mdw finite under the default borenstein convention; only g is NA because J(1) is undefined). A6's within-measures branch (R/internal_flags.R:2839-2841) takes t_df = n_exp - 1 only when n_exp > 2; at n_exp = 2 it falls through to the n_i > 4 test, gets t_df = NA and compares the width against 2 * qnorm(.975) * se, so it flags the correctly built interval as 'CI width inconsistent with SE' (expected 4.580 vs actual 29.690 for dw; 30.866 vs 200.098 for mdw). n = 3 and above are clean.

**Evidence.** d6 <- data.frame(study_id=c('n2','n3','n30'), n_exp=c(2,3,30), mean_pre_exp=50, mean_exp=55, mean_pre_sd_exp=10, mean_sd_exp=12, r_pre_post_exp=0.5)
summary(convert_df(d6, measure='dw', verbose=FALSE), flags=TRUE):
 n2  es=0.5 se=1.16833214 ci=[-14.34506743, 15.34506743] [DISCORDANT] CI width inconsistent with SE: expected 4.580, actual 29.690 (from means_sd_pre_post_single_group)
 n3  es=0.5 se=0.82613558 ci=[-3.05457452, 4.05457452]   (no flag)
 hand CI for the n=2 row, es +/- qt(.975, 1) * se: -14.345067 15.345067  (identical to the route's CI)
measure='mdw': n2 es=5 se=7.8740079 ci=[-95.05, 105.05] [DISCORDANT] CI width inconsistent with SE: expected 30.866, actual 200.098

**Fix.** In .flag_es_quality()'s A6 block change the within-measures condition `n_exp_i > 2` (R/internal_flags.R:2839) to `n_exp_i >= 2` so t_df = n_exp_i - 1 >= 1 is used, matching the qt(.975, n - 1) construction in .single_group_pre_post_to_smd() and the mdw block; alternatively NA the d/mdw SE at n = 2 in the route so that d, g and mdw share one n-guard. Add an n_exp = 2 row to tests/testthat/test-audit-pre-post.R asserting no A6 flag.

Repro: `audit/repro-2026-09-07/prepost-single-group/repro_a6_n2_within.R`

### B6b stamps [INVALID] on a correct 2x2 row whose Wald RD bound escapes [-1, 1]; the identical phenomenon on alpha/ICC (B7b/B8b) is [UNUSUAL] by the package's own convention
`R/internal_flags.R` (line 3260) — false-flag — found by `binary-2x2-phi-chisq-prop`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** For a perfect-association table (25/0/0/25), es_from_2x2() returns rd = -0.9615 with the Wald interval [-1.036, -0.887] -- bit-identical to metafor::escalc(measure='RD') -- and B6b (:3247-3262) tags the row '[INVALID] RD CI bound outside [-1, 1]'. The data are a valid table and the point estimate is valid; the bound escaping the parameter space is a property of the symmetric Wald construction on a bounded parameter, not an impossible datum. CLAUDE.md reserves [INVALID] for 'mathematically impossible' / 'genuinely closed relations' (V15 note) and documents B7b/B8b -- 'a Wald CI bound escaping the parameter space while the point estimate is valid' -- as [UNUSUAL]. B6b is the only member of that family carrying [INVALID]; it predates the convention (introduced in 1.1.0, commit f557dd5) and its pinned tests (tests_save/checked/test-flags.R:586, tests/testthat/test-audit-rd-nnt.R:94) grep only 'CI bound outside', not the tag.

**Evidence.** convert_df(data.frame(study_id='perfect_25_0_0_25', n_cases_exp=25, n_controls_exp=0, n_cases_nexp=0, n_controls_nexp=25), measure='rd') |> summary(flags=TRUE):
  es_crude -0.9615385  se 0.03808992  CI [-1.036193, -0.88688359]
  flags_crude: [INVALID] RD CI bound outside [-1, 1]: CI lower = -1.036 (from 2x2)
metafor: summary(escalc(measure='RD', ai=25,bi=0,ci=0,di=25)) -> yi 0.9615385, CI [0.8868836, 1.036193] (same interval, sign convention apart)
Same phenomenon on ICC: convert_df(data.frame(icc=0.97, n_sample=12, n_measurements=2), measure='icc', icc_to_es='raw') -> es 0.97, ci_up 1.004925, flag '[UNUSUAL] Raw-scale ICC CI bound outside [-1, 1]: CI upper = 1.005 - the symmetric Wald interval escapes the parameter space ...'

**Fix.** In .flag_bounds_violations() B6b block (:3259-3261) change the tag to [UNUSUAL] and reword: '[UNUSUAL] RD CI bound outside [-1, 1]: CI lower = ... - the symmetric Wald interval escapes the parameter space (point estimate is valid)'. The two pinned tests match on 'CI bound outside' only, so they keep passing; update the CLAUDE.md Category B line to list B6b beside B7b/B8b.

Repro: `audit/repro-2026-09-07/binary-2x2/repro_F4_B6b_invalid_on_correct_table.R`

### V47 flags a CORRECT study-reported agreement-ICC SE as 'looks like a Bonett-scale SE' (gate calibrated on the closed form V31 itself calls anti-conservative)
`R/internal_flags.R` (line 2358) — false-flag — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** V47's n-aware gate 3(1-rho)/sqrt(n-2) is only ~1.5-1.6x the k=2 raw closed form ((1-rho)(1+rho)/sqrt(n-1) for the ICC). The package documents (V31, ?es_from_icc) that for an absolute-agreement ICC(2,1) that closed form understates the SE by 1.9x-50x and asks the user to supply the study's own icc_se. Supplying a correct one now trips V47 [UNUSUAL] once the true sampling SD exceeds ~1.6x the closed form, which modest rater variance produces: Monte Carlo (two-way random, ICC(2,1)=0.80, k=2, n=200, rater variance 25% of the non-subject variance, 3000 reps) gives sd(ICC-hat) = 0.0546 vs closed form 0.0255 (ratio 2.14) against gate 0.0426 -> flagged. The same 1.6x margin applies to a 2-item alpha, where the package's own simulation reports the closed form 37% too small on dichotomous items (true/closed ~1.59x).

**Evidence.** s7_v47_agreement_icc.R: 'n=200 rater var=0.25: MC sd of ICC(2,1)=0.0546 | closed form raw=0.0255 (ratio 2.14) | V47 gate=0.0426 | V47 fires on the TRUE SE: TRUE' (n=500, 10% share: ratio 1.63, 0.0263 vs gate 0.0269, a near miss). 'k=2 alpha: 1.4x FALSE | 1.6x TRUE'. Flag text on the row: "[UNUSUAL] 'icc_se' = 0.0546 is above the ceiling of a raw-scale standard error for ICC = 0.8 ... looks like a Bonett-scale (ln(1 - ICC)) standard error".

**Fix.** Exempt or loosen the gate for agreement-type ICC rows (e.g. fire only when se_r > max(gate, 0.7*sqrt(2/(n-2))), the Bonett floor), or reword the message to 'larger than the (n, k) closed form allows' and note in ?es_from_icc / V31 that a reported agreement SE can trip V47.

Repro: `audit/repro-2026-09-07/diff-uncommitted/s7_v47_agreement_icc.R`

### V46 goes silent under omega_se_source = 'closed_form' even when n_sample/n_items are missing and the row is still dropped from the pool
`R/internal_flags.R` (line 2307) — missed-flag — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** V46 is gated on the argument value (!identical(omega_se_source, 'closed_form')) with the comment 'Silent under closed_form, where the row is pooled'. The closed form needs n_sample > 2 and n_items >= 2; a row lacking either keeps se = NA and leaves the pool with an empty flag string -- the silent drop V46 was written to name (COLIVE M6).

**Evidence.** summary(convert_df(data.frame(study_id=c('A','B'), omega=c(0.9,0.85), n_sample=200, n_items=c(NA,10)), measure='omega', omega_se_source='closed_form'), flags=TRUE): row 1 es_crude NA, se_crude NA, flags_crude '' ; row 2 pooled with se 0.1059. Only guidance=TRUE mentions the missing n_items.

**Fix.** Gate on the row's actual SE availability: under closed_form treat a row as bare when it has no omega_se/CI AND (is.na(n_sample) | n_sample <= 2 | is.na(n_items) | n_items < 2), and name the missing count in the message.

Repro: `audit/repro-2026-09-07/diff-uncommitted/s8c_misc2.R`

### V47 flags a CORRECT study-reported ICC(2,1) SE as a scale error whenever rater variance is non-negligible (its gate is 3x the one-way closed form the package documents as anti-conservative by up to 50x for agreement ICCs); the same interval entered as icc_ci_lo/up is not checked
`R/internal_flags.R` (line 2326) — false-flag — found by `wave-1`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** V47's ceiling for icc_se is 3(1 - rho)/sqrt(n - 2), a multiple of the (n, k) closed form. ?es_from_icc, V31 and CLAUDE.md state that for the default icc_type = 'agreement' that closed form under-states the true sampling SD by a factor that grows with n (weight inflated 47-50x at n = 1000) and recommend supplying the study's own icc_se or CI as the remedy. A correct reported SE therefore exceeds the gate at large n and V47 reports it as '[UNUSUAL] ... looks like a Bonett-scale (ln(1 - ICC)) standard error, a CI half-width or a variance', misdirecting the reviewer toward a non-existent transcription error. The check keys on the icc_se column only: the identical interval supplied as icc_ci_lo / icc_ci_up gives the same weight and no flag.

**Evidence.** repro_F7_v47_correct_icc21_se.R (two-way DGP rho = 0.8, k = 2, rater_share = 0.5, the grid ?es_from_icc uses): n = 1000: empirical SD of the ICC(2,1) estimator over 2000 reps = 0.0912; one draw's psych::ICC F-based CI [0.470, 0.923] -> reported raw SE 0.1155; closed-form raw SE 0.0098; V47 gate 0.0160; convert_df(data.frame(icc = 0.832, n_sample = 1000, n_measurements = 2, icc_se = 0.1155), measure = 'icc') + summary(flags = TRUE) -> '[UNUSUAL] icc_se = 0.116 is above the ceiling of a raw-scale standard error for ICC = 0.832 (3 (1 - ICC)/sqrt(n - 2) = 0.016 at n = 1000) - looks like a Bonett-scale ... standard error, a CI half-width or a variance'. Same interval via icc_ci_lo/up: se_crude 0.4927 (identical), V47 fires: FALSE. (At n = 200 the particular F-CI drawn was narrow and did not trip the gate; the effect is draw-dependent, but the gate 0.028 is 3.3x below the empirical SD 0.0926 there too.)

**Fix.** In V47, for measure icc with icc_type resolving to agreement, either drop the closed-form-based ceiling (keep only the 1 - rho bound) or reword the message to say the SE exceeds the one-way approximation (which V31 already documents as too small) rather than calling it a scale error; apply the same gate to a reported CI half-width so the verdict does not depend on which column the extractor filled.

Repro: `audit/repro-2026-09-07/psychometrics-routes/repro_F7_v47_correct_icc21_se.R`

### F1 'Implausibly small SE' false-fires on correct ANCOVA-adjusted rows once cov_outcome_r >= 0.955 (z) / 0.97 (d, g)
`R/internal_flags.R` (line 4221) — false-flag — found by `ancova`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The F1 floor (0.5/sqrt(N) for d/g, 0.3/sqrt(N) for z) is flat in the covariate correlation, but the ANCOVA sampling variance is (1-R^2)(1/n1+1/n2) + d^2/(2N) (Cooper eq. 12.26), so a correctly computed adjusted SE drops below the floor at large R and is flagged [UNUSUAL]. The F-family comment already applies exactly this reasoning to partial correlations ('F1's flat floor does not shrink with (1 - rp^2) ... would false-fire on a valid row') but no equivalent shrink is applied to adjusted d/g/z rows.

**Evidence.** dat <- data.frame(study_id='A', n_exp=50, n_nexp=50, n_cov_ancova=1, cov_outcome_r=0.97, ancova_md=0.1, ancova_md_sd=1); summary(convert_df(dat, measure='d'), flags=TRUE)$flags_adjusted -> "[UNUSUAL] Implausibly small SE for N=100: SE=0.0487 (floor ~0.0500)"; se_adjusted = 0.04865136 == sqrt(100*(1-0.97^2)/2500 + d^2/200) = 0.04865136 (Cooper 12.26 exactly). measure='z' at R=0.97: SE=0.0244 vs floor 0.0300, flagged. Scan over R in 0.90..0.99: first R firing F1 = 0.97 (d), 0.97 (g), 0.955 (z).

**Fix.** In .flag_se_plausibility(), when info_used[i] is an adjusted route (grepl('adj|ancova')) and the row's raw cov_outcome_r is usable, set se_floor <- se_floor * sqrt(1 - R^2) for d/g/z (keep the existing (1 - es^2) scaling for r). Add a test with cov_outcome_r = 0.97 asserting no F1 flag.

Repro: `audit/repro-2026-09-07/ancova/repro_findings.R`

### n_cov_ancova is never validated: a negative value silently ADDS degrees of freedom; q >= N-2 silently yields an NA row
`R/internal_flags.R` (line 458) — missed-flag — found by `ancova`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .positive_columns() lists n_items and n_measurements but not n_cov_ancova, so a negative covariate count passes Tier 1 untouched and enters df = N - 2 - q with the wrong sign (J, d/g CIs and md CIs all move); a non-integer value is accepted; and q >= N - 2 gives df <= 0 so g and every CI become NaN and the summary row is NA with an empty flags column (only a .d_j console warning).

**Evidence.** 'n_cov_ancova' %in% metaConvert:::.positive_columns() -> FALSE. dat <- data.frame(study_id=c('A','B','C'), n_exp=30, n_nexp=30, n_cov_ancova=c(-3,1,60), cov_outcome_r=0.5, ancova_md=0.5, ancova_md_sd=1); summary(convert_df(dat,'g'), flags=TRUE): row1 es 0.4276632 (J(61)=0.9876458), row2 0.4272858 (J(57)=0.9867744), row3 es NA; flags_adjusted empty on all three. For comparison n_items = -3 on an alpha row gives "[INVALID] Negative input: 'n_items' set to missing".

**Fix.** Add 'n_cov_ancova' to .positive_columns(); add a Tier-1 check n_cov_ancova >= n_exp + n_nexp - 2 -> '[INVALID] ANCOVA residual df <= 0' on rows carrying any adjusted input; optionally flag non-integer values.

Repro: `audit/repro-2026-09-07/ancova/repro_findings.R`

### Tier-1 asymmetric-CI check treats a user NNT interval as additive and raises [INFO] on a correctly asymmetric NNT CI
`R/internal_flags.R` (line 1127) — false-flag — found by `user-input-route`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The user-triplet scale detection log-transforms or/rr/hr/irr only; an entered nnt is checked on the additive scale, yet an NNT CI is the inverse of an RD interval and asymmetric by construction (10 [6, 30] is exactly symmetric on the RD scale).

**Evidence.** convert_df(data.frame(user_es_original_measure_crude='nnt', user_es_crude=10, user_ci_lo_crude=6, user_ci_up_crude=30), measure='nnt'); summary(., flags=TRUE) -> "[INFO] Asymmetric CI for 'user_es_crude' (>50% asymmetry)". es_from_rd_se(0.1, 0.03401423) builds exactly nnt_ci = [6, 30] from a symmetric RD interval.

**Fix.** In the user-triplet branch of .validate_input_data(), when the detected type is 'nnt' invert estimate and bounds (1/x) before the symmetry test, as the ratio types are log-transformed.

Repro: `audit/repro-2026-09-07/user-input-route/probe_nnt_ci.R`

### B7b/B8b (raw-scale reliability CI escaping the parameter space) has no omega counterpart: an omega CI upper bound above 1 is silent
`R/internal_flags.R` (line 3306) — missed-flag — found by `flags-tier2-a`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Under omega_to_es = "raw" the package builds a symmetric Wald interval omega +/- 1.96*se (and hands a reported CI back verbatim); when the upper bound exceeds 1 nothing fires. .flag_bounds_violations() contains no `measure == "omega"` branch at all -- grep("omega", deparse(.flag_bounds_violations)) returns character(0) -- so B7b (alpha) / B8b (ICC) have no third sibling. This is the exact shape of gap the COLIVE M9 fix (C9 near-perfect omega) and tests/testthat/test-reliability-route-parity.R exist to prevent, and it is not among that file's listed deliberate asymmetries.

**Evidence.** Identical inputs (coefficient 0.97, reported natural-scale SE 0.02, n = 20 -> Wald upper 1.0092), one row each:
  alpha_to_es="raw"  es=0.9700 se=0.0200 ci=[0.9308, 1.0092] -> [UNUSUAL] Raw-scale alpha CI upper bound exceeds 1 (1.009) ...
  icc_to_es="raw"    es=0.9700 se=0.0200 ci=[0.9308, 1.0092] -> [UNUSUAL] Raw-scale ICC CI bound outside [-1, 1]: CI upper = 1.009 ...
  omega_to_es="raw"  es=0.9700 se=0.0200 ci=[0.9308, 1.0092] -> (NONE)
Direct internal call .flag_bounds_violations(es=0.97, se=0.02, ci_lo=0.9308, ci_up=1.0092, measure=<m>, exp=FALSE, alpha_to_es="raw", icc_to_es="raw") returns the flag for "alpha" and "icc" and character(0) for "omega".
n = 20 was chosen so V47's SE ceiling 3(1-rho)/sqrt(n-2) = 0.0212 stays silent, isolating the interval check. The same silence holds for a study-reported omega_ci_up = 1.02 beside omega = 0.97.

**Fix.** Add an omega branch to .flag_bounds_violations() mirroring B7/B7b: thread omega_to_es into the call from .flag_es_quality() (it is already threaded into .flag_plausibility() for C9) and emit the CI-escape flag when !identical(omega_to_es, "bonett") && ci_up > 1 && es <= 1. Add the row to half (B) of tests/testthat/test-reliability-route-parity.R.

Repro: `audit/repro-2026-09-07/flags-tier2-a/f1_omega_b7b.R`

### F3 false-fires on a correct recurrent-event logIRR: the sqrt(1/n_exp + 1/n_nexp) floor is a bound on EVENT counts, and IRR events are not bounded by persons
`R/internal_flags.R` (line 4262) — false-flag — found by `flags-tier2-a`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** F3 compares se(logIRR) against sqrt(1/n_exp + 1/n_nexp). The Cox/Wald identity behind that floor is Var(log ratio) = 1/e1 + 1/e2 over EVENT counts; it is a valid floor only where each participant contributes at most one event (loghr). An incidence-rate ratio is built from event counts over person-time, and in a recurrent-event design (exacerbations, seizures, falls, admissions) the event counts exceed the participant counts, so the correct SE lies BELOW the flag's floor and F3 stamps [UNUSUAL] on arithmetic metafor reproduces exactly. This is the same event-vs-N argument the code itself gives for excluding logor/logrr from F3.

**Evidence.** 100 patients per arm, 2 person-years each, 300 vs 400 events:
  metafor::escalc(measure="IRR", x1i=300, t1i=200, x2i=400, t2i=200) -> yi = -0.287682, sqrt(vi) = 0.076376 = sqrt(1/300 + 1/400)
  F3 floor = sqrt(1/100 + 1/100) = 0.141421
Direct internal call:
  metaConvert:::.flag_se_sample_size(es=log(0.75), se=sqrt(1/300+1/400), measure="logirr", n_total=200, info_used="cases_time", n_exp=100, n_nexp=100)[[1]]
  [1] "[UNUSUAL] SE below theoretical minimum given group sizes: SE=0.0764, floor=0.1414 (n_exp=100, n_nexp=100) - likely per-unit-slope model, wrong N, or wrong SE (from cases_time)"
End-to-end through convert_df(measure="irr") with the same IRR entered as user_es_crude=0.75, user_se_crude=0.076376, n_exp=n_nexp=100:
  IRR=0.75000 se=0.076376 ci=[0.6457,0.8711]
  flags: [UNUSUAL] SE below theoretical minimum given group sizes: SE=0.0764, floor=0.1414 (n_exp=100, n_nexp=100) ...
Control with non-recurrent counts (30 vs 40 events) is silent.

**Fix.** Either (a) restrict F3 to measure == "loghr" (one participant, at most one event, so events <= N and the floor holds), or (b) for logirr use the event counts when available -- sqrt(1/n_cases_exp + 1/n_cases_nexp) -- and skip the row when they are not. Option (a) matches the reasoning already used to exclude logor/logrr. If F3 is kept for logirr, the message should name recurrent events as a legitimate way to be below the floor.

Repro: `audit/repro-2026-09-07/flags-tier2-a/f2_f3_irr.R`

### flag_options rejects every non-finite threshold, silently reverting the documented `direction_conflict_lone_pct = Inf` disable switch
`R/internal_flags.R` (line 168) — doc-mismatch — found by `flags-tier2-a`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** CLAUDE.md (Category G) and the default-table comment at R/internal_flags.R:36 both say `direction_conflict_lone_pct = Inf` disables the lone-outlier tier. .validate_flag_options() requires is.finite(v) for every numeric option, so Inf is reported as being of 'the wrong type or length' and the caller (functions_summary.R:539, main_convert_df.R:529) drops the key, leaving the default 20 in force. The documented control is inert and the warning misdescribes the value.

**Evidence.** 3-study g pool (one significantly positive, one significantly negative, one null); 1 row = 33% >= the lone threshold of 20, so the lone tier fires.
  default                                                  -> both rows carry [UNUSUAL] Direction conflict ...
  flag_options = list(direction_conflict_lone_pct = Inf)
     WARNING: flag_options value(s) of the wrong type or length: 'direction_conflict_lone_pct'. ...
     -> both rows STILL carry [UNUSUAL] Direction conflict ...
  flag_options = list(direction_conflict_lone_pct = 1e9)   -> silent (the numeric workaround)
Validator: v(list(direction_conflict_lone_pct = Inf)) -> rejected: direction_conflict_lone_pct ; v(list(... = 1e9)) -> rejected: (none). smd_max = Inf is rejected the same way.
The archived pin tests_save/checked/test-flags.R:2262 sets opts$direction_conflict_lone_pct <- Inf on a hand-built opts list, bypassing the validator, which is why it still passes.

**Fix.** Relax the numeric test to allow +Inf: `is.numeric(v) && length(v) == 1L && !is.na(v)` (NaN is already excluded by !is.na), keeping is.finite() only where a non-finite value is meaningless. Add a test that goes through summary(flag_options = ...) rather than through a hand-built opts list.

Repro: `audit/repro-2026-09-07/flags-tier2-a/f3_inf_option.R`

### F2's d/g ceiling max(1.0, 8/sqrt(N)) can never fire at SE = 1, the SD-entered-as-SE signature it was rewritten to catch
`R/internal_flags.R` (line 4245) — missed-flag — found by `flags-tier2-a`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** CLAUDE.md states the F2 rewrite exists because the old flat ceiling 'missed the SE ~ 1 an SD-entered-as-SE gives a standardized d/g'. The new ceiling is max(1.0, 8/sqrt(N)) with a strict `>`, so it is >= 1 at every N and SE = 1.00 exactly can never fire; SE just above 1 fires only once 8/sqrt(N) <= SE, i.e. N >= 58 at SE = 1.05. On a two-arm trial of N = 40 a d/g row carrying SE = 1 draws no A, B, C or F flag at all and enters the pool with about a tenth of its correct inverse-variance weight.

**Evidence.** Direct internal calls, metaConvert:::.flag_se_sample_size(es = 0.5, se, "g", N, info_used = "pkg"):
  N=  20 se=1.00 ceiling=1.7889 -> (NONE)
  N=  40 se=1.00 ceiling=1.2649 -> (NONE)
  N=  64 se=1.00 ceiling=1.0000 -> (NONE)   <- ceiling equals the SE, strict > fails
  N= 100 se=1.00 ceiling=1.0000 -> (NONE)
  N= 400 se=1.00 ceiling=1.0000 -> (NONE)
  N=  40 se=1.05 ceiling=1.2649 -> (NONE)
  N=  64 se=1.05 ceiling=1.0000 -> [UNUSUAL] Implausibly large SE for N=64: SE=1.050 (ceiling ~1.00)
End-to-end, one g row with the SD in the SE slot at N = 40:
  convert_df(data.frame(study_id="s", n_exp=20, n_nexp=20, user_es_crude=0.5, user_se_crude=1.0,
                        user_es_original_measure_crude="g", user_es_target_measure_crude="g"),
             measure="g") |> summary(flags=TRUE)
  es=0.500 se=1.000 ci=[-1.460,2.460] flags: (NONE)
The correct SE for that row is sqrt(1/20+1/20+0.25/80) = 0.3204, so the weight is 9.9x too small.

**Fix.** Make the d/g ceiling track N rather than flooring at 1, e.g. max(0.6, 8/sqrt(N)) (an SE of 0.6 needs |d| > 6 at N = 40 to be legitimate), or compare against a multiple of the achievable SE sqrt(1/n_exp + 1/n_nexp + es^2/(2N)) when the arm sizes are known. At minimum use >= rather than > so the boundary N >= 64 case fires, and correct the claim in CLAUDE.md.

Repro: `audit/repro-2026-09-07/flags-tier2-a/p6_F.R`

### Tier-2 cross-row flags (Category H, V27/D3) are emitted into flags_adjusted on pools where every adjusted estimate is NA
`R/internal_flags.R` (line 4738) — false-flag — found by `validation-set-regression`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Category H (duplicate study_id) and V27/D3 (cross-row SD outlier) read raw input columns rather than the computed effect size, so they run in the adjusted scope even when the pool holds no adjusted estimate at all. On 41820200-SAFE-RR (forest) every es_adjusted and info_used_adjusted is NA, yet rows 1 and 5 carry the duplicate-study_id [INFO] in BOTH flags_crude and flags_adjusted. On 41977094-SAFE-MD (forest), es_adjusted is NA on all 11 rows and row 8 still carries an [UNUSUAL] SD-outlier flag in flags_adjusted - and there the message loses its '(from <method>)' suffix because info_used_adjusted is NA. The summary() console prints 'Adjusted estimates: 0/5 (0%)' immediately followed by '2 quality flag(s) raised'.

**Evidence.** $ Rscript adj_scope.R
Adjusted estimates present?  es_adjusted = NA, NA, NA, NA, NA 
info_used_adjusted           = NA, NA, NA, NA, NA 
row 1 Dimopoulos  
  crude : [INFO] Duplicate study_id 'NCT01239797': ... (row 5) ...
  adj   : [INFO] Duplicate study_id 'NCT01239797': ... (row 5) ...   <-- no adjusted estimate exists
row 5 Suzuki  (same flag, duplicated)

--- 41977094-SAFE-MD forest (no adjusted estimate at all) ---
es_adjusted all NA?  TRUE 
row 8 Rosen  es_adjusted=NA
  adj flag: [UNUSUAL] SD outlier: spread = 1.867 is 6.7x below the pool median (12.586) - an SD this small for the scale can mean a standard error was entered as a standard deviation

console: 'Adjusted estimates: 0/11 (0%)' then '1 quality flag(s) raised'

**Fix.** In summary()'s Tier-2 driver, skip .flag_cross_row_duplicates() and the D3 spread branch of .flag_cross_row_outliers() for a suffix whose es vector is entirely NA (or restrict them to rows with a non-NA estimate in that scope), the way D1/D2/E already fall silent for lack of an ES.

Repro: `audit/repro-2026-09-07/validation-set-regression/adj_scope.R`

### E2b prints 'Low CI overlap ... 85% (threshold: 85%)' - round(overlap,1) collapses onto the threshold, so a boundary flag reads as self-contradictory
`R/internal_flags.R` (line 4416) — other — found by `validation-set-regression`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** E2b fires on the strict inequality overlap < opts$overlap_min but prints round(overlap*100, 1). Any overlap in [84.95, 85.0) therefore prints as '85% (threshold: 85%)', a flag raised at a value that appears not to breach its own threshold. Reproduced on 41977094-SAFE-MD forest row 11 (Vargo), which is also a NEW flag on this SAFE pool relative to the pool's own saved results/pass_a.xlsx (the underlying overlap moved a few tenths of a point when summary(digits=) stopped rounding es/se - a correct fix - and landed just under the fence).

**Evidence.** $ Rscript overlap85.R
row 11 flag:
[DISCORDANT] Low CI overlap between min/max estimates: 85% (threshold: 85%) - min: user_input_crude, max: means_sd 

min_es_value_crude = 2.3 (user_input_crude), max_es_value_crude = 2.3 (means_sd)
saved baseline papers/errors_framework/validation_set/41977094-SAFE-MD/results/pass_a.xlsx, row 11: no flag

**Fix.** Use round(overlap[i]*100, 2) (or floor to 1 dp) in the E2b message at R/internal_flags.R:4416, matching the strict '<' comparison two lines above.

Repro: `audit/repro-2026-09-07/validation-set-regression/overlap85.R`

### .triplet_precision() counts an ABSENT point estimate as 2 decimals, so V2/V3 flag or spare the same interval depending on whether the estimate is present
`R/internal_flags.R` (line 362) — false-flag — found by `flags-tier1-a`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .triplet_precision() is max(.count_decimals(val), .count_decimals(lo), .count_decimals(up)), and .count_decimals() returns 2L for NA (and for Inf). An absent point estimate therefore contributes a phantom two-decimal precision to the triplet, shrinking the V2/V3 rounding pad from 10^-1 to 10^-2 on a 1-dp interval. The same interval is then [INVALID] and destroyed when the point estimate is missing but silent when it is present - the opposite of the direction more information should push a check. The helper's own doc says to take 'the precision of the most precisely printed member of the triplet'; an absent member is not a printed member.

**Evidence.** metaConvert:::.count_decimals(NA_real_)               # 2
metaConvert:::.triplet_precision(NA_real_, 3.2, 3.1)   # 2
metaConvert:::.triplet_precision(3.0, 3.2, 3.1)        # 1

d <- data.frame(mean_exp = c(3.0, NA), mean_ci_lo_exp = 3.2, mean_ci_up_exp = 3.1)
metaConvert:::.validate_input_data(d, verbose = FALSE)
  row1 (point estimate present): *** SILENT ***
  row2 (point estimate absent) : [INVALID] Inverted CI for 'mean_exp' (lo > up) set to missing
   mean_exp mean_ci_lo_exp mean_ci_up_exp
 1        3            3.2            3.1
 2       NA             NA             NA
Related roxygen mismatch on the same helper: @return says 'number of decimal places (0 for integers, max 10)' while the code returns 1L for an integer.

**Fix.** In .triplet_precision(), drop NA/non-finite members before taking the max, falling back to 2L when none is finite. Also correct the '@return ... (0 for integers ...)' line of .count_decimals().

Repro: `audit/repro-2026-09-07/flags-tier1-a/20_tripletNA.R`

### V22's 'cov_outcome_r is outside (-1, 1) and cannot be used' branch is unreachable under the default correct_inputs = TRUE, so the flag reports a supplied value as missing
`R/internal_flags.R` (line 1963) — false-flag — found by `flags-tier1-a`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** V22 builds cov_r_supplied from x$cov_outcome_r AFTER V11 and V34 have run, and under the default correct_inputs = TRUE both of those set an out-of-range (|r| > 1) or degenerate (|r| = 1) value to NA. cov_r_supplied is therefore always FALSE on exactly the rows the branch was written for, and the message says 'ANCOVA residual SD provided but cov_outcome_r is missing' about a row where the user supplied 1.2. The code's own comment states the intent: 'present-but-unusable is a different user error from never-supplied, and the two need different advice'.

**Evidence.** d <- data.frame(ancova_mean_sd_pooled = c(5, 5), cov_outcome_r = c(1.2, 1.0))

correct_inputs = TRUE (default):
 row1: [INVALID] Out-of-range covariate-outcome correlation: 'cov_outcome_r' = 1.2 ..., set to missing; [UNUSUAL] 'ancova_mean_sd_pooled': ANCOVA residual SD provided but cov_outcome_r IS MISSING ...
 row2: [INVALID] Degenerate covariate-outcome correlation ..., set to missing; [UNUSUAL] ... cov_outcome_r IS MISSING ...

correct_inputs = FALSE:
 row1: ... [UNUSUAL] ... cov_outcome_r IS OUTSIDE (-1, 1) AND CANNOT BE USED ...
 row2: ... [UNUSUAL] ... cov_outcome_r IS OUTSIDE (-1, 1) AND CANNOT BE USED ...

**Fix.** Snapshot cov_outcome_r before the V11/V34 blocks (cov_r_raw <- x$cov_outcome_r near the top of .validate_input_data()) and build cov_r_supplied from that snapshot rather than from the post-correction column.

Repro: `audit/repro-2026-09-07/flags-tier1-a/05_v22_v26.R`

### V36, V37, V38, V39, V44 and V45 are not gated on `measure`, so a COSMIN-style sheet collects other properties' advice on every run
`R/internal_flags.R` (line 2142) — false-flag — found by `flags-tier1-b`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** V31, V42, V43, V46 and V47 all test `measure` before firing, with the stated reason 'a COSMIN-style extraction sheet holding alpha, omega and ICC columns side by side (one sheet, several properties, one pool per property) would otherwise carry it into every run' / 'a COSMIN sheet carrying alpha and icc side by side must not collect it on the alpha run'. Six siblings have no such gate: V36 (its rel_blocks loop runs over cronbach_alpha, omega AND icc whatever the measure), V37 (n_items), V38 (omega_type), V39 (omega_estimator), V44 (the alpha/omega closed-form floor-effect note) and V45 (alpha_type). On such a sheet an ICC run collects alpha item-count advice, the alpha floor-effect note and alpha/omega estimand advice, and an alpha run collects omega estimand, omega estimator and omega/icc induction flags.

**Evidence.** (1) p8.R: one 4-row sheet carrying cronbach_alpha+alpha_type+n_items, omega+omega_type+omega_estimator and icc+n_measurements+icc_type, run three times (measure = alpha / omega / icc). The alpha run emits 'Pool mixes omega estimands' and 'Pool mixes omega estimators' on all 4 rows; the omega run emits 'Item count differs from the rest of the pool' and 'Pool mixes alpha types'; the icc run emits all four alpha/omega messages on top of its own V42/V43. The correctly gated V31/V42/V43/V46/V47 appear only on their own measure's run in the same output. (2) p30.R: .validate_input_data(x, measure = "alpha") on a 2-row sheet whose omega (0.913) and icc (0.774) repeat across two study_ids emits "[INFO] Same 'omega' (0.913) ..." AND "[INFO] Same 'icc' (0.774) ..." on an alpha run. (3) p31.R: .validate_input_data(x, measure = "icc") on a sheet holding both alpha and icc emits "[UNUSUAL] Floor effect in the response distribution ...", a statement about the alpha closed-form variance.

**Fix.** Add the same `is.null(measure) || identical(measure, <own measure>)` guard used by V46/V47 to V37, V38, V39, V44 and V45, and filter V36's rel_blocks by the analysed measure.

Repro: `audit/repro-2026-09-07/flags-tier1-b/p8.R`

### V45 (mixed alpha types) message carries no quoted column name, so it is duplicated into flags_adjusted
`R/internal_flags.R` (line 2489) — false-flag — found by `flags-tier1-b`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The V45 message is the only one of the V36/V37/V38/V39/V42/V43/V46/V47 family that contains no single-quoted token. .v_flag_matches_scope() returns TRUE when it finds no quoted column, so the flag is copied into BOTH flags_crude and flags_adjusted under the default split_adjusted = TRUE, even though the adjusted scope holds 0 alpha estimates. This is exactly the defect the code's own V23/V36/V44/V31 comments warn about ('Unquoted, the router cannot identify the column and copies the flag into flags_adjusted, a scope with no estimates at all for these measures').

**Evidence.** convert_df(4-row alpha sheet with alpha_type = c('raw','std','raw','raw'), measure = 'alpha') |> summary(flags = TRUE): flags_crude AND flags_adjusted both contain '[INFO] Pool mixes alpha types: ...' on all 4 rows, while the printed summary header reports 'Adjusted estimates: 0/4 (0%)'. The sibling checks V37 ('n_items' quoted), V38 ('total' quoted), V39, V42, V43, V46 and V47 all land in flags_crude only in the same session (p2.R).

**Fix.** Lead the V45 message with a quoted source column, e.g. "[INFO] Pool mixes 'alpha_type' values: ...", as V36/V37/V44/V47 do.

Repro: `audit/repro-2026-09-07/flags-tier1-b/p1.R`

### Average-measures ICC step-down [INFO] (V31 block) carries no quoted column and is duplicated into flags_adjusted
`R/internal_flags.R` (line 1010) — false-flag — found by `flags-tier1-b`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The '[INFO] Average-measures ICC (rho, k = k) stepped down to the single-measurement ICC ... with Spearman-Brown' message emitted in the V31 block contains no single-quoted token, so .v_flag_matches_scope() returns TRUE and the flag is copied into flags_adjusted as well as flags_crude. Its own sibling a few lines below (the [INVALID] average-measures message) leads with a quoted 'n_measurements' precisely to avoid this, and the comment there names the failure mode: 'a fragment carrying no quoted column name matches every scope, so it would land in BOTH crude and adjusted (the V23 defect)'.

**Evidence.** d <- data.frame(study_id = LETTERS[1:4], author = LETTERS[1:4], year = 2020, icc = c(-0.6,-0.9,-0.4,-0.6), n_measurements = c(3,2,3,3), n_sample = 100, icc_type = c('agreement','agreement','agreement','ICC(2,k)')); s <- summary(convert_df(d, measure = 'icc'), flags = TRUE). s$flags_adjusted[4] == '[INFO] Average-measures ICC (-0.6, k = 3) stepped down to the single-measurement ICC -0.1429 with Spearman-Brown, so it is on the same scale as the rest of the pool', while the summary header reports 'Adjusted estimates: 0/4 (0%)'; rows 1-3 have an empty flags_adjusted.

**Fix.** Lead the step-down note with a quoted column, e.g. "[INFO] Average-measures 'icc' (...) stepped down ...".

Repro: `audit/repro-2026-09-07/flags-tier1-b/p4.R`

### E4 (Mixed NNT / mixed difference types) is a cross-row check but is not gated by enable_cross_row, so flag_options$enable_cross_row = FALSE does not silence it
`R/internal_flags.R` (line 4790) — doc-mismatch — found by `flags-tier2-b`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Every other cross-row check in .flag_es_quality() is gated: D1/D2/D2c/D3 and G by `if (!isTRUE(opts$enable_cross_row)) return(flags)` inside their own functions, H likewise, and E6/E7/E8 by an explicit `isTRUE(opts$enable_cross_row) &&` in their guard. E4's guard is only `if (measure %in% c("nnt","rd") && !is.null(info_used))` (R/internal_flags.R:4790) — the switch is never consulted. ?summary.metaConvert documents enable_cross_row as 'enable/disable the cross-row checks' (man/summary.metaConvert.Rd:40) and CLAUDE.md lists E4 among the checks enable_cross_row reaches, so a user who turns cross-row checking off still gets a [DISCORDANT] flag on every row of a mixed NNT/RD pool.

**Evidence.** 6-row pool, 3 rows from 2x2 cells and 3 from person-time counts:

> summary(convert_df(d, measure="nnt"), flags=TRUE,
+         flag_options = list(enable_cross_row = FALSE))$flags_crude
rows still flagged: 1,2,3,4,5,6
[DISCORDANT] Mixed NNT types: this row is a risk-based NNT (from 2x2), but other rows are
rate-based (person-time) NNTs - these have different units and should not be pooled together

> ... measure = "rd", enable_cross_row = FALSE
rows still flagged: 1,2,3,4,5,6
[DISCORDANT] Mixed difference types: ...

(identical output with enable_cross_row = TRUE, i.e. the option has no effect at all; for contrast, D1/D2/G/H/E6/E8 all go silent under FALSE.)

**Fix.** Add the gate to E4's guard, matching E6/E7/E8:
  if (isTRUE(opts$enable_cross_row) && measure %in% c("nnt","rd") && !is.null(info_used)) {
(or, if E4 is meant to be always-on like V38/V43, say so in the docs and in the comment above it).

Repro: `audit/repro-2026-09-07/flags-tier2-b/f03_e4_gate.R`

### D2b ("SE outlier, ratio method") decides on the NORMALISED SE but words the message from the RAW SE, so a row flagged for an SE far too WIDE for its N is reported as "1.4x tighter than the cohort median SE"
`R/internal_flags.R` (line 3767) — other — found by `flags-tier2-b`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The D2b decision is `ratio <- se_for_iqr[i] / se_med` on the SAMPLE-SIZE-NORMALISED SE (R/internal_flags.R:3765-3768), but the explanatory clause is built by comparing the RAW `se[i]` with `se_raw_med <- median(se)` (R/internal_flags.R:3760, 3771-3785). The two comparisons are of different quantities and disagree whenever the flagged row's N differs enough from the pool's, so the message can state the exact opposite of the reason the flag was raised.

**Evidence.** Deterministic minimal case (10 rows at N=100, SE 0.40; row 11 at N=40000, SE 0.30):
> normalised SE (se*sqrt(N)): 4 4 4 4 4 4 4 4 4 4 60      # row 11 is 15x the median
> row 11 : [UNUSUAL] SE outlier, ratio method: SE = 0.3 (1.3x tighter than the
           cohort median SE (0.4)) (from md_se)
Flagged because the SE is 15x too WIDE for N = 40000; described as "tighter".

Reachable in ordinary pools with the D2 IQR gate open: over 4000 random md pools (k = 8-25, N log-uniform 30-40000, SE log-normal) 33 D2b messages contradict their own decision, e.g.
  trial 425 row 1 : normalised ratio 10.99 (TOO WIDE for its N) | IQR(normalised) = 27.41
     [UNUSUAL] SE outlier, ratio method: SE = 0.231 (1.4x tighter than the cohort median SE (0.333))
  trial 288 row 3 : normalised ratio 0.10 (TOO TIGHT for its N) | IQR(normalised) = 16.55
     [UNUSUAL] SE outlier, ratio method: SE = 0.232 (1.2x the cohort median SE (0.197))

**Fix.** Derive the wording from `ratio` rather than from se_raw_med, e.g.
  fold <- if (ratio < 1) 1/ratio else ratio
  cmp  <- paste0(round(fold, 1), "x ", if (ratio < 1) "tighter" else "wider",
                 " than the cohort median once normalised for sample size (raw SE median ",
                 round(se_raw_med, 3), ")")

Repro: `audit/repro-2026-09-07/flags-tier2-b/f04_d2b_msg.R`

### 'pt_bis_r' is missing from .bounded_columns(): a point-biserial correlation outside [-1, 1] yields a silent NA plus a raw 'NaNs produced' warning and no flag
`R/internal_flags.R` (line 682) — missed-flag — found by `columns-registration`

**Verdict.** CONFIRMED; the same defect as the pt_bis_r bounds finding above, filed independently by a third auditor (the correlation, Tier-1a and Tier-1b passes each found it).

**Claim.** pearson_r, spearman_r, phi, r_pre_post_exp/nexp and cov_outcome_r are all range-checked in V11's .bounded_columns(), but pt_bis_r -- the point-biserial correlation consumed by es_from_pt_bis_r() -- is not. An out-of-range value escapes to sqrt(1 - pt_bis_r^2), leaking an untranslated R warning and returning NA with an empty flag string.

**Evidence.** summary(convert_df(data.frame(n_exp=20,n_nexp=20,n_sample=40,pt_bis_r=1.5), measure='g'), flags=TRUE) -> es=NA, flags='' plus 'Warning in sqrt(1 - pt_bis_r^2): NaNs produced'. The same input on pearson_r=1.5 -> flags "[INVALID] Out-of-range correlation: 'pearson_r' = 1.5 (valid: [-1, 1]), set to missing".

**Fix.** Add list(col='pt_bis_r', lo=-1, up=1, label='correlation') to .bounded_columns() in R/internal_flags.R.

Repro: `audit/repro-2026-09-07/columns-registration/test_bounds.R`

### 'ancova_f', 'paired_f_exp', 'paired_f_nexp' and 'n_response_categories' are missing from .positive_columns(): a negative F statistic escapes Tier-1 with no flag
`R/internal_flags.R` (line 456) — missed-flag — found by `columns-registration`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .positive_columns() lists anova_f and chisq but not the three other F-statistic columns registered in .check_data() (ancova_f, paired_f_exp, paired_f_nexp), nor n_response_categories (a count, and V44's input). A negative value in any of them reaches sqrt() and returns NA with an empty flag string.

**Evidence.** anova_f = -4 -> "[INVALID] Negative input: 'anova_f' set to missing". ancova_f = -4 (with cov_outcome_r=0.5) -> es=NA, flags='' plus 'Warning in sqrt(ancova_f): NaNs produced'. paired_f_exp = -4 -> es=NA, flags='' plus 'Warning in sqrt(paired_f_exp): NaNs produced'. n_response_categories = -5 -> no flag at all.

**Fix.** Append 'ancova_f', 'paired_f_exp', 'paired_f_nexp', 'n_response_categories' to .positive_columns().

Repro: `audit/repro-2026-09-07/columns-registration/test_bounds.R`

### 'n_covariates' and 'n_cov_ancova' are absent from .positive_columns(): a negative covariate count silently changes the partial correlation, its SE and the ANCOVA md CI with no flag
`R/internal_flags.R` (line 456) — missed-flag — found by `columns-registration`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Both columns are counts entering a degrees-of-freedom expression (n_sample - n_covariates - 2; n_exp + n_nexp - 2 - n_cov_ancova). Neither is range-checked anywhere: not in .positive_columns(), not in .bounded_columns(). A negative value inflates the df, shrinks the SE and narrows the interval, with no message of any kind.

**Evidence.** es_from_linreg_t(linreg_t=2.5, n_sample=80, n_covariates=2) -> r=0.28158003, r_se=0.10731512; n_covariates=-3 -> r=0.27341011, r_se=0.10446492; n_covariates=-100 -> r=0.18824852, r_se=0.073470999 (a 32% smaller SE, ~2.1x the inverse-variance weight). Through convert_df(measure='rp') the flags column is empty in every case. es_from_ancova_md_se(ancova_md=2, ancova_md_se=0.5, cov_outcome_r=0.5, n_exp=20, n_nexp=20) gives md_ci [0.984946, 3.01505] at n_cov_ancova=3 and [1.00636, 2.99364] at n_cov_ancova=-50, again unflagged.

**Fix.** Append 'n_covariates' and 'n_cov_ancova' to .positive_columns() in R/internal_flags.R.

Repro: `audit/repro-2026-09-07/columns-registration/test_ncov.R`

### A6 false [DISCORDANT] 'CI width inconsistent with SE' on the package's own correct intervals at small n: the t-df branch is gated on n_total > 4, and the md Welch-band exemption on min(n1,n2) > 2
`R/internal_flags.R` (line 2847) — false-flag — found by `convert-df-smoke-fuzz`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Two gates in the A6 block of .flag_numeric_integrity() are one step too tight, so A6 compares a package-computed CI against an expectation the package never used. (1) t_df is set only when `n_i > 4` (line 2847); at N = 4 (e.g. n_exp = n_nexp = 2) t_df stays NA, z_crit falls back to qnorm(.975) = 1.96, while es_from_means_sd builds the g interval on qt(.975, N-2) = qt(.975, 2) = 4.303 - a factor 2.2 apart, so A6 fires on an interval that is exactly the package's own construction. df = N-2 is well defined for any N > 2, so the gate should be `n_i > 2`. (2) The md Welch-band exemption (P6, line 2922) is gated on `min(n_exp, n_nexp) > 2`; qt(.975, min-1) is finite from min = 2, so an arm of exactly 2 is excluded from the band for no reason and A6 fires even though the implied critical value is INSIDE the documented band [qt(.975, N-2), qt(.975, min(n1,n2)-1)] - including at n1 = 80, n2 = 2, i.e. not a tiny-N case. Measured over a 336-row exact grid (n in {2,3,5,8,15,30,80,200} x SD in {1,3,9}), 71/336 md rows and 6/336 g rows are falsely flagged, and every one has min(n1,n2) = 2.

**Evidence.** d <- data.frame(study_id='S1', n_exp=2, n_nexp=2, mean_exp=10, mean_sd_exp=1, mean_nexp=12, mean_sd_nexp=1)
s <- summary(convert_df(d, measure='g', verbose=FALSE), flags=TRUE)
# g = -1.128379  se = 0.690988  CI width = 5.946165
# implied critical value = width/(2 se) = 4.302653 == qt(.975, N-2 = 2) = 4.302653  (the package's own construction)
# flags_crude: [DISCORDANT] CI width inconsistent with SE: expected 2.709, actual 5.946 (from means_sd)
#              2.709 = 2 * qnorm(.975) * se
# n_exp=n_nexp= 2 (N= 4): A6 fires TRUE ; 3 (N=6): FALSE ; 4 (N=8): FALSE ; 5 (N=10): FALSE

# md, Welch band:
#  n1=  2 n2=  2 implied crit  4.303  band [4.303, 12.706] inside TRUE  A6 fires TRUE
#  n1=  2 n2=  3 implied crit  3.844  band [3.182, 12.706] inside TRUE  A6 fires TRUE
#  n1= 80 n2=  2 implied crit 11.347  band [1.990, 12.706] inside TRUE  A6 fires TRUE
#  n1=  3 n2=  3 implied crit  2.776  band [2.776,  4.303] inside TRUE  A6 fires FALSE
#  n1= 80 n2=  3 implied crit  4.023  band [1.990,  4.303] inside TRUE  A6 fires FALSE

**Fix.** Change `} else if (!is.na(n_i) && n_i > 4) {` to `n_i > 2` (df = n_i - 2 >= 1), and the P6 md gate `min(n_exp_i, n_nexp_i) > 2` to `> 1` (qt(.975, min-1) is finite from min = 2). The same off-by-one is in the within-subject branch, `n_exp_i > 2` at line 2840 (df = n_exp - 1 is defined from n_exp = 2).

Repro: `audit/repro-2026-09-07/convert-df-smoke-fuzz/repro_a6_smalln.R`

### A repeated element in `hierarchy` crashes summary() with an untranslated "subscript out of bounds"
`R/internal_generate_df.R` (line 372) — crash — found by `convert-df-wiring`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** summary() builds `ordering_tot` from the user hierarchy WITHOUT de-duplicating, but .generate_df() restricts the frames to the UNIQUE routes named there (`cols_keep <- which(as.character(list_keep[1, ]) %in% ordering)`). The info_measure loop then runs `for (col in 1:length(ordering))` over a matrix with only length(unique(ordering)) columns, so any repeated element indexes past the end and the call aborts. Because the hierarchy is never validated (see the dead guard above), the user gets no diagnosis at all.

**Evidence.** d <- data.frame(study_id=c('A','B'), n_exp=c(30,40), n_nexp=c(30,40), mean_exp=c(5,6), mean_nexp=c(4,5), mean_sd_exp=1, mean_sd_nexp=1, student_t=c(3.9,4.5))
 hierarchy='means_sd > student_t'            -> es = 0.987, 0.9903 (works)
 hierarchy='means_sd > means_sd > student_t' -> ERROR: 'indice hors limites' (subscript out of bounds)
 hierarchy='student_t>student_t'             -> ERROR: 'indice hors limites'

**Fix.** In summary.metaConvert(), after `ordering_tot <- ordering_full[ordering_full %in% list_order]`, add `ordering_tot <- unique(ordering_tot)` (and de-duplicate ordering_raw before the append); or, defensively, loop `for (col in seq_len(ncol(df_value_min_max)))` in .generate_df().

Repro: `audit/repro-2026-09-07/convert-df-wiring/p28_dup_hier.R`

### overlap_min_max (flag E2) is computed on the natural ratio scale under exp = TRUE, so the [DISCORDANT] verdict depends on whether the user asked for "or" or "logor"
`R/internal_generate_df.R` (line 486) — scale — found by `convert-df-wiring`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .generate_df() builds overlap_min_max as an intersection-over-union of min_es_ci_lo/up and max_es_ci_lo/up, which under exp = TRUE are the EXPONENTIATED bounds. IoU is not invariant under exp(), so the same two routes on the same data give a different overlap — and hence a different E2 verdict at the fixed 0.85 threshold — depending only on the measure name. Every other log-calibrated Tier-2 check back-transforms first (CLAUDE.md: C5 checks |log(es)|, D1 runs its IQR on log(es), E3 recomputes the diff as log(max)-log(min), E1 ships dispersion_es_log, E5 uses null = 1, A6 takes log(ci_up)-log(ci_lo)); E2's statistic was never given that treatment. The natural-scale IoU is systematically SMALLER for ratios, so exp-displayed measures get more Low-CI-overlap flags than the identical log-scale analysis.

**Evidence.** One row: 2x2 = (n_cases_exp 40, n_controls_exp 160, n_cases_nexp 20, n_controls_nexp 180) plus a reported or = 2.05 with logor_se = 0.30 (routes '2x2' and 'or_se' disagree).
  measure='or'    -> overlap_min_max_crude = 0.846 and flags_crude = "[DISCORDANT] Low CI overlap between min/max estimates: 84.6% (threshold: 85%) - min: or_se, max: 2x2"
  measure='logor' -> overlap_min_max_crude = 0.852 and flags_crude = "" (silent)
Hand-computed from the SAME two intervals: log-scale IoU = 0.8529412, ratio-scale IoU = 0.8469307 (threshold overlap_min = 0.85).
Other rows in a wider scan: 0.221 (or) vs 0.254 (logor); 0.371 vs 0.413 — always lower on the natural scale.

**Fix.** In .generate_df(), when exp && measure %in% c('logor','logrr','logirr','loghr'), compute inter_w / union_w from log(min_lo), log(min_up), log(max_lo), log(max_up) (NA when a bound is non-positive), exactly as E3 already does for diff_min_max. Keep the natural-scale bounds for display.

Repro: `audit/repro-2026-09-07/convert-df-wiring/repro_overlap_scale.R`

### overlap_min_max falls back to 0 when a CI bound is INFINITE, so E2 reports '[DISCORDANT] Zero CI overlap' between an interval and itself
`R/internal_generate_df.R` (line 490) — false-flag — found by `convert-df-smoke-fuzz`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The 2026-08 audit fixed the NA-bound case ('A missing bound makes the overlap UNKNOWN, not zero'), but the same ifelse still returns 0 whenever union_w is not finite: ifelse(!bounds_known, NA, ifelse(is.finite(union_w) & union_w > 0, inter_w/union_w, 0)). An infinite CI bound (produced by the package's own routes whenever the SE is Inf) is 'known' but not finite, so union_w = Inf, the fallback fires, overlap is recorded as 0, and E2 emits '[DISCORDANT] Zero CI overlap between min and max estimates' on a row whose min and max routes are the SAME route with the SAME estimate and the SAME interval. A second, narrower instance of the same fallback: two coincident zero-width intervals give union_w = 0, which also falls through to 0.

**Evidence.** d <- data.frame(study_id='S1', n_exp=0, n_nexp=100, mean_exp=10, mean_sd_exp=3,
                mean_nexp=12, mean_sd_nexp=3, md=-2, md_sd=3)
s <- summary(convert_df(d, measure='g', verbose=FALSE), flags=TRUE)
#  n_estimations_crude   2
#  min_info_crude    means_sd     max_info_crude    means_sd      <- same route
#  min_es_value      -0.662       max_es_value      -0.662        <- same estimate
#  min_es_ci_lo/up   -Inf / Inf   max_es_ci_lo/up   -Inf / Inf    <- same interval
#  diff_min_max_crude 0 ; overlap_min_max_crude 0                 <- should be 1 (or NA)
#  flags_crude: [INVALID] SE is non-finite or undefined (from means_sd);
#               [DISCORDANT] Zero CI overlap between min and max estimates - min: means_sd, max: means_sd
# arithmetic: inter_w = Inf, union_w = Inf; is.finite(union_w) is FALSE, so overlap_val <- 0.

**Fix.** Treat non-evaluable overlap as NA rather than 0: add is.finite(min_lo) & is.finite(min_up) & is.finite(max_lo) & is.finite(max_up) to the bounds_known test, and return 1 (not 0) when union_w == 0 (two coincident point intervals).

Repro: `audit/repro-2026-09-07/convert-df-smoke-fuzz/repro_e2_inf2.R`

### .positive_or_na() lets an infinite SD through, so md_sd = Inf returns d = 0 with an ordinary finite d_se
`R/internal_guards.R` (line 51) — wrong-number — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .positive_or_na() is ifelse(!is.na(x) & x <= 0, NA_real_, x), so Inf passes. Where a route divides by the dispersion the result is an exact zero effect size carrying the ordinary large-sample standard error — a fabricated null with full inverse-variance weight — and because both the estimate and the SE are FINITE, Tier-2 category A ('ES/SE is Inf/NaN') cannot see it either. Its sibling .nonneg_or_na() does neutralise a non-finite value (its comment says so explicitly), so the two helpers disagree on exactly this input. Reachable by direct call only (convert_df() blanks an Inf cell upstream — silently, see the separate NaN/Inf finding), which is the path R/internal_guards.R says the guards exist to protect: 'The guards are what protects a direct call to an exported es_from_*() function'.

**Evidence.** rbind(nonneg_or_na = metaConvert:::.nonneg_or_na(c(2,-2,0,NA,Inf)),
      positive_or_na = metaConvert:::.positive_or_na(c(2,-2,0,NA,Inf)))
               [,1] [,2] [,3] [,4] [,5]
nonneg_or_na      2   NA    0   NA   NA
positive_or_na    2   NA   NA   NA  Inf     <- Inf survives

es_from_md_sd(md = 4, md_sd = Inf, n_exp = 50, n_nexp = 50)
  d = 0   d_se = 0.2   g = 0   g_se = 0.19846482   md = 4   md_se = Inf
es_from_means_sd(mean_exp=10, mean_sd_exp=Inf, mean_nexp=6, mean_sd_nexp=2, n_exp=50, n_nexp=50) -> d = 0, d_se = 0.2
es_from_means_sd_pooled(mean_exp=10, mean_nexp=6, mean_sd_pooled=Inf, n_exp=50, n_nexp=50)       -> d = 0, d_se = 0.2

**Fix.** Make .positive_or_na() require finiteness: ifelse(is.finite(x) & x > 0, x, NA_real_) — which keeps NA in / NA out and matches .nonneg_or_na()'s existing treatment of non-finite values.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/repro_inf_sd.R`

### Guidance for 'means_plot' / 'ancova_means_plot' names no error-bar column, so following it exactly still yields es = NA and the message degrades to 'No partial input data found'
`R/internal_guidance.R` (line 79) — other — found by `columns-registration`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .method_required_columns()[['means_plot']] lists only plot_mean_exp, plot_mean_nexp + n_exp, n_nexp, and [['ancova_means_plot']] only plot_ancova_mean_exp, plot_ancova_mean_nexp + n_exp, n_nexp, cov_outcome_r, n_cov_ancova. es_from_plot_means()/es_from_plot_ancova_means() need one of the error-bar pairs (plot_mean_sd_lo/up_*, plot_mean_se_lo/up_*, plot_mean_ci_lo/up_*) to recover any dispersion, so the recipe is arithmetically insufficient. Worse, because all the named columns ARE present the method is not a near-miss and drops out of the diagnosis entirely, leaving the user with 'No partial input data found'.

**Evidence.** summary(convert_df(data.frame(n_exp=40,n_nexp=40,plot_mean_exp=12,plot_mean_nexp=10), measure='g'), guidance=TRUE) -> es_crude = NA, es_guidance_crude = 'No partial input data found. See data_extraction_sheet() for required columns.' Adding plot_mean_sd_lo_exp=10, plot_mean_sd_up_exp=14, plot_mean_sd_lo_nexp=8, plot_mean_sd_up_nexp=12 gives es_crude = 0.9903485, info_used = means_plot. Same for ancova_means_plot: es_adjusted NA -> 0.8574462 once the error bars are added.

**Fix.** Add the three-way error-bar OR-groups to the means_plot (R/internal_guidance.R:79) and ancova_means_plot (:324) entries of .method_required_columns().

Repro: `audit/repro-2026-09-07/columns-registration/repro_guidance_plot.R`

### Balanced design gives a different d/g when entered as n_sample alone vs n_exp = n_nexp under the default cor_to_smd = "viechtbauer" (5.4% at N = 20, 11.8% at N = 10)
`R/internal_multiple_formulas.R` (line 2243) — wrong-number — found by `correlations-regression`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .rtod_delta() hands rows with both arm sizes to metafor::transf.rtod(n1i, n2i), whose h = (N-2)(1/n1+1/n2) matches the package's own forward map (.smd_to_cor viechtbauer: r_pb = d/sqrt(d^2 + h)), but rows with n_sample alone go to transf.rtod() without arms, which uses the large-sample h = 4. .es_from_d() already assumes n_exp = n_nexp = n_sample/2 for the df, J and d_se of that same row, so the same balanced study yields two d/g values depending on entry form, differing by sqrt(N/(N-2)), and d -> r -> d is not an identity at 50/50 with n_sample alone. Same 'same design entered two ways' class that 2.0.1 fixed for n_sample + one arm.

**Evidence.** fw <- es_from_cohen_d(cohen_d=0.5, n_exp=10, n_nexp=10)
es_from_pearson_r(pearson_r=fw$r, n_exp=10, n_nexp=10)$g -> 0.50000
es_from_pearson_r(pearson_r=fw$r, n_sample=20)$g       -> 0.52705  (ratio 1.0541 = sqrt(20/18))
N=10: 0.55902 vs 0.50000; N=50: 0.51031; N=100: 0.50508; N=400: 0.50125
convert_df(data.frame(study_id=c('arms','nsample'), pearson_r=fw$r, n_exp=c(10,NA), n_nexp=c(10,NA), n_sample=c(NA,20)), measure='g') -> es_crude 0.5000 (se 0.3449) vs 0.5270 (se 0.3636)
Also es_from_pearson_r(c(.3,.4), n_sample=100)$d = 0.49688 vs es_from_pearson_r(c(.3,.4), n_exp=50, n_nexp=50)$d = 0.49188.

**Fix.** In .rtod_delta(), when n_exp/n_nexp are NA but n_sample is known, pass n1i = n2i = n_sample/2 to transf.rtod (the 50/50 assumption .es_from_d() already makes for the same row), or pass the back-filled arms from es_from_pearson_r() instead of n_exp_supplied. Then update the NEWS 2.0.1 sentence 'rows with n_sample alone are unchanged' and tests/testthat/test-cor-to-smd-d-g.R (expect_equal(v$g, metafor::transf.rtod(r)) at n_sample = 200 pins the h = 4 form).

Repro: `audit/repro-2026-09-07/correlations-regression/probe5_roundtrip_mathur.R`

### or_to_rr = 'dipietrantonj' picks the wrong 2x2 candidate when n_cases/n_controls identify it but baseline_risk is absent (RR 3.00 returned where the truth is 1.286)
`R/internal_multiple_formulas.R` (line 225) — wrong-number — found by `cross-route-consistency-binary-cor`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The dipietrantonj branch of .or_to_rr() disambiguates estimraw's two candidate reconstructions using ONLY baseline_risk. n_cases and n_controls are in the same function's signature and are already used by the two metaumbrella branches; they identify the candidate exactly (a + c must equal n_cases). When they are supplied and baseline_risk is not, the branch takes candidate 1 unconditionally, returns a risk ratio wrong by a factor 2.33, and warns that the row is ambiguous when it is not.

**Evidence.** Table a=180, b=20, c=140, d=60 (n_exp = n_nexp = 200, n_cases = 320). True logRR = 0.2513144 (RR = 1.285714).
  es_from_or_ci(or=3.857143, or_ci_lo, or_ci_up, n_exp=200, n_nexp=200, n_cases=320, n_controls=80, n_sample=400, or_to_rr='dipietrantonj')
    -> logrr = 1.098612  (RR = 3.000000)
  es_from_or_ci(..., n_exp=200, n_nexp=200, baseline_risk=0.7, or_to_rr='dipietrantonj')
    -> logrr = 0.2513144 (RR = 1.285714)   [correct]
estimraw::estim_raw() candidates for this row:
  cand 1 : a=60  c=20  -> a+c =  80
  cand 2 : a=180 c=140 -> a+c = 320  == the reported n_cases
Warning emitted on the first call: "2 candidate 2x2 reconstructions are compatible with or = 3.857... 'baseline_risk' is missing, so the first candidate was used."

**Fix.** In the `length(estim) != 4` block of the dipietrantonj branch, extend the candidate scoring: when baseline_risk is NA but n_cases (or n_controls) is available, score each candidate by abs((a + c) - n_cases) (resp. abs((b + d) - n_controls)) and take the minimum; keep baseline_risk as the first criterion. Warn about ambiguity only when no discriminator is available.

Repro: `audit/repro-2026-09-07/cross-route-binary-cor/s09_dipietro.R`

### aggregate_df() returns a different, malformed object (all input columns, duplicated 'se' name) when the data contain no duplicated agg_fact
`R/main_aggregate_df.R` (line 180) — api — found by `aggregate-pool-compare-formulas`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** All three .agg.* helpers return early with `return(x_unique)` when nrow(x) == length(unique(x[, agg_fact])) - which, since x is already the duplicated subset, means 'there are no duplicates at all'. x_unique is x_tot, i.e. the whole input plus the cbind-ed es/se/row_index, so the function returns every input column instead of the documented four, and when the user's se column is already named 'se' the returned frame carries a DUPLICATED column name. This contradicts the @return section and the pin in tests/testthat/test-reliability-generalization.R ('aggregate_df() really does drop everything but four columns'). The warning text ('the number of rows and unique agg_fact values are equal') also does not describe the situation it fires in.

**Evidence.** d2 <- data.frame(ID=c('S1','S2','S3'), value=c(.5,1,.3), se=c(.2,.1,.4), n=c(50,80,20), mod=c('a','c','d'))
aggregate_df(d2, dependence='outcomes', cor_unit=.6, agg_fact='ID', es='value', se='se', col_sum='n', col_fact='mod')
  columns returned: ID, value, se, n, mod, es, se, row_index   <- 8 columns, 'se' twice
Adding one duplicated ID to the same frame makes the identical call return the documented shape: row_index, ID, es, se, n, mod.

**Fix.** In the early-return branch of .agg.subgroups / .agg.outcomes / .agg.times, subset x_unique to the same column set the normal path returns before returning, and reword the warning.

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p17_agg2.R`

### aggregate_df(dependence='times') aborts the whole call on one cluster with a non-positive SE, where dependence='subgroups' drops it and warns
`R/main_aggregate_df.R` (line 536) — crash — found by `aggregate-pool-compare-formulas`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** .unique_es_subgroups() carries an explicit guard ('A non-positive or non-finite SE cannot enter inverse-variance weighting: 1/se^2 becomes Inf/NaN...') that drops such rows and warns. .unique_es_times(), which is also inverse-variance (GLS with V = S R S), has no such guard: a zero SE makes V singular, solve() fails and the deliberate stop('Cannot take inverse of the covariance matrix V') kills the entire aggregate_df() call rather than just the offending cluster. cor_unit = 1 is singular for the same reason and produces the same total abort.

**Evidence.** d <- data.frame(ID=c('S1','S1','S2','S2'), value=c(.5,.7,1.0,1.4), se=c(.20,0.0,.10,.15), time_agg=c(1,2,1,2))
aggregate_df(d, dependence='subgroups', agg_fact='ID', es='value', se='se')
  -> both clusters returned (S1 es=0.5 se=0.2, S2 es=1.123077 se=0.08320503), warning 'dropped 1 effect size(s) with a non-positive/non-finite SE'.
aggregate_df(d, dependence='times', cor_unit=0.6, agg_fact='ID', es='value', se='se')
  -> Error in FUN(X[[i]], ...): Cannot take inverse of the covariance matrix 'V'.   (cluster S2, perfectly well behaved, is lost too)
Same error at cor_unit = 1 with all-positive SEs.
aggregate_df(d, dependence='outcomes', ...) is unaffected (unweighted mean).

**Fix.** Apply the .unique_es_subgroups() bad_se guard in .unique_es_times() as well, and return (es = NA, se = NA) for a cluster whose V remains singular instead of stop()-ing the whole call.

Repro: `audit/repro-2026-09-07/aggregate-pool-compare-formulas/p06_agg_edge.R`

### n_cov_ancova column absent/NA: measure = 'd' returns an adjusted ES + SE with NA confidence bounds and no flag or guidance; measure = 'g' returns NA -- convert_df does not apply the q = 0 default that .es_from_d() documents
`R/main_convert_df.R` (line 1348) — silent-na — found by `ancova`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** Through convert_df(), a missing n_cov_ancova column (or an NA cell) makes df = N - 2 - NA = NA on every adjusted route. d and d_se do not depend on q, so for measure = 'd' the row is selected with es/se populated and es_ci_lo/es_ci_up = NA, and nothing reports it: flags are empty and guidance runs only when es is NA. For measure = 'g' the ES is NA (J(NA)) and only guidance names the column. This contradicts .es_from_d()'s own comment ('An omitted n_cov_ancova means ... q = 0: it only costs degrees of freedom, so the crude default is a safe reading and keeps the returned row internally coherent'), which is honoured on direct calls but not in the pipeline, where the column is NA rather than missing.

**Evidence.** dat <- data.frame(study_id=c('A','B'), n_exp=c(60,40), n_nexp=c(60,50), cov_outcome_r=c(0.5,0.6), ancova_t=c(3.5,1.0)); measure='d': es_adjusted 0.5533986, se_adjusted 0.1620989, es_ci_lo/up NA, flags_adjusted '', es_guidance_adjusted ''. measure='g': es NA, guidance 'ANCOVA t-value [complete input]: only add n_cov_ancova'. Direct es_from_ancova_t(ancova_t=3.5, cov_outcome_r=0.5, n_cov_ancova=0, n_exp=60, n_nexp=60) returns the complete row d 0.5533986 CI [0.2324, 0.8744] g 0.5498725.

**Fix.** In convert_df(), after .check_data(): where n_cov_ancova is NA on a row with any adjusted input, fill 0 and append '[INFO] n_cov_ancova not provided: adjusted df computed with q = 0' to validation$issues (quoting 'n_cov_ancova' first so it routes to flags_adjusted); or add a Tier-1 check that reports the NA.

Repro: `audit/repro-2026-09-07/ancova/repro_findings.R`

### The smd_denom scoping note is emitted even under verbose = FALSE
`R/main_convert_df.R` (line 516) — doc-mismatch — found by `convert-df-wiring`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** convert_df()'s `verbose` argument is documented as 'a logical variable indicating whether text outputs and messages should be generated', and every other message in the function is wrapped in `if (verbose)` (the r_pre_post default note at :434, 'Calculations in progress' at :696, the pre_post_to_smd coercion note at :1008). The note printed when smd_denom is not 'pooled' is not, so convert_df(x, smd_denom = 'glass', verbose = FALSE) still prints a four-line message on every call — noise in a loop or a knitted document that the user explicitly asked to suppress.

**Evidence.** withCallingHandlers(invisible(convert_df(d, measure='g', smd_denom='glass', verbose=FALSE)), message = function(m) cat('MSG(verbose=FALSE!): ', conditionMessage(m)))
 prints: "Note: smd_denom is honoured by the endpoint means family only (es_from_means_sd, es_from_means_se, es_from_means_ci).\n  Rows whose effect size comes from any other method ... use the pooled-SD standardizer. Check 'info_used' in summary() ..."

**Fix.** Wrap the message() at R/main_convert_df.R:516 in `if (verbose && any(!is.na(.denom_used) & .denom_used != "pooled"))`.

Repro: `audit/repro-2026-09-07/convert-df-wiring/p22_verbose.R`

### The adjusted-SMD L19a/L19b split (ancova_md_sd above ancova_means_se/_ci) is fixed but pinned by no test: every selection assertion in the suite uses a row that carries no ancova_mean_se_* at all
`tests/testthat/test-ancova-route-equivalence.R` (line 220) — test-gap — found by `prior-audit-closure-major`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** FIXED-UNTESTED closure of AUDIT-2026-08-28 MAJOR 'Adjusted-SMD hierarchy ranks the attenuating ancova_means_se/_ci routes ABOVE the non-attenuating ancova_md_sd'. The code fix is in force exactly as prescribed (R/main_convert_df.R:1677-1729 defines means_adjusted_list_L19a/L19b and assembles SMD_adjusted = c(L17, L19a, L20a, L19b, L18, L20b, L22)) and summary() now selects ancova_md_sd. No test exercises that boundary: the only two info_used_adjusted assertions in the whole suite (test-ancova-route-equivalence.R:229 and :246) use rows carrying ancova_md/ancova_md_sd/ancova_t/ancova_f and ancova_md/ancova_md_se/ancova_f -- neither carries ancova_mean_se_exp or ancova_mean_ci_*. Both passed before the fix too, since they pin the L20a-vs-L18 and L20b-vs-L18 boundaries that were already in force. Reverting the L19 split therefore reinstates the 5.8%-attenuated adjusted d on a default path with FAIL 0 across tests/ and tests_save/.

**Evidence.** Rscript, DGP = simulations/studies/99_route_equivalence.R at delta_x = 1, n = 60/60, rho = 0.5:
  selected: ancova_md_sd   es: 1.163539
  md_sd reference d       : 1.163539
  means_se (attenuating) d: 1.095964   (ratio 0.941923 = the documented 1/sqrt(1 + n_j*D/4))
Assembly read back from R/main_convert_df.R:
  SMD_adjusted = c(es_cohen_d_adj_L17, means_adjusted_list_L19a, md_adjusted_list_L20a,
                   means_adjusted_list_L19b, ancova_adjusted_list_L18, ...)
Scan of all tests/testthat/*.R plus tests_save/checked/*.R for a file containing BOTH 'ancova_mean_se_exp' and 'ancova_md_sd' and any info_used assertion -> only test-ancova-route-equivalence.R, whose two assertions are
  :229 expect_equal(as.character(out$info_used_adjusted), "ancova_md_sd")  # data has no means_se
  :246 expect_equal(as.character(out$info_used_adjusted), "ancova_f")      # data has no means_se

**Fix.** Add to section 4 of tests/testthat/test-ancova-route-equivalence.R a test_that block using .make_ancova_study(60, 60, dx = 1) that supplies ancova_md + ancova_md_sd + ancova_mean_exp/_nexp + ancova_mean_se_exp/_nexp and expects info_used_adjusted == "ancova_md_sd" with es == the md_sd reference; add the ancova_means_ci sibling in the same block.

Repro: `audit/repro-2026-09-07/prior-audit-closure-major/f21-testgap.R`

### test-input-guards.R's sweep never corrupts 12 exported routes that take a dispersion or an interval
`tests/testthat/test-input-guards.R` (line 95) — test-gap — found by `guards-invariant-fuzz`

**Verdict.** CONFIRMED (reproduced on the current tree).

**Claim.** The sweep's coverage is a hand-written baseline list (B), so a route absent from it is never corrupted even though the file's own header says an enumerated list is not enough ('a new route must be caught automatically'). Absent entirely: es_from_cronbach_alpha (cronbach_alpha_se, cronbach_alpha_ci_lo/up), es_from_icc (icc_se, icc_ci_lo/up), es_from_omega (omega_se, omega_ci_lo/up), es_from_beta_std and es_from_beta_unstd (sd_dv), es_from_pearson_r / es_from_fisher_z / es_from_spearman_rho / es_from_linreg_t (sd_iv), es_variab_from_means_sd/_se/_ci. Present but with arguments never corrupted: es_from_plot_means and es_from_plot_ancova_means (all four *_se_lo/up_* and the *_ci_lo_* bounds — only the sd variant is exercised), es_from_or_ci (logor_ci_lo/up) and es_from_rr_ci (logrr_ci_lo/up, the log-scale entry points). Two real defects live in that gap (the sd_iv sign flip and the es_variab_from_means_ci transposed-CI blanking, filed separately); the rest I swept by hand and they are clean. The p-value sweep in the same file has no gap: all 16 p-value routes are covered.

**Evidence.** coverage.R reads the route list from getNamespaceExports() and the covered names out of tests/testthat/test-input-guards.R, then prints the difference:
  es_from_beta_std        dispersion: sd_dv
  es_from_beta_unstd      dispersion: sd_dv
  es_from_cronbach_alpha  dispersion: cronbach_alpha_se   ci: cronbach_alpha_ci_lo
  es_from_fisher_z        dispersion: sd_iv
  es_from_icc             dispersion: icc_se              ci: icc_ci_lo
  es_from_linreg_t        dispersion: sd_iv
  es_from_omega           dispersion: omega_se            ci: omega_ci_lo
  es_from_pearson_r       dispersion: sd_iv
  es_from_spearman_rho    dispersion: sd_iv
  es_variab_from_means_ci                                 ci: mean_ci_lo_exp, mean_ci_lo_nexp
  es_variab_from_means_sd dispersion: mean_sd_exp, mean_sd_nexp
  es_variab_from_means_se dispersion: mean_se_exp, mean_se_nexp
and, among covered routes, arguments the baseline list omits:
  es_from_plot_means        never corrupted: plot_mean_se_lo_exp, ..., plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp
  es_from_plot_ancova_means never corrupted: plot_ancova_mean_se_*, plot_ancova_mean_ci_lo_*
  es_from_or_ci             never corrupted: logor_ci_lo
  es_from_rr_ci             never corrupted: logrr_ci_lo
(The file itself currently passes: FAIL 0 | PASS 439.)

**Fix.** Build B programmatically: walk getNamespaceExports(), take each route's formals, and fill a valid baseline from a name-keyed generator (guard_sweep.R does exactly this for all 93 routes and runs in seconds); keep the hand list only for routes whose baseline cannot be inferred.

Repro: `audit/repro-2026-09-07/guards-invariant-fuzz/coverage.R`


## DOC (32) — not re-verified

- **@details variance formulas for bonett / morris_dz / morris_dav (and the paired-t 'built on the bias-corrected g following the metafor SMCC convention' sentence) describe the opt-in hedges_olkin output, not the default borenstein output** — `R/es_from_PAIRED_SINGLE_GROUP.R` (`prepost-single-group`). The roxygen/Rd text of es_from_means_sd_pre_post_single_group() gives var(g_w) = sd_change^2/(sd_pre^2 (n-1)) + g_w^2/(2(n-1)) (line 23), var(g_z) = 1/n + g_z^2/(2n) (line 32) and the SMCRPH form for var(g_av) (line 38), all metafor 'LS' forms on g; es_from_paired_t_single_group() (lines 841-843) says var(g_z) = 1/n + g_z^2/(2n) and that 'the variance is built on the bias-corrected g following the metafor SMCC convention'. Under the DEFAULT smd_var = "borenstein" the code returns J^2 (L + d^2 C), which is 20.5% smaller than the printed formula at n = 8 and 13.1% smaller at n = 12 for dz/bonett (14.1% / 9.0% for dav). Only the morris_drm formula (line 28, written on d) matches the default. The printed formulas are reproduced only by the opt-in smd_var = "hedges_olkin". The same Rd text ships in man/es_from_means_sd_pre_post_single_group.Rd:66-78 and man/es_from_paired_t_single_group.Rd:70-72.

- **NEWS.md 2.0.1 claims every pre/post branch is bit-exact with metafor SMCR under hedges_olkin; morris_drm equals SMCR only when sd_pre == sd_post** — `NEWS.md` (`prepost-single-group`). NEWS.md:176-178 states that under smd_var = "hedges_olkin" 'every branch is bit-exact with metafor::escalc(measure = "SMCC"/"SMCR"/"SMCRH"/"SMCRPH")'. The morris_drm branch is defined as d_z * sqrt(2(1-r)) (Caldwell & Vigotsky rescaling, as the kernel comment at R/internal_multiple_formulas.R:2071-2076 itself says) and coincides with metafor SMCR = (post-pre)/sd_pre only under homoscedasticity. With sd_pre = 16, sd_post = 17 the estimate differs by 0.0075 (3.2%) and with 10/14 by 0.078 (21%); the variance differs as well. bonett/SMCRH, morris_dz/SMCC and morris_dav/SMCRPH ARE bit-exact.

- **R/estimate_n_from_es.R:39 says its two helpers 'are live, so do not remove this file'; neither .estimate_n_from_irr nor .estimate_n_from_rr is called anywhere under R/** — `R/estimate_n_from_es.R` (`binary-2x2-phi-chisq-prop`). The file comment states 'The two helpers below are not duplicated and are live, so do not remove this file.' A repository-wide search finds no call of .estimate_n_from_irr( or .estimate_n_from_rr( in R/ (es_from_stand_IRR.R derives its counts inline and never calls .estimate_n_from_irr); the only references are the definitions themselves, stale copies under app/ and metaConvert.Rcheck/, and tests/testthat/test-or-to-rr-identifiability.R:228, which merely asserts each name is defined exactly once. The comment on .estimate_n_from_rr (:81-84) already admits it 'is currently unused'. The header therefore misdescribes the file: both helpers are dead code, kept in sync by hand, which is precisely the drift hazard the same comment warns about.

- **?es_from_cohen_d documents the lipsey_cooper r CI as R +/- qt(.975, N-2) * R_se, but the code returns tanh() of the z interval** — `R/es_from_stand_SMD.R` (`wave-1`). The 'B.' block of es_from_cohen_d's @details (and man/es_from_cohen_d.Rd line 107) states R_ci_lo = R - qt(.975, n_exp+n_nexp-2) * R_se and R_ci_up analogously. Since 2.0.1 (.smd_to_cor lipsey branch, R/internal_multiple_formulas.R ~1447-1451; CLAUDE.md 'Correlation intervals are back-transformed everywhere') the interval is tanh(z_lo), tanh(z_up). The two give different numbers.

- **?es_from_means_ci documents max_asymmetry as an asymmetry tolerance, but the function body never reads it (previous audit M1, still open for this route)** — `R/es_from_ANOVA_means.R` (`wave-1`). The @param text ('A percentage indicating the tolerance before detecting asymmetry in the 95% CI bounds', man/es_from_means_ci.Rd:46) describes a check the function does not perform: max_asymmetry appears only in the signature (line 391), the body never references it, and no condition is raised for any value. The sibling es_from_md_ci() already carries the corrected wording ('not used by this function; asymmetry of the 95% CI bounds is checked by convert_df'). The 2026-08-28 audit's M1 was verifier-widened to es_from_means_ci at exactly these lines and has not been applied here.

- **Doc nits in the MD / p-value routes: es_from_md_sd says it converts 'the mean difference and 95% CI'; es_from_md_se has a missing verb; es_from_student_t_pval / es_from_anova_pval show qt(p/2, df) (lower tail, negative t) while the code uses the upper tail** — `R/es_from_stand_MD.R` (`wave-1`). (a) R/es_from_stand_MD.R:12 (es_from_md_sd @details): 'This function converts the mean difference and 95% CI into a Cohen's d' - the route takes md + md_sd, no CI argument. (b) R/es_from_stand_MD.R:84 (es_from_md_se): 'This function the standard error of a mean difference into a standard deviation' - verb missing. (c) R/es_from_ANOVA_statistics.R:84 and :210: deqn student_t = qt(p/2, df = n_exp + n_nexp - 2) is the lower-tail quantile and is negative; the code uses qt(p/2, df, lower.tail = FALSE), i.e. +|t|, and the prose two lines later says the recovered t is 'always non-negative'.

- **es_from_omega @details 'Lossiness' paragraph says a reported CI is collapsed to one SE and a symmetric Wald interval rebuilt; the code (and the same page's @return) hand the reported interval back at its own bounds** — `R/es_from_OMEGA.R` (`wave-1`). @details still reads 'Lossiness. Step 2 collapses a possibly asymmetric interval into a single standard error, from which a symmetric Wald interval is rebuilt ... the asymmetry is not [preserved]', while @return says the reported CI 'is returned at its own bounds ... which preserves the asymmetry of a bootstrap interval', and the code does the latter (COLIVE audit M7; CLAUDE.md states the earlier lossiness note 'is no longer true').

- **vignettes/Psychometrics.Rmd calls the one-way SE proxy for ICC(2,1) 'a reasonable approximation', contradicting ?es_from_icc, the V31 flag and CLAUDE.md (coverage 0.14 at n = 1000, worsening with n); the three documents also quote three different sets of numbers for the same table** — `vignettes/Psychometrics.Rmd` (`wave-1`). The vignette's technical note on the ICC(2,1) formula ends 'Using the one-way formula as a proxy for ICC(2,1) is standard practice ... and provides a reasonable approximation.' The Rd for es_from_icc(), the route's inline comment, the V31 flag every agreement row receives and CLAUDE.md all state the opposite: measured 95% coverage 0.82 / 0.65 / 0.30 / 0.14 at n = 20 / 50 / 200 / 1000 with the weight inflated up to ~47-50x, 'an unbounded problem', and the package ships icc_agreement_se = 'drop' specifically to refuse that SE; AUDIT-FIX-TRACKER P2 lists the vignette among the files to fix. Secondary: the coverage table is quoted with three different sets of numbers (Rd: 1000 reps, 0.825/0.654/0.295/0.142, 10.7x/46.9x; CLAUDE.md: 5000 reps, 0.820/0.667/0.321/0.144, 10.3x/50.3x; V31 text: 0.82/0.32/0.14) although the Rd says the figures are reproducible at a fixed seed.

- **es_from_or_ci() / es_from_rr_ci() document a max_asymmetry argument ('tolerance before detecting asymmetry in the 95% CI bounds') that neither function reads** — `R/es_from_stand_OR.R` (`wave-1`). Both signatures carry max_asymmetry = 10 and the roxygen @param says it is the tolerance before asymmetry is detected, but the argument is never referenced in either body (the per-function .validate_ci_symmetry() was removed when validation moved to Tier-1 in convert_df(), per CLAUDE.md). A direct call with a grossly asymmetric interval passes silently whatever value is given.

- **V22 reports 'cov_outcome_r is missing' when the user supplied 1 or 1.5, because V11/V34 blank the value before V22 runs under the default correct_inputs = TRUE** — `R/internal_flags.R` (`ancova`). V22 has a 'present-but-unusable' branch ('cov_outcome_r is outside (-1, 1) and cannot be used') intended for a supplied invalid value, but cov_r_supplied is computed from x$cov_outcome_r AFTER V11 (|r| > 1) and V34 (|r| = 1) have set it to NA, so on the default path that branch is dead and the row is told its correlation is missing in the same flag string whose preceding token says it was 1.5 / 1. The intended wording appears only with correct_inputs = FALSE.

- **Partial-r CI is an r-scale t interval that escapes [-1, 1], contradicting the NEWS/CLAUDE claim 'back-transformed Fisher-z interval on every route'; the resulting B1b flag recommends smd_to_cor = 'lipsey_cooper', which has no effect on rp** — `R/es_from_REGRESSION.R` (`correlations-regression`). es_from_linreg_t() builds rp_ci = rp +/- qt(.975, df) * rp_se on the r scale while zp_ci = zp +/- qnorm(.975) * zp_se. NEWS 2.0.1 ('Confidence intervals of correlations are the back-transformed Fisher-z interval on every route') and CLAUDE.md ('Every package-computed r interval is tanh(z +/- 1.96 z_se)') claim otherwise, and the rp interval leaves the parameter space exactly as the pre-2.0.1 pearson_r interval did. In the pipeline B1b then fires an [INFO] whose remedy text names smd_to_cor = 'lipsey_cooper', which does not enter the rp computation at all.

- **summary() 'measure*' column is documented as 'effect size measure requested by the user' but holds the ENTERED measure for user_input rows ('r' in a d analysis, 'ror' for an unknown type)** — `R/internal_generate_df.R` (`user-input-route`). .generate_df() overwrites the measure column with attr(df_temp, 'measure') = user_es_original_measure_* for user-input rows, so within one summary the column means 'requested measure' on native rows and 'entered measure' on user rows; man/summary.metaConvert.Rd line 103 documents only the former.

- **Extraction-sheet column user_es_target_measure_crude/_adj ('target ES for conversion') is read by no code path: convert_df() always passes measure** — `R/main_convert_df.R` (`user-input-route`). data_extraction_sheet() and .check_data() register user_es_target_measure_* described as 'target ES for conversion (defaults to measure param)', but convert_df() hard-codes user_es_target_measure_* = measure and no other file reads the column, so a filled cell is silently ignored.

- **?convert_df's documented automatic hierarchies omit the standalone risk-difference routes, which actually rank SECOND for measure = "rd"/"nnt"** — `R/main_convert_df.R` (`convert-df-wiring`). The '### Automatic' hierarchy lists in the roxygen block never mention the rd_list_L30 / RD_stand group (es_from_rd_se / es_from_rd_ci / es_from_rd_pval), but the code inserts it immediately after USER_crude for measure = 'nnt' and 'rd' (ahead of the contingency table the doc calls item 2) and between RR and PHI for 'or'/'logor' and 'rr'/'logrr'. A reader of ?convert_df cannot discover that a reported rd + rd_se outranks a raw 2x2 table. CLAUDE.md contradicts itself on the same point ('Hierarchy: USER_crude > 2x2 > OR > RR > IRR > PHI > USER_adjusted' vs 'rd_list_L30 (RD_stand), placed after USER_crude for measure="rd"/"nnt"'). The same block also (i) says the package converts between '21 effect sizes measures' while the enumerated list has 22 entries and numbers two of them '21.' (omega and icc), and (ii) heads a section 'Variability ratios (measure=c("vr", "cvr"))' although neither string is accepted.

- **B1b's message tells partial-correlation (rp) rows to switch smd_to_cor, an option that cannot affect them** — `R/internal_flags.R` (`flags-tier2-a`). B1b was widened from `measure == "r"` to `cor_scale <- measure %in% c("r", "rp")`, but its message was not. An rp interval comes from es_from_linreg_t() as rp +/- qt(.975, n - q - 2) * rp_se and has nothing to do with smd_to_cor, yet the flag ends 'or use smd_to_cor = ''lipsey_cooper'' for a bounded interval'. Following that advice changes neither the estimate nor the interval, so the one actionable remedy the message offers is inert on every rp row.

- **Documented convert_df() hierarchies for measure = "rd", "nnt", "or", "rr" omit the RD_stand level (rd_se / rd_ci / rd_pval), which the code ranks second for rd/nnt and fifth for or/rr** — `R/main_convert_df.R` (`cross-route-consistency-binary-cor`). The @details hierarchy lists in convert_df()'s roxygen give, for measure = "nnt" and "rd": 1 user input, 2 contingency table, 3 OR, 4 RR, 5 IRR, 6 phi/chi-square. The code (both the es_selected = 'auto' branch at R/main_convert_df.R:1805-1814 and the fallback branch at 1887) is c(USER_crude, RD_stand, CONT, OR, RR, IRR, PHI, USER_adjusted): the standalone risk-difference routes es_from_rd_se/_ci/_pval sit at position 2, ABOVE the contingency table, and are not listed at all. The same omission applies to measure = "or" (code line 1783: USER, OR, CONT, RR, RD_stand, PHI, COR, ...) and measure = "rr" (code line 1788: USER, RR, CONT, OR, RD_stand, PHI, ...).

- **NEWS 2.0.1 omits the or_to_cor fallback change from lipsey_cooper to digby, which moves r and z by ~35% on the default path** — `NEWS.md` (`diff-committed-routes`). Commit 257eca5 changed es_from_or_se(): a row that asked for the DEFAULT or_to_cor = 'bonett' but lacks the margins that method needs used to keep the lipsey_cooper r/z that .es_from_d() had computed, and now gets a digby r/z instead (new `fallback` branch plus .assign_cor()). This is a default-path change to the exported r, r_se, z and z_se of every margin-poor OR row, and it appears nowhere in NEWS.md -- 'digby' does not occur in the file at all -- even though the 2.0.1 'Results change: re-run analyses produced with 2.0.0' section's stated purpose is to enumerate what moves and by how much.

- **OR -> r/z default fallback changed from lipsey_cooper to digby (+35% on r, +38% on z), absent from the NEWS 2.0.1 "Results change" list** — `NEWS.md` (`regression-vs-master`). When or_to_cor = 'bonett' (the convert_df() default) cannot be applied because the row lacks the case/control margin, the fallback conversion changed from 'lipsey_cooper' (master, released 2.0.1) to 'digby' (dev tree). This moves the DEFAULT-path r for an OR of 2.5 with n_exp=40, n_nexp=45 from 0.2445 to 0.3307 (+35%), z from 0.2496 to 0.3436 (+38%), r_se from 0.1053 to 0.1402 (+33%), z_se from 0.1120 to 0.1574 (+41%). d and g are untouched, so only the correlation family moves. The change is deliberate and argued with measurements in a code comment at R/es_from_stand_OR.R:583-601, but NEWS.md carries no bullet for it: `grep -n 'or_to_cor\|digby\|lipsey_cooper' NEWS.md` returns nothing anywhere in the file, while the 2.0.1 section opens with "This release fixes conversion formulas, so a dataset re-run under 2.0.1 can return different effect sizes ... What moves, and roughly by how much". A user re-running an OR->r or OR->z synthesis has no way to learn from NEWS why their correlations moved by a third.

- **DESCRIPTION Version and the NEWS heading are still 2.0.1, the released version, although the tree adds two exports, a new measure and different default numbers** — `DESCRIPTION` (`regression-vs-master`). The dev/2.1.0 working tree carries `Version: 2.0.1` in DESCRIPTION and `# metaConvert 2.0.1` as the NEWS heading, identical to the released state at master commit 7b8eca7 ("v2.0.1"). The two states are not interchangeable: the working tree exports es_from_omega() and reliability_backtransform(), accepts measure = "omega" (master errors with "'omega' not in tolerated measures"), adds 22 input columns to .check_data()'s expected_cols, changes the DESCRIPTION Description field from "14 effect size measures" to "22", and returns different numbers on default paths (r from an OR 0.2445 -> 0.3307; df.haza NNT for James_2021 41.667 -> 42.184; 39 summary rows and 274 per-method cells change on the shipped datasets alone). Anyone recording packageVersion("metaConvert") == "2.0.1" for reproducibility cannot tell which of the two computed their results, and the whole "Results change: re-run analyses produced with 2.0.0" section is filed under the same version number as the release it is meant to differ from.

- **compute_sdc(): the two vignettes still use the discarded-interval chain the fix removed, so the rendered vignettes print the Wald SDC CI that the Rd and CLAUDE.md tell users not to build** — `vignettes/Psychometrics.Rmd` (`prior-audit-closure-major`). PARTIAL closure of AUDIT-2026-08-28 MAJOR 'compute_sdc(): rebuilds a symmetric Wald CI from sem_se, discarding the exact chi-square CI compute_sem() just computed'. The code half is done: compute_sdc() now accepts sem_ci_lo/sem_ci_up and rescales them, man/compute_sdc.Rd:67 and R/psychometric_utils.R:446 pass all four arguments, and CLAUDE.md's chaining block says to 'pass the whole result'. But vignettes/Psychometrics.Rmd:535-538 and vignettes/Tutorial.Rmd:242 still call compute_sdc(sem = , sem_se = ) only, which takes the Wald fallback branch. Both chunks are evaluated (no eval=FALSE), so the shipped vignettes demonstrate exactly the interval compute_sem() abandoned Wald to avoid, in the two files the audit's Fix field named as needing the update.

- **NEWS.md announces only one of the two new exports: reliability_backtransform() is not mentioned anywhere in the changelog CRAN publishes** — `NEWS.md` (`prior-audit-closure-major`). PARTIAL closure of AUDIT-2026-08-28 MAJOR 'The NEWS.md that will ship to CRAN deletes the results-change warning (457 lines -> 9)'. The main half is closed: the '## Results change: re-run analyses produced with 2.0.0' section is restored at NEWS.md:3 with its magnitude bullets, and the file is back to 321 lines. The Fix field's second clause -- 'Also add the two new exports (es_from_omega, reliability_backtransform) to the entry' -- is half done. es_from_omega is named; reliability_backtransform appears nowhere in NEWS.md. That function exists specifically because metafor::transf.iabt() silently returns a pooled reliability of exactly 0 on metaConvert output (opposite sign conventions, negative inputs clamped to 0, no warning and no NA), so a user upgrading gets no changelog pointer to the one supported back-transform.

- **CLAUDE.md's V26 bullet contradicts the code twice: the suppression is NOT 'on any row where r_pre_post was supplied', and the motivating pool is no longer 'all 11 deterministically' (7 of 11)** — `CLAUDE.md` (`validation-set-regression`). The V26 bullet states 'It is now **suppressed on any row where `r_pre_post` was supplied**' and, in the same bullet, 'Motivating real case: Aboukhshaba 2026 (41946661-ERROR-MDw), where all 11 within-subject testosterone rows carry a CI built with the independent-groups SE; V26 flags all 11 deterministically.' Neither holds. R/internal_flags.R:1600-1614 suppresses only when the row's own r ALSO makes the reported half-width consistent with the reconstructed paired SE (the in-code comment describes this correctly); a supplied r alone does not suppress. And on 41946661's forest sheet, which supplies r_pre_post_exp/nexp on all 11 rows, V26 fires on 7 rows (1,2,5,6,7,10,11) and stands down on 4 (3,4,8,9), so the motivating case reads 7 of 11. Rows 3, 4, 8 and 9 all carry the pool's documented 'CI inflated (paired vs indep.)' error and are now silent.

- **CLAUDE.md's V22 entry says metaConvert will silently underestimate the marginal SD (5-15%) without cov_outcome_r; the routes actually return NA** — `CLAUDE.md` (`flags-tier1-a`). The design document states that an ANCOVA residual SD supplied without cov_outcome_r leads to a silently underestimated marginal SD of typically 5-15%. The routes return NA instead, which is what the flag message itself says ('the standardized effect size is returned as NA'). A reader following CLAUDE.md would look for a biased number that does not exist and would not learn that the study leaves the adjusted pool entirely.

- **CLAUDE.md says V26 is suppressed on any row where r_pre_post was supplied; the code suppresses only when the paired SE also matches the reported width** — `CLAUDE.md` (`flags-tier1-a`). CLAUDE.md's V26 entry says the check 'is now suppressed on any row where r_pre_post was supplied, since there the assumption is not needed and the false-positive band is avoidable; it still runs where r is unknown'. The implementation (R/internal_flags.R ~1600) reconstructs the paired SE from the supplied r and clears the flag ONLY when the reported half-width is also consistent with that paired SE; a row whose CI genuinely uses the independent-groups SE still fires with r supplied. The code comment describes the real behaviour correctly, so the design document is the stale half - and it understates the check, which is more useful than documented.

- **V3's own comment gives a worked example ('must not be destroyed') that the implemented triplet-precision rule destroys** — `R/internal_flags.R` (`flags-tier1-a`). The comment introducing V3 says: 'a value that merely rounds to a bound must not be destroyed: md = 0.1 at 1 dp and lo = 0.15 at 2 dp are both consistent with a true md in [0.145, 0.155)'. The code immediately below prices BOTH members at .triplet_precision() (the max over the triplet), so exactly that example is flagged [INVALID] and all three columns are set to NA under the default correct_inputs = TRUE. The second comment three lines later ('both priced at the triplet's precision') describes the real rule, so the two halves of one comment block contradict each other, and the first half is the rationale a reader would use to predict a destructive default.

- **NEWS.md's rewritten 2.0.1 section drops the OR->correlation change (largest default-path mover vs CRAN 2.0.0: r and se +30%) and never records that es_from_or_se()'s or_to_cor default flipped pearson -> bonett** — `NEWS.md` (`revdep-api-compat`). Two release-note gaps on the same argument. (1) Relative to CRAN 2.0.0, the DEFAULT convert_df(measure = "r") path from an odds ratio moves by about +30% in both r and se, because or_to_cor = "bonett" (already the convert_df default in 2.0.0) silently did not run in 2.0.0 and now does. master's own 2.0.1 notes ranked this FIRST in their "what moves" table ("Pearson r and Fisher's z obtained from an odds ratio | |r| always larger, by ~10-50% | anyone converting ORs to correlations") and described the small_margin_prop auto-derivation that made it run. The dev tree rewrote the 2.0.1 section (487 -> 321 lines) and the rewritten section contains 0 occurrences of 'or_to_cor' and 0 of 'small_margin_prop', while the code change is still present (R/es_from_stand_OR.R:495-503). (2) The dev branch additionally flips the exported es_from_or_se()'s own or_to_cor default from "pearson" (master, and CRAN 2.0.0) to "bonett" (commit 23f5c17), unmentioned anywhere in NEWS. On the minimal documented call es_from_or_se(or, logor_se) -- no margins -- bonett is ineligible, so the row now falls back to DIGBY (a third method, neither the old default nor the new one) and a message naming an argument the caller never set is emitted on every call. The 2.0.1 notes open with "Nothing here requires a change to your code or your data", which is what a reader would conclude for OR->correlation work.

- **'user_es_target_measure_crude' / '_adj' are offered by data_extraction_sheet() and registered by .check_data(), but convert_df() hard-codes the scalar `measure` in their place, so the column is silently ignored** — `R/main_convert_df.R` (`columns-registration`). convert_df() calls es_from_user_crude(user_es_target_measure_crude = measure) and es_from_user_adj(user_es_target_measure_adj = measure) -- the scalar argument, never x$user_es_target_measure_crude. Those are the only two occurrences of the name in main_convert_df.R. The extraction sheet nevertheless offers the column and describes it as 'target ES for conversion (defaults to measure param)', which reads as a per-row override.

- **'reverse_or_pval' is described in the extraction sheet as flipping 'the cohen_d value'** — `R/data_extraction.R` (`columns-registration`). The description shipped for the reverse_or_pval column of every OR/RR/RD/NNT sheet is a copy-paste from the cohen_d block.

- **'reverse_means_change_variability' is registered in .check_data()'s expected_cols but read by no code anywhere in the package (dead column)** — `R/internal_check_data.R` (`columns-registration`). The column is created (as all-FALSE, being a reverse_* logical) on every convert_df() run and never read. A grep over R/ excluding internal_check_data.R and data_extraction.R finds no other occurrence; the three variability routes take reverse_means_variability only. It is also the only registered column data_extraction_sheet() never offers under any measure that is additionally read nowhere (discard and pool_side are also absent from the sheet, but they at least ARE read).

- **convert_df()'s measure choices vector omits 'or', 'rr', 'irr' and 'hr' although the @details list, the validator and data_extraction_sheet() all offer them** — `R/main_convert_df.R` (`columns-registration`). eval(formals(convert_df)$measure) is a 22-element vector without or/rr/irr/hr, while R/main_convert_df.R:698 accepts all 26 and the @details list documents '(log) odds ratio ("or" and "logor")' etc. data_extraction_sheet()'s own choices vector carries all 26 + 'all', and R/data_extraction.R:60-63 explicitly reads supported_measures off formals() so 'the guard cannot drift away from what the help page promises' -- convert_df has drifted in exactly that way. Nothing breaks (measure <- measure[1], not match.arg), but formals-driven tooling, tab completion and the printed usage hide four documented values.

- **pool_arms() 'columns cannot be pooled' warning names the value of the data.frame's FIRST column instead of the study identifier** — `R/main_pool_arms.R` (`aggregate-pool-compare-formulas`). .pool_one_group() builds the final na_warned warning with grp[[colnames(grp)[1]]][1] rather than grp[[study_id_col]][1], which every other warning in the file uses. When study_id is not the first column of the input, the message identifies a wrong 'study'.

- **overlap_min_max is documented as a '% of overlap' but is stored as a 0-1 Jaccard ratio (intersection/union)** — `R/functions_summary.R` (`convert-df-smoke-fuzz`). ?summary.metaConvert (R/functions_summary.R:295 and man/summary.metaConvert.Rd:171) describes the output column overlap_min_max* as 'percent of overlap between the 95% CIs of the largest/smallest effect sizes'. The stored value is neither a percentage nor a plain overlap: R/internal_generate_df.R:486-490 computes intersection width / UNION width, a Jaccard index on the 0-1 scale. The distinction matters for interpretation: under the Jaccard definition two intervals sharing a common point estimate score below 1 whenever their widths differ (nested intervals do not score 100%), which 'percent of overlap' does not lead a reader to expect. The sibling doc line for the flag_options threshold (line 157) does say '0-1 scale', so the two descriptions of the same quantity disagree with each other as well.


## Fix plan, in order

1. **User-input g** (blocker): in the 'g' case derive df from `n_sample - 2` when the arms are missing, and never let `.es_from_d()` re-apply J to a value that entered as g. Add a test with `n_sample` only. While there, apply the same n_sample-with-one-arm back-fill to the 'r'/'z' cases and to `es_from_linreg_*`, so NEWS's 'every d/g route' sentence becomes true.
2. **Crashes**: add `n_exp/n_sample` and `n_nexp/n_sample` to V7's part-total pairs, and in `es_from_phi()`/`es_from_chisq()`/`es_from_chisq_pval()` NA the margins of impossible rows (and rows whose phi exceeds the margin-attainable maximum) before `metafor::conv.2x2()`, keying the phi fallback on genuinely missing margins so the message stops lying.
3. **OR standard errors**: propagate a reported `logrr_se` through `rr_to_or` (Katz/Woolf ratio at the reconstructed table) as `or_to_rr` now does; and in `es_from_or()`, when the margins identify the table, take the exact SE of that table instead of the flat enumeration. Fixing the second also removes the false low-CI-overlap flag on every `or_pval` row.
4. **Log-scale user CIs**: restrict the non-positive-bound guard to the natural-scale types (or, rr, irr, hr); logor/logrr/logirr/loghr bounds may be negative.
5. **or_to_rr margin gate**: accept `n_nexp` as closing the table when `n_exp` is absent; make the two entry orders give the same point estimate.
6. **NNT standard errors**: derive `nnt_se` on every uncertainty route (or_se, or_pval, logreg_t), not only or_ci.
7. **icc_type in convert_df()**: route the column through `.normalise_icc_type()` with its warning, and treat unrecognised labels as NA rather than agreement.
8. **Diagnostics firing on correct data**: A6 must take its df from the arm sizes the CI was built on, not `n_sample`; the long format must flag per scope (or fold `adjusted_input` into the cross-row group key); the `flag_options` validator must accept a numeric `outlier_min_deviation` and an infinite `direction_conflict_lone_pct`; fix the dead `hierarchy` guard and de-duplicate the hierarchy.
9. **Glass standardiser guards**: run the control-arm SD/SE/CI through `.positive_or_na()`/`.ci_width()` before dividing; add the Glass rows to the guard sweep.
10. **Recycling and ifelse() truncation on direct calls** (means family, pre/post family, paired t/F, user routes, cases_time): `rep_len()` every per-row argument to the common length or stop on incompatible lengths, the `es_from_pearson_r()` idiom. This is the item that matters most for metaumbrella, which calls these routes directly.
11. **pt_bis_r** into `.bounded_columns`; **NNT user CI** read on the RD scale; **unrecognised user_es_original_measure** must produce NA, not a natural-scale value in a log column; **k = 1 / n <= 2 reliability rows** get a flag naming the reason.
12. Then the remaining minors, the colive test's root finder, and regenerate the simulation aggregates.

## Coverage of this audit, and what it did NOT look at

Auditors that ran: prepost-single-group, binary-2x2-phi-chisq-prop, None, None, None, None, prepost-two-group, ancova, correlations-regression, user-input-route, convert-df-wiring, flags-tier2-a, cross-route-consistency-continuous, cross-route-consistency-binary-cor, diff-committed-routes, regression-vs-master, prior-audit-closure-major, validation-set-regression, flags-tier1-a, flags-tier1-b, flags-tier2-b, revdep-api-compat, columns-registration, aggregate-pool-compare-formulas, guards-invariant-fuzz, convert-df-smoke-fuzz.

Not run: the pipeline diff review, medians/quartiles, the Tier-1 (V1-V47) and Tier-2 cross-row (D/E/G/H) flag families as a whole, aggregate_df/pool_arms/compare_df/es_formulas, the property fuzz over all 89 routes, NEWS claim verification, Rd-vs-code for every man page, closure of the 2026-08-28 audit's minor and doc findings, test-quality review, CRAN metadata, metaumbrella API compatibility, columns registration, and data-raw design documents.

## Verified clean by the auditors (reference compared against)

- [prepost-single-group] bonett branch under smd_var = 'hedges_olkin': g and var_g bit-exact with metafor::escalc('SMCRH', vtype = 'LS') (sd 16/17, n 12, r .6; diff 0 / 2.8e-17); variance is Bonett 2008 eq. 9 with the pretest SD as standardiser (checked in the pdftools-extracted text of data-raw/Pre post SMD/BONETT2008.pdf)
- [prepost-single-group] morris_dz branch under hedges_olkin: bit-exact with metafor SMCC LS (diff 0 / 0); mean_change_sd_single_group(dz) bit-exact with escalc('SMCC', m1i = mc, m2i = 0, sd1i = sd_change) under both vtypes
- [prepost-single-group] morris_dav branch under hedges_olkin: bit-exact with metafor SMCRPH LS (diff 0 / 1.4e-17); formula matches Bonett 2008 eq. 10 (df = n-1, fourth-moment g^2 term) and the J df nu = 2(n-1)/(1+r^2) matches metafor/Cousineau 2020
- [prepost-single-group] morris_drm branch: equals metafor SMCR bit-exactly when sd_pre = sd_post (both vtypes); mean_change_sd_single_group(cooper) bit-exact with escalc('SMCR', sd1i = sd_change/sqrt(2(1-r))) under both vtypes
- [prepost-single-group] Default smd_var = 'borenstein': every branch returns var_d = L + d^2 C and var_g = J^2 var_d (hand-computed per branch, diff <= 1.4e-17); var_d = var_g / J^2 holds in both conventions on all four branches
- [prepost-single-group] Identity Var(d_rm) = 2(1-r) Var(d_z) holds exactly on the d and g scales in both conventions (diff <= 2.8e-17), and d_rm / d_z = sqrt(2(1-r)) to 15 digits
- [prepost-single-group] mdw = post - pre, mdw_se = sqrt(sd_pre^2 + sd_post^2 - 2 r sd_pre sd_post)/sqrt(n) (= sd_change/sqrt(n) on the mean-change routes), CI = mdw +/- qt(.975, n-1) se, matching the documented var(md_w) = sd_change^2/n (hand formula)
- [prepost-single-group] Entry-route equivalence: means_se and means_ci (SE inverted with qt(.975, n-1)) reproduce means_sd on all 18 output columns incl. r/z/logor to <= 7.1e-15 for all four branches; mean_change se/ci/pval (t inverted with qt(p/2, n-1)) and paired_t reproduce mean_change_sd to <= 8.9e-16 for dz and cooper
- [prepost-single-group] dw/gw/mdw CI critical value: routes use qt(.975, n-1) and A6 in summary() uses n_exp - 1 for within measures; no A6/any flag on 32 rows (8 routes x n = 5, 8, 12, 30) for measure dw, gw and mdw
- [prepost-single-group] convert_df(measure = dw/gw/mdw) reproduces the direct route (d, se identical to 10 digits); per-row pre_post_to_smd column honoured on the single-group means route (bonett/dz/drm/dav rows each equal their direct call); smd_var = 'hedges_olkin' reaches the single-group routes through convert_df; r default 0.8 applied with the V6 [INFO] note
- [prepost-single-group] Scalar recycling: a length-1 n_exp, r_pre_post_exp, SD, SE, CI bound or mean_change value on all eight single-group routes yields full-length d/g/mdw AND mdw_se/mdw CI columns (the 2026-08-28 recycling defect is closed); 1-row input returns 1 row; paired_t with scalar n + vector t and vector n + scalar t populates d/g/r/z/logor on every row
- [prepost-single-group] reverse flags (reverse_means_pre_post, reverse_mean_change, reverse_paired_t): sign flipped and CI bounds swapped for d, g, mdw, r, z, logor (checked against the forward call)
- [prepost-single-group] r edge cases: NA -> 0.8 (route default); r = 0 fine; |r| >= 1 -> dw/gw NA via .guard_r_pre_post (bonett point estimate kept, being r-free); mean-change wrappers with sd_pre = 0 keep d_z finite via .pre_post_cross (NEWS 2.0.1 fix confirmed)
- [prepost-single-group] Input guards: negative pre or post SE -> d, mdw_se NA; transposed CI bounds give the same result as the ordered pair (.ci_width); p-value routes return NA for p in {0, 1, 1.2} and compute for p = 0.5 (matches the documented .pval_or_na contract for mean_change)
- [prepost-single-group] n guards: n < 2 -> dw/gw NA on every branch (incl. morris_drm which carries no J); n = 2 -> d finite, g NA with the Hedges' J warning; 'cooper' is an exact alias of 'morris_drm' on the means_sd route; bonett/morris_dav are refused on the mean-change and paired-t routes
- [prepost-single-group] d/g mirroring: the single-group routes write the within-group d/g into the d/g slots that .generate_df() reads for measure dw/gw, and paired_t_single_group returns no mdw (md not identified by t), so measure = 'mdw' correctly yields NA for paired-t rows
- [binary-2x2-phi-chisq-prop] es_from_2x2(): logor, logor_se, logor CI vs metafor::escalc(measure='OR') (add=1/2, to='only0') on ordinary, single-zero (a, b, or c cell), double-zero (no events / all events), perfect-association and fractional-cell tables -- agree to 1e-8 (p1_2x2_vs_metafor.R)
- [binary-2x2-phi-chisq-prop] es_from_2x2(): logrr, logrr_se vs metafor RR on the same 10 tables -- agree to 1e-8
- [binary-2x2-phi-chisq-prop] es_from_2x2(): rd (control-minus-exposed) and rd_se vs -metafor RD yi / sqrt(vi) with the +0.5 correction applied on zero-cell tables only -- agree to 1e-8; double-zero table gives rd = 0.0031 with finite SE as documented
- [binary-2x2-phi-chisq-prop] es_from_2x2(): d and d_se vs the Cox transform logOR*sqrt(3)/pi, se*sqrt(3)/pi on the metafor OR -- exact; g = d*J(N-2) on non-zero tables -- exact
- [binary-2x2-phi-chisq-prop] es_from_2x2(): r, r_se, z, z_se vs metafor RTET/ZTET on the RAW cells with no continuity correction -- exact incl. the boundary r = +-1 with vi 22209.7 / 1.4e7 and NA z on single-zero tables; perfect table returns r = 1 with r_se NA where metafor gives vi = 0 (documented deliberate)
- [binary-2x2-phi-chisq-prop] es_from_2x2(): r_ci_lo/up equal tanh(z +/- 1.96*z_se) with z_se from ZTET -- exact
- [binary-2x2-phi-chisq-prop] es_from_2x2(): nnt = 1/rd, nnt_se = rd_se/rd^2 (delta method) vs hand-coded reference -- exact; Altman discontinuous CI: NA when the RD CI includes 0 (non-strict), otherwise [1/rd_up, 1/rd_lo] -- exact on all tables
- [binary-2x2-phi-chisq-prop] es_from_2x2(reverse_2x2 = TRUE): every point estimate negates and every interval reflects (lo/up swapped); reversed nnt/rd and their CIs equal the swapped-arm table's -- exact
- [binary-2x2-phi-chisq-prop] es_from_2x2(): 3-row vector with an all-NA middle row reproduces the single-row calls element-wise; 1-row calls with reverse_2x2 = FALSE / NA behave; a metafor RTET sweep of 1733 tables found no table where metafor warns but returns finite yi/vi, so .tet_r()'s warning handler never silently NAs a valid estimate (p5_tet_warning_sweep.R)
- [binary-2x2-phi-chisq-prop] es_from_2x2_sum(): reproduces es_from_2x2() on the derived cells (all.equal TRUE); n_cases_exp > n_exp neutralises the row to NA per the negative-cell guard; n_cases_exp == n_exp gives the zero-control-cell table correctly
- [binary-2x2-phi-chisq-prop] es_from_2x2_prop(): round(prop*n) cells reproduce es_from_2x2(); proportions > 1 warn and NA the row; prop = 0 / 1 give the corrected zero-cell tables; reverse_prop negates; NA n -> NA (p2_sum_prop.R)
- [binary-2x2-phi-chisq-prop] es_from_phi(): metafor::conv.2x2(ri, ni, n1i = n_exp, n2i = n_cases) reproduces the source table for positive and negative phi; outputs equal es_from_2x2() on that table (p3_phi_chisq.R)
- [binary-2x2-phi-chisq-prop] es_from_chisq(): reconstruction from the uncorrected and the Yates-corrected chi-square with matching yates_chisq recovers the source table; per-row yates_chisq vector is honoured row by row (conv.2x2 correct= vector, verified on 30/70/10/90 where rounding does not hide it) (p9_yates_and_mvtnorm.R)
- [binary-2x2-phi-chisq-prop] es_from_chisq_pval(): qchisq(p, 1, lower.tail = FALSE) round-trips to the es_from_chisq() result; p = 1 gives the chisq = 0 boundary, p <= 0 and p > 1 give NA per .pval_or_na
- [binary-2x2-phi-chisq-prop] phi-family fallback without margins: r/z/d/g equal es_from_pearson_r(phi, n_sample) exactly; negative phi and reverse_phi handled; |phi| > 1 -> NA; mixed-margin vectors emit the TWO-ESTIMANDS notice
- [binary-2x2-phi-chisq-prop] mvtnorm-absent simulation (assignInNamespace(.has_mvtnorm = FALSE) in own session): es_from_2x2/es_from_phi/es_from_chisq/es_from_2x2_prop keep d/g from the table's log OR and NA only r/z, one notice; the no-margin fallback still delivers r/z/d/g; restoring .has_mvtnorm restores r
- [binary-2x2-phi-chisq-prop] es_from_prop_single_group() and _counts(): raw / logit / freeman_tukey es, se and CIs bit-exact (1e-12) with metafor PR / PLO / PFT at x = 0, 1, 25, 99, 100 of 100, 0 of 7, 50 of 50, including the boundary (x+0.5)/(n+1) correction on es AND se, the [0,1] clip on the raw CI, and no correction on PFT (p4_prop.R)
- [binary-2x2-phi-chisq-prop] es_from_prop_single_group(reverse_prop = TRUE): 1 - p on all three scales matches metafor on the complementary count; out-of-range prop, n_cases > n_sample, negative n_cases -> NA with warning; non-integer implied count with FT matches metafor PFT on the fractional xi
- [binary-2x2-phi-chisq-prop] convert_df()/summary() pipeline on six 2x2 rows (ordinary, single-zero x2, double-zero, perfect, large): es/se for measure = or, rr, rd, nnt, d, g, r, z equal the route outputs and metafor (exp scale for or/rr); no A6 CI-width flag fires on any package-computed 2x2 row; boundary r rows are exported with their huge SE and NA z as documented (p8_pipeline_2x2.R)
- [binary-2x2-phi-chisq-prop] Tier-1 protections confirmed in convert_df(): negative chisq -> [INVALID] set to NA; n_cases > n_sample -> [INVALID] both NA (default correct_inputs = TRUE); prop with n_sample = 0 -> Inf SE caught by Category A '[INVALID] SE is non-finite'
- [binary-2x2-phi-chisq-prop] Documented examples es_from_chisq(4.21, 78, 51, 50) -> table 37/13/14/14 and es_from_phi(0.3, 120, 20, 40) -> table 13/27/7/73 reconstruct and convert consistently with es_from_2x2 (p10_drop01_examples.R)
- [None] es_from_means_sd g and g_se bit-exact vs metafor escalc SMD vtype LS2 (default 'borenstein') and LS ('hedges_olkin') at n=18/31; g_se = d_se*J under both conventions (probe1_metafor.R)
- [None] es_from_means_sd default d_se = sqrt(1/n1+1/n2+d^2/(2N)); d and g CIs use qt(.975, N-2) exactly as documented (probe1)
- [None] es_from_means_sd md_se bit-exact vs metafor MD vtype LS (Welch) with Welch-Satterthwaite df CI as documented; es_from_md_sd and means_sd_pooled md_se bit-exact vs MD vtype HO with pooled df (probe1)
- [None] Sibling agreement to <1e-15 on one study and <=1e-13 on a 200-study random sweep (n 3..80, unequal arms/SDs): means_sd, means_se, means_ci (t-based inversion), means_sd_pooled, md_sd, md_se, md_ci, md_pval, student_t, student_t_pval, anova_f, anova_pval, etasq (exact F inversion at unequal n), cohen_d, hedges_g round trip, plot_means (probe1, probe8_sweep.R)
- [None] Random sweep vs metafor: SMD LS2/LS, SMD1 LS2, SMD1H, MD LS, RBIS r and vr all agree to <=9e-16 (probe8)
- [None] compute.es::mes d and var.d match; esc and compute.es g/var.g differ only through their approximate J = 1-3/(4df-1) (expected)
- [None] d -> logOR = d*pi/sqrt(3), logor_se = d_se*pi/sqrt(3), matches compute.es lOR (probe1)
- [None] smd_to_cor='viechtbauer' r and r_se^2 bit-exact vs metafor RBIS; z_se^2 = 1/(N-1); identical across smd_var as documented (probe1, probe5)
- [None] smd_to_cor='lipsey_cooper' r = d/sqrt(d^2 + 1/(pq)) (documented large-sample Cooper form, deliberately not metafor RPB's finite-sample t/sqrt(t^2+df)), z = atanh(r), var(z) = vd/(d^2+a) = delta method; r CI = tanh(z CI) (probe1)
- [None] Glass: smd_denom='glass' bit-exact vs metafor SMD1 (LS2 and LS), 'glass_robust' bit-exact vs SMD1H; g CI on control df n_nexp-1; per-row mixed smd_denom preserves row order and per-row values (probe2_glass.R)
- [None] Reverse flags flip d/g/r/z/logor/md and swap CI bounds coherently on all 12 routes including Glass; NA reverse treated as FALSE; a negative student_t is honoured (probe3_recycle.R)
- [None] J at df<=1 returns NA g with a warning; d, r, z, logor still returned; n_exp=n_nexp=1 gives NaN (0/0 pooled SD) - acceptable edge
- [None] hedges_g and cohen_d under smd_var='hedges_olkin': g_se = sqrt(1/n1+1/n2+g^2/(2N)) (metafor LS), d_se = g_se/J (probe5_misc.R)
- [None] es_from_means_ci inverts the arm CI with qt(.975, n-1) as documented (Cochrane 6.5.2.2); feeding a t-based CI reproduces means_sd exactly (probe5)
- [None] .es_from_d n_sample-only fill (n/2 per arm) and n_sample + one arm (other = n_sample - arm) correct (probe3)
- [None] 1-row inputs work on every route incl. plot_means; plot_means one-sided error bars and SE-row / CI-row fallbacks reproduce the means_sd reference exactly (probe3)
- [None] Pooled-branch guards: transposed CI in means_ci, negative SD in means_sd, transposed SD bar in plot_means all reproduce the correct pooled d (SD is squared); md_sd/md_se/md_pval negative-dispersion and p out of (0,1] guards behave as documented; p=1 keeps t=0 on statistic routes and gives NA on md_pval (probe5)
- [None] convert_df pipeline (measure g/d/md/r/z/or) reproduces the direct route values; smd_var='hedges_olkin' and smd_denom='glass' are threaded through convert_df and match metafor LS / SMD1 to 4e-16; reverse_student_t / reverse_anova_f columns reach the routes; student_t_pval and anova_f_pval rows populate summary (probe4_pipeline.R, probe7_pval_row.R)
- [None] No false quality flags on clean means_sd rows for g/d/md/r/z/or, nor on Glass rows (Welch md CI accepted by A6) (probe4)
- [None] tests/testthat/test-input-guards.R passes on the current tree
- [None] hand_back reported CI on es_from_cronbach_alpha/es_from_icc/es_from_omega: returned bounds equal the forward transform of the reported bounds (swapped on bonett, unswapped on raw/HW) on all three scales; transposed CI, one bound only (-> Wald), non-containing CI (-> closed form / reported SE), SE beside CI (SE kept, CI handed back), alpha = 1 on each scale, 1-row and mixed 2-row inputs -- vs hand-coded log(1-x) and 1-(1-x)^(1/3) (s1_handback.R)
- [None] es_from_icc average-measures ICC(2,k), k = 3, with a reported CI and with reported SE + CI: es/bounds/SE equal hand-coded Spearman-Brown step-down then ln(1-.) and the derivative k/(k-(k-1)rho)^2; agreement_se = 'drop' NAs the closed-form SE and its source (s1_handback.R)
- [None] es_from_pearson_r / es_from_fisher_z / es_from_spearman_rho with n_sample + one arm equal the two-arm call and metafor::transf.rtod(r, n1i=20, n2i=80); n_sample alone unchanged = transf.rtod balanced; es_from_or_se with n_sample + one arm equals both arms via .es_from_d() (s2_nsample_backfill.R, s2c_user_r_branch.R)
- [None] es_from_cases_time corrected-count IRD and SE equal metafor::escalc(measure='IRD', add=1/2, to='only0') (sign apart) for single-zero (0/14, 5/0, 0/14 over unequal time) and double-zero tables; logIRR/SE equal escalc('IRR'); nnt = 1/rd and nnt_se = rd_se/rd^2; double-zero nnt NA; user-supplied baseline_rate branch unchanged (br*(1-irr), br*irr*logirr_se) (s3_ird.R)
- [None] B5 tolerance: no flag on the exact person-time NNT floor (0 vs c over equal time, c = 3, 7, 14, 25) nor on the risk floor; still fires when genuinely below (s3_ird.R, s6_guards.R)
- [None] compute_sem() Rd example: sem = 3.8730, se = SEM/sqrt(2*99) = 0.27524, chi-square CI [3.4005, 4.4991] by hand; compute_sdc() Rd example: rescaled interval = 1.96*sqrt(2) x SEM interval; level = 0.90 / 2*pnorm(1)-1 give 1.645 / 1.0 multipliers; Wald fallback keeps qnorm(.975); vector-level rejected (s5_psychom_utils.R)
- [None] compute_sem(icc_se_scale='bonett') equals the hand-converted raw SE (bonett_se*(1-rho)) incl. vector icc + scalar icc_se recycling; reliability / reliability_se aliases identical to icc / icc_se and error on double supply; the new gate warns on the Bonett SE at rho = .944, n = 1500 (0.050 < 1-rho = 0.056, the old blind spot) and is silent on the raw SE; M5 numbers (SEM SE with n_measurements = 47) equal SEM/sqrt(2*42547*46) (s5_psychom_utils.R)
- [None] .pval_or_na: p <= 0 and p > 1 -> NA on both modes; p = 1 kept only with se_from_ratio = FALSE; es_from_student_t_pval p = 1.5 -> NA, p = 1 -> d = 0 with finite SE; paired route p = 1.5 in one arm -> NA (s6_guards.R)
- [None] .pre_post_var refuses length != 1 smd_var; LS = L + g^2 C, LS2 = J^2 (L + d^2 C) verified; all 8 live callers pass a scalar through mapply (grep) (s6_guards.R)
- [None] V46/V47/C9: silent on df.psychom for measure alpha/icc/omega; scoped to the analysed measure (alpha sheet run as icc does not raise V47-alpha and vice versa); no '; ' inside messages; routed to the crude scope only (flags_adjusted empty); C9 fires on bonett/raw/HW via .to_reliability_scale and honours flag_options$omega_max; 1-row input fires V47; V47 silent at 1.5x the alpha closed form for k = 5 at n = 10-50 and fires at 2.9x (s4_flags.R)
- [None] NEWS numbers verified: 0 vs 14 events -> -3.367 (se 1.438) = metafor; single-zero raw-count SE 3.4% small (0.03742 vs 0.03873); '0.85 (0.74-0.92) came back as 0.76-0.94' = old Wald rebuild; alpha .90 se .20 n 500 = 30x the raw closed form (0.00668), 900x weight; Bonett SE at rho .944 falls below 1-rho from n ~ 1205 and is 0.050 at n = 1500; n_sample = 100 / n_exp = 20 old d 7.3% low (0.4671 vs 0.5039) with df 78 vs 98, 2.4% at 30/70
- [None] reliability_backtransform(log(1-0.85), log(1-0.92), log(1-0.74)) returns 0.85 [0.74, 0.92]: a handed-back Bonett interval round-trips to the reported bounds
- [None] tests/testthat/test-psychometric-colive-audit.R (98 assertions), test-reliability-route-parity.R (121) and test-audit-round3-fixes.R (151) all pass on the working tree via testthat::test_file
- [None] internal_multiple_formulas.R OR-snap comment hunk, internal_guidance.R omega text and main_convert_df.R '2.1.0' -> '2.0.1' are documentation only; the version now matches DESCRIPTION
- [None] alpha closed-form es/se on bonett / raw / hakstian_whalen bit-exact vs metafor::escalc ABT / ARAW / AHW over a 60-cell grid (alpha -0.2..0.999, n 3..500, k 2..20); ABT sign convention yi = -metafor as documented (probe1_closed_form.R)
- [None] omega_se_source = 'closed_form' reproduces alpha's es/se exactly on all three scales, omega_se_source column = 'closed_form' (probe1)
- [None] ICC Bonett-scale closed form sqrt(2(1+(k-1)rho)^2/(k(k-1)(n-1))) and raw delta (1-rho) x that: hand-coded Bonett 2002 formula, exact over a 60-cell grid incl. n = 2; agreement / consistency give the identical SE as documented (probe1)
- [None] ICC(3,1) Bonett-scale closed-form SE vs 4000-rep two-way simulation with no rater effect: ratio 0.988-1.012, Wald coverage 0.942-0.948 over n = 30..200, k = 2..5, rho = .4..0.9; alpha Bonett SE ratio 0.987-1.021 under compound symmetry (probe4_icc_sim.R)
- [None] delta map of a reported natural-scale SE onto bonett (se/(1-rho)) and HW (se/(3(1-rho)^(2/3))) matches the numerical derivative of the forward transform to 1e-8, identically on alpha, omega, icc (probe1)
- [None] reported asymmetric CI: SE read from the transformed-bounds width / (2 z), handed back at bounds, swapped on Bonett only, unswapped on HW / raw; transposed CI = same interval; identical on the three routes (probe1)
- [None] CI not containing the estimate refused on all three routes with fall-through to the closed form; one missing bound falls through; precedence reported_se > reported_ci > closed_form with the CI still handed back beside a reported SE (probe1)
- [None] CI bound at exactly 1: refused on bonett / HW, accepted on raw, on all three routes (probe1)
- [None] average-measures ICC step-down: point rho_k/(k-(k-1)rho_k), reported SE by the derivative k/(k-(k-1)rho_k)^2, CI bounds mapped through, closed form computed on the stepped value; no k -> NA + [INVALID] in the pipeline; Spearman-Brown roundtrip exact (probe2_edges.R)
- [None] V41 (icc below -1/(k-1)) fires and NAs under correct_inputs = TRUE, preserves and flags under FALSE (probe3_pipeline.R)
- [None] df.psychom through convert_df(measure = alpha / icc) + summary() equals the direct route es/se to 4e-15 (probe5_more.R)
- [None] reported cronbach_alpha_se / _ci, omega_se / _ci, icc_se / _ci reach the routes through convert_df(); alpha_se_source = 'reported', omega_se_source = 'closed_form', icc_agreement_se = 'drop' behave as documented in the pipeline (probe3)
- [None] hakstian_whalen through convert_df(): es and closed-form / delta SE match metafor AHW and the numerical derivative; C7 via .to_reliability_scale correct on HW; D2 rel_scale knows the HW scale (probe3, probe5)
- [None] user_es_crude passthrough for measure = 'alpha' blocked with a warning under bonett / hakstian_whalen, allowed under raw (probe3)
- [None] blank-string omega_type cell is read as the default 'total' (V38 fires beside 'hierarchical'); Tier-1 asymmetric-CI check does not false-fire on a Bonett-symmetric reliability CI (asymmetry ratio 1.34) (probe5)
- [None] reliability_backtransform() inverts the HW and Bonett intervals of es_from_cronbach_alpha() back to the reported natural-scale CI exactly (probe5)
- [None] scalar recycling of n_sample / n_items / n_measurements / omega_se; 1-row input; all-NA input; length-mismatch errors on all three routes (probe2)
- [None] .normalise_icc_type / _alpha_type / _omega_type / _omega_estimator: every documented spelling resolves (incl. ICC(2,1)/ICC(3,1)/icc2k/icc3k), idempotent, NA handling as documented (probe2)
- [None] boundaries at the route level: alpha > 1, omega > 1 (bonett/HW), |icc| > 1, icc = 1 -> NA; alpha < 0 kept; omega Heywood kept on raw as documented; se <= 0 -> NA then closed form; icc_type NA -> agreement (probe2)
- [None] OR->d point estimate and SE (d = logOR*sqrt(3)/pi, se = logor_se*sqrt(3)/pi): matches esc::convert_or2d and compute.es::lores exactly (Chinn 2000 / Hasselblad-Hedges); g = d*J(n1+n2-2), g_se = J*d_se
- [None] OR->RD->NNT delta-method SE (Grant 2014 transform): rd_se equals numeric derivative x logor_se to 7 digits; nnt_se = rd_se/rd^2; NNT CI = reciprocals of the RD CI bounds (Altman 1998), NA when the RD CI crosses 0; baseline_risk >= 1 or 0 -> NA (rd_se = 0 guard), rr*BR > 1 -> NA on the RR route
- [None] RR->RD (rd = BR(1-RR), rd_se = BR*RR*logrr_se) and RD->OR/RR (logor_se = rd_se/(pt(1-pt)), logrr_se = rd_se/pt): match hand delta-method formulas exactly; rd = BR (pt = 0) gives NNT with OR/RR NA
- [None] or_to_rr = 'grant' point estimate: identical to metafor::transf.lnortorr(log(OR), pc = BR) and reproduces Grant 2014 BMJ Table 1 (OR .2/BR .1 -> .217; OR 3.8/BR .9 -> 1.080; OR 4/BR .3 -> 2.105; OR .5/BR .5 -> .667)
- [None] rr_to_or = 'grant': OR = RR(1-BR)/(1-RR*BR) matches hand formula; round trip OR->RR->OR recovers the RR; SE from transformed CI bounds as documented
- [None] es_from_or_ci / es_from_or_pval SE recovery: identical to metafor::conv.wald(transf = log) for CI and p-value inputs; or_pval in {0, 1, 1.5} -> NA per NEWS; transposed CI bounds handled (.ci_width)
- [None] es_from_cases_time IRR and SE: bit-identical to metafor::escalc(measure = 'IRR') on the documented example and on the zero-event (+0.5) case; IRD and its SE identical to metafor::escalc(measure = 'IRD') up to the documented control-minus-exposed sign; double-zero table -> rd 0, se 0.01, nnt NA; baseline_rate = 0 / negative -> rd, nnt NA
- [None] or_to_cor = 'bonett': reproduces all three Bonett & Price 2005 worked examples when fed the paper's (0.5-corrected) OR (.333/.048/(.237,.424); .831/.108/(.488,.956); .741/.0446/(.641,.817)); r_se (eq 9) and CI (eq 8a/8b) verified against the paper text extracted from data-raw/OR to R/bonett2005.pdf
- [None] or_to_cor = 'pearson': r = cos(pi/(1+sqrt(OR))), r_se equals numeric derivative x logor_se to 7 digits, CI from the OR CI endpoints
- [None] or_to_cor = 'digby': r = (OR^.75-1)/(OR^.75+1), z = (3/8) logOR exactly, z_se = (3/8) logor_se; delta-method r_se consistent
- [None] or_to_cor = 'lipsey_cooper': r = d/sqrt(d^2 + (n1+n2)^2/(n1 n2)) matches hand formula and compute.es::lores
- [None] Exact 2x2 solve (all four margins + OR, or_to_rr = metaumbrella_cases/_exp incl. the baseline_risk rung and a 2-dp rounded OR): logRR and Katz SE identical to metafor::escalc(measure = 'RR') on the source table; reported logor_se doubled -> logrr_se doubled (linear propagation per NEWS 2.0.1); tied n_exp == n_nexp without a case margin -> warning + NA as documented
- [None] OR->RR on 2 margins (searched table): reported logor_se propagated linearly (ratio constant 0.899 at 300/2700, 0.745 at 50/150)
- [None] Per-row or_to_rr vector mixing dipietrantonj / grant / transpose: each row equals its single-row call (.mapply_col list-matrix handling correct)
- [None] es_from_logreg_t: OR rows and RR rows dispatched per row; negative t handled by abs()
- [None] Reverse flags on OR/RR/RD/IRR routes: negate-and-swap of every CI (logor, logrr, r via tanh, z, rd, nnt) verified on multi-row inputs, incl. the bonett r CI
- [None] Scalar recycling of logor_se / logrr_se / rd_se / baseline_risk / reverse_* across a vector of effect sizes: correct on the OR, RR and RD routes (g_se no longer NA after row 1); reverse_or_pval = NA treated as FALSE
- [None] es_from_or imputed SE (.se_from_or): equals mean of Woolf variances over the enumerated tables (hand recomputation); empty enumeration (n_cases <= 1) -> NA not NaN; the imputed SE is then propagated to logrr by the Katz/Woolf ratio
- [None] One-row convert_df() inputs on the OR, RR and IRR routes run and select the expected route
- [prepost-two-group] pool_sd=FALSE, smd_var=hedges_olkin: g and g_se on bonett/morris_dz/morris_dav are bit-exact (diff 0) with the per-arm sum of metafor::escalc SMCRH/SMCC/SMCRPH (vtype=LS) at n1=25/n2=40, r1=.6/r2=.45, heteroscedastic SDs; morris_drm matches the Caldwell-Vigotsky d_z*sqrt(2(1-r)) hand form with var 2(1-r)/n + g^2/(2n) (probe1_grid.R, probe1b.R)
- [prepost-two-group] pool_sd=FALSE, smd_var=borenstein: morris_drm and morris_dz are bit-exact with metafor SMCR/SMCC vtype=LS2; bonett/dav differ from metafor's SMCRH/SMCRPH 'LS2' because metafor's LS2 there is an n-based form without cmi^2, not J^2*LS -- the roxygen @param smd_var claims metafor equality only for hedges_olkin (probe1b.R)
- [prepost-two-group] pool_sd=TRUE, bonett, hedges_olkin, homoscedastic, n1=25/n2=40, r=.6: g_se bit-exact with Viechtbauer's published vi = 2(1-r)(1/n1+1/n2) + g^2/(2N) (probe1_grid.R)
- [prepost-two-group] pool_sd=TRUE, morris_dz, hedges_olkin: bit-exact with metafor::escalc(measure='SMD', vtype='LS') on the change scores (probe1_grid.R)
- [prepost-two-group] pool_sd=TRUE, all four branches x both smd_var: d, d_se, g, g_se reproduce the documented closed forms (df-weighted r_avg, pooled change SD, Bonett eq. 19 fourth-moment g^2 coefficient, Cousineau J df) at n1!=n2, r1!=r2 (probe1_grid.R)
- [prepost-two-group] Morris (2008) Table 5, all five Carlson & Schmidt studies read from data-raw/Pre post SMD/morris2007.pdf via pdftools: pool_sd=FALSE bonett g = d_ppc1 (0.74, 0.95, 1.81, 1.15, 0.51) and pool_sd=TRUE bonett g = d_ppc2 (0.77, 0.80, 1.20, 1.05, 0.44) exactly to 2 dp; the package variances follow Viechtbauer's/SMCRH large-sample form (equal to Viechtbauer's vi on study 3 where SD_pre = SD_post), not Morris's exact eq. 16/25, which the .pooled_pre_post_to_smd docblock and tests_save/checked/test-EXTERNAL-MORRIS-TABLE5.R document (probe8_morris.R, probe9_morris_var.R)
- [prepost-two-group] md from pre-post means: md = (post-pre)_exp - (post-pre)_nexp, md_se = sqrt(sd_change_exp^2/n_exp + sd_change_nexp^2/n_nexp) with the per-arm r (Cochrane 6.5.2.8 change-score SD), CI = md +/- qt(.975, N-2) md_se; d CI = d +/- qt(.975, N-2) d_se; md invariant to pool_sd and pre_post_to_smd (probe1_grid.R, probe4_ci_md.R)
- [prepost-two-group] es_from_paired_t default (cooper = morris_drm, borenstein): d = t*sqrt(2(1-r)/n) per arm, var_d = 2(1-r)/n + d^2/(2n), var_g = J(n-1)^2 var_d, d = d_exp - d_nexp, SE = sqrt of the sum; matches the Rd formulas; d and g CIs both use qt(.975, N-2) (probe2_paired.R)
- [prepost-two-group] es_from_paired_t and es_from_mean_change_sd agree to all printed digits on equivalent inputs (t = change/(sd/sqrt(n))) for morris_drm and morris_dz under both smd_var, including the r/z/logor conversions (probe2_paired.R)
- [prepost-two-group] es_from_paired_t_pval: p -> |t| via qt(p/2, n-1, lower.tail=FALSE), two-sided; reproduces es_from_paired_t exactly when both arms move the same way; the F-test p for F(1, n-1) equals the two-sided paired-t p, so es_from_paired_f_pval's reading is right (probe2_paired.R)
- [prepost-two-group] Per-arm direction columns reverse_paired_t_pval_{exp,nexp}, reverse_paired_f_{exp,nexp}, reverse_paired_f_pval_{exp,nexp} are honoured end to end through convert_df() + summary(): nexp flag gives 1.7416 = es_from_paired_t(t1, -t2); exp flag -1.7416; both flags -0.9416; NA treated as FALSE; combine correctly with the global reverse_* flag under measure d and g; listed in data_extraction_sheet(); the documented opposite-direction bias (2|d_nexp|) is reproduced without the flags (probe2b_convert.R, probe2c_convert.R)
- [prepost-two-group] Scalar recycling of n_exp/n_nexp, r_pre_post_exp/nexp, SDs and CI bounds against a vector FIRST argument is exact on es_from_means_sd/se/ci_pre_post, mean_change_sd/se/ci/pval, paired_t, paired_t_pval, paired_f (all.equal TRUE vs the full-length call); per-row vectors of pre_post_to_smd, smd_var and pool_sd select per row; NA in one row leaves the others intact; 1-row inputs return finite values on all 10 routes (probe3_vector.R, probe3b_vector.R)
- [prepost-two-group] An incompatible-length per-arm direction flag errors through .arm_direction_flag() rather than recycling silently (probe3b_vector.R)
- [prepost-two-group] es_from_mean_change_ci / es_from_means_ci_pre_post convert a CI to an SE with qt(.975, n-1), as the Rd of es_from_means_ci_pre_post states; a t-built CI reproduces the SD route exactly, consistent with the endpoint es_from_means_ci convention (probe4_ci_md.R)
- [prepost-two-group] reverse_means_pre_post flips md, d, g, r, z, logor and swaps/negates every CI bound consistently; reverse_paired_t likewise on d and g CIs (probe4_ci_md.R, probe2_paired.R)
- [prepost-two-group] E6 (mixed SMD standardizers) fires on endpoint + morris_dz rows, is silent under the default bonett, honours a per-row pre_post_to_smd column (a morris_drm mean-change row is classed raw-score, a morris_dz paired_t row change-SD); E7 fires only under pool_sd = TRUE, on paired t/F rows, with the two documented messages (with and without pooled-capable rows); measured: pool_sd = TRUE changes the mean_change_sd row (0.3655 -> 0.2606) and leaves the paired_t row untouched (0.2774 both), which is exactly what E7 assumes (probe5_E6E7.R)
- [prepost-two-group] convert_df(pre_post_to_smd = 'cooper') is accepted on the means routes (.validate_pre_post_to_smd maps it to morris_drm), as a scalar and as a per-row column value (probe7_alias_rguard.R)
- [prepost-two-group] Under convert_df an out-of-range r_pre_post (1.5) is voided by V11, refilled with the default and flagged [INVALID] + [INFO], so the md_se defect filed here is unreachable from the pipeline (probe7_alias_rguard.R)
- [prepost-two-group] measure = 'md' through convert_df: a mean-change row gives md = 2, se = sqrt(sd1^2/n1 + sd2^2/n2) = 0.5733 (r-free, as the mean_change Rd states) (probe8_morris.R)
- [prepost-two-group] Archived pins tests_save/checked/{test-EXTERNAL-MORRIS-TABLE5, test-morris-deshon, test-PAIRED-STATS, test-PAIRED-MEANS, test-PAIRED-MC, test-pool-sd, test-EXTERNAL-PAIRED-MEANS, test-EXTERNAL-PAIRED-MC}.R: 0 failures, 638 assertions passed on the current tree
- [ancova] All 14 ANCOVA routes (md_sd, means_sd, pooled_adj, pooled_crude, md_se, md_ci, md_pval, ancova_t, ancova_f, ancova_t_pval, ancova_f_pval, etasq_adj, means_se, means_ci) return identical d, d_se, g, g_se, r, z, logor at exact covariate balance on an lm(y ~ grp + x) dataset (n = 60/60, rho = 0.5); reference d = md/(s_res/sqrt(1-R^2)) per Cooper eq. 12.24 (probe1.R)
- [ancova] CLAUDE.md attenuation table reproduced exactly on the current tree at delta_x = 1, n = 60/60, rho = 0.5: md_sd 1.163539319, statistic routes 1.038941776 (ratio 0.892915 = 1/sqrt(1 + D/(1/n1+1/n2)) computed from lm's own SE), means_se 1.095963895 (ratio 0.941923) (probe1.R)
- [ancova] Cooper eq. 12.26 variance (n1+n2)(1-R^2)/(n1 n2) + d^2/(2(n1+n2)) is what every route emits (d_se^2 matched to 1e-10); eq. 12.24/12.26 and the J df = n1+n2-2-q rule confirmed from the extracted text of data-raw/ANCOVA to SMD/PDF_cooper_ancova.pdf (cooper.txt)
- [ancova] compute.es a.tes / a.fes / a.pes / a.mes (R = 0.5, q = 1, dig = 10): d and var.d identical to 1e-9 with es_from_ancova_t / _f / _t_pval / _means_sd_pooled_adj; var.lOR identical; lipsey_cooper r and var.r identical (0.5042455 / 0.003181181). g differs in the 6th decimal only because compute.es uses the 1 - 3/(4df-1) approximation of J; the d CI differs because compute.es uses z where metaConvert uses qt(df = N-2-q) (documented convention) (probe2.R)
- [ancova] smd_var = 'hedges_olkin' on an adjusted route: g_se^2 = (1-R^2)(1/n1+1/n2) + g^2/(2N) and d_se^2 = that / J(N-2-q)^2, as documented (probe2.R)
- [ancova] Cooper p. 230 worked example: S_within = 5.5/sqrt(1-0.49) = 7.7015, d = 0.3895 reproduced by es_from_ancova_md_sd; tests/testthat/test-ancova-route-equivalence.R passes on the current tree
- [ancova] convert_df routing: ANCOVA estimates land only in *_adjusted columns (info_used_adjusted = ancova_means_sd), crude columns come from means_sd; long format tags adjusted_input = TRUE; split_adjusted = FALSE selects the crude route first; selection_auto = 'adjusted' selects ancova_means_sd; verified for measure d, g, md, r, z, or (probe2.R)
- [ancova] Adjusted hierarchy in ?convert_df (roxygen L200-212, man/convert_df.Rd:314) matches the assembled order L17 > L19a > L20a > L19b > L18 > L20b > L22; the stale-Rd finding of the 2026-08-28 audit is fixed
- [ancova] Reverse flags: reverse_ancova_t / _f / _t_pval / _f_pval / reverse_etasq_adj / reverse_ancova_md / reverse_ancova_means each flip only their own route through convert_df; reverse_etasq does NOT flip etasq_adj; 1-row inputs work on every route (probe2.R)
- [ancova] Vectorisation: scalar reverse recycles; length-mismatched reverse errors; rows with NA inputs return NA without contaminating neighbours (probe2.R)
- [ancova] cov_outcome_r handling: negative r gives the same result as +r (only R^2 used); NA / absent -> row NA with V22 [UNUSUAL]; |r| = 1 -> V34 [INVALID] + NA; 1.5 -> V11 [INVALID] + NA; correct_inputs = FALSE preserves the value and additionally flags the zero SE (probe2.R, probe3.R)
- [ancova] Input guards: negative/zero ancova_md_sd, ancova_md_se, ancova_mean_sd_pooled, mean_sd_pooled -> NA; p = 1 on ancova_md_pval -> NA, p = 1 on ancova_t_pval -> d = 0; transposed ancova_md CI handled; transposed per-arm CI in means_ci gives the same result (enters squared); n_cov_ancova = 0 supported (probe2.R, probe3.R)
- [ancova] A6 does not false-fire on adjusted rows with q = 12 or q = 16 at N = 30 (d, g, md) because it subtracts n_cov_ancova from the t df (probe3.R, probe4.R)
- [ancova] D2 does not false-fire on a mixed-R adjusted pool (five R = 0.3 rows plus one R = 0.95) (probe3.R)
- [ancova] es_selected = minimum/maximum/hierarchy and main_es = FALSE select among adjusted routes only; per-method d values in the metaConvert object match hand-computed Cooper 12.24 / table 12.3 values (probe5.R)
- [correlations-regression] es_from_pearson_r: r_se = (1-r^2)/sqrt(n-1) and z_se = 1/sqrt(n-3) bit-identical to metafor::escalc(measure = 'COR') and ('ZCOR') at n = 5, 8, 50; r CI equals metafor ZCOR + transf.ztor and stays inside [-1, 1] at n = 5 (probe1_pearson.R)
- [correlations-regression] cor_to_smd = 'viechtbauer' with n_sample alone: g = metafor::conv.delta(transf = transf.rtod) output, d = g/J(n-2), SEs likewise, to 1e-12; with arms 20/80 entered as both arms, n_sample + n_exp, or n_sample + n_nexp all three equal conv.delta(transf.rtod, n1i = 20, n2i = 80); round trip d -> r -> g at 20/80 returns g = d0 exactly (documented transf.rtod-in-g convention) (probe1)
- [correlations-regression] cor_to_smd = 'cooper': d = 2r/sqrt(1-r^2), se = sqrt(4 r_se^2/(1-r^2)^3) exact vs Mathur & VanderWeele 2020 eq 1.1 (probe1)
- [correlations-regression] cor_to_smd = 'mathur': omitted unit_type, 'raw_scale', 'value' and NA all give the raw-unit d (0.2887 at r = .5, sd_iv = 2, increase 1), 'sd' gives 0.5774; SE = |d| sqrt(1/(r^2(n-3)) + 1/(2(n-1))) exact vs eq 1.2; the 2.0.1 unit_type default fix holds on all seven entry points incl. per-row NA cells in convert_df (probe1, probe4)
- [correlations-regression] reverse_* flags flip d/g/r/z/logor and swap the CI correctly on pearson_r, fisher_z, spearman_rho, pt_bis_r, pt_bis_r_pval, linreg_t / linreg_b_pval (sign from b), beta_std; fisher_z round trip z -> r -> z exact (probe1, probe2, probe3, probe7)
- [correlations-regression] Scalar recycling: vector ES with length-1 n_sample / n_exp / n_nexp / sd_dv / n_covariates populates every row of d, g, r, z and their SEs on es_from_pearson_r, es_from_pt_bis_r, es_from_spearman_rho, es_from_beta_std, es_from_linreg_t; 1-row inputs fine on all routes (probe1 sec G)
- [correlations-regression] es_from_spearman_rho: r_p = 2 sin(pi/6 r_s) (Rupinski & Dunlap 1996); r_se = delta method carrying the Bonett & Wright 2000 (1 + r_s^2/2) factor, exact vs hand formula; 20,000-rep MC at rho = .5, n = 100: empirical SD(r_p) 0.0818 vs formula 0.0826 (the plain Pearson form 0.0754 would understate); z_se = r_se/(1-r^2); r CI = tanh(z CI) (probe2)
- [correlations-regression] es_from_spearman_rho propagation: d_se, g_se and logor_se on the viechtbauer AND cooper paths equal the pearson_r route's SEs scaled by r_se_delta/r_se_pearson; mathur SEs untouched, as documented; n_exp/n_nexp-only call gets the same delta SEs as the n_sample call (probe2)
- [correlations-regression] es_from_pt_bis_r: d = r sqrt(h)/sqrt(1-r^2), h = df(1/n1+1/n2), identical to the t identity d = t sqrt(1/n1+1/n2) with t = r sqrt(df)/sqrt(1-r^2) (esc::esc_rpb differs by sqrt(N/(N-2)), its large-sample form); default d_se = LS2; smd_var = 'hedges_olkin' g_se = sqrt(1/n1+1/n2+g^2/2N); output r = metafor::transf.rpbtorbis(r_pb, p) (biserial, the documented smd_to_cor default) (probe2)
- [correlations-regression] es_from_pt_bis_r_pval: t = qt(p/2, df, lower.tail = FALSE) reproduces the pt_bis_r route's d and d_se exactly from the matching two-sided p; p = 1 kept as t = 0 (probe2, probe7)
- [correlations-regression] es_from_beta_std / es_from_beta_unstd: reproduce the raw-data pooled-SD Cohen's d of a simulated binary-predictor OLS fit exactly (0.56047) and equal esc::esc_beta / esc::esc_B in d and se; non-positive sd_dv -> NA (guard present); |beta_std| > 1 -> NA with warning. The route is the binary-predictor sd-rescaling, not Peterson & Brown 2005, and the roxygen never claims Peterson-Brown (probe3)
- [correlations-regression] es_from_linreg_t: rp = t/sqrt(t^2 + (n - q - 2)) = metafor PCOR (mi = q + 1); rp_se^2 = (1 - rp^2)^2/(n - q - 2) = van Aert & Goos 2023 eq 5, the recommended Olkin-Siotani/Anderson estimator (reproduces their Table 1 s1^2 = 0.0990 for ID 10, N = 14, rp = -.070) -- note metafor 5.0-1 PCOR uses (1-r^2)^2/(n - m) = df + 1; zp_se^2 = 1/(n - q - 3) = metafor ZPCOR exactly; Aloe & Thompson 2013 Cole 2004 (t = 6.19, n = 232, q = 6) -> rp = 0.382 (probe3)
- [correlations-regression] es_from_linreg_b_se / _ci / _pval reproduce es_from_linreg_t exactly from the matching se / t-based CI / two-sided p; transposed CI neutralised; negative linreg_b_se -> NA; non-positive residual df -> NA with warning (probe3)
- [correlations-regression] es_from_logreg_t: logor_se = |log(OR)/t| and the whole row equals es_from_or_se(or, logor_se = log(or)/t); t sign ignored for the SE, direction from the OR; reverse flips; rr branch logrr_se = |log(RR)/t|; vector OR with scalar t recycles; t = 0 -> se Inf (A1 catches it), or = 1 with t != 0 -> se NA (probe10_logreg.R)
- [correlations-regression] .smd_to_cor viechtbauer: r and r_se^2 bit-identical to metafor::escalc(measure = 'RBIS') at 30/70, 10/90, 50/50; z_se^2 = 1/(N-1) exactly; lipsey_cooper r = esc::convert_d2r point estimate and r variance = Borenstein eq 7.6 a^2 v/(d^2+a)^3 (esc's v/(v + a) is the non-textbook one) (probe7_edges.R)
- [correlations-regression] convert_df pipeline: pearson_r / spearman_r / pt_bis_r / beta_std / linreg_t rows produce the route values under measure r/z/d/g/rp/zp with no spurious A6/B/C/D flags on correct data; per-row cor_to_smd and unit_type columns honoured, blank cor_to_smd cells fall back to the global default; rp/zp are unreachable from measure r/z/d/g/or and a linreg_t row's r/z columns never reach an r pool; D1 min_dev now includes rp/zp (internal_flags.R:3535-3536, closing the 2026-08-28 audit item); n_covariates blank -> NA with guidance naming it; n_exp/n_nexp without n_sample is filled before the linreg routes run (probe4, probe6, probe9)
- [correlations-regression] V11 catches pearson_r / spearman_r outside [-1, 1] and NAs them with an [INVALID] flag; pearson_r = 1 in the pipeline is caught by C2 'SE is zero' (probe7, probe8)
- [correlations-regression] man/es_from_pearson_r.Rd, man/es_from_linreg_t.Rd, man/es_from_spearman_rho.Rd are in sync with the roxygen on the tanh CI, the (1 + r_s^2/2) factor and the unit_type default
- [user-input-route] d + se: d/d_se kept, g = d*J(n1+n2-2), g_se = d_se*J, logor = d*pi/sqrt(3); user d slot keeps the z-based CI, converter g slot t-based (hand formula; esc::hedges_g differs only by its 3/(4N-9) approximation of J)
- [user-input-route] d + CI and CI-only: se = width/3.92, es = midpoint, g identical to the es + se entry (hand formula)
- [user-input-route] g + se with both arms: d = g/J(n1+n2-2), d_se = se/J, g and g_se returned unchanged; no-n case keeps g/se with J = 1 as documented (hand formula)
- [user-input-route] md + se with arms: d = md/(md_se/sqrt(1/n1+1/n2)), g identical to es_from_md_se(); md slot keeps the z-based CI; no-n passthrough of md/md_se (es_from_md_se reference)
- [user-input-route] mdw/dw/gw: mirrors into md/d/g; dw->gw and gw->dw use the paired J(n-1) from n_exp or n_sample; dw->r is NA as documented in the @note (hand formula)
- [user-input-route] or/logor: es+se (log scale kept), es+CI (SE from log bounds, log bounds restored), CI-only (geometric centre), es+se+CI (SE kept, CI restored); upper-case 'OR' accepted; d = logor*sqrt(3)/pi and identical to es_from_or_se() (hand formula)
- [user-input-route] rr/logrr, irr/logirr, hr/loghr: ES on the log scale, SE from log bounds, CI-only = geometric centre; convert_df shows the natural es with the log se and exp() bounds; es-only irr/hr -> NA (hand formula)
- [user-input-route] rd + se: nnt = 1/rd, nnt_se = rd_se/rd^2, NNT CI = inverted RD CI; rd -> logor/logrr with baseline_risk identical to es_from_rd_se() (package reference + hand formula)
- [user-input-route] nnt + se: rd = 1/nnt, rd_se = se/nnt^2, nnt/nnt_se kept, RD-inverted CI (hand formula)
- [user-input-route] r + se: z = atanh(r), z_se = r_se/(1-r^2), r CI = tanh(z CI); r + Fisher CI: z_se = 1/sqrt(n-3) read at the bounds, r CI verbatim, z CI = atanh(bounds); CI-only r = tanh(z centre); d identical to es_from_pearson_r() when r_se = (1-r^2)/sqrt(n-3) is entered with n_sample only (hand formula, es_from_pearson_r reference)
- [user-input-route] z + se and CI-only: r = tanh(z), r_se = z_se*(1-r^2), z = midpoint, z_se = width/3.92 (hand formula)
- [user-input-route] Passthrough: prop/logvr/logcvr/rp/zp pass through under defaults; alpha/icc/omega refused (NA + warning) under bonett and allowed under raw; prop refused under logit; through convert_df too (.user_passthrough_blocked contract)
- [user-input-route] Three-row mixed-type call (d/or/r) dispatches per type with correct row alignment; es_from_user_adj() returns identical numbers; a diff of the crude and adjusted bodies after name normalisation shows only comment differences (no code asymmetry)
- [user-input-route] A6 fires on an OR entered with a natural-scale SE beside its CI (expected 1.568, actual 0.784) and is silent on user d/md with z-based or t-based CIs at n = 8/8 and on a user r Fisher CI (CLAUDE.md A6 user-row convention)
- [user-input-route] Deprecated 'measure' alias warns and is honoured; the 'SE may be on the natural scale' warning is restricted to OR/RR > 1 and stays silent on a protective OR 0.5 with se 0.1 (AUDIT-2026-08-28 resolution)
- [user-input-route] OR + log SE without sample sizes: d/r/z produced, g NA (J undefined) - consistent with es_from_or_se(); with n 40/40 g = 0.3784637 matches es_from_or_se() and log(2)*sqrt(3)/pi*J(78)
- [user-input-route] Per-row or_to_cor/smd_to_cor/cor_to_smd columns reach the route as merged columns subset by row index (tests/testthat/test-audit-user-input.R:173; not re-derived here)
- [convert-df-wiring] Argument-to-column mapping of all 90 es_from_*/es_variab_from_* call sites in convert_df(), checked by parsing main_convert_df.R and comparing each call's names against formals(): every named argument matches a formal, no n_exp/n_nexp swap, and the only arg-name != column-name pairs are 10 intentional ones (pre_post_to_smd_restricted, yates_chisq_vec, .or_pval_usable, reverse_etasq_adj, icc_agreement_se, measure). Reference: formals() of each route. (p1_args.R, p2_map.R, p25_exprs.R)
- [convert-df-wiring] Positional arguments in the two calls that use them (es_from_or_ci(or=, or_ci_lo, or_ci_up, ...) and es_from_paired_f(paired_f_exp, paired_f_nexp, ...)) land on the intended formals under R's matching rules. Reference: formals() order. (p25_exprs.R)
- [convert-df-wiring] All 93 exported es_from_*/es_variab_from_* routes are genuinely called inside convert_df() (AST walk, not text match), and every extraction-sheet column a route can consume is passed to it. The one apparent gap, es_from_rr_pval receiving reverse_rr = reverse_rr_pval, is an intended partial match and flips the sign correctly. (p26_unpassed.R, p27_rev.R, p31/p32)
- [convert-df-wiring] Hierarchy lists: for all 26 measure strings the es_selected='auto' branch and the non-auto branch produce IDENTICAL element sets AND identical order; lengths match the expected_length guard (76 / 9 / 5 / 3 / 2). Reference: running convert_df in both modes and comparing names(). (p3_hier.R)
- [convert-df-wiring] All 76 list elements for measure='g' carry a unique, non-NA info_used, so hierarchy selection is unambiguous; only 4 list names are empty (the four unnamed list() wrappers plot_raw_L21, plot_adjusted_L22, user_raw_L23, es_user_adj_L24), which is cosmetic. (p4_names.R)
- [convert-df-wiring] Selection traceback: for 12 measures over the full 170-row df.haza (1534 selected estimates), summary()'s es/se/es_ci_lo/es_ci_up are bit-identical to .extract_es() applied to the frame named by info_used, in both the crude and the adjusted column. Reference: the package's own route frames. (p36b_traceback.R)
- [convert-df-wiring] Hierarchy rank correctness: for measures g/md/or/r over df.haza, the route selected is always the FIRST route of the effective ordering (crude and adjusted resolved separately) that has a non-NA value and SE for that row — 0 mismatches in 680 comparisons. (p38_rank.R)
- [convert-df-wiring] es_selected='minimum'/'maximum' pick exactly the row-wise min/max of the available routes and carry that route's SE, CI and info_used; hand-checked against the four route frames (means_sd 0.987, student_t 0.765, cohen_d 0.543, hedges_g 1.900). (p35_minmax.R)
- [convert-df-wiring] Per-row method columns are honoured and NA falls back to the scalar argument for smd_var, smd_denom, pre_post_to_smd (endpoint pre/post, mean-change and single-group routes), or_to_cor, smd_to_cor, cor_to_smd and yates_chisq. yates was verified against metafor::conv.2x2(correct=TRUE/FALSE) at n=437 where the reconstruction actually differs (logOR 0.6985 vs 0.6520). (p6_perrow.R, p9_yates2.R)
- [convert-df-wiring] icc_type per-row gives identical es and se, as CLAUDE.md documents ('icc_type has no effect on the estimate or the SE'). (p6_perrow.R)
- [convert-df-wiring] Invalid per-row method values (a typo in a smd_var / smd_denom / pre_post_to_smd / smd_to_cor / cor_to_smd / or_to_rr / rr_to_or / or_to_cor column) all raise a named stop(); unit_type warns and falls back, as documented. (p30_badmethod.R)
- [convert-df-wiring] Measure normalisation and exp forcing: measure='or' yields exp=TRUE and measure column 'or', with es = exp(es of measure='logor'), CI = exp(CI of logor), and an identical (log-scale) SE. Reference: internal identity. (p14_scale.R)
- [convert-df-wiring] rd / nnt sign: package rd = p_nexp - p_exp (documented control-minus-exposed), i.e. -1 x metafor::escalc(measure='RD'), with SEs bit-identical to metafor (0.07071068, 0.08944272, 0.07745967); nnt = 1/rd exactly. Reference: metafor 5.0-1. (p14_scale.R)
- [convert-df-wiring] prop under raw / logit / freeman_tukey through convert_df+summary matches metafor escalc PR / PLO / PFT to 7 significant digits, including the boundary continuity correction. Reference: metafor 5.0-1. (p14_scale.R)
- [convert-df-wiring] alpha and omega under each *_to_es: bonett matches metafor escalc(measure='ABT') up to the documented sign flip; hakstian_whalen is bit-exact with escalc(measure='AHW') (0.4152 / 0.53584); raw returns the coefficient. The es_summary label names the analysis scale in every case. Reference: metafor 5.0-1. (p21_hr_rel.R)
- [convert-df-wiring] measure='hr' user-input-only path: es on the natural HR scale, SE on the log scale, CI = exp(log(hr) +/- 1.96*se) when the SE is given, and se = (log(ci_up)-log(ci_lo))/(2*1.96) = 0.1588115 when only the CI is given; a bare HR with no uncertainty returns NA. Reference: hand-coded Wald identity. (p21_hr_rel.R)
- [convert-df-wiring] mdw / dw / gw single-group pre-post: mdw = post - pre with SE = SD_change/sqrt(n); hand check sqrt(2^2 + 2.5^2 - 2*0.8*2*2.5)/sqrt(30) = 0.27386 matches. (p29_mdw.R)
- [convert-df-wiring] Determinism: shuffling the 170 rows of df.haza and matching back on a unique key gives byte-identical values in EVERY summary column except flags_crude/flags_adjusted, whose only difference is the row-number reference inside the Category-H duplicate-study_id message (by design). (p12b_det.R)
- [convert-df-wiring] main_es = FALSE row expansion keeps es/se aligned with the right study: 25 studies x 2 routes each with a distinct identifiable value; all 50 rows carry the value belonging to their own row_id/study_id despite the merge()-based reshape and character row_id keys. (p23_mainfalse_align.R)
- [convert-df-wiring] Edge inputs: a 1-row data.frame works; a 0-row data.frame and a non-numeric value in a numeric column raise clear, named errors; a data.frame with only study_id and one with an all-NA extra column both run clean. (p11_edge.R)
- [convert-df-wiring] Column-name collisions between the user's data and internal names (es, se, es_crude, se_crude, value, info_used, measure, row_id, dispersion_es, all_info, blank) do not corrupt selection or the internal merges. (p20_collide.R)
- [convert-df-wiring] Combination sweep: 8 measures x split_adjusted x wide/long x main_es x es_selected(auto/min/max) = 144 runs of summary(convert_df(df.haza[1:40,])) — no error, no crash. (p13_combo.R)
- [convert-df-wiring] digits rule: .round_numeric_cols() rounds only overlap_min_max, diff_min_max, dispersion_es and the min_es_*/max_es_* diagnostics; es, se, es_ci_lo and es_ci_up are deliberately absent, so the analysis columns come back at full precision. (code read + column list)
- [convert-df-wiring] Wide vs long agreement on the numbers themselves: crude es, crude se and adjusted es in the long format equal their wide-format counterparts exactly for df.haza[1:60,]; only the flags differ (see finding 1). (p16_long.R)
- [convert-df-wiring] No .extract_es() target measure has a frame carrying the point-estimate column without its _se/_ci_lo/_ci_up companions, so the missing else-branch for measure='omega' and the CI-column assumptions in that function are unreachable in practice. (p37_cols.R)
- [flags-tier2-a] A6 is silent on correct package rows for every construction probed: d/g/md/r from means_sd, md from md_sd (pooled df), Glass rows under smd_denom='control', raw prop incl. a clamped bound, or/rr from a 2x2 under exp=TRUE, mdw/dw/gw pre-post single group, pearson_r and fisher_z, and user rows with z-built and t-built CIs (ref: end-to-end summary(flags=TRUE), p1_a6.R).
- [flags-tier2-a] A6 fires on an SE corruption of x1.1 to x2 for every construction above except package `r` rows, whose documented dead band comes from accepting the 1/sqrt(n-3) Fisher width that does not involve the row's SE (ref: p1b_a6_sens.R, CLAUDE.md 'Correlation intervals are back-transformed everywhere').
- [flags-tier2-a] A6 on package r rows fires at a CI half-width corruption of x1.3 (n=10) and x1.1 (n>=40) and is silent inside that band -- exactly the x0.80-x1.30 / x0.90-x1.10 window CLAUDE.md documents (ref: p1c_a6_ci.R).
- [flags-tier2-a] A6's log-ratio branch reproduces CLAUDE.md's own worked example verbatim: an OR entered as user_es_crude=2.0, user_se_crude=0.6, CI [1.4, 2.85] gives 'CI width inconsistent with SE: expected 2.352, actual 0.711' (ref: p1_a6.R).
- [flags-tier2-a] A1-A5 each fire once and only once on Inf/NaN es, Inf/NaN se, negative se, inverted CI and es-outside-CI (ref: direct .flag_numeric_integrity calls, p5_C.R).
- [flags-tier2-a] Zero A6 fires across 1013 package-computed route-rows of df.haza at measure d/g/md/r under main_es=FALSE; the implied critical value width/(2*se) matches qt(.975, N-2) to <=0.25% on every d/g route and lies inside the P6 Welch band on every md route (ref: p9_crit_scan.R).
- [flags-tier2-a] Zero A/B/C/F [INVALID] or [DISCORDANT] tokens over 875 package route-rows on a synthetic 7-sample-size grid (6+6 to 400+400) across 21 measures d,g,md,r,z,or,rr,irr,nnt,rd,prop,alpha,icc,omega,dw,gw,mdw,rp,zp,logvr,logcvr (ref: p11_grid.R).
- [flags-tier2-a] B3/B5/B6/B6b rate-scale gating works: es_from_cases_time rows with NNT = 0.053 and RD = 19 (events per person-time) draw no risk-scale [INVALID] (ref: p4_nnt.R, p10_userirr.R).
- [flags-tier2-a] B5's 1-1e-8 relative tolerance behaves on both branches: a 1e-9 relative deviation below the floor is silent and 1e-6 fires, on the risk floor 1/BR and on the person-time floor 1/rate (ref: p4_nnt.R, direct .flag_bounds_violations calls).
- [flags-tier2-a] B5 sidedness is right: a harm NNT of -5 at baseline_risk 0.05 is silent (floor 1/(1-BR) = 1.05) while a benefit NNT of 15 fires against 1/BR = 20 (ref: p4_nnt.R).
- [flags-tier2-a] B7/B7b/B8/B8b scale awareness verified across alpha_to_es and icc_to_es in {bonett, raw, hakstian_whalen}: the Bonett es>0 branch fires only on a negative coefficient, the raw es>1 branch on alpha>1, and the raw Wald-CI-escape branch on a CI upper of 1.009 (ref: p3_bc_reliability.R, f1_omega_b7b.R).
- [flags-tier2-a] C5 is scale-correct: identical 'Large log OR/RR/IRR/HR' text and |value| under measure='or' (exp=TRUE, natural es 150 -> 5.011) and measure='logor' (exp=FALSE, es 5.011) (ref: p5_C.R).
- [flags-tier2-a] C7/C8/C9 compare on the coefficient scale: alpha=0.995 reads as 'Near-perfect alpha: 0.995' under bonett/raw/hakstian_whalen, icc=0.995 under bonett/raw, omega=0.995 under bonett/raw/hakstian_whalen, and a negative coefficient never reads as near-perfect (ref: p3_bc_reliability.R).
- [flags-tier2-a] .to_reliability_scale round-trips the bonett log(1-a) and hakstian_whalen 1-(1-a)^(1/3) forward transforms to 1.1e-16 and matches the routes' own emitted values exactly (ref: p12_relscale.R).
- [flags-tier2-a] C6 uses the n_sample column that convert_df fills from n_exp+n_nexp, so it fires at N=8 with or without an explicit n_sample, and honours a raised n_min (ref: f7_c6.R, p5_C.R).
- [flags-tier2-a] C10 fires at a 20:1 arm ratio for g and is silent at 1:1 (ref: p5_C.R).
- [flags-tier2-a] F1's (1-r^2) scaling never false-fires: over N in {10,30,100,400,1000} x r in {0.1..0.99} the metafor COR SE (1-r^2)/sqrt(n-1) always exceeds the floor 0.3(1-r^2)/sqrt(N) (ref: p6_F.R).
- [flags-tier2-a] F2's r/z ceiling max(0.6, 4/sqrt(N)) sits above the largest attainable r SE (1/sqrt(N-1) at r=0) for every N >= 4, so it cannot false-fire on correct correlations (ref: p6_F.R).
- [flags-tier2-a] F3 is applied to loghr/logirr only and never to logor/logrr, verified over an SE grid at N in {10,40,100,400} (ref: p6_F.R).
- [flags-tier2-a] flag_options validation: character, NA, length-2 and length-0 values warn by name and fall back to the default; an explicit NULL is silently treated as 'use the default'; a misspelled name warns separately; Tier-1-only and both-tier options passed to summary() emit their documented warnings (ref: p7_opts.R). The two exceptions are filed as findings.
- [flags-tier2-a] The exp attribute is derived entirely from measure inside convert_df (or/rr/irr/hr at R/main_convert_df.R:736-749), so A6's 'skip when exp and not a log-ratio' branch is unreachable rather than a live skip (ref: source read).
- [cross-route-consistency-continuous] (1) Two-group endpoint, 27 scenarios (n1/n2 in {20,60,37}x{20,45,113} x true d in {0,0.5,-1.2}): d, g, d_se, g_se, r, z, logor agree to <=4e-15 across means_sd, means_se, means_ci, means_sd_pooled, md_sd, md_se, md_ci, md_pval, student_t, pt_bis_r, cohen_d, hedges_g and plot_means (SD/SE/CI variants). Reference = es_from_means_sd on the same simulated sample. [scratchpad 01_twogroup.R]
- [cross-route-consistency-continuous] (1) All 24 numeric output columns (d/g/r/z/logor point estimate, SE and both CI bounds, plus md) compared across 15 two-group routes over 9 n1/n2 combinations: max deviation 3e-15 apart from the documented Welch-vs-pooled md CI. [11_allcols.R]
- [cross-route-consistency-continuous] (1) Sign loss on the unsigned routes (student_t_pval, anova_f, anova_pval, etasq, pt_bis_r_pval) occurs on exactly the negative-d scenarios and nowhere else; |d| is identical. This is the documented reverse_* convention, not a defect.
- [cross-route-consistency-continuous] (1) The md / md_se difference between es_from_means_sd (Welch) and es_from_md_* / means_sd_pooled (pooled) is exactly the documented convention: es_from_means_sd's md CI reproduces t.test(var.equal=FALSE)$conf.int to 12 digits and es_from_md_sd's reproduces t.test(var.equal=TRUE)$conf.int to 12 digits. The md point estimate is identical (0) across every md-producing route.
- [cross-route-consistency-continuous] (2) Pre/post single group, 18 scenarios x 4 pre_post_to_smd (bonett/morris_drm/morris_dz/morris_dav): d, d_se, d CI, g, g_se, mdw, mdw_se, mdw CI, r, z, logor agree to <=5e-15 across means_sd/means_se/means_ci_pre_post_single_group and (drm/dz) mean_change_sd/se/ci/pval_single_group and paired_t_single_group. Simulated correlated data; the identity sd_change = sqrt(sp^2+so^2-2 r sp so) verified exactly first. [02_prepost_single.R]
- [cross-route-consistency-continuous] (2/3) Two-group pre/post d equals single-group d(exp) - d(nexp) exactly, and its SE equals sqrt(se_exp^2 + se_nexp^2) exactly, under all four methods with unequal n and unequal per-arm r. [15_prepost_identity.R]
- [cross-route-consistency-continuous] (3) Pre/post two group, 8 scenarios x 4 methods x pool_sd in {FALSE,TRUE}: means_sd/means_se/means_ci_pre_post, mean_change_sd/se/ci/pval, paired_t, paired_t_pval, paired_f, paired_f_pval agree to <=8e-15 on d/g/SE/CI/md/r/z/logor under pool_sd=FALSE. Under pool_sd=TRUE only the four paired-statistic routes differ (they take no pool_sd argument) — the documented E7 per-arm fallback. [03_prepost_two.R]
- [cross-route-consistency-continuous] (3) pool_sd=TRUE under bonett + smd_var="hedges_olkin" reproduces Viechtbauer's 2(1-r)(1/n1+1/n2) + g^2/(2N) exactly (ratio 1.0000000000 at n=40/40 r=.6, 30/70 r=.6, 25/25 r=.3), as CLAUDE.md claims; pool_sd leaves the point estimate unchanged when both arms share the same SDs.
- [cross-route-consistency-continuous] (kernel) Under smd_var="hedges_olkin" all four pre/post branches are bit-exact with metafor::escalc — bonett=SMCRH, morris_dz=SMCC, morris_dav=SMCRPH, morris_drm=SMCR (the last under SD_pre==SD_post as documented) — on both g and its SE to 12 decimals. [14_identities.R]
- [cross-route-consistency-continuous] (kernel) The documented identity Var(d_rm) = 2(1-r) Var(d_z) holds exactly (ratio 1.000000000000 at r = 0.1/0.5/0.9) under smd_var="hedges_olkin"; borenstein vs hedges_olkin leaves d identical and scales the SE by J (0.98080445 at n=30).
- [cross-route-consistency-continuous] (4) ANCOVA at exact covariate balance (D=0), n=60/60 and n=40/90: all 16 routes (ancova_md_sd/se/ci/pval, ancova_means_sd/se/ci, means_sd_pooled_adj/crude, ancova_t/f/t_pval/f_pval, etasq_adj, plot_ancova_means SD & SE) agree on d, d_se, g, g_se to 10 significant digits against an lm(y ~ grp + x) fit. [04_ancova.R]
- [cross-route-consistency-continuous] (4) CLAUDE.md's ANCOVA attenuation table verified at delta_x=1, n=60/60, rho=0.5: measured 0.8929150560 for ancova_md_se/md_ci/md_pval/ancova_t/f/t_pval/f_pval/etasq_adj and 0.9419225261 for ancova_means_se/means_ci/plot_ancova_means-SE, matching the documented 0.892915 / 0.941923 and the closed forms 1/sqrt(1+D/(1/n1+1/n2)) and 1/sqrt(1+n_j D/4) to 9 decimals with D = (xbar1-xbar2)^2 / SS_x(within) = 1/118. [04b_D.R]
- [cross-route-consistency-continuous] (4) ANCOVA with 3 covariates, unequal arms (n=70/55) at exact covariate balance: all 12 routes agree to 10 digits on d/d_se/g/g_se, and the recovered d equals MD / sqrt(pooled raw within-arm variance) exactly — an independent check of the cov_outcome_r back-transformation with a multiple within-group R. [22_anc_multicov.R]
- [cross-route-consistency-continuous] (4) ANCOVA reduces exactly to the crude routes at cov_outcome_r=0, n_cov_ancova=0: ancova_means_sd==means_sd, ancova_md_sd==md_sd, ancova_md_se==md_se, ancova_t==student_t, ancova_f==anova_f, ancova_t_pval==student_t_pval, etasq_adj==etasq, cohen_d_adj==cohen_d, ancova_means_sd_pooled_crude==means_sd_pooled (max deviation 0 over 12 columns). [26_ancova_zerocov.R]
- [cross-route-consistency-continuous] (5) convert_df cross-format, two-group endpoint (18 formats as 18 rows from one simulated sample): measure g / d / r give identical es, se and CI to 1e-15 across all 18 routes; measure md agrees on the point estimate with the documented Welch/pooled SE split. [05_convertdf_two.R]
- [cross-route-consistency-continuous] (5) convert_df hierarchy with every two-group endpoint format in ONE row selects es_cohen_d (top of smd_list_L1) for g/d/r and means_sd for md, matching the documented SMD_post ordering; dispersion and diff_min_max are 0 and no flag fires. [07_hierarchy.R]
- [cross-route-consistency-continuous] (5) convert_df cross-format, pre/post single group (8 formats x 4 pre_post_to_smd x measures gw/dw/mdw): all agree to <=7e-14 where the method is available; under bonett/morris_dav the mean-change and paired-t rows fall back to morris_drm and convert_df prints an explicit note (documented). [06_convertdf_prepost.R]
- [cross-route-consistency-continuous] (5) convert_df pre/post two-group: within one row carrying pre/post means+SDs, change means+SDs and paired t, the three pre/post methods (es_means_sd_pre_post, es_means_change_sd, es_paired_t) return identical g and g_se and match the direct route calls to 10 digits under morris_drm and morris_dz. The endpoint route legitimately differs (different estimand) and outranks them per the documented SMD_post-before-SMD_paired hierarchy, raising quality flags. [19_pp2_methods.R]
- [cross-route-consistency-continuous] (5) Per-row `pre_post_to_smd` COLUMN in convert_df: every row reproduces exactly the ES and SE of a whole-dataset run at that method (10 rows, both methods, difference 0). [18_convertdf_pp2.R]
- [cross-route-consistency-continuous] (5) convert_df ANCOVA cross-format at exact covariate balance (15 formats incl. plot_ancova_means and cohen_d_adj): es/se/CI identical to 10 digits for measure g and d in the adjusted scope. [13_convertdf_ancova.R]
- [cross-route-consistency-continuous] (5) ANCOVA hierarchy under covariate imbalance is the documented one — ancova_means_sd (L19a) > ancova_md_sd (L20a) > ancova_means_se/ci (L19b) > ancova_t/f/t_pval/f_pval/etasq_adj (L18) > ancova_md_se/ci/pval (L20b) — and summary() selects the un-attenuated ancova_means_sd. [20_anc_hier.R]
- [cross-route-consistency-continuous] (smd_denom) es_from_means_sd with a MIXED smd_denom vector c("pooled","glass","glass_robust"), also with mixed smd_var / smd_to_cor / reverse_means, and with interleaved NA rows, reproduces per-row scalar calls exactly (difference 0, identical NA pattern) — the per-denominator loop preserves row order. Glass d = (m1-m2)/sd_nexp by hand; g and (under smd_var="hedges_olkin") g_se are bit-identical to metafor::escalc(measure="SMD1"). means_sd/means_se/means_ci agree to 2e-16 under each denominator. [12_smd_denom.R]
- [cross-route-consistency-continuous] (threading) smd_to_cor in {viechtbauer, lipsey_cooper} x smd_var in {borenstein, hedges_olkin}: all 18 two-group routes agree to 0 exactly under each combination, and each option demonstrably changes the output (r .5105 vs .3993; d_se .25012 vs .25261) so no route silently ignores it. [16_argthread.R]
- [cross-route-consistency-continuous] (vectorisation) 35 routes (two-group, pre/post single- and two-group, ANCOVA) return identical output for a length-3 vectorised call and three separate scalar calls on every numeric column. [08_vectorise.R]
- [cross-route-consistency-continuous] (recycling) 28 further routes (means_ci, md_ci/pval, all *_pval, plot_ancova_means, all 12 ANCOVA, all pre/post single- and two-group SE/CI/pval and paired t/F) recycle a length-1 n / r_pre_post / cov_outcome_r correctly; only es_from_means_ci is affected, by the es_from_means_sd root cause filed above. [21_recycle_all.R]
- [cross-route-consistency-continuous] (reverse) reverse_* on all 18 two-group routes is an exact negation of every point estimate plus an exact CI-bound swap (max deviation 0 on d/g/r/z/logor/md and their SEs and CIs). [23_reverse.R]
- [cross-route-consistency-continuous] (boundary) n1/n2 in {(2,2),(2,3),(1,10),(10,1),(3,3),(2,10)}: all eight two-group routes agree exactly on d, d_se, g, g_se; none errors and none diverges. [17_boundary.R]
- [cross-route-consistency-continuous] (fuzz) 300 random two-group scenarios (n 3-2000, arbitrary means/SDs, |d| up to ~5): 18 routes agree to <=2.2e-12 relative on d/g/r/z/logor and their SEs and CIs. The only non-agreements are the p-value routes at a p that underflows to exactly 0 (t = -127), which .pval_or_na documents as NA. [27_fuzz.R]
- [cross-route-consistency-continuous] (fuzz) 250 random pre/post single-group scenarios x 2 methods (n 4-1500, r in [-0.95, 0.95]): 8 routes agree to <=1.9e-12 relative on d/d_se/d CI/g/g_se/mdw/mdw_se/r/z/logor. [28_fuzz_pp.R]
- [cross-route-consistency-continuous] (fuzz) 150 random ANCOVA datasets at exact covariate balance (1-3 covariates, unequal arms, within-group R up to 0.92): 12 routes agree to <=2.5e-13 relative. [29_fuzz_anc.R]
- [cross-route-consistency-binary-cor] es_from_2x2 / es_from_2x2_sum / es_from_2x2_prop agree to <1e-6 on all 32 output columns over 6 tables (balanced, unequal arms, rare 5/500, high event rate, 25/100 vs 30/300, zero cell) — internal identity.
- [cross-route-consistency-binary-cor] es_from_or_se / es_from_or_ci / es_from_or_pval agree exactly on all 32 columns over the same 6 tables (only exception: the documented p = 1 -> NA guard of .pval_or_na) — internal identity.
- [cross-route-consistency-binary-cor] es_from_rr_se / es_from_rr_ci / es_from_rr_pval and es_from_rd_se / es_from_rd_ci / es_from_rd_pval agree exactly (same exception) — internal identity.
- [cross-route-consistency-binary-cor] es_from_chisq (Yates and non-Yates), es_from_chisq_pval and es_from_phi reproduce es_from_2x2 exactly on all 32 columns whenever n_cases/n_exp/n_sample are supplied; the sign non-identifiability of chi-square is documented in the roxygen of es_from_chisq.
- [cross-route-consistency-binary-cor] logOR, SE(logOR), logRR, SE(logRR), RD and SE(RD) from es_from_2x2 match the hand-coded Woolf and Katz formulas to machine precision on all 6 tables, including the +0.5 continuity correction on a zero-cell table.
- [cross-route-consistency-binary-cor] Randomised sweep of 200 2x2 tables (arms 30-600, event rates 2-95%): es_from_2x2, es_from_or_se, es_from_rr_se and es_from_rd_se reproduce logOR, logRR, RD (control-minus-exposed) and NNT = 1/RD to <1e-8 in every route — 3400 assertions, 0 mismatches; sign(RD) is always opposite sign(logOR).
- [cross-route-consistency-binary-cor] reverse_* flags: 167 signed-quantity checks over 27 routes (2x2, 2x2_sum, 2x2_prop, or, or_se, or_ci, or_pval, rr_se/ci/pval, rd_se/ci/pval, chisq, chisq_pval, phi, pearson_r, fisher_z, spearman_rho, pt_bis_r, pt_bis_r_pval, beta_std, beta_unstd, linreg_t, linreg_b_se/ci/pval) — every signed ES (d, g, r, z, logor, logrr, rd, nnt, rp, zp) exactly negates, every SE is unchanged, and every CI bound swaps to minus the other bound.
- [cross-route-consistency-binary-cor] Vectorisation: 26 binary/correlation/regression routes each give bit-identical output for a 3-row vector call and three separate 1-row calls, across all 16-32 output columns.
- [cross-route-consistency-binary-cor] Scalar recycling: pearson_r / fisher_z / spearman_rho / pt_bis_r / linreg_t / beta_std / or_se / rr_se / rd_se accept a length-1 n_sample, n_exp, n_nexp, sd_dv, n_covariates, margin or baseline_risk beside a length-3 estimate and give exactly the rep()-ed result; a per-row or_to_rr character vector matches the row-by-row calls; an NA row does not disturb its neighbours.
- [cross-route-consistency-binary-cor] convert_df(measure = "or"/"rr"/"rd"/"d"/"g"/"r"/"z"): the same 2x2 study entered as raw cells, arm sums, arm proportions, OR+SE, OR+CI, OR+p, RR+SE, RD+SE, chi-square or phi gives identical summary() es/se/CI across the routes that share a conversion family (10 input representations, agreement to 1e-9).
- [cross-route-consistency-binary-cor] or_to_rr option x margin-supply matrix (5 tables x 5 methods x 6 supply patterns): metaumbrella_cases, metaumbrella_exp and grant reproduce the true logRR to machine precision whenever their documented inputs are present, and return NA with the documented .msg_nonidentified_2x2 warning exactly when the two supplied margins are tied; "transpose" returns log(OR) by design.
- [cross-route-consistency-binary-cor] or_to_cor = "pearson" reproduces cos(pi/(1+sqrt(OR))); "digby" reproduces (OR^0.75-1)/(OR^0.75+1); "lipsey_cooper" reproduces d/sqrt(d^2 + N^2/(n1 n2)) with d the Cox transform; d is identical (Cox log(OR)*sqrt(3)/pi) under all four or_to_cor options.
- [cross-route-consistency-binary-cor] or_to_cor = "bonett" reproduces all three worked examples of Bonett & Price (2005) as printed (Ex1 f = 203/186/167/374 -> r .3332 se .0478 CI [.237,.424]; Ex2 4/6/1/89 -> .8312/.1077/[.488,.956]; Ex3 143/52/41/164 -> .7406/.0446/[.641,.817]).
- [cross-route-consistency-binary-cor] es_from_2x2 r/r_se/z/z_se are bit-exact with metafor::escalc(measure = "RTET") and ("ZTET") on 5 tables including the rare-event and OR = 1 cases.
- [cross-route-consistency-binary-cor] es_from_cohen_d(smd_to_cor = "viechtbauer")$r and $r_se are bit-exact with metafor::escalc(measure = "RBIS") on 4 configurations; the deliberate g/J asymmetry of the inverse cor_to_smd = "viechtbauer" is documented and simulation-justified in .cor_to_smd().
- [cross-route-consistency-binary-cor] es_from_pearson_r: r_se = (1-r^2)/sqrt(n-1) (metafor COR), z_se = 1/sqrt(n-3), r CI = tanh(z +- 1.96 z_se) — all reproduced to 1e-9; es_from_fisher_z agrees exactly with it.
- [cross-route-consistency-binary-cor] es_from_spearman_rho: r = 2 sin(pi/6 rho) (Rupinski & Dunlap 1996) and the Bonett-Wright delta SE reproduced by hand to 1e-6; its r CI is the back-transformed delta z interval.
- [cross-route-consistency-binary-cor] es_from_linreg_t / _b_se / _b_ci / _b_pval agree exactly on rp/zp and on every converted column for the same fitted lm; rp reproduces cor(x,y) exactly at 0 covariates and rp_se = sqrt((1-r^2)^2/df) (van Aert & Goos 2023 Eq. 5).
- [cross-route-consistency-binary-cor] Binary-predictor regression identity: on simulated two-group data (n = 50/50, 30/90, 15/15) es_from_means_sd, es_from_student_t, es_from_beta_unstd, es_from_beta_std, es_from_pt_bis_r and es_from_pt_bis_r_pval all return bit-identical d, d_se, g, g_se, r, r_se from the same fitted lm — six independent entry points.
- [cross-route-consistency-binary-cor] CI-to-SE inversion: es_from_or_ci / es_from_rr_ci / es_from_rd_ci recover the exact SE with qnorm(.975); es_from_linreg_b_ci recovers it with qt(.975, n - n_covariates - 2) and reproduces es_from_linreg_b_se bit-exactly at n = 20/100 and 0/2/5 covariates (a z-based inversion would have differed visibly).
- [cross-route-consistency-binary-cor] NNT CI discontinuity (Altman 1998) is applied identically by es_from_2x2, es_from_or_se, es_from_rr_se and es_from_rd_se: nnt_ci_lo/up are NA on exactly the routes whose own rd CI crosses zero (3 tables x 4 routes).
- [cross-route-consistency-binary-cor] es_from_phi / es_from_chisq / es_from_chisq_pval fallback with no margins: r, r_se, z, z_se, d, d_se, g, g_se identical to es_from_pearson_r() on the same coefficient, with the documented "R and Z are the phi coefficient itself" notice.
- [cross-route-consistency-binary-cor] rr_to_or = "grant" recovers the exact logOR from RR + baseline_risk alone; the default "metaumbrella" correctly declines without n_cases/n_controls, as documented.
- [cross-route-consistency-binary-cor] es_from_chisq with yates_chisq = TRUE fed the Yates chi-square recovers the same 2x2 (hence the same 32 outputs) as yates_chisq = FALSE fed the uncorrected chi-square, on 5 tables.
- [cross-route-consistency-binary-cor] es_from_2x2_prop rounds the implied cell counts to integers; the resulting small departure from the reported proportions is stated in its @details.
- [cross-route-consistency-binary-cor] Manual hierarchies with binary tokens ("2x2 > or_se > phi", "or_se > 2x2", "phi > chisq > 2x2", "rr_se > 2x2 > or_se") and es_selected = "minimum"/"maximum" all select the named route and return identical es/se on a row carrying every binary representation at once.
- [diff-committed-routes] es_from_2x2() risk difference and its SE, with and without a zero cell, match metafor::escalc(measure="RD") exactly (0.38095238 / 0.11215897 at 0/20/8/12; 0.20 / 0.13564660 at 5/20/8/12), sign convention aside; a double-zero table gives rd = 0 with vi = 0.00221358 matching metafor.
- [diff-committed-routes] es_from_cases_time() with a zero arm matches metafor::escalc(measure="IRR") (-3.367296 / 1.438390) and ("IRD") (0.14 / 0.03872983) exactly, i.e. the corrected counts feed both, as CLAUDE.md and NEWS claim.
- [diff-committed-routes] Pre/post kernel under smd_var = "hedges_olkin" is bit-exact with metafor: morris_dz == SMCC (0.68171249 / 0.20267922), morris_dav == SMCRPH (0.62252817 / 0.18132201), bonett == SMCRH (0.56809374 / 0.17178673), in yi and se.
- [diff-committed-routes] The identity Var(d_rm) = 2(1-r) Var(d_z) holds to 1e-16 through .single_group_pre_post_to_smd() after the .pre_post_var() refactor (0.0346499015 both sides at n=30, r=0.6).
- [diff-committed-routes] es_from_paired_t() rejects pre_post_to_smd = "bonett"/"morris_dav" with an explicit error, so the kernel refactor did not silently widen the menu (the commit's own claim), and morris_dz/morris_drm reproduce t/sqrt(n) and t*sqrt(2(1-r)/n).
- [diff-committed-routes] or_to_rr = "metaumbrella_cases"/"_exp" round-trip a 30/70/15/85 table back to metafor::escalc(measure="RR")'s logRR 0.69314718 and SE 0.28284271 exactly, and .rr_from_or_se()'s SE is exactly linear in the reported logor_se (doubling logor_se doubles logrr_se).
- [diff-committed-routes] .solve_2x2_from_or()'s snap rule: OR = 2 on margins 40/60, 30/70 keeps the exact root a = 15.5378 and does NOT snap to the 16/24/14/46 table (OR 2.19) the commit message names as the failure it fixed; an integer table reported at 2 dp (2.79) is recovered exactly. .count_decimals() floors at 1 decimal, which is what makes this work.
- [diff-committed-routes] es_from_pearson_r() r CI is the back-transformed Fisher-z interval at n = 5, 10, 40, 200 (matches tanh(atanh(r) +/- 1.96/sqrt(n-3)) to 1e-5); es_from_spearman_rho(), the user r/z branches and .contingency_to_cor()'s lipsey_cooper branch all use tanh(z CI) too -- no correlation route was left on the old symmetric Wald interval.
- [diff-committed-routes] .cor_to_smd("viechtbauer") now inverts at the study's own arm split (d = 0.6719 / 0.7273 / 0.8003 at 50/50, 20/80, 10/90) instead of a constant 0.6787, matching metafor::conv.delta(transf.rtod, n1i, n2i); r -> d -> r round-trips to 0.4028 against a target 0.4000 at every split.
- [diff-committed-routes] Vector-vs-scalar equivalence on 13 changed exported routes (paired_t, paired_t_single_group, means_sd_pre_post_single_group, icc, cronbach_alpha, omega, or_se, 2x2, cases_time, pearson_r, spearman_rho, phi, chisq): bit-identical rows for a 3-row vector call versus three scalar calls, including NA and degenerate rows.
- [diff-committed-routes] convert_df() whole-frame versus row-by-row on 40 rows of df.haza across measures g/r/z/or/rr/nnt/rd/md/d/logor, and on all of df.psychom across alpha/icc/omega: zero numeric mismatches (only row_id differs) -- no recycling or ifelse-length bug survives in any changed route.
- [diff-committed-routes] tools::checkDocFiles() plus a formals-vs-\usage/\item scan over every exported function: 0 mismatches, so the new smd_var / alpha_se_source / omega_se_source / icc_se / icc_ci_* / agreement_se arguments are all documented and present in \usage.
- [diff-committed-routes] metaumbrella 1.3.0's .format_effsize() calls every metaConvert route with NAMED arguments (inspected via lazyLoad of the installed package), so inserting smd_var into the middle of 17 exported signatures breaks no downstream positional call.
- [diff-committed-routes] NEWS 2.0.1 claims verified numerically: mean_change_sd at r = 1 under morris_dz returns a finite d = 0.4; per-row pre_post_to_smd is honoured by the mean-change route (dz 0.4 vs drm 0.2529822 at r = 0.8); viechtbauer biserial saturation at d = 3 returns z = NA with the documented message; cor_to_smd = "mathur" now applies the default unit_type; or_pval = 1 gives se = NA; n_sample + n_exp now equals entering both arms; a user r CI is read on the Fisher-z scale (z_se 0.19245 = 1/sqrt(n-3)).
- [diff-committed-routes] Per-row smd_var column reaches both the endpoint family (g_se 0.4542516 borenstein vs 0.4721516 hedges_olkin, matching the scalar-argument calls) and the pre/post family through convert_df().
- [diff-committed-routes] es_from_icc() average-measures step-down: ICC(2,k) = 0.9 at k = 4 gives 0.6923077 = rho/(k-(k-1)rho), and the SE derivative k/(k-(k-1)rho)^2 maps 0.02 to 0.04733728 exactly.
- [diff-committed-routes] compute_sem()/compute_sdc() chaining reproduces the documented [9.4255, 12.4708] rescaled chi-square interval and the [9.2399, 12.2305] Wald fallback at sd = 10, icc = 0.85, n = 100; the SEM interval equals the hand-computed exact chi-square bounds.
- [diff-committed-routes] alpha, icc and omega all hand a reported CI back at its own Bonett-mapped (swapped) bounds and all three derive the same SE 0.3006828 from 0.85 (0.74-0.92) -- the M3/M7 parity holds across the three routes.
- [diff-committed-routes] Reliability boundaries match the docs: alpha with no n/k gives an ES with se = NA; alpha = 1 gives (1, 0) on raw and (NA, NA) on bonett; alpha > 1 NA; negative alpha allowed; agreement and consistency ICC SEs identical to 1e-15; .normalise_icc_type() resolves ICC(2,1)/ICC(3,1)/ICC(2,k)/ICC(3,k)/icc2/icc3/NA/average correctly; omega_se_source = "closed_form" reproduces alpha's (n,k) SE exactly (0.1059403) and is NA by default.
- [diff-committed-routes] Guard sweep against wrong finite numbers: negative 2x2 cells NA the row; es_from_2x2_sum() negative derived cell NA'd; es_from_logreg_t() with rr <= 0 NA'd; es_from_beta_std()/es_from_beta_unstd() with sd_dv < 0 NA'd; es_from_2x2_prop() warns and NAs a proportion entered as a percentage without touching the sibling row; transposed pre/post CIs give the same md_se as ordered ones; negative pre/post SEs NA the row.
- [diff-committed-routes] dw/gw user passthrough: the within-subject J(n-1) is applied (gw = 0.5*0.973875 at n = 30), J = 1 when no sample size is supplied, and NA at df <= 1 with the documented warning; gw -> dw is the exact inverse.
- [diff-committed-routes] Two candidate defects left in this scratch directory by an earlier session were re-tested on the current tree and REFUTED: a user correlation entered with a CI and no point estimate does not crash .user_cor_from_ci() (returns r = 0.9, r_se = 0.0365655, z_se = 0.19245 through the route and through convert_df at measure r/z/d); es_from_mean_change_pval() at p = 0.03 in both arms returns a finite d identical to the equivalent es_from_mean_change_sd() call.
- [regression-vs-master] Shipped datasets, default options: convert_df() + summary(flags=FALSE) run for 22 measures x 3 datasets (df.haza 170 rows, df.short 37, df.psychom 30) on master (git archive of 7b8eca7 "v2.0.1") and on the dev/2.1.0 working tree. No measure errors on the current tree that did not error on master; the only new measure is "omega" (master: "'omega' not in tolerated measures"). Reference: side-by-side CSV of study_id/es/se/CI/info_used, crude and adjusted.
- [regression-vs-master] Master's summary() rounded es/se/es_ci_lo/es_ci_up to `digits` (default 3) and the dev tree does not (documented in R/functions_summary.R .round_numeric_cols and in CLAUDE.md). Re-running master at digits=12 returns the identical 39-row real-change set found with a 5e-4 absolute rounding tolerance, so the rounding removal accounts for exactly the 1483 pseudo-diffs and hides no real change. Reference: two independent diffs (5e-4 absolute vs master@digits=3; 1e-9 relative vs master@digits=12) returning the same rows.
- [regression-vs-master] All 274 changed cells across every per-method frame of convert_df() on the three shipped datasets (76 slots x every numeric column, 399108 cells compared at 1e-9 relative) fall into 5 NEWS-documented classes; no d_se/g_se/md/or/logor/logrr/alpha/icc/logvr/logcvr/prop cell changed at all. Reference: NEWS.md 2.0.1 bullets, quoted per class.
- [regression-vs-master] 2x2 tetrachoric r/z now match metafor::escalc(measure="RTET") on the RAW cells (no +0.5 correction): es_from_2x2(42,0,40.016,0.984) and (22,2,24,0) return NA where metafor's vi is NA, and (0,59,8,40) returns r = -1, se = 4194.304, bit-equal to metafor. Explains the 6 changed and 1 nulled 2x2 r row in df.haza. Reference: metafor 5.0-1 escalc(measure="RTET").
- [regression-vs-master] 2x2 rd/nnt now use the +0.5-corrected cells and are bit-identical to metafor::escalc(measure="RD") (add=1/2, to="only0"), sign-flipped per the documented control-minus-exposed convention: (42,0,40.016,0.984) -> rd -0.02370542636 se 0.03284535032; (22,2,24,0) -> 0.08 / 0.06621178143; (0,59,8,40) -> 0.16513605442 / 0.05535167749. Reference: metafor escalc(measure="RD").
- [regression-vs-master] Package-computed pearson_r and spearman_r confidence intervals are now the back-transformed Fisher-z interval and reproduce tanh(atanh(r) +- qnorm(.975)/sqrt(n-3)) to 0 or 5.6e-17 on all 11 df.psychom correlation rows; z and z_se are bit-identical to metafor::escalc(measure="ZCOR"). The same back-transform now applies to the tetrachoric route (2x2/2x2_sum/prop/phi/chisq/logreg_t): for the 20/20/12/33 table the package returns [0.03806025319, 0.6349271787] against master's Wald [0.06884751256, 0.6805075529], and the reference tanh(z-CI) built from metafor's own yi/vi is [0.03806025319, 0.6349271787]. Reference: metafor ZCOR / cor.test construction.
- [regression-vs-master] es_from_pearson_r / es_from_fisher_z / es_from_spearman_rho now hand supplied arm sizes to the r->d inversion: g for r = 0.35 at n_exp 40 / n_nexp 45 is 0.5751558695, bit-equal to metafor::transf.rtod(0.35, n1=40, n2=45); master returned 0.5816601694 = metafor::transf.rtod(0.35) at 50/50. Same match for the spearman (0.5825971471) and fisher_z (0.5750874507) rows. Reference: metafor::transf.rtod.
- [regression-vs-master] Fisher's z is now NA (instead of a saturating constant) on rows whose viechtbauer biserial r leaves [-1,1]: 8 z rows in df.haza/df.short (Ashby_2019, Rorn_2018 x3, al-Zamani_2019, Lopez_2019, Yu_2018) plus 3 adjusted ancova_means_sd / ancova_means_se z values (Waite_2012 x2, Smith_2012, al-Zamani_2019). r and r_se on those rows are byte-identical to master; only z and the r CI (which is tanh of the z CI) become NA. Reference: NEWS 2.0.1 "Fisher's z from a large standardised mean difference".
- [regression-vs-master] NA transitions on the shipped datasets, default options: 9 summary rows lost an estimate (8 z + 1 r, all in the two classes above), 0 gained one; no dataset/measure combination gained or lost rows. On the synthetic set the only value->NA transitions are the zero-cell tetrachoric r/z (irr_zero, tab2x2_zero) and no NA->value regressions.
- [regression-vs-master] Zero-event IRR: es_from_cases_time(n_cases_exp=0, n_cases_nexp=14, time 100/100) now returns irr = 0.03448275862 (= (0.5/100)/(14.5/100)) with a finite CI where master returned 0 with an unbounded interval; the rate difference and person-time NNT move onto the same corrected counts. Reference: NEWS 2.0.1 IRR bullet / metafor escalc(measure="IRR") add=1/2 convention.
- [regression-vs-master] OR -> RR reconstruction: on a synthetic row whose margins admit an exact integer table (OR 2.75, n_exp 40, n_nexp 45, n_cases 32, n_controls 53) the dev tree returns RR = 1.875 from every OR route, recovering the true table 20/20/12/33, where master returned 1.8367 from es_from_or_ci / es_from_or_pval and a different 1.7308 from es_from_or - master's own routes disagreed with each other. Reference: NEWS 2.0.1 "the reconstructed 2x2 table is no longer rounded to whole counts unconditionally"; hand-computed RR = (20/40)/(12/45) = 1.875.
- [regression-vs-master] OR route ranking: es_from_or (the margin-imputed-SE route) is now suppressed on rows reporting logor_se or an OR/logOR CI (.or_uncertainty_reported, R/main_convert_df.R:791-806), and an OR with a p-value selects info_used = "or_pval" instead of "or" (se_crude 0.6844 -> 0.3927 for OR 2.75, p 0.01, i.e. the ~2.2x narrowing NEWS predicts). Reference: NEWS 2.0.1 "Odds ratio route ranking".
- [regression-vs-master] Pre/post SMD standard errors: on a synthetic pre/post row (n 40/45, r_pre_post 0.6) d_se moves 0.238496479 -> 0.235402317 and g_se 0.234054889 -> 0.231017203 with the point estimates unchanged - the direction and order of magnitude the smd_var-in-the-pre/post-kernels change predicts. Reference: NEWS 2.0.1 "Pre/post and paired standard errors now follow smd_var on every branch".
- [regression-vs-master] Batch-vs-single-row invariance on the current tree: convert_df() run one row at a time reproduces the batch result exactly (1e-9 relative) on all 170 rows of df.haza and all 64 rows of the synthetic route-coverage set, over every numeric column of every per-method frame. Master differed on 4 cells of the synthetic set. Reference: the package against itself (the vectorisation invariant NEWS cites for es_from_or_se's g_se ifelse bug).
- [regression-vs-master] Quality flags on the shipped datasets (flags=TRUE, 14 measures x 3 datasets, 6636 flag cells, both trees): the current tree raises NO new [INVALID] and NO new [DISCORDANT] token anywhere, and removes 3 [INVALID] ("ES outside its CI bounds") and 46 [DISCORDANT] ("CI width inconsistent with SE", "Zero CI overlap") that master raised on rows whose only defect was master's symmetric-Wald correlation interval. The 187 new tokens are 159 [INFO] + 22 [UNUSUAL] + 6 untagged continuation fragments, all from checks absent on master (E8 mixed z transforms, V43 mixed ICC estimands, B1b correlation-CI escape, V27/D3 SD outlier) or following the numeric changes above. Reference: per-row token-level set difference between the two trees.
- [regression-vs-master] Synthetic 64-row dataset covering 64 input families (every es_from_* entry point reachable from the wide format, built from the union of master's .check_data() expected_cols) run through convert_df for 21 measures plus all 76 per-method frames in both trees: 373 changed cells, every one mapping to a class above except the or_to_cor fallback filed as finding 1. No route errors in either tree.
- [regression-vs-master] NAMESPACE change is purely additive: es_from_omega and reliability_backtransform are the only new exports; nothing was removed. .check_data() expected_cols is likewise additive (22 new columns, none dropped).
- [regression-vs-master] data/df.haza.rda, df.short.rda and df.psychom.rda are byte-identical between master and the dev tree (md5), so every difference observed is code, not data.
- [prior-audit-closure-major] BLOCKER (365) or_to_rr metaumbrella_* discards logor_se: FIXED+TESTED. logrr_se now 0.038253/0.197460/1.147580 for logor_se 0.05/0.2581/1.5, linear with zero intercept. Independently checked against metafor: with logor_se set to the reconstructed table's own SE, logrr_se = 0.2345208 = sqrt(escalc(measure='RR')$vi) = es_from_2x2()$logrr_se exactly. End-to-end, the non-significant row (or=2, logor_se=1.0) now returns RR CI [0.385, 7.725] which includes 1. Pinned tests/testthat/test-audit-or-rr.R:38-83.
- [prior-audit-closure-major] MAJOR (379) es_from_chisq() silent estimand switch: FIXED+TESTED. The disclosure message now fires from es_from_chisq() with the 'phi = sqrt(chisq/n)' wording, alongside the es_from_phi() one. Pinned test-audit-phi-chisq-2x2.R 'AUDIT-major (379)'.
- [prior-audit-closure-major] MAJOR (390) +0.5 continuity fed to the tetrachoric route: FIXED+TESTED. es_from_2x2() r and se now bit-match metafor::escalc(measure='RTET') on 0/20/10/10 (-1.0000, 149.029), 0/50/8/42 (-1.0000, 4653.163) and 3/47/0/50 (1.0000, 4843.165). Pinned test-audit-phi-chisq-2x2.R 'AUDIT-major (390)'.
- [prior-audit-closure-major] MAJOR (401) phi/chisq fallback when mvtnorm is absent: FIXED+TESTED. With .has_mvtnorm() mocked FALSE, d/g stay at 0.8896584/1.4923556 (unchanged from the mvtnorm run), r/z become NA, and only the true mvtnorm notice is emitted -- the false 'n_cases / n_exp are missing' message is gone. Pinned test-audit-phi-chisq-2x2.R 'AUDIT-major (401)'.
- [prior-audit-closure-major] MAJOR (412) small_margin_prop range-checked nowhere: FIXED+TESTED. .or_to_cor()'s bonett branch now NAs a value outside (0, 0.5] (route-level containment: r=NA rather than r=-1 with r_se=-1.4e-221), and .bounded_columns() carries the domain so convert_df() emits '[INVALID] Out-of-range small margin proportion ... set to missing' and re-derives pmin from the margins (all three rows return 0.3864342). Pinned test-audit-unit-type-cor.R:159.
- [prior-audit-closure-major] MAJOR (423) or_list_L2 ranks the imputed-SE route above the p-value route: FIXED+TESTED. On the audit's own 40/160/20/180 table, summary() now selects or_pval with se = 0.2946278 (exactly the true SE) instead of the imputed 0.4390289. Pinned test-audit-or-rr.R 'AUDIT-major: convert_df prefers the exact p-value OR SE over the imputed one'.
- [prior-audit-closure-major] MAJOR (434) measure='rd' pools IRD with RD, E4 gated on nnt only: FIXED+TESTED. E4 now reads measure %in% c('nnt','rd') and both rows of the mixed pool carry '[DISCORDANT] Mixed difference types ... risk difference (a probability) / incidence rate difference (events per person-time)'. The large-IRD case (IRD = 3/py from cases_time) no longer draws B6's false [INVALID]. Pinned test-audit-rd-nnt.R 'AUDIT-rd-B6' and 'AUDIT-rd-E4'.
- [prior-audit-closure-major] MAJOR (445) B5 applies the benefit-side bound to NNT-to-harm: FIXED+TESTED. The self-consistent 2x2 giving NNH = -1.176471 at baseline_risk = 0.05 is now unflagged, and the person-time NNH -0.2040816 at baseline_rate = 0.1 is unflagged. Pinned test-audit-rd-nnt.R 'AUDIT-445'.
- [prior-audit-closure-major] MAJOR (456) mdw SE/CI bypasses the dispersion guards: FIXED+TESTED. es_from_means_sd_pre_post_single_group(50, 55, -10, 11, 40, -0.5) now returns mdw_se = NA and mdw_ci = NA/NA (was 1.665833 vs the correct 2.87663). The mean-change wrappers that legitimately pass a zero pre-SD stay finite (mean_change_se md_se = 1.91431, mean_change_sd_single mdw_se = 1.460593), so the verifier's warned-about regression did not happen. Pinned test-audit-pre-post.R:16 and :96.
- [prior-audit-closure-major] MAJOR (467) convert_df ignores a per-row pre_post_to_smd column: FIXED+TESTED. A two-row sheet with pre_post_to_smd = c('morris_dz','morris_drm') now reproduces the exported route row by row -- paired_t g = 0.4153645/0.3715133 and mean_change g = 0.3299357/0.2951035, matching es_from_paired_t() and es_from_mean_change_sd() exactly. Pinned test-audit-pre-post.R:307.
- [prior-audit-closure-major] MAJOR (478) es_formulas() .parameters_for_measure() omissions: FIXED+TESTED. The ratio list is now or_to_rr/rr_to_or/or_to_cor/smd_to_cor/cor_to_smd/pre_post_to_smd/smd_denom/smd_var and cor_like gains smd_denom/or_to_rr/rr_to_or. All three of the audit's false all-clears now return rows (case 1: 3 rows; case 2: 6 rows over pre_post_to_smd + smd_var; case 3: smd_denom reported with the largest spread). Pinned test-audit-api-surface.R:143-165.
- [prior-audit-closure-major] MAJOR (489) es_formulas() cannot see omega_to_es: FIXED+TESTED. An omega object now yields 3 rows (bonett -1.966 / hakstian_whalen 0.481 / raw 0.860) with scale_change TRUE and deviation NA. Pinned test-audit-api-surface.R:226.
- [prior-audit-closure-major] MAJOR (500) es_formulas() drops alpha_se_source/omega_se_source/icc_agreement_se: FIXED+TESTED. conversion_args now records all three ('alpha_se_source' %in% names(...) -> TRUE) and an alpha_se_source='reported' object reports 'No conversion formula altered any effect size' instead of six spurious SEs. Pinned test-audit-api-surface.R:267-281.
- [prior-audit-closure-major] MAJOR (511) V3 rounding pad defeated by trailing zeros on alpha CIs: FIXED+TESTED. alpha = 0.85 with CI [0.90, 0.95] and with [0.90, 0.99] now both fire V3, and es_from_cronbach_alpha() falls back to the closed form (alpha_se = 0.1059403, alpha_se_source = 'closed_form') instead of deriving 0.17683/0.58740 from the contradictory interval. The legitimate [0.80, 0.90] stays silent and still uses the reported CI. Pinned test-audit-flags-tier1.R 'AUDIT-511'.
- [prior-audit-closure-major] MAJOR (522) compute_sem() broadcasts row 1 when an argument is shorter than sd/icc: FIXED+TESTED. compute_sem(sd = c(10,20,5), icc = c(.85,.6,.9), n_sample = 100, icc_se = 0.03) now returns se 0.4751395/1.0164058/0.2624429 and CIs that contain their own point estimates, bit-identical to the length-3 call; the same-sample regime with a scalar sd also recycles correctly. Pinned test-audit-psychometrics.R 'AUDIT-psychometrics: compute_sem recycles a scalar icc_se'.
- [prior-audit-closure-major] MAJOR (533) compute_sem() chi-square variance valid only for ICC(3,1): FIXED+TESTED (doc route, per decision D11). man/compute_sem.Rd now carries 9 lines naming the ICC(3,1) exactness, the ICC(2,1) anti-conservatism and the fact that it worsens with n. Pinned test-audit-psychometrics.R 'AUDIT-psychometrics: compute_sem documents the ICC(2,1)-vs-ICC(3,1) caveat'.
- [prior-audit-closure-major] MAJOR (544) compute_sdc() rebuilds a Wald CI: FIXED+TESTED in code and Rd. With sem_ci_lo/sem_ci_up supplied the interval is the rescaled [7.384024, 19.59823] = 1.96*sqrt(2) * the SEM interval; without them the Wald fallback [5.775863, 15.69447] remains for callers with no interval. Pinned test-audit-psychometrics.R 'AUDIT-psychometrics: compute_sdc rescales the SEM interval'. (Vignette residual filed as a finding.)
- [prior-audit-closure-major] MAJOR (555) A6 false [DISCORDANT] on package-computed r rows: FIXED+TESTED. df.haza at measure='r' now raises 0 CI-width flags (was 19/170); measure='d' and 'md' remain at 0. The single-row .flag_numeric_integrity() probe on the means_sd-derived r returns nothing. Pinned test-audit-flags-tier2.R 'AUDIT-555'.
- [prior-audit-closure-major] MAJOR (566) A6 skipped for or/rr/irr/hr: FIXED+TESTED. The six-row OR fixture now flags row 1 '[DISCORDANT] CI width inconsistent with SE: expected 1.568, actual 0.784 (from user_input_crude)' and leaves the five correct rows clean. False-positive scan: 0 of 170 df.haza rows flagged at measure or/rr/irr/hr. Pinned test-audit-flags-tier2.R 'AUDIT-566'.
- [prior-audit-closure-major] MAJOR (577) D2 logrr normalisation passes an RR into an OR solver: FIXED+TESTED. The audit's eight correct 2x2 tables now produce no SE-outlier at measure='rr' (matching measure='or'); the a=5/50 vs b=2/50 low-event-rate row is no longer flagged. Pinned test-audit-flags-tier2.R 'AUDIT-577'.
- [prior-audit-closure-major] MAJOR (588) adjusted-SMD hierarchy L19 above L20a: FIXED (code). R/main_convert_df.R:1677-1729 splits L19a/L19b and assembles c(L17, L19a, L20a, L19b, L18, L20b, L22); on the audit's own DGP summary() now selects ancova_md_sd with d = 1.163539 (the unattenuated reference) instead of ancova_means_se's 1.095964. Sibling check: ancova_means_se is still selected when ancova_md_sd is absent (d = 0.559017). Test gap filed as a finding.
- [prior-audit-closure-major] MAJOR (599) es_from_beta_std() negative sd_dv: FIXED+TESTED. The direct call now returns d = NA / d_se = NA instead of a sign-flipped -0.7300839 with a healthy SE, and convert_df() raises '[INVALID] Negative input: sd_dv set to missing'. Pinned test-audit-unit-type-cor.R 'AUDIT-beta-std-sd-dv'.
- [prior-audit-closure-major] MAJOR (610) user-input ratio ES taken as the arithmetic CI midpoint: FIXED+TESTED. With user_se_crude supplied on the log scale and the ES blank, all four of or/rr/irr/hr on BOTH the crude and the adjusted routes now return the geometric midpoint 2.44949 (not 2.75) with se 0.2502161 and CI [1.5, 4]. Pinned test-audit-user-input.R 'AUDIT-ratio-ci-midpoint'.
- [prior-audit-closure-major] MAJOR (621/654) data_extraction_sheet() aborts on logor/logrr/logirr/loghr: FIXED+TESTED. All 27 documented measure values return a sheet (logor 68 cols, logrr 60, logirr 24, loghr 18) and an unsupported value is rejected by name with the supported list. man/data_extraction_sheet.Rd's \usage default vector is now the full 27-value set matching \arguments. Pinned test-audit-api-surface.R 'AUDIT-blocker: data_extraction_sheet() serves the documented log-scale measures' and 'AUDIT-doc: ... default vector covers its documented set'.
- [prior-audit-closure-major] MAJOR (632) unit_type default 'raw_scale' never used: FIXED+TESTED. All seven routes (pearson_r, fisher_z, spearman_rho, linreg_t, linreg_b_se, linreg_b_ci, linreg_b_pval) keep formals()$unit_type = 'raw_scale' and return a finite d under cor_to_smd='mathur' with unit_type omitted (0.2182, 0.2162, 0.2286, 0.3046, 0.5077, 0.5038, 0.3446). Pinned test-audit-unit-type-cor.R 'AUDIT-unit-type'.
- [prior-audit-closure-major] MAJOR (643) NEWS.md deletes the results-change warning: FIXED. NEWS.md is 321 lines and opens with '## Results change: re-run analyses produced with 2.0.0' at line 3 with the magnitude bullets. (Residual: reliability_backtransform not announced -- filed.)
- [prior-audit-closure-major] MAJOR (676) V2/V3 pad on the icc/omega/alpha CI triplets: FIXED. icc = 0.85 with CI [0.90, 0.86] now raises '[INVALID] Inverted CI for icc (lo > up) set to missing' and es/se become NA (was es = -1.89712 with se = 0.0858, a 3.9x weight inflation); icc = 0.85 with CI [0.90, 0.95] also fires [INVALID]. Pinned test-audit-flags-tier1.R 'AUDIT-676'.
- [prior-audit-closure-major] MAJOR (687) V26 false-fires on correct paired CIs at low r: RESOLVED BY DECISION (D10 a+b). V26 is suppressed on every row where r_pre_post is supplied -- 0 fires over an 8 x 11 (n, r) grid -- and the 'needs no assumed r' claim is retracted in CLAUDE.md and in NEWS. The r-band remains when r is not supplied, which is the documented accepted residual. Pinned test-audit-flags-tier1.R 'AUDIT-687'.
- [prior-audit-closure-major] MAJOR (698) flag_group does not scope the Tier-1 cross-row checks: FIXED+TESTED. On the audit's 6-row design-stratified ICC sheet, V42 fires on rows 5-6 with no flag_group and is silent with flag_group='design'. Pinned test-audit-flags-tier1.R 'AUDIT-698'.
- [prior-audit-closure-major] MAJOR (709) V42/V43 not gated on measure: FIXED+TESTED. The COSMIN sheet run at measure='alpha' now emits no ICC-named flag on any of the four rows; the same sheet at measure='icc' still emits V42 on row 4 and V43 on row 1. Pinned test-audit-flags-tier1.R 'AUDIT-709'.
- [prior-audit-closure-major] SIBLING (conflicts table, message-quoting vs V38/V39/V43): no regression -- the omega-estimand and ICC-estimand [INFO] messages appear only in flags_crude; flags_adjusted is empty on both the omega and the icc pools.
- [prior-audit-closure-major] SIBLING (conflicts table, or_list_L2 reorder vs the or_pval guard): es_from_or_pval() returns logor_se = NA for or_pval = 0 and for or_pval = 1, and convert_df() then falls back to the imputed 'or' route -- the reorder did not create an infinite-SE selection.
- [prior-audit-closure-major] SIBLING (conflicts table, .nonneg_or_na vs the mean-change family): es_from_mean_change_se (md_se 1.91431), es_from_mean_change_ci (2.077317), es_from_mean_change_sd_single_group / _se_single_group (mdw_se 1.460593), es_from_means_sd/_se/_ci_pre_post_single_group (1.491643/1.491643/1.487287) all stay finite -- the all-NA regression the verifier warned about did not happen.
- [prior-audit-closure-major] SIBLING (conflicts table, A6 turned on for exp measures): 0 of 170 df.haza rows flagged at measure or/rr/irr/hr, so no fixture-wide false-positive wave.
- [validation-set-regression] 41820200-SAFE-RR team: all 5 RR point estimates AND log-scale SEs bit-identical to metafor::escalc(measure="RR") (max diff 2.2e-15 / 3.9e-16) - numeric_check.R
- [validation-set-regression] 40866729-SAFE-RR team: 8 of 9 rows use 2x2_sum; RR and SE bit-identical to metafor::escalc(measure="RR") on the reconstructed cells - numeric_check.R
- [validation-set-regression] 41641880-ERROR-SMD-COCH team: all 7 means_sd Hedges' g magnitudes bit-identical to metafor::escalc(measure="SMD") (signs differ only by the sheet's reverse_es convention) - numeric_check.R
- [validation-set-regression] 41641880 team under smd_var="hedges_olkin": all 7 SEs bit-identical to metafor::escalc(SMD), max relative diff 1.6e-15, confirming the borenstein-vs-hedges_olkin convention is the only default-path SE difference - smdvar_check.R
- [validation-set-regression] 41977094-SAFE-MD team: all 4 med_quarts rows reproduce a hand-coded Wan (2014) mean = (q1+med+q3)/3 to 3.6e-15 - numeric_check.R
- [validation-set-regression] 41663946-SAFE-HR forest: natural-scale HR passthrough exact (max diff 0), CI bounds preserved (2e-15), and the stored SE equals the hand-computed log-scale SE (log(up)-log(lo))/(2*qnorm(.975)) on all 23 rows - hr_and_na.R
- [validation-set-regression] All 11 pools x 2 passes (22 runs) complete with ZERO errors; the only warning raised is the standard reverse_* advisory (4 of 22 runs) - run_log2.txt
- [validation-set-regression] No [INVALID] flag is raised on any package-computed quantity across the 216 pool-rows; the only two [INVALID] in the whole set are the V24 non-monotonic quantile summaries on 41977094 team row 8 (Rosen), that pool's documented motivating case - current_flags_rekeyed.csv
- [validation-set-regression] 41571219-ERROR-MD forest: the pool's documented catch (lone-outlier Category-G [UNUSUAL] on Dauw row 5, +0.90 against the pool's negative majority) still fires, identical to results/pass_a.xlsx
- [validation-set-regression] 41065428-ERROR-MD forest: all documented catches still fire - Legro row 3 SE outlier, Abouelgreed row 12 V27/D3 SD outlier (spread 2.4, 5.9x below pool median 14.198, matching CLAUDE.md's calibration table), and the Sermondade/Minambres direction-outlier pair
- [validation-set-regression] 41313891-ERROR-SMD: C1 large-SMD + D1 ES-outlier on Wang row 8 still fire in both passes, unchanged from the saved baseline
- [validation-set-regression] 41641880-ERROR-SMD-COCH: C1 large-SMD on Huang row 3 (|g| = 3.95) still fires in both passes, unchanged
- [validation-set-regression] 41977094-SAFE-MD team row 8: V24 non-monotonic quantile [INVALID] on both arms still fires with the documented values (exp Q3 -8.3 < median -5.6; nexp Q3 -7.9 < median -5.1)
- [validation-set-regression] 42125682-ERROR-OR: D2c behaves exactly as CLAUDE.md documents - silent at defaults, and with flag_options=list(se_outlier_missing_n=TRUE) it fires on Wang row 5 only, in both passes, '9.4x tighter than the cohort median' - or_pool.R
- [validation-set-regression] Category H fires correctly once the verify scripts' _rekey_study_id.R is applied: 5 duplicate pairs in 41663946, 1 in 41946661, 1 in 41820200. Running the raw sheets WITHOUT the rekey (unique per-row study_ids) correctly silences it - a harness difference, not a package regression
- [validation-set-regression] Flag-text changes vs the 2026-08-30 saved results are cosmetic everywhere except the items filed as findings: the '; use aggregate_df()' -> '. Use aggregate_df()' edit removes a spurious token from the ';'-split, and the V18/V21/V26/V30/D3 messages gained the leading quoted column names required by .v_flag_matches_scope routing
- [validation-set-regression] ES-value 'changes' vs the saved xlsx are rounding only: the baselines stored es/ci at 3 dp because they predate the summary(digits=) fix that stopped rounding analysis columns; all full-precision values agree
- [flags-tier1-a] V29 Tier-1 arithmetic bounds sqrt(2(n-1)) and sqrt(n(n-1)/(floor(n/2)*ceiling(n/2))) reproduce the brute-force max/min of (max-min)/sd over 200k uniform draws AND the structured extremal configurations for n = 2..8 (reference: David/Hartley/Pearson 1954 construction, checked numerically in 01_helpers.R)
- [flags-tier1-a] V29 Tier-2 band: 0/2000 false positives on error-free N(0,1) data at n = 10/30/100/300 and 2000/2000 detection of an SE-entered-as-SD at n = 10/30/100; the comment's 'arithmetic floor tighter only for n <= 24' reproduces exactly (n=24: 1.9579 > 0.5*xi 1.9476; n=25: 1.9612 < 1.9631) [07_edge.R]
- [flags-tier1-a] V29 upper [UNUSUAL] gate is provably inert for n <~ 71 because 2.5*xi exceeds sqrt(2(n-1)) there, exactly as the code comment claims (ramp table, 07_edge.R)
- [flags-tier1-a] V18 df-weighted pooling: hand-computed sqrt(((n1-1)s1^2+(n2-1)s2^2)/(n1+n2-2)) ratio 0.58497 matches the emitted 'SD_baseline / SD_endpoint = 0.58' (04_v18_v30.R)
- [flags-tier1-a] V21 standardised baseline imbalance: hand-computed |10-12|/5.62546 = 0.3555 matches the emitted 0.36 (04_v18_v30.R)
- [flags-tier1-a] V7: all five 2x2 triples fire; all three members NA'd under correct_inputs = TRUE, all preserved with '(sum=, total=)' under FALSE; a partial case (only the row-margin triple broken) leaves the other columns intact (02_v7_v15_ci.R, 21_final.R)
- [flags-tier1-a] V15 is [UNUSUAL], warn only, data preserved, and reports n_exp + n_nexp against n_sample correctly (02_v7_v15_ci.R)
- [flags-tier1-a] V23: entropy gate needs >= templated_min_match non-integer values of the 4-value block (all-integer clone silent; templated_min_match = 5 silences everything), same non-NA study_id skipped, and it stays dataset-wide under flag_group = 'subgroup' as documented (04_v18_v30.R)
- [flags-tier1-a] V24 works on partial cells (median + Q3 only) and names the first offending consecutive pair (04_v18_v30.R)
- [flags-tier1-a] V25 keeps a negative alpha and a negative ICC in $data and is correctly suppressed by V41 on an ICC below -1/(k-1) (04_v18_v30.R, 18_allfire.R)
- [flags-tier1-a] V26: fires on both the z-built and t-built independent-groups CI; the 0.07 tolerance boundary behaves as documented (0.93*z fires, 0.92*z silent); silent for measure = 'md'; the r-conditional stand-down works at r_pre_post = 0.1 (05_v22_v26.R)
- [flags-tier1-a] V28 rounding-aware: mean 10.4 vs min 10.5 silent, mean 10.4 vs min 11.0 fires (04_v18_v30.R)
- [flags-tier1-a] V30 gates: both-arm SD tie fires regardless of decimals, lone-arm tie needs >= 2 decimals (2.34 fires; 9 and 3 silent), and the 'both group means identical too' escalation appears only when both arms' means tie (04_v18_v30.R, 08_scope.R)
- [flags-tier1-a] V4 rounding pad: OR 0.91 [0.86, 0.94] is silent (CLAUDE.md's motivating case), and the implemented threshold 2*(re_val+re_lo+re_up)/avg is algebraically >= the exact maximum rounding asymmetry (re_up+re_lo+2*re_val)/avg, so it cannot false-fire from rounding alone (02_v7_v15_ci.R)
- [flags-tier1-a] V4 scale handling: exp triplets (or/rr) and user triplets whose user_es_original_measure_* is in {or, rr, hr, irr} are log-transformed with the first-order rounding map re/value; additive user rows (e.g. 'd') are not (02_v7_v15_ci.R)
- [flags-tier1-a] Message hygiene: no Tier-1 message template between lines 543 and 2030 contains '; ', so the .flag_es_quality merge cannot shatter one (source scan)
- [flags-tier1-a] Scope routing: every message's leading quoted token resolves as intended through .v_flag_matches_scope() - V22 lands only in flags_adjusted, V12/V18/V21/V28/V30 only in flags_crude, V26 in the scope named by its lo_col; V7/V15/V16/V8b quote no column but their columns are in the 'shared' list, so TRUE-for-both is the same answer (08_scope.R)
- [flags-tier1-a] correct_inputs = FALSE leaves the returned data.frame identical to the input (all.equal TRUE) across 12 simultaneously-corrupted columns while still raising 10 flags (21_final.R, 22_diff.R)
- [flags-tier1-a] No false [INVALID] on the shipped datasets: df.haza (170 rows), df.short (37) and df.psychom (30) across 14 measures produce only the genuine "Zero SD: 'ancova_mean_sd_nexp' = 0" rows; df.psychom is completely clean (06_datasets.R)
- [flags-tier1-a] '.count_decimals()': trailing zeros collapse (0.10 -> 1), 0.1+0.2 -> 1 (the pinned case), 2/3 -> 10 cap, 1e-5 -> 5, 1e20 -> 1, negatives handled, NA/Inf -> 2 (01_helpers.R)
- [flags-tier1-a] Edge cases: nrow = 0, a single all-NA row, and a single row with enable_cross_row = TRUE all return without error or warning (07_edge.R)
- [flags-tier1-a] Coverage: all 28 checks probed in the assigned range fire at least once on a targeted input, including both V29 tiers, both V31 branches (step-down and dropped), V33a/V33b, V40 on all three coefficients, and V41 (18_allfire.R)
- [flags-tier1-a] D3/V27's branch selection matches its documentation: SD source picked by measure/scope (mean_change_sd_* for mdw/dw/gw, ancova_mean_sd_* in the adjusted scope, mean_sd_* otherwise) and no SE-implied SD at all for the standardised measures (code read at R/internal_flags.R:3858-3975 against the CLAUDE.md table)
- [flags-tier1-b] V41 (ICC k-dependent floor -1/(k-1)): fires at k = 3, icc = -0.6 with [INVALID] + NA under correct_inputs = TRUE; silent at k = 2, icc = -0.9 (floor is exactly -1 there) and at k = 3, icc = -0.4; suppresses V25 on the flagged row; skips average-measures ICC(2,k) rows. Checked against the documented bound and the inverse Spearman-Brown step-down (p3.R/p4.R)
- [flags-tier1-b] V44 floor_position arithmetic verified by hand against the documented formula (scale_mean/n_items - scale_min)/(n_response_categories - 1): 16/10 -> 0.15 [UNUSUAL], 20/10 -> 0.25 [INFO], 26/10 -> 0.40 silent, and the exact boundary 18/10 -> 0.20 correctly [INFO] rather than [UNUSUAL] (p5.R)
- [flags-tier1-b] V44 is silent on omega rows under the default omega_se_source = 'reported' (no closed-form variance is computed there), per its own per-coefficient uses_closed_form gate (p5.R)
- [flags-tier1-b] V46 fires on every bare omega row (no omega_se and no CI) under the default omega_se_source = 'reported', is silent under 'closed_form', and routes to flags_crude only (p2.R, p23.R); pinned by tests/testthat/test-psychometric-colive-audit.R:180
- [flags-tier1-b] V47 gate does not false-fire on legitimate raw closed-form SEs: swept the alpha raw closed form (1-a)*sqrt(2k/((k-1)(n-2))) over a in {.6,.7,.8,.9,.95,.99} x k in {2,5,10,20,50} x n in {5,10,30,100,500,5000} (174/180 under the gate, the 6 exceptions all at n = 5) and the ICC raw closed form (1-rho)*sqrt(2(1+(k-1)rho)^2/(k(k-1)(n-1))) over rho x k x n (100/100 under the gate) (p15.R/p16.R)
- [flags-tier1-b] V47 fires on the documented signature: cronbach_alpha_se = 0.20 at alpha = 0.90, n = 500 (30x the closed form) -> [UNUSUAL] '... above the ceiling ... 3 (1 - alpha)/sqrt(n - 2)'; silent on cronbach_alpha_se = 0.01 in the same pool (p2.R)
- [flags-tier1-b] V36 gate exactly as documented: 3 decimals fires whatever n_sample; 2 decimals fires only when n_sample is identical; 2 decimals with different n_sample is silent; a repeat inside one study_id is silent (Category H's job) (p6.R)
- [flags-tier1-b] V37 majority rule: silent at exactly half (2/4 with k = 10 vs 8, since the test is max(tab) > length(ok)/2), fires on both dissenters at 3/5 (p6.R)
- [flags-tier1-b] V42 majority rule and measure gate: fires on the k = 3 row of a k = 2 pool on an icc run and not on an alpha run (p2.R, p8.R); consistent with tests/testthat/test-audit-flags-tier1.R:198-206
- [flags-tier1-b] V43: a blank/NA icc_type resolves to 'agreement' and correctly mixes with an explicit 'consistency'; ICC(2,1) vs ICC(2,k) is NOT reported as a mix, because the '_average' suffix is stripped before comparison (p6.R)
- [flags-tier1-b] V45: 'unspecified' and blank alpha_type are not levels -- a pool of raw + NA + 'unspecified' stays silent, as documented; 'raw'/'std' normalise to covariance/correlation via .normalise_alpha_type (p6.R)
- [flags-tier1-b] V38/V39 exclude 'unspecified' and fire only on two known values; .normalise_omega_type returns NA for an absent cell (so V38's blank -> 'total' rescue works) and 'unspecified' for an unreadable one (p2.R, source read)
- [flags-tier1-b] V33a fires on prop = 0.30 vs n_cases/n_sample = 20/100 and is silent on prop = 0.2 vs 21/100 (tolerance = half a unit in the last reported decimal of prop); V33b GRIM fires on prop = 0.53 with n_sample = 7 (nearest achievable 4/7 = 0.5714) and is silent at n_sample = 100 and at prop = 0.57 (p7.R)
- [flags-tier1-b] V40 route-awareness: alpha = 1 flagged under the default bonett and silent under alpha_to_es = 'raw'; icc = 1 flagged on every scale including icc_to_es = 'raw', matching the route gates in es_from_ALPHA.R / es_from_ICC.R (p15.R)
- [flags-tier1-b] V32 verified end to end: etasq and etasq_adj >= 1 both [INVALID] and set to NA under correct_inputs = TRUE (es = NA), preserved and flagged under FALSE (etasq = 1 then yields Inf, which the flag names); etasq_adj routes to flags_adjusted and etasq to flags_crude via .v_flag_matches_scope (p22.R)
- [flags-tier1-b] V34 (|cov_outcome_r| = 1) flagged [INVALID], NA-ed under correct_inputs = TRUE, routed to flags_adjusted; already pinned by tests/testthat/test-ancova-route-equivalence.R:304
- [flags-tier1-b] No Tier-1 message contains an internal '; ': split every input_validation string on '; ' over a kitchen-sink reliability sheet (measures alpha/icc/omega/prop), df.psychom (alpha/icc/r/prop) and df.haza (g/r) -- every fragment still begins with a '[TAG]' (p20.R)
- [flags-tier1-b] flag_group scoping of the Tier-1 cross-row checks: with flag_group = 'outcome', V45 fires only inside the stratum that mixes types, and V37 finds a majority inside each stratum that the ungrouped pool does not -- matching .build_group_key()'s documented contract (p18.R)
- [flags-tier1-b] enable_cross_row = FALSE silences V36/V37/V42 and leaves V38/V39/V43/V45 firing, exactly as documented ('always active' for the estimand-mixing family) (p28.R)
- [flags-tier1-b] Single-row sheets carrying every reliability column (alpha 1.4, icc -0.6 as ICC(2,k), omega 1.2, prop 0.53, cov_outcome_r 1, etasq 1.2, all three *_se) run without error under measure = alpha/icc/omega/prop; the n >= 2 / n >= 3 cross-row gates hold (p28.R)
- [flags-tier1-b] .bounded_columns entries checked one by one against the parameter spaces: cronbach_alpha (-Inf,1], omega [0,1], icc [-1,1], icc_ci_lo/up [-1,1], prop / prop_cases_exp / prop_cases_nexp [0,1], r_pre_post_exp/nexp [-1,1], small_margin_prop (0,0.5] open at 0, pearson_r / spearman_r / phi [-1,1], all 18 p-value columns [0,1], baseline_risk [0,1], cov_outcome_r [-1,1]; etasq/etasq_adj [0,1) handled separately by V32 -- every listed bound is correct for its parameter space
- [flags-tier1-b] V46 and V47 are covered by tests/testthat/test-psychometric-colive-audit.R (M6 at line 180 incl. the closed_form silencing; M8 at line 235 incl. the n-aware 3(1-rho)/sqrt(n-2) gate and the alpha/icc/omega trio)
- [flags-tier2-b] D2 logRR closed-form Katz solve: 20 exact 2x2 tables at event rates .03-.50, RR = 0.8, n = 300/arm entered as user_es/user_se + n_cases -> convert_df(measure="rr") + summary(flags=TRUE) raises NO flag; the same pool with row 7's SE x5 raises exactly one "[UNUSUAL] SE outlier, IQR method" on row 7. Reference: hand-coded Katz SE sqrt(1/a - 1/n1 + 1/c - 1/n2). This closes AUDIT-2026-08-28 finding at line 582 (normalised logRR SEs 0.68-14.7), which no longer reproduces.
- [flags-tier2-b] D2 logOR solved-table normalisation: 20 realistic OR rows (random n 80-400, rates .05-.45, rounded OR/SE) -> silent; with row 7's SE x5 -> exactly one D2 flag on row 7. .estimate_n_from_or_and_n_exp() with n_cases/n_controls supplied returns attr(,"solved") = TRUE and reproduces the true 2x2 cells exactly on all 20 tables (checked cell-by-cell against the generating table), so the expected SE is independent of the SE being tested.
- [flags-tier2-b] E1 exact log-scale dispersion: on a 4-method OR row (or = 4.5, 2x2 = 2.89, 2x2_sum = 2.89, chisq = 2.2857) a trace of .flag_internal_consistency shows it receives dispersion = 1.61 (natural) and dispersion_log = 0.4428209, which equals the hand computation max(|log 4.5 - log 2.89|, |log 2.2857 - log 2.89|) = 0.4428. dispersion_es_log_crude therefore reaches E1 and is the exact statistic, not the retired MaxAD/sqrt(min*max) approximation.
- [flags-tier2-b] E1 == E3 at k = 2 verified against .default_flag_options(): diff_max = 2 * dispersion_max holds for the smd (1/0.5), r (0.3/0.15) and logor (2/1) branches and for the fallback, and the k = 2 shortcut disp_work = diff_work/2 is exactly .dispersion_stat of two values, so the two checks cannot disagree at k = 2.
- [flags-tier2-b] D1 log-before-IQR under exp = TRUE: 19 log-normal ORs around 1 plus one OR = 20.09 flags row 20 with the natural value in the message ("or = 20.086"); the identical data entered as logor with exp = FALSE flags the same row -> no double exponentiation, decision taken on the log scale. A reciprocal pool (10 x OR = 2, 9 x OR = 0.5, 1 x OR = 40) is silent, i.e. the IQR really is measured on log values.
- [flags-tier2-b] D3/V27 SE-as-SD detection: a 12-row mdw pool with change SDs of 14 and row 12 carrying 14/sqrt(60) = 1.807 (an SE entered as an SD) fires exactly one "[UNUSUAL] SD outlier: spread = 1.807 is 7.7x below the pool median (14)"; the within-subject branch uses se*sqrt(n_exp) as documented.
- [flags-tier2-b] D3/V27 calibration reproduces the CLAUDE.md table exactly, running every extraction_*_{forest,team}.xlsx of papers/errors_framework/validation_set through convert_df(measure = ma_measure) + summary(flags = TRUE): 41065428-ERROR-MD forest -> row 12 / team silent; 41946661-ERROR-MDw both silent; 41571219-ERROR-MD both silent; 41977094-SAFE-MD forest -> row 8 / team silent; 41313891-ERROR-SMD (sd_outlier_smd = TRUE) forest -> rows 4,6 / team silent.
- [flags-tier2-b] D2c (se_outlier_missing_n, opt-in) calibration reproduces: over ALL validation-set pool-passes with the option on, exactly two D2c flags fire, both on row 5 of 42125682-ERROR-OR (forest and team), and nothing anywhere else — matching the documented "fires on that one row across all 22 pool-passes and on nothing else". Default-off behaviour confirmed on a synthetic pool too.
- [flags-tier2-b] D2 on a clean g pool: 20 studies, arm sizes 20-400 with ratios 0.4-2.5 and instrument SDs 1-20, all means_sd -> no flag; the normalised SE se/sqrt(1/n1+1/n2+g^2/2N) lies in [0.991, 0.999] for every row. A mixed pool (10 means_sd rows with arm sizes + 10 pearson_r rows carrying only n_sample, i.e. the 2/sqrt(N) fallback) is also silent, so the fallback sits on the same ~1 scale.
- [flags-tier2-b] Category G direction conflict: a 5-row g pool (4 significant positive, 1 significant negative) gives the lone negative "[UNUSUAL] Direction outlier" and the 4 majority rows "[INFO] Direction conflict in pool"; a 20-row pool with 1 flipped row (5% < direction_conflict_lone_pct = 20) is correctly silent. On the exp scale (OR pool 2,2,2,2,0.4 with CIs) the null reference is 1 and the split is detected; passing exp = FALSE for the same natural-scale values correctly yields nothing (null = 0).
- [flags-tier2-b] Category H duplicates: study_id c("A","B","C","A","D","E") flags rows 1 and 4 only, naming the counterpart as "A (row 4)"; group scoping and the .group_label() "; " -> ", " substitution are in place.
- [flags-tier2-b] E4 mixed NNT types: a 6-row nnt pool (3 rows from 2x2 cells, 3 from person-time counts) flags all 6 "[DISCORDANT] Mixed NNT types", each row correctly labelled risk-based vs rate-based from info_used ("2x2" vs "cases_time"); the measure = "rd" wording variant is also correct.
- [flags-tier2-b] E8 z-transform mixing: a measure = "z" pool of 2 means_sd rows + 4 pearson_r rows carries attr(res,"z_transform") = c(pearson_r="fisher", means_sd="vst") and flags all 6 rows "[INFO] Mixed z transforms" with the correct per-row label; smd_to_cor = "lipsey_cooper" silences it entirely, as documented.
- [flags-tier2-b] E6 (mixed SMD standardizers): a 4-row g pool (2 means_sd endpoint rows + 2 mean_change_sd rows) under pre_post_to_smd = "morris_dz" flags all four [INFO] with the correct per-row metric label, and is completely silent under the default "bonett".
- [flags-tier2-b] E5 near-null guard: a g row whose two routes give min = -0.397 / max = +0.397 fires "[DISCORDANT] Direction disagreement", while an otherwise identical row at min = -0.020 / max = +0.020 (both under direction_disagreement_min = 0.1) is silent.
- [flags-tier2-b] r-sensitivity annotation on E2/E2b: a 2-row pre/post g pool with r_pre_post supplied on row 2 only gives attr(res,"r_defaulted") = c(TRUE, FALSE), and only row 1's "Low CI overlap" flag carries "(r-sensitive: depends on the default r_pre_post ...)".
- [flags-tier2-b] flag_group scoping end-to-end: 24 md rows in two outcome groups on scales differing 100x -> 12 rows flagged without grouping, 0 flagged with flag_group = "outcome" passed to both convert_df() and summary(). Passing flag_group to summary() alone warns exactly as documented ("read by both the input-data and the post-computation checks ... retunes only the latter").
- [flags-tier2-b] ignore_sign_reversal / .rows_all_reversed(): returns TRUE for min = -0.8 / max = 0.8 (additive) and for min = 0.5 / max = 2 (exp, i.e. min ~ 1/max), and setting opts$ignore_sign_reversal = TRUE takes .flag_internal_consistency() from 15 E-flags to 0 on the same input.
- [flags-tier2-b] Robustness sweep: .flag_cross_row_outliers(), .flag_cross_row_direction_conflict() and .flag_internal_consistency() called for each of 20 measures (d,g,md,r,z,logor,logrr,nnt,rd,alpha,icc,omega,prop,loghr,logirr,dw,gw,mdw,rp,zp) with n = 1, n = 0 and an all-NA 5-row pool: no error, no warning, correct-length output in every case.
- [flags-tier2-b] E2b overlap on df.haza (measure = "g"): both flagged rows are genuine cross-method disagreements (Bell_2017 etasq 0.000 [-0.351, 0.351] vs means_sd 0.116 [-0.235, 0.467], overlap 71.5%; Marrs_2018 student_t 0.617 vs cohen_d 0.669), not artefacts of the intersection/union formula in .generate_df().
- [flags-tier2-b] df.haza x {d, g, md, r, z, or, rr, irr, nnt, rd} with flags = TRUE: no crash anywhere, and no self-contradictory D/E/G pair observed (rr, irr and rd raise no D/E/G flag at all).
- [flags-tier2-b] .dispersion_stat, .by_group, .group_label, .row_ref, .cmp_broadcast read line by line: .by_group iterates positionally over split() so an empty-string group key is not lost, the " (within group '<g>')" suffix contains no "; ", and cmp_rep_i/cmp_map are the identity under main_es = TRUE so the default path is unchanged.
- [revdep-api-compat] Reverse-dependency surface enumerated: metaConvert has exactly ONE reverse dependency on CRAN (tools::package_dependencies(reverse=TRUE) over available.packages(): metaumbrella). Installed metaumbrella is 1.3.0, CRAN's is 1.1.0; both call the SAME 17 entry points, all with fully NAMED arguments (deparse of every object in getNamespace("metaumbrella") -> only .format_effsize touches metaConvert).
- [revdep-api-compat] metaumbrella's call set: es_from_hedges_g, es_from_md_ci, es_from_means_sd, es_from_means_sd_pre_post, es_from_mean_change_sd, es_from_or, es_from_or_se, es_from_or_ci, es_from_rr_se, es_from_rr_ci, es_from_pearson_r, es_from_fisher_z, es_from_cases_time, es_from_2x2, es_from_2x2_sum, es_from_2x2_prop, es_from_user_crude -- no positional call anywhere, so the dev branch's argument INSERTIONS cannot affect it. (enum_out.txt / format_effsize.txt)
- [revdep-api-compat] R CMD check of metaumbrella 1.1.0 (CRAN source tarball) against the dev metaConvert installed into an isolated temp library: Status 1 NOTE -- metaumbrella's own pre-existing "unused Imports: pwr". Examples, spelling.R, testthat.R and all four vignettes pass. Reference: revdep/cran.md claims exactly this; reproduced (checkout/metaumbrella.Rcheck/00check.log).
- [revdep-api-compat] metaumbrella 1.3.0 end-to-end on all 10 of its own usable example datasets (df.HR, df.IRR, df.MC, df.MD, df.OR, df.R, df.RR, df.SMC, df.SMD, df.train) under umbrella(method.var="REML"): per-study value/se/ci_lo/ci_up/info_used AND the pooled summary() are byte-identical between CRAN metaConvert 2.0.0 and the dev tree -- zero differences (mu_run.R / mu_cmp.R).
- [revdep-api-compat] info_used labels unchanged across 2.0.0 / master 2.0.1 / dev on all 17 routes ("2x2", "2x2_sum", "2x2_prop", "or", "or_se", "or_ci", "rr_se", "rr_ci", "means_sd", "md_ci", "means_sd_pre_post", "mean_change_sd", "cases_time", "pearson_r", "fisher_z", "hedges_g", "user_input_crude"). Reference: metaumbrella's .md_route_block()/.md_route_metric() switch on those exact strings, so a rename would silently degrade its route diagnostics.
- [revdep-api-compat] Every column metaumbrella subsets (g/g_se/g_ci_lo/g_ci_up, md/*, logor/*, logrr/*, logirr/*, loghr/*, z/*, info_used) is present on every route it lists for every measure branch, in master and in the dev tree; nothing dropped or renamed (cols.R, compare.R COLUMN-LOST check).
- [revdep-api-compat] Row-count contract: all 17 routes return exactly nrow(input) rows for n = 1, 2 and 6, for populated and for all-NA inputs. Reference: metaumbrella indexes list_es[[i]][row, ] positionally, so any row-count change would misalign studies silently (shapes.R).
- [revdep-api-compat] Exported API diff master (2.0.1, 7b8eca7) -> dev tree: 0 exports removed, 2 added (es_from_omega, reliability_backtransform). Running master's own Rd examples for all 89 es_from_* routes under both trees shows no output column lost; only alpha_se_source / icc_se_source gained (apidiff2.R, outcols.R / occmp.R).
- [revdep-api-compat] Positional-argument insertions (smd_var into 17 pre/post and paired routes; cronbach_alpha_se/_ci; icc_se/_ci; 4 args into es_from_user_crude/_adj) fail LOUDLY, never silently: .normalize_smd_var() rejects every pre_post_to_smd value, so an old positional call errors ("'bonett' not in tolerated values for the 'smd_var' argument") rather than returning a wrong number -- verified for es_from_paired_t_single_group and es_from_mean_change_sd_single_group (posbreak.R). The icc/alpha half of this class is already filed as AUDIT-2026-08-28 D9/M12 and is deliberately not re-filed.
- [revdep-api-compat] es_from_chisq's new .caller/.info arguments are APPENDED after reverse_chisq and documented in man/es_from_chisq.Rd, so they break no positional call and raise no R CMD check "undocumented arguments" warning.
- [revdep-api-compat] OR -> RR (or_to_rr = "metaumbrella_cases", the route metaumbrella's RR branch falls back to) is EXACT in the dev tree where master was not: over 400 random integer 2x2 tables es_from_or() reproduces log((a/n1)/(c/n2)) with MAE 0 (max 0) against master's MAE 0.0616 / max 0.4272; hand-checked root for margins 50/55/50/55 at OR = 2 gives a = (205 - sqrt(22025))/2 = 28.2960, logRR = 0.360525 = the dev value (master: 0.348307). No row master converted became NA (orrr_na.R / orrr_cmp.R).
- [revdep-api-compat] Scalar-argument recycling on the metaumbrella call set: es_from_hedges_g, es_from_pearson_r, es_from_fisher_z, es_from_md_ci, es_from_or_se, es_from_rr_se, es_from_2x2_sum, es_from_2x2_prop, es_from_cases_time, es_from_means_sd_pre_post and es_from_mean_change_sd all give output identical to the fully expanded call when a sample size is passed length-1 (recycle.R). es_from_means_sd does NOT -- already filed today in AUDIT-2026-09-07-findings.md, so not re-filed.
- [revdep-api-compat] Interval invariants on the metaumbrella call set (ci_lo <= ci_up, es inside its own CI, se > 0 where es is finite) hold on every route in master and the dev tree. CRAN 2.0.0 violated them on es_from_2x2/_sum/_prop r and z for reverse_2x2 = TRUE rows (lo > up); 2.0.1 fixes that (invariants.R).
- [revdep-api-compat] Warning/message noise on the metaumbrella call set (rare events, zero cells, extreme ORs, malformed inputs): the dev tree emits strictly FEWER warnings than 2.0.0/master (the "NaNs produced" warnings from es_from_or_se and es_from_rr_se are gone) and adds only .notify_once()-gated notices, so metaumbrella's unsuppressed calls do not become noisy (noise.R, noise2.R).
- [revdep-api-compat] max_asymmetry (passed by metaumbrella to es_from_md_ci, es_from_or_ci, es_from_rr_ci) is inert in 2.0.0, master and the dev tree alike, and is documented as such ("@param max_asymmetry not used by this function", R/es_from_stand_MD.R:142) -- no behaviour change (asym.R).
- [revdep-api-compat] es_from_user_crude(user_es_original_measure_crude = "loghr", user_es_target_measure_crude = "logor") -- metaumbrella's one exotic call -- returns the same 9-column frame with loghr populated and logor NA in 2.0.0, master and the dev tree; metaumbrella never reads the result (x_hr is assigned and unused; x_hr_data is a hand-built frame).
- [revdep-api-compat] metaumbrella's own .check_data() rejects a measure="RR" row supplied only as an odds ratio ("Unknown value + (confidence interval / se / var) of the RR or unknown 2x2 table"), so the x_or / x_or_se / x_or_ci fallbacks in its RR branch are unreachable through umbrella() -- the OR->RR rework cannot change a metaumbrella result even in principle (mu_rr_from_or.R, mu_err.R).
- [columns-registration] (A) Inventory A vs B: all 272 symbols read inside with(x, ...) blocks in convert_df() (extracted from the parsed AST of R/main_convert_df.R) are registered in .check_data()'s expected_cols; the 21 non-matches are function arguments/locals (smd_var, alpha_to_es, pool_sd, ...), not columns. No route can hit 'object not found' for an unregistered column. [inv_A.R, inv_cmp.R]
- [columns-registration] (B) Inventory B vs C: all 274 distinct columns emitted by data_extraction_sheet() across 27 measure values x 2 type_of_measure values are registered in expected_cols (279 entries, 277 unique). No sheet column is unknown to .check_data(). [inv_C2.R]
- [columns-registration] (B2) .check_data()'s grepl() type heuristic agrees with the extraction sheet's own '- numeric / - character / - logical' suffix for every column, including all 11 explicit overrides (cov_outcome_r, n_measurements, n_items, n_response_categories, scale_mean, scale_min, omega_type, omega_estimator, alpha_type, pool_side, yates_chisq). Independently re-derived here; the repo's test-column-type-declarations.R is the reference. [inv_types.R]
- [columns-registration] (C) data_extraction_sheet() runs without error for all 27 documented measure values under both type_of_measure values (54 sheets built); the logor/logrr/logirr/loghr aliases resolve onto or/rr/irr/hr; an unsupported value raises a named error rather than the old internal "object 'dat' not found"; duplicate column names are deduplicated on the way out. [inv_C.R]
- [columns-registration] (D) Inventory D: .method_required_columns() and .method_descriptions() have exactly the same 93 names, and that set is exactly the 93 distinct info_used values convert_df() produces across all 22 measures -- no orphan guidance entry and no hierarchy method without guidance. [inv_D.R]
- [columns-registration] (D2) .get_applicable_methods(measure, suffix) is a strict subset of that measure's real convert_df hierarchy for all 22 measures x both suffixes -- guidance never names a method the measure does not run. [inv_D2.R]
- [columns-registration] (D3) 183 of 263 (guidance method, measure) pairs reach a non-NA es and se when a row is filled with exactly the columns guidance names; the failures are the two plot methods (filed) plus cross-family conversions that additionally need a margin (n_cases / baseline_risk), which is a hierarchy property rather than a guidance error. [test_guidance_sufficiency.R]
- [columns-registration] (E) see_input_data() returns a fully populated table (no NA in name_input_data or corresponding_R_function) for all 12 supported measure values, and rejects the 14 measures it does not cover with a named error matching its own @param text. [inv_E.R]
- [columns-registration] (F) .ci_triplets(): every CI triplet that exists among the registered columns has an entry -- mean/mean_pre/mean_change/ancova_mean/plot_mean/plot_ancova_mean per arm, md, ancova_md, linreg_b, or, rr, logor, logrr, rd, cronbach_alpha, icc, omega, and both user triplets. No registered CI triplet is missing. [inv_flagcols.R]
- [columns-registration] (G) .bounded_columns(): all 17 registered p-value columns are bounded [0,1]; every entry in the list corresponds to a registered column; baseline_risk, small_margin_prop, prop, prop_cases_exp/nexp, cov_outcome_r, r_pre_post_exp/nexp, phi, pearson_r, spearman_r, cronbach_alpha, omega, icc are all covered. Only pt_bis_r is missing (filed). [inv_flagcols.R]
- [columns-registration] (H) .check_data() coercion on hostile input: decimal comma '12,5' -> 12.5 with a warning; a value containing both '.' and ',' stops; '<0.001' and '50%' stop with the column named; ' 12 ' -> 12; ''/' '/'na'/'NA'/'n/a'/'N/A'/'inf'/'Inf' -> NA; factor columns (numeric and character) coerce correctly; a discard='yes' row is removed and row_id re-sequenced contiguously (the documented 'situation' regression is gone). [test_checkdata.R]
- [columns-registration] (I) The nine per-row method columns (rr_to_or, or_to_rr, or_to_cor, smd_to_cor, smd_var, smd_denom, pre_post_to_smd, cor_to_smd, unit_type) work as dataset columns, including as factors and with NA rows falling back to the scalar default; an unrecognised value raises a named error rather than silently substituting. Numerically verified: a per-row smd_var column gives se 0.2348818 (borenstein) vs 0.2369176 (hedges_olkin) on identical data. [test_method_cols.R]
- [columns-registration] (J) No output-column name collision: user columns named es, se, measure, info_used or row_id survive convert_df() + summary() with no duplicated names and no change to the effect size, under split_adjusted TRUE/FALSE and format_adjusted='long'. [test_name_collisions.R]
- [columns-registration] (K) A systematic name-vs-description scan of all 274 sheet columns (arm, statistic, bound direction, type word) found mismatches ONLY in the two blocks filed; the means_post, md, anova, regression, med/quartile, 2x2, or, rr, rd, chisq/phi, r, irr, prop, alpha, omega, icc, plot and user-input blocks are all internally consistent. [scan_sheet_labels.R]
- [aggregate-pool-compare-formulas] pool_arms .pool_sd_cochrane / .pool_sd_cochrane_multi: reproduce sd(c(arm1,arm2)) = 2.664057 and sd(c(arm1,arm2,arm3)) = 3.801753 of the raw data to 7 s.f. - exact Cochrane Handbook 6.5.2.10 / Table 23.3.a formula, verified against a raw-data simulation. [p01_pool_arms_sd.R]
- [aggregate-pool-compare-formulas] pool_arms(method='pool') means: the sample-size-weighted mean equals mean(c(arm1,arm2)) exactly; n_exp, n_cases_*, n_controls_* and time_* are summed; SEs are SD_pooled/sqrt(n_pooled); mean_sd_pooled/ancova_mean_sd_pooled are NA'd; CIs and med/q1/q3/min/max/paired_* are NA'd with the documented warning. [p01_pool_arms_sd.R, p24_misc.R]
- [aggregate-pool-compare-formulas] Every column name built by .pool_cols() exists in data_extraction_sheet() (checked against the union over all measures) - no dead NA-ing targets; the only unhandled _exp columns are three reverse_* logicals. [p20_colnames2.R]
- [aggregate-pool-compare-formulas] pool_arms(method='split'): distributes the shared arm's n and 2x2 counts by floor + remainder-to-first-rows and recomputes n_sample = n_exp + n_nexp per row. [p13_pool_time.R]
- [aggregate-pool-compare-formulas] aggregate_df(dependence='outcomes'): es = simple mean of the cluster, var = (1/m^2)(sum var_i + 2*sum_{i<j} r*se_i*se_j) - matches a hand-coded Borenstein 2009 ch.24 composite for m=2 (se 0.112361) and m=3 (se 0.2146056) to machine precision. Correctly differs from metafor::aggregate.escalc(), which uses inverse-variance weights within cluster. [p05_agg.R]
- [aggregate-pool-compare-formulas] aggregate_df(dependence='subgroups'): inverse-variance weighted mean (0.5187633) and se = sqrt(1/sum(w)) (0.1385271) match hand computation exactly - Borenstein 2009 ch.24 combined subgroups. [p05_agg.R]
- [aggregate-pool-compare-formulas] aggregate_df(dependence='times'): GLS with AR(1) R = cor_unit^|t_i - t_j|, es = (1'V^-1 y)/(1'V^-1 1) = 0.4848794, se = sqrt(1/sum(V^-1)) = 0.1892406 - match hand-coded GLS exactly for m=2 and m=3. [p05_agg.R]
- [aggregate-pool-compare-formulas] aggregate_df col_weighted_mean is a genuine weighted mean ((0.5*50 + 0.7*60)/110 = 0.6090909); col_sum, col_min, col_max, col_fact ('a / b') behave; factor and NA agg_fact keys are handled without phantom groups. [p17_agg2.R]
- [aggregate-pool-compare-formulas] aggregate_df documented example (df.haza, dependence='outcomes', cor_unit=0.8, agg_fact='study_id') runs and is arithmetically right: 170 -> 86 rows, first cluster es = mean(1.2423097, 0.2875756) = 0.7649426 exactly. [p18_agg_doc.R]
- [aggregate-pool-compare-formulas] compare_df: compareDF's round_output_to=3 affects display only - a 10.0004 vs 10.0009 difference (identical at 3 dp) is still flagged; NA vs 0 and NA vs a value are both flagged. [p03_compare.R]
- [aggregate-pool-compare-formulas] compare_df with ordering_columns: reordered rows are realigned by key, keys present in only one sheet get a blank row, columns present in only one sheet are dropped with a warning, and numeric column classes survive insert_blank_rows(). [p04_compare2.R]
- [aggregate-pool-compare-formulas] compare_df tolerance / tolerance_type reach compareDF correctly (ratio 0.05 flags only 0->0.2 and 0->1e-9; difference 5 absorbs 100->104). [p22_tol.R]
- [aggregate-pool-compare-formulas] es_formulas() carries the user's non-default arguments through unchanged: with r_pre_post=0.4, pool_sd=TRUE, smd_var='hedges_olkin', pre_post_to_smd='morris_dav' and smd_denom given as the alias 'control', the is_active row reproduces summary()'s es = 0.5245561 / se = 0.2478978 to 7 s.f. [p11_carry.R]
- [aggregate-pool-compare-formulas] es_formulas() active-formula estimates reproduce summary(object)$es_crude exactly on all 170 rows of df.haza at measure='g' (0 mismatches at 1e-6), despite the internal split_adjusted=FALSE re-run. [p08_active_vs_summary.R]
- [aggregate-pool-compare-formulas] es_formulas() 'no impact' verdict for pre_post_to_smd / cor_to_smd / or_to_cor / or_to_rr / rr_to_or on df.haza measure='g' is CORRECT: varying each of them (plus smd_to_cor, r_pre_post, pool_sd, yates_chisq, unit_type) changes 0/170 es and 0/170 se, because the selected routes are means_sd / means_plot / cohen_d / med_quarts / 2x2 / anova_f / etasq / md_se. [p09_missing_params.R]
- [aggregate-pool-compare-formulas] All 12 option values in .formula_parameters() are accepted by convert_df() (swept every parameter x option): no silently-rejected option that would drop a block into the `failed` list. [p21_opts.R]
- [aggregate-pool-compare-formulas] es_formulas() scale-changing handling: on df.psychom (alpha, icc, prop) deviation / es_min / es_max / spread / se_min / se_max are all NA with scale_change = TRUE, as documented; the documented rr example reproduces the five or_to_rr formulas (1.909 / 1.923 / 1.909 / 2.500, one unestimable) with metaumbrella_cases active and deviation on the natural ratio scale as documented. [p12_psychom.R]
- [aggregate-pool-compare-formulas] The 2026-08-28 audit finding that .parameters_for_measure() omits reachable parameters (cor_to_smd/pre_post_to_smd for the ratio class, smd_denom/or_to_rr/rr_to_or for cor_like) and that conversion_args omits alpha_se_source/omega_se_source/icc_agreement_se and omega_to_es is FIXED in the working tree - verified by reading .formula_parameters(), .parameters_for_measure() and the conversion_args list; not re-filed.
- [guards-invariant-fuzz] Guard sweep over all 93 exported es_from_*/es_variab_* routes (every SD/SE-shaped argument set negative and zero, every CI pair transposed): no sign flip, no negative SE, no transposed output CI, no ES outside its own CI, and a transposed CI returns bit-identical output to the ordered one. Reference: the contract written in R/internal_guards.R. [guard_sweep.R]
- [guards-invariant-fuzz] Invariant (b) SE finite and > 0 wherever the ES is finite: 300 draws x 7 rows on each of 91 routes, 0 violations across d/g/md/r/z/logor/logrr/logirr/rd/nnt/alpha/icc/prop/omega/logvr/logcvr. [fuzz1.R]
- [guards-invariant-fuzz] Invariant (c) ci_lo <= es <= ci_up: same 300x7x91 sweep, 0 violations. [fuzz1.R]
- [guards-invariant-fuzz] Invariant (i) vectorisation: a length-7 call equals the row-wise stack of 7 length-1 calls to 1e-8 relative on every route except es_from_paired_t_single_group (filed). [fuzz1.R]
- [guards-invariant-fuzz] Invariant (j) NA propagation: one NA planted in each numeric argument of each route (all routes, all arguments, 8 draws each) never raised an error and never produced a non-NA number where the reference call had NA. [fuzz2.R]
- [guards-invariant-fuzz] Invariant (d) reverse_*: each contrast-level reverse flag negates d/g/md/r/z/logor/logrr/logirr, swaps the CI bounds and leaves the SE unchanged, on every route. The per-arm flags (reverse_paired_f_exp/_nexp, reverse_paired_t_pval_exp/_nexp) reverse one arm and correctly do NOT negate the contrast. [fuzz_reverse.R]
- [guards-invariant-fuzz] Invariant (e)/(f) g = d * J with 0 < J <= 1 and g_se <= d_se under the default smd_var = 'borenstein': holds on every single-group and two-group SMD route. Two-arm pre/post routes return g_exp - g_nexp with different per-arm J, so g/d there is legitimately not one J. [fuzz2.R]
- [guards-invariant-fuzz] Invariant (g) z = atanh(r): exact on es_from_pearson_r, es_from_fisher_z, es_from_spearman_rho, the 2x2/phi/chisq tetrachoric routes and the OR routes; deliberately unequal on the smd_to_cor = 'viechtbauer' branch, as ?es_from_means_sd documents. [fuzz2.R]
- [guards-invariant-fuzz] CI/SE coherence: implied critical value (ci_up - ci_lo)/(2*se) = qnorm(.975) = 1.95996 to 1e-6 for every z/logor/logrr/logirr/rd/alpha/icc/omega/prop/logvr/logcvr column, and qt(.975, N-2) (1.9630-1.9726) for every d/g/md/mdw column, across all 91 routes; intervals symmetric about the estimate to 1e-8 on those columns. r and nnt are back-transformed / delta-method and asymmetric by design. [crit.R]
- [guards-invariant-fuzz] p-value guard, swept independently of test-input-guards.R: every route taking a *_pval, every p-value argument on its OWN (not only both arms together), at p in {-0.2, 0, 1, 1+1e-7, 1.5, NaN, Inf} — no usable signed estimate outside [0,1], no infinite or negative SE, no error, on all 16 routes. Reference: .pval_or_na()'s stated contract. [pval_sweep.R]
- [guards-invariant-fuzz] es_from_user_crude(): 22 original x 17 target measure combinations gave no transposed CI, no ES outside its CI, no negative SE and no zero SE beside a finite estimate; a negative or zero user_se_crude is neutralised to NA and the SE rebuilt from n (0.2084866, not |-0.2|), and a transposed user CI gives the same answer as the ordered one. [user_fuzz.R]
- [guards-invariant-fuzz] Pre/post kernels and .nonneg_or_na(): a negative mean_pre_sd_exp or mean_change_sd_exp gives d = NA (not the wrong-but-finite variance the guard comment warns about), and an exact zero is preserved where the mean-change wrappers need it. [nonneg.R]
- [guards-invariant-fuzz] baseline_risk guard: baseline_risk = 1 returns NA rather than the documented logrr = 0 with logrr_se = 0 degeneracy, and a scalar baseline_risk recycles correctly on es_from_or_se, es_from_rr_se and es_from_rd_se. [user_fuzz.R, recycle_cases2.R]
- [guards-invariant-fuzz] .validate_unit_type(): 'sd' scales by sd_iv (d = 0.43644 vs 0.21822 raw), 'raw_scale'/'value'/'raw_data' are synonyms giving the raw-unit answer, and 'SD'/'banana' stop(), exactly as R/internal_guards.R documents. [pval_sweep.R]
- [guards-invariant-fuzz] Zero and negative sample sizes: no route can be made to emit a negative SE or a transposed CI from n <= 0; n = 0 gives an infinite SE (zero meta-analytic weight), not a finite wrong one. [guard_sweep.R]
- [guards-invariant-fuzz] tests/testthat/test-input-guards.R currently passes in full (FAIL 0 | WARN 0 | SKIP 0 | PASS 439), so all eight findings are additions rather than known-failing assertions.
- [convert-df-smoke-fuzz] Row-order determinism: 12 fuzz datasets x 11 measures, rows shuffled, summary(flags,guidance) matched on study_id -- 0 differing cells in any column (t356.R).
- [convert-df-smoke-fuzz] Example datasets df.haza (170 rows), df.short, df.psychom x 22 measures with summary(flags=TRUE, guidance=TRUE): no error and no warning of any kind (t356.R).
- [convert-df-smoke-fuzz] Performance on df.haza (170 rows): convert_df 0.85s (g) / 1.03s (or); summary(flags,guidance) 0.61s / 0.51s. No regression visible (t356.R).
- [convert-df-smoke-fuzz] 1-row data.frame for all 26 measure spellings: convert_df + summary run and give sensible values (or=0.375 vs logor=log(0.375)=-0.98081; rd=0.2 control-minus-exposed per the documented convention); no crash, no vectorisation failure (t4_edge.R).
- [convert-df-smoke-fuzz] 0-row data.frame: explicit, informative stop() 'Dataframe ... has no row' for every measure -- deliberate, not a crash (t4_edge.R).
- [convert-df-smoke-fuzz] Fuzz sweep B (70 random datasets x 4 measures, nrow in {1,2,5,40}, default args), excluding the conv.2x2 abort: no NaN, no Inf, no negative SE, no inverted CI, no ES outside its own CI in any summary() output (run_fuzz.R / fuzz_b.rds).
- [convert-df-smoke-fuzz] Fuzz sweep D: 10 random datasets x all 26 measure spellings x 10 convert_df option combinations (split_adjusted, format_adjusted, es_selected auto/min/max/hierarchy, main_es=FALSE, selection_auto paired/adjusted, correct_inputs=FALSE) = 2600 runs. On the 9 default-correct_inputs combos: zero errors, zero negative SE, zero inverted CI, zero ES-outside-CI; the only Inf values were rows with n_exp = 1, all flagged '[INVALID] n_exp = 1: within-group variance is undefined' (run_fuzz3.R / fuzz_d.rds).
- [convert-df-smoke-fuzz] Single-cell mutation fuzz: a fully populated, internally consistent 2-row dataset over ~100 input columns; each numeric column in turn set to 0, to -|v| and to 1e6, x 6 measures with flags+guidance = ~1800 runs. No error, no NaN, no negative SE, no inverted CI, no ES outside its CI, no ES-without-SE; the only two Inf values were user_es = 1e6 converted to an odds ratio (exp overflow), both flagged '[INVALID] ES is non-finite' (run_mutate2.R / mutate2.rds).
- [convert-df-smoke-fuzz] es present with se = NA occurred only for measure = 'nnt', the documented SE exemption (CLAUDE.md).
- [convert-df-smoke-fuzz] Non-default conversion options: 20 arguments over all their documented valid values (rr_to_or, or_to_rr, or_to_cor, smd_to_cor, smd_var, smd_denom, pre_post_to_smd, cor_to_smd, prop_to_es, alpha_to_es, omega_to_es, icc_to_es, alpha_se_source, omega_se_source, icc_agreement_se, unit_type, pool_sd, yates_chisq, selection_auto, table_2x2_to_cor) x 19 measures on a fixed 20-row fuzz dataset: 0 errors and 0 invariant violations; only warnings were the documented or_to_rr='dipietrantonj' reconstruction notices (t2_options.R / t2b.out).
- [convert-df-smoke-fuzz] Argument validation: a bogus value ('banana_xyz') is rejected with an informative stop() for all 18 character options, incl. table_2x2_to_cor and selection_auto -- nothing silently absorbed (t2_options.R).
- [convert-df-smoke-fuzz] flag_options with an unknown name warns explicitly ('Unrecognised flag_options name(s): ... They are ignored') from BOTH convert_df() and summary() (t_flagopt.R).
- [convert-df-smoke-fuzz] Input-type robustness: tibble, data.table, factor columns (numeric and study_id), whitespace-padded numbers, scientific notation, extra unknown columns, a list column, non-default rownames and comma decimals all give identical/valid results; a matrix gives an explicit informative stop (t_input_types.R).
- [convert-df-smoke-fuzz] Inf in a numeric input cell is explicitly treated as missing by .check_data() (row -> NA, rest of the dataset unaffected), verified against the same data with NA (repro_nan_abort.R).
- [convert-df-smoke-fuzz] summary(digits = 1) does not round es/se/es_ci_lo/es_ci_up (the 2.0.1 invariant): all.equal against the default summary() is TRUE for both es and se (t_misc.R).
- [convert-df-smoke-fuzz] discard column accepted in all documented spellings ('yes','removed','TRUE',TRUE, all-NA); rows dropped, row_id re-sequenced, no 'object situation not found' regression (t_misc.R).
- [convert-df-smoke-fuzz] main_es = FALSE runs with es_selected auto/hierarchy and is correctly rejected with minimum/maximum; all 4 convert-level split_adjusted x format_adjusted combinations run (t_misc.R).
- [convert-df-smoke-fuzz] es_selected 'minimum'/'maximum': over 928 rows (25 datasets x 6 measures) the minimum-selected ES never exceeded the maximum-selected ES and both always lay inside the reported [es_min, es_max] diagnostics (t_minmax.R).
- [convert-df-smoke-fuzz] User-supplied hierarchy honoured ('means_se > means_sd' -> means_se, 'student_t > ...' -> student_t, 'anova_f > ...' -> anova_f, 'hedges_g' -> hedges_g), and the documented auto order (SMD value before post-test means) is what convert_df selects (t_hier2.R).
- [convert-df-smoke-fuzz] es_guidance appears only on rows with a missing ES (0 counter-examples over ~1800 row-measure checks) and every column it asks for is genuinely NA at computation time; apparent counter-examples are rows where Tier-1 validation NA'd the value, with the [INVALID] flag saying so (t_guidance.R / t_guidance2.R).
- [convert-df-smoke-fuzz] Natural/log measure aliases agree exactly: over 131 rows es(or) == exp(es(logor)), and likewise rr/logrr, irr/logirr, hr/loghr, with identical log-scale SEs and back-transformed CI bounds to 1e-9 relative (t_alias.R).
- [convert-df-smoke-fuzz] convert_df() is deterministic across repeated runs and summary() is idempotent on the same object (t_alias.R).
- [convert-df-smoke-fuzz] The es_summary_* display string always matches the numeric es / es_ci_lo / es_ci_up at the requested digits: 896 strings across df.haza, df.short, df.psychom x 11 measures, 0 mismatches (t_summarystr.R).
- [convert-df-smoke-fuzz] summary() own arguments swept (flags x guidance x include_raw x formulas, digits=4) over 10 measures: 40 calls, no error and no invariant violation; column counts as documented (t_sumargs.R).
- [convert-df-smoke-fuzz] Awkward-cell handling verified case by case: value outside its own CI (mean, md, or, alpha, icc, omega) -> [INVALID] with the documented per-column treatment; inverted CI -> [INVALID] set to missing; V33a prop-vs-counts and V33b GRIM-style unattainable proportion both fire with correct numbers; malformed '3.0.1' -> explicit informative stop (t_awk2.R / t_awk3.R).
- [convert-df-smoke-fuzz] Quality-flag profile on df.haza at g/md/or/r: 110-138 tokens per measure, of which 110 are the [INFO] duplicate-study_id notice (correct for a multi-outcome dataset), 2 [DISCORDANT], 3-27 [UNUSUAL], and no [INVALID] anywhere (t_haza_flags.R).
- [convert-df-smoke-fuzz] Category H (duplicate study_id) fires and names the sibling row; pool_arms / aggregate_df / compare_df / data_extraction_sheet / see_input_data all run (t_ancillary.R).

## Leads not demonstrated

- [prepost-single-group] n_exp = 1: es_from_means_sd_pre_post_single_group(50, 55, 10, 12, 1, 0.5) returns dw/gw NA (kernel guard) but mdw = 5 with a finite mdw_se = 11.14 and a NaN CI (qt(.975, 0)); through convert_df(measure = 'mdw') the row enters the pool with es = 5, se = 11.14 and the Tier-1 flag '[INVALID] n_exp = 1: within-group variance is undefined (df = 0), SMD cannot be estimated' -- the flag text and the populated mdw SE contradict each other. Input with n = 1 and reported SDs is impossible, so not filed; the fix would be to NA mdw_se when n < 2 in the mdw block, mirroring the kernel's bad_n guard.
- [prepost-single-group] The 'cooper' alias (documented as Cooper 2019 / Borenstein) implements Var(d_rm) = 2(1-r)/n + d_rm^2/(2n) (Morris & DeShon / metafor SMCR form). Borenstein's matched-groups formula in the Cooper handbook and Introduction to Meta-Analysis is V = (1/n + d^2/(2n)) * 2(1-r) = 2(1-r)/n + (1-r) d_rm^2/n, which differs unless r = 0.5 (50% smaller second term at r = 0.8). The package form is the self-consistent one (it is exactly 2(1-r) Var(d_z)), but the citation invites a reader to expect Borenstein's number. Not demonstrable here: neither Cooper 2019 nor Borenstein 2009 is in data-raw/.
- [prepost-single-group] `.paired_t_to_smd()` calls `.d_j(nn - 1)` on ALL rows before filtering out rows with NA paired_t, so a convert_df() sheet that has any row with n_exp in {1, 2} and no paired data at all should emit the 'Hedges' J correction is undefined' warning from the five paired routes. Not reproduced.
- [prepost-single-group] es_from_means_sd_pre_post_single_group() checks length(reverse_means_pre_post) against length(mean_pre_exp) BEFORE the recycling block, so a length-k reverse vector with a scalar mean_pre_exp and vector n_exp/mean_exp errors although the recycling would accept it; the mean-change wrappers pass rep(0, length(mean_change_exp)) and are unaffected. Not reproduced.
- [binary-2x2-phi-chisq-prop] D2b 'SE outlier, ratio method' in a measure = 'r' pool of 2x2 rows: two boundary rows (r = +-1, SE 149 and 3751) push the cohort median SE to 74.6, so the HEALTHY rows (SE 0.107, 0.020) are flagged '699x / 3728x tighter than the cohort median' (p8_pipeline_2x2.R, measure r). Boundary |r| = 1 rows should probably be excluded from the D2/D2b cohort statistics the way un-normalisable rows already are; not filed because the numbers are individually true and the pool is tiny.
- [binary-2x2-phi-chisq-prop] For the boundary tetrachoric row (r = -1, SE 149) the package documents the pair as 'honest -- read it as not identified', yet Tier-2 stamps it '[UNUSUAL] Implausibly large SE for N=40: SE=149.029 (ceiling ~0.63)' and '[UNUSUAL] High correlation: |r| = 1'. Not wrong, but the doc and the flag pull in opposite directions; a boundary-specific [INFO] naming the non-identification would be clearer.
- [binary-2x2-phi-chisq-prop] es_from_2x2_prop() uses round(), i.e. round-half-to-even: prop = 0.25 with n = 10 becomes 2 cases while 0.35 becomes 4, so two proportions equidistant from a half-count are rounded in opposite directions; also 0.29*100 = 28.999999999999996 relies on round() absorbing the float error, which holds for round() but not for floor()/as.integer(). Cosmetic; documented only as 'rounded to integers'.
- [binary-2x2-phi-chisq-prop] es_from_chisq(): a chi-square with df > 1 (an R x C table) is silently treated as 1-df (phi = sqrt(chisq/n)); there is no chisq_df column, and only the roxygen says 'with one degree of freedom'. Not demonstrable as wrong output since the input contract excludes it, but a common extraction error with no flag.
- [binary-2x2-phi-chisq-prop] es_from_phi()/es_from_chisq(): n_sample, n_exp and n_cases are round()ed inside conv.2x2 and the cells are rounded to integers, so a phi reported to 2 dp on a 2x2 rounds to a slightly different table (e.g. Yates 8.60 and uncorrected 9.52 on 40/60/20/80 both round to the same table); a small, non-directional discretisation noise that is metafor's convention, not a metaConvert defect.
- [None] Under smd_var='hedges_olkin' a row with df <= 1 returns d_se = NA (J undefined in the LS inversion) while 'borenstein' returns a finite d_se with g = NA; the two conventions disagree on whether d is usable at n_exp + n_nexp <= 3. Edge case, not demonstrated as a wrong number.
- [None] es_from_means_sd with smd_var / smd_to_cor vectors of length neither 1 nor n_row silently subsets by [sel] (NA -> 'borenstein' fallback in .normalize_smd_var) rather than erroring; not demonstrated to change a default-path number.
- [None] Glass (smd_denom='glass') with a missing mean_sd_exp still returns g (only the control SD is needed) while md is NA on the same row; consistent with metafor SMD1 requiring sd2i only, noted as a possible surprise for users.
- [None] es_from_etasq(etasq = 1) on a direct call returns d = Inf, d_se = Inf (V32 covers convert_df only); a direct-call guard analogous to .pval_or_na() would blank it.
- [None] viechtbauer biserial r > 1 occurred on 20/200 random rows (large |d| at small n); r is kept and z set to NA per the documented policy - not re-filed, but the 10% incidence in a plausible sweep is worth knowing for measure='z' users.
- [None] The new back-fill yields a NEGATIVE n_nexp when n_exp > n_sample: es_from_pearson_r(pearson_r=r, n_sample=100, n_exp=120) silently returns the balanced 50/50 answer (d 0.4671, se 0.1608) with no warning -- direct callers get a silent fallback (inside convert_df the crash finding pre-empts it).
- [None] With both arms AND an inconsistent n_sample (n_sample=200, n_exp=20, n_nexp=80) es_from_pearson_r uses n_sample=200 for r_se/z_se but the 20/80 split for the r->d inversion (d 0.5019 vs 0.5039 for the consistent design); pre-existing precedence, not changed by the diff, and no V15-style flag on a correlation row.
- [None] V47's gate is 1.5x the k=2 closed form (2-item alpha, test-retest ICC), so a legitimate bootstrap SE under the non-normality the package's own simulation documents (alpha closed form 37% too small on dichotomous items) can trip it; only the agreement-ICC case is demonstrated in findings.
- [None] The 'C9' label is used for two different checks in .flag_plausibility() (near-perfect omega, extreme transformed proportion) -- cosmetic, but flag-ID references in CLAUDE.md/NEWS could collide.
- [None] Under omega_se_source = 'closed_form' with a negative omega_se, Tier-1 emits both '[INVALID] Negative input: omega_se set to missing' and V46 on the same row; consistent but two flags for one cell.
- [None] ICC at exactly the k-dependent floor (icc = -1/(k-1), e.g. -0.5 at k = 3 or -1 at k = 2): the closed-form SE is exactly 0, .positive_or_na() turns it into NA and the row silently loses its weight while V25 calls the value 'Mathematically possible'; just above the floor (-0.4999 at k = 3) the SE is 1.6e-05 (~1e8x the weight of an ordinary row) with no flag since V41 fires only strictly below the floor.
- [None] Zero-length input (numeric(0)) crashes all three routes in data.frame(); package-wide (es_from_pearson_r, es_from_means_sd do the same), so not filed as a route defect.
- [None] .normalise_icc_type() has no entry for the one-way ICC(1) / ICC(1,1) / ICC(1,k) (Shrout-Fleiss ICC1, psych 'Single_raters_absolute'), the very case where the shared SE is exact rather than a proxy; it falls to 'agreement' (warned at the route, silent in convert_df -- see finding 1).
- [None] B7b on the hakstian_whalen scale would print 'Raw-scale alpha CI upper bound exceeds 1 ... consider alpha_to_es = bonett' if a HW Wald bound ever exceeded 1 (only for alpha extremely close to 1 with a large SE); cosmetic, not demonstrated on realistic inputs.
- [None] Bonett & Price c coefficient uses |p1+ - p+1| (row-1 vs column-1 margin), so the bonett r is not invariant to which outcome level is coded as 'case': the Ex1 table gives r = 0.3338 as printed but -0.3235 (|r| differs by 3%) when the outcome columns are swapped. This is the paper's own definition (eq 3), not a metaConvert error, but the package cannot know which level the user coded as 'case'; the pearson/digby/tetrachoric routes are invariant. Documentation could say so.
- [None] es_from_cases_time(): crosses_zero uses strict < / > (OR/RR/RD routes use <= / >=), so an IRD CI bound landing exactly on 0 would give nnt_ci = 1/0 = Inf rather than NA. Could not construct a case with integer counts; cosmetic inconsistency only.
- [None] Scalar or / rr / counts with a VECTOR baseline_risk / baseline_rate: es_from_or_se(or = 0.6, logor_se = 0.2, baseline_risk = c(1, 1.2, 0.999)), es_from_rr_se(rr = 2, logrr_se = .2, baseline_risk = c(.1, .2)) and es_from_cases_time(5, 10, 100, 100, baseline_rate = c(.1, .2)) abort with an opaque '$<-.data.frame: replacement has 3 rows, data has 1' error instead of a named length check (es_from_rd_se recycles). An error rather than a wrong number, so a usability nit.
- [None] .rr_from_or_se() doc comment says it 'Falls back to the reconstructed-table quartet whenever logor_se is missing (the es_from_or() imputed-SE route)'; on the es_from_or() route logor_se is NOT missing (it is the imputed value), so the imputed SE is propagated by the Katz/Woolf ratio (measured ratio 0.63), not fallen back. Behaviour is defensible, the parenthetical is wrong.
- [None] or_to_rr = 'dipietrantonj' on a table with no real reconstruction returns NaN (es_from_2x2 on NaN cells, because the 'length(estim) < numb' guard does not trigger for a 2-candidate list of NaN tables) while the warning says 'returned as NA'; is.na() is TRUE either way so nothing downstream differs.
- [None] The Bonett route feeds whatever OR the caller supplies; on the 2x2 route (not this area) the +0.5 is only added for zero cells, so Bonett & Price Ex2 (4,6,1,89) comes out .866 rather than the paper's .831, which used the always-corrected OR of eq 5. Convention question for the 2x2 auditor.
- [None] rr_to_or = 'metaumbrella' has no exact solve even when all four margins are supplied (a = RR*n1*n_cases/(n2 + RR*n1) recovers the table exactly on the tables tried); folded into finding 1's fix rather than filed separately.
- [prepost-two-group] Package-wide, outside the assigned files (R/internal_check_data.R:305-308): a reverse_* column typed numeric 0/1 (or 'yes'/'no') is silently coerced to all-FALSE by as.logical() after the character round-trip (as.logical('1') is NA -> FALSE), for global AND per-arm reverse columns alike -- reverse_means=c(0,1), reverse_paired_f=c(0,1), reverse_paired_f_nexp=c(0,1) are all ignored, while c(FALSE,TRUE) and c('FALSE','TRUE') are honoured. Direct calls honour 0/1 through .arm_direction_flag(). A silent direction loss (probe6_flag01.R), but it belongs to the data-check area.
- [prepost-two-group] Morris (2008) Table 5 variances are his exact small-sample eq. 16 (d_ppc1) / eq. 25 (d_ppc2) with (n-1)/(n-3) and (N-2)/(N-4) factors; the package reports the large-sample Viechtbauer/SMCRH form (study 3: 0.143 vs Morris 0.13 for d_ppc2; 0.319 vs 0.19 for d_ppc1). Documented as a convention and MC-calibrated in tests_save, so not filed -- but the Rd for es_from_means_sd_pre_post says pool_sd = TRUE 'is Morris's d_ppc2 (his eq. 8-9)' without saying the variance is not his eq. 25; a one-line note there would pre-empt a reader who checks Table 5.
- [prepost-two-group] n_exp = 0 on es_from_means_sd_pre_post returns md_se = Inf and md CI (-Inf, Inf) rather than NA while d/g are NA (kernel n >= 2 guard); md at n_exp = 1 is finite. Cosmetic; Category A catches Inf in summary() (probe4_ci_md.R).
- [prepost-two-group] E6 flags a within-subject (gw) pool whose rows mix morris_dz and bonett through a per-row column; its message recommends 'morris_drm' (or 'bonett') 'to put pre/post rows on the raw-score-SD metric of the endpoint rows' although a gw pool has no endpoint rows -- wording only (probe5_E6E7.R).
- [ancova] Cooper p. 230 worked example prints v_d = 0.0222 (SE 0.1490) for d = 0.3895, n = 50/50, R = 0.7; neither the 2(n1+n2) denominator of eq. 12.26 nor the 2(n1+n2-2-q) visible in the OCR of the example reproduces it (both give 0.0212) -- a source typo, not a package issue; the package implements eq. 12.26 as printed and matches compute.es
- [ancova] Internal comment at R/internal_multiple_formulas.R:1331-1335 ('n_cov_ancova therefore enters only the confidence-interval degrees of freedom') is stale: since the Fisher back-transformed CI, n_cov_ancova is an unused argument of .smd_to_cor() (no use inside the function beyond the signature)
- [ancova] ANCOVA routes need n_exp AND n_nexp explicitly; a row with only n_sample is NA with guidance naming the arm columns, whereas .es_from_d() would back-fill balanced arms from n_sample -- a design choice, not filed
- [ancova] es_from_ancova_means_sd / es_from_ancova_means_se accept one arm with a zero or negative SD when the other arm is positive (they enter squared into the pooled SD), matching the crude es_from_means_sd behaviour; Tier 1 catches it in convert_df, so not filed
- [ancova] Direct calls es_from_etasq_adj(etasq_adj >= 1) and es_from_ancova_f(ancova_f < 0) return Inf/NaN; in convert_df V32 handles eta-squared, but there is no bound check on ancova_f (negative F) -- minor input-validation gap, not demonstrated as a wrong number
- [correlations-regression] cor_to_smd = 'mathur' SE is the published formula (verified) but a 20,000-rep MC at rho = .5, sd_x = 2, n = 100 gives empirical SD(d) = 0.0557 vs formula 0.0621 (~11% conservative): the term 1/(r^2 (n-3)) ignores that d = b/s_resid, for which Var(b)/b^2 = (1-r^2)/(n r^2) would give 0.0541. A property of Mathur & VanderWeele's approximation, not a package error; worth a doc note.
- [correlations-regression] es_from_pearson_r() with n_sample AND both arms where n_exp + n_nexp != n_sample (multi-arm study): r_se/z_se use n_sample, transf.rtod uses the two arms, J uses n_sample - 2 -- a mixed design with no flag other than V15. Not shown to be wrong for a defined estimand.
- [correlations-regression] es_from_pearson_r(pearson_r = 1): r_se = 0 so d = 2.689 (viechtbauer maps r = 1 to a finite biserial d) with d_se = 0, i.e. infinite weight on a direct call; C2 catches it in summary(). A |r| >= 1 -> NA guard at the route (as es_from_icc has) would be cleaner.
- [correlations-regression] es_from_pt_bis_r_pval() / es_from_cohen_d(): the reverse_* default is rep(FALSE, length(n_exp)), not the ES length; with a scalar n_exp and a vector p it is length 1 and only works because it is recycled downstream -- fragile, not currently wrong.
- [correlations-regression] In es_from_linreg_t(), Hedges' J for the d -> g step uses n_sample - 2 rather than the regression residual df n - q - 2 that defines rp; a convention question (the partial-r d is documented as approximate), not demonstrated as an error.
- [user-input-route] irr/hr entered with a natural-scale SE get no 'SE may be on the natural scale' warning because ratio_se_check runs after irr/hr are relabelled logirr/loghr (noted by the previous audit's verifier; the fix kept or/rr only). No wrong number to demonstrate.
- [user-input-route] A 'g' pool silently loses every user OR row lacking n_exp/n_nexp (g NA because J is undefined) while d/r/z are produced; consistent with es_from_or_se(), so not filed - guidance = TRUE names the columns.
- [user-input-route] The 'd' branch mirrors dw only, not gw, whereas the 'g' branch mirrors gw; harmless because measure = gw reads the g column, but the two branches are asymmetric and a future consumer of the gw slot would see NA.
- [user-input-route] es_from_rr_se()/es_from_or_se() with baseline_risk but no counts return logor/logrr NA under the default or_to_rr = 'metaumbrella_cases' / rr_to_or = 'metaumbrella' (user rr + baseline_risk 0.2 -> logor NA while nnt is produced); the user route merely inherits it - belongs to the OR/RR auditor.
- [user-input-route] The user route has no user_pval_* column, so the '(d) es + pval' mode of the assignment does not exist on this route; a p-value entered for a user ES has no entry point at all (possible feature gap, not a defect).
- [convert-df-wiring] .extract_es() has no else-branch for measure == "omega" (R/internal_generate_df.R:270). If a frame ever carried an 'omega' column without omega_se/omega_ci_lo/omega_ci_up — or no 'omega' column at all in an omega run — x$value would never be created and the cbind in .generate_df() would silently drop a column. Unreachable today (verified over every frame of every measure), but every other measure has the guard.
- [convert-df-wiring] .or_route_requested (R/main_convert_df.R:790) reads `hierarchy` without checking es_selected, so a user running the default es_selected = 'auto' (where hierarchy is ignored for selection) who left a hierarchy string containing the token 'or' disables the suppression of the marginal es_from_or() reconstruction. The consequence is only an extra comparator in n_estimations / E1 / E3, so I could not demonstrate a wrong number.
- [convert-df-wiring] Under format_adjusted = 'long' (and under main_es = FALSE with split_adjusted = TRUE) .flag_es_quality() is called with suffix = '', so .v_flag_matches_scope() is never applied and every Tier-1 V flag appears on BOTH the crude and the adjusted row of a comparison — including adjusted-only ones (ancova / cov_outcome_r / *_adj) on a crude row and crude-only ones on an adjusted row. Same root cause as finding 1; arguably defensible since it is the same raw row, but it differs from the wide format.
- [convert-df-wiring] convert_df() lowercases `measure` only AFTER .validate_input_data() has been called with it, so measure = 'MDw' or 'ICC' silently loses every Tier-1 check that keys on the measure string (V26's within-subject test, V44's reliability scoping, V46's omega note) while still producing the right effect size.
- [convert-df-wiring] Under es_selected = 'minimum'/'maximum' the `measure` column is left at whatever the hierarchy pass wrote (R/internal_generate_df.R:616 assigns it to itself). For a user_input row whose original measure differs from the target, the hierarchy pass writes the user's measure; if min/max then selects a native route, the reported `measure` describes the wrong route. I could not build a case where this changes a number.
- [convert-df-wiring] The displayed dispersion_es and diff_min_max columns are on the natural ratio scale under exp = TRUE, while the E1/E3 flags that consume them use the log scale (dispersion_es_log, log(max)-log(min)). The 'max dev:' figure printed in es_consistency is therefore not the quantity E1's threshold names — cosmetic, but confusing beside the flag text.
- [convert-df-wiring] `reverse_means_change_variability` is in .check_data()'s expected_cols (internal_check_data.R:147) and so materialises as a column of raw_data, but no route reads it and it is not in data_extraction_sheet(); a user who fills it in gets silence. There is no change-variability route in the package.
- [convert-df-wiring] es_from_rr_pval receives its reverse flag by PARTIAL matching (`reverse_rr = reverse_rr_pval` against the formal `reverse_rr_pval`). It works today and is verified, but adding a `reverse_rr` formal to that route would silently change which column is honoured with no error.
- [flags-tier2-a] C9's Freeman-Tukey band (es < 0.05 or es > 1.52) is unreachable at moderate n: the attainable FT range at n=50 is roughly [0.070, 1.500], so a 0/50 or 50/50 proportion is never flagged, while the same data under prop_to_es='logit' is flagged once n >= ~200. Both thresholds correspond to the documented p < 0.002 / p > 0.998 only asymptotically. Not filed -- no wrong number, and it is arguably the intended 'extreme on the analysis scale' semantics.
- [flags-tier2-a] C10's measure list is c('d','g','dw','gw','logor','logrr','nnt','rd') and omits loghr, logirr, md and mdw, all two-group measures whose arm imbalance matters identically. CLAUDE.md's 'loghr is included in every Tier-2 measure list' enumerates B2/B2b, C5, D1, E1/E3, E5 and G but not C10, so the omission may be deliberate; I could not demonstrate a harm.
- [flags-tier2-a] Two different checks carry the comment label 'C9' in .flag_plausibility (near-perfect omega and extreme transformed proportion). Cosmetic; CLAUDE.md's numbering assigns C9 to omega.
- [flags-tier2-a] df.haza at measure='r' produces point estimates of r = 1.09 / 1.07 / 1.048 / 1.033 / 1.022 from cohen_d, means_sd, med_min_max and the ANCOVA routes under the DEFAULT smd_to_cor='viechtbauer', each correctly stamped '[INVALID] r outside [-1, 1]' by B1. The flag is right and the number is wrong; .smd_to_cor() already warns about it, so this belongs to the smd_to_cor area. The knock-on inside my area is that F1's (1-r^2) scaling is skipped for |r|>1, so those rows also collect an 'Implausibly small SE' flag they would not otherwise get.
- [flags-tier2-a] df.haza at measure='r' has a 2x2 tetrachoric row returning r = 1 with se = 23726.566 (F2 'Implausibly large SE for N=83'). The flag is correct; the SE is a degenerate-table artefact of .tet_r, outside this assignment.
- [flags-tier2-a] .flag_se_sample_size(es, se, measure, n_total = NULL) errors inside `!is.na(NULL) && ...` instead of returning empty flags. Internal signature only, not reachable from convert_df/summary; not filed.
- [cross-route-consistency-continuous] es_from_plot_means() returns all-NA when the two arms carry DIFFERENT error-bar types (e.g. an SD bar on exp and an SE bar on nexp): the SD attempt is NA for nexp, the SE attempt NA for exp, the CI attempt NA for both, so the row is silently dropped although the information is complete. Demonstrated (d/d_se/md all NA vs 0.8834522/0.2705009/2 when both arms carry SD bars), but I could not show that mixed-bar plots occur in practice and the three-tier SD>SE>CI fallback is a deliberate design, so I did not file it.
- [cross-route-consistency-continuous] |r_pre_post| = 1 is treated asymmetrically across the pre/post input shapes. .guard_r_pre_post() NAs r at |r| >= 1, which kills the pre/post-MEANS shape (es_from_means_sd_pre_post_single_group -> d = NA) while the mean-change and paired-t shapes survive, because .pre_post_cross() short-circuits to 0 when one SD is 0. The same study entered as (sd_pre=3, sd_post=3.3, r=1) gives NA and as (mean_change_sd=0.3, r=1) gives d_z = 10; at r=-1 the pair is NA vs 0.47619. NEWS 2.0.1 announces the r=1 fix for the mean-change route only, so this may be deliberate, and r = +-1 exactly is a pathological report.
- [cross-route-consistency-continuous] The p-value routes (student_t_pval, anova_pval, pt_bis_r_pval, md_pval, ancova_*_pval, mean_change_pval) return NA whenever the reported two-sided p underflows to exactly 0 in double precision — reachable at n ~ 3000 with |d| ~ 4.6 (t = -127). This is the documented .pval_or_na() guard, but it means a large, precisely reported study silently drops out where every other route succeeds; a study reporting 'p < 0.001' would be unaffected.
- [cross-route-consistency-continuous] smd_denom is honoured only by the endpoint-means family, and convert_df's hierarchy ranks es_cohen_d ABOVE es_means_sd_raw, so a user who sets smd_denom = "glass" and also supplies a cohen_d column gets the POOLED standardiser in summary() (verified: 0.4808649613 selected while the glass route returned 0.4517682061). convert_df prints an explicit note naming this limitation, so it is documented rather than a defect — but the note does not say the hierarchy can override the requested standardiser on rows that do carry means and SDs.
- [cross-route-consistency-continuous] CLAUDE.md's ANCOVA attenuation closed forms are written with D = (xbar_exp - xbar_nexp)^2 / SS_x. SS_x must be the WITHIN-group sum of squares of the covariate; with the total SS_x the first formula gives 0.911845 instead of the documented and measured 0.892915. This is standard ANCOVA notation, so probably not worth a doc change, but it cost one wrong reproduction.
- [cross-route-consistency-binary-cor] Cross-route SE for RD/NNT differs by up to 35% depending on which column a study is entered in (2x2 0.03873 vs or_se 0.02535 vs rr_se 0.04675 on the 180/20 vs 140/60 table), because the OR->RD and RR->RD conversions are delta methods that treat baseline_risk as a known constant. The consequence is inferential: on the 30/70 vs 15/85 table the RD CI is [-0.264,-0.036] from the 2x2, [-0.296,-0.004] from or_se and [-0.316,+0.016] from rr_se, i.e. the same data are 'significant' or not depending on the input column. Not filed because each formula matches its documented derivation (es_from_stand_OR.R:620-622, es_from_stand_RR.R:208-209).
- [cross-route-consistency-binary-cor] For measure = "r"/"z" the same 2x2 study gives r = 0.31126 (tetrachoric, from raw cells) but r = 0.29478 (or_to_cor = 'bonett', from OR + SE), a 5.3% difference with different SEs. Both conversions are documented and independently validated here (metafor RTET, Bonett & Price 2005), so this is a documented estimand difference — but a pool mixing 2x2 rows with OR rows silently mixes the two, and nothing flags it (contrast E8, which exists for exactly this shape of problem in the z column).
- [cross-route-consistency-binary-cor] The phi/chi-square fallback (no n_cases/n_exp) returns d and g but sets logor/logrr/rd/nnt to NA, whereas es_from_pearson_r() on the identical r returns logor = 0.8977 via the Cox transform on the d it just produced. The asymmetry is stated in the fallback warning, but the OR is derivable from the value the same function already returned.
- [cross-route-consistency-binary-cor] es_from_logreg_t() returns ratio/RD/NNT point estimates on rows where logreg_t is NA (its logor_se/logrr_se are then NA). It sits last in or_list_L2 so it rarely matters for or/rr, but it is what wins the measure = 'nnt' hierarchy on RR rows (see the filed NNT finding). Worth deciding whether that route should self-blank without its own statistic.
- [cross-route-consistency-binary-cor] The dipietrantonj warning text asserts ambiguity whenever baseline_risk is missing, even when a supplied margin resolves it; a broader fix would filter estimraw's candidate list against every supplied margin before composing the warning.
- [diff-committed-routes] es_from_cases_time() is the one of five NNT-bearing routes NOT switched from (ci_lo < 0 & ci_up > 0) to (ci_lo <= 0 & ci_up >= 0) in the Altman discontinuity test (R/es_from_stand_IRR.R:146 vs es_from_2x2.R:311, es_from_stand_OR.R:649, es_from_stand_RD.R:160, es_from_stand_RR.R:236), while the comment added at es_from_2x2.R:309 says 'as on the four sibling routes'. A person-time NNT bound landing exactly on 0 would return Inf where the four siblings return NA; I could not construct inputs making ird - qnorm(.975)*ird_se exactly 0 in double precision, so this is an unfired sibling gap rather than a demonstrated wrong value.
- [diff-committed-routes] Under smd_var = "hedges_olkin" the r/z conversion sees the LS2 variance on rows where .es_from_d() defaulted d_se (deliberate, documented at internal_es_from_d.R:246) but the LS variance on rows that SUPPLY d_se (every pre/post route), so r_se picks up the J^2 convention factor on one family and not the other. Plausibly intended ('a supplied d_se must pass through untouched'), but the two families end up on different conventions for the same option.
- [diff-committed-routes] es_from_2x2() now feeds RAW (uncorrected) cells to the tetrachoric route, so a zero-cell table exports r = -1 with r_se = 149.03 (metafor's boundary pair) where 2.0.0 exported the +0.5-corrected -0.856. Documented in NEWS and in .tet_r(), and the huge SE makes the weight negligible -- but the point estimate is now a saturated +/-1 that the high-|r| plausibility flag will fire on for every zero-cell table in an r pool.
- [diff-committed-routes] .or_to_rr()'s 'dipietrantonj' branch still returns the reconstructed table's logrr_se rather than propagating the reported logor_se the way .rr_from_or_se() now does for metaumbrella_cases/_exp. Probably correct (estimraw reconstructs from the OR *and its CI*, so the table already carries the reported precision), but it is the one or_to_rr branch not revisited in this round.
- [diff-committed-routes] es_from_or_se() with or <= 0 returns logor = NA but leaves logor_se = 0.2 and d_se = 0.1102658 populated -- dangling SEs beside an NA estimate. summary() drops the row on the NA estimate so nothing wrong reaches a pool, but the returned data.frame is internally incoherent.
- [diff-committed-routes] .solve_2x2_from_or()'s snap rule depends on .count_decimals() (in internal_flags.R) flooring at 1 decimal for whole numbers. If that helper ever returns 0 for an integer, any table with OR in [1.5, 2.5) would be accepted for or = 2 -- exactly the 16/24/14/46 failure the commit message says it fixed. Worth a pin in the 2x2 tests rather than relying on an unrelated flag helper.
- [regression-vs-master] D3/V27 "SD outlier" (new, default-on for md/mdw) fires 12 times on df.haza at measure="md"/"mdw" (e.g. "spread = 0.083 is 25.6x below the pool median (2.122)"). df.haza is a heterogeneous demo dataset rather than a single-outcome pool, so I cannot show these are false positives; but CLAUDE.md justifies default-on for md/mdw with "those pools share a common outcome scale by construction ... so the check cannot false-alarm from scale mixing", and the package's own shipped example dataset is a counterexample if any user runs measure="md" on it. Worth a specificity pass by whoever owns the flags area.
- [regression-vs-master] NEWS 2.0.1 says the 2x2 tetrachoric fix replaces "an interior estimate whose standard error was 17x to 27,000x too small". On df.haza row 51 (James_2021, cells 42/0/40.016/0.984) the observed ratio is 23726.566/0.3653502 = 64,940x, outside the quoted range. Probably an under-stated descriptive range rather than a defect, so not filed.
- [regression-vs-master] es_from_2x2 on a zero-cell table is knife-edge dependent on metafor's RTET solver: escalc(ai=42, bi=0, ci=40.016, di=0.984) returns vi = NA for di typed as the literal 0.984 but vi = 5.6295e8 (se 23726.57) for di = 0.984 + 2e-15, which is the value actually stored in df.haza$n_controls_nexp[51]. metaConvert therefore exports r = -1 with se = 23726.57 for that row (and it reaches summary()) while declining the arithmetically identical table entered at full precision. Upstream behaviour, not obviously a metaConvert defect, but it makes the boundary-export policy non-reproducible across data entered at different precisions.
- [regression-vs-master] The |r| > 1 rows produced by the default smd_to_cor = "viechtbauer" (Ashby_2019 1.0896, Rorn_2018 1.0215, al-Zamani_2019 1.0698, adjusted 1.0476) now come back with es and se present but es_ci_lo/es_ci_up = NA. es and se are byte-identical to master and the CI loss is a documented consequence of the z-NA fix, so it is not a regression - but the resulting row is an out-of-range correlation with a finite, poolable SE and no interval at all. Noted because it is the shape most likely to be mistaken for a regression.
- [regression-vs-master] convert_df() on a single row returns an es_logreg_t frame lacking the d/g/r/z columns for rows carrying no logreg_t (32 cells on the 64-row synthetic set), where the batch run returns those columns as NA. Identical on master and on the current tree, so not a regression; a caller indexing cv$es_logreg_t$d by name would still break on 1-row input.
- [regression-vs-master] Two synthetic families produced no estimate in EITHER tree (beta_std with beta_std/n_covariates/arm sizes; cohen_d_adj, which yields d = 0.66 but d_se = NA and g = NA). Identical in both trees so not a regression, but my synthetic rows may simply be missing a required input - the adjusted-d-with-no-SE path in particular is worth a look by the adjusted-scope auditor.
- [prior-audit-closure-major] checks.R:23 PKG_ROOT is still a hard-coded absolute path with no DESCRIPTION/Version assertion (the audit's fix asked for rprojroot/getwd plus an assertion). In THIS tree the constant happens to name the audited repo (DESCRIPTION Version 2.0.1) and the BASELINE constants were refreshed to 4538/7223/957, so the filed defect -- 'every release gate validates metaConvert 1.1.0' -- does not reproduce and I could not demonstrate a wrong result. The fragility (a second checkout elsewhere silently checks the wrong tree) survives. checks.R is in .Rbuildignore and is not shipped, so I did not file it.
- [prior-audit-closure-major] V26 still false-fires on a correctly computed paired CI whenever r_pre_post is NOT supplied. Measured band on the current tree: fires for r <= 0.30 at n = 10, r <= 0.20 at n = 20-30, r <= 0.15 at n = 50-100, r <= 0.10 at n = 300-1000. This is the accepted residual of decision D10(a)+(b) and is documented in CLAUDE.md and NEWS, so not filed -- but the check's specificity is still r-dependent in exactly the low-correlation region it is aimed at, and its output there should not be read as deterministic.
- [prior-audit-closure-major] man/convert_df.Rd no longer contains a 'Hierarchy' section naming the adjusted-SMD order, so I could not confirm whether the DOC half of the adjusted-SMD finding (audit line 1359) was closed by rewriting that section against the assembly now at R/main_convert_df.R:1728 or by deleting it. Outside my assigned range (DOC block); worth one line from whoever owns it.
- [prior-audit-closure-major] es_from_or_se() emits the 'or_to_cor = bonett: row(s) 1 do not carry the inputs this conversion requires' message on rows that DO satisfy the nn_miss gate as written (n_sample + n_exp + n_cases present, margins coherent), e.g. inside a convert_df(measure='or') run on a fully populated sheet. I saw it fire twice per run on data where the fallback set should be empty. I could not isolate the call site in the time available and it changes no number I could find, so it is a lead, not a finding -- but the message tells the user a conversion was substituted when the printed r matches the bonett value.
- [validation-set-regression] 41065428-ERROR-MD team rows 2/4/8 return es = NA with guidance 'No partial input data found', but row 4 does carry med_exp/min_exp/max_exp and row 8 med_exp. The message is literally false for those rows; .diagnose_missing_data() only looks at columns 'specific' to a method applicable to the target measure (mdw), and med_min_max is a between-group method. Consistent with the documented design, so not filed, but the wording misleads.
- [validation-set-regression] V30 ('Baseline SD copied into endpoint slot') newly fires on two SAFE-annotated rows (41662125 team row 9 Jordans, where BOTH arms tie 7.16/15.21 and both endpoint means are also 8.30; 41946661 row 1 Elzanaty, single-arm tie 86.52). Both are genuine byte-identical ties, so V30 behaves as specified - but note that in 41946661's encoding the nexp arm IS the baseline of a single-group pre-post design, so mean_sd_nexp equals mean_pre_sd_nexp by construction on every row; V30 escapes firing on all 11 only because mean_pre_sd_nexp is absent from the sheet. A within-group (mdw/dw/gw) measure arguably should suppress the nexp-arm half of V30.
- [validation-set-regression] The supplement's own baselines are stale in ways I could not attribute to the package: flag_audit.csv still references the retired 41527675 pool, an 80% CI-overlap threshold (now 85%) and the old 'High dispersion ... SD =' wording (now 'max|ES - median| ='); README-41946661.md says 'measure = mdw - 4 flags total' where the current forest pass raises 8; _helpers.R::load_folder_results() reads pass_b$es_crude, which for 41663946-SAFE-HR is all-NA unless the verify script's crude<-adjusted merge is applied.
- [validation-set-regression] D2's logOR branch has the same solved-vs-fallback scale mix demonstrated for logRR in finding 1 (a row whose .estimate_n_from_or_and_n_exp() table is merely searched, or whose arm exceeds 5000, gets se*sqrt(N)/4 while its solved peers get ~1.0). I did not construct a failing logOR pool - the validation set's only OR pool carries no arm sizes so all its rows keep the raw SE uniformly - but the code path is identical and the fix should cover both.
- [flags-tier1-a] D3/V27's within-subject n_total fallback (se * sqrt(n_total)) is right only if n_total is the number of SUBJECTS; on an mdw row extracted from a two-arm sheet n_total is n_exp + n_nexp, which would make the implied SD sqrt(2)x too large - the same error class the comment says it fixed for the n_exp branch. I could not construct a row through convert_df with n_exp missing but n_total populated, so this is undemonstrated.
- [flags-tier1-a] V16 raises '[INVALID] n_exp = 1: within-group variance is undefined (df = 0), SMD cannot be estimated' but corrects nothing even under correct_inputs = TRUE, and es_from_means_sd still returns a finite d/g for such a row (the pooled SD collapses to the other arm's SD). Either the severity or the missing correction looks wrong, but I did not show the emitted number is wrong.
- [flags-tier1-a] n_covariates and n_cov_ancova appear in neither .positive_columns() nor .bounded_columns, so a negative covariate count is unchecked; not demonstrated to produce a wrong number.
- [flags-tier1-a] CLAUDE.md documents V8 ('Zero cell in 2x2 table - warn only') without noting it is gated by enable_informational (default FALSE), so by default only the always-on double-zero V8b fires. Possible stale doc, but the code comment is explicit so it may be intentional.
- [flags-tier1-a] V7's five triples run sequentially on the already-mutated frame, so the first firing triple's NAs mask any later triple on the same row (a within-arm mismatch hides a row-margin mismatch). Intended cascade, but the flag count then understates how many relations are broken.
- [flags-tier1-a] V33a is tagged [INVALID] while its own comment calls the check 'warn only, with the data preserved'. Other warn-only checks in the range (V24, V28, V29 tier 1, V16) also use [INVALID], so this is probably intended.
- [flags-tier1-a] V3 can fire on a row whose value lies outside its CI, and V4 then also emits an 'Asymmetric CI' [INFO] on the same triplet under correct_inputs = FALSE (avg_dist can still be positive). Cosmetic double-reporting, not shown to be harmful.
- [flags-tier1-b] V35 (2x2 event-rate span in a correlation pool) also carries no quoted column, so it duplicates into flags_adjusted (p19.R). Left as a lead rather than filed because the column it would naturally quote (n_cases_exp) is in .v_flag_matches_scope()'s 'shared' list and would appear in both scopes anyway.
- [flags-tier1-b] V47 can false-fire on a legitimate raw closed-form alpha SE at n = 4 or 5 with k = 2: se_raw = 2(1-a)/sqrt(n-2) exceeds the pmin() ceiling (which collapses to 1-a for n < 11) whenever n < 6. Not filed: no reliability study has n = 5.
- [flags-tier1-b] On the DEFAULT path, an alpha row missing n_items and an ICC row missing n_sample or n_measurements both leave the pool with es = NA and no Tier-1 flag -- the same silence V46 was written to end for omega (p23.R). Also true for alpha_se_source = 'reported' with no reported SE (opt-in). Not filed because summary(guidance = TRUE) names the missing columns in all three cases; but the parity sweep test-reliability-route-parity.R does not list this as a deliberate asymmetry.
- [flags-tier1-b] A mistyped cronbach_alpha_ci_up (1.05 or 9.4) makes es_from_cronbach_alpha() silently discard the reported CI and fall back to the closed-form SE, reporting alpha_se_source = 'closed_form'; nothing records that the user's CI was unusable (p14.R, p26.R).
- [flags-tier1-b] CLAUDE.md cites 'tests/testthat/test-V32-etasq-bounds.R' and 'test-V30-baseline-copied-endpoint.R' (both actually in tests_save/checked/, which .Rbuildignore excludes from the tarball, so R CMD check never runs them) and 'tests/testthat/test-yates-chisq-per-row.R' / 'tests/testthat/test-ES-STAND-RD.R (134 tests)', which exist nowhere -- grep -rl yates_chisq tests/ and grep -rl es_from_rd_se tests/ both return nothing. Outside this assignment's area, so listed rather than filed.
- [flags-tier1-b] V44's se_reported / uses_closed_form gates also mean the check never sees a row whose reliability SE will come from a reported CI even though that CI could itself be the thing at fault; not demonstrated as a defect.
- [flags-tier1-b] .count_decimals() returns 1 for an integer ('integers assumed at least 1dp precision'), so V33/V4/V28 use a +-0.05 rounding pad rather than +-0.5 on integer-valued inputs. Deliberate per the in-code comment, but it makes those checks stricter on integers than the reported precision justifies.
- [flags-tier2-b] On a pool where the D2 logOR solved-table normalisation is EXACT (2x2 cells supplied, so every normalised SE is 1.000 to ~16 digits), IQR(se_for_iqr) is exactly 0, the D2 IQR gate never opens, and only D2b's 10x ratio gate remains: a single SE multiplied by 2, 3, 5, 8 or 10 is not flagged (only >10x is). I could not turn this into a finding because when the cells are present metaConvert computes the SE itself, and any realistic user_es/user_se pool carries enough rounding noise for the IQR gate to open (verified: a 20-row rounded OR pool catches a 5x SE error on row 7).
- [flags-tier2-b] .flag_cross_row_outliers() tolerates measure = NULL in its D1 min_dev switch (`if (is.null(measure) || !nzchar(measure)) min_dev <- 0`) but crashes one block later on `if (measure %in% c("d","g") ...)` with "argument is of length zero". Internal (@noRd) and .flag_es_quality() always passes a string, so not user-reachable; the two blocks nonetheless disagree about whether NULL is supported.
- [flags-tier2-b] Under main_es = FALSE, Category H builds its row references with .row_ref(others, sid) where the indices are positions in the comparison-REPRESENTATIVE subset, not rows of the returned data.frame, so "row N" could name the wrong row. I could not exercise it: summary(..., main_es = FALSE, format = "wide", split_adjusted = TRUE) returned one row per comparison in my tests, making the representative subset the identity.
- [flags-tier2-b] D1's min_dev for measure = "rd" is 0.3 on both the risk scale and the person-time (incidence rate difference) scale. An IRD is typically 1e-3 to 1e-1 events per person-time, so the floor makes D1 unreachable for a rate-scale rd pool. B3/B6/B6b already stand down for those rows via .rate_scale_methods(); D1's floor is not rate-aware. Not demonstrated as harmful because I had no realistic rate pool with a genuine ES outlier.
- [flags-tier2-b] df.haza at measure = "md" raises seven "[UNUSUAL] SD outlier" (D3/V27) flags. Inspecting them, they are rows on genuinely different instrument scales (Theory of mind SD ~0.3 against a pool median spread of ~2.8) — i.e. the scale-mixing case D3's own documentation says cannot happen for md ("you cannot pool raw differences across instruments"). Correct behaviour given the pool, but the stated justification for making D3 default-on for md does not hold for the package's shipped example data.
- [flags-tier2-b] D2b's decision uses the normalised SE while se_raw_med (the median it reports) is taken over ALL rows with a finite positive SE, including rows excluded from se_for_iqr. Cosmetic; folded into the D2b message finding.
- [flags-tier2-b] Passing flag_group to BOTH convert_df() and summary() (which is what the warning tells the user to do for the Tier-1 half) still emits the "retunes only the latter" warning from the summary() call, even though the stored option already matches. Harmless but noisy; not filed because the documented minimal path (convert_df only) is warning-free and inherits correctly.
- [revdep-api-compat] metaumbrella vendors its OWN copy of metaConvert's internal .es_from_d() (metaumbrella/R/estimate_smd.R:123), so the "SMD (d|g)" route inside one umbrella() run uses a frozen fork while every other route in the same run uses metaConvert's current code. The dev branch changed R/internal_es_from_d.R (83 lines, incl. the new saturated-biserial NA policy). I did not measure the resulting within-run inconsistency; it is metaumbrella's code, but the maintainer owns both packages.
- [revdep-api-compat] metaumbrella passes max_asymmetry = 10 to es_from_md_ci / es_from_or_ci / es_from_rr_ci expecting a CI-asymmetry guard; the argument has never done anything in any of the three. metaumbrella's asymmetric-CI protection on those routes is therefore absent -- metaumbrella's bug, but worth telling its author.
- [revdep-api-compat] revdep/cran.md and revdep/problems.md record a run dated 2026-08-14 against "metaConvert 2.0.1", i.e. before this fix round's ~8000-line diff, and name metaumbrella 1.1.0. I re-ran the equivalent and it still passes, so the recorded verdict happens to remain true -- but the artefact does not describe the code being released. Regenerate before submission.
- [revdep-api-compat] The dev tree's NEWS.md 2.0.1 section is a 487 -> 321 line rewrite of master's. I checked only the or_to_cor / small_margin_prop family (filed). Other entries present in master's 2.0.1 section may also have been dropped while their code change remains; a systematic entry-by-entry diff of the two 2.0.1 sections would settle it.
- [revdep-api-compat] es_from_or_se()'s new default (or_to_cor = "bonett") makes the fallback message fire on the minimal call es_from_or_se(or, logor_se), naming an argument the caller never set, once per call (plain message(), not .notify_once). Whether that is intended UX I could not judge.
- [revdep-api-compat] DESCRIPTION on branch dev/2.1.0 still says Version: 2.0.1, the same string master carries with materially different code. Not a defect yet (CRAN has 2.0.0), but two trees sharing a version string is a hazard when bisecting a revdep result.
- [columns-registration] `.positive_columns()` carries a dead entry 'logirr_se' and `.ci_triplets()` carries dead triplets for 'logirr' and 'loghr' -- none of logirr*/loghr* is a registered input column (IRR arrives only via cases_time or user input; HR only via user input). Harmless today because both helpers are guarded by `%in% colnames(x)`, but it is registration drift: if those columns are ever added, half the checks are already written and half are not.
- [columns-registration] The nine per-row method columns (rr_to_or, or_to_rr, or_to_cor, smd_to_cor, smd_var, smd_denom, pre_post_to_smd, cor_to_smd) are read from the dataset by convert_df() but are neither in .check_data()'s expected_cols nor offered by data_extraction_sheet() under any measure -- only unit_type is. A user treating the extraction sheet as 'the definitive guide to the expected input data format' (CLAUDE.md) has no way to discover the per-row method feature. No wrong number demonstrated; they work correctly when supplied.
- [columns-registration] expected_cols lists 'mean_change_pval_exp' and 'mean_change_pval_nexp' twice each (279 entries, 277 unique). The coercion loop simply processes them twice with no consequence found, but a duplicated pair often masks an omitted neighbour (e.g. a *_pval_* variant that was meant to be there).
- [columns-registration] 'discard' and 'pool_side' are registered and read (row dropping in .check_data(); pool_arms()) but appear in no data_extraction_sheet() output under any measure, so neither documented feature is discoverable from the sheet.
- [columns-registration] .check_data() derives n_exp/n_nexp/n_sample from the 2x2 cells BEFORE .validate_input_data() runs, so a negative n_cases_exp contributes to a derived n_exp that survives after V10 sets the offending cell to NA. Not demonstrated to change any reported number.
- [columns-registration] .get_applicable_methods('logvr'/'logcvr') returns the whole smd_post + smd_paired family because the convert_df hierarchy places them before the '#not used' comment, yet no SMD route emits a logvr/logcvr (46 of the 263 pair tests fail for this reason). In practice variability_means_sd shares the same input columns and sorts first on 'fewest missing', so no misleading top suggestion was observed -- but the hierarchy claim and the arithmetic disagree.
- [columns-registration] For measure='or'/'rr'/'rd'/'nnt', data_extraction_sheet() offers 2x2, rr, rd, chisq and phi columns but no `or`/`logor`/`logor_se`/`or_ci_*`/`or_pval`/`logreg_t` for rd and nnt, although the OR routes sit before '#not used' in those hierarchies. Whether that is the documented natural-vs-converted policy or an omission was not resolved.
- [aggregate-pool-compare-formulas] aggregate_df: col_mean / col_sum / col_min / col_max / col_fact are computed over ALL rows of a cluster, including rows whose es/se were NA and therefore dropped from the ES aggregation. The moderator summary and the effect size then describe different row sets. Not demonstrated to be wrong (arguably intended), but undocumented.
- [aggregate-pool-compare-formulas] aggregate_df(dependence='times'): the correlation matrix is cor_unit^abs(t_i - t_j). The docs call time_agg 'the time-point (wave) of each effect size' - ambiguous between a wave index (1,2,3) and a real time unit. A user entering 0/12/52 weeks instead of 1/2/3 gets r^52 ~ 0 and a silently much smaller SE. Worth pinning the intended unit.
- [aggregate-pool-compare-formulas] pool_arms(method='split'): reverse_* logical direction flags on the shared side are inherited from row 1 with no check that the arms agree; the docs call the method 'slightly conservative' without quantifying the residual dependency.
- [aggregate-pool-compare-formulas] compare_df: insert_blank_rows() matches keys with `df[, ordering_columns] == combined_values[i]`, i.e. floating-point equality when the key column is a non-integer double. Not demonstrated to fail (both keys came from the same doubles in my tests), but keys read from two different files could differ in the last ulp and silently produce two blank rows instead of one comparison.
- [aggregate-pool-compare-formulas] compare_df: when length(ordering_columns) > 1 the synthetic ID_metaConvert key is appended to cols_retained and therefore appears in the comparison output (ID_metaConvert_old / _new). Cosmetic; no verdict changes.
- [aggregate-pool-compare-formulas] es_formulas(): the 'No comparison could be estimated under any alternative of: ...' message always cites alpha_se_source / omega_se_source / icc_agreement_se, even when the measure is 'g' and no reliability route is involved (reproduced in p10_allclear.R case 2). Misleading, not wrong.
- [aggregate-pool-compare-formulas] es_formulas(): .resolve_formula_alias() maps only control / control_robust / viechtbauer / cooper. A user who passed smd_var = 'LS' or 'LS2' (accepted by .normalize_smd_var and documented as idempotent) would get active = NA, so is_active would be FALSE on every row and every `deviation` NA. Not demonstrated end to end.
- [aggregate-pool-compare-formulas] es_formulas(): .run_with_parameter() forces split_adjusted = FALSE, so for a row carrying BOTH crude and adjusted data the re-run may select the adjusted estimate while the user's own split analysis reported the crude one. On df.haza measure='g' this never bit (0/170 mismatches against summary()$es_crude) and summary(formulas=TRUE) guards the flag attachment by info_used, but a dataset where the adjusted route outranks the crude one for a row the user reads from the crude column has not been exercised.
- [guards-invariant-fuzz] Every route errors on zero-length input (numeric(0)): 'arguments imply differing number of rows: 0, 1' from data.frame(), or "Argument 'include' is of length 0" on the chisq/phi routes. Harmless in practice (convert_df never passes an empty column) but an empty subset of a data frame cannot be piped through a route.
- [guards-invariant-fuzz] Mixed-length calls where the PRIMARY statistic is a scalar and the sample sizes are vectors have no single rule: es_from_cohen_d(cohen_d = 0.5, n_exp = c(40,50,60)) hard-errors ('The length of the reverse argument is incorrectly specified'); es_from_linreg_t(linreg_t = 3, n_sample = c(100,...)) silently collapses rp through ifelse(reverse_linreg_t, -rp, rp) because reverse_linreg_t is length 1 (d = 0.4842 0.4836 0.4831 instead of 0.4842 0.4412 0.4079); es_from_means_sd blanks rows 2+. Not filed as such because the call shape is implausible, but the three behaviours ought to be one.
- [guards-invariant-fuzz] es_from_or_se()'s z interval is atanh() of the Bonett/digby r interval rather than z +/- 1.96*z_se, so the implied critical value for z is 1.9616-1.9645 instead of 1.95996 (0.2%). Defensible (bounds are mapped, not rebuilt) and far inside flag A6's tolerance, but it is the one place a z column is not a Wald interval on its own SE.
- [guards-invariant-fuzz] es_from_chisq / es_from_chisq_pval / es_from_phi hard-error (metafor::conv.2x2, 'Supplied data vectors are not all of the same length') on a scalar statistic with vector margins, and on a negative n_sample. Errors, not wrong numbers, so not filed.
- [guards-invariant-fuzz] .check_data()'s 'set na/inf/blank as NA' block (R/internal_check_data.R:275) is applied to the WHOLE data frame, not only the numeric columns, so any label whose text is 'inf', 'na', 'NA', 'n/a', 'N/A', 'INF' or 'Infinity' becomes NA. A study_id of 'inf' comes back <NA> from summary(), silently breaking Category H duplicate detection and aggregate_df() grouping for that row. 'na'/'N/A' -> NA is defensible as a blank marker; 'inf' is not. Folded into the NaN/Inf finding rather than filed separately.
- [guards-invariant-fuzz] I did not establish whether the NaN hard stop was a deliberate decision: NEWS.md and CLAUDE.md say nothing about NaN and no test covers it.
- [convert-df-smoke-fuzz] n_exp = 0 (an impossible sample size) raises no Tier-1 input flag: V16 covers only n == 1, the non-negative check passes 0, and C10 (group-size imbalance) is silent at ratio Inf. The row is only caught downstream by '[INVALID] SE is non-finite'. A one-line extension of V16 to n <= 1 would close it.
- [convert-df-smoke-fuzz] spearman_r = -1 (in bounds and attainable in a small sample) yields r = -1 with se = 0 exactly (the Bonett-Wright variance (1+r^2/2)(1-r^2)^2/(n-1) is 0 at |r| = 1), i.e. an infinite meta-analytic weight. It is flagged by C2 '[INVALID] SE is zero', but it is not NA'd the way R/internal_guards.R neutralises a zero SE supplied as an INPUT -- an inconsistency between the guard philosophy and a package-produced value.
- [convert-df-smoke-fuzz] E5 'Direction disagreement ... check group labeling' fires on every row whose true effect is negative when an unsigned statistic (anova_f, a two-sided p-value, chi-square) coexists with signed data and the matching reverse_* column is left at its FALSE default -- systematic on roughly half the rows of any dataset that reports both. Arguably correct by design (the reverse_* columns exist for exactly this), so not filed, but the false-positive rate is high and neither .rows_all_reversed() nor ignore_sign_reversal can help, because only SOME rows are reversed.
- [convert-df-smoke-fuzz] A method name in the 'hierarchy' string that matches nothing (e.g. 'nonexistent_method > means_sd') is silently ignored with no warning, unlike flag_options whose unknown names do warn. A typo in a user hierarchy therefore silently changes which estimate is selected.
- [convert-df-smoke-fuzz] summary.metaConvert() has no split_adjusted / format / es_selected arguments (they are read from the convert_df() object attributes), so summary(res, split_adjusted = FALSE) is silently swallowed by `...`. Documented, but an easy user trap; a check on unused `...` names would mirror the flag_options warning.