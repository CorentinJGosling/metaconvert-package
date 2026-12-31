#' Compute effect sizes from a data extraction sheet
#'
#' @description
#' `convert_df()` computes effect sizes from a data frame with one row per comparison
#' and the columns of [data_extraction_sheet()]. It applies to each row every
#' calculation method that the reported data allow.
#'
#' It returns an object of class `metaConvert`. Pass this object to
#' [summary.metaConvert()] to obtain a data frame of effect sizes ready for
#' meta-analysis.
#'
#' @param x A data frame with one row per comparison and the columns of
#'   [data_extraction_sheet()]
#' @param measure Effect size measure to estimate (one of the 23 listed in Details)
#'
#'   Under `"or"`, `"rr"`, `"irr"` and `"hr"`, the effect size and its CI are on the
#'   natural scale, and under `"logor"`, `"logrr"`, `"logirr"` and `"loghr"` they are on
#'   the log scale. The standard error is that of the log under both names
#' @param main_es If `TRUE` (the default), the function keeps one main effect size per
#'   row. If `FALSE`, every method that applies gives its own row
#' @param split_adjusted If `TRUE` (the default), crude and adjusted effect sizes are
#'   computed separately. If `FALSE`, crude and adjusted input data are ranked in one
#'   hierarchy and each row gets one effect size
#' @param format_adjusted Layout of crude and adjusted effect sizes when
#'   `split_adjusted = TRUE`. `"wide"` (the default) puts them in separate columns and
#'   `"long"` in separate rows
#' @param hierarchy Order of preference of the methods when `es_selected = "hierarchy"`,
#'   as method names separated by `">"` (see Details). The names are those of the
#'   `info_used` column of [summary.metaConvert()] and of the `hierarch_name` column of
#'   [see_input_data()]
#' @param selection_auto Built-in hierarchy that `es_selected = "auto"` uses for d, g
#'   and md, `"crude"` (the default), `"paired"` or `"adjusted"` (see Details)
#' @param es_selected Rule that chooses the main effect size of a row when several
#'   methods give one. `"auto"` (the default) and `"hierarchy"` take the first method of
#'   a hierarchy (see Details)
#'
#'   `"minimum"` and `"maximum"` take the smallest or the largest effect size. As in the
#'   hierarchy, a Mann-Whitney test, ordered categories, a difference in slope, and an
#'   adjusted mean difference or two adjusted means with the unadjusted standard deviations of
#'   the outcome, are used only on a row where no other method gives the effect size
#' @param table_2x2_to_cor Formula that gives a correlation from a 2x2 table. Only
#'   `"tetrachoric"` is available (see Details)
#' @param rr_to_or Formula that converts a risk ratio into an odds ratio,
#'   `"metaumbrella"` (the default), `"transpose"`, `"grant"` or `"dipietrantonj"` (see
#'   [es_from_rr_se()])
#' @param or_to_rr Formula that converts an odds ratio into a risk ratio,
#'   `"metaumbrella_cases"` (the default), `"metaumbrella_exp"`, `"transpose"`, `"grant"`
#'   or `"dipietrantonj"` (see [es_from_or_se()])
#'
#'   The default rebuilds the 2x2 table from the numbers of cases and controls, but
#'   in a case-control study the design sets these numbers. Use `"transpose"` for a rare
#'   outcome there, or `"grant"` with the risk among the non-exposed in `baseline_risk`
#' @param or_to_cor Formula that converts an odds ratio into a correlation, `"bonett"`
#'   (the default), `"pearson"`, `"digby"` or `"lipsey_cooper"` (see [es_from_or_se()])
#' @param pre_post_to_smd Formula that standardizes a pre-post change, `"bonett"` (the
#'   default), `"morris_drm"` (also `"cooper"`), `"morris_dz"` or `"morris_dav"` (see
#'   [es_from_means_sd_pre_post()])
#'
#'   Mean changes, paired statistics, within-group d or g values and the statistics that
#'   compare the changes of two groups carry no separate pre and post SDs. For these rows,
#'   `"bonett"` and `"morris_dav"` are replaced by `"cooper"` (with a message)
#' @param pool_sd Standardization of the pre/post means and the mean changes of two
#'   groups (see Details)
#'
#'   With `FALSE` (the default), the change of each group is divided by the SD of that
#'   group before the difference. With `TRUE`, the difference is divided by one SD pooled
#'   across the groups
#' @param r_pre_post Pre-post correlation used for rows without `r_pre_post_exp` or
#'   `r_pre_post_nexp` (default 0.8)
#'
#'   The standard errors of pre/post effect sizes depend on it, and so do the effect
#'   sizes of mean changes and paired statistics under the default `pre_post_to_smd`.
#'   With a true correlation of 0.3, the default makes the variance about 68% too small
#'
#'   Enter the correlations of the groups when they are known, or run a sensitivity
#'   analysis
#' @param smd_to_cor Formula that converts a standardized mean difference into a
#'   correlation. `"viechtbauer"` (the default) gives a biserial correlation and
#'   `"lipsey_cooper"` a point-biserial one
#'
#'   Under `measure = "z"`, each gives Fisher's z of its own correlation (see
#'   [es_from_cohen_d()])
#' @param smd_var Formula of the sampling variance of a standardized mean difference,
#'   `"borenstein"` (the default) or `"hedges_olkin"` (also `"viechtbauer"`)
#'
#'   It changes the standard error of Cohen's d, Hedges' g and the odds ratio converted from
#'   them, but not that of the correlations. The change is about 10% when the SD that
#'   standardizes the difference comes from 10 participants, and less than 2% from 50
#' @param smd_denom SD that standardizes a mean difference between two groups.
#'   `"pooled"` (the default) gives Cohen's d or Hedges' g, and `"glass"` (also
#'   `"control"`) gives Glass's delta (the SD of the control group)
#'
#'   `"glass_robust"` (also `"control_robust"`) gives the same delta with a variance
#'   robust to unequal SDs, and `smd_var` has no effect then. Only [es_from_means_sd()],
#'   [es_from_means_se()] and [es_from_means_ci()] use this option, and the other methods
#'   keep the pooled SD (with a message)
#' @param cor_to_smd Formula that converts a correlation into a standardized mean
#'   difference, `"viechtbauer"` (the default), `"cooper"` or `"mathur"` (see
#'   [es_from_pearson_r()])
#' @param prop_to_es Scale of the analysis of a proportion, `"raw"` (the default),
#'   `"logit"` or `"freeman_tukey"` (see [es_from_prop_single_group()])
#' @param alpha_to_es Scale of the analysis of Cronbach's alpha. `"bonett"` (the default)
#'   analyses ln(1 - alpha) (Bonett, 2002), `"raw"` alpha itself, and
#'   `"hakstian_whalen"` the cube-root transform used by most published reliability
#'   generalizations (see [es_from_cronbach_alpha()])
#' @param omega_to_es Scale of the analysis of McDonald's omega, `"bonett"` (the
#'   default), `"raw"` or `"hakstian_whalen"` (see [es_from_omega()])
#' @param alpha_se_source Source of the standard error of an alpha reported without an
#'   SE or a CI. `"closed_form"` (the default) computes it from the sample size and the
#'   number of items, and `"reported"` leaves it `NA`, so the row is not pooled
#'
#'   The formula assumes normal items and gives too small an SE under a floor effect or
#'   on dichotomous items (see [es_from_cronbach_alpha()])
#' @param omega_se_source Source of the standard error of an omega reported without an
#'   SE or a CI. `"reported"` (the default) leaves it `NA`, so the row is not pooled
#'
#'   `"closed_form"` uses the formula of alpha, as published omega reliability
#'   generalizations do (see [es_from_omega()])
#' @param icc_to_es Scale of the analysis of an ICC, `"bonett"` (the default), `"raw"`
#'   or `"fisher_tf"` (see [es_from_icc()])
#'
#'   Bhat and Beretvas (2026) found that the normalizing transformation of Fisher
#'   (`"fisher_tf"`) gives the most accurate weights. It needs `n_measurements`
#' @param sem_to_es Scale of the analysis under `measure = "sem"`. `"log"` (the default)
#'   analyses \eqn{\ln SEM + 1/(2 df)}{ln(SEM) + 1/(2 df)} with variance 1/(2 df), and
#'   `"raw"` the SEM itself, to reproduce pools computed on that scale (see
#'   [es_from_sem()])
#' @param sem_df Degrees of freedom of the sampling variance of an SEM. `"n"` (the
#'   default) uses n - 1 and `"nk"` uses (n - 1)(k - 1)
#'
#'   `"n"` gives a conservative SE on Likert items, but too small an SE on
#'   binary items that few respondents endorse. `"nk"` is exact only under the strict
#'   model of parallel normal items and gives too small an SE under a floor effect (see
#'   [es_from_sem()])
#' @param med_to_mean Estimator of the mean of a group reported as a median with
#'   quartiles or a range. `"luo"` (the default) uses Luo et al. (2018)
#'
#'   `"wan"` uses Wan et al. (2014), and Hozo et al. (2005) for a range. Under `"wan"` the
#'   mean from the five numbers keeps a fixed weight on the minimum and the maximum, so in
#'   large groups it is less precise than the mean from the quartiles (see
#'   [es_from_med_min_max_quarts()])
#'
#'   The SD is that of Wan et al. (2014) either way (see [es_from_med_quarts()])
#' @param icc_agreement_se Standard error of an absolute-agreement ICC computed from the
#'   sample size and the number of measurements. `"compute"` (the default) returns it, and
#'   `"drop"` returns `NA`, so the row is excluded from the pool in a sensitivity analysis
#'
#'   This SE is too small when the raters differ systematically, and more so as n grows
#'   (see [es_from_icc()]). A reported SE or CI is kept either way, and consistency ICCs
#'   are not affected
#' @param yates_chisq If `TRUE`, the chi-square statistics were computed with the
#'   continuity correction of Yates (default `FALSE`). A column `yates_chisq` can give it
#'   study by study, and rows left `NA` take this argument
#' @param unit_type Unit of the `unit_increase_iv` column under `cor_to_smd = "mathur"`.
#'   `"raw_scale"` (the default) is the raw unit of the independent variable and `"sd"`
#'   its SD
#' @param max_asymmetry Largest asymmetry of a reported CI, in percent (default 50).
#'   The asymmetry of an interval is the difference between its two half-widths in
#'   percent of their mean (on the log scale for a ratio)
#'
#'   An interval is flagged when it is more asymmetric than this tolerance and than the
#'   rounding of its printed values allows, but it is never modified. The intervals of a
#'   Cronbach's alpha, a McDonald's omega, an ICC, an SEM and an SDC are not checked,
#'   because their usual forms are asymmetric
#' @param verbose If `TRUE` (the default), the function prints messages. Set it to
#'   `FALSE` only after reading them once
#' @param correct_inputs If `TRUE` (the default), invalid input values (a negative SD,
#'   inverted CI bounds...) are set to `NA` before the calculations. With `FALSE`, they
#'   are kept and flagged
#'
#'   An infinite value is never used in a calculation, whatever this setting
#' @param flag_options Named list of thresholds of the quality flags (see
#'   [summary.metaConvert()]). The options of its table "Checks of the input data" have
#'   an effect only here
#'
#' @details
#' ## Calculation methods
#'
#' Each type of input data (the means and SDs of two groups, a t statistic, a 2x2
#' table...) has its calculation method, an `es_from_*()` function. A row that reports
#' several types of data can therefore give several estimates of one effect size.
#'
#' The hierarchy decides which estimate becomes the main effect size of the row (see
#' "Hierarchy" below). The `info_used` column of [summary.metaConvert()] gives the
#' method behind each effect size.
#'
#' ## Effect size measures
#'
#' 1. Cohen's d ("d")
#' 2. Hedges' g ("g")
#' 3. Mean difference ("md")
#' 4. Within-group Cohen's d ("dw")
#' 5. Within-group Hedges' g ("gw")
#' 6. Within-group mean difference ("mdw")
#' 7. Odds ratio, or its logarithm ("or" and "logor")
#' 8. Risk ratio, or its logarithm ("rr" and "logrr")
#' 9. Incidence rate ratio, or its logarithm ("irr" and "logirr")
#' 10. Hazard ratio, or its logarithm ("hr" and "loghr")
#' 11. Correlation coefficient ("r")
#' 12. Fisher's z of a correlation ("z")
#' 13. Partial correlation coefficient ("rp")
#' 14. Fisher's z of a partial correlation ("zp")
#' 15. Log variability ratio ("logvr")
#' 16. Log coefficient of variation ratio ("logcvr")
#' 17. Number needed to treat ("nnt")
#' 18. Risk difference ("rd")
#' 19. Proportion of one group ("prop")
#' 20. Cronbach's alpha ("alpha")
#' 21. McDonald's omega ("omega")
#' 22. Intraclass correlation coefficient ("icc")
#' 23. Standard error of measurement ("sem"), pooled on the log scale (see
#'     [es_from_sem()] and [sem_backtransform()])
#'
#' The hazard ratio comes only from an effect size entered by the user (`user_es_crude`,
#' `user_es_adj`), because its calculation needs individual time-to-event data.
#'
#' ## Input checks
#'
#' Before the calculations, the function looks for impossible values (negative sizes,
#' SDs or p-values, inverted CI bounds, values outside their CI), for values that give a
#' standard error of zero and for asymmetric CIs. With `correct_inputs = TRUE`, invalid
#' values are set to `NA`, and the `flags` column of [summary.metaConvert()] reports
#' every issue.
#'
#' A 2x2 table in which a group size is not the sum of its two cells is invalid, except
#' for a difference of at most 2 participants (or 2% of the group when that is larger)
#' when the four cells are reported. Such a row is flagged and its effect size is
#' computed from the cells.
#'
#' A row marked in the `discard` column (`TRUE`, 1 or "yes") is removed before the
#' calculations (with a warning)
#'
#' ## Confidence intervals
#'
#' Every CI of `x` is read as a 95% CI, unless the column `ci_level` gives another level (99
#' for a 99% CI). The level applies to all the CIs of the row, so CIs of two levels go on two
#' rows. The CIs returned are always 95% CIs.
#'
#' ## Ordered categories
#'
#' A global rating (better, the same, worse) or a clinical global impression is entered as
#' the number of participants of each category, from the most improved to the least improved
#' (`n_cat1_exp` to `n_cat7_exp` and `n_cat1_nexp` to `n_cat7_nexp`). `n_cat_improved` gives
#' the number of categories, from the first one, that count as improved.
#'
#' - A category without participant is entered as 0. A row with an empty category before the
#'   last one filled in either group gives no effect size from these columns, and the
#'   `flags` column names the empty cell
#' - When `n_cat_improved` is empty, it is 2 for seven categories (the "very much improved"
#'   and "much improved" ratings of the CGI-I). With fewer categories, it must be given
#' - The size of a group is the sum of its categories, so `n_exp` and `n_nexp` are not needed
#' - `reverse_ordinal` reverses the direction of the effect size
#'
#' The improved participants are compared with all the others (see
#' [es_from_ordinal_counts()]).
#'
#' ## Slope of a mixed model
#'
#' Trials with several visits often report the group by time coefficient of a mixed model in
#' which time is a number, a difference between the two groups in points per week, per month or
#' per visit. It goes in `slope_md`, with `slope_md_se`, `slope_md_ci_lo` and `slope_md_ci_up`,
#' `slope_md_t` or `slope_md_pval`.
#'
#' - `slope_duration` is the length of the period in the unit of time of the slope (36 for a
#'   slope per month over 36 months, 3 for a slope per visit over four visits)
#' - `mean_pre_sd_exp` and `mean_pre_sd_nexp` (or the SE or CI of the baseline means) give the
#'   standard deviation that standardizes the difference reached at the end of the period
#' - Without the duration the slope gives no effect size, and without the baseline SDs it gives
#'   a mean difference only. The `flags` column names the empty cell
#'
#' A difference between the whole changes of the two groups goes in `md_change` (see
#' [es_from_slope_md_se()]).
#'
#' ## Correlations from a 2x2 table
#'
#' A 2x2 table gives a tetrachoric correlation. It is the correlation between two
#' continuous variables assumed to underlie the binary ones.
#'
#' Phi depends on the margins of the table, and the tetrachoric correlation does not
#' (Jacobs & Viechtbauer, 2017). For variables that are binary by nature (allocation,
#' genotype, sex), use `measure = "or"`, `"rr"` or `"rd"` instead.
#'
#' ## Formulas chosen study by study
#'
#' The options `rr_to_or`, `or_to_rr`, `or_to_cor`, `smd_to_cor`, `smd_var`,
#' `smd_denom`, `pre_post_to_smd`, `cor_to_smd` and `unit_type` can also be columns of
#' the dataset. A row left `NA` takes the argument, and a row with a value the function
#' does not recognize gives no effect size (with a warning).
#'
#' The other arguments apply to every row, except `yates_chisq`. A column named after
#' one of them is not used (a pre-post correlation that differs between studies goes in
#' `r_pre_post_exp` and `r_pre_post_nexp`).
#'
#' ## Hierarchy
#'
#' Up to 104 calculation methods can estimate an effect size. [see_input_data()] and
#' <https://metaconvert.org/input.html> show the measures that each type of input data
#' gives.
#'
#' Adjusted input data are the estimates of an ANCOVA model and the effect size entered
#' in `user_es_adj`. With `split_adjusted = TRUE`, they give the adjusted effect size and
#' the other inputs give the crude one.
#'
#' ### Built-in hierarchies
#'
#' With `es_selected = "auto"`, the methods are ranked as follows
#'
#' #### Crude SMD or MD (\code{measure=c("d", "g", "md")} and \code{selection_auto="crude"})
#' 1. Effect size entered in `user_es_crude`
#' 2. Cohen's d or Hedges' g
#' 3. Means at post-test
#' 4. Student's t, F of an ANOVA, point-biserial correlation or eta-squared
#' 5. Linear regression estimates
#' 6. Mean difference (with its SD, SE, CI or p-value)
#' 7. Median with quartiles or range (the five numbers first, then the quartiles, then the
#'    range)
#' 8. Post-test means extracted from a plot
#' 9. Means at pre-test and post-test
#' 10. Paired t or F, and within-group d or g reported by the study
#' 11. Mean changes, then the t or F, the difference of the mean changes, and the d or g
#'     that compare the changes of the two groups
#' 12. Odds ratio
#' 13. 2x2 table
#' 14. Pearson or Spearman correlation coefficient, or its Fisher's z
#' 15. Phi or chi-square
#' 16. Adjusted (ANCOVA) estimates
#' 17. Adjusted effect size entered in `user_es_adj`
#' 18. Mann-Whitney test statistics, then those of such a test on the changes (no mean
#'     difference)
#' 19. Adjusted mean difference or estimated marginal means from ANCOVA, with the unadjusted
#'     standard deviations of the outcome (pooled, or one per group)
#' 20. Ordered categories (no mean difference)
#' 21. Difference between the two groups in slope
#'
#' #### Paired SMD or MD (\code{measure=c("d", "g", "md")} and \code{selection_auto="paired"})
#' 1. Effect size entered in `user_es_crude`
#' 2. Means at pre-test and post-test
#' 3. Paired t or F, and within-group d or g reported by the study
#' 4. Mean changes, then the t or F, the difference of the mean changes, and the d or g
#'    that compare the changes of the two groups
#' 5. Cohen's d or Hedges' g
#' 6. Means at post-test
#' 7. Student's t, F of an ANOVA, point-biserial correlation or eta-squared
#' 8. Linear regression estimates
#' 9. Mean difference (with its SD, SE, CI or p-value)
#' 10. Median with quartiles or range (the five numbers first, then the quartiles, then the
#'     range)
#' 11. Post-test means extracted from a plot
#' 12. Adjusted (ANCOVA) estimates (the estimated marginal means at both times first) and the
#'     adjusted effect size entered in `user_es_adj`
#' 13. Odds ratio
#' 14. 2x2 table
#' 15. Pearson or Spearman correlation coefficient, or its Fisher's z
#' 16. Phi or chi-square
#' 17. Mann-Whitney test statistics, then those of such a test on the changes (no mean
#'     difference)
#' 18. Adjusted mean difference or estimated marginal means from ANCOVA, with the unadjusted
#'     standard deviations of the outcome (pooled, or one per group)
#' 19. Ordered categories (no mean difference)
#' 20. Difference between the two groups in slope
#'
#' #### Adjusted SMD or MD (\code{measure=c("d", "g", "md")} and \code{selection_auto="adjusted"})
#' 1. Adjusted effect size entered in `user_es_adj`
#' 2. Adjusted Cohen's d
#' 3. Estimated marginal means from ANCOVA, with a standard deviation
#' 4. Adjusted mean difference from ANCOVA, with the residual standard deviation
#' 5. Estimated marginal means from ANCOVA, with a standard error or a confidence interval
#' 6. F- or t-test value (or partial eta-squared) from ANCOVA
#' 7. Adjusted mean difference from ANCOVA, with a standard error, a confidence interval or a p-value
#' 8. Estimated marginal means from ANCOVA extracted from a plot
#' 9. Estimated marginal means at baseline and at the end, with a standard error or a confidence
#'    interval at both times
#' 10. The crude inputs, in the order of the crude hierarchy (its items 1 to 15)
#' 11. Mann-Whitney test statistics, then those of such a test on the changes (no mean
#'     difference)
#' 12. Adjusted mean difference or estimated marginal means from ANCOVA, with the unadjusted
#'     standard deviations of the outcome (pooled, or one per group)
#' 13. Ordered categories (no mean difference)
#' 14. Difference between the two groups in slope
#'
#' Items 3 and 4 receive the standardizing SD directly, and the other ANCOVA inputs
#' recover it from a standard error, an interval or a test statistic. When the covariate
#' is unbalanced between the groups, this recovery shrinks the effect size and its
#' standard error (Lai & Kelley, 2012).
#'
#' #### Odds ratio (\code{measure=c("or")})
#' 1.	Effect size entered in `user_es_crude`
#' 2.	Odds ratio
#' 3.	2x2 table
#' 4.	Risk ratio
#' 5.	Risk difference (with the baseline risk)
#' 6.	Phi or chi-square
#' 7.	Pearson or Spearman correlation coefficient, or its Fisher's z
#' 8.	Post-test inputs of the crude SMD hierarchy (its items 2 to 8)
#' 9.	Adjusted effect size entered in `user_es_adj`
#' 10.	Means at pre-test and post-test, paired statistics and within-group d or g reported
#'     by the study, and mean changes (items 9 to 11 of the crude SMD
#'     hierarchy)
#' 11.	Adjusted (ANCOVA) estimates
#' 12.	Mann-Whitney test statistics, then those of such a test on the changes
#' 13. Adjusted mean difference or estimated marginal means from ANCOVA, with the unadjusted
#'     standard deviations of the outcome (pooled, or one per group)
#' 14. Ordered categories
#' 15. Difference between the two groups in slope
#'
#' The inputs of items 8, 10 to 13 and 15 give an odds ratio through their standardized
#' mean difference.
#'
#' #### Risk ratio (\code{measure=c("rr")})
#' 1.	Effect size entered in `user_es_crude`
#' 2.	Risk ratio
#' 3.	2x2 table
#' 4.	Odds ratio
#' 5.	Risk difference (with the baseline risk)
#' 6.	Phi or chi-square
#' 7.	Adjusted effect size entered in `user_es_adj`
#' 8.	Ordered categories
#'
#' #### Incidence rate ratio (\code{measure=c("irr")})
#' 1.	Effect size entered in `user_es_crude`
#' 2.	Number of cases and disease-free observation time
#' 3.	Adjusted effect size entered in `user_es_adj`
#'
#' #### Correlation (\code{measure=c("r", "z")})
#' 1. Effect size entered in `user_es_crude`
#' 2. Pearson or Spearman correlation coefficient, or its Fisher's z
#' 3. 2x2 table
#' 4. Odds ratio
#' 5. Phi or chi-square
#' 6. Cohen's d or Hedges' g
#' 7. Means at post-test
#' 8. Student's t, F of an ANOVA, point-biserial correlation or eta-squared
#' 9. Linear regression estimates
#' 10. Mean difference (with its SD, SE, CI or p-value)
#' 11. Median with quartiles or range (the five numbers first, then the quartiles, then the
#'     range)
#' 12. Post-test means extracted from a plot
#' 13. Means at pre-test and post-test
#' 14. Paired t or F, and within-group d or g reported by the study
#' 15. Mean changes, then the t or F, the difference of the mean changes, and the d or g
#'     that compare the changes of the two groups
#' 16. Adjusted effect size entered in `user_es_adj`
#' 17. Adjusted (ANCOVA) estimates
#' 18. Mann-Whitney test statistics, then those of such a test on the changes
#' 19. Adjusted mean difference or estimated marginal means from ANCOVA, with the unadjusted
#'     standard deviations of the outcome (pooled, or one per group)
#' 20. Ordered categories
#' 21. Difference between the two groups in slope
#'
#' #### Within-group SMD or MD (\code{measure=c("dw", "gw", "mdw")})
#' 1. Effect size entered in `user_es_crude`
#' 2. Means at pre-test and post-test of the group
#' 3. Mean changes of the group
#' 4. Paired t-test statistic of the group (no mean difference)
#' 5. Within-group d or g value reported by the study (no mean difference)
#'
#' #### Variability ratios (\code{measure=c("logvr", "logcvr")})
#' 1.	Effect size entered in `user_es_crude`
#' 2. Means at post-test with the SD, SE or 95% CI of each group
#' 3. Adjusted effect size entered in `user_es_adj`
#'
#' No other input (a pooled SD, figure error bars, medians) is used by these methods.
#'
#' #### Number needed to treat (\code{measure=c("nnt")})
#' 1.	Effect size entered in `user_es_crude`
#' 2.	Risk difference
#' 3.	2x2 table
#' 4.	Odds ratio
#' 5.	Risk ratio
#' 6.	Number of cases and disease-free observation time, giving a person-time NNT (the control rate is taken from the
#'     sample when `baseline_rate` is not given)
#' 7.	Phi or chi-square
#' 8.	Adjusted effect size entered in `user_es_adj`
#' 9.	Ordered categories
#'
#' Do not pool NNTs, because the CI of an NNT is disjoint when the risk difference
#' crosses zero. Pool the risk differences, odds ratios or risk ratios and convert the
#' pooled estimate into an NNT (Deeks, 2002, and chapter 15 of the Cochrane Handbook).
#'
#' #### Risk difference (\code{measure=c("rd")})
#' 1.	Effect size entered in `user_es_crude`
#' 2.	Risk difference
#' 3.	2x2 table
#' 4.	Odds ratio
#' 5.	Risk ratio
#' 6.	Number of cases and disease-free observation time, giving an incidence rate difference in events per
#'     person-time (the control rate is taken from the sample when `baseline_rate` is not
#'     given)
#' 7.	Phi or chi-square
#' 8.	Adjusted effect size entered in `user_es_adj`
#' 9.	Ordered categories
#'
#' #### Standard error of measurement (\code{measure=c("sem")})
#' 1. SEM value
#' 2. SDC value, converted into an SEM
#' 3. SD of the differences between two measurements, or limits of agreement
#' 4. SD of the scores and ICC
#' 5. SD of the scores and Cronbach's alpha
#' 6. SD of the scores and McDonald's omega
#'
#' No effect size entered by the user is used under this measure
#'
#' #### Partial correlation (\code{measure=c("rp", "zp")})
#' 1. Effect size entered in `user_es_crude`
#' 2. t-value of a regression coefficient
#' 3. Regression coefficient with its standard error
#' 4. Regression coefficient with its 95% CI
#' 5. Regression coefficient with its p-value
#'
#' #### Proportion (\code{measure=c("prop")})
#' 1. Effect size entered in `user_es_crude`
#' 2. Proportion
#' 3. Number of cases
#'
#' Under alpha, omega and icc, the value entered in `user_es_crude` comes before the
#' coefficient of the study. Under hr, `user_es_crude` comes before `user_es_adj`.
#'
#' #### Mean changes before pre/post means
#'
#' When a row gives both the pre-test and post-test means and the mean changes, the mean
#' changes come first under md and mdw, and under d, g, dw and gw when the standardizer
#' is `"morris_dz"`. Their standard error then needs no pre-post correlation.
#'
#' ### Hierarchy given by the user
#'
#' With `es_selected = "hierarchy"`, list the methods in `hierarchy` in your order of
#' preference, separated by `">"`. For example, `"2x2 > or_se > phi"` uses the 2x2 table
#' first, then the odds ratio and its SE, then phi.
#'
#' When no listed method can estimate the measure for a row, the function tries the
#' other methods in the order of the built-in hierarchy (the crude one for d, g and md)
#'
#' ## Standardizing SD of two groups (`pool_sd`)
#'
#' With `pool_sd = FALSE`, each group is standardized by its own SD, and nothing is
#' assumed about the two SDs. Under `pre_post_to_smd = "bonett"`, this is the
#' \eqn{d_{ppc1}}{d_ppc1} of Morris (2008), from Becker (1988).
#'
#' With `pool_sd = TRUE`, one SD pooled across the groups standardizes the difference.
#' This assumes that the two groups have equal true SDs, because randomization makes them
#' equal at baseline.
#'
#' Under `"bonett"`, this is the \eqn{d_{ppc2}}{d_ppc2} of Morris (2008), who recommends
#' it because it is more efficient.
#'
#' A statistic that compares the changes of the two groups (a t or F, a difference of the
#' mean changes, a d or g, or a Mann-Whitney test) does not carry the SD of each group. Its
#' effect size uses one SD pooled across the groups under both settings (see
#' [es_from_student_t_change()]).
#'
#' ## Means reported with different kinds of dispersion
#'
#' When a study reports an SD for some means and an SE or a CI for others, the SD of each
#' mean is taken from what it reports. The SD comes first, then the SE times the square
#' root of the group size, then the CI.
#'
#' The `info_used` column then gives the method of the least direct dispersion used (for
#' example `means_se_pre_post` when an SE was converted)
#'
#' The group sizes are those this method uses. For two groups, a method from SEs takes a
#' missing group size from `n_sample` minus the other group (when at least two
#' participants are left), and a method from CIs needs both sizes.
#'
#' ## Within-group d or g reported by a study
#'
#' Enter such a value in `paired_d_exp` or `paired_g_exp`, with `paired_d_type`. This
#' column takes `"change_score"` for a value standardized by the SD of the change and
#' `"raw_score"` for one standardized by an SD of the raw scores.
#'
#' The two types give values that differ by 37% at a pre-post correlation of 0.8, so
#' `paired_d_type` has no default. See [es_from_paired_d_single_group()] and
#' [es_from_paired_d()].
#'
#' The `cohen_d` and `hedges_g` columns contain effect sizes between two groups and are
#' not used under dw, gw and mdw
#'
#' @return
#' The function returns an object of class `metaConvert`. It is a list with one data
#' frame per calculation method.
#'
#' Under most measures the list has the 93 methods. Under dw, gw, mdw, sem, rp, zp,
#' prop, hr, alpha, omega and icc it has only the methods of that measure (from 2 to 11).
#'
#' The columns of these data frames are described in [metaConvert-package]. Pass the
#' object to [summary.metaConvert()] to obtain one data frame ready for meta-analysis.
#'
#' @references
#' Becker, B. J. (1988). Synthesizing standardized mean-change measures. British Journal of Mathematical and Statistical Psychology, 41(2), 257-278. https://doi.org/10.1111/j.2044-8317.1988.tb00901.x
#'
#' Bhat, B. H., & Beretvas, S. N. (2026). Meta-analytic pooling of intraclass correlation coefficient estimates. Research Synthesis Methods, 17(5), 850-883. https://doi.org/10.1017/rsm.2026.10077
#'
#' Bonett, D. G. (2002). Sample size requirements for testing and estimating coefficient alpha. Journal of Educational and Behavioral Statistics, 27(4), 335-340. https://doi.org/10.3102/10769986027004335
#'
#' Deeks, J. J. (2002). Issues in the selection of a summary statistic for meta-analysis of clinical trials with binary outcomes. Statistics in Medicine, 21(11), 1575-1600. https://doi.org/10.1002/sim.1188
#'
#' Hozo, S. P., Djulbegovic, B., & Hozo, I. (2005). Estimating the mean and variance from the median, range, and the size of a sample. BMC Medical Research Methodology, 5, 13. https://doi.org/10.1186/1471-2288-5-13
#'
#' Jacobs, P., & Viechtbauer, W. (2017). Estimation of the biserial correlation and its sampling variance for use in meta-analysis. Research Synthesis Methods, 8(2), 161-180. https://doi.org/10.1002/jrsm.1218
#'
#' Lai, K., & Kelley, K. (2012). Accuracy in parameter estimation for ANCOVA and ANOVA contrasts: Sample size planning via narrow confidence intervals. British Journal of Mathematical and Statistical Psychology, 65(2), 350-370. https://doi.org/10.1111/j.2044-8317.2011.02029.x
#'
#' Luo, D., Wan, X., Liu, J., & Tong, T. (2018). Optimally estimating the sample mean from the sample size, median, mid-range, and/or mid-quartile range. Statistical Methods in Medical Research, 27(6), 1785-1805. https://doi.org/10.1177/0962280216669183
#'
#' Morris, S. B. (2008). Estimating effect sizes from pretest-posttest-control group designs. Organizational Research Methods, 11(2), 364-386. https://doi.org/10.1177/1094428106291059
#'
#' Schunemann, H. J., Vist, G. E., Higgins, J. P. T., Santesso, N., Deeks, J. J., Glasziou, P., Akl, E. A., & Guyatt, G. H. Chapter 15: Interpreting results and drawing conclusions. In: Higgins, J. P. T., Thomas, J., Chandler, J., Cumpston, M., Li, T., Page, M. J., & Welch, V. A. (editors). Cochrane Handbook for Systematic Reviews of Interventions version 6.3 (updated February 2022). Cochrane, 2022. Available from www.training.cochrane.org/handbook.
#'
#' Wan, X., Wang, W., Liu, J., & Tong, T. (2014). Estimating the sample mean and standard deviation from the sample size, median, range and/or interquartile range. BMC Medical Research Methodology, 14, 135. https://doi.org/10.1186/1471-2288-14-135
#'
#' @md
#'
#' @export convert_df
#'
#' @examples
#' # df.haza contains unsigned statistics, hence the reminder about the reverse_* columns,
#' # and three rows that the input checks flag as invalid (see ?df.haza)
#' res <- convert_df(df.haza,
#'   measure = "g",
#'   split_adjusted = TRUE,
#'   es_selected = "minimum",
#'   format_adjusted = "long"
#' )
#' summary(res)
convert_df <- function(x, measure = c("d", "g", "md", "dw", "gw", "mdw",
                                      "logor", "logrr", "logirr", "loghr",
                                      "nnt", "rd", "r", "z", "rp", "zp",
                                      "logvr", "logcvr", "prop", "alpha", "omega", "icc",
                                      "sem"),
                       main_es = TRUE,
                       es_selected = c("auto", "hierarchy", "minimum", "maximum"),
                       selection_auto = c("crude", "paired", "adjusted"),
                       split_adjusted = TRUE,
                       format_adjusted = c("wide", "long"),
                       verbose = TRUE,
                       max_asymmetry = 50,
                       hierarchy = "means_sd > means_se > means_ci",
                       table_2x2_to_cor = "tetrachoric",
                       rr_to_or = "metaumbrella",
                       or_to_rr = "metaumbrella_cases",
                       or_to_cor = "bonett",
                       smd_to_cor = "viechtbauer",
                       smd_var = "borenstein",
                       smd_denom = "pooled",
                       pre_post_to_smd = "bonett",
                       r_pre_post = 0.8,
                       cor_to_smd = "viechtbauer",
                       unit_type = "raw_scale",
                       yates_chisq = FALSE,
                       pool_sd = FALSE,
                       prop_to_es = "raw",
                       alpha_to_es = "bonett",
                       omega_to_es = "bonett",
                       alpha_se_source = "closed_form",
                       omega_se_source = "reported",
                       icc_to_es = "bonett",
                       icc_agreement_se = "compute",
                       sem_to_es = "log",
                       sem_df = "n",
                       med_to_mean = "luo",
                       correct_inputs = TRUE,
                       flag_options = list()) {
  # @param table_2x2_to_cor formula used to obtain a correlation coefficient from the contingency table.
  # table_2x2_to_cor = "tetrachoric",
  # x = dat
  # measure = "nnt";
  # main_es = TRUE;
  # es_selected = "hierarchy";
  # split_adjusted = TRUE;
  # format_adjusted = "wide";
  # verbose = TRUE;
  # hierarchy = "means_sd > means_se > means_ci";
  # rr_to_or = "metaumbrella";
  # or_to_rr = "dipietrantonj";
  # or_to_cor = "bonett";
  # table_2x2_to_cor = "lipsey";
  # smd_to_cor = "viechtbauer";
  # chisq_to_cor = "tetrachoric";
  # phi_to_cor = "tetrachoric";
  # pre_post_to_smd = "bonett";
  # cor_to_smd = "viechtbauer";
  # unit_type = "raw_scale";
  # yates_chisq = FALSE
  # max_asymmetry = 5
  # selection_auto = c("crude", "paired", "adjusted")
  # One measure, checked under its own name like the other arguments below (broad audit of
  # 59f8bb0, hX-04): measure = NULL stopped on R's internal "missing value where TRUE/FALSE
  # needed", NA reached the same error further on, and a vector of two measures was read as
  # its first one without a word. Case and surrounding spaces are folded.
  measure <- if (missing(measure)) "d" else
    .validate_choice_argument(measure, "measure",
                              c("d", "g", "md", "dw", "gw", "mdw", "or", "rr", "irr", "hr",
                                "logor", "logrr", "logirr", "loghr", "nnt", "rd", "r", "z",
                                "rp", "zp", "logvr", "logcvr", "prop", "alpha", "omega",
                                "icc", "sem"))
  # Whether the pre-post correlation and the pre/post standardizer were stated in this
  # call or left at their defaults. summary() reads a within-group effect entered by the
  # user against the pre/post means of its row for any usual convention only while the
  # user has not stated one. Read FIRST: missing() is FALSE once the formal has been
  # assigned, and pre_post_to_smd is folded just below.
  .pre_post_explicit <- c(r_pre_post = !missing(r_pre_post),
                          pre_post_to_smd = !missing(pre_post_to_smd))
  # Every argument is checked here, under its own name, with a one-line error: a typo,
  # an NA or a vector used to reach a route or an if() and stop on R's internal message
  # ("argument is not interpretable as logical", "the condition has length > 1", the
  # 22-line text of a route for pre_post_to_smd), and yates_chisq = "yes" was read as no
  # correction (audit 2026-11-02, G-13 / G-14 / H-17).
  es_selected <- if (missing(es_selected)) "auto" else
    .validate_choice_argument(es_selected, "es_selected",
                              c("auto", "hierarchy", "minimum", "maximum"))
  # hierarchy: one string of method names separated by ">", read below to keep the OR-alone
  # route a user names and by summary() under es_selected = "hierarchy". 3, NA or NULL stopped
  # in strsplit() on R's internal "non-character argument" (broad audit of 59f8bb0, hH-05). A
  # factor is read by its label. Not assigned when missing: hierarchy_supplied below reads
  # missing(hierarchy), which an assignment would turn FALSE.
  if (!missing(hierarchy)) {
    if (length(hierarchy) != 1L || !(is.character(hierarchy) || is.factor(hierarchy)) ||
        is.na(hierarchy) || !nzchar(trimws(as.character(hierarchy)))) {
      stop("The 'hierarchy' argument must be a single character string of method names ",
           "separated by '>', for example \"means_sd > means_se\".", call. = FALSE)
    }
    hierarchy <- as.character(hierarchy)
  }
  selection_auto <- if (missing(selection_auto)) "crude" else
    .validate_choice_argument(selection_auto, "selection_auto",
                              c("crude", "paired", "adjusted"))
  format_adjusted <- if (missing(format_adjusted)) "wide" else
    .validate_choice_argument(format_adjusted, "format_adjusted", c("wide", "long"))
  main_es <- .validate_flag_argument(main_es, "main_es")
  split_adjusted <- .validate_flag_argument(split_adjusted, "split_adjusted")
  verbose <- .validate_flag_argument(verbose, "verbose")
  pool_sd <- .validate_flag_argument(pool_sd, "pool_sd")
  correct_inputs <- .validate_flag_argument(correct_inputs, "correct_inputs")
  yates_chisq <- .validate_yates_argument(yates_chisq)
  prop_to_es <- .validate_choice_argument(prop_to_es, "prop_to_es",
                                          c("raw", "logit", "freeman_tukey"))
  alpha_to_es <- .validate_choice_argument(alpha_to_es, "alpha_to_es",
                                           c("bonett", "raw", "hakstian_whalen"))
  omega_to_es <- .validate_choice_argument(omega_to_es, "omega_to_es",
                                           c("bonett", "raw", "hakstian_whalen"))
  icc_to_es <- .validate_choice_argument(icc_to_es, "icc_to_es",
                                         c("bonett", "raw", "fisher_tf"))
  alpha_se_source <- .validate_choice_argument(alpha_se_source, "alpha_se_source",
                                               c("closed_form", "reported"))
  omega_se_source <- .validate_choice_argument(omega_se_source, "omega_se_source",
                                               c("reported", "closed_form"))
  sem_to_es <- .validate_choice_argument(sem_to_es, "sem_to_es", c("log", "raw"))
  sem_df <- .validate_choice_argument(sem_df, "sem_df", c("n", "nk"))
  if (length(med_to_mean) != 1L) {
    stop("The 'med_to_mean' argument must be a single value: \"luo\" or \"wan\".", call. = FALSE)
  }
  med_to_mean <- .validate_med_to_mean(med_to_mean, "med_to_mean")
  # The nine formula options that a column of the dataset can also give, row by row:
  # case and surrounding spaces folded (maintainer's decision Q3), synonyms kept.
  rr_to_or <- .validate_method_argument(rr_to_or, "rr_to_or")
  or_to_rr <- .validate_method_argument(or_to_rr, "or_to_rr")
  or_to_cor <- .validate_method_argument(or_to_cor, "or_to_cor")
  smd_to_cor <- .validate_method_argument(smd_to_cor, "smd_to_cor")
  smd_var <- .validate_method_argument(smd_var, "smd_var")
  smd_denom <- .validate_method_argument(smd_denom, "smd_denom")
  pre_post_to_smd <- .validate_method_argument(pre_post_to_smd, "pre_post_to_smd")
  cor_to_smd <- .validate_method_argument(cor_to_smd, "cor_to_smd")
  unit_type <- .validate_method_argument(unit_type, "unit_type")
  # The assumed pre-post correlation fills every row without its own: 1.2, -1.5 or NA
  # used to reach the routes, which then computed at the 0.8 fallback while the flags
  # reported something else (audit 2026-10-07)
  if (!is.numeric(r_pre_post) || length(r_pre_post) != 1L || is.na(r_pre_post) ||
      abs(r_pre_post) >= 1) {
    stop("'r_pre_post' must be a single number strictly between -1 and 1.", call. = FALSE)
  }
  # Checked here under its own name: the route reported a typo under its argument,
  # 'agreement_se', which the user never typed (audit 2026-10-07)
  # (case and spaces folded like the other options, Q5 of the audit of 2026-11-06)
  icc_agreement_se <- .fold_choice(icc_agreement_se)
  if (length(icc_agreement_se) != 1L || !icc_agreement_se %in% c("compute", "drop")) {
    stop("'", paste(icc_agreement_se, collapse = "', '"), "' not in tolerated values for the ",
         "'icc_agreement_se' argument. Possible inputs are: 'compute', 'drop'", call. = FALSE)
  }
  # a named vector is accepted, as summary() accepts it ("$ operator is invalid for
  # atomic vectors" otherwise; audit 2026-10-07)
  if (!is.list(flag_options)) flag_options <- as.list(flag_options)
  # The input checks below read measure and max_asymmetry before the checks that used to
  # come later in this function: measure = "ALPHA" disabled the measure-scoped input
  # checks, and an NA max_asymmetry aborted with R's internal "integerOneIndex" error
  # (audit 2026-10-07). Both are settled here, first. Surrounding spaces are folded as
  # well as the case, as for the other options (Q5 of 2026-11-07; ' g ' was an error,
  # audit 2026-11-07, mM-01).
  measure = tolower(trimws(measure))
  if (!is.numeric(max_asymmetry) || length(max_asymmetry) != 1L ||
      is.na(max_asymmetry) || max_asymmetry < 0) {
    stop("'max_asymmetry' must be a single non-negative number (a percentage, e.g. 50).",
         call. = FALSE)
  }
  # summary() refuses a hierarchy naming routes that do not exist; the default one
  # names three SMD routes, which most measures do not have (audit 2026-10-07)
  hierarchy_supplied <- !missing(hierarchy)
  # verbose = FALSE also silences the notes the routes print themselves (the
  # bonett-to-digby fallback of or_to_cor, the out-of-range biserial correlation),
  # which used to print whatever verbose said (audit 2026-10-07)
  .old_quiet <- get0("quiet", envir = .mcv_notices, ifnotfound = FALSE)
  assign("quiet", !isTRUE(verbose), envir = .mcv_notices)
  on.exit(assign("quiet", .old_quiet, envir = .mcv_notices), add = TRUE)
  # The tetrachoric correlation of a 2x2 table is the slow part of a binary row (a
  # bivariate-normal integral per table: 226 s for 2000 tables under measure = "or")
  # and only the r and z measures read it, so the 2x2 routes skip it for every other
  # measure (audit 2026-10-07).
  .old_skip_tet <- get0("skip_tetrachoric", envir = .mcv_notices, ifnotfound = FALSE)
  assign("skip_tetrachoric", !measure %in% c("r", "z"), envir = .mcv_notices)
  on.exit(assign("skip_tetrachoric", .old_skip_tet, envir = .mcv_notices), add = TRUE)
  # The note on a biserial correlation outside -1 to 1 (its Fisher's z is NA) concerns the r and
  # z measures only: under g, d, md or or no correlation is read and no row loses its estimate,
  # yet it was the first message of the example of the README (maintainer, QH17 of the broad
  # audit of 59f8bb0, hJ-05). A direct call of a route, which returns r and z, still prints it.
  .old_cor_note <- get0("cor_not_read", envir = .mcv_notices, ifnotfound = FALSE)
  assign("cor_not_read", !measure %in% c("r", "z"), envir = .mcv_notices)
  on.exit(assign("cor_not_read", .old_cor_note, envir = .mcv_notices), add = TRUE)
  # The routes run inside convert_df() leave to Tier 1 what Tier 1 names (an average-
  # measures ICC with no usable k, audit 2026-11-07 mC-03): .icc_inside_convert_df() reads
  # this flag rather than the call stack.
  .old_in_cdf <- get0("in_convert_df", envir = .icc_notices, ifnotfound = FALSE)
  assign("in_convert_df", TRUE, envir = .icc_notices)
  on.exit(assign("in_convert_df", .old_in_cdf, envir = .icc_notices), add = TRUE)

  # The floor-effect check read the lowest score of one item from a column named
  # scale_min until 2026-11-03, when it became item_min (the name left open which score
  # it was the minimum of). A sheet written before is read the same way, with a warning.
  if (is.data.frame(x) && "scale_min" %in% colnames(x) && !"item_min" %in% colnames(x)) {
    colnames(x)[colnames(x) == "scale_min"] <- "item_min"
    warning("The column 'scale_min' is read as 'item_min', its new name (the lowest score ",
            "one item can take). Rename it to silence this warning.", call. = FALSE)
  }

  x <- .check_data(x, split_adjusted = split_adjusted,
                   main_es = main_es, format = format_adjusted,
                   yates_chisq = yates_chisq)

  # The nine formula options, row by row: a column of the dataset named after the
  # option is read cell by cell (a factor as its labels, case and surrounding spaces
  # folded, synonyms kept) and its blank cells take the argument. A cell that is still
  # unreadable is NOT read as another formula: the row gives no effect size, and one
  # warning per column names the rows and the values (maintainer's decision Q3, audit
  # 2026-11-02 C-11b / G-16). Before, such a cell stopped the whole run inside a route,
  # except for unit_type, whose cell was read as raw units; a factor column could not
  # take the argument in its blank cells, and pre_post_to_smd as a factor reached the
  # routes as its integer codes. Done here, before anything reads these columns.
  .method_bad_row <- rep(FALSE, nrow(x))
  # per row, the unreadable cells ("'cor_to_smd' = 'Cooperr'"), stored for summary()
  .method_bad_txt <- rep("", nrow(x))
  for (i in names(.method_option_values())) {
    .arg_val <- get(i, inherits = FALSE)
    if (!i %in% colnames(x)) {
      x[[i]] <- rep(.arg_val, nrow(x))
      next
    }
    .mc <- .read_method_column(x[[i]], i, .arg_val)
    x[[i]] <- .mc$values
    if (any(.mc$bad)) {
      .method_bad_row <- .method_bad_row | .mc$bad
      .cell_txt <- paste0("'", i, "' = '", .mc$raw[.mc$bad], "'")
      .method_bad_txt[.mc$bad] <- ifelse(nzchar(.method_bad_txt[.mc$bad]),
                                         paste(.method_bad_txt[.mc$bad], .cell_txt, sep = ", "),
                                         .cell_txt)
      .bad_vals <- unique(.mc$raw[.mc$bad])
      .bad_desc <- vapply(.bad_vals, function(v) {
        paste0("'", v, "' (row ", paste(x$row_id[.mc$bad & .mc$raw == v], collapse = ", "), ")")
      }, character(1))
      warning("Unreadable value(s) in the '", i, "' column: ",
              paste(.bad_desc, collapse = ", "), ". Possible values are ",
              .method_option_labels()[[i]], ". These rows give no effect size.",
              call. = FALSE)
    }
  }

  # rows with defaulted r_pre_post
  .r_defaulted_exp <- is.na(x[, "r_pre_post_exp"])
  .r_defaulted_nexp <- is.na(x[, "r_pre_post_nexp"])
  x[.r_defaulted_exp, "r_pre_post_exp"] <- r_pre_post
  x[.r_defaulted_nexp, "r_pre_post_nexp"] <- r_pre_post

  # An unreported r that is imputed without comment is a substantive assumption. How
  # it bites depends on the standardizer: for change-SD methods (morris_dz,
  # cooper/morris_drm) the assumed r scales the point estimate, while for baseline-SD
  # (bonett) and average-SD (morris_dav) the point estimate is r-free and only the SE
  # and CI move. Warn once, and only for rows that actually feed an r-consuming route
  # (pre/post, mean-change or paired), since datasets with no such data never reach
  # the formulas.
  #
  # Which rows carry r-consuming data IN THAT ARM, over .r_consuming_columns().
  # Each mask must be ANDed with its own arm's .r_defaulted_*, never
  # ORed blindly: on a single-group row -- and on any two-group row whose pre/post,
  # mean-change or paired data sits in one arm only -- the absent arm's r_pre_post is
  # structurally NA, so the plain OR reports an imputation on a row that supplied its
  # correlation and whose arithmetic used the supplied value. Defined once and called at
  # both sites, so the verbose note and flag V6 cannot drift apart.
  .r_consuming_arms <- function(x) {
    cols <- intersect(.r_consuming_columns(), colnames(x))
    # A within-group d or g reported by the study feeds a route only with its
    # standardizer (paired_d_type has no default): without it nothing is computed from
    # the value, so it does not make the row r-consuming, and the row is not told that
    # an assumed correlation was used beside the note saying its value gives no effect
    # size. The normaliser is idempotent, so this reads the column as typed (first call)
    # and as stored (second call) alike.
    pd_typed <- if ("paired_d_type" %in% colnames(x)) {
      !is.na(.normalise_paired_d_type(x[, "paired_d_type"]))
    } else rep(FALSE, nrow(x))
    # and a d or g comparing the changes of two groups, with its own type column
    cd_typed <- if ("cohen_d_change_type" %in% colnames(x)) {
      !is.na(.normalise_paired_d_type(x[, "cohen_d_change_type"]))
    } else rep(FALSE, nrow(x))
    # The baseline SDs beside a difference in slope standardize it and read no correlation; they
    # count with a baseline mean only (2026-12-31)
    with_slope <- rowSums(!is.na(x[, grep("^slope_(md|duration)", colnames(x)), drop = FALSE])) > 0
    arm <- function(pattern) {
      # a statistic of the comparison of the two groups, which carries no group suffix (the t
      # or F of their changes), reads the correlation of both groups. No within-group route
      # reads such a statistic, so it reads no correlation under dw, gw and mdw.
      cc <- c(grep(pattern, cols, value = TRUE),
              if (!measure %in% c("dw", "gw", "mdw")) cols[!grepl("_(exp|nexp)$", cols)])
      if (length(cc) == 0) return(rep(FALSE, nrow(x)))
      pd <- grepl("^paired_[dg]_", cc)
      cd <- cc %in% .change_d_routes()
      bl <- grepl("^mean_pre_(sd|se|ci_lo|ci_up)_", cc)
      any_of <- function(sel) {
        if (!any(sel)) return(rep(FALSE, nrow(x)))
        rowSums(!is.na(x[, cc[sel], drop = FALSE])) > 0
      }
      any_of(!pd & !cd & !bl) | (!with_slope & any_of(bl)) | (pd_typed & any_of(pd)) | (cd_typed & any_of(cd))
    }
    list(exp = arm("_exp$"), nexp = arm("_nexp$"))
  }

  if (verbose) {
    # Single source of truth for "does this row feed an r-consuming route?", shared
    # with flag V6 below. Evaluated here against the input as the user supplied it;
    # V6 re-evaluates it after validation, which may have NA'd an invalid value.
    .arms <- .r_consuming_arms(x)
    .imputed_rows <- (.r_defaulted_exp & .arms$exp) | (.r_defaulted_nexp & .arms$nexp)
    .n_imputed <- sum(.imputed_rows)
    if (.n_imputed > 0) {
      # Change-SD standardizers make the point estimate itself depend on r; the
      # mean-change and paired-t/F routes are always standardized by the change SD
      # (coerced to cooper), so their point estimates depend on r regardless of the
      # requested method. Resolved per row: pre_post_to_smd is one of the method
      # arguments convert_df reads from a column of the dataset, and that merge (a few
      # lines below) has not run yet, so the scalar alone would name a standardizer the
      # affected rows never received.
      .pp_row <- if ("pre_post_to_smd" %in% colnames(x)) {
        .m <- as.character(x[, "pre_post_to_smd"])
        .m[is.na(.m)] <- as.character(pre_post_to_smd)[1]
        .m
      } else {
        rep(as.character(pre_post_to_smd)[1], nrow(x))
      }
      .pp_imputed <- sort(unique(.pp_row[.imputed_rows]))
      .pp_label <- paste0("'", .pp_imputed, "'", collapse = "/")
      .r_scales_point <- all(.pp_imputed %in% c("morris_dz", "morris_drm", "cooper"))
      .impact <- if (.r_scales_point) {
        paste0("Under the ", .pp_label, " standardizer the assumed\n",
               "  correlation can change the point estimate, not only the SE (under 'morris_dz',\n",
               "  only where the change SD is rebuilt from the pre and post SDs).")
      } else {
        paste0("Under the ", .pp_label, " standardizer the point estimate is\n",
               "  r-free and only the SE/CI depend on the assumed correlation; note that\n",
               "  mean-change and paired-t/F rows are standardized by the change SD, whose\n",
               "  point estimate does depend on r.")
      }
      # a within-group d or g reported by the study, among the rows with an assumed r
      .pd_cols_v <- intersect(c("paired_d_exp", "paired_d_nexp", "paired_g_exp", "paired_g_nexp"),
                              colnames(x))
      .pd_imputed <- length(.pd_cols_v) > 0 &&
        any(!is.na(x[.imputed_rows, .pd_cols_v, drop = FALSE]))
      message(
        "Note: r_pre_post was not reported for ", .n_imputed, " row(s) with pre/post, ",
        "mean-change or paired data;\n  the default r_pre_post = ", r_pre_post,
        " was assumed. ", .impact,
        if (.pd_imputed) paste0(
          "\n  A within-group d or g reported by a study is converted with the assumed ",
          "correlation\n  whenever its standardizer ('paired_d_type') is not the one ",
          "requested.") else "",
        "\n  Supply r_pre_post_exp/r_pre_post_nexp when available, or run a ",
        "sensitivity analysis\n  over plausible values."
      )
    }
  }

  # The argument and the column of the nine formula options were read and merged just
  # after .check_data() above (unit_type included: an unreadable value is no longer
  # read as raw units).
  r_pre_post = rep(r_pre_post, nrow(x))

  # P10: smd_denom is honoured only by the endpoint means family; rows reaching
  # the SMD via any other route keep the pooled-SD standardizer. Say so once,
  # or a "Glass" analysis silently mixes estimands across methods.
  .denom_used <- .normalize_smd_denom(x[, "smd_denom"])
  if (verbose && any(!is.na(.denom_used) & .denom_used != "pooled")) {
    message(
      "Note: smd_denom is honoured by the endpoint means family only ",
      "(es_from_means_sd, es_from_means_se, es_from_means_ci).\n  Rows whose effect size ",
      "comes from any other method (t/F statistics, cohen_d/hedges_g, eta-squared,\n  ",
      "point-biserial r, medians/ranges/quartiles, plots, ANCOVA, raw mean differences) ",
      "use the pooled-SD\n  standardizer. Check 'info_used' in summary() to see which ",
      "standardizer each row received."
    )
  }

  # input validation
  # Drop the entries it rejected, so the default really is what gets used.
  .bad_fo <- .validate_flag_options(flag_options, context = "convert_df")   # roadmap 2.5
  if (length(.bad_fo)) flag_options <- flag_options[setdiff(names(flag_options), .bad_fo)]
  enable_info <- if (!is.null(flag_options$enable_informational)) {
    flag_options$enable_informational
  } else {
    .default_flag_options()$enable_informational
  }
  sd_ratio_max_val <- if (!is.null(flag_options$sd_ratio_max)) {
    flag_options$sd_ratio_max
  } else {
    .default_flag_options()$sd_ratio_max
  }
  sd_ratio_bl_ep_min_val <- if (!is.null(flag_options$sd_ratio_bl_ep_min)) {
    flag_options$sd_ratio_bl_ep_min
  } else {
    .default_flag_options()$sd_ratio_bl_ep_min
  }
  baseline_imb_max_val <- if (!is.null(flag_options$baseline_imbalance_max)) {
    flag_options$baseline_imbalance_max
  } else {
    .default_flag_options()$baseline_imbalance_max
  }
  enable_cross_row_val <- if (!is.null(flag_options$enable_cross_row)) {
    flag_options$enable_cross_row
  } else {
    .default_flag_options()$enable_cross_row
  }
  templated_min_match_val <- if (!is.null(flag_options$templated_min_match)) {
    flag_options$templated_min_match
  } else {
    .default_flag_options()$templated_min_match
  }
  paired_as_indep_tol_val <- if (!is.null(flag_options$paired_as_indep_tol)) {
    flag_options$paired_as_indep_tol
  } else {
    .default_flag_options()$paired_as_indep_tol
  }
  margin_range_min_val <- if (!is.null(flag_options$margin_range_min)) {
    flag_options$margin_range_min
  } else {
    .default_flag_options()$margin_range_min
  }
  floor_pos_severe_val <- if (!is.null(flag_options$floor_position_severe)) {
    flag_options$floor_position_severe
  } else {
    .default_flag_options()$floor_position_severe
  }
  floor_pos_mild_val <- if (!is.null(flag_options$floor_position_mild)) {
    flag_options$floor_position_mild
  } else {
    .default_flag_options()$floor_position_mild
  }
  range_sd_lo_mult_val <- if (!is.null(flag_options$range_sd_lo_mult)) {
    flag_options$range_sd_lo_mult
  } else {
    .default_flag_options()$range_sd_lo_mult
  }
  range_sd_hi_mult_val <- if (!is.null(flag_options$range_sd_hi_mult)) {
    flag_options$range_sd_hi_mult
  } else {
    .default_flag_options()$range_sd_hi_mult
  }
  range_iqr_lo_mult_val <- if (!is.null(flag_options$range_iqr_lo_mult)) {
    flag_options$range_iqr_lo_mult
  } else {
    .default_flag_options()$range_iqr_lo_mult
  }
  range_iqr_hi_mult_val <- if (!is.null(flag_options$range_iqr_hi_mult)) {
    flag_options$range_iqr_hi_mult
  } else {
    .default_flag_options()$range_iqr_hi_mult
  }
  omega_hs_suspect_max_val <- if (!is.null(flag_options$omega_hs_suspect_max)) {
    flag_options$omega_hs_suspect_max
  } else {
    .default_flag_options()$omega_hs_suspect_max
  }
  overlap_tol_val <- if (!is.null(flag_options$overlap_tol)) {
    flag_options$overlap_tol
  } else {
    .default_flag_options()$overlap_tol
  }
  reliability_se_min_ratio_val <- if (!is.null(flag_options$reliability_se_min_ratio)) {
    flag_options$reliability_se_min_ratio
  } else {
    .default_flag_options()$reliability_se_min_ratio
  }
  identical_es_n_ratio_val <- if (!is.null(flag_options$identical_es_n_ratio)) {
    flag_options$identical_es_n_ratio
  } else {
    .default_flag_options()$identical_es_n_ratio
  }
  # Normalise the reliability estimand and provenance columns before validation and
  # before they are stored, so the flags, the route and the data.frame the user
  # meta-regresses on all refer to the same levels. Without this, summary() returned
  # the raw strings ("psych", "bifactor CFA") while V39 reported the normalised ones,
  # and rma(mods = ~ omega_estimator) aborted on singleton levels.
  # .normalise_omega_type() returns NA for NA (unlike .normalise_icc_type() below), so a
  # blank cell survives this step and V38's own rescue line can still read it as the
  # documented default rather than as "unspecified".
  #
  # The normalisers run with warn = FALSE here, so a label they cannot read (a typo such
  # as 'hierarchcal', 'polychorc', 'ordinl') became "unspecified" in silence and left
  # V38/V39/V45/V54/V59 without a word (lot 3, 2026-09-28). The raw cells are read FIRST,
  # for V61 to quote what the user typed; a cell saying the value was not reported is a
  # blank, not an unreadable label.
  .label_unrec <- .label_unrecognised(x)
  # alpha_type is stored normalised like the omega columns, so the summary() output and a
  # moderator analysis see the levels the flags see, not the strings typed on the sheet.
  if ("alpha_type" %in% colnames(x))
    x$alpha_type <- .normalise_alpha_type(x$alpha_type, warn = FALSE)
  # scale_metric: the metric of scale_mean for V44 (blank = "sum").
  if ("scale_metric" %in% colnames(x))
    x$scale_metric <- .normalise_scale_metric(x$scale_metric, warn = FALSE)
  if ("omega_type" %in% colnames(x))
    x$omega_type <- .normalise_omega_type(x$omega_type, warn = FALSE)
  if ("omega_estimator" %in% colnames(x))
    x$omega_estimator <- .normalise_omega_estimator(x$omega_estimator, warn = FALSE)
  # omega_matrix follows omega_estimator exactly: provenance with no package default,
  # so a blank becomes "unspecified" and V54 does not count it as a level.
  if ("omega_matrix" %in% colnames(x))
    x$omega_matrix <- .normalise_omega_matrix(x$omega_matrix, warn = FALSE)
  # sem_basis the same way (idempotent, so the two SEM routes that read it again stay
  # silent). An unreadable label warns once, and only when the SEM is what is analysed.
  if ("sem_basis" %in% colnames(x))
    x$sem_basis <- .normalise_sem_basis(x$sem_basis, warn = identical(measure, "sem"))
  # paired_d_type: how a within-group d or g reported by the study was standardized
  # ("change_score" or "raw_score"). Stored normalised like the columns above. A blank, a
  # cell saying the standardizer was not reported and an unreadable label all become NA,
  # and the four routes that read the column then give no estimate: it has no default
  # (a d_z of 1.0 is 0.63 on the raw-score metric at r = 0.8). The raw cells are read
  # first, so that the unreadable-label flag can quote what was typed.
  if ("paired_d_type" %in% colnames(x)) {
    .pd_type <- .label_resolve(x$paired_d_type, .paired_d_type_map)
    .label_unrec$paired_d_type <- list(flag = .pd_type$bad, raw = .pd_type$raw)
    x$paired_d_type <- .pd_type$out
  }
  # cohen_d_change_type: how a d or g comparing the changes of two groups was standardized, with
  # the labels of paired_d_type and, like it, no default (R/es_from_CHANGE_D.R)
  if ("cohen_d_change_type" %in% colnames(x)) {
    .cd_type <- .label_resolve(x$cohen_d_change_type, .paired_d_type_map)
    .label_unrec$cohen_d_change_type <- list(flag = .cd_type$bad, raw = .cd_type$raw)
    x$cohen_d_change_type <- .cd_type$out
  }
  # icc_type too, for the same reason and one more: V31 keys on this column, and
  # without normalisation here it would compare the raw cell against the literal
  # "agreement", so 8 of the 10 spellings that es_from_icc() resolves to agreement
  # would never fire the flag. NA is left as NA. .normalise_icc_type() would map it to
  # "agreement", but V31 and es_from_icc() already treat an absent value as the
  # default, and rewriting NA into the column would misreport what the user supplied.
  # An unrecognised label is recorded for the Tier-1 flag below and left NA in the
  # column (it resolves to the package default downstream, like a blank), rather than
  # rewritten into the literal 'agreement' the user never typed.
  # A cell saying the type was not reported ('non precise', 'unspecified') is stored
  # as a blank too: it is one, and V49 does not fire on it.
  .icc_unrec <- NULL
  .icc_k_lab <- NULL
  if ("icc_type" %in% colnames(x)) {
    # The number of measurements an ICC(a,b) label states (b, the number of ratings
    # averaged) fills a blank n_measurements on an ICC row, before the label is stored
    # normalised and the number lost, so that the step-down, the closed-form SE and the
    # Tier-1 checks all read it. A label that disagrees with n_measurements is named by
    # Tier 1, which sets n_measurements to missing under correct_inputs = TRUE so that the
    # row gives no estimate (Q-P3-1 of the audit of 2026-11-06, decided 2026-11-07).
    if ("icc" %in% colnames(x)) {
      .lk <- .icc_k_from_label(x$icc_type, x$n_measurements)
      .has_icc <- !is.na(x$icc)
      .fill <- .lk$filled & .has_icc
      x$n_measurements[.fill] <- .lk$label_k[.fill]
      .icc_k_lab <- list(filled = .fill, clash = .lk$clash & .has_icc,
                         label_txt = .lk$label_txt, raw = as.character(x$icc_type))
    }
    keep_na <- is.na(x$icc_type)
    unrec <- .icc_type_unrecognised(x$icc_type)
    blank <- .icc_type_is_blank(x$icc_type)
    # A cell naming a two-way model without the definition is named by V49 whether or not
    # its unit is read (maintainer's decision Q4, audit 2026-11-06 nC-01): 'Two-Way Random,
    # Average Measures' resolves to agreement_average and is stepped down, and V49 still
    # says the definition is missing. Only an unread cell is set to missing below, so the
    # resolved one keeps its level.
    .icc_unrec <- list(flag = unrec | .icc_type_model_only(x$icc_type),
                       raw = as.character(x$icc_type))
    x$icc_type <- .normalise_icc_type(x$icc_type, warn = FALSE)
    x$icc_type[keep_na | unrec | blank] <- NA
  }

  # Read before the input checks, which may set these cells to missing and remove the record
  # of the sizes .check_data() derived (interface I-4 of the corrections of the audit of
  # 2026-11-15, read here as interface I-7 of the broad audit of 59f8bb0 asks):
  # - the covariate counts entered, so that a count the checks set to missing (negative or not
  #   finite) is not then called "not provided" by the q = 0 fill below (hD-01);
  # - the rows whose two group sizes were drawn from the four cells of their 2x2 table, on
  #   which the route from the cases and the group sizes reads the same table again (hF-06).
  .ncov_entered <- if ("n_cov_ancova" %in% colnames(x)) !is.na(x$n_cov_ancova) else
    rep(FALSE, nrow(x))
  # (the same for the covariates of a regression, QH7 of the broad audit of 59f8bb0)
  .ncovr_entered <- if ("n_covariates" %in% colnames(x)) !is.na(x$n_covariates) else
    rep(FALSE, nrow(x))
  .dsz <- attr(x, "derived_sizes")
  .arms_from_cells <- if (is.data.frame(.dsz) && all(c("n_exp", "n_nexp") %in% names(.dsz))) {
    .dsz$n_exp %in% "cells" & .dsz$n_nexp %in% "cells"
  } else rep(FALSE, nrow(x))
  # the ordered categories as entered: a cell the checks set to missing is named by them
  .ord_entered <- x[c(.ordinal_cols("exp"), .ordinal_cols("nexp"), "n_cat_improved")]
  validation <- .validate_input_data(x, max_asymmetry = max_asymmetry, verbose = verbose,
                                      icc_type_unrecognised = .icc_unrec,
                                      icc_k_label = .icc_k_lab,
                                      label_unrecognised = .label_unrec,
                                      enable_informational = enable_info,
                                      sd_ratio_max = sd_ratio_max_val,
                                      sd_ratio_bl_ep_min = sd_ratio_bl_ep_min_val,
                                      baseline_imbalance_max = baseline_imb_max_val,
                                      enable_cross_row = enable_cross_row_val,
                                      templated_min_match = templated_min_match_val,
                                      identical_es_n_ratio = identical_es_n_ratio_val,
                                      measure = measure,
                                      alpha_to_es = alpha_to_es,
                                      icc_to_es = icc_to_es,
                                      omega_to_es = omega_to_es,
                                      paired_as_indep_tol = paired_as_indep_tol_val,
                                      floor_position_severe = floor_pos_severe_val,
                                      floor_position_mild = floor_pos_mild_val,
                                      margin_range_min = margin_range_min_val,
                                      range_sd_lo_mult = range_sd_lo_mult_val,
                                      range_sd_hi_mult = range_sd_hi_mult_val,
                                      range_iqr_lo_mult = range_iqr_lo_mult_val,
                                      range_iqr_hi_mult = range_iqr_hi_mult_val,
                                      omega_hs_suspect_max = omega_hs_suspect_max_val,
                                      overlap_tol = overlap_tol_val,
                                      reliability_se_min_ratio = reliability_se_min_ratio_val,
                                      # The Tier-1 cross-row checks (V35-V43) assert a
                                      # fact about "the rest of the pool", so they must
                                      # see the same strata the Tier-2 ones do; and the
                                      # SE-source switches decide which reliability rows
                                      # will have an SE at all, which V44 reports on.
                                      flag_group = flag_options$flag_group,
                                      alpha_se_source = alpha_se_source,
                                      omega_se_source = omega_se_source,
                                      # V44 under measure = "sem" reads the SEM
                                      # routes, whose standard error depends on both
                                      sem_to_es = sem_to_es,
                                      sem_df = sem_df,
                                      # V31's advice depends on it (FX4a, E-19)
                                      icc_agreement_se = icc_agreement_se,
                                      correct_inputs = correct_inputs,
                                      ancova_opts = flag_options[grep("^ancova_f_", names(flag_options))],
                                      outcome_id = flag_options$outcome_id)
  x <- validation$data
  # Under correct_inputs = FALSE an infinite input is kept in the data, for inspection, but no
  # route reads it: a mean of Inf gave es = Inf beside a finite SE, a Cronbach's alpha of -Inf
  # es = Inf (maintainer, QH18 of the broad audit of 59f8bb0, hX-05). The routes get NA in its
  # place, as under correct_inputs = TRUE, and a user value takes its interval with it there too
  # (hB-05: the route reads an estimate from the two bounds alone). The cells are put back in
  # the data the object keeps (attr "raw_data") once the routes have run.
  .inf_kept <- list()
  if (!correct_inputs) {
    for (col in colnames(x)) {
      v <- x[[col]]
      if (!is.numeric(v)) next
      bad <- which(is.infinite(v))
      if (!length(bad)) next
      .inf_kept[[col]] <- list(row = bad, value = v[bad])
      x[[col]][bad] <- NA_real_
    }
    for (col in intersect(c("user_es_crude", "user_es_adj"), names(.inf_kept))) {
      bad <- .inf_kept[[col]]$row
      for (cc in intersect(paste0(c("user_ci_lo_", "user_ci_up_"), sub("^user_es_", "", col)),
                           colnames(x))) {
        b2 <- bad[is.finite(suppressWarnings(as.numeric(x[[cc]][bad])))]
        if (!length(b2)) next
        prev <- .inf_kept[[cc]]
        .inf_kept[[cc]] <- list(row = c(prev$row, b2), value = c(prev$value, x[[cc]][b2]))
        x[[cc]][b2] <- NA_real_
      }
    }
  }

  # V11's bounded-column check may have set an out-of-range r_pre_post to NA, AFTER the
  # default fill near the top of this function. Such a row is operationally a defaulted
  # row and must be treated as one, in both directions:
  #   * it is re-filled here, because otherwise it reaches the es_from_* route with
  #     r = NA and picks up that route's own formal default (0.8), silently overriding
  #     the r_pre_post the caller passed to convert_df(). Measured on one row:
  #     g = 0.0727 under the route default against 0.2887 for the requested r = 0.3.
  #   * it is folded into .r_defaulted_*, because those masks were computed before the
  #     invalidation, so the row would otherwise carry r_defaulted = FALSE and get
  #     neither the V6 note below nor the "(r-sensitive: ...)" annotation summary()
  #     attaches from attr(res, "r_defaulted").
  # Inert when correct_inputs = FALSE, which preserves the value instead of NA-ing it.
  # NOTE: r_pre_post was expanded to one value per row above, so it is INDEXED here,
  # not recycled.
  .r_voided_exp  <- is.na(x[, "r_pre_post_exp"])  & !.r_defaulted_exp
  .r_voided_nexp <- is.na(x[, "r_pre_post_nexp"]) & !.r_defaulted_nexp
  if (any(.r_voided_exp))  x[.r_voided_exp,  "r_pre_post_exp"]  <- r_pre_post[.r_voided_exp]
  if (any(.r_voided_nexp)) x[.r_voided_nexp, "r_pre_post_nexp"] <- r_pre_post[.r_voided_nexp]
  .r_defaulted_exp  <- .r_defaulted_exp  | .r_voided_exp
  .r_defaulted_nexp <- .r_defaulted_nexp | .r_voided_nexp

  # V6: flag rows where r_pre_post used the default value and pre-post data is
  # present. Reuses .r_consuming_arms(), defined once above over
  # .r_consuming_columns(). Keeping one list matters here because intersect() drops
  # any name that is not a column, so a list naming columns that do not exist would
  # leave paired-t/F rows -- the ones where the assumed r scales the point estimate --
  # without a V6 flag, without the r_defaulted attribute, and without the
  # (r-sensitive: ...) annotations in summary().
  .v6_arms <- .r_consuming_arms(x)
  # the rows whose adjusted baseline means read r, and those where other data do: the note goes
  # beside the estimate it speaks of, crude or adjusted
  .v6_adj_cols <- intersect(c("ancova_mean_pre_exp", "ancova_mean_pre_nexp"), colnames(x))
  .v6_adj <- rowSums(!is.na(x[, .v6_adj_cols, drop = FALSE])) > 0
  .v6_raw <- Reduce(`|`, .r_consuming_arms(x[, setdiff(colnames(x), .v6_adj_cols), drop = FALSE]))
  .r_defaulted <- (.r_defaulted_exp & .v6_arms$exp) | (.r_defaulted_nexp & .v6_arms$nexp)
  for (i in which(.r_defaulted)) {
    # The quoted column name is load-bearing, not decoration: .v_flag_matches_scope()
    # routes a Tier-1 message on the FIRST quoted token it finds, and returns TRUE for
    # both scopes when it finds none -- so without it this crude-scope note is copied
    # into flags_adjusted, where the covariate correlation is cov_outcome_r and
    # r_pre_post plays no part.
    # Name the arm(s) actually defaulted, not always the exposed one: a row that
    # supplied r_pre_post_exp and omitted r_pre_post_nexp was told 'r_pre_post_exp'
    # was not provided, which is false about the user's own data. The crude-scope
    # column stays FIRST either way, so .v_flag_matches_scope() still routes to
    # flags_crude.
    # Only the arms whose data read r (.v6_arms): 'r_pre_post_nexp' was named on a
    # single-group row. An arm whose r was entered and then set to missing by V64 / V11 is
    # not one the user left blank: it is named for what happened to it (audit 2026-11-06,
    # nD-06), so the note no longer says "not provided by user" beside the message that
    # set the entered value to missing.
    .arm_ok_exp  <- .r_defaulted_exp[i]  && .v6_arms$exp[i]
    .arm_ok_nexp <- .r_defaulted_nexp[i] && .v6_arms$nexp[i]
    .def_cols <- c(if (.arm_ok_exp && !.r_voided_exp[i]) "r_pre_post_exp",
                   if (.arm_ok_nexp && !.r_voided_nexp[i]) "r_pre_post_nexp")
    .void_cols <- c(if (.arm_ok_exp && .r_voided_exp[i]) "r_pre_post_exp",
                    if (.arm_ok_nexp && .r_voided_nexp[i]) "r_pre_post_nexp")
    if (!length(.def_cols) && !length(.void_cols)) .def_cols <- "r_pre_post_exp"
    .why <- c(if (length(.def_cols)) paste0(paste0("'", .def_cols, "'", collapse = " and "),
                                            " not provided by user"),
              if (length(.void_cols)) paste0("in place of the ",
                                             paste0("'", .void_cols, "'", collapse = " and "),
                                             " entered and set to missing"))
    msg <- sprintf("[INFO] Default r_pre_post = %s used (%s)",
                   r_pre_post[1], paste(.why, collapse = ", and "))
    if (.v6_adj[i]) {
      msg_adj <- sub(" used (", " used for 'ancova_mean_pre_exp' (", msg, fixed = TRUE)
      msg <- if (.v6_raw[i]) paste(msg, msg_adj, sep = "; ") else msg_adj
    }
    if (nzchar(validation$issues[i])) {
      validation$issues[i] <- paste(validation$issues[i], msg, sep = "; ")
    } else {
      validation$issues[i] <- msg
    }
  }

  if (verbose) message("Calculations in progress, it may take up to 30 sec...")
  measure = tolower(trimws(measure))
  # max_asymmetry reaches .validate_input_data() unchecked: a character value silently
  # disabled the asymmetric-CI check, and NA or a vector aborted the run with R's internal
  # "integerOneIndex" message (audit 2026-09-13, P2-14). flag_options values are validated
  # by .validate_flag_options(); this argument gets the same treatment.
  if (!is.numeric(max_asymmetry) || length(max_asymmetry) != 1L ||
      is.na(max_asymmetry) || max_asymmetry < 0) {
    stop("'max_asymmetry' must be a single non-negative number (a percentage, e.g. 50).",
         call. = FALSE)
  }
  if (!measure %in% c("d", "g", "md", "dw", "gw", "mdw", "r", "z", "rp", "zp", "or", "rr", "irr", "hr", "logor", "logrr", "logirr", "loghr", "logvr", "logcvr", "nnt", "rd", "prop", "alpha", "omega", "icc", "sem")) {
    stop(paste0("'", measure, "' not in tolerated measures. Possible inputs are: 'md', 'd', 'g', 'dw', 'gw', 'mdw', 'or', 'rr', 'irr', 'hr', 'logor', 'logrr', 'logirr', 'loghr', 'r', 'z', 'rp', 'zp', 'logvr', 'logcvr', 'nnt', 'rd', 'prop', 'alpha', 'omega', 'icc', 'sem'"))
  } else if (!split_adjusted %in% c(TRUE, FALSE)) {
    stop(paste0("'", split_adjusted, "' not in tolerated values for the 'split_adjusted' argument. Should be a logical value (TRUE/FALSE)"))
  } else if (!format_adjusted %in% c("wide", "long")) {
    stop(paste0("'", format_adjusted, "' not in tolerated values for the 'format_adjusted' argument. Should be either 'long' or 'wide'."))
  } else if (!es_selected %in% c("auto", "minimum", "maximum", "hierarchy")) {
    stop(paste0("'", es_selected, "' not in tolerated values for the 'es_selected' argument. Possible inputs are: 'auto', 'hierarchy', 'minimum', 'maximum'"))
  } else if (!main_es %in% c(TRUE, FALSE)) {
    stop(paste0("'", main_es, "' not in tolerated values for the 'main_es' argument. Should be a logical value (TRUE/FALSE)"))
  }

  # 'es_selected' picks one effect size per comparison, whereas 'main_es = FALSE'
  # returns every estimation route. Combining them without this guard overwrites each
  # route row with the same min/max value, leaving the row count inflated k-fold.
  if (!main_es && es_selected %in% c("minimum", "maximum")) {
    stop(paste0("'es_selected = \"", es_selected, "\"' selects a single effect size per comparison ",
                "and is incompatible with 'main_es = FALSE', which returns every estimation route. ",
                "Use es_selected = 'auto' or 'hierarchy' with main_es = FALSE."))
  }

  # table_2x2_to_cor is commented out of the per-row method-column loop and of all
  # three es_from_2x2*() call sites, so without a check here
  # convert_df(x, measure = "r", table_2x2_to_cor = "banana") would run without error
  # and return byte-identical output, leaving the guard to fire only on a direct
  # es_from_2x2() call. Validate it on this path too, so a typo is reported rather
  # than absorbed. Case and surrounding spaces are folded first, as for the other
  # options (Q5 of 2026-11-07; 'Tetrachoric' was an error, audit 2026-11-07, mM-01). A single
  # value, like the other options: a vector of two was accepted (broad audit of 59f8bb0, hX-04).
  table_2x2_to_cor <- .validate_choice_argument(table_2x2_to_cor, "table_2x2_to_cor",
                                                "tetrachoric")

  if (measure %in% c("or", "rr", "irr", "hr")) {
    exp <- TRUE
    if (measure == "or") {
      measure <- "logor"
    } else if (measure == "rr") {
      measure <- "logrr"
    } else if (measure == "irr") {
      measure <- "logirr"
    } else if (measure == "hr") {
      measure <- "loghr"
    }
  } else {
    exp <- FALSE
  }
  # The 2x2 table behind an odds ratio or a risk ratio is rebuilt only to convert the one into
  # the other, and only some measures read the converted ratio (.or_rr_fit_needed(),
  # R/internal_or_rr_fit.R): under the others the routes skip the reconstruction, its cost and
  # its refusals (interface I-3 of the audit of 2026-11-15, jI-04 / jI-07), as they skip the
  # tetrachoric correlation above. Restored on exit.
  .fit_needed <- .or_rr_fit_needed(measure)
  .old_skip_or <- get0("skip_or_to_rr", envir = .mcv_notices, ifnotfound = FALSE)
  .old_skip_rr <- get0("skip_rr_to_or", envir = .mcv_notices, ifnotfound = FALSE)
  assign("skip_or_to_rr", !isTRUE(.fit_needed[["or_to_rr"]]), envir = .mcv_notices)
  assign("skip_rr_to_or", !isTRUE(.fit_needed[["rr_to_or"]]), envir = .mcv_notices)
  on.exit(assign("skip_or_to_rr", .old_skip_or, envir = .mcv_notices), add = TRUE)
  on.exit(assign("skip_rr_to_or", .old_skip_rr, envir = .mcv_notices), add = TRUE)

  # An omitted n_cov_ancova on a row that carries adjusted input means q = 0 (no
  # covariate beyond the grouping factor), the reading .es_from_d() documents for a
  # direct call; in the pipeline the cell is NA rather than missing, so the adjusted df
  # was NA, measure = "d" returned an estimate with NA bounds and measure = "g" nothing
  # (AUDIT-2026-09-07). Fill it, and say so.
  # (This block runs before the SMD routes: es_from_cohen_d_adj() reads n_cov_ancova too,
  # and ran before the fill until the audit of 2026-10-07.)
  if ("n_cov_ancova" %in% colnames(x)) {
    .adj_in <- intersect(c("ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_pooled",
                           "ancova_md", "ancova_t", "ancova_f", "ancova_t_pval", "ancova_f_pval",
                           "etasq_adj", "cohen_d_adj", "plot_ancova_mean_exp", "user_es_adj"),
                         colnames(x))
    .has_adj <- rep(FALSE, nrow(x))
    for (cc in .adj_in) {
      .in_cc <- !is.na(x[[cc]])
      # an adjusted ratio, risk difference or NNT entered by the user is carried through
      # without any degrees of freedom: the note fell on every such row (audit 2026-10-07)
      # The label is read as the user route reads it (.user_normalise_type(): case,
      # spaces and the synonyms "odds ratio", "risk ratio"...): the raw tolower() missed
      # 'OR ' or 'odds ratio', which got the note and q = 0 although the route carries
      # them without degrees of freedom (audit 2026-11-02, C-02 / C-03, FX2's handoff).
      if (cc == "user_es_adj" && "user_es_original_measure_adj" %in% colnames(x)) {
        .in_cc <- .in_cc & !(.user_normalise_type(x$user_es_original_measure_adj)$type %in%
          c("or", "rr", "irr", "hr", "logor", "logrr", "logirr", "loghr", "rd", "nnt"))
      }
      .has_adj <- .has_adj | .in_cc
    }
    .fill_q <- which(is.na(x$n_cov_ancova) & .has_adj)
    if (length(.fill_q) > 0) {
      x$n_cov_ancova[.fill_q] <- 0
      # The note is written after the routes, on the rows an adjusted route of the hierarchy
      # gives the measure requested (fE-05 of the verification of 2026-11-22): see below, where
      # the notes of the routes are written.
    }
  } else .fill_q <- integer(0)
  # The covariates of a linear regression (QH7 of the broad audit of 59f8bb0, hE-06): a blank
  # n_covariates beside a regression input is 0, filled and said by a note after the routes,
  # under the measures whose hierarchy reads a regression route (below). The four regression
  # routes read an omitted or NA count as 0, so the routes give the same numbers either way.

  # Every route below is evaluated on every row, so a row with n = 2 or an arm of one
  # participant made base R warn "NaNs produced" from each t quantile and square root
  # it touched (up to 56 warnings naming no row), and a package warning raised by a
  # shared kernel came back once per route (audit 2026-10-07). The NaN branches are
  # discarded or end as NA, so those warnings are dropped, and a repeated warning is
  # shown once. See .route_warning_filter().
  #
  # The routes are called inside with(x, ...), so a column of the dataset named like an
  # argument that applies to the whole dataset (pool_sd, alpha_to_es, max_asymmetry...)
  # took the argument's place row by row: a pool_sd column of TRUE beside
  # pool_sd = FALSE changed d by 47% while attr(, "conversion_args") said FALSE, and an
  # alpha_to_es column stopped every run (audit 2026-11-02, G-03). Such a column is set
  # aside under another name for the route calls, with a warning, and given back to the
  # output afterwards. The nine formula options read row by row, and the registered
  # columns of the same name (yates_chisq, unit_type), are not concerned.
  .shadowed <- intersect(.convert_df_with_arguments(), colnames(x))
  if (length(.shadowed)) {
    warning("Column(s) ", paste0("'", .shadowed, "'", collapse = ", "), " of the dataset ",
            "have the name of an argument of convert_df() that applies to every row: the ",
            "column is not read, and the argument is used.", call. = FALSE)
    names(x)[match(.shadowed, names(x))] <- paste0(".mcv_set_aside_", .shadowed)
  }
  # The refusals of the 2x2 reconstruction behind a printed odds ratio or risk ratio are kept
  # here rather than shown route by route: one warning per direction, formula and cause is
  # written after the routes, on the rows that no route gives the measure requested
  # (interface I-2 of the audit of 2026-11-15, jI-07: the warning announced an RR of NA on
  # rows whose RR summary() takes from another route). See .or_rr_fit_refused().
  .fit_col <- .fit_refusal_collector()
  withCallingHandlers({
  # SMD ----------------------------------------------
  # n_sample completes a missing arm (one arm and n_sample, or n_sample alone read as two
  # groups of n_sample / 2), as for a d or a g entered by the user without a standard error
  # (maintainer's answer QA of 2026-11-07, audit kM-01)
  es_cohen_d <- with(x, es_from_cohen_d(
    cohen_d = cohen_d, n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_d = reverse_d)
  )

  es_cohen_d_adj <- with(x, es_from_cohen_d_adj(
    cohen_d_adj = cohen_d_adj, n_cov_ancova = n_cov_ancova, cov_outcome_r = cov_outcome_r,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_d = reverse_d
  ))
  es_hedges_g <- with(x, es_from_hedges_g(
    hedges_g = hedges_g, n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_g = reverse_g
  ))

  # OR ----------------------------------------------
  # es_from_or() is the OR-alone route: it has no reported uncertainty to work from,
  # so it imputes var(logOR) by enumerating every 2x2 compatible with the case/control
  # margins and averaging (.se_from_or, R/internal_multiple_formulas.R:399). That
  # average runs about 1.4x wide, and its inflation grows with study size.
  #
  # On a row that also reports an SE or a CI, this route is therefore a dominated
  # duplicate of es_from_or_se()/es_from_or_ci(): identical point estimate, worse
  # variance. Left in, it inflates n_estimations, becomes eligible for selection under
  # es_selected = "minimum"/"maximum", and enters the Category-E cross-method
  # dispersion and CI-overlap checks as a spurious second method. Suppress it there.
  #
  # p-values and the Wald statistic of a logistic regression (logreg_t) are excluded from
  # the suppression, even though or_list_L2 now ranks es_odds_ratio_pval and es_logreg_t
  # above es_odds_ratio: the hierarchy already prefers the exact SE they give, so the
  # reconstruction is no longer selected on those rows, and leaving it running keeps it
  # available as a cross-method comparator (and as a fallback when the p-value is
  # unusable -- see the or_pval <= 0 guard below).
  #
  # The suppression must also never remove a route the user explicitly asked for. With
  # es_selected = "hierarchy" and "or" named in `hierarchy`, the marginal
  # reconstruction is the requested estimator rather than a redundant duplicate, and
  # dropping it would leave the row with no estimate at all. Token-matched on the
  # split hierarchy so that "or_se" and "or_ci" do not count as a request for "or".
  .or_route_requested <- "or" %in% trimws(strsplit(hierarchy, ">", fixed = TRUE)[[1]])
  .or_uncertainty_reported <- if (.or_route_requested) {
    rep(FALSE, nrow(x))
  } else {
    with(x,
      !is.na(logor_se) |
        (!is.na(or_ci_lo) & !is.na(or_ci_up)) |
        (!is.na(logor_ci_lo) & !is.na(logor_ci_up))
    )
  }
  es_odds_ratio <- with(x, es_from_or(
    or = ifelse(.or_uncertainty_reported, NA, or),
    logor = ifelse(.or_uncertainty_reported, NA, logor),
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample, small_margin_prop = small_margin_prop,
    or_to_rr = or_to_rr, or_to_cor = or_to_cor, reverse_or = reverse_or
  ))
  es_odds_ratio_se <- with(x, es_from_or_se(
    or = or, logor = logor, logor_se = logor_se, small_margin_prop = small_margin_prop,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp, n_sample = n_sample,
    n_cases = n_cases, n_controls = n_controls,
    or_to_rr = or_to_rr, or_to_cor = or_to_cor,
    reverse_or = reverse_or
  ))
  es_odds_ratio_ci <- with(x, es_from_or_ci(
    or = or, or_ci_lo, or_ci_up, logor = logor, small_margin_prop = small_margin_prop,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    logor_ci_lo = logor_ci_lo, logor_ci_up = logor_ci_up,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    or_to_rr = or_to_rr, or_to_cor = or_to_cor, reverse_or = reverse_or,
    max_asymmetry = max_asymmetry,
    ci_level = ci_level
  ))
  # A p-value of 0 -- what "p < 0.001" becomes when it is transcribed as a number --
  # sends qnorm(p/2) to -Inf and the recovered SE to exactly 0, i.e. an infinite
  # inverse-variance weight. Its twin p = 1 is degenerate in the same way and in the
  # same route: qnorm(1/2) is 0, so the recovered SE is +Inf and the CI is (-Inf, Inf).
  # Both are neutralised here rather than in .positive_columns(), which sees 0 and 1 as
  # in range for a probability. Harmless while this route ranked below the marginal
  # reconstruction; it is now the selected one, so a degenerate p would take the row
  # while a perfectly good reconstruction SE sat unused beside it.
  .or_pval_usable <- with(x, ifelse(!is.na(or_pval) & (or_pval <= 0 | or_pval >= 1),
                                    NA_real_, or_pval))
  es_odds_ratio_pval <- with(x, es_from_or_pval(
    or = or, logor = logor, or_pval = .or_pval_usable, small_margin_prop = small_margin_prop,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    or_to_rr = or_to_rr, or_to_cor = or_to_cor, reverse_or = reverse_or
  ))
  es_logreg_t <- with(x, es_from_logreg_t(
    or = or, logor = logor, rr = rr, logrr = logrr,
    logreg_t = logreg_t, small_margin_prop = small_margin_prop,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    or_to_rr = or_to_rr, or_to_cor = or_to_cor,
    rr_to_or = rr_to_or,
    # the flag of the ratio the statistic belongs to (QH9 of the broad audit of 59f8bb0)
    reverse_or = reverse_or, reverse_rr = reverse_rr
  ))
  # R ----------------------------------------------
  es_pearson_r <- with(x, es_from_pearson_r(
    pearson_r = pearson_r, n_sample = n_sample,
    unit_type = unit_type, sd_iv = sd_iv,
    unit_increase_iv = unit_increase_iv,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_pearson_r = reverse_pearson_r
  ))
  es_fisher_z <- with(x, es_from_fisher_z(
    fisher_z = fisher_z, n_sample = n_sample,
    unit_type = unit_type, sd_iv = sd_iv,
    unit_increase_iv = unit_increase_iv,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_fisher_z = reverse_fisher_z
  ))
  es_spearman_r <- with(x, es_from_spearman_rho(
    spearman_r = spearman_r, n_sample = n_sample,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv,
    unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_spearman_r = reverse_spearman_r
  ))

  # MEANS ----------------------------------------------
  es_means_sd_raw <- with(x, es_from_means_sd(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_exp = mean_exp, mean_sd_exp = mean_sd_exp,
    mean_nexp = mean_nexp, mean_sd_nexp = mean_sd_nexp,
    smd_var = smd_var, smd_denom = smd_denom, smd_to_cor = smd_to_cor, reverse_means = reverse_means
  )
  )
  es_means_se_raw <- with(
    x,
    es_from_means_se(
      n_exp = n_exp, n_nexp = n_nexp,
      mean_exp = mean_exp, mean_se_exp = mean_se_exp,
      mean_nexp = mean_nexp, mean_se_nexp = mean_se_nexp,
      smd_var = smd_var, smd_denom = smd_denom, smd_to_cor = smd_to_cor, reverse_means = reverse_means,
      # n_sample completes a missing group before the route chooses the quantile of its interval
      # (second correction round of the broad audit, gF-01, L4's handoff), as in the seven calls below
      n_sample = n_sample
    )
  )
  es_means_ci_raw <- with(
    x,
    es_from_means_ci(
      n_exp = n_exp, n_nexp = n_nexp,
      mean_exp = mean_exp, mean_ci_lo_exp = mean_ci_lo_exp, mean_ci_up_exp = mean_ci_up_exp,
      mean_nexp = mean_nexp, mean_ci_lo_nexp = mean_ci_lo_nexp, mean_ci_up_nexp = mean_ci_up_nexp,
      smd_var = smd_var, smd_denom = smd_denom, smd_to_cor = smd_to_cor, reverse_means = reverse_means,
      max_asymmetry = max_asymmetry,
      ci_level = ci_level
    )
  )
  # The two arms report different kinds of dispersion (an SD in one, an SE or a 95% CI in
  # the other): none of the three routes above reads the row, which each take one kind in
  # both arms. Each arm is then read with the first it reports of the SD, the SE and the
  # CI (.mixed_dispersion()), and the row is reported under the least direct kind it used.
  # A row one of the three routes can read does not come here. The SD route reads the group
  # sizes the route of that kind reads (.mixed_dispersion()$n): under the SE route a missing
  # group is completed from n_sample, as es_from_means_se() does (sixth correction round of the
  # broad audit, cF-02, interface I-I1).
  .mix_ep <- .mixed_dispersion(x, stems = c(end = "mean"), arms = c("exp", "nexp"))
  if (any(.mix_ep$mixed)) {
    .es_mix_ep <- with(x, es_from_means_sd(
      n_exp = .mix_ep$n$exp, n_nexp = .mix_ep$n$nexp,
      mean_exp = mean_exp, mean_sd_exp = .mix_ep$sd$end_exp,
      mean_nexp = mean_nexp, mean_sd_nexp = .mix_ep$sd$end_nexp,
      smd_var = smd_var, smd_denom = smd_denom, smd_to_cor = smd_to_cor, reverse_means = reverse_means
    ))
    es_means_se_raw <- .splice_route_rows(es_means_se_raw, .es_mix_ep,
                                          which(.mix_ep$kind %in% 2L))
    es_means_ci_raw <- .splice_route_rows(es_means_ci_raw, .es_mix_ep,
                                          which(.mix_ep$kind %in% 3L))
  }
  es_means_sd_pooled <- with(
    x,
    es_from_means_sd_pooled(
      n_exp = n_exp, n_nexp = n_nexp, mean_exp = mean_exp, mean_nexp = mean_nexp,
      mean_sd_pooled = mean_sd_pooled, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_means = reverse_means
    )
  )
  # plot
  es_plot_means_raw <- with(x, es_from_plot_means(
    n_exp = n_exp, n_nexp = n_nexp,
    plot_mean_exp = plot_mean_exp, plot_mean_nexp = plot_mean_nexp,
    plot_mean_sd_lo_exp = plot_mean_sd_lo_exp, plot_mean_sd_lo_nexp = plot_mean_sd_lo_nexp,
    plot_mean_sd_up_exp = plot_mean_sd_up_exp, plot_mean_sd_up_nexp = plot_mean_sd_up_nexp,
    plot_mean_se_lo_exp = plot_mean_se_lo_exp, plot_mean_se_lo_nexp = plot_mean_se_lo_nexp,
    plot_mean_se_up_exp = plot_mean_se_up_exp, plot_mean_se_up_nexp = plot_mean_se_up_nexp,
    plot_mean_ci_lo_exp = plot_mean_ci_lo_exp, plot_mean_ci_lo_nexp = plot_mean_ci_lo_nexp,
    plot_mean_ci_up_exp = plot_mean_ci_up_exp, plot_mean_ci_up_nexp = plot_mean_ci_up_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_plot_means = reverse_plot_means, n_sample = n_sample,
    ci_level = ci_level
  ))
  # PRE POST MEANS ----------------------------------------------
  es_means_sd_pre_post <- with(
    x,
    es_from_means_sd_pre_post(
      n_exp = n_exp, n_nexp = n_nexp,
      mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
      mean_pre_sd_exp = mean_pre_sd_exp, mean_sd_exp = mean_sd_exp,
      mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
      mean_pre_sd_nexp = mean_pre_sd_nexp, mean_sd_nexp = mean_sd_nexp,
      r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

      smd_to_cor = smd_to_cor, reverse_means_pre_post = reverse_means_pre_post,
      pre_post_to_smd = pre_post_to_smd, smd_var = smd_var,
      pool_sd = pool_sd
    )
  )
  es_means_se_pre_post <- with(
    x,
    es_from_means_se_pre_post(
      n_exp = n_exp, n_nexp = n_nexp,
      mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
      mean_pre_se_exp = mean_pre_se_exp, mean_se_exp = mean_se_exp,
      mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
      mean_pre_se_nexp = mean_pre_se_nexp, mean_se_nexp = mean_se_nexp,
      r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

      smd_to_cor = smd_to_cor, reverse_means_pre_post = reverse_means_pre_post,
      pre_post_to_smd = pre_post_to_smd, smd_var = smd_var,
      pool_sd = pool_sd, n_sample = n_sample
    )
  )
  es_means_ci_pre_post <- with(
    x,
    es_from_means_ci_pre_post(
      n_exp = n_exp, n_nexp = n_nexp,
      mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
      mean_pre_ci_lo_exp = mean_pre_ci_lo_exp, mean_pre_ci_up_exp = mean_pre_ci_up_exp,
      mean_ci_lo_exp = mean_ci_lo_exp, mean_ci_up_exp = mean_ci_up_exp,
      mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
      mean_pre_ci_lo_nexp = mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp = mean_pre_ci_up_nexp,
      mean_ci_lo_nexp = mean_ci_lo_nexp, mean_ci_up_nexp = mean_ci_up_nexp,
      r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

      smd_to_cor = smd_to_cor, reverse_means_pre_post = reverse_means_pre_post,
      pre_post_to_smd = pre_post_to_smd, smd_var = smd_var,
      pool_sd = pool_sd,
      # The asymmetry of the intervals is read once in convert_df(), by the input checks, with
      # the rounding of the printed values; the routes' own warning has no such margin and named
      # 5.7% of correct integer-printed intervals (broad audit of 59f8bb0, hD-02). The same on
      # the three other routes that warn on it (mean changes, and both single-group routes).
      max_asymmetry = Inf,
      ci_level = ci_level
    )
  )
  # A row whose time points or arms report different kinds of dispersion (an SD at
  # baseline, an SE or a 95% CI at follow-up) is read by none of the three routes above,
  # which each take one kind everywhere. Every time point is then read with the first it
  # reports of the SD, the SE and the CI (.pre_post_mixed_dispersion()), and the row is
  # reported under the least direct kind it used: the SE route when an SE was converted,
  # the CI route when a CI was. A row one of the three routes can read does not come here.
  # The group sizes are those of the SE or CI route (.mixed_dispersion()$n, cF-02).
  .mix_2g <- .pre_post_mixed_dispersion(x, arms = c("exp", "nexp"))
  if (any(.mix_2g$mixed)) {
    .es_mix_2g <- with(
      x,
      es_from_means_sd_pre_post(
        n_exp = .mix_2g$n$exp, n_nexp = .mix_2g$n$nexp,
        mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
        mean_pre_sd_exp = .mix_2g$sd$pre_exp, mean_sd_exp = .mix_2g$sd$post_exp,
        mean_pre_nexp = mean_pre_nexp, mean_nexp = mean_nexp,
        mean_pre_sd_nexp = .mix_2g$sd$pre_nexp, mean_sd_nexp = .mix_2g$sd$post_nexp,
        r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

        smd_to_cor = smd_to_cor, reverse_means_pre_post = reverse_means_pre_post,
        pre_post_to_smd = pre_post_to_smd, smd_var = smd_var,
        pool_sd = pool_sd
      )
    )
    es_means_se_pre_post <- .splice_route_rows(es_means_se_pre_post, .es_mix_2g,
                                               which(.mix_2g$kind %in% 2L))
    es_means_ci_pre_post <- .splice_route_rows(es_means_ci_pre_post, .es_mix_2g,
                                               which(.mix_2g$kind %in% 3L))
  }

  # bonett/morris_dav need separate pre/post SDs, use cooper for mean change and paired
  # t/f. Resolved PER ROW: pre_post_to_smd is one of the nine method arguments merged
  # with a per-row column of the same name above, and all 13 receiving routes accept one
  # method per row (es_from_paired_t -> .paired_t_to_smd, es_from_mean_change_* -> the
  # kernel), so restricting from the length-1 formal argument discarded the column for
  # the whole mean-change and paired-t/F family: d_z rows silently got d_rm, which at
  # r = 0.6 is 11% off in the point estimate and 13% in the SE.
  pre_post_to_smd_restricted <- ifelse(
    x[, "pre_post_to_smd"] %in% c("bonett", "morris_dav"),
    "cooper",
    x[, "pre_post_to_smd"]
  )

  # The coercion above changes the estimand for the affected rows without any other
  # signal: they are standardized by the change SD (cooper/d_rm) while means_sd_pre_post rows
  # keep the requested baseline-SD (bonett) or average-SD (morris_dav)
  # standardizer. Tell the user whenever data that actually routes through a
  # coerced method is present.
  # Tested per row now that both sides are length-nrow vectors: the scalar comparison
  # `!identical(vector, scalar)` would be TRUE on every verbose run, including under
  # morris_dz, where no coercion happens at all.
  .coerced_row <- !is.na(x[, "pre_post_to_smd"]) &
    pre_post_to_smd_restricted != x[, "pre_post_to_smd"]
  if (verbose && any(.coerced_row)) {
    .coerced_cols <- c(
      "mean_change_exp", "mean_change_nexp", "mean_change_sd_exp",
      "mean_change_sd_nexp", "mean_change_se_exp", "mean_change_se_nexp",
      "mean_change_pval_exp", "mean_change_pval_nexp",
      "paired_t_exp", "paired_t_nexp", "paired_f_exp", "paired_f_nexp",
      "paired_t_pval_exp", "paired_t_pval_nexp",
      "paired_f_pval_exp", "paired_f_pval_nexp",
      # the t or F that compares the changes of the two groups carries no pre/post SDs either
      "student_t_change", "student_t_change_pval", "anova_f_change", "anova_f_change_pval", "etasq_change",
      # nor the difference of the mean changes, nor a d or g comparing the changes
      "md_change", "cohen_d_change", "hedges_g_change",
      # nor the z, U or p-value of a Mann-Whitney test of the changes
      "mann_whitney_z_change", "mann_whitney_u_change", "mann_whitney_pval_change"
    )
    # a within-group d or g reported by the study carries no pre/post SDs either
    .coerced_pd_cols <- intersect(c("paired_d_exp", "paired_d_nexp",
                                    "paired_g_exp", "paired_g_nexp"), colnames(x))
    .has_coerced_pd <- length(.coerced_pd_cols) > 0 &&
      any(!is.na(x[.coerced_row, .coerced_pd_cols, drop = FALSE]))
    .coerced_cols <- intersect(.coerced_cols, colnames(x))
    .has_coerced_data <- .has_coerced_pd || (length(.coerced_cols) > 0 &&
      any(!is.na(x[.coerced_row, .coerced_cols, drop = FALSE])))
    if (.has_coerced_data) {
      # Name the values actually coerced, not the scalar argument: a sheet may request
      # a different standardizer on every row.
      .coerced_lbl <- paste0("'", sort(unique(x[.coerced_row, "pre_post_to_smd"])), "'",
                             collapse = "/")
      message(
        "Note: pre_post_to_smd = ", .coerced_lbl, " requires separate pre/post SDs, ",
        "which mean-change and paired t/F data",
        if (.has_coerced_pd) ", and a within-group d or g reported by a study," else "",
        " do not carry.\n",
        "  Those rows use 'cooper' (morris_drm: the change SD, rescaled by sqrt(2(1 - r)) ",
        "onto the\n  raw-score metric) instead. Both standardizers are on the raw-score ",
        "scale, so the rows\n  remain combinable, but 'morris_drm' additionally assumes ",
        "equal pre/post SDs and depends\n  on r_pre_post. Supply pre/post SDs to use ",
        .coerced_lbl, " throughout."
      )
    }
  }

  es_means_change_sd <- with(x, es_from_mean_change_sd(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_sd_exp = mean_change_sd_exp,
    mean_change_nexp = mean_change_nexp, mean_change_sd_nexp = mean_change_sd_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mean_change = reverse_mean_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    pool_sd = pool_sd
  ))
  es_mean_change_se <- with(x, es_from_mean_change_se(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_se_exp = mean_change_se_exp,
    mean_change_nexp = mean_change_nexp, mean_change_se_nexp = mean_change_se_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mean_change = reverse_mean_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    pool_sd = pool_sd, n_sample = n_sample
  ))
  es_mean_change_ci <- with(x, es_from_mean_change_ci(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp,
    mean_change_ci_lo_exp = mean_change_ci_lo_exp, mean_change_ci_up_exp = mean_change_ci_up_exp,
    mean_change_nexp = mean_change_nexp,
    mean_change_ci_lo_nexp = mean_change_ci_lo_nexp, mean_change_ci_up_nexp = mean_change_ci_up_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mean_change = reverse_mean_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    pool_sd = pool_sd,
    # read by the input checks only (hD-02, see es_from_means_ci_pre_post() above)
    max_asymmetry = Inf,
    ci_level = ci_level
  ))
  # the two arms report different kinds of dispersion for their mean change: as for the
  # endpoint means above, group sizes included (cF-02)
  .mix_chg <- .mixed_dispersion(x, stems = c(chg = "mean_change"), arms = c("exp", "nexp"))
  if (any(.mix_chg$mixed)) {
    .es_mix_chg <- with(x, es_from_mean_change_sd(
      n_exp = .mix_chg$n$exp, n_nexp = .mix_chg$n$nexp,
      mean_change_exp = mean_change_exp, mean_change_sd_exp = .mix_chg$sd$chg_exp,
      mean_change_nexp = mean_change_nexp, mean_change_sd_nexp = .mix_chg$sd$chg_nexp,
      r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

      smd_to_cor = smd_to_cor, reverse_mean_change = reverse_mean_change,
      pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
      pool_sd = pool_sd
    ))
    es_mean_change_se <- .splice_route_rows(es_mean_change_se, .es_mix_chg,
                                            which(.mix_chg$kind %in% 2L))
    es_mean_change_ci <- .splice_route_rows(es_mean_change_ci, .es_mix_chg,
                                            which(.mix_chg$kind %in% 3L))
  }
  es_mean_change_pval <- with(x, es_from_mean_change_pval(
    n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_pval_exp = mean_change_pval_exp,
    mean_change_nexp = mean_change_nexp, mean_change_pval_nexp = mean_change_pval_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mean_change = reverse_mean_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    pool_sd = pool_sd
  ))

  # SINGLE-GROUP WITHIN-GROUP EFFECTS (experimental group only) --------------
  es_means_pp_sg <- with(x, es_from_means_sd_pre_post_single_group(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_sd_exp = mean_pre_sd_exp, mean_sd_exp = mean_sd_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd, smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_means_pre_post = reverse_means_pre_post
  ))

  es_means_se_pp_sg <- with(x, es_from_means_se_pre_post_single_group(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_se_exp = mean_pre_se_exp, mean_se_exp = mean_se_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd, smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_means_pre_post = reverse_means_pre_post
  ))

  es_means_ci_pp_sg <- with(x, es_from_means_ci_pre_post_single_group(
    mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
    mean_pre_ci_lo_exp = mean_pre_ci_lo_exp, mean_pre_ci_up_exp = mean_pre_ci_up_exp,
    mean_ci_lo_exp = mean_ci_lo_exp, mean_ci_up_exp = mean_ci_up_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd, smd_var = smd_var, smd_to_cor = smd_to_cor,
    # read by the input checks only (hD-02, see es_from_means_ci_pre_post() above)
    max_asymmetry = Inf,
    reverse_means_pre_post = reverse_means_pre_post,
    ci_level = ci_level
  ))
  # the two time points of the group report different kinds of dispersion: see the
  # two-group routes above (one group: its size as entered, cF-02)
  .mix_sg <- .pre_post_mixed_dispersion(x, arms = "exp")
  if (any(.mix_sg$mixed)) {
    .es_mix_sg <- with(x, es_from_means_sd_pre_post_single_group(
      mean_pre_exp = mean_pre_exp, mean_exp = mean_exp,
      mean_pre_sd_exp = .mix_sg$sd$pre_exp, mean_sd_exp = .mix_sg$sd$post_exp,
      n_exp = .mix_sg$n$exp, r_pre_post_exp = r_pre_post_exp,
      pre_post_to_smd = pre_post_to_smd, smd_var = smd_var, smd_to_cor = smd_to_cor,
      reverse_means_pre_post = reverse_means_pre_post
    ))
    es_means_se_pp_sg <- .splice_route_rows(es_means_se_pp_sg, .es_mix_sg,
                                            which(.mix_sg$kind %in% 2L))
    es_means_ci_pp_sg <- .splice_route_rows(es_means_ci_pp_sg, .es_mix_sg,
                                            which(.mix_sg$kind %in% 3L))
  }

  es_mean_change_sg <- with(x, es_from_mean_change_sd_single_group(
    mean_change_exp = mean_change_exp, mean_change_sd_exp = mean_change_sd_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    reverse_mean_change = reverse_mean_change
  ))

  es_mean_change_se_sg <- with(x, es_from_mean_change_se_single_group(
    mean_change_exp = mean_change_exp, mean_change_se_exp = mean_change_se_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    reverse_mean_change = reverse_mean_change
  ))

  es_mean_change_ci_sg <- with(x, es_from_mean_change_ci_single_group(
    mean_change_exp = mean_change_exp,
    mean_change_ci_lo_exp = mean_change_ci_lo_exp, mean_change_ci_up_exp = mean_change_ci_up_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    # read by the input checks only (hD-02, see es_from_means_ci_pre_post() above)
    smd_to_cor = smd_to_cor, max_asymmetry = Inf,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    reverse_mean_change = reverse_mean_change,
    ci_level = ci_level
  ))

  es_mean_change_pval_sg <- with(x, es_from_mean_change_pval_single_group(
    mean_change_exp = mean_change_exp, mean_change_pval_exp = mean_change_pval_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    smd_to_cor = smd_to_cor,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    reverse_mean_change = reverse_mean_change
  ))

  es_paired_t_sg <- with(x, es_from_paired_t_single_group(
    paired_t_exp = paired_t_exp,
    n_exp = n_exp, r_pre_post_exp = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_paired_t = reverse_paired_t
  ))

  # A within-group d or g that the study reports as such, read as the paired t that gives
  # it (R/es_from_PAIRED_D.R). paired_d_type says how the value was standardized and has
  # no default: a row without it gets no estimate from these routes.
  es_paired_d_sg <- with(x, es_from_paired_d_single_group(
    paired_d_exp = paired_d_exp, n_exp = n_exp, paired_d_type = paired_d_type,
    r_pre_post_exp = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_paired_d = reverse_paired_d
  ))
  es_paired_g_sg <- with(x, es_from_paired_g_single_group(
    paired_g_exp = paired_g_exp, n_exp = n_exp, paired_d_type = paired_d_type,
    r_pre_post_exp = r_pre_post_exp,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_paired_g = reverse_paired_g
  ))

  # SINGLE-GROUP PROPORTIONS --------------
  es_prop_sg <- with(x, es_from_prop_single_group(
    prop = prop,
    n_sample = n_sample,
    prop_to_es = prop_to_es,
    reverse_prop = reverse_prop
  ))

  # A person-time row's n_cases (derived from the arm event counts) counts EVENTS, which
  # recurrent events let exceed n_sample: the route then warned that it had set to NA
  # columns the user never entered, under every measure (audit 2026-10-07). Such rows
  # are not single-group proportions.
  .pt_row <- rep(FALSE, nrow(x))
  for (.tc in intersect(c("time_exp", "time_nexp"), colnames(x))) .pt_row <- .pt_row | !is.na(x[[.tc]])
  es_prop_counts_sg <- with(x, es_from_prop_single_group_counts(
    n_cases = ifelse(.pt_row, NA_real_, n_cases),
    n_sample = n_sample,
    prop_to_es = prop_to_es,
    reverse_prop = reverse_prop
  ))

  # CRONBACH'S ALPHA -----------------------------------------
  es_omega_sg <- with(x, es_from_omega(
    omega = omega, omega_se = omega_se,
    omega_ci_lo = omega_ci_lo, omega_ci_up = omega_ci_up,
    n_sample = n_sample, n_items = n_items,
    omega_type = omega_type, omega_estimator = omega_estimator,
    omega_to_es = omega_to_es, omega_se_source = omega_se_source,
    omega_matrix = omega_matrix,
    ci_level = ci_level
  ))
  es_alpha_sg <- with(x, es_from_cronbach_alpha(
    cronbach_alpha = cronbach_alpha, n_sample = n_sample,
    n_items = n_items,
    cronbach_alpha_se = cronbach_alpha_se,
    cronbach_alpha_ci_lo = cronbach_alpha_ci_lo,
    cronbach_alpha_ci_up = cronbach_alpha_ci_up,
    alpha_to_es = alpha_to_es, alpha_se_source = alpha_se_source,
    ci_level = ci_level
  ))

  # SEM (measure = "sem") -------------------------------------
  # Six routes, in the order of the auto hierarchy below: a reported SEM, a reported
  # SDC/MDC converted back to its SEM, the SD of test-retest differences (or the
  # Bland-Altman limits), then SD x sqrt(1 - reliability) from an ICC, alpha or omega.
  # The last two are internal-consistency SEMs (C11 notes them; E9 flags a pool that
  # mixes them with test-retest ones).
  es_sem_rep <- with(x, es_from_sem(
    sem = sem, sem_se = sem_se, sem_ci_lo = sem_ci_lo, sem_ci_up = sem_ci_up,
    n_sample = n_sample, n_measurements = n_measurements, n_items = n_items,
    sem_basis = sem_basis, sem_to_es = sem_to_es, sem_df = sem_df,
    ci_level = ci_level
  ))
  es_sdc_rep <- with(x, es_from_sdc(
    sdc = sdc, sdc_level = sdc_level, sdc_ci_lo = sdc_ci_lo, sdc_ci_up = sdc_ci_up,
    n_sample = n_sample, n_measurements = n_measurements, n_items = n_items,
    sem_basis = sem_basis, sem_to_es = sem_to_es, sem_df = sem_df,
    ci_level = ci_level
  ))
  es_sem_sd_diff <- with(x, es_from_sd_diff(
    sd_diff = sd_diff, loa_lo = loa_lo, loa_up = loa_up, n_sample = n_sample,
    sem_to_es = sem_to_es
  ))
  # retest_mean_diff turns SD x sqrt(1 - ICC_agreement) into the agreement SEM at k = 2
  es_sem_sd_icc <- with(x, es_from_sd_reliability(
    scale_sd = scale_sd, reliability = icc, n_sample = n_sample, k = n_measurements,
    reliability_type = "icc", icc_type = icc_type, retest_mean_diff = retest_mean_diff,
    sem_to_es = sem_to_es, sem_df = sem_df
  ))
  # the estimand columns ride along so that a latent-response (ordinal, polychoric) alpha
  # or omega, omega_h or omega_HS gives no SEM (V59 names the rows)
  es_sem_sd_alpha <- with(x, es_from_sd_reliability(
    scale_sd = scale_sd, reliability = cronbach_alpha, n_sample = n_sample, k = n_items,
    reliability_type = "alpha", alpha_type = alpha_type, sem_to_es = sem_to_es,
    sem_df = sem_df
  ))
  es_sem_sd_omega <- with(x, es_from_sd_reliability(
    scale_sd = scale_sd, reliability = omega, n_sample = n_sample, k = n_items,
    reliability_type = "omega", omega_matrix = omega_matrix, omega_type = omega_type,
    sem_to_es = sem_to_es, sem_df = sem_df
  ))

  # ICC -------------------------------------------------------
  es_icc_sg <- with(x, es_from_icc(
    icc = icc, n_sample = n_sample,
    n_measurements = n_measurements, icc_type = icc_type,
    icc_se = icc_se, icc_ci_lo = icc_ci_lo, icc_ci_up = icc_ci_up,
    icc_to_es = icc_to_es, agreement_se = icc_agreement_se,
    ci_level = ci_level
  ))

  es_paired_t <- with(x, es_from_paired_t(
    paired_t_exp = paired_t_exp, paired_t_nexp = paired_t_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_paired_t = reverse_paired_t,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))

  es_paired_t_pval <- with(x, es_from_paired_t_pval(
    paired_t_pval_exp = paired_t_pval_exp,
    paired_t_pval_nexp = paired_t_pval_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_paired_t_pval = reverse_paired_t_pval,
    reverse_paired_t_pval_exp = reverse_paired_t_pval_exp,
    reverse_paired_t_pval_nexp = reverse_paired_t_pval_nexp,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))

  es_paired_f <- with(x, es_from_paired_f(paired_f_exp, paired_f_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_paired_f = reverse_paired_f,
    reverse_paired_f_exp = reverse_paired_f_exp,
    reverse_paired_f_nexp = reverse_paired_f_nexp,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))

  es_paired_f_pval <- with(x, es_from_paired_f_pval(
    paired_f_pval_exp = paired_f_pval_exp,
    paired_f_pval_nexp = paired_f_pval_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_paired_f_pval = reverse_paired_f_pval,
    reverse_paired_f_pval_exp = reverse_paired_f_pval_exp,
    reverse_paired_f_pval_nexp = reverse_paired_f_pval_nexp,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))

  # the within-group d or g of each of two groups, as reported by the study
  es_paired_d <- with(x, es_from_paired_d(
    paired_d_exp = paired_d_exp, paired_d_nexp = paired_d_nexp,
    n_exp = n_exp, n_nexp = n_nexp, paired_d_type = paired_d_type,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_paired_d = reverse_paired_d,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_paired_g <- with(x, es_from_paired_g(
    paired_g_exp = paired_g_exp, paired_g_nexp = paired_g_nexp,
    n_exp = n_exp, n_nexp = n_nexp, paired_d_type = paired_d_type,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_paired_g = reverse_paired_g,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  # The Student's t that compares the changes of the two groups, the F of the group by time
  # interaction of a mixed ANOVA (its square) and their p-values (R/es_from_CHANGE_T.R). They
  # carry one SD of the change pooled over the two groups, so they take no pool_sd: the
  # estimate is the pooled one whatever the argument (a note of summary() says so). The two
  # mean changes, when the row gives them, set the direction and give the mean difference.
  es_student_t_change <- with(x, es_from_student_t_change(
    student_t_change = student_t_change, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_student_t_change = reverse_student_t_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_anova_f_change <- with(x, es_from_anova_f_change(
    anova_f_change = anova_f_change, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_anova_f_change = reverse_anova_f_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_student_t_change_pval <- with(x, es_from_student_t_change_pval(
    student_t_change_pval = student_t_change_pval, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_student_t_change_pval = reverse_student_t_change_pval,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_anova_f_change_pval <- with(x, es_from_anova_f_change_pval(
    anova_f_change_pval = anova_f_change_pval, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_anova_f_change_pval = reverse_anova_f_change_pval,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_etasq_change <- with(x, es_from_etasq_change(
    etasq_change = etasq_change, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_etasq_change = reverse_etasq_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  # The difference of the mean changes of the two groups with its standard error, its 95% CI or
  # its p-value, and a d or g that compares their changes (R/es_from_CHANGE_D.R). Each is written
  # as the t of the changes it implies and read as es_from_student_t_change() reads that t, with
  # one SD of the change pooled over the two groups (no pool_sd). The md of the md_change routes
  # is that of the md routes called on md_change. No n_sample: the two group sizes are needed, as
  # for the t of the changes (the md and its standard error excepted).
  es_md_change_se <- with(x, es_from_md_change_se(
    md_change = md_change, md_change_se = md_change_se, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_md_change = reverse_md_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_md_change_ci <- with(x, es_from_md_change_ci(
    md_change = md_change, md_change_ci_lo = md_change_ci_lo, md_change_ci_up = md_change_ci_up,
    n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_md_change = reverse_md_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var,
    ci_level = ci_level
  ))
  es_md_change_pval <- with(x, es_from_md_change_pval(
    md_change = md_change, md_change_pval = md_change_pval, n_exp = n_exp, n_nexp = n_nexp,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_md_change = reverse_md_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_cohen_d_change <- with(x, es_from_cohen_d_change(
    cohen_d_change = cohen_d_change, n_exp = n_exp, n_nexp = n_nexp,
    cohen_d_change_type = cohen_d_change_type,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_cohen_d_change = reverse_cohen_d_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_hedges_g_change <- with(x, es_from_hedges_g_change(
    hedges_g_change = hedges_g_change, n_exp = n_exp, n_nexp = n_nexp,
    cohen_d_change_type = cohen_d_change_type,
    mean_change_exp = mean_change_exp, mean_change_nexp = mean_change_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_hedges_g_change = reverse_hedges_g_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  # The z, U and p-value of a Mann-Whitney test of two groups, and the z of such a test on the
  # changes of the two groups (R/es_from_MANN_WHITNEY.R). Their sign comes from the reverse_*
  # column alone. The z of the changes goes through es_from_student_t_change(), so it takes the
  # standardizer of the change routes.
  es_mann_whitney_z <- with(x, es_from_mann_whitney_z(
    mann_whitney_z = mann_whitney_z, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var,
    reverse_mann_whitney_z = reverse_mann_whitney_z
  ))
  es_mann_whitney_u <- with(x, es_from_mann_whitney_u(
    mann_whitney_u = mann_whitney_u, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var,
    reverse_mann_whitney_u = reverse_mann_whitney_u
  ))
  es_mann_whitney_pval <- with(x, es_from_mann_whitney_pval(
    mann_whitney_pval = mann_whitney_pval, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var,
    reverse_mann_whitney_pval = reverse_mann_whitney_pval,
    mann_whitney_pval_exact = mann_whitney_pval_exact
  ))
  es_mann_whitney_z_change <- with(x, es_from_mann_whitney_z_change(
    mann_whitney_z_change = mann_whitney_z_change, n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mann_whitney_z_change = reverse_mann_whitney_z_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  # and the U and the p-value of a Mann-Whitney test of the changes (2026-12-01)
  es_mann_whitney_u_change <- with(x, es_from_mann_whitney_u_change(
    mann_whitney_u_change = mann_whitney_u_change, n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mann_whitney_u_change = reverse_mann_whitney_u_change,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  es_mann_whitney_pval_change <- with(x, es_from_mann_whitney_pval_change(
    mann_whitney_pval_change = mann_whitney_pval_change, n_exp = n_exp, n_nexp = n_nexp,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,

    smd_to_cor = smd_to_cor, reverse_mann_whitney_pval_change = reverse_mann_whitney_pval_change,
    mann_whitney_pval_change_exact = mann_whitney_pval_change_exact,
    pre_post_to_smd = pre_post_to_smd_restricted, smd_var = smd_var
  ))
  # ANOVA, Student t-test  ----------------------------------------------
  es_t_student <- with(x, es_from_student_t(
    student_t = student_t, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_student_t = reverse_student_t
  ))
  es_t_student_pval <- with(x, es_from_student_t_pval(
    student_t_pval = student_t_pval, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_student_t_pval = reverse_student_t_pval
  ))
  es_anova_f <- with(x, es_from_anova_f(
    anova_f = anova_f, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_anova_f = reverse_anova_f
  ))
  es_anova_f_pval <- with(x, es_from_anova_pval(
    anova_f_pval = anova_f_pval, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_anova_f_pval = reverse_anova_f_pval
  ))
  es_etasq <- with(x, es_from_etasq(
    etasq = etasq, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_etasq = reverse_etasq
  ))
  # etasq_adj gets its own reverse column, like the other adjusted routes
  # (reverse_ancova_means / reverse_ancova_md). It is independent of reverse_etasq and,
  # like every other reverse_* column, defaults to FALSE when absent or NA.
  es_etasq_adj <- with(x, es_from_etasq_adj(
    etasq_adj = etasq_adj, n_exp = n_exp, n_nexp = n_nexp, n_cov_ancova = n_cov_ancova,
    cov_outcome_r = cov_outcome_r, smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_etasq = reverse_etasq_adj
  ))

  # MD   ----------------------------------------------
  es_md_sd <- with(x, es_from_md_sd(
    md = md, md_sd = md_sd, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md
  ))
  es_md_se <- with(x, es_from_md_se(
    md = md, md_se = md_se, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md, n_sample = n_sample
  ))
  es_md_ci <- with(x, es_from_md_ci(
    md = md, md_ci_lo = md_ci_lo, md_ci_up = md_ci_up, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md,
    max_asymmetry = max_asymmetry,
    ci_level = ci_level
  ))
  es_md_pval <- with(x, es_from_md_pval(
    md = md, md_pval = md_pval, n_exp = n_exp, n_nexp = n_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, reverse_md = reverse_md
  ))

  # RANGE/QUARTILES  ----------------------------------------------
  # med_to_mean: the estimator of the recreated means (maintainer's decision Q1)
  es_med_quarts <- with(x, es_from_med_quarts(
    q1_exp = q1_exp, med_exp = med_exp, q3_exp = q3_exp, n_exp = n_exp,
    q1_nexp = q1_nexp, med_nexp = med_nexp, q3_nexp = q3_nexp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_med = reverse_med,
    med_to_mean = med_to_mean
  ))
  es_med_min_max <- with(x, es_from_med_min_max(
    min_exp = min_exp, med_exp = med_exp, max_exp = max_exp, n_exp = n_exp,
    min_nexp = min_nexp, med_nexp = med_nexp, max_nexp = max_nexp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_med = reverse_med,
    med_to_mean = med_to_mean
  ))
  es_med_min_max_quarts <- with(x, es_from_med_min_max_quarts(
    min_exp = min_exp, q1_exp = q1_exp, med_exp = med_exp, q3_exp = q3_exp, max_exp = max_exp, n_exp = n_exp,
    min_nexp = min_nexp, q1_nexp = q1_nexp, med_nexp = med_nexp, q3_nexp = q3_nexp, max_nexp = max_nexp,
    n_nexp = n_nexp, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_med = reverse_med,
    med_to_mean = med_to_mean
  ))

  # ANCOVA MEANS ------------------------------------------------------------------
  es_ancova_means_sd <- with(x, es_from_ancova_means_sd(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_sd_exp = ancova_mean_sd_exp, ancova_mean_sd_nexp = ancova_mean_sd_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_means = reverse_ancova_means
  ))
  es_ancova_means_se <- with(x, es_from_ancova_means_se(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_se_exp = ancova_mean_se_exp, ancova_mean_se_nexp = ancova_mean_se_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_means = reverse_ancova_means,
    n_sample = n_sample
  ))
  es_ancova_means_ci <- with(x, es_from_ancova_means_ci(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_ci_lo_exp = ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp = ancova_mean_ci_up_exp,
    ancova_mean_ci_lo_nexp = ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp = ancova_mean_ci_up_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_means = reverse_ancova_means,
    ci_level = ci_level
  ))
  # the adjusted means at baseline and at the end: the difference in change. The unadjusted SD of the
  # baseline scores is read as the slope reads it (.baseline_sd()), outside of with(x, ...), where a
  # column named "x" would be read in place of the data
  .base_sd_exp <- .baseline_sd(x, "exp")
  .base_sd_nexp <- .baseline_sd(x, "nexp")
  es_ancova_means_se_pre_post <- with(x, es_from_ancova_means_se_pre_post(
    ancova_mean_pre_exp = ancova_mean_pre_exp, ancova_mean_exp = ancova_mean_exp,
    ancova_mean_pre_nexp = ancova_mean_pre_nexp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_pre_se_exp = ancova_mean_pre_se_exp, ancova_mean_se_exp = ancova_mean_se_exp,
    ancova_mean_pre_se_nexp = ancova_mean_pre_se_nexp, ancova_mean_se_nexp = ancova_mean_se_nexp,
    n_exp = n_exp, n_nexp = n_nexp, cov_outcome_r = cov_outcome_r,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    mean_pre_sd_exp = .base_sd_exp, mean_pre_sd_nexp = .base_sd_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse_ancova_means = reverse_ancova_means
  ))
  es_ancova_means_ci_pre_post <- with(x, es_from_ancova_means_ci_pre_post(
    ancova_mean_pre_exp = ancova_mean_pre_exp, ancova_mean_exp = ancova_mean_exp,
    ancova_mean_pre_nexp = ancova_mean_pre_nexp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_pre_ci_lo_exp = ancova_mean_pre_ci_lo_exp, ancova_mean_pre_ci_up_exp = ancova_mean_pre_ci_up_exp,
    ancova_mean_ci_lo_exp = ancova_mean_ci_lo_exp, ancova_mean_ci_up_exp = ancova_mean_ci_up_exp,
    ancova_mean_pre_ci_lo_nexp = ancova_mean_pre_ci_lo_nexp, ancova_mean_pre_ci_up_nexp = ancova_mean_pre_ci_up_nexp,
    ancova_mean_ci_lo_nexp = ancova_mean_ci_lo_nexp, ancova_mean_ci_up_nexp = ancova_mean_ci_up_nexp,
    n_cov_ancova = n_cov_ancova, ci_level = ci_level,
    n_exp = n_exp, n_nexp = n_nexp, cov_outcome_r = cov_outcome_r,
    r_pre_post_exp = r_pre_post_exp, r_pre_post_nexp = r_pre_post_nexp,
    mean_pre_sd_exp = .base_sd_exp, mean_pre_sd_nexp = .base_sd_nexp,
    smd_to_cor = smd_to_cor, smd_var = smd_var, pre_post_to_smd = pre_post_to_smd,
    reverse_ancova_means = reverse_ancova_means
  ))
  es_ancova_means_sd_pooled_adj <- with(x, es_from_ancova_means_sd_pooled_adj(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    ancova_mean_sd_pooled = ancova_mean_sd_pooled,
    n_exp = n_exp, n_nexp = n_nexp, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_means = reverse_ancova_means
  ))
  es_ancova_means_sd_pooled <- with(x, es_from_ancova_means_sd_pooled_crude(
    ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
    mean_sd_pooled = mean_sd_pooled, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_means = reverse_ancova_means
  ))
  # plot
  es_plot_ancova_means <- with(x, es_from_plot_ancova_means(
    n_exp = n_exp, n_nexp = n_nexp,
    plot_ancova_mean_exp = plot_ancova_mean_exp, plot_ancova_mean_nexp = plot_ancova_mean_nexp,
    plot_ancova_mean_sd_lo_exp = plot_ancova_mean_sd_lo_exp, plot_ancova_mean_sd_lo_nexp = plot_ancova_mean_sd_lo_nexp,
    plot_ancova_mean_sd_up_exp = plot_ancova_mean_sd_up_exp, plot_ancova_mean_sd_up_nexp = plot_ancova_mean_sd_up_nexp,
    plot_ancova_mean_se_lo_exp = plot_ancova_mean_se_lo_exp, plot_ancova_mean_se_lo_nexp = plot_ancova_mean_se_lo_nexp,
    plot_ancova_mean_se_up_exp = plot_ancova_mean_se_up_exp, plot_ancova_mean_se_up_nexp = plot_ancova_mean_se_up_nexp,
    plot_ancova_mean_ci_lo_exp = plot_ancova_mean_ci_lo_exp, plot_ancova_mean_ci_lo_nexp = plot_ancova_mean_ci_lo_nexp,
    plot_ancova_mean_ci_up_exp = plot_ancova_mean_ci_up_exp, plot_ancova_mean_ci_up_nexp = plot_ancova_mean_ci_up_nexp,
    cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_plot_ancova_means = reverse_plot_ancova_means,
    n_sample = n_sample,
    ci_level = ci_level
  ))
  # ANCOVA MD ------------------------------------------------------------------
  es_ancova_md_sd <- with(x, es_from_ancova_md_sd(ancova_md = ancova_md, ancova_md_sd = ancova_md_sd,
         cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
         n_exp = n_exp, n_nexp = n_nexp,
         smd_var = smd_var, smd_to_cor = smd_to_cor,
         reverse_ancova_md = reverse_ancova_md))
  es_ancova_md_se <- with(x, es_from_ancova_md_se(ancova_md = ancova_md, ancova_md_se = ancova_md_se,
         cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
         n_exp = n_exp, n_nexp = n_nexp,
         smd_var = smd_var, smd_to_cor = smd_to_cor,
         reverse_ancova_md = reverse_ancova_md, n_sample = n_sample))
  es_ancova_md_ci <- with(x, es_from_ancova_md_ci(ancova_md = ancova_md,
         ancova_md_ci_lo = ancova_md_ci_lo, ancova_md_ci_up = ancova_md_ci_up,
         cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
         n_exp = n_exp, n_nexp = n_nexp,
         smd_var = smd_var, smd_to_cor = smd_to_cor,
         reverse_ancova_md = reverse_ancova_md, ci_level = ci_level))
  es_ancova_md_pval <- with(x, es_from_ancova_md_pval(
        ancova_md = ancova_md,
        ancova_md_pval = ancova_md_pval,
        cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
        n_exp = n_exp, n_nexp = n_nexp,
        smd_var = smd_var, smd_to_cor = smd_to_cor,
        reverse_ancova_md = reverse_ancova_md))
  # ANCOVA MD OR MEANS, UNADJUSTED SD(S) OF THE OUTCOME ---------------------------
  es_ancova_md_sd_pooled <- with(x, es_from_ancova_md_sd_pooled_crude(
        ancova_md = ancova_md, mean_sd_pooled = mean_sd_pooled,
        cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
        n_exp = n_exp, n_nexp = n_nexp,
        smd_var = smd_var, smd_to_cor = smd_to_cor,
        reverse_ancova_md = reverse_ancova_md))
  es_ancova_means_sd_crude <- with(x, es_from_ancova_means_sd_crude(
        ancova_mean_exp = ancova_mean_exp, ancova_mean_nexp = ancova_mean_nexp,
        mean_sd_exp = mean_sd_exp, mean_sd_nexp = mean_sd_nexp,
        cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
        n_exp = n_exp, n_nexp = n_nexp,
        smd_var = smd_var, smd_to_cor = smd_to_cor,
        reverse_ancova_means = reverse_ancova_means))
  es_ancova_md_sd_crude <- with(x, es_from_ancova_md_sd_crude(
        ancova_md = ancova_md, mean_sd_exp = mean_sd_exp, mean_sd_nexp = mean_sd_nexp,
        cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
        n_exp = n_exp, n_nexp = n_nexp,
        smd_var = smd_var, smd_to_cor = smd_to_cor,
        reverse_ancova_md = reverse_ancova_md))
  # ANCOVA F, T, P ------------------------------------------------------------------
  es_ancova_t <- with(x, es_from_ancova_t(
    ancova_t = ancova_t, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_t = reverse_ancova_t
  ))
  es_ancova_f <- with(x, es_from_ancova_f(
    ancova_f = ancova_f, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_f = reverse_ancova_f
  ))
  es_ancova_t_pval <- with(x, es_from_ancova_t_pval(
    ancova_t_pval = ancova_t_pval, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_t_pval = reverse_ancova_t_pval
  ))
  es_ancova_f_pval <- with(x, es_from_ancova_f_pval(
    ancova_f_pval = ancova_f_pval, cov_outcome_r = cov_outcome_r, n_cov_ancova = n_cov_ancova,
    n_exp = n_exp, n_nexp = n_nexp, smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_ancova_f_pval = reverse_ancova_f_pval
  ))

  # CHI-SQ + PHI --------------------------------------------------------
  # yates_chisq column overrides the argument
  yates_chisq_vec <- x$yates_chisq
  # yates_chisq was checked at the top of the function (a single TRUE or FALSE)
  yates_chisq_vec[is.na(yates_chisq_vec)] <- yates_chisq

  # The five sizes of the 2x2 table, which the three routes complete into its four margins with
  # the rule of the OR and RR routes (.complete_margins(), interface I-1 of the broad audit of
  # 59f8bb0, hF-01): n_nexp and n_controls were not passed, so a table written by n_nexp,
  # n_controls and n_sample gave no table at all, and n_sample was read as its total beside two
  # arms that say otherwise.
  es_chisq <- with(x, es_from_chisq(
    chisq = chisq, n_sample = n_sample,
    n_cases = n_cases, n_exp = n_exp,
    yates_chisq = yates_chisq_vec,
    reverse_chisq = reverse_chisq,
    n_nexp = n_nexp, n_controls = n_controls
  ))

  es_chisq_pval <- with(x, es_from_chisq_pval(
    chisq_pval = chisq_pval,
    n_cases = n_cases, n_exp = n_exp,
    yates_chisq = yates_chisq_vec,
    n_sample = n_sample, reverse_chisq_pval = reverse_chisq_pval,
    n_nexp = n_nexp, n_controls = n_controls
  ))

  es_phi <- with(x, es_from_phi(
    phi = phi, n_sample = n_sample,
    n_cases = n_cases, n_exp = n_exp,
    reverse_phi = reverse_phi,
    n_nexp = n_nexp, n_controls = n_controls
  ))

  # COR-PB   --------------------------------------------------------
  es_r_point_bis <- with(x, es_from_pt_bis_r(
    pt_bis_r = pt_bis_r, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_pt_bis_r = reverse_pt_bis_r
  ))

  es_r_point_bis_pval <- with(x, es_from_pt_bis_r_pval(
    pt_bis_r_pval = pt_bis_r_pval,
    n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor,
    reverse_pt_bis_r_pval = reverse_pt_bis_r_pval
  ))

  # 2x2, PROP --------------------------------------------------------
  es_2x2 <- with(x, es_from_2x2(
    n_cases_exp = n_cases_exp, n_cases_nexp = n_cases_nexp,
    n_controls_exp = n_controls_exp, n_controls_nexp = n_controls_nexp,
    # table_2x2_to_cor = table_2x2_to_cor,
    reverse_2x2 = reverse_2x2
  ))
  # On a row whose two group sizes .check_data() drew from the four cells, this route reads
  # the table of es_from_2x2() a second time: it counted as a second method, summary() showed
  # "overlap: 100%, max dev: 0" for one table entered once, and the cross-method checks read a
  # spurious pair (broad audit of 59f8bb0, hF-06). Suppressed there, as the OR-alone route is
  # beside a reported SE or CI, unless the user names it in `hierarchy`. A row with one group
  # size entered keeps the route, which reads that size against the cells.
  .sum_route_requested <- "2x2_sum" %in% trimws(strsplit(hierarchy, ">", fixed = TRUE)[[1]])
  .sum_duplicate <- .arms_from_cells & !.sum_route_requested
  es_2x2_sum <- with(x, es_from_2x2_sum(
    n_cases_exp = n_cases_exp, n_cases_nexp = n_cases_nexp,
    n_exp = ifelse(.sum_duplicate, NA_real_, n_exp),
    n_nexp = ifelse(.sum_duplicate, NA_real_, n_nexp),
    # table_2x2_to_cor = table_2x2_to_cor,
    reverse_2x2 = reverse_2x2
  ))
  es_prop <- with(x, es_from_2x2_prop(
    prop_cases_exp = prop_cases_exp, prop_cases_nexp = prop_cases_nexp, n_exp = n_exp, n_nexp = n_nexp,
    # table_2x2_to_cor = table_2x2_to_cor,
    reverse_prop = reverse_prop
  ))
  # The ordered categories, grouped into improved and not improved. The group sizes are the sums of
  # the categories; a size drawn from the four cells of a 2x2 table is not one the user entered.
  .ordinal <- .ordinal_read(
    x, entered = .ord_entered,
    sizes = data.frame(n_exp = ifelse(.dsz$n_exp %in% "cells", NA_real_, x$n_exp),
                       n_nexp = ifelse(.dsz$n_nexp %in% "cells", NA_real_, x$n_nexp)),
    informational = enable_info)
  es_ordinal_counts <- .ordinal_effects(
    improved_exp = .ordinal$improved_exp, n_exp = .ordinal$n_exp,
    improved_nexp = .ordinal$improved_nexp, n_nexp = .ordinal$n_nexp,
    reverse_ordinal = x$reverse_ordinal)

  # The difference between the two groups in slope (R/es_from_SLOPE.R). It is standardized by the
  # baseline SD: the SD entered, else that of the SE or of the CI of the baseline mean
  es_slope_md_se <- with(x, es_from_slope_md_se(
    slope_md = slope_md, slope_md_se = slope_md_se,
    slope_duration = slope_duration, mean_pre_sd_exp = .base_sd_exp, mean_pre_sd_nexp = .base_sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, reverse_slope_md = reverse_slope_md
  ))
  es_slope_md_ci <- with(x, es_from_slope_md_ci(
    slope_md = slope_md, slope_md_ci_lo = slope_md_ci_lo, slope_md_ci_up = slope_md_ci_up, ci_level = ci_level,
    slope_duration = slope_duration, mean_pre_sd_exp = .base_sd_exp, mean_pre_sd_nexp = .base_sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, reverse_slope_md = reverse_slope_md
  ))
  es_slope_md_t <- with(x, es_from_slope_md_t(
    slope_md = slope_md, slope_md_t = slope_md_t,
    slope_duration = slope_duration, mean_pre_sd_exp = .base_sd_exp, mean_pre_sd_nexp = .base_sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, reverse_slope_md = reverse_slope_md
  ))
  es_slope_md_pval <- with(x, es_from_slope_md_pval(
    slope_md = slope_md, slope_md_pval = slope_md_pval,
    slope_duration = slope_duration, mean_pre_sd_exp = .base_sd_exp, mean_pre_sd_nexp = .base_sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp, smd_to_cor = smd_to_cor, reverse_slope_md = reverse_slope_md
  ))

  # RR --------------------------------------------------------
  # n_sample completes the margins of the table behind the risk ratio by the rule of the OR
  # routes (.complete_margins(), I-1): the three routes took it since QJ7, convert_df() did not
  # pass it, so a row the direct call converts lost its OR (broad audit of 59f8bb0, hM-01)
  es_rr_se <- with(x, es_from_rr_se(
    rr = rr, logrr = logrr, logrr_se = logrr_se,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls,
    rr_to_or = rr_to_or, reverse_rr = reverse_rr, n_sample = n_sample
  ))
  es_rr_ci <- with(x, es_from_rr_ci(
    rr = rr, logrr = logrr,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    rr_ci_lo = rr_ci_lo, logrr_ci_lo = logrr_ci_lo, rr_ci_up = rr_ci_up, logrr_ci_up = logrr_ci_up, n_cases = n_cases, n_controls = n_controls,
    rr_to_or = rr_to_or, reverse_rr = reverse_rr,
    max_asymmetry = max_asymmetry, n_sample = n_sample,
    ci_level = ci_level
  ))
  es_rr_pval <- with(x, es_from_rr_pval(
    rr = rr, logrr = logrr, rr_pval = rr_pval,
    baseline_risk = baseline_risk, n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls,
    rr_to_or = rr_to_or, reverse_rr = reverse_rr, n_sample = n_sample
  ))

  # RD (risk difference) --------------------------------------------------------
  es_rd_se <- with(x, es_from_rd_se(
    rd = rd, rd_se = rd_se,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    reverse_rd = reverse_rd
  ))
  es_rd_ci <- with(x, es_from_rd_ci(
    rd = rd,
    rd_ci_lo = rd_ci_lo, rd_ci_up = rd_ci_up,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    reverse_rd = reverse_rd,
    ci_level = ci_level
  ))
  es_rd_pval <- with(x, es_from_rd_pval(
    rd = rd, rd_pval = rd_pval,
    baseline_risk = baseline_risk,
    n_exp = n_exp, n_nexp = n_nexp,
    n_cases = n_cases, n_controls = n_controls, n_sample = n_sample,
    reverse_rd = reverse_rd
  ))

  # regression
  es_std_beta <- with(x, es_from_beta_std(
    beta_std = beta_std, sd_dv = sd_dv, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_beta_std = reverse_beta_std
  ))
  es_unstd_beta <- with(x, es_from_beta_unstd(
    beta_unstd = beta_unstd, sd_dv = sd_dv, n_exp = n_exp, n_nexp = n_nexp,
    smd_var = smd_var, smd_to_cor = smd_to_cor, reverse_beta_unstd = reverse_beta_unstd
  ))

  # regression t-statistic (partial correlation)
  es_linreg_t <- with(x, es_from_linreg_t(
    linreg_t = linreg_t, n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_t = reverse_linreg_t
  ))

  # regression coefficient (partial correlation)
  es_linreg_b_se <- with(x, es_from_linreg_b_se(
    linreg_b = linreg_b, linreg_b_se = linreg_b_se,
    n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_b = reverse_linreg_b
  ))
  es_linreg_b_ci <- with(x, es_from_linreg_b_ci(
    linreg_b = linreg_b, linreg_b_ci_lo = linreg_b_ci_lo, linreg_b_ci_up = linreg_b_ci_up,
    n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_b = reverse_linreg_b,
    ci_level = ci_level
  ))
  es_linreg_b_pval <- with(x, es_from_linreg_b_pval(
    linreg_b = linreg_b, linreg_b_pval = linreg_b_pval,
    n_sample = n_sample, n_covariates = n_covariates,
    sd_iv = sd_iv, unit_increase_iv = unit_increase_iv, unit_type = unit_type,
    n_exp = n_exp, n_nexp = n_nexp, cor_to_smd = cor_to_smd,
    reverse_linreg_b = reverse_linreg_b
  ))

  # user input
  es_user_crude <- es_from_user_crude(
    user_es_original_measure_crude = x$user_es_original_measure_crude,
    user_es_crude = x$user_es_crude,
    user_se_crude = x$user_se_crude,
    user_ci_lo_crude = x$user_ci_lo_crude,
    user_ci_up_crude = x$user_ci_up_crude,
    user_es_target_measure_crude = measure,
    n_exp = x$n_exp, n_nexp = x$n_nexp, n_sample = x$n_sample,
    n_cases = x$n_cases, n_controls = x$n_controls,
    baseline_risk = x$baseline_risk,
    small_margin_prop = x$small_margin_prop,
    # The merged per-row columns, not the scalar arguments: these five are read from
    # a column of the dataset when one is present (the loop above), and every native
    # route picks the column up through with(x, ...). These two calls sit outside
    # with(), so passing the scalars gave every user-input row the dataset default
    # with no message -- silently substituting, for instance, the biserial correlation
    # for the point-biserial one the row asked for. .dispatch_user_conversion() takes
    # a vector or a scalar and subsets it by the row indices each branch keeps
    # (.user_method_by_row()), so the column arrives aligned.
    or_to_rr = x$or_to_rr, or_to_cor = x$or_to_cor,
    smd_to_cor = x$smd_to_cor, cor_to_smd = x$cor_to_smd,
    rr_to_or = x$rr_to_or, smd_var = x$smd_var,
    alpha_to_es = alpha_to_es, icc_to_es = icc_to_es, prop_to_es = prop_to_es,
    omega_to_es = omega_to_es,
    # the row's own Mathur inputs, for an entered r or z under cor_to_smd = "mathur",
    # as the native correlation routes read them (audit 2026-11-02, C-06)
    sd_iv = x$sd_iv, unit_increase_iv = x$unit_increase_iv, unit_type = x$unit_type,
    # the lower bound of an ICC, V41's floor, as the input checks apply it (audit
    # 2026-11-07b, kB-06); icc_type is stored normalised above
    n_measurements = x$n_measurements, icc_type = x$icc_type,
    # the direction of the value entered (2.0.2)
    reverse_user_es_crude = x$reverse_user_es_crude,
    ci_level = x$ci_level
  )
  es_user_adj <- es_from_user_adj(
    user_es_original_measure_adj = x$user_es_original_measure_adj,
    user_es_adj = x$user_es_adj,
    user_se_adj = x$user_se_adj,
    user_ci_lo_adj = x$user_ci_lo_adj,
    user_ci_up_adj = x$user_ci_up_adj,
    user_es_target_measure_adj = measure,
    n_exp = x$n_exp, n_nexp = x$n_nexp, n_sample = x$n_sample,
    n_cases = x$n_cases, n_controls = x$n_controls,
    baseline_risk = x$baseline_risk,
    small_margin_prop = x$small_margin_prop,
    # The merged per-row columns, as in es_from_user_crude() above.
    or_to_rr = x$or_to_rr, or_to_cor = x$or_to_cor,
    smd_to_cor = x$smd_to_cor, cor_to_smd = x$cor_to_smd,
    rr_to_or = x$rr_to_or, smd_var = x$smd_var,
    alpha_to_es = alpha_to_es, icc_to_es = icc_to_es, prop_to_es = prop_to_es,
    omega_to_es = omega_to_es,
    sd_iv = x$sd_iv, unit_increase_iv = x$unit_increase_iv, unit_type = x$unit_type,
    # an adjusted d or g without a standard error is read as the cohen_d_adj column (Q6 of
    # the audit of 2026-11-07): it needs the covariate-outcome correlation and the count
    cov_outcome_r = x$cov_outcome_r, n_cov_ancova = x$n_cov_ancova,
    n_measurements = x$n_measurements, icc_type = x$icc_type,
    reverse_user_es_adj = x$reverse_user_es_adj,
    # the p-value of an adjusted ratio or risk difference printed without its SE or CI
    user_pval_adj = x$user_pval_adj,
    ci_level = x$ci_level
  )
  # survival
  es_cases_time <- with(x, es_from_cases_time(
    n_cases_exp = n_cases_exp, n_cases_nexp = n_cases_nexp,
    time_exp = time_exp, time_nexp = time_nexp,
    baseline_rate = baseline_rate,
    reverse_irr = reverse_irr
  ))
  # variability
  var_means_sd <- with(x, es_variab_from_means_sd(
    mean_exp = mean_exp, mean_nexp = mean_nexp,
    mean_sd_exp = mean_sd_exp, mean_sd_nexp = mean_sd_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    reverse_means_variability = reverse_means_variability
  ))
  var_means_se <- with(x, es_variab_from_means_se(
    mean_exp = mean_exp, mean_nexp = mean_nexp,
    mean_se_exp = mean_se_exp, mean_se_nexp = mean_se_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    reverse_means_variability = reverse_means_variability
  ))
  var_means_ci <- with(x, es_variab_from_means_ci(
    mean_exp = mean_exp, mean_nexp = mean_nexp,
    mean_ci_lo_exp = mean_ci_lo_exp, mean_ci_up_exp = mean_ci_up_exp,
    mean_ci_lo_nexp = mean_ci_lo_nexp, mean_ci_up_nexp = mean_ci_up_nexp,
    n_exp = n_exp, n_nexp = n_nexp,
    reverse_means_variability = reverse_means_variability,
    ci_level = ci_level
  ))
  }, mcv_row_warning = function(w) {
    .fit_col$handler(w)
    # the routes run under every measure: the warning of a t of the changes whose sign
    # contradicts its mean changes is shown only where the route gives the measure requested
    # (.change_t_measures()), as the flag written below
    rec <- w$record
    if (is.data.frame(rec) && nrow(rec) && "kind" %in% names(rec) &&
        all(rec$kind %in% "change_sign_conflict") && !measure %in% .change_t_measures()) {
      invokeRestart("muffleWarning")
    }
  }, warning = .route_warning_filter())
  if (length(.shadowed)) {
    names(x)[match(paste0(".mcv_set_aside_", .shadowed), names(x))] <- .shadowed
  }
  # A paired t, or a within-group d or g, whose sign contradicts the mean change of the same group
  # (2.0.3, lot 3, uC-01, decided by the maintainer on 2026-12-07): t = change / SE with SE > 0, so
  # one of the two is wrong, and the routes of the statistic give nothing on the row. The data are
  # kept. The row is named below, where the route gave the measure requested before.
  # The round of the audit of 2.0.3 (decided by the maintainer on 2026-12-10): the routes give nothing
  # only beyond the gate 2 |t| > 4 (sC-01: a mean change estimated by a model, or on other
  # participants, beside the t of the raw change, takes the other sign on correct rows when the change
  # is small), and the signs are not compared where the two reverse flags differ and the mean change
  # gives no effect size (sC-09). "Gives no effect size" is read on the frames of the routes of the
  # mean change (the two-group routes read both groups, the single-group routes the exposed one), and
  # likewise for the pre/post means, the reference of the check below (.paired_sign_vs_means(), sC-10)
  # The round r of 2.0.3 (rA-01, rA-02, decided by the maintainer on 2026-12-11): a frame is read only
  # where the hierarchy of the measure holds its route. The frames of the single-group routes carry d,
  # g, r, z and logor columns, and those of the two-group routes d and g, which dw and gw read, so a
  # frame of a route the hierarchy does not hold "gave" the measure: under g a paired t lost its
  # estimate beside a mean change only the single-group route read, and under d or g a row of one
  # group got a note saying an estimate it did not have was kept. .within_hier is the one test of the
  # hierarchy below: the single-group routes under dw, gw and mdw, the two-group routes otherwise.
  .within_hier <- measure %in% c("dw", "gw", "mdw")
  .gives_any <- function(frs, read) {
    if (!read) return(rep(FALSE, nrow(x)))
    Reduce(`|`, lapply(frs, function(fr) .frame_gives(fr, measure) %in% TRUE))
  }
  .mc_2g <- .gives_any(list(es_means_change_sd, es_mean_change_se, es_mean_change_ci, es_mean_change_pval),
                       !.within_hier)
  .mc_1g <- .gives_any(list(es_mean_change_sg, es_mean_change_se_sg, es_mean_change_ci_sg, es_mean_change_pval_sg),
                       .within_hier)
  .pp_2g <- .gives_any(list(es_means_sd_pre_post, es_means_se_pre_post, es_means_ci_pre_post), !.within_hier)
  .pp_1g <- .gives_any(list(es_means_pp_sg, es_means_se_pp_sg, es_means_ci_pp_sg), .within_hier)
  .psc <- .paired_sign_conflicts(x, mc_gives = list(exp = .mc_2g | .mc_1g, nexp = .mc_2g))
  .pp_gives <- list(exp = .pp_2g | .pp_1g, nexp = .pp_2g)
  if (nrow(.psc)) {
    .psc_blank <- function(fr, stem, groups, read) {
      sel <- .psc[.psc$col %in% paste0(stem, "_", groups), , drop = FALSE]
      if (!nrow(sel)) return(fr)
      gave <- .frame_gives(fr, measure) & read
      # beyond the gate: no estimate from the statistic (named below, and the cause recorded)
      blk <- sel[sel$kind == "conflict" & sel$gate, , drop = FALSE]
      # within the gate, or the flags differ beside a mean change without an effect size: the estimate
      # is kept, and the row carries a note
      nte <- sel[!(sel$kind == "conflict" & sel$gate), , drop = FALSE]
      cols <- rep("", nrow(fr)); ncols <- rep("", nrow(fr))
      rows <- unique(blk$row)
      for (i in rows) cols[i] <- paste(blk$col[blk$row == i], collapse = " + ")
      for (i in unique(nte$row)) ncols[i] <- paste(nte$col[nte$row == i], collapse = " + ")
      if (length(rows)) for (nm in setdiff(names(fr), "info_used")) fr[[nm]][rows] <- NA
      attr(fr, "paired_sign_conflict") <- cols
      attr(fr, "paired_sign_note") <- ncols
      attr(fr, "paired_sign_gave") <- gave
      fr
    }
    es_paired_t <- .psc_blank(es_paired_t, "paired_t", c("exp", "nexp"), !.within_hier)
    es_paired_t_sg <- .psc_blank(es_paired_t_sg, "paired_t", "exp", .within_hier)
    es_paired_d <- .psc_blank(es_paired_d, "paired_d", c("exp", "nexp"), !.within_hier)
    es_paired_d_sg <- .psc_blank(es_paired_d_sg, "paired_d", "exp", .within_hier)
    es_paired_g <- .psc_blank(es_paired_g, "paired_g", c("exp", "nexp"), !.within_hier)
    es_paired_g_sg <- .psc_blank(es_paired_g_sg, "paired_g", "exp", .within_hier)
  }
  # ========================================= STEP 2. SYNTHESIS OF CALCULATIONS =========================================== #

  smd_list_L1 = list(es_cohen_d = es_cohen_d,
                es_hedges_g = es_hedges_g)
  # Reported precision (a logOR SE, a reported CI, a reported p-value, or the Wald statistic
  # of a logistic regression) outranks es_odds_ratio, whose SE is *simulated* from the cell
  # marginals (es_from_or) and runs ~1.5x wide. A p-value recovers the SE exactly --
  # |logOR / qnorm(p/2)| -- and a Wald statistic too, |logOR / t|, so both belong with the SE
  # and the CI, not below the reconstruction: on the (40,160,20,180) table the
  # reconstruction gives 0.4390 against the exact 0.2946, i.e. 2.22x too little weight, and
  # the inflation grows with study size. The Wald statistic was left below it (broad audit of
  # 59f8bb0, hA-01: OR 2.09 with logreg_t = 1.91 and its margins took the SE 0.529 of the
  # reconstruction for the 0.386 of the statistic). This is what the @note on es_from_or()
  # already tells the user to do. It also aligns the OR order with the RR list
  # (es_rr_se, es_rr_ci, es_rr_pval first). Every measure reads the OR routes through this
  # one list.
  or_list_L2 = list(es_odds_ratio_se = es_odds_ratio_se,
                 es_odds_ratio_ci = es_odds_ratio_ci,
                 es_odds_ratio_pval = es_odds_ratio_pval,
                 es_logreg_t = es_logreg_t,
                 es_odds_ratio = es_odds_ratio)
  rr_list_L3 = list(es_rr_se = es_rr_se,
                     es_rr_ci = es_rr_ci,
                     es_rr_pval = es_rr_pval)
  rd_list_L30 = list(es_rd_se = es_rd_se,
                     es_rd_ci = es_rd_ci,
                     es_rd_pval = es_rd_pval)
  cor_list_L4 = list(es_pearson_r = es_pearson_r,
                  es_fisher_z = es_fisher_z,
                  es_spearman_r = es_spearman_r)
  irr_list_L5 = list(es_cases_time = es_cases_time)

  var_list_L6 = list(var_means_sd = var_means_sd,
                     var_means_se = var_means_se,
                     var_means_ci = var_means_ci)

  contingency_list_L7 = list(es_2x2 = es_2x2,
                         es_2x2_sum = es_2x2_sum,
                         es_prop = es_prop)

  phi_chisq_list_L8 = list(es_chisq = es_chisq,
                           es_phi = es_phi,
                           es_chisq_pval = es_chisq_pval)

  means_post_list_L9 = list(es_means_sd_raw = es_means_sd_raw,
                         es_means_sd_pooled = es_means_sd_pooled,
                         es_means_se_raw = es_means_se_raw,
                         es_means_ci_raw = es_means_ci_raw)
  md_post_list_L10 = list(es_md_sd = es_md_sd,
                      es_md_se = es_md_se,
                      es_md_ci = es_md_ci,
                      es_md_pval = es_md_pval)
  anova_list_L11 = list(es_t_student = es_t_student,
                    es_anova_f = es_anova_f,
                    es_r_point_bis = es_r_point_bis,
                    es_t_student_pval = es_t_student_pval,
                    es_anova_f_pval = es_anova_f_pval,
                    es_r_point_bis_pval = es_r_point_bis_pval,
                    es_etasq = es_etasq)
  # The five numbers first: a row that gives them was converted from its quartiles alone, and
  # the route that reads all five is the one meta::metacont() takes and the nearest to the d of
  # the raw data (maintainer, QH8 of the broad audit of 59f8bb0, hE-07). The order is that of
  # es_selected = "auto" and of the methods a user hierarchy does not name; pool_arms() reads
  # the quantiles of an arm in the same order (.mean_sd_from_quantiles()).
  medians_list_L12 = list(es_med_min_max_quarts = es_med_min_max_quarts,
                      es_med_quarts = es_med_quarts,
                      es_med_min_max = es_med_min_max)
  regression_list_L13 = list(es_std_beta = es_std_beta,
                           es_unstd_beta = es_unstd_beta)
  partial_cor_list_L27 = list(es_linreg_t = es_linreg_t,
                               es_linreg_b_se = es_linreg_b_se,
                               es_linreg_b_ci = es_linreg_b_ci,
                               es_linreg_b_pval = es_linreg_b_pval)

  md_paired_list_L14 = list(es_means_change_sd = es_means_change_sd,
                   es_mean_change_se = es_mean_change_se,
                   es_mean_change_ci = es_mean_change_ci,
                   es_mean_change_pval = es_mean_change_pval)
  means_paired_list_L15 = list(es_means_sd_pre_post = es_means_sd_pre_post,
                           es_means_se_pre_post = es_means_se_pre_post,
                           es_means_ci_pre_post = es_means_ci_pre_post)
  # A within-group d or g reported by the study sits right after the paired t: both are
  # signed statistics of the paired design, and the t is the more direct of the two (it
  # needs no statement of the standardizer). The p-value and F routes, which carry no
  # sign, keep their order after them.
  anova_paired_list_L16 = list(es_paired_t = es_paired_t,
                           es_paired_d = es_paired_d,
                           es_paired_g = es_paired_g,
                           es_paired_t_pval = es_paired_t_pval,
                           es_paired_f = es_paired_f,
                           es_paired_f_pval = es_paired_f_pval)

  # The t and F that compare the changes of the two groups, in the order of anova_list_L11
  # (t, F, the p-values, then the eta squared). The list goes at the end of SMD_paired, so a row that had an
  # estimate before these routes existed keeps exactly that one.
  change_t_list_L33 = list(es_student_t_change = es_student_t_change,
                           es_anova_f_change = es_anova_f_change,
                           es_student_t_change_pval = es_student_t_change_pval,
                           es_anova_f_change_pval = es_anova_f_change_pval,
                           es_etasq_change = es_etasq_change)

  # The difference of the mean changes of the two groups (its standard error, its CI, its
  # p-value), then a d or g that compares their changes: after the t and F of the changes, a d
  # being printed with fewer significant digits than the t it gives (decisions 6 and 11 of the
  # maintainer, 2026-12-01). At the end of SMD_paired, so a row that had an estimate before these
  # routes existed keeps exactly that one.
  md_change_list_L36 = list(es_md_change_se = es_md_change_se,
                            es_md_change_ci = es_md_change_ci,
                            es_md_change_pval = es_md_change_pval)
  change_d_list_L35 = list(es_cohen_d_change = es_cohen_d_change,
                           es_hedges_g_change = es_hedges_g_change)

  # The z, U and p-value of a Mann-Whitney test, then its z on the changes. They are placed
  # after every other route that gives the measure, USER_adjusted included, so that a rank test
  # never passes before a parametric route of its row (decision 4 of the maintainer, 2026-11-25),
  # and no row that had an estimate before these routes existed changes it.
  mann_whitney_list_L34 = list(es_mann_whitney_z = es_mann_whitney_z,
                               es_mann_whitney_u = es_mann_whitney_u,
                               es_mann_whitney_pval = es_mann_whitney_pval,
                               es_mann_whitney_z_change = es_mann_whitney_z_change,
                               es_mann_whitney_u_change = es_mann_whitney_u_change,
                               es_mann_whitney_pval_change = es_mann_whitney_pval_change)

  es_cohen_d_adj_L17 = list(es_cohen_d_adj = es_cohen_d_adj)
  ancova_adjusted_list_L18 = list(es_ancova_t = es_ancova_t,
                                  es_ancova_f = es_ancova_f,
                                  es_ancova_t_pval = es_ancova_t_pval,
                                  es_ancova_f_pval = es_ancova_f_pval,
                                  es_etasq_adj = es_etasq_adj)
  # Split by attenuation tier, as md_adjusted_list_L20a/b is, and for the same reason.
  # L19a's three routes are handed a standardizer directly -- per-arm residual SDs, a
  # marginal pooled SD, or an adjusted pooled SD -- so their point estimate is unaffected
  # by covariate imbalance. L19b's two must instead recover the standardizer from a
  # reported SE or CI, which sets the Lai & Kelley leverage term D to zero and attenuates
  # d and its SE together (measured at delta_x = 1, n = 60/60, rho = 0.5: d = 1.0960 for
  # ancova_means_se against 1.1635 for ancova_md_sd, the closed form
  # 1/sqrt(1 + n_j*D/4) = 0.941923).
  #
  # The split has to be carried into the assembly below, not merely into this list: with
  # the whole of L19 ranked ahead of md_adjusted_list_L20a, a row reporting adjusted
  # means with their SEs alongside an adjusted MD with the residual SD had the attenuated
  # estimate selected while the unattenuated one sat in the same row. L19b carries only
  # half the D contribution, so it belongs between md_sd and the full-attenuation
  # statistic routes of L18.
  means_adjusted_list_L19a = list(es_ancova_means_sd = es_ancova_means_sd,
                             es_ancova_means_sd_pooled = es_ancova_means_sd_pooled,
                             es_ancova_means_sd_pooled_adj = es_ancova_means_sd_pooled_adj)
  means_adjusted_list_L19b = list(es_ancova_means_se = es_ancova_means_se,
                             es_ancova_means_ci = es_ancova_means_ci)

  # The adjusted MD routes split into two attenuation tiers under covariate imbalance
  # (Lai & Kelley 2012; see the @note blocks of the es_from_ancova_* functions).
  # es_ancova_md_sd receives the adjusted MD together with the residual SD, so its
  # point estimate is unaffected by imbalance. The other three must invert a reported
  # SE / CI / p-value, which was built with the leverage term D = (xbar1-xbar2)^2/SS_x
  # that the wide format cannot carry, so they attenuate d (and its SE) by
  # 1/sqrt(1 + D/(1/n_exp + 1/n_nexp)), the same tier as the ANCOVA test statistics.
  # They are therefore ranked separately: L20a above ancova_adjusted_list_L18, L20b below.
  md_adjusted_list_L20a = list(es_ancova_md_sd = es_ancova_md_sd)
  md_adjusted_list_L20b = list(es_ancova_md_se = es_ancova_md_se,
                               es_ancova_md_ci = es_ancova_md_ci,
                               es_ancova_md_pval = es_ancova_md_pval)
  # An adjusted difference, or two adjusted means, with the unadjusted SDs of the outcome: not in
  # SMD_adjusted but behind every route that gives the measure, so that a row that had an estimate
  # keeps it (maintainer, 2026-12-29)
  ancova_crude_sd_list_L37 = list(es_ancova_md_sd_pooled = es_ancova_md_sd_pooled,
                                  es_ancova_means_sd_crude = es_ancova_means_sd_crude,
                                  es_ancova_md_sd_crude = es_ancova_md_sd_crude)
  # A table of ordered categories, last of all: it needs a limit between improved and not improved,
  # and a row that had an estimate keeps it (maintainer, 2026-12-29)
  ordinal_list_L38 = list(es_ordinal_counts = es_ordinal_counts)
  # The difference between the two groups in slope, after every other route: the scores at the end,
  # the changes and the adjusted estimates come first (maintainer, 2026-12-31)
  slope_list_L39 = list(es_slope_md_se = es_slope_md_se,
                        es_slope_md_ci = es_slope_md_ci,
                        es_slope_md_t = es_slope_md_t,
                        es_slope_md_pval = es_slope_md_pval)

  # The adjusted means at both times, the last of the adjusted routes (the end is read first, as the
  # endpoint means are before the pre/post means) and the first of them with selection_auto = "paired"
  ancova_pre_post_list_L40 = list(es_ancova_means_se_pre_post = es_ancova_means_se_pre_post,
                                  es_ancova_means_ci_pre_post = es_ancova_means_ci_pre_post)

  plot_raw_L21 = list(es_plot_means_raw)
  plot_adjusted_L22 = list(es_plot_ancova_means)
  user_raw_L23 = list(es_user_crude)
  es_user_adj_L24 = list(es_user_adj)

  within_group_list_L25 = list(es_means_pp_sg = es_means_pp_sg,
                               es_means_se_pp_sg = es_means_se_pp_sg,
                               es_means_ci_pp_sg = es_means_ci_pp_sg,
                               es_mean_change_sg = es_mean_change_sg,
                               es_mean_change_se_sg = es_mean_change_se_sg,
                               es_mean_change_ci_sg = es_mean_change_ci_sg,
                               es_mean_change_pval_sg = es_mean_change_pval_sg,
                               es_paired_t_sg = es_paired_t_sg,
                               es_paired_d_sg = es_paired_d_sg,
                               es_paired_g_sg = es_paired_g_sg)

  prop_list_L26 = list(es_prop_sg = es_prop_sg,
                       es_prop_counts_sg = es_prop_counts_sg)

  alpha_list_L28 = list(es_alpha_sg = es_alpha_sg)
  omega_list_L31 = list(es_omega_sg = es_omega_sg)

  icc_list_L29 = list(es_icc_sg = es_icc_sg)

  # No user-input route for the SEM: a study's own SEM goes in the `sem` column, which
  # es_from_sem() reads with its reported SE or CI.
  sem_list_L32 = list(es_sem_rep = es_sem_rep, es_sdc_rep = es_sdc_rep,
                      es_sem_sd_diff = es_sem_sd_diff, es_sem_sd_icc = es_sem_sd_icc,
                      es_sem_sd_alpha = es_sem_sd_alpha, es_sem_sd_omega = es_sem_sd_omega)

  USER_crude = user_raw_L23
  USER_adjusted = es_user_adj_L24

  SMD_post = c(smd_list_L1, means_post_list_L9,
               anova_list_L11, regression_list_L13, md_post_list_L10,
               medians_list_L12, plot_raw_L21)

  SMD_paired = c(means_paired_list_L15, anova_paired_list_L16, md_paired_list_L14,
                 change_t_list_L33, md_change_list_L36, change_d_list_L35)

  SMD_adjusted = c(es_cohen_d_adj_L17, means_adjusted_list_L19a, md_adjusted_list_L20a,
                   means_adjusted_list_L19b, ancova_adjusted_list_L18,
                   md_adjusted_list_L20b, plot_adjusted_L22, ancova_pre_post_list_L40)
  if (selection_auto == "paired") {
    SMD_adjusted = c(ancova_pre_post_list_L40, utils::head(SMD_adjusted, -length(ancova_pre_post_list_L40)))
  }

  OR = c(or_list_L2)

  CONT = contingency_list_L7

  RR = rr_list_L3

  RD_stand = rd_list_L30

  PHI = phi_chisq_list_L8

  COR = cor_list_L4

  IRR = irr_list_L5

  VAR = var_list_L6

  # the routes of a rank test, last (see mann_whitney_list_L34)
  RANK = mann_whitney_list_L34

  # after them, the adjusted estimates standardized by an unadjusted SD entered beside them
  ANCOVA_crude_sd = ancova_crude_sd_list_L37

  # after them, the ordered categories
  ORDINAL = ordinal_list_L38

  # after them, the difference in slope of a mixed model
  SLOPE = slope_list_L39


  if (es_selected == "auto") {
    if (measure %in% c("d", "g", "md")) {
      # OR and the raw 2x2 table (CONT) are the sole gateway into the SMD
      # family via the Cox transform d = log(OR) * sqrt(3)/pi. RD_stand is
      # not used here: RD -> SMD is not identified without an assumed
      # baseline_risk, and its SE is anti-conservative because baseline_risk
      # is treated as a fixed constant. RD keeps its legitimate ratio
      # conversions below.

      if (selection_auto == "crude") {
        res = c(USER_crude, SMD_post, SMD_paired, OR,
                CONT, COR, PHI, SMD_adjusted,
                USER_adjusted,
                RANK,
                ANCOVA_crude_sd,
                ORDINAL,
                SLOPE,
                #not used
                RR, RD_stand, IRR, VAR)

      } else if (selection_auto == "adjusted") {
        res = c(USER_adjusted, SMD_adjusted,
                USER_crude, SMD_post,
                SMD_paired, OR, CONT, COR,
                PHI,
                RANK,
                ANCOVA_crude_sd,
                ORDINAL,
                SLOPE,
                #not used
                RR, RD_stand, IRR, VAR)
      } else if (selection_auto == "paired") {
        res = c(USER_crude, SMD_paired, SMD_post, SMD_adjusted,
                USER_adjusted, OR, CONT, COR,
                PHI,
                RANK,
                ANCOVA_crude_sd,
                ORDINAL,
                SLOPE,
                #not used
                RR, RD_stand, IRR, VAR)
      } else {
        stop("selection_auto should be one of 'crude', 'adjusted' or 'paired'")
      }

    } else if (measure %in% c("logor", "or")) {
      # The pre/post, paired and mean-change routes (SMD_paired) and the ANCOVA routes
      # (SMD_adjusted) produce an OR from their d too, and are selected after the
      # others: they are above the "#not used" line (audit 2026-11-02, G-01; the
      # maintainer's decision Q11 A keeps them). The order is unchanged.
      res = c(USER_crude, OR, CONT, RR, RD_stand, PHI, COR, SMD_post, USER_adjusted,
              SMD_paired, SMD_adjusted,
              RANK,
              ANCOVA_crude_sd,
              ORDINAL,
              SLOPE,
              #not used
              IRR, VAR)

    } else if (measure %in% c("logrr", "rr")) {
      res = c(USER_crude, RR, CONT, OR, RD_stand, PHI, USER_adjusted, ORDINAL,
              #not used
              SMD_post, SMD_paired,
              COR, SMD_adjusted,
              IRR, VAR, ANCOVA_crude_sd, RANK, SLOPE)

    } else if (measure %in% c("logirr", "irr")) {
      res = c(USER_crude, IRR, USER_adjusted,
              #not used
              SMD_post, SMD_paired, OR,
              CONT, COR, PHI, SMD_adjusted,
              RR, RD_stand, VAR, ORDINAL, ANCOVA_crude_sd, RANK, SLOPE)

    } else if (measure %in% c("loghr", "hr")) {
      # HR: user input only
      res = c(USER_crude, USER_adjusted)

    } else if (measure %in% c("nnt")) {
      res = c(USER_crude, RD_stand, CONT, OR, RR, IRR, PHI, USER_adjusted, ORDINAL,
              #not used
              SMD_post, SMD_paired, COR, SMD_adjusted,
              VAR, ANCOVA_crude_sd, RANK, SLOPE)

    } else if (measure %in% c("rd")) {
      res = c(USER_crude, RD_stand, CONT, OR, RR, IRR, PHI, USER_adjusted, ORDINAL,
              #not used
              SMD_post, SMD_paired, COR, SMD_adjusted,
              VAR, ANCOVA_crude_sd, RANK, SLOPE)

    } else if (measure %in% c("r", "z")) {
      # As for the SMD family, OR and the raw 2x2 (CONT) are the sole gateway
      # into the correlation family (r/z are derived downstream of d_se).
      # RD_stand stays #not used for the same identification/SE reason. The ANCOVA
      # routes (SMD_adjusted) give an adjusted r from their d, so they are above the
      # line (audit 2026-11-02, G-01; the order is unchanged).
      res = c(USER_crude, COR, CONT, OR, PHI, SMD_post,
              SMD_paired, USER_adjusted,
              SMD_adjusted,
              RANK,
              ANCOVA_crude_sd,
              ORDINAL,
              SLOPE,
              #not used
              RR, RD_stand, IRR, VAR)

    } else if (measure %in% c("logvr", "logcvr")) {
      # only VAR produces a VR; SMD_post / SMD_paired never did and sit below the line
      # like every other non-producing family (internal_guidance.R mirrors this split)
      res = c(USER_crude, VAR, USER_adjusted,
              #not used
              SMD_post, SMD_paired, OR, CONT, RD_stand, COR, PHI, SMD_adjusted,
              RR, IRR, ORDINAL, ANCOVA_crude_sd, RANK, SLOPE)

    } else if (.within_hier) {
      res = c(USER_crude, within_group_list_L25)

    } else if (measure == "prop") {
      res = c(USER_crude, prop_list_L26)

    } else if (measure == "alpha") {
      res = c(USER_crude, alpha_list_L28)
    } else if (measure == "omega") {
      res = c(USER_crude, omega_list_L31)

    } else if (measure == "icc") {
      res = c(USER_crude, icc_list_L29)

    } else if (measure == "sem") {
      res = c(sem_list_L32)

    } else if (measure %in% c("rp", "zp")) {
      res = c(USER_crude, partial_cor_list_L27)

    }
  } else {
    if (.within_hier) {
      res = c(USER_crude, within_group_list_L25)
    } else if (measure == "prop") {
      res = c(USER_crude, prop_list_L26)
    } else if (measure == "alpha") {
      res = c(USER_crude, alpha_list_L28)
    } else if (measure == "omega") {
      res = c(USER_crude, omega_list_L31)
    } else if (measure == "icc") {
      res = c(USER_crude, icc_list_L29)
    } else if (measure == "sem") {
      res = c(sem_list_L32)
    } else if (measure %in% c("rp", "zp")) {
      res = c(USER_crude, partial_cor_list_L27)
    } else if (measure %in% c("loghr", "hr")) {
      res = c(USER_crude, USER_adjusted)
    } else if (measure %in% c("logor", "or")) {
      # Non-auto modes mirror the auto-mode ordering for every measure, so the
      # fallback selection (e.g. hierarchy mode with a default hierarchy) agrees
      # with es_selected = "auto": here, preferring the directly reported OR
      # over a reconstructed 2x2. SMD_paired and SMD_adjusted produce an OR (see auto).
      res = c(USER_crude, OR, CONT, RR, RD_stand, PHI, COR, SMD_post, USER_adjusted,
              SMD_paired, SMD_adjusted,
              RANK,
              ANCOVA_crude_sd,
              ORDINAL,
              SLOPE,
              #not used
              IRR, VAR)
    } else if (measure %in% c("logrr", "rr")) {
      # Prefer the directly reported RR over a reconstructed 2x2/OR (mirrors auto).
      res = c(USER_crude, RR, CONT, OR, RD_stand, PHI, USER_adjusted, ORDINAL,
              #not used
              SMD_post, SMD_paired,
              COR, SMD_adjusted,
              IRR, VAR, ANCOVA_crude_sd, RANK, SLOPE)
    } else if (measure %in% c("logirr", "irr")) {
      res = c(USER_crude, IRR, USER_adjusted,
              #not used
              SMD_post, SMD_paired, OR,
              CONT, COR, PHI, SMD_adjusted,
              RR, RD_stand, VAR, ORDINAL, ANCOVA_crude_sd, RANK, SLOPE)
    } else if (measure %in% c("nnt", "rd")) {
      # Ratio-family targets: RD_stand is a legitimate source (RD -> OR/RR/NNT).
      res = c(USER_crude, RD_stand, CONT, OR, RR, IRR, PHI, USER_adjusted, ORDINAL,
              #not used
              SMD_post, SMD_paired, COR, SMD_adjusted,
              VAR, ANCOVA_crude_sd, RANK, SLOPE)
    } else if (measure %in% c("r", "z")) {
      # OR and the raw 2x2 are the sole gateway into the correlation family;
      # RD_stand stays #not used (RD -> r/z not identified without an assumed
      # baseline_risk; anti-conservative SE). Mirrors auto, SMD_adjusted included.
      res = c(USER_crude, COR, CONT, OR, PHI, SMD_post,
              SMD_paired, USER_adjusted,
              SMD_adjusted,
              RANK,
              ANCOVA_crude_sd,
              ORDINAL,
              SLOPE,
              #not used
              RR, RD_stand, IRR, VAR)
    } else if (measure %in% c("logvr", "logcvr")) {
      # only VAR produces a VR; SMD_post / SMD_paired never did and sit below the line
      # like every other non-producing family (internal_guidance.R mirrors this split)
      res = c(USER_crude, VAR, USER_adjusted,
              #not used
              SMD_post, SMD_paired, OR, CONT, RD_stand, COR, PHI, SMD_adjusted,
              RR, IRR, ORDINAL, ANCOVA_crude_sd, RANK, SLOPE)
    } else {
      # d/g/md targets. selection_auto (crude/adjusted/paired) does not apply
      # outside es_selected = "auto", so the crude ordering is used. OR and the
      # raw 2x2 are the sole gateway into the SMD family; RD_stand is demoted
      # (RD -> SMD is not identified without an assumed baseline_risk and yields
      # anti-conservative SEs).
      res = c(USER_crude, SMD_post, SMD_paired, OR,
              CONT, COR, PHI, SMD_adjusted,
              USER_adjusted,
              RANK,
              ANCOVA_crude_sd,
              ORDINAL,
              SLOPE,
              #not used
              RR, RD_stand, IRR, VAR)
    }
  }

  # Routes whose input carries no sign (an F, an eta-squared, a chi-square, the p-value
  # of a t): their direction comes from a reverse_* column alone. The p-value routes of
  # an OR, RR or (adjusted) mean difference take their sign from the estimate and were
  # listed by mistake, while the Student t and ANCOVA t p-values were missing (audit
  # 2026-10-07).
  df_sq_list = list(
    es_chisq, es_chisq_pval, es_t_student_pval, es_anova_f, es_anova_f_pval,
    es_r_point_bis_pval, es_etasq, es_paired_t_pval, es_paired_f,
    es_paired_f_pval, es_ancova_t_pval, es_ancova_f, es_ancova_f_pval, es_etasq_adj,
    # the F and the two p-values of a comparison of changes (their sign comes from the two
    # mean changes when the row gives them, from the reverse_* column alone otherwise)
    es_anova_f_change, es_student_t_change_pval, es_anova_f_change_pval, es_etasq_change
  )
  warning_reverse = FALSE
  for (i in seq_along(df_sq_list)) {
    df <- df_sq_list[[i]]
    ci_lo_cols <- grep("ci_lo", names(df), value = TRUE)

    if (length(ci_lo_cols) > 0) {
      for (col in ci_lo_cols) {
        if (any(!is.na(df[[col]]))) {
          warning_reverse = TRUE
          break
        }
      }
    }
  }

  if (warning_reverse & verbose) {
    warning("When you enter input data that cannot be negative (F-test, eta-squared, p-value, or chi-square values), do not forget to properly set up the direction of the generated effect size using the corresponding reverse_* column.")
  }
  # A rank test gives its effect size without a sign whatever the sign of the z printed (decision 3
  # of the maintainer, 2026-11-25): its own reminder, so that the one above stays as it was for the
  # rows without a rank test
  .rank_dir <- any(vapply(mann_whitney_list_L34, function(df) {
    cols <- grep("ci_lo", names(df), value = TRUE)
    length(cols) > 0 && any(!is.na(as.matrix(df[cols])))
  }, logical(1)))
  if (.rank_dir && verbose && measure %in% .mann_whitney_measures()) {
    warning("The sign of a Mann-Whitney z, U or p-value is not read: do not forget to properly set up the direction of the generated effect size using the corresponding reverse_* column.")
  }
  expected_length <- if (.within_hier) {
    11
  } else if (measure == "prop") {
    3
  } else if (measure %in% c("alpha", "omega", "icc", "loghr", "hr")) {
    2
  } else if (measure == "sem") {
    6
  } else if (measure %in% c("rp", "zp")) {
    5
  } else {
    104
  }
  if (length(res) != expected_length) {
    stop ("failure to estimate all effect sizes (not expected, you triggered a bug, please contact corentin.gosling@parisnanterre.fr). Expected ", expected_length, ", got ", length(res))
  }
  # A row whose formula-option cell could not be read gives no effect size from any
  # method (see the reading of the nine columns above): its cell was replaced by the
  # argument only so that no route would stop on it.
  if (any(.method_bad_row)) {
    res <- lapply(res, function(fr) {
      for (nm in setdiff(names(fr), "info_used")) fr[[nm]][.method_bad_row] <- NA
      fr
    })
  }
  # The user values entered without a usable standard error, as the two user routes read
  # them (Q6 of 2026-11-07; interface I-1 of the audit of 2026-11-07b): one record, read by
  # the input note below, the guidance and the CI-width check of summary(). The note used to
  # restate the route's conditions inside the input checks, before the checks that clear the
  # group sizes, and announced standard errors the route did not compute (kB-01, kB-02, kM-02).
  # Since the audit of 2026-11-15 (interface I-1) the record holds every user value, with its
  # standard error or without, and the scopes the measure does not read (sem reads no user
  # route, dw and its kin no adjusted one) are said in it.
  .in_hier <- function(route) any(vapply(res, function(fr) route %in% fr$info_used, logical(1)))
  .uns <- .user_no_se_table(
    list(crude = es_user_crude, adjusted = es_user_adj),
    in_pool = list(crude = .in_hier("user_input_crude"), adjusted = .in_hier("user_input_adj")),
    bad_row = .method_bad_row)
  .uns_note <- .user_no_se_notes(.uns, x)
  # The rows a cohen_d, hedges_g or cohen_d_adj column read as two groups of n_sample / 2
  # (maintainer's answer QJ11 of 2026-11-16, audit jA-11), as the note of a user value says
  .split_note <- .native_split_notes(
    list(cohen_d = es_cohen_d, hedges_g = es_hedges_g, cohen_d_adj = es_cohen_d_adj,
         user_es_crude = es_user_crude, user_es_adj = es_user_adj), res, measure)
  .add_issue <- function(i, msg) {
    validation$issues[i] <<- if (nzchar(validation$issues[i])) {
      paste(validation$issues[i], msg, sep = "; ")
    } else msg
  }
  # The notes of a covariate count read as 0, written where a route of the hierarchy reads it
  # (fE-05 of the verification of 2026-11-22): the notes fell under every measure, beside a row
  # that gives no estimate and the guidance "No partial input data found". The hierarchy holds
  # every family, those below its "not used" line too, so it is read by what the routes returned.
  # n_cov_ancova: on the rows an adjusted route (the adjusted scope summary() gives a route by its
  # name, .route_scope()) gives the measure requested. The count stays filled on every row with an
  # adjusted input (above), since the routes read it. A count entered and set to missing by the
  # input checks (negative, or not finite) is named for what happened to it, as an r_pre_post set
  # to missing is (nD-06; broad audit of 59f8bb0, hD-01): the row takes q = 0 either way.
  if (length(.fill_q)) {
    .adj_gives <- rep(FALSE, nrow(x))
    for (fr in res) if (.route_scope(.frame_method(fr)) == "adjusted") {
      .adj_gives <- .adj_gives | .frame_gives(fr, measure)
    }
    for (i in .fill_q[.adj_gives[.fill_q]]) {
      .add_issue(i, if (.ncov_entered[i]) {
        "[INFO] 'n_cov_ancova' entered and set to missing: the adjusted degrees of freedom are computed with q = 0 covariates beyond the grouping factor, in place of the value entered"
      } else {
        "[INFO] 'n_cov_ancova' not provided: the adjusted degrees of freedom are computed with q = 0 covariates beyond the grouping factor"
      })
    }
  }
  # The adjusted statistics of a row without cov_outcome_r: they give no adjusted effect size, and
  # those that no correlation reconciles are named (R/internal_flags_ancova.R)
  .adj_any <- rep(FALSE, nrow(x))
  for (fr in res) if (.route_scope(.frame_method(fr)) == "adjusted") .adj_any <- .adj_any | .frame_gives(fr, measure)
  .anc_notes <- .ancova_unused_notes(x, measure, .adj_any, flag_options)
  for (i in which(lengths(.anc_notes) > 0)) for (.m in .anc_notes[[i]]) .add_issue(i, .m)
  # n_covariates (QH7 of the broad audit of 59f8bb0, hE-06): a blank count beside a regression
  # input is 0 (a simple regression), filled and said by a note, as a blank n_cov_ancova is, under
  # the measures whose hierarchy holds a regression route (rp and zp: the regression routes give
  # nothing else), before the record of the inputs without an estimate, which reads the count.
  .reg_read <- any(vapply(list(es_linreg_t, es_linreg_b_se, es_linreg_b_ci, es_linreg_b_pval),
                          function(fr) .in_hier(.frame_method(fr)), logical(1)))
  if (.reg_read && "n_covariates" %in% colnames(x)) {
    .has_reg <- rep(FALSE, nrow(x))
    for (cc in intersect(c("linreg_t", "linreg_b"), colnames(x))) .has_reg <- .has_reg | !is.na(x[[cc]])
    for (i in which(is.na(x$n_covariates) & .has_reg)) {
      x$n_covariates[i] <- 0
      .add_issue(i, if (.ncovr_entered[i]) {
        "[INFO] 'n_covariates' entered and set to missing: the partial correlation and its degrees of freedom are computed with 0 covariates beyond the predictor, in place of the value entered"
      } else {
        "[INFO] 'n_covariates' not provided: the partial correlation and its degrees of freedom are computed with 0 covariates beyond the predictor"
      })
    }
  }
  for (k in which(nzchar(.uns_note))) .add_issue(.uns$row[k], .uns_note[k])
  for (k in seq_len(nrow(.split_note))) .add_issue(.split_note$row[k], .split_note$note[k])
  # A t of the changes whose sign contradicts the two mean changes of its row (decided by the
  # maintainer on 2026-11-24): t = (change_exp - change_nexp) / SE with SE > 0, so one of the
  # two is wrong, which of them cannot be told, and the route gives nothing from the row. Read
  # on what the route returned (attr "sign_conflict"), never recomputed here, and written under
  # the measures the route gives, whatever the other routes of the row give. The data are kept.
  # The same for a difference of the mean changes and for a d or g of the changes, each read on its
  # own route (2026-12-01): one message per route of a row whose value contradicts the mean changes.
  .signed_frames <- list(es_student_t_change, es_md_change_se, es_md_change_ci, es_md_change_pval,
                         es_cohen_d_change, es_hedges_g_change)
  if (measure %in% .change_t_measures()) {
    .sign_cols_done <- vector("list", nrow(x))
    for (.fr in .signed_frames) {
      .sign_conf <- attr(.fr, "sign_conflict")
      if (length(.sign_conf) != nrow(x)) next
      .col <- .change_signed_col(.frame_method(.fr))
      for (i in which(.sign_conf %in% TRUE)) {
        # the three routes of md_change read one column: one message for it
        if (.col %in% .sign_cols_done[[i]]) next
        .sign_cols_done[[i]] <- c(.sign_cols_done[[i]], .col)
        .add_issue(i, .change_sign_conflict_msg(x, i, .col))
      }
    }
  }
  # The rows whose paired t, or within-group d or g, contradicts the mean change of its group (see
  # .paired_sign_conflicts() above): one message per statistic, where its route gave the measure
  # requested, and one warning
  .psc_rows <- integer(0)
  .psc_done <- vector("list", nrow(x))
  for (.fr in list(es_paired_t, es_paired_t_sg, es_paired_d, es_paired_d_sg, es_paired_g, es_paired_g_sg)) {
    .pc <- attr(.fr, "paired_sign_conflict")
    .pn <- attr(.fr, "paired_sign_note")
    .pg <- attr(.fr, "paired_sign_gave")
    if (length(.pc) != nrow(x)) next
    for (i in which(nzchar(.pc) & .pg %in% TRUE)) {
      for (.col in strsplit(.pc[i], " + ", fixed = TRUE)[[1]]) {
        if (.col %in% .psc_done[[i]]) next
        .psc_done[[i]] <- c(.psc_done[[i]], .col)
        .add_issue(i, .paired_sign_conflict_msg(x, i, .col))
        .psc_rows <- c(.psc_rows, i)
      }
    }
    # the notes of the round of the audit of 2.0.3 (sC-01 within the gate, sC-09 the flags), where the
    # route still gives the measure (a row whose route a statistic beyond the gate emptied has its
    # [INVALID] above)
    if (length(.pn) != nrow(x)) next
    for (i in which(nzchar(.pn) & .pg %in% TRUE & !nzchar(.pc))) {
      for (.col in strsplit(.pn[i], " + ", fixed = TRUE)[[1]]) {
        if (.col %in% .psc_done[[i]]) next
        .psc_done[[i]] <- c(.psc_done[[i]], .col)
        .k <- which(.psc$row == i & .psc$col == .col)[1]
        .add_issue(i, if (.psc$kind[.k] == "flags") {
          .paired_sign_flags_msg(x, i, .col, .paired_sign_stats()$flag[
            match(sub("_(exp|nexp)$", "", .col), .paired_sign_stats()$stem)], "change")
        } else .paired_sign_small_msg(x, i, .col, .psc$t[.k]))
      }
    }
  }
  # The sign of a change statistic of one group against the change of its pre/post means (2.0.3,
  # lot 3, uC-01): .paired_sign_vs_means(), [UNUSUAL], data kept, under the measures its routes give.
  # Written here, after the routes, since the round of the audit of 2.0.3 (sC-10): where the reverse
  # flags differ, whether the pre/post means give an effect size is read on the frames of their routes
  .ps_msgs <- .paired_sign_vs_means(x, measure, pp_gives = .pp_gives, conf = .psc)
  for (i in which(lengths(.ps_msgs) > 0)) for (.m in .ps_msgs[[i]]) .add_issue(i, .m)
  if (length(.psc_rows)) {
    warning("On row(s) ", paste(sort(unique(.psc_rows)), collapse = ", "), ", the sign of a paired t, ",
            "or of a within-group d or g, disagrees with the mean change of the same group. One of ",
            "them is wrong, so these rows give no effect size from that statistic.", call. = FALSE)
  }
  # A significant rank test whose medians go the other way (the means are not read: yG-05, 2026-12-01)
  # (decision 3 of the maintainer, 2026-11-25): read on what the routes returned, under the
  # measures they give. The data are kept.
  .mw_sign <- .mann_whitney_sign_notes(res, x, measure)
  for (k in seq_len(nrow(.mw_sign))) .add_issue(.mw_sign$row[k], .mw_sign$note[k])
  # The ordered categories that give no effect, or that hold more participants than the group size
  # entered: written under the measures the entry gives, whatever the other inputs of the row give
  if (measure %in% .ordinal_measures()) {
    .ord_notes <- attr(.ordinal, "notes")
    for (i in which(lengths(.ord_notes) > 0)) for (.m in .ord_notes[[i]]) .add_issue(i, .m)
  }
  # The routes of a complete input that give the row no estimate of the measure requested, for a
  # cause the input names (a group of 2 under a g, a 2x2 table with an empty cell under r or z, a
  # partial correlation without degrees of freedom under zp, a null effect under nnt, a risk of
  # the exposed group outside 0 to 1): one record read by summary()'s guidance, and its notes
  # (interface I-N of the second correction round of the broad audit of 59f8bb0). These notes were
  # written by the input checks, before the routes, on a condition of the data that restated the
  # route's (gC-01, gC-02, gC-06, gG-02); they now read what each route returned.
  .no_est <- .no_estimate_record(
    res, x, measure, split_adjusted,
    single = vapply(within_group_list_L25, .frame_method, character(1)),
    # (the z of a Mann-Whitney test of the changes goes through the pooled kernel of the change
    # routes, which corrects each group by J(n - 1) under g)
    two = c(vapply(SMD_paired, .frame_method, character(1)),
            .frame_method(es_mann_whitney_z_change), .frame_method(es_mann_whitney_u_change),
            .frame_method(es_mann_whitney_pval_change)),
    bad_row = .method_bad_row, exp = exp, sum_withdrawn = .sum_duplicate)
  # (one note per row: the routes of one table, the 2x2 and the 2x2_sum, share theirs. An empty cell
  # is one property of one table, whichever of its writings a route read, the cells, the cases
  # beside the group sizes or the proportions: one note per row and scope, that of the first route,
  # the cells, where three notes said the same thing of three writings. The record keeps a line per
  # route, which the guidance reads.)
  .ne_key <- ifelse(.no_est$cause %in% "empty_cell_tetrachoric",
                    paste(.no_est$row, .no_est$scope, .no_est$cause, sep = "\r"),
                    paste(.no_est$row, .no_est$note, sep = "\r"))
  for (k in which(!duplicated(.ne_key))) {
    # (the note of a cause already written above from the same route, the sign contradiction of a
    # t of the changes, is not repeated)
    if (grepl(.no_est$note[k], validation$issues[.no_est$row[k]], fixed = TRUE)) next
    .add_issue(.no_est$row[k], .no_est$note[k])
  }
  # The refusals of the 2x2 reconstruction (interface I-2), said once, on the rows without an
  # estimate of the measure requested
  .fit_refused <- .or_rr_fit_refused(.fit_col$get(), res, measure, split_adjusted)
  class(res) <- "metaConvert"
  # the infinite cells kept under correct_inputs = FALSE, handed to the routes as NA (QH18)
  for (col in names(.inf_kept)) x[[col]][.inf_kept[[col]]$row] <- .inf_kept[[col]]$value
  attr(res, "raw_data") <- x
  attr(res, "exp") <- exp
  attr(res, "measure") <- measure
  attr(res, "split_adjusted") <- split_adjusted
  attr(res, "es_selected") <- es_selected
  attr(res, "format_adjusted") <- format_adjusted
  attr(res, "hierarchy") <- hierarchy
  attr(res, "hierarchy_supplied") <- hierarchy_supplied
  attr(res, "main_es") <- main_es
  flag_opts <- .default_flag_options()
  flag_opts[names(flag_options)] <- flag_options
  attr(res, "flag_options") <- flag_opts
  attr(res, "input_validation") <- validation$issues
  # rows where r_pre_post was defaulted (used by the summary flags)
  attr(res, "r_defaulted") <- .r_defaulted
  # the same for the exposed arm alone: the single-group routes read r_pre_post_exp only,
  # and a within-group row may carry an unrelated second arm
  attr(res, "r_defaulted_exp") <- .r_defaulted_exp & .v6_arms$exp
  # the groups whose pre-post correlation the user entered (and no input check set to missing), on each
  # row of the data: read by summary()'s E14 to tell an r typed equal to the default from the default
  # itself (interface I-G3 of the fourth round of the broad audit of 59f8bb0, eD-04). Not ANDed with the
  # groups that read r, unlike r_defaulted_exp.
  attr(res, "r_pre_post_entered") <- data.frame(exp = !.r_defaulted_exp, nexp = !.r_defaulted_nexp)
  attr(res, "pre_post_explicit") <- .pre_post_explicit
  # per row, the formula-option cells that could not be read ("" when none): such a row
  # gives no effect size (decision Q3), for summary()'s flags and guidance to name
  attr(res, "method_cell_unreadable") <- .method_bad_txt
  # every user value and what the route made of it (above; the name is that of the record of
  # the values without a usable standard error, which it extends)
  attr(res, "user_no_se") <- .uns
  # the refusals of the 2x2 reconstruction behind an odds ratio or a risk ratio (above)
  attr(res, "or_rr_fit_refused") <- .fit_refused
  # the routes of a complete input that give no estimate, with their cause and note (above)
  attr(res, "no_estimate") <- .no_est
  # the ratio es_from_logreg_t() read on each row of the data, "or" (reverse_or), "rr"
  # (reverse_rr) or NA: summary()'s checks read the direction flag the route read instead of
  # copying its rule (interface I-F2 of the third correction round of the broad audit of
  # 59f8bb0, fF-01). Absent on an object of an earlier version.
  .lr_read <- attr(es_logreg_t, "ratio_read")
  attr(res, "logreg_ratio_read") <- if (length(.lr_read) == nrow(x)) as.character(.lr_read) else
    rep(NA_character_, nrow(x))
  # whether the 2x2 table each phi or chi-square route rebuilt has an empty cell, on each row of
  # the data: TRUE or FALSE, NA where the route rebuilt no table. One column per route, named as
  # its info_used. summary()'s checks read the table the route used instead of rebuilding it
  # (interface I-G1 of the fourth correction round of the broad audit of 59f8bb0, eF-05, eF-06).
  # Absent on an object of an earlier version.
  .tec_read <- function(es) {
    v <- attr(es, "table_empty_cell")
    if (length(v) == nrow(x)) as.logical(v) else rep(NA, nrow(x))
  }
  # the |z| each route of a rank test read on each row of the data (NA where it gives no estimate),
  # one column per route, named as its info_used: summary()'s checks read whether the test is
  # significant there (.mann_whitney_significant(), decision 6 c of the maintainer, 2026-11-25).
  # Absent on an object of an earlier version.
  .abs_z_read <- function(es) {
    v <- attr(es, "abs_z")
    if (length(v) == nrow(x)) as.numeric(v) else rep(NA_real_, nrow(x))
  }
  attr(res, "mann_whitney_z") <- data.frame(
    mann_whitney_z = .abs_z_read(es_mann_whitney_z), mann_whitney_u = .abs_z_read(es_mann_whitney_u),
    mann_whitney_pval = .abs_z_read(es_mann_whitney_pval),
    mann_whitney_z_change = .abs_z_read(es_mann_whitney_z_change),
    mann_whitney_u_change = .abs_z_read(es_mann_whitney_u_change),
    mann_whitney_pval_change = .abs_z_read(es_mann_whitney_pval_change))
  attr(res, "table_empty_cell") <- data.frame(phi = .tec_read(es_phi),
                                              chisq = .tec_read(es_chisq),
                                              chisq_pval = .tec_read(es_chisq_pval),
                                              ordinal_counts = .tec_read(es_ordinal_counts))
  # the rows of the SE and CI routes of means, pre/post means and mean changes that the SD route
  # computed on the dispersions read in each cell (.mixed_dispersion(), above), and those SDs: a
  # check that calls such a route again calls the route that computed the row, on these SDs, not the
  # route of the frame on the raw columns (interface I-H1 of the fifth correction round of the broad
  # audit of 59f8bb0, dF-02, dF-04). `rows` has one logical column per spliced route, named as its
  # info_used, `sd` the six SD columns (NA where the row was not spliced), `computed_by` the route
  # that computed the rows of each spliced route. Absent on an object of an earlier version.
  # `n` (sixth correction round, cF-02, interface I-I1): the group sizes passed to the SD route on
  # the spliced rows, columns n_exp and n_nexp, NA elsewhere; a missing group completed from
  # n_sample where the row is reported under an SE route. A row spliced by two families takes the
  # first size a family gives (in the order of `sd`): a family gives a group's size only as
  # entered or completed by the same rule, so two families that both give one give the same.
  # Absent on an object of an earlier version: the readers then read n_exp and n_nexp.
  .mix_lab <- function(es) as.character(es$info_used[1])
  .mix_or <- function(...) {
    v <- list(...)
    out <- rep(NA_real_, nrow(x))
    for (vi in v) if (length(vi) == nrow(x)) out <- ifelse(is.na(out), vi, out)
    out
  }
  # the sizes a family passed to its SD route, on the rows it spliced (kind 2 or 3)
  .mix_n <- function(fam, arm) {
    v <- fam$n[[arm]]
    if (is.null(v)) NULL else ifelse(fam$kind %in% c(2L, 3L), v, NA_real_)
  }
  .mix_rows <- data.frame(.mix_ep$kind %in% 2L, .mix_ep$kind %in% 3L,
                          .mix_2g$kind %in% 2L, .mix_2g$kind %in% 3L,
                          .mix_chg$kind %in% 2L, .mix_chg$kind %in% 3L,
                          .mix_sg$kind %in% 2L, .mix_sg$kind %in% 3L)
  names(.mix_rows) <- c(.mix_lab(es_means_se_raw), .mix_lab(es_means_ci_raw),
                        .mix_lab(es_means_se_pre_post), .mix_lab(es_means_ci_pre_post),
                        .mix_lab(es_mean_change_se), .mix_lab(es_mean_change_ci),
                        .mix_lab(es_means_se_pp_sg), .mix_lab(es_means_ci_pp_sg))
  .mix_by <- c("means_sd", "means_sd", "means_sd_pre_post", "means_sd_pre_post",
               "mean_change_sd", "mean_change_sd",
               "means_sd_pre_post_single_group", "means_sd_pre_post_single_group")
  names(.mix_by) <- names(.mix_rows)
  attr(res, "mixed_dispersion") <- list(
    rows = .mix_rows,
    sd = data.frame(
      mean_sd_exp = .mix_or(.mix_ep$sd$end_exp, .mix_2g$sd$post_exp, .mix_sg$sd$post_exp),
      mean_sd_nexp = .mix_or(.mix_ep$sd$end_nexp, .mix_2g$sd$post_nexp),
      mean_pre_sd_exp = .mix_or(.mix_2g$sd$pre_exp, .mix_sg$sd$pre_exp),
      mean_pre_sd_nexp = .mix_or(.mix_2g$sd$pre_nexp),
      mean_change_sd_exp = .mix_or(.mix_chg$sd$chg_exp),
      mean_change_sd_nexp = .mix_or(.mix_chg$sd$chg_nexp)),
    computed_by = .mix_by,
    n = data.frame(
      n_exp = .mix_or(.mix_n(.mix_ep, "exp"), .mix_n(.mix_2g, "exp"), .mix_n(.mix_chg, "exp"),
                      .mix_n(.mix_sg, "exp")),
      n_nexp = .mix_or(.mix_n(.mix_ep, "nexp"), .mix_n(.mix_2g, "nexp"),
                       .mix_n(.mix_chg, "nexp"))))
  attr(res, "alpha_to_es") <- alpha_to_es
  attr(res, "omega_to_es") <- omega_to_es
  attr(res, "icc_to_es") <- icc_to_es
  attr(res, "icc_agreement_se") <- icc_agreement_se
  # Where a reliability SE is allowed to come from. Stored beside icc_agreement_se so
  # summary() can see it: which columns a row still needs (the `guidance` output)
  # depends on it -- under omega_se_source = "closed_form" an SE-less omega is missing
  # n_sample, under the default "reported" it is missing omega_se, and naming the wrong
  # one sends the user after a statistic that route cannot use.
  attr(res, "alpha_se_source") <- alpha_se_source
  attr(res, "omega_se_source") <- omega_se_source
  attr(res, "prop_to_es") <- prop_to_es
  # the SEM's analysis scale (summary() names it; sem_backtransform() needs it) and df rule
  attr(res, "sem_to_es") <- sem_to_es
  attr(res, "sem_df") <- sem_df
  # standardizer used by the pre/post routes (drives the E6/E7 mixing flags)
  attr(res, "pre_post_to_smd") <- pre_post_to_smd
  # the rows whose mean changes summary() reads before their pre/post means (QH6)
  attr(res, "prefer_change") <- .prefer_change_record(
    x, measure,
    # (the t and F that compare the changes of the two groups are statistics of the change, and
    # read no correlation under morris_dz)
    # Only the routes the hierarchy holds (.within_hier; the round r of 2.0.3, the sister of rA-01):
    # under d or g a row whose only pre/post means were those of the exposed group was marked by the
    # single-group route, and its mean change p-value took the place of the paired t (fE-02)
    change = c(if (!.within_hier) c(md_paired_list_L14, change_t_list_L33, md_change_list_L36, change_d_list_L35),
               if (.within_hier) within_group_list_L25[c("es_mean_change_sg", "es_mean_change_se_sg",
                                                         "es_mean_change_ci_sg", "es_mean_change_pval_sg")]),
    prepost = c(if (!.within_hier) means_paired_list_L15,
                if (.within_hier) within_group_list_L25[c("es_means_pp_sg", "es_means_se_pp_sg",
                                                          "es_means_ci_pp_sg")]))
  # Which transform each route put in the `z` column. Since C-10 (audit 2026-11-02) every
  # route gives Fisher's atanh(r) of its own correlation, the SMD family included (metafor
  # ZBIS under smd_to_cor = "viechtbauer"), so the E8 mixing flag that reads this attribute
  # is kept as a guard. Derived from the frames themselves rather than from a list of
  # route names. See .z_transform_by_route().
  attr(res, "z_transform") <- .z_transform_by_route(res)
  attr(res, "pool_sd") <- pool_sd
  # per-row endpoint-SMD standardizer ("pooled"/"control"/"control_robust"),
  # used by the summary A6 CI-width check (Glass CIs are on qt(.975, n_nexp-1))
  attr(res, "smd_denom_used") <- .normalize_smd_denom(x[, "smd_denom"])
  # Conversion-formula choices, recorded so es_formulas() can re-run the
  # conversion under each alternative formula without the user restating the call.
  attr(res, "conversion_args") <- list(
    table_2x2_to_cor = table_2x2_to_cor, rr_to_or = rr_to_or, or_to_rr = or_to_rr,
    or_to_cor = or_to_cor, smd_to_cor = smd_to_cor, smd_var = smd_var,
    smd_denom = smd_denom, pre_post_to_smd = pre_post_to_smd,
    r_pre_post = r_pre_post[1], cor_to_smd = cor_to_smd, unit_type = unit_type,
    yates_chisq = yates_chisq, pool_sd = pool_sd, prop_to_es = prop_to_es,
    alpha_to_es = alpha_to_es, omega_to_es = omega_to_es, icc_to_es = icc_to_es,
    # Where a reliability SE comes from is part of the analysis es_formulas() has to
    # reproduce: without these three, a re-run silently reverts to the defaults and
    # prints standard errors the user deliberately refused (alpha_se_source =
    # "reported", omega_se_source = "reported", icc_agreement_se = "drop" all exist to
    # leave a row visible but unpooled).
    alpha_se_source = alpha_se_source, omega_se_source = omega_se_source,
    icc_agreement_se = icc_agreement_se,
    sem_to_es = sem_to_es, sem_df = sem_df,
    # the estimator of the means recreated from medians (es_formulas() varies it)
    med_to_mean = med_to_mean,
    max_asymmetry = max_asymmetry, correct_inputs = correct_inputs,
    selection_auto = selection_auto
  )
  return(res)
}
# x_save2 = x; list_df = df_es; ordering = ordering_crude; digits = digits;
# suffix = "_crude"; measure = measure
#
# x = dat; exp = TRUE; es_selected = "hierarchy"
# split_adjusted = TRUE; measure = "d_to_or, smd_to
# hierarchy = "means_sd"#hierarchy#"user_input_crude"
# digits = 3
# x$user_es_measure_crude = "ROR"
# x$user_es_measure_adj = "MOR"
# x$split_adjustedusted = x$se_adjusted = 2
# load_all(); View(convert_df(df.haza));


# x = dat
# measure = "d"
# main_es = TRUE
# split_adjusted = TRUE
# format_adjusted = "wide"
# verbose = TRUE
# es_selected = "hierarchy"
# phi_to_cor = "tetrachoric";
# chisq_to_cor = "tetrachoric";
# rr_to_or = "metaumbrella"
# or_to_rr = "metaumbrella_cases"
# or_to_cor = "bonett"
# cor_to_smd = "cooper"
# table_2x2_to_cor = "lipsey"
# yates_chisq = FALSE
# smd_to_cor = "viechtbauer"
# pre_post_to_smd = "morris"
# unit_type = "raw_scale"
# hierarchy = "rr_se"
# start_time <- Sys.time()
# end_time <- Sys.time()
# end_time - start_time

# ---- The refusals of the 2x2 reconstruction (interface I-2 of the audit of 2026-11-15) -----
#
# The OR and RR routes, the user routes included (.mcv_remap_rows()), signal each refusal of the
# table behind a printed ratio as an mcv_row_warning whose record has kind "or_rr_fit" (row,
# route, direction, method, cause; R/internal_or_rr_fit.R). convert_df() keeps them while the
# routes run, then .or_rr_fit_refused() writes one warning per direction, formula and cause, on
# the rows that no route gives the measure requested, naming the route of each row by its method
# name. Before, each route warned on its own rows, "The risk ratio is returned as NA" on rows
# whose risk ratio summary() took from the 2x2 cells, and under measures that do not read the
# converted ratio (jI-07); the user routes named the rank of the row among those of its type
# (jC-04).
.fit_refusal_collector <- function() {
  kept <- list()
  list(
    handler = function(w) {
      rec <- w$record
      if (is.data.frame(rec) && nrow(rec) && "kind" %in% names(rec) &&
          all(rec$kind %in% "or_rr_fit")) {
        kept[[length(kept) + 1L]] <<- list(rec = rec, build = w$build)
        invokeRestart("muffleWarning")
      }
    },
    get = function() kept)
}

# The method name of a route, as info_used and the hierarchy name it ("es_from_or_ci" ->
# "or_ci"); the user routes give theirs ("user_input_crude").
.fit_route_name <- function(route) {
  route <- as.character(route)
  ifelse(is.na(route), NA_character_, sub("^es_from_", "", route))
}

# `kept`: the refusals .fit_refusal_collector() kept; `frames`: the routes of the hierarchy, after
# the rows of an unreadable formula cell were blanked. The scope of a route is that summary()
# gives it (a name holding "adj" or "ancova" is adjusted); under split_adjusted = FALSE every route
# competes for a row. Returns every refusal, one line per row, route, direction, formula and cause
# (0 lines when none): attr(<metaConvert>, "or_rr_fit_refused"), which summary()'s guidance reads.
.or_rr_fit_refused <- function(kept, frames, measure, split_adjusted) {
  # (`detail`: NA, or "read" where a table read by its exact interval gives the values back and
  # other, unread tables cannot be ruled out; set by the reconstruction, read by the guidance,
  # second correction round of the broad audit, gA-01, L1's handoff)
  empty <- data.frame(row = integer(0), scope = character(0), route = character(0),
                      direction = character(0), method = character(0), cause = character(0),
                      detail = character(0), stringsAsFactors = FALSE)
  if (!length(kept)) return(empty)
  refs <- do.call(rbind, lapply(seq_along(kept), function(i) {
    r <- kept[[i]]$rec
    col <- function(nm) if (nm %in% names(r)) as.character(r[[nm]]) else rep(NA_character_, nrow(r))
    data.frame(row = as.integer(r$row), route = .fit_route_name(col("route")),
               direction = col("direction"), method = col("method"), cause = col("cause"),
               detail = col("detail"), .k = i, stringsAsFactors = FALSE)
  }))
  refs$scope <- .route_scope(refs$route)
  refs <- refs[!duplicated(refs[c("row", "route", "direction", "method", "cause")]), , drop = FALSE]
  # which rows some route gives the measure requested, per scope, as summary() reads it (an NNT
  # may stand without its standard error): the reading the record of the inputs without an
  # estimate makes too (R/internal_no_estimate.R)
  has <- .rows_with_estimate(frames, measure)
  est <- .has_estimate_at(has, refs$row, refs$scope, split_adjusted)
  say <- refs[!est, , drop = FALSE]
  rows_txt <- function(r) {
    r <- sort(unique(r))
    paste0(if (length(r) == 1L) "row " else "rows ", paste(r, collapse = ", "))
  }
  for (g in unique(paste(say$direction, say$method, say$cause, sep = "\r"))) {
    s <- say[paste(say$direction, say$method, say$cause, sep = "\r") == g, , drop = FALSE]
    # One warning per direction, formula and cause, unless the refusals of the group do not
    # say the same thing of the same rows (the refusal of a value read from its standard error
    # adds a sentence, a rotation names its margins): then one per text.
    rows <- sort(unique(s$row))
    txt <- vapply(unique(s$.k), function(k) kept[[k]]$build(rows), character(1))
    for (t in unique(txt)) {
      st <- s[s$.k %in% unique(s$.k)[txt == t], , drop = FALSE]
      msg <- kept[[st$.k[1]]]$build(sort(unique(st$row)))
      by_route <- vapply(unique(st$route), function(rt) {
        sprintf("'%s' (%s)", rt, rows_txt(st$row[st$route == rt]))
      }, character(1))
      warning(paste0(msg, " Route", if (length(by_route) > 1L) "s" else "", ": ",
                     paste(by_route, collapse = ", "), "."), call. = FALSE)
    }
  }
  out <- refs[c("row", "scope", "route", "direction", "method", "cause", "detail")]
  rownames(out) <- NULL
  out
}

.prefer_change_record <- function(x, measure, change, prepost) {
  # The rows whose mean changes are read before their pre/post means (maintainer, QH6 of the
  # broad audit of 59f8bb0, hE-04). A mean change with its SD, SE, interval or p-value gives the
  # standard error of a mean difference without any pre-post correlation, where the pre/post
  # means rebuild the SD of the change with an r the row rarely states (0.8 by default): with the
  # study's own r the two give the same standard error, with another r the mean change is the
  # study's own figure. Under md and mdw on every row. Under d, g, dw and gw on the rows whose
  # standardizer is morris_dz, the SD of the change: under the other standardizers the change
  # route reads r in the point estimate (d_rm) and the pre/post route only in its variance.
  # summary() reads it under es_selected = "auto" and for the routes a user hierarchy does not
  # name (.change_first()). `change`, `prepost`: the frames of the two families of routes.
  rows <- if (measure %in% c("md", "mdw")) {
    rep(TRUE, nrow(x))
  } else if (measure %in% c("d", "g", "dw", "gw") && "pre_post_to_smd" %in% colnames(x)) {
    as.character(x[, "pre_post_to_smd"]) %in% "morris_dz"
  } else rep(FALSE, nrow(x))
  # Only the rows that give both: a pre/post means route AND a mean change route give the measure
  # requested (an estimate and its SE, as summary() reads them, .frame_gives()). .change_first()
  # moves the change routes before every route between them and the first pre/post route (the
  # paired t, d, g and F of the study), so on a row without pre/post means the order of the change
  # routes and of the paired statistics changed with no pre/post route to rank them against, and a
  # change p-value of 0.001 took the place of the paired t (fE-02 of the verification of
  # 2026-11-22, interface I-F6). Both families are crude routes.
  gives_any <- function(frames) {
    out <- rep(FALSE, nrow(x))
    for (fr in frames) if (is.data.frame(fr) && nrow(fr) == nrow(x)) out <- out | .frame_gives(fr, measure)
    out
  }
  if (any(rows)) rows <- rows & gives_any(change) & gives_any(prepost)
  list(rows = rows,
       change = unname(vapply(change, .frame_method, character(1))),
       prepost = unname(vapply(prepost, .frame_method, character(1))))
}

# The ordering of a row whose mean changes come first (attr(, "prefer_change"), QH6): the change
# routes are moved just before the first pre/post means route, among the routes after the first
# `n_fixed`, those a user hierarchy names (always tried first, in the user's order).
.change_first <- function(ord, pc, n_fixed = 0L) {
  if (is.null(pc) || !any(pc$rows %in% TRUE)) return(ord)
  fixed <- ord[seq_len(min(n_fixed, length(ord)))]
  rest <- ord[!ord %in% fixed]
  ch <- rest[rest %in% pc$change]
  pp <- rest[rest %in% pc$prepost]
  if (!length(ch) || !length(pp)) return(ord)
  rest <- rest[!rest %in% ch]
  c(fixed, append(rest, ch, after = match(pp[1], rest) - 1L))
}

# The note of a cohen_d, hedges_g or cohen_d_adj row read as two groups of n_sample / 2
# (maintainer's answer QJ11 of 2026-11-16, audit jA-11): the standard error, and under r and z
# the correlation too, assume two equal groups, which the note of the same value entered by the
# user already said (Q6). On a row the route gives the measure requested, from the attribute the
# route sets (attr(, "arms_from_n_sample"), see .smd_native_arms()). `frames`: the route frames as
# returned, named by the column the note quotes (the user frames since QH1 of the broad audit of
# 59f8bb0: a d or g entered with its standard error, under r and z); `hier`: the routes of the
# hierarchy (a route outside it gives nothing).
.native_split_notes <- function(frames, hier, measure) {
  out <- data.frame(row = integer(0), note = character(0), stringsAsFactors = FALSE)
  in_hier <- vapply(hier, function(fr) as.character(unique(fr$info_used)[1]), character(1))
  for (col in names(frames)) {
    fr <- frames[[col]]
    split <- attr(fr, "arms_from_n_sample")
    # a frame is found in the hierarchy by the route it is (its info_used), quoted by its column
    k <- match(as.character(unique(fr$info_used)[1]), in_hier)
    # A d or g the user entered with its own standard error (QH1 of the broad audit of
    # 59f8bb0, hB-06): only the correlation converted from it assumes the split, so the note is
    # written under r and z only
    user <- grepl("^user_es_", col)
    if (user && !measure %in% c("r", "z")) next
    if (is.null(split) || !any(split %in% TRUE) || is.na(k)) next
    v <- suppressWarnings(.extract_es(hier[[k]], measure, exp = FALSE))
    ok <- split %in% TRUE & is.finite(suppressWarnings(as.numeric(v$value))) &
      is.finite(suppressWarnings(as.numeric(v$se_value)))
    if (!any(ok)) next
    if (user) {
      out <- rbind(out, data.frame(row = which(ok), note = paste0(
        "[INFO] '", col, "' is read with 'n_sample' alone: the correlation converted from it ",
        "assumes two groups of n_sample / 2 - enter 'n_exp' and 'n_nexp' if the study reports them"),
        stringsAsFactors = FALSE))
      next
    }
    what <- if (measure %in% c("r", "z")) {
      "its standard error and the correlation converted from it assume"
    } else "its standard error assumes"
    out <- rbind(out, data.frame(row = which(ok), note = paste0(
      "[INFO] '", col, "' is read with 'n_sample' alone: ", what, " two groups of n_sample / 2, ",
      "the smallest standard error this total allows - enter 'n_exp' and 'n_nexp' if the ",
      "study reports them"), stringsAsFactors = FALSE))
  }
  out
}
