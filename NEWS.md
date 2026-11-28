# metaConvert 2.0.1
- Added McDonald's omega (`measure = "omega"`) and the standard error of measurement (`measure = "sem"`), with functions for reliability and measurement-error meta-analyses (`es_from_omega()`, `es_from_sem()`, `reliability_backtransform()`, `reliability_heterogeneity()`, `sem_backtransform()` and others)
- Added `es_formulas()`, which shows how much each effect size depends on the choice of conversion formula
- Added input columns for a within-group Cohen's d or Hedges' g reported by a study (`paired_d_exp`, `paired_g_exp`, `paired_d_nexp`, `paired_g_nexp`), with `paired_d_type` to say how it was standardized
- `summary(flags = TRUE)` detects more errors and raises fewer false alarms. Among the new checks: standard errors of zero, results or summary statistics identical between two studies of one meta-analysis, standard errors too small for the number of events or for two independent groups, standard deviations too small for their meta-analysis or too large for the possible range of the score (optional columns `score_min_possible`, `score_max_possible` and `instrument`), and within-group effects that the pre/post means and SDs cannot reproduce. On within-group rows, the flags give the pre-post correlation implied by the data, and on two-group pre/post rows the effect under both settings of `pool_sd` when they disagree
- Means are now converted when the groups or time points report different kinds of dispersion (SD, SE or CI)
- Means recreated from a median with quartiles or a range now use the estimators of Luo et al. (2018), as the meta package does; `med_to_mean = "wan"` keeps the previous formulas
- Labels and options are read more strictly: case, spaces and word order are ignored, and usual names such as "odds ratio" or "two-way random, average measures" are recognised. A measure label or a formula cell that cannot be read gives no effect size for its row, with a warning that names it; a type label that cannot be read, such as an `icc_type`, is flagged and its default is used. An ICC label that gives the number of measurements, such as "ICC(2,3)", supplies it when `n_measurements` is missing
- Corrected several conversions, including odds ratio to risk ratio, pre/post and paired standard errors, intervals of correlations, the Mathur conversion of a correlation, the z of a standardized mean difference, the `fisher_tf` standard error of a consistency ICC, negative phi coefficients, 2x2 tables with an empty cell, `compute_sem()` with an average-measures ICC and `pool_arms()`, which no longer pools rows given different direction flags. A 2x2 table rebuilt from an odds ratio or a risk ratio and two margins must give back the values entered, and no ratio is returned, with a warning, when no table does or when those that do disagree. A group size of 0 or fewer, or a negative count, is treated as missing by every effect size function. A Cohen's d, Hedges' g or correlation entered as a user value without a standard error or interval gets the standard error that the matching input column (`cohen_d`, `hedges_g`, `pearson_r`) gives from the sample sizes, with a note saying so; a within-group value without one gives no estimate. The columns `cohen_d`, `hedges_g` and `cohen_d_adj` also read `n_sample` when the group sizes are not reported, and an adjusted correlation entered without a standard error beside `n_cov_ancova` gets the standard error of a partial correlation. A median, quartiles or range out of order now give no estimate. A user value entered as a proportion, a partial correlation, a variability ratio or a reliability coefficient now enters only an analysis of that measure. Some results differ from version 2.0.0, so re-run analyses made with it
- The default `or_to_cor` of `es_from_or_se()`, `es_from_user_crude()` and `es_from_user_adj()` is now `"bonett"`, as in `convert_df()`
- `es_from_pearson_r()` and `es_from_fisher_z()` take their arguments in the order of `es_from_spearman_rho()`, with `n_sample` second, and the correlation, regression and user routes warn when `sd_iv` or `unit_increase_iv` is given but not used. An odds ratio or a risk ratio printed with a different number of decimals on each value, or to significant digits, now gives its 2x2 table back, and a study too large for this reconstruction gives no converted ratio, with a warning, while the other rows keep their estimates
- One rule completes the group sizes and the numbers of cases and controls of a 2x2 table on every binary route, so a total that is not the sum of the two groups leaves the odds ratio and the risk ratio unchanged. An adjusted mean difference entered by the user is standardized as the ANCOVA columns are, a logistic regression statistic outranks an odds ratio alone, a mean difference reported with its standard error needs no group sizes, and a complete row that gives no effect size says why in its flags and guidance
- Options are matched in full, not by abbreviation, and logical arguments must be TRUE or FALSE. Under `pool_arms(method = "split")` each row is read as entered, and a warning names the values of the shared arm that a row leaves empty. `pool_arms()` reads a group size missing beside `n_sample` as `n_sample` minus the other group, before pooling or splitting, unless a row of the study, a row marked in `discard` included, shows `n_sample` to be the total of a larger trial, gives another size of the shared arm or, with pooling, reads another one. `pool_arms(method = "pool")` pools arms that give different kinds of dispersion for one mean (an SD, an SE or a confidence interval) when every arm gives one, the SD of each read as `convert_df()` reads a row of mixed dispersions, and it does not read an interval that is inverted or does not contain its mean. Under `smd_denom = "glass_robust"` the standard error of Glass's delta follows Bonett (2008). An SD of 0 is kept only beside equal quartiles or an equal range of the same group, when every value given for that group, its mean and median included, is that value
- The p-value and Wald statistic of an odds ratio, a risk ratio, a risk difference or a regression coefficient take the direction flag of their estimate (`reverse_or`, `reverse_rr`, `reverse_rd`, `reverse_linreg_b`), and `reverse_or_pval`, `reverse_rr_pval`, `reverse_rd_pval`, `reverse_linreg_b_pval` and `reverse_logreg_t` are removed from the input columns and from the arguments of the effect size functions. A mean change with its dispersion is used before the pre/post means for a mean difference, the five-number summary before the quartiles alone, a blank number of regression covariates is 0, and `convert_df()` never uses an infinite input. An endpoint estimate and a change estimate, or a mean and a median, are compared for the difference chance gives between them, and a mean difference is checked in standard deviations. Within one row, the checks of range and overlap between methods that estimate the same thing do not compare a binary method with a continuous one. Two means rebuilt from the medians of one row are never said to differ in direction, their estimates are compared only for a mean difference and only when their intervals do not overlap at all, and under a mean difference their standard errors are compared only when they differ more than threefold. Under `pre_post_to_smd = "morris_dz"` (a change standardized by the SD of the change), a change estimate is brought to the SD of the scores, when the row gives a plausible pre-post correlation, before it is compared with an endpoint estimate, and a mean change that is not the difference of its pre/post means is flagged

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
- Improved the checks for the 95% CI asymmetry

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
