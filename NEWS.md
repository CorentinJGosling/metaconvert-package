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
- `es_from_pearson_r()` takes `n_sample` as its second argument, as `es_from_spearman_rho()` does, and the correlation, regression and user routes warn when `sd_iv` or `unit_increase_iv` is given but not used. An odds ratio or a risk ratio printed with a different number of decimals on each value, or to significant digits, now gives its 2x2 table back, and a study too large for this reconstruction gives no converted ratio, with a warning, while the other rows keep their estimates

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
