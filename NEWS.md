# metaConvert 2.0.1
- New measures: McDonald's omega (`measure = "omega"`) and the standard error of measurement (`measure = "sem"`)
- New functions for reliability and measurement-error meta-analyses: `es_from_omega()`, `es_from_sem()`, `es_from_sdc()`, `es_from_sd_diff()`, `es_from_sd_reliability()`, `reliability_backtransform()`, `reliability_heterogeneity()`, `sem_backtransform()`, `sdc_mic_probability()`, `alpha_stratified()` and `reliability_caliper()`; and `es_formulas()`, which shows how much an effect size depends on the conversion formula
- `summary(flags = TRUE)` checks the input data and the computed effect sizes for many more errors, and raises fewer false alarms on correct data
- A standard error of zero, entered as such or implied by a confidence interval whose two bounds are equal or by a correlation of exactly 1 or -1, is flagged as invalid in every input column and set to missing before pooling
- New checks flag the standard error of an odds or hazard ratio below the smallest value a comparison of two groups allows given its events or participants, results identical between two studies (the same effect size and confidence interval, or the same 2x2 table), and a reported confidence interval bound outside the range of its measure
- A within-group effect entered by the user (dw, gw, mdw) is compared with what the pre/post means and SDs of its row allow for any usual standardizer and pre-post correlation, and with the convention the other rows of its pool follow, not with the effect computed at an assumed correlation; a confidence interval that treats the two time points as independent groups is flagged; two methods of a row whose standard errors differ by a factor of two or more are flagged; confidence intervals are compared only when the estimates differ by a minimum amount, and the message says when one of the two estimates is converted from a median; a large within-group SMD is not flagged by default (`smd_within_max`)
- On a within-group row that reports a statistic of its change (the SD, standard error or confidence interval of the mean change, a paired t, F or p-value, or a within-group d or g) beside the pre and post SDs, the pre-post correlation these data imply is read: a statistic that no correlation can produce is flagged, the correlation of the row is given so that it can be entered in `r_pre_post_exp`, and the methods of the row are no longer reported as discordant when they differ only by the correlation assumed
- Means are converted when they report different kinds of dispersion (an SD at one time point or in one group, an SE or a 95% CI at the other), and a 2x2 table is kept when a group size differs from the sum of its two cells by at most 2 participants or 2%
- A within-group Cohen's d or Hedges' g reported by a study is read from new input columns (`paired_d_exp`, `paired_g_exp` and, for a second group, `paired_d_nexp`, `paired_g_nexp`) by `es_from_paired_d()`, `es_from_paired_g()`, `es_from_paired_d_single_group()` and `es_from_paired_g_single_group()`; the column `paired_d_type` states how the value was standardized (`"change_score"` or `"raw_score"`) and has no default; a `cohen_d` or `hedges_g` entered under a within-group measure is reported as not read
- Several conversions were corrected, so some results obtained with 2.0.0 change (among others: odds ratio to risk ratio conversions, pre/post and paired standard errors, confidence intervals of correlations, the standard error of Fisher's z for a Spearman correlation, 2x2 tables with an empty cell, p-values of 0 or above 1, `pool_arms()`). Re-run analyses made with version 2.0.0
- The default `or_to_cor` of `es_from_or_se()`, `es_from_user_crude()` and `es_from_user_adj()` is now `"bonett"`, as in `convert_df()`: the correlations returned by direct calls to these functions change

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
