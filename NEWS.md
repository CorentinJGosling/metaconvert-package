# metaConvert (development version)
- Checked change statistics, entered SEs of d or g, and ANCOVA results against their means
- Named the adjusted statistics left unused without cov_outcome_r, and added cov_ancova_f and cov_ancova_t
- Added inputs for adjusted results with unadjusted SDs, and for ordered categories (see es_from_ordinal_counts())
- Flagged a baseline mean and SD repeated at the end point, and copied lines (outcome_id)
- Added review_flags(), the rows to check in order, and compare_sources(), one trial across meta-analyses
- Added alerts on asymmetric intervals, narrow SEs, disagreeing values, other units and lost decimal points
- Fewer alerts on small gaps, rare events, small crossover trials, large cohorts and inverted ratios

# metaConvert 2.0.3
- Fewer false alarms on correct pre/post rows, and new checks of mean changes and SDs
- Flagged signs opposing most of a pool, sparing sign conventions and tables without events
- A paired t, d or g clearly contradicting its group's mean change gives no estimate
- Now requires R 4.0.0 or later and metafor 4.8-0 or later
- data_extraction_sheet(), see_input_data() and compare_df() replace an existing file only with overwrite = TRUE
- Correlation, regression, odds ratio and user input functions called directly refuse a group exceeding n_sample
- Corrected help pages and vignettes where the code contradicted them, and shortened their sentences

# metaConvert 2.0.2
- Added input columns for a d, g, mean difference, Mann-Whitney U or p-value comparing changes
- Added reverse_user_es_crude and reverse_user_es_adj to reverse an effect size entered by the user
- Improved the checks of summary() by using the group sizes of each conversion method
- Improved the checks comparing the effect sizes that different methods give for one row
- Improved the guidance of summary() for rows where adding columns would give no estimate
- Rewrote the help pages and the Psychometrics vignette in plainer language
- Changed the conversion functions called directly to refuse numbers given as text or factors

# metaConvert 2.0.1
- Added McDonald's omega, the standard error of measurement and functions for reliability meta-analyses
- Added es_formulas() to show how each effect size depends on the conversion formula
- Added inputs for paired d or g, t or F of changes and Mann-Whitney tests
- Extended the automated checks of summary() to detect more errors with fewer false alarms
- Labels and options now ignore case and spaces and accept usual names of measures
- Corrected several conversions and updated means from medians, so results can differ from 2.0.0
- Removed the reverse_*_pval columns and changed the argument order of es_from_pearson_r() and es_from_fisher_z()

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
