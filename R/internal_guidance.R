################### es guidance ###################

#' mapping of methods to their required input columns
#' @param omega_se_source the active `omega_se_source`. Only the omega entry depends on
#'   it: the closed form needs `n_sample` and `n_items`, the reported route cannot use them.
#' @return named list of lists with $specific and $shared
#' @noRd
.method_required_columns <- function(omega_se_source = "reported") {
  list(
    # smd
    cohen_d = list(
      specific = c("cohen_d"),
      shared   = c("n_exp", "n_nexp")
    ),
    hedges_g = list(
      specific = c("hedges_g"),
      shared   = c("n_exp", "n_nexp")
    ),
    cohen_d_adj = list(
      specific = c("cohen_d_adj"),
      shared   = c("n_exp", "n_nexp", "n_cov_ancova", "cov_outcome_r")
    ),

    # or
    # es_from_or() reconstructs the table from the CASE margin, not from the arm sizes:
    # adding n_exp + n_nexp to a bare OR yields no effect size, so guidance that named
    # them sent the reader somewhere that cannot work.
    or = list(
      specific = list(c("or", "logor")),
      shared   = c("n_cases", "n_controls")
    ),
    or_se = list(
      specific = list(c("or", "logor"), "logor_se"),
      shared   = character(0)
    ),
    or_ci = list(
      specific = list(c("or", "logor"), c("or_ci_lo", "logor_ci_lo"), c("or_ci_up", "logor_ci_up")),
      shared   = character(0)
    ),
    # The p-value and Wald-statistic routes read no sample size for their own measure
    # (logor_se = |log(OR) / z|); the sample sizes that Hedges' J needs under g / gw are
    # added for every OR route in .add_es_guidance() (audit 2026-10-07).
    or_pval = list(
      specific = list(c("or", "logor"), "or_pval"),
      shared   = character(0)
    ),
    logreg_t = list(
      specific = list(c("or", "logor", "rr", "logrr"), "logreg_t"),
      shared   = character(0)
    ),

    # correlation
    pearson_r = list(
      specific = c("pearson_r"),
      shared   = c("n_sample")
    ),
    fisher_z = list(
      specific = c("fisher_z"),
      shared   = c("n_sample")
    ),

    # means
    means_sd = list(
      specific = c("mean_exp", "mean_sd_exp", "mean_nexp", "mean_sd_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    means_se = list(
      specific = c("mean_exp", "mean_se_exp", "mean_nexp", "mean_se_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    means_ci = list(
      specific = c("mean_exp", "mean_ci_lo_exp", "mean_ci_up_exp",
                    "mean_nexp", "mean_ci_lo_nexp", "mean_ci_up_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    means_sd_pooled = list(
      specific = c("mean_exp", "mean_nexp", "mean_sd_pooled"),
      shared   = c("n_exp", "n_nexp")
    ),

    # means from plot
    # each arm needs one error bar of any type: the first name of each alternative
    # set is what the message asks for, so it reads "add 'plot_mean_sd_up_exp'"
    # (AUDIT-2026-09-07 minor: the guidance named no bar column, and following it
    # exactly still gave es = NA)
    means_plot = list(
      specific = list("plot_mean_exp", "plot_mean_nexp",
                      c("plot_mean_sd_up_exp", "plot_mean_sd_lo_exp", "plot_mean_se_up_exp",
                        "plot_mean_se_lo_exp", "plot_mean_ci_up_exp", "plot_mean_ci_lo_exp"),
                      c("plot_mean_sd_up_nexp", "plot_mean_sd_lo_nexp", "plot_mean_se_up_nexp",
                        "plot_mean_se_lo_nexp", "plot_mean_ci_up_nexp", "plot_mean_ci_lo_nexp")),
      shared   = c("n_exp", "n_nexp")
    ),

    # pre-post means
    means_sd_pre_post = list(
      specific = c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_sd_exp",
                    "mean_pre_nexp", "mean_nexp", "mean_pre_sd_nexp", "mean_sd_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    means_se_pre_post = list(
      specific = c("mean_pre_exp", "mean_exp", "mean_pre_se_exp", "mean_se_exp",
                    "mean_pre_nexp", "mean_nexp", "mean_pre_se_nexp", "mean_se_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    means_ci_pre_post = list(
      specific = c("mean_pre_exp", "mean_exp",
                    "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
                    "mean_ci_lo_exp", "mean_ci_up_exp",
                    "mean_pre_nexp", "mean_nexp",
                    "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp",
                    "mean_ci_lo_nexp", "mean_ci_up_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),

    # mean change
    mean_change_sd = list(
      specific = c("mean_change_exp", "mean_change_sd_exp",
                    "mean_change_nexp", "mean_change_sd_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    mean_change_se = list(
      specific = c("mean_change_exp", "mean_change_se_exp",
                    "mean_change_nexp", "mean_change_se_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    mean_change_ci = list(
      specific = c("mean_change_exp",
                    "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
                    "mean_change_nexp",
                    "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    mean_change_pval = list(
      specific = c("mean_change_exp", "mean_change_pval_exp",
                    "mean_change_nexp", "mean_change_pval_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),

    # paired statistics
    paired_t = list(
      specific = c("paired_t_exp", "paired_t_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    paired_t_pval = list(
      specific = c("paired_t_pval_exp", "paired_t_pval_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    paired_f = list(
      specific = c("paired_f_exp", "paired_f_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    paired_f_pval = list(
      specific = c("paired_f_pval_exp", "paired_f_pval_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    # A within-group d or g reported by the study. paired_d_type (how the value was
    # standardized) is required and has no default: listed as "shared", a row that
    # carries the value and its sample size reads "[complete input]: only add
    # 'paired_d_type'", which is the one thing it lacks.
    paired_d = list(
      specific = c("paired_d_exp", "paired_d_nexp"),
      shared   = c("n_exp", "n_nexp", "paired_d_type")
    ),
    paired_g = list(
      specific = c("paired_g_exp", "paired_g_nexp"),
      shared   = c("n_exp", "n_nexp", "paired_d_type")
    ),

    # anova / student t
    student_t = list(
      specific = c("student_t"),
      shared   = c("n_exp", "n_nexp")
    ),
    student_t_pval = list(
      specific = c("student_t_pval"),
      shared   = c("n_exp", "n_nexp")
    ),
    anova_f = list(
      specific = c("anova_f"),
      shared   = c("n_exp", "n_nexp")
    ),
    anova_f_pval = list(
      specific = c("anova_f_pval"),
      shared   = c("n_exp", "n_nexp")
    ),
    etasq = list(
      specific = c("etasq"),
      shared   = c("n_exp", "n_nexp")
    ),
    etasq_adj = list(
      specific = c("etasq_adj"),
      shared   = c("n_exp", "n_nexp", "n_cov_ancova", "cov_outcome_r")
    ),
    pt_bis_r = list(
      specific = c("pt_bis_r"),
      shared   = c("n_exp", "n_nexp")
    ),
    pt_bis_r_pval = list(
      specific = c("pt_bis_r_pval"),
      shared   = c("n_exp", "n_nexp")
    ),

    # mean difference
    md_sd = list(
      specific = c("md", "md_sd"),
      shared   = c("n_exp", "n_nexp")
    ),
    md_se = list(
      specific = c("md", "md_se"),
      shared   = c("n_exp", "n_nexp")
    ),
    md_ci = list(
      specific = c("md", "md_ci_lo", "md_ci_up"),
      shared   = c("n_exp", "n_nexp")
    ),
    md_pval = list(
      specific = c("md", "md_pval"),
      shared   = c("n_exp", "n_nexp")
    ),

    # medians
    med_quarts = list(
      specific = c("q1_exp", "med_exp", "q3_exp",
                    "q1_nexp", "med_nexp", "q3_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    med_min_max = list(
      specific = c("min_exp", "med_exp", "max_exp",
                    "min_nexp", "med_nexp", "max_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    med_min_max_quarts = list(
      specific = c("min_exp", "q1_exp", "med_exp", "q3_exp", "max_exp",
                    "min_nexp", "q1_nexp", "med_nexp", "q3_nexp", "max_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),

    # regression
    beta_std = list(
      specific = c("beta_std", "sd_dv"),
      shared   = c("n_exp", "n_nexp")
    ),
    beta_unstd = list(
      specific = c("beta_unstd", "sd_dv"),
      shared   = c("n_exp", "n_nexp")
    ),
    linreg_t = list(
      specific = c("linreg_t"),
      shared   = c("n_sample", "n_covariates")
    ),
    linreg_b_se = list(
      specific = c("linreg_b", "linreg_b_se"),
      shared   = c("n_sample", "n_covariates")
    ),
    linreg_b_ci = list(
      specific = c("linreg_b", "linreg_b_ci_lo", "linreg_b_ci_up"),
      shared   = c("n_sample", "n_covariates")
    ),
    linreg_b_pval = list(
      specific = c("linreg_b", "linreg_b_pval"),
      shared   = c("n_sample", "n_covariates")
    ),

    # 2x2 table
    "2x2" = list(
      specific = c("n_cases_exp", "n_cases_nexp",
                    "n_controls_exp", "n_controls_nexp"),
      shared   = character(0)
    ),
    "2x2_sum" = list(
      specific = c("n_cases_exp", "n_cases_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    "2x2_prop" = list(
      specific = c("prop_cases_exp", "prop_cases_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),

    # chi-square / phi
    chisq = list(
      specific = c("chisq"),
      shared   = c("n_sample", "n_cases", "n_exp")
    ),
    chisq_pval = list(
      specific = c("chisq_pval"),
      shared   = c("n_sample", "n_cases", "n_exp")
    ),
    phi = list(
      specific = c("phi"),
      shared   = c("n_sample", "n_cases", "n_exp")
    ),

    # risk ratio
    rr_se = list(
      specific = list(c("rr", "logrr"), "logrr_se"),
      shared   = character(0)
    ),
    rr_ci = list(
      specific = list(c("rr", "logrr"), c("rr_ci_lo", "logrr_ci_lo"), c("rr_ci_up", "logrr_ci_up")),
      shared   = character(0)
    ),
    rr_pval = list(
      specific = list(c("rr", "logrr"), "rr_pval"),
      shared   = character(0)
    ),

    # risk difference
    rd_se = list(
      specific = c("rd", "rd_se"),
      shared   = character(0)
    ),
    rd_ci = list(
      specific = c("rd", "rd_ci_lo", "rd_ci_up"),
      shared   = character(0)
    ),
    rd_pval = list(
      specific = c("rd", "rd_pval"),
      shared   = character(0)
    ),

    # ancova means
    ancova_means_sd = list(
      specific = c("ancova_mean_exp", "ancova_mean_nexp",
                    "ancova_mean_sd_exp", "ancova_mean_sd_nexp"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_means_se = list(
      specific = c("ancova_mean_exp", "ancova_mean_nexp",
                    "ancova_mean_se_exp", "ancova_mean_se_nexp"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_means_ci = list(
      specific = c("ancova_mean_exp", "ancova_mean_nexp",
                    "ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp",
                    "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_means_sd_pooled = list(
      specific = c("ancova_mean_exp", "ancova_mean_nexp", "mean_sd_pooled"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_means_sd_pooled_adj = list(
      specific = c("ancova_mean_exp", "ancova_mean_nexp", "ancova_mean_sd_pooled"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_means_plot = list(
      specific = list("plot_ancova_mean_exp", "plot_ancova_mean_nexp",
                      c("plot_ancova_mean_sd_up_exp", "plot_ancova_mean_sd_lo_exp",
                        "plot_ancova_mean_se_up_exp", "plot_ancova_mean_se_lo_exp",
                        "plot_ancova_mean_ci_up_exp", "plot_ancova_mean_ci_lo_exp"),
                      c("plot_ancova_mean_sd_up_nexp", "plot_ancova_mean_sd_lo_nexp",
                        "plot_ancova_mean_se_up_nexp", "plot_ancova_mean_se_lo_nexp",
                        "plot_ancova_mean_ci_up_nexp", "plot_ancova_mean_ci_lo_nexp")),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),

    # ancova statistics
    ancova_t = list(
      specific = c("ancova_t"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_f = list(
      specific = c("ancova_f"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_t_pval = list(
      specific = c("ancova_t_pval"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_f_pval = list(
      specific = c("ancova_f_pval"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),

    # ancova mean difference
    ancova_md_sd = list(
      specific = c("ancova_md", "ancova_md_sd"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_md_se = list(
      specific = c("ancova_md", "ancova_md_se"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_md_ci = list(
      specific = c("ancova_md", "ancova_md_ci_lo", "ancova_md_ci_up"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),
    ancova_md_pval = list(
      specific = c("ancova_md", "ancova_md_pval"),
      shared   = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")
    ),

    # user input
    # a reported interval is as good as a reported SE (audit 2026-10-07)
    user_input_crude = list(
      specific = c("user_es_crude"),
      shared   = c("user_es_original_measure_crude"),
      shared_any = list("user_se_crude", c("user_ci_lo_crude", "user_ci_up_crude"))
    ),
    user_input_adj = list(
      specific = c("user_es_adj"),
      shared   = c("user_es_original_measure_adj"),
      shared_any = list("user_se_adj", c("user_ci_lo_adj", "user_ci_up_adj"))
    ),

    # irr
    cases_time = list(
      specific = c("n_cases_exp", "n_cases_nexp", "time_exp", "time_nexp"),
      shared   = character(0)
    ),

    # variability ratios
    variability_means_sd = list(
      specific = c("mean_exp", "mean_nexp", "mean_sd_exp", "mean_sd_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    variability_means_se = list(
      specific = c("mean_exp", "mean_nexp", "mean_se_exp", "mean_se_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    variability_means_ci = list(
      specific = c("mean_exp", "mean_nexp",
                    "mean_ci_lo_exp", "mean_ci_up_exp",
                    "mean_ci_lo_nexp", "mean_ci_up_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),

    # single group pre-post means
    means_sd_pre_post_single_group = list(
      specific = c("mean_pre_exp", "mean_exp",
                    "mean_pre_sd_exp", "mean_sd_exp"),
      shared   = c("n_exp")
    ),
    means_se_pre_post_single_group = list(
      specific = c("mean_pre_exp", "mean_exp",
                    "mean_pre_se_exp", "mean_se_exp"),
      shared   = c("n_exp")
    ),
    means_ci_pre_post_single_group = list(
      specific = c("mean_pre_exp", "mean_exp",
                    "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
                    "mean_ci_lo_exp", "mean_ci_up_exp"),
      shared   = c("n_exp")
    ),

    # single group mean change
    mean_change_sd_single_group = list(
      specific = c("mean_change_exp", "mean_change_sd_exp"),
      shared   = c("n_exp")
    ),
    mean_change_se_single_group = list(
      specific = c("mean_change_exp", "mean_change_se_exp"),
      shared   = c("n_exp")
    ),
    mean_change_ci_single_group = list(
      specific = c("mean_change_exp",
                    "mean_change_ci_lo_exp", "mean_change_ci_up_exp"),
      shared   = c("n_exp")
    ),
    mean_change_pval_single_group = list(
      specific = c("mean_change_exp", "mean_change_pval_exp"),
      shared   = c("n_exp")
    ),

    # single group paired t
    paired_t_single_group = list(
      specific = c("paired_t_exp"),
      shared   = c("n_exp")
    ),

    # single group within-group d or g reported by the study (paired_d_type required)
    paired_d_single_group = list(
      specific = c("paired_d_exp"),
      shared   = c("n_exp", "paired_d_type")
    ),
    paired_g_single_group = list(
      specific = c("paired_g_exp"),
      shared   = c("n_exp", "paired_d_type")
    ),

    # single group proportions
    prop_single_group = list(
      specific = c("prop"),
      shared   = c("n_sample")
    ),
    prop_single_group_counts = list(
      specific = c("n_cases"),
      shared   = c("n_sample")
    ),

    # psychometric
    # omega alone is not enough: without a reported SE (or CI) there is no
    # aggregate-data sampling variance for omega, so the row cannot be pooled.
    # Listing omega_se as "shared" makes a bare-omega row a near miss, so the
    # user is told what to add instead of getting the generic
    # "No partial input data found" fallback.
    # Under omega_se_source = "closed_form" the SE is computed from n_sample and
    # n_items instead, so a row lacking them is dropped for a reason the "reported"
    # wording cannot state. Naming them is conditional rather than unconditional
    # because on the default "reported" route they cannot help, and advising a user
    # to hunt for a sample size that the active setting will ignore is worse than
    # saying nothing.
    omega = list(
      specific = c("omega"),
      shared = if (identical(omega_se_source, "closed_form")) {
        c("omega_se", "n_sample", "n_items")
      } else {
        c("omega_se")
      }
    ),
    # An alpha row needs a variance from somewhere: the study's own SE or CI, or
    # n_sample + n_items for the closed-form (n, k) SE. Listing all four as "shared"
    # makes a bare-alpha row a near miss that names every route out of it.
    cronbach_alpha = list(
      specific = c("cronbach_alpha"),
      shared   = character(0),
      shared_any = list(c("n_sample", "n_items"), "cronbach_alpha_se",
                        c("cronbach_alpha_ci_lo", "cronbach_alpha_ci_up"))
    ),
    # An ICC row needs a variance from somewhere: the study's own icc_se or CI,
    # or n_sample + n_measurements for the closed-form (n, k) SE. Listing all four
    # as "shared" makes a bare-ICC row a near miss naming every route out of it.
    icc = list(
      specific = c("icc"),
      shared   = character(0),
      shared_any = list(c("n_sample", "n_measurements"), "icc_se", c("icc_ci_lo", "icc_ci_up"))
    ),
    # measure = "sem". A reported SEM (or SDC) needs a variance from somewhere: its own
    # SE or CI, or n_sample for the df-based one. The SD routes need the score SD AND
    # the reliability, each named, plus n_sample for the variance. The SD of
    # differences and the limits of agreement are alternatives to each other.
    sem = list(
      specific = c("sem"),
      shared   = character(0),
      shared_any = list("n_sample", "sem_se", c("sem_ci_lo", "sem_ci_up"))
    ),
    sdc = list(
      specific = c("sdc"),
      shared   = character(0),
      shared_any = list("n_sample", c("sdc_ci_lo", "sdc_ci_up"))
    ),
    sd_diff = list(
      specific = list(c("sd_diff", "loa_lo", "loa_up")),
      shared   = c("n_sample")
    ),
    sd_icc = list(
      specific = c("scale_sd", "icc"),
      shared   = c("n_sample")
    ),
    sd_alpha = list(
      specific = c("scale_sd", "cronbach_alpha"),
      shared   = c("n_sample")
    ),
    sd_omega = list(
      specific = c("scale_sd", "omega"),
      shared   = c("n_sample")
    ),
    spearman_r = list(
      specific = c("spearman_r"),
      shared   = c("n_sample")
    )
  )
}


#' human-readable method descriptions
#' @return named character vector
#' @noRd
.method_descriptions <- function() {
  c(
    cohen_d                = "Cohen's d (direct input)",
    hedges_g               = "Hedges' g (direct input)",
    cohen_d_adj            = "Adjusted Cohen's d (direct input)",

    or                     = "Odds ratio (direct input)",
    or_se                  = "Odds ratio + standard error",
    or_ci                  = "Odds ratio + confidence interval",
    or_pval                = "Odds ratio + p-value",
    logreg_t               = "Logistic regression t-value",

    pearson_r              = "Pearson correlation (direct input)",
    fisher_z               = "Fisher's z (direct input)",

    means_sd               = "Means + SDs of two groups",
    means_se               = "Means + SEs of two groups",
    means_ci               = "Means + CIs of two groups",
    means_sd_pooled        = "Means + pooled SD",
    means_plot             = "Means + error bars (SD, SE or CI, any type per arm) from plot",

    means_sd_pre_post      = "Pre/post means + SDs of two groups",
    means_se_pre_post      = "Pre/post means + SEs of two groups",
    means_ci_pre_post      = "Pre/post means + CIs of two groups",

    mean_change_sd         = "Mean change + SDs of two groups",
    mean_change_se         = "Mean change + SEs of two groups",
    mean_change_ci         = "Mean change + CIs of two groups",
    mean_change_pval       = "Mean change + p-values of two groups",

    paired_t               = "Paired t-values of two groups",
    paired_t_pval          = "Paired t p-values of two groups",
    paired_f               = "Paired F-values of two groups",
    paired_f_pval          = "Paired F p-values of two groups",
    paired_d               = "Within-group Cohen's d of two groups (with paired_d_type: 'change_score' or 'raw_score')",
    paired_g               = "Within-group Hedges' g of two groups (with paired_d_type: 'change_score' or 'raw_score')",

    student_t              = "Student's t-value",
    student_t_pval         = "Student's t p-value",
    anova_f                = "ANOVA F-value",
    anova_f_pval           = "ANOVA F p-value",
    etasq                  = "Eta-squared",
    etasq_adj              = "Adjusted eta-squared",
    pt_bis_r               = "Point-biserial correlation",
    pt_bis_r_pval          = "Point-biserial correlation p-value",

    md_sd                  = "Mean difference + SD",
    md_se                  = "Mean difference + SE",
    md_ci                  = "Mean difference + CI",
    md_pval                = "Mean difference + p-value",

    med_quarts             = "Medians + quartiles",
    med_min_max            = "Medians + min/max",
    med_min_max_quarts     = "Medians + quartiles + min/max",

    beta_std               = "Standardized regression coefficient",
    beta_unstd             = "Unstandardized regression coefficient",
    linreg_t               = "Linear regression t-value",
    linreg_b_se            = "Regression coefficient + standard error",
    linreg_b_ci            = "Regression coefficient + confidence interval",
    linreg_b_pval          = "Regression coefficient + p-value",

    "2x2"                  = "2x2 contingency table (full)",
    "2x2_sum"              = "2x2 table (cases + group totals)",
    "2x2_prop"             = "2x2 table (proportions)",

    chisq                  = "Chi-squared value",
    chisq_pval             = "Chi-squared p-value",
    phi                    = "Phi coefficient",

    rr_se                  = "Risk ratio + standard error",
    rr_ci                  = "Risk ratio + confidence interval",
    rr_pval                = "Risk ratio + p-value",

    rd_se                  = "Risk difference + standard error",
    rd_ci                  = "Risk difference + confidence interval",
    rd_pval                = "Risk difference + p-value",

    ancova_means_sd        = "ANCOVA adjusted means + SDs",
    ancova_means_se        = "ANCOVA adjusted means + SEs",
    ancova_means_ci        = "ANCOVA adjusted means + CIs",
    ancova_means_sd_pooled = "ANCOVA adjusted means + pooled SD",
    ancova_means_sd_pooled_adj = "ANCOVA adjusted means + adjusted pooled SD",
    ancova_means_plot      = "ANCOVA adjusted means + error bars (SD, SE or CI) from plot",

    ancova_t               = "ANCOVA t-value",
    ancova_f               = "ANCOVA F-value",
    ancova_t_pval          = "ANCOVA t p-value",
    ancova_f_pval          = "ANCOVA F p-value",

    ancova_md_sd           = "ANCOVA mean difference + SD",
    ancova_md_se           = "ANCOVA mean difference + SE",
    ancova_md_ci           = "ANCOVA mean difference + CI",
    ancova_md_pval         = "ANCOVA mean difference + p-value",

    user_input_crude       = "User-provided ES (crude) - set user_es_original_measure_crude for conversion",
    user_input_adj         = "User-provided ES (adjusted) - set user_es_original_measure_adj for conversion",

    cases_time             = "Cases + person-time (IRR)",

    variability_means_sd   = "Variability ratio from means + SDs",
    variability_means_se   = "Variability ratio from means + SEs",
    variability_means_ci   = "Variability ratio from means + CIs",

    means_sd_pre_post_single_group  = "Pre/post means + SDs (single group)",
    means_se_pre_post_single_group  = "Pre/post means + SEs (single group)",
    means_ci_pre_post_single_group  = "Pre/post means + CIs (single group)",

    mean_change_sd_single_group     = "Mean change + SD (single group)",
    mean_change_se_single_group     = "Mean change + SE (single group)",
    mean_change_ci_single_group     = "Mean change + CI (single group)",
    mean_change_pval_single_group   = "Mean change + p-value (single group)",

    paired_t_single_group           = "Paired t-value (single group)",
    paired_d_single_group           = "Within-group Cohen's d (single group, with paired_d_type: 'change_score' or 'raw_score')",
    paired_g_single_group           = "Within-group Hedges' g (single group, with paired_d_type: 'change_score' or 'raw_score')",

    prop_single_group               = "Proportion (direct input)",
    prop_single_group_counts        = "Cases + total (counts)",

    cronbach_alpha                  = "Cronbach's alpha (needs n_sample + n_items, or a reported cronbach_alpha_se / cronbach_alpha_ci_lo + cronbach_alpha_ci_up)",
    omega                           = "McDonald's omega (needs omega_se on the natural scale, or omega_ci_lo + omega_ci_up; or set omega_se_source = 'closed_form' to borrow alpha's (n, k) formula)",
    icc                             = "ICC (needs n_sample + n_measurements, or a reported icc_se / icc_ci_lo + icc_ci_up)",
    sem                             = "Reported SEM (needs n_sample, or a reported sem_se / sem_ci_lo + sem_ci_up)",
    sdc                             = "Reported SDC/MDC (needs n_sample, or a reported sdc_ci_lo + sdc_ci_up, with sdc_level 95/90/67, read as 95 if blank)",
    sd_diff                         = "SD of test-retest differences, or Bland-Altman limits loa_lo + loa_up (needs n_sample)",
    sd_icc                          = "Score SD + ICC (needs n_sample, and n_measurements for an average-measures ICC)",
    sd_alpha                        = "Score SD + Cronbach's alpha (an internal-consistency SEM, needs n_sample)",
    sd_omega                        = "Score SD + McDonald's omega (an internal-consistency SEM, needs n_sample)",
    spearman_r                      = "Spearman correlation (converted to Pearson)"
  )
}


#' methods applicable to a given measure (crude/adjusted)
#' @param measure the effect size measure
#' @param suffix "" or "_crude" or "_adjusted"
#' @return character vector
#' @noRd
.get_applicable_methods <- function(measure, suffix) {

  smd_post <- c(
    "cohen_d", "hedges_g",
    "means_sd", "means_se", "means_ci", "means_sd_pooled", "means_plot",
    "student_t", "student_t_pval", "anova_f", "anova_f_pval",
    "etasq", "pt_bis_r", "pt_bis_r_pval",
    "md_sd", "md_se", "md_ci", "md_pval",
    "med_quarts", "med_min_max", "med_min_max_quarts",
    "beta_std", "beta_unstd"
  )

  smd_paired <- c(
    "means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
    "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
    "paired_t", "paired_d", "paired_g", "paired_t_pval", "paired_f", "paired_f_pval"
  )

  smd_adj <- c(
    "cohen_d_adj", "etasq_adj",
    "ancova_means_sd", "ancova_means_se", "ancova_means_ci",
    "ancova_means_sd_pooled", "ancova_means_sd_pooled_adj", "ancova_means_plot",
    "ancova_t", "ancova_f", "ancova_t_pval", "ancova_f_pval",
    "ancova_md_sd", "ancova_md_se", "ancova_md_ci", "ancova_md_pval"
  )

  or_cat  <- c("or", "or_se", "or_ci", "or_pval", "logreg_t")
  cor_cat <- c("pearson_r", "fisher_z", "spearman_r")
  cont_cat <- c("2x2", "2x2_sum", "2x2_prop")
  phi_cat <- c("chisq", "chisq_pval", "phi")
  rr_cat  <- c("rr_se", "rr_ci", "rr_pval")
  rd_cat  <- c("rd_se", "rd_ci", "rd_pval")
  irr_cat <- c("cases_time")
  var_cat <- c("variability_means_sd", "variability_means_se", "variability_means_ci")

  within_group <- c(
    "means_sd_pre_post_single_group", "means_se_pre_post_single_group",
    "means_ci_pre_post_single_group",
    "mean_change_sd_single_group", "mean_change_se_single_group",
    "mean_change_ci_single_group", "mean_change_pval_single_group",
    "paired_t_single_group", "paired_d_single_group", "paired_g_single_group"
  )

  prop_sg     <- c("prop_single_group", "prop_single_group_counts")
  partial_cor <- c("linreg_t", "linreg_b_se", "linreg_b_ci", "linreg_b_pval")

  # These measures have NO adjusted scope: every route below writes to the crude
  # columns only, so an es_guidance_adjusted built from them named inputs that can
  # never produce an es_adjusted. Returning nothing makes summary() report
  # "No partial input data found" instead of an unreachable recipe.
  no_adjusted_scope <- c("dw", "gw", "mdw", "rp", "zp", "prop", "alpha", "omega", "icc", "sem")
  if (identical(suffix, "_adjusted") && measure %in% no_adjusted_scope) {
    return(character(0))
  }

  if (measure == "mdw") {
    # a paired t, and a within-group d or g, give a within-group SMD but no raw mean
    # difference
    return(c(setdiff(within_group, c("paired_t_single_group", "paired_d_single_group",
                                     "paired_g_single_group")), "user_input_crude"))
  } else if (measure %in% c("dw", "gw")) {
    return(c(within_group, "user_input_crude"))
  } else if (measure == "prop") {
    return(c(prop_sg, "user_input_crude"))
  } else if (measure == "alpha") {
    return(c("cronbach_alpha", "user_input_crude"))
  } else if (measure == "omega") {
    return(c("omega", "user_input_crude"))
  } else if (measure == "icc") {
    return(c("icc", "user_input_crude"))
  } else if (measure == "sem") {
    # no user-input route for the SEM (see convert_df's sem_list_L32)
    return(c("sem", "sdc", "sd_diff", "sd_icc", "sd_alpha", "sd_omega"))
  } else if (measure %in% c("hr", "loghr")) {
    # HR needs per-subject time-to-event data the wide extraction sheet cannot hold,
    # so convert_df() runs the user-input methods alone (hierarchy c(USER_crude,
    # USER_adjusted)). Without this case HR falls through to the switch default and
    # guidance offers about 55 means/SD/variability methods that can never yield a hazard
    # ratio. Respect the crude/adjusted split so es_guidance_crude/_adjusted are right.
    if (suffix == "_crude") return("user_input_crude")
    if (suffix == "_adjusted") return("user_input_adj")
    return(c("user_input_crude", "user_input_adj"))
  } else if (measure %in% c("rp", "zp")) {
    return(c(partial_cor, "user_input_crude"))
  }

  # The routes whose output carries a raw mean difference: a standardized statistic (a d,
  # a t, an F, an OR, a correlation) gives no md, and naming one told the user to add
  # columns after which the md was still NA (audit 2026-10-07).
  md_crude <- c("means_sd", "means_se", "means_ci", "means_sd_pooled", "means_plot",
                "md_sd", "md_se", "md_ci", "md_pval",
                "med_quarts", "med_min_max", "med_min_max_quarts",
                "means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post",
                "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval")
  md_adj <- c("ancova_means_sd", "ancova_means_se", "ancova_means_ci",
              "ancova_means_sd_pooled", "ancova_means_sd_pooled_adj", "ancova_means_plot",
              "ancova_md_sd", "ancova_md_se", "ancova_md_ci", "ancova_md_pval")

  crude_cats <- switch(
    measure,
    "md" = md_crude,
    "d" =, "g" =
      c(smd_post, smd_paired, or_cat, cont_cat, cor_cat, phi_cat),
    "logor" =, "or" =
      c(or_cat, cont_cat, rr_cat, rd_cat, phi_cat, cor_cat, smd_post),
    "logrr" =, "rr" =
      c(rr_cat, cont_cat, or_cat, rd_cat, phi_cat),
    "logirr" =, "irr" =
      irr_cat,
    "nnt" =
      c(rd_cat, cont_cat, or_cat, rr_cat, irr_cat, phi_cat),
    "rd" =
      c(rd_cat, cont_cat, or_cat, rr_cat, irr_cat, phi_cat),
    "r" =, "z" =
      c(cor_cat, cont_cat, or_cat, phi_cat, smd_post, smd_paired),
    # Only the variability routes produce a VR: suggesting an SMD, figure or median
    # route told a user to extract data that could never yield the estimate.
    "logvr" =, "logcvr" =
      var_cat,
    c(smd_post, smd_paired, or_cat, cont_cat, cor_cat,
      phi_cat, rr_cat, irr_cat, var_cat)
  )

  adj_cats <- switch(
    measure,
    "md" = md_adj,
    "d" =, "g" = smd_adj,
    # ancova methods not used for other measures
    character(0)
  )

  crude_all <- unique(c(crude_cats, "user_input_crude"))
  adj_all   <- unique(c(adj_cats, "user_input_adj"))

  if (suffix == "_crude") {
    return(crude_all)
  } else if (suffix == "_adjusted") {
    return(adj_all)
  } else {
    return(unique(c(crude_all, adj_all)))
  }
}


#' true if at least one column of the group is non-NA
#' @param spec_entry column name(s)
#' @param row_data one row of data
#' @return logical
#' @noRd
.has_any_value <- function(spec_entry, row_data) {
  for (col in spec_entry) {
    if (col %in% names(row_data) && !is.na(row_data[[col]])) return(TRUE)
  }
  return(FALSE)
}


#' near-miss methods for one row
#' @param row_data one row of raw_data
#' @param methods_to_check method names
#' @param method_cols output of .method_required_columns()
#' @param descriptions output of .method_descriptions()
#' @param max_suggestions max near-misses shown
#' @return character
#' @noRd
.diagnose_missing_data <- function(row_data, methods_to_check, method_cols,
                                    descriptions = .method_descriptions(),
                                    max_suggestions = 3) {
  near_misses <- list()

  for (method in methods_to_check) {
    if (!method %in% names(method_cols)) next

    mc <- method_cols[[method]]
    spec <- mc$specific
    shared <- mc$shared

    all_specific <- character(0)
    has_any_specific <- FALSE

    if (is.list(spec)) {
      for (entry in spec) {
        if (.has_any_value(entry, row_data)) {
          has_any_specific <- TRUE
        }
        all_specific <- c(all_specific, entry)
      }
    } else {
      all_specific <- spec
      for (col in spec) {
        if (col %in% names(row_data) && !is.na(row_data[[col]])) {
          has_any_specific <- TRUE
          break
        }
      }
    }

    if (!has_any_specific) next

    all_required <- unique(c(all_specific, shared))
    missing_cols <- character(0)

    if (is.list(spec)) {
      for (entry in spec) {
        if (length(entry) > 1) {
          # missing only if none of the alternatives present
          if (!.has_any_value(entry, row_data)) {
            missing_cols <- c(missing_cols, entry[1])
          }
        } else {
          if (!.has_any_value(entry, row_data)) {
            missing_cols <- c(missing_cols, entry)
          }
        }
      }
    } else {
      for (col in spec) {
        if (!(col %in% names(row_data)) || is.na(row_data[[col]])) {
          missing_cols <- c(missing_cols, col)
        }
      }
    }

    for (col in shared) {
      if (!(col %in% names(row_data)) || is.na(row_data[[col]])) {
        missing_cols <- c(missing_cols, col)
      }
    }
    # Alternative sources of a variance (a reported SE, a reported CI, or the counts the
    # closed form needs): ONE complete set is enough, so only the set that needs the
    # fewest columns is named. Listing every column of every set told the user to add
    # all of them (audit 2026-10-07).
    if (!is.null(mc$shared_any)) {
      .present <- function(col) col %in% names(row_data) && !is.na(row_data[[col]])
      miss_sets <- lapply(mc$shared_any, function(set) set[!vapply(set, .present, logical(1))])
      if (!any(lengths(miss_sets) == 0)) {
        missing_cols <- c(missing_cols, miss_sets[[which.min(lengths(miss_sets))]])
      }
      shared <- unique(c(shared, unlist(mc$shared_any)))
    }

    missing_specific <- character(0)
    missing_shared   <- character(0)
    for (col in missing_cols) {
      if (col %in% shared) {
        missing_shared <- c(missing_shared, col)
      } else {
        missing_specific <- c(missing_specific, col)
      }
    }

    if (length(missing_cols) > 0) {
      near_misses[[length(near_misses) + 1]] <- list(
        method  = method,
        missing = missing_cols,
        missing_specific = missing_specific,
        missing_shared   = missing_shared,
        only_shared = length(missing_specific) == 0,
        n_missing = length(missing_cols)
      )
    }
  }

  if (length(near_misses) == 0) {
    return("No partial input data found. See data_extraction_sheet() for required columns.")
  }

  # methods missing only shared cols first
  only_shared <- vapply(near_misses, function(x) x$only_shared, logical(1))
  n_miss <- vapply(near_misses, function(x) x$n_missing, integer(1))
  near_misses <- near_misses[order(!only_shared, n_miss)]

  near_misses <- near_misses[seq_len(min(length(near_misses), max_suggestions))]

  msgs <- vapply(near_misses, function(nm) {
    label <- if (nm$method %in% names(descriptions)) {
      descriptions[[nm$method]]
    } else {
      nm$method
    }
    if (nm$only_shared) {
      paste0(label, " [complete input]: only add '",
             paste(nm$missing_shared, collapse = "' + '"), "'")
    } else {
      paste0(label, ": add '", paste(nm$missing, collapse = "' + '"), "'")
    }
  }, character(1))

  paste(msgs, collapse = "; ")
}


#' add the es_guidance column to the summary result
#' @param res the assembled summary result
#' @param suffix "" or "_crude" or "_adjusted"
#' @param raw_data original input data
#' @param measure the effect size measure
#' @param object the metaConvert object
#' @return data.frame
#' @noRd
.add_es_guidance <- function(res, suffix, raw_data, measure, object) {
  n <- nrow(res)
  guidance_col <- paste0("es_guidance", suffix)
  es_col <- paste0("es", suffix)

  method_cols  <- .method_required_columns(
    omega_se_source = if (is.null(attr(object, "omega_se_source"))) "reported"
                      else attr(object, "omega_se_source")
  )
  descriptions <- .method_descriptions()

  # An NNT or an RD from a ratio needs the CONTROL-ARM RISK on top of that ratio's own
  # inputs: es_from_or_se()/es_from_rr_se() return nnt/rd only when baseline_risk is
  # supplied, and .baseline_risk_or_na() never derives it. Guidance that omitted it
  # named a set of columns which, added exactly as instructed, still left es = NA.
  if (measure %in% c("nnt", "rd")) {
    ratio_routes <- intersect(
      c("or", "or_se", "or_ci", "or_pval", "rr", "rr_se", "rr_ci", "rr_pval"),
      names(method_cols))
    for (m in ratio_routes) {
      method_cols[[m]]$shared <- union(method_cols[[m]]$shared, "baseline_risk")
    }
  }

  # Hedges' J needs the arm sizes, or the total, which is then split evenly: under g / gw
  # an OR row without them stays NA, so the OR routes ask for one of the two there (and
  # nowhere else; audit 2026-10-07).
  if (measure %in% c("g", "gw")) {
    for (m in intersect(c("or", "or_se", "or_ci", "or_pval", "logreg_t"), names(method_cols))) {
      method_cols[[m]]$shared <- setdiff(method_cols[[m]]$shared, c("n_exp", "n_nexp", "n_sample"))
      method_cols[[m]]$shared_any <- c(method_cols[[m]]$shared_any,
                                       list(c("n_exp", "n_nexp"), "n_sample"))
    }
  }

  methods_to_check <- .get_applicable_methods(measure, suffix)

  # Do not advertise a route that the active analysis scale forbids. For
  # alpha/icc/prop the user-input route is refused whenever *_to_es is not the
  # identity (see .user_passthrough_blocked() in R/es_from_USER.R), so telling a
  # user to complete their user_es_* columns would send them to a dead end --
  # the row would come back NA with a warning either way.
  if (!is.null(object) && measure %in% c("alpha", "omega", "icc", "prop")) {
    blocked <- .user_passthrough_blocked(
      measure,
      alpha_to_es = if (is.null(attr(object, "alpha_to_es"))) "bonett" else attr(object, "alpha_to_es"),
      icc_to_es   = if (is.null(attr(object, "icc_to_es")))   "bonett" else attr(object, "icc_to_es"),
      prop_to_es  = if (is.null(attr(object, "prop_to_es")))  "raw"    else attr(object, "prop_to_es"),
      # omega_to_es was not passed, so an omega row under omega_to_es = "raw" was
      # never pointed to its user-input columns (audit 2026-10-07)
      omega_to_es = if (is.null(attr(object, "omega_to_es"))) "bonett" else attr(object, "omega_to_es"))
    if (isTRUE(blocked))
      methods_to_check <- setdiff(methods_to_check, c("user_input_crude", "user_input_adj"))
  }

  res[[guidance_col]] <- rep("", n)

  # only rows with NA es
  for (i in seq_len(n)) {
    es_val <- suppressWarnings(as.numeric(as.character(res[[es_col]][i])))
    if (is.na(es_val)) {
      row_id <- res$row_id[i]
      raw_row_idx <- which(raw_data$row_id == row_id)

      if (length(raw_row_idx) == 1) {
        row_data <- as.list(raw_data[raw_row_idx, ])
        res[[guidance_col]][i] <- .diagnose_missing_data(
          row_data, methods_to_check, method_cols, descriptions
        )
        # A complete user-input row that still gives no estimate entered a measure that
        # cannot be converted to the requested one: say so rather than "No partial input
        # data found" (audit 2026-10-07).
        sfx <- if (identical(suffix, "_adjusted")) "adj" else "crude"
        u <- function(nm) {
          v <- row_data[[paste0(nm, sfx)]]
          !is.null(v) && length(v) == 1 && !is.na(v) && nzchar(as.character(v))
        }
        if (u("user_es_") && u("user_es_original_measure_") &&
            (u("user_se_") || (u("user_ci_lo_") && u("user_ci_up_")))) {
          res[[guidance_col]][i] <- paste0(
            "The value entered as '", row_data[[paste0("user_es_original_measure_", sfx)]],
            "' cannot be converted to '", measure, "' (see ?es_from_user_",
            sfx, " for the conversions available)")
        }
        # A column named here may have been entered and then set to missing by the input
        # checks (a negative SD, an inverted interval): say so rather than ask for it as if
        # it were absent (audit 2026-10-07).
        iv <- if (!is.null(object)) attr(object, "input_validation") else NULL
        g_txt <- res[[guidance_col]][i]
        if (!is.null(iv) && length(iv) >= raw_row_idx && !is.na(iv[raw_row_idx]) &&
            nzchar(iv[raw_row_idx]) && nzchar(g_txt)) {
          v_msgs <- strsplit(iv[raw_row_idx], "; ", fixed = TRUE)[[1]]
          v_msgs <- v_msgs[grepl("set to (NA|missing)", v_msgs)]
          named <- unique(regmatches(g_txt, gregexpr("'[A-Za-z0-9_.]+'", g_txt))[[1]])
          rejected <- named[vapply(named, function(q) any(grepl(q, v_msgs, fixed = TRUE)),
                                   logical(1))]
          if (length(rejected)) {
            res[[guidance_col]][i] <- paste0(
              g_txt, ". Entered, but set to missing by the input checks (see the flags): ",
              paste(rejected, collapse = ", "))
          }
        }
      }
    }
  }

  return(res)
}
