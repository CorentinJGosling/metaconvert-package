################### es guidance ###################

#' mapping of methods to their required input columns
#' @param omega_se_source the active `omega_se_source`. Only the omega entry depends on
#'   it: the closed form needs `n_sample` and `n_items`, the reported route cannot use them.
#' @param alpha_se_source the active `alpha_se_source`: under "reported" the closed form is
#'   refused, so a bare alpha needs its own SE or interval (audit 2026-11-02b, G-15)
#' @return named list of lists with $specific and $shared
#' @noRd
.method_required_columns <- function(omega_se_source = "reported",
                                     alpha_se_source = "closed_form") {
  list(
    # smd
    # the two groups, or n_sample, which the route splits in two (decision QA of the audit
    # of 2026-11-07b, kM-01: one arm and n_sample give the other arm)
    cohen_d = list(
      specific = c("cohen_d"),
      shared   = character(0),
      shared_any = list(c("n_exp", "n_nexp"), "n_sample")
    ),
    hedges_g = list(
      specific = c("hedges_g"),
      shared   = character(0),
      shared_any = list(c("n_exp", "n_nexp"), "n_sample")
    ),
    cohen_d_adj = list(
      specific = c("cohen_d_adj"),
      shared   = c("n_cov_ancova", "cov_outcome_r"),
      shared_any = list(c("n_exp", "n_nexp"), "n_sample")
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
    # sd_dv cancels from a standardized coefficient (the route sets a missing one to 1),
    # so it is not asked for (audit 2026-11-02b, G-04)
    beta_std = list(
      specific = c("beta_std"),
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
    # Under alpha_se_source = "reported" the closed form is refused, so n_sample +
    # n_items are not a way out (the omega entry's rule).
    cronbach_alpha = list(
      specific = c("cronbach_alpha"),
      shared   = character(0),
      shared_any = if (identical(alpha_se_source, "reported")) {
        list("cronbach_alpha_se", c("cronbach_alpha_ci_lo", "cronbach_alpha_ci_up"))
      } else {
        list(c("n_sample", "n_items"), "cronbach_alpha_se",
             c("cronbach_alpha_ci_lo", "cronbach_alpha_ci_up"))
      }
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
    # the pre/post, mean-change and paired routes give an OR from their d (audit
    # 2026-11-02b, G-01: the hierarchy runs them, the maintainer's decision Q11 A)
    "logor" =, "or" =
      c(or_cat, cont_cat, rr_cat, rd_cat, phi_cat, cor_cat, smd_post, smd_paired),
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
    # the ANCOVA routes give an adjusted OR, r and z from their d (G-01, Q11 A); other
    # measures do not use them
    "logor" =, "or" =, "r" =, "z" = smd_adj,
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
    # a column of a shared_any set can already be in shared (the margins of an odds ratio
    # under measure = "rr"): it is named once (audit 2026-11-06, nE-06)
    missing_cols <- unique(missing_cols)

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

  # an option of the object (the argument convert_df() ran with), or its default
  obj_opt <- function(nm, default) {
    v <- if (is.null(object)) NULL else attr(object, nm)
    if (is.null(v) || !length(v)) default else v
  }
  alpha_src <- obj_opt("alpha_se_source", "closed_form")
  # icc_agreement_se = "drop" refuses the closed form of an agreement ICC (G-15)
  icc_drop <- identical(as.character(obj_opt("icc_agreement_se", "compute")), "drop")
  method_cols  <- .method_required_columns(
    omega_se_source = obj_opt("omega_se_source", "reported"),
    alpha_se_source = alpha_src
  )
  descriptions <- .method_descriptions()
  # Under alpha_se_source = "reported" or icc_agreement_se = "drop", n_sample and the
  # count do not give a standard error: the description says what does (audit
  # 2026-11-02b, G-15; omega's under omega_se_source = "reported" already said it).
  if (identical(alpha_src, "reported")) {
    descriptions[["cronbach_alpha"]] <- paste0(
      "Cronbach's alpha (needs a reported cronbach_alpha_se or cronbach_alpha_ci_lo + ",
      "cronbach_alpha_ci_up; or set alpha_se_source = 'closed_form' to compute it from ",
      "n_sample and n_items)")
  }
  if (icc_drop) {
    descriptions[["icc"]] <- paste0(
      "ICC (an absolute-agreement ICC needs a reported icc_se or icc_ci_lo + icc_ci_up under ",
      "icc_agreement_se = 'drop', or set icc_agreement_se = 'compute'; a consistency ICC ",
      "needs n_sample + n_measurements)")
  }

  # An NNT or an RD from a ratio needs the CONTROL-ARM RISK on top of that ratio's own
  # inputs: es_from_or_se()/es_from_rr_se() return nnt/rd only when baseline_risk is
  # supplied, and .baseline_risk_or_na() never derives it. Guidance that omitted it
  # named a set of columns which, added exactly as instructed, still left es = NA.
  # The logistic-regression route is in the same case (audit 2026-11-02b, F-08).
  if (measure %in% c("nnt", "rd")) {
    ratio_routes <- intersect(
      c("or", "or_se", "or_ci", "or_pval", "rr", "rr_se", "rr_ci", "rr_pval", "logreg_t"),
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
  blocked <- FALSE
  scale_val <- NA_character_
  if (!is.null(object) && measure %in% c("alpha", "omega", "icc", "prop")) {
    scales <- c(alpha = obj_opt("alpha_to_es", "bonett"), icc = obj_opt("icc_to_es", "bonett"),
                prop = obj_opt("prop_to_es", "raw"), omega = obj_opt("omega_to_es", "bonett"))
    blocked <- .user_passthrough_blocked(
      measure,
      alpha_to_es = scales[["alpha"]], icc_to_es = scales[["icc"]],
      prop_to_es = scales[["prop"]],
      # omega_to_es was not passed, so an omega row under omega_to_es = "raw" was
      # never pointed to its user-input columns (audit 2026-10-07)
      omega_to_es = scales[["omega"]])
    scale_val <- as.character(scales[[measure]])
    if (isTRUE(blocked))
      methods_to_check <- setdiff(methods_to_check, c("user_input_crude", "user_input_adj"))
  }

  # The formula-option cells convert_df() could not read (decision Q3): such a row gives
  # no effect size whatever its inputs, and the guidance says so first.
  cell_bad <- if (is.null(object)) NULL else attr(object, "method_cell_unreadable")
  opt_labels <- tryCatch(.method_option_labels(), error = function(e) NULL)
  # The user values without a usable SE or interval that the user routes examined, with
  # what they gave them and why not (convert_df()'s record, I-1 of the audit of
  # 2026-11-07b): the guidance of those rows reads it rather than a copy of the route's
  # conditions. NULL on an object of an earlier version, which keeps the search below.
  u_rec <- if (is.null(object)) NULL else attr(object, "user_no_se")
  if (!(is.data.frame(u_rec) && all(c("row", "scope", "estimate", "reason") %in% names(u_rec)))) {
    u_rec <- NULL
  }
  # Since the audit of 2026-11-15 (interface I-1) the record holds every user value, with its
  # standard error or without (column has_var), and the guidance of a user value reads it
  # (.guidance_user_record()). A record without has_var is that of an earlier version, which
  # holds the values without a usable standard error only: those keep the search below.
  rec_full <- !is.null(u_rec) && "has_var" %in% names(u_rec)
  # The refusals of the 2x2 reconstruction behind a converted ratio (interface I-2, jI-02)
  fit_ref <- if (is.null(object)) NULL else attr(object, "or_rr_fit_refused")
  if (!(is.data.frame(fit_ref) && nrow(fit_ref) > 0L &&
        all(c("row", "scope", "route", "direction", "method", "cause") %in% names(fit_ref)))) {
    fit_ref <- NULL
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
        # The scope of the user columns the row is read with. With no suffix (format_adjusted
        # = "long", split_adjusted = FALSE) it was always the crude one, so a row whose only
        # input is an adjusted user value was told "No partial input data found" where the
        # wide layout's adjusted column said what is missing (audit 2026-11-07, mE-05): the
        # long layout gives the scope of each row, and otherwise the adjusted columns are
        # read when the crude ones are empty.
        iv_all <- if (!is.null(object)) attr(object, "input_validation") else NULL
        iv_row <- if (!is.null(iv_all) && length(iv_all) >= raw_row_idx && !is.na(iv_all[raw_row_idx]) &&
                      nzchar(iv_all[raw_row_idx])) {
          strsplit(iv_all[raw_row_idx], "; ", fixed = TRUE)[[1]]
        } else character(0)
        sfx <- if (identical(suffix, "_adjusted")) "adj" else if (identical(suffix, "_crude")) "crude" else {
          # a user column of that scope entered, or entered and set to missing by the
          # input checks (their messages quote it)
          u_any <- function(s) {
            cols <- paste0(c("user_es_", "user_se_", "user_ci_lo_", "user_ci_up_"), s)
            any(vapply(cols, function(nm) {
              v <- row_data[[nm]]
              !is.null(v) && length(v) == 1 && !is.na(v)
            }, logical(1))) ||
              any(vapply(paste0("'", cols, "'"), function(q) any(grepl(q, iv_row, fixed = TRUE)), logical(1)))
          }
          if ("adjusted_input" %in% colnames(res) && isTRUE(res$adjusted_input[i])) "adj" else
            if (!u_any("crude") && u_any("adj")) "adj" else "crude"
        }
        # A group size of 0 or fewer, or a count below 0, kept in the data under
        # correct_inputs = FALSE, is read as missing by every route (Q-P2-1, mM-03): the
        # guidance read it as present and asked for other columns, which added as told
        # still gave no estimate (audit 2026-11-07, mE-03). It is read as missing here too,
        # and the guidance says so.
        size_note <- .guidance_size_read_as_missing(row_data)
        row_data <- attr(size_note, "row_data")
        u_typ <- .user_normalise_type(row_data[[paste0("user_es_original_measure_", sfx)]])
        u <- function(nm) {
          v <- row_data[[paste0(nm, sfx)]]
          !is.null(v) && length(v) == 1 && !is.na(v) && nzchar(as.character(v))
        }
        has_u <- u("user_es_")
        has_var <- u("user_se_") || (u("user_ci_lo_") && u("user_ci_up_"))
        lab_set <- u("user_es_original_measure_")
        # the measure an entered value is read as: its label, or the measure requested
        # when the label is empty (the documented passthrough)
        t_eff <- if (lab_set) u_typ$type else measure
        cols_i <- .row_required_columns(method_cols, row_data, measure,
                                        if (has_u && !lab_set) t_eff else u_typ$type,
                                        icc_drop = icc_drop, sfx = sfx)
        u_meth <- paste0("user_input_", sfx)
        # An empty label is read as the measure requested: where the user route takes it
        # so, the label is not asked for (audit 2026-11-07b, kD-03: it was, and adding it
        # gave no estimate). Where it does not (a natural-scale ratio, logvr), it is.
        if (has_u && !lab_set && u_meth %in% names(cols_i) && .user_type_reaches(NA, measure)) {
          cols_i[[u_meth]]$shared <- setdiff(cols_i[[u_meth]]$shared,
                                             paste0("user_es_original_measure_", sfx))
        }
        # measure = "sem": a reliability the SD routes refuse (outside [0, 1)) is named,
        # and those routes are not offered with another coefficient (nD-11), also when the
        # input checks set it to missing (mE-08)
        sem_refused <- if (identical(measure, "sem")) .guidance_sem_reliability_refused(row_data, iv_row) else NA_character_
        methods_i <- if (is.na(sem_refused)) methods_to_check else
          setdiff(methods_to_check, c("sd_icc", "sd_alpha", "sd_omega"))
        # The user value of this scope, said by what the route made of it (the record of
        # convert_df(), Q6) or by what the route can make of its type: NA when the
        # near-miss search says it (audit 2026-11-07b, I-1).
        u_txt <- NA_character_
        scope_nm <- if (identical(sfx, "adj")) "adjusted" else "crude"
        raw_lab_i <- if (lab_set) as.character(row_data[[paste0("user_es_original_measure_", sfx)]]) else NA_character_
        # the refusals of the 2x2 reconstruction on this row and scope (any scope in a layout
        # without a suffix, whose rows are read in their own scope above)
        fit_i <- if (is.null(fit_ref)) NULL else
          fit_ref[fit_ref$row == row_id & (fit_ref$scope == scope_nm | !nzchar(suffix)), , drop = FALSE]
        rec_i <- NULL
        if (has_u && rec_full) {
          hit <- which(u_rec$row == row_id & u_rec$scope == scope_nm)
          if (length(hit)) rec_i <- u_rec[hit[1], , drop = FALSE]
        }
        if (!is.null(rec_i)) {
          # what the user route made of the value (interface I-1): its reason, the columns
          # that give the estimate and the degrees of freedom it read
          if (!isTRUE(rec_i$estimate[1])) {
            fit_u <- if (is.null(fit_i)) NULL else fit_i[fit_i$route == u_meth, , drop = FALSE]
            u_txt <- .guidance_user_record(
              rec_i, raw_lab = raw_lab_i, v = row_data[[paste0("user_es_", sfx)]],
              measure = measure, sfx = sfx, row_data = row_data, scale_val = scale_val,
              fit_method = if (!is.null(fit_u) && nrow(fit_u)) as.character(fit_u$method[1]) else NA_character_,
              mathur_small_n = attr(cols_i, "mathur_small_n"))
          }
        } else if (has_u && (u_meth %in% methods_i || isTRUE(blocked))) {
          # an object of an earlier version: its record holds the values without a usable
          # standard error (Q6), and the type and the measure say the rest
          q6 <- NULL
          if (is.data.frame(u_rec) && nrow(u_rec) > 0L) {
            hit <- which(u_rec$row == row_id & u_rec$scope == scope_nm)
            if (length(hit)) q6 <- u_rec[hit[1], , drop = FALSE]
          }
          u_txt <- .guidance_user_value(
            q6 = q6, u_typ = u_typ, t_eff = t_eff, lab_set = lab_set,
            raw_lab = raw_lab_i,
            v = row_data[[paste0("user_es_", sfx)]], measure = measure, sfx = sfx,
            has_var = has_var, row_data = row_data, cols_i = cols_i,
            blocked = blocked, scale_val = scale_val)
        }
        methods_near <- if (is.na(u_txt)) methods_i else setdiff(methods_i, u_meth)
        # A ratio of a native route whose 2x2 table could not be rebuilt (jI-02): the guidance
        # says why the converted ratio is missing and what gives it, and offers no other
        # route of the same reconstruction, which would give nothing either
        fit_txt <- NA_character_
        fit_nat <- if (is.null(fit_i)) NULL else fit_i[!startsWith(fit_i$route, "user_input"), , drop = FALSE]
        if (!is.null(fit_nat) && nrow(fit_nat)) {
          f1 <- fit_nat[1, , drop = FALSE]
          what <- paste0("The ", if (identical(f1$direction, "or_to_rr")) "odds ratio" else "risk ratio",
                         " entered (route '", f1$route, "')")
          fit_txt <- .guidance_fit_refusal(f1$cause, f1$direction, f1$method, what)
          methods_near <- setdiff(methods_near, unlist(lapply(unique(fit_nat$direction),
                                                              .guidance_fit_routes, row_data = row_data)))
          u_txt <- .guidance_join(fit_txt, u_txt)
        }
        res[[guidance_col]][i] <- .guidance_join(u_txt, .diagnose_missing_data(
          row_data, methods_near, cols_i, descriptions
        ))
        if (!is.na(sem_refused)) {
          res[[guidance_col]][i] <- .guidance_join(sem_refused, res[[guidance_col]][i])
        }
        if (is.na(u_txt) && isTRUE(is.finite(attr(cols_i, "cor_small_n")))) {
          # a correlation whose sample size gives it no standard error (a native correlation
          # column, or a user r or z the message above did not name): the columns asked for
          # are present (mE-04)
          sm_txt <- .guidance_cor_small_n(attr(cols_i, "cor_small_n"), attr(cols_i, "cor_small_what"))
          res[[guidance_col]][i] <- .guidance_join(sm_txt, res[[guidance_col]][i])
        }
        # Under dw and gw an entered value without a standard error or an interval gives no
        # estimate: its standard error does not follow from the group sizes. A within-group
        # d or g the study reports has its own columns (decision Q6 of the audit of
        # 2026-11-07, mB-01); under mdw the pre/post routes compute the SE of the change.
        # Only where this scope reads a user value (kM-05: an adjusted value under dw, a
        # measure without an adjusted scope, got it beside "No partial input data found").
        if (measure %in% c("dw", "gw") && has_u && !has_var && u_meth %in% methods_i &&
            !any(vapply(c("paired_d_exp", "paired_g_exp"), function(nm) {
              v <- row_data[[nm]]
              !is.null(v) && length(v) == 1 && !is.na(v)
            }, logical(1)))) {
          alt_txt <- if (identical(measure, "gw")) paste0(
            "enter a within-group d or g reported by the study in 'paired_d_exp' or ",
            "'paired_g_exp' with 'paired_d_type'") else
            "enter a within-group d reported by the study in 'paired_d_exp' with 'paired_d_type'"
          g0 <- res[[guidance_col]][i]
          res[[guidance_col]][i] <- if (.guidance_generic(g0)) {
            paste0(toupper(substr(alt_txt, 1, 1)), substring(alt_txt, 2))
          } else .guidance_join(g0, paste0("Alternatively, ", alt_txt))
        }
        # The user value itself was set to missing by the input checks (a value outside the
        # range of its type, a perfect correlation): the row is not an empty one, and the
        # guidance says so rather than "No partial input data found" (nB-03). The checks of
        # the interval (inverted, zero width) name their triplet by its value column too but
        # set only the interval to missing: on a row where only an interval was entered, the
        # guidance said a value had been entered and removed (audit 2026-11-07, mE-06).
        u_col <- paste0("'user_es_", sfx, "'")
        u_hit <- ci_hit <- character(0)
        if (!u("user_es_") && length(iv_row)) {
          u_msgs <- iv_row
          on_u <- grepl(u_col, u_msgs, fixed = TRUE) & grepl("set to (NA|missing)", u_msgs)
          ci_only <- grepl("^\\[INVALID\\] (Inverted CI|Zero-width CI) for ", u_msgs)
          u_hit <- u_msgs[on_u & !ci_only]
          ci_hit <- u_msgs[on_u & ci_only]
        }
        if (!length(u_hit) && length(ci_hit)) {
          g0 <- res[[guidance_col]][i]
          ci_txt <- paste0(
            "The confidence interval entered in 'user_ci_lo_", sfx, "' and 'user_ci_up_", sfx,
            "' was set to missing by the input checks (see the flags: ",
            if (any(grepl("Inverted", ci_hit, fixed = TRUE))) "its lower bound is above its upper bound"
            else "its two bounds are equal", "), so it gives no effect size: correct the interval")
          res[[guidance_col]][i] <- if (startsWith(g0, "No partial input data found")) ci_txt else
            paste0(ci_txt, ". ", g0)
        }
        u_dropped <- length(u_hit) > 0
        if (u_dropped) {
          why <- if (any(grepl("(valid: ", u_hit, fixed = TRUE))) {
            ": it lies outside the range of the measure it is entered as"
          } else if (any(grepl("Perfect correlation", u_hit, fixed = TRUE))) {
            ": a perfect correlation has no standard error"
          } else ""
          g0 <- res[[guidance_col]][i]
          drop_txt <- paste0("The value entered in ", u_col, " was set to missing by the input ",
                             "checks (see the flags), so it gives no effect size", why)
          res[[guidance_col]][i] <- if (startsWith(g0, "No partial input data found")) drop_txt else
            paste0(drop_txt, ". ", g0)
        }
        # A reliability interval the analysis scale cannot read (a bound of 1 on the Bonett
        # scale) or a single bound gives no standard error, and the near-miss search read
        # the interval as a complete variance source (audit 2026-11-06, nD-03): the Tier-1
        # note on the row says what is missing, so the guidance repeats it.
        if (!is.null(iv_all) && length(iv_all) >= raw_row_idx && !is.na(iv_all[raw_row_idx]) &&
            startsWith(res[[guidance_col]][i], "No partial input data found")) {
          r_msgs <- strsplit(iv_all[raw_row_idx], "; ", fixed = TRUE)[[1]]
          r_hit <- r_msgs[grepl(paste0("^\\[INFO\\] '(cronbach_alpha|omega|icc)' reported with ",
                                       "(a confidence interval that|one confidence bound only)"), r_msgs)]
          if (length(r_hit)) res[[guidance_col]][i] <- sub("^\\[INFO\\] ", "", r_hit[1])
        }
        # An ANCOVA model without residual degrees of freedom: the adjusted inputs of the row
        # are complete and give nothing, which the input checks say (data kept); the guidance
        # said "No partial input data found" (C3's handoff of the audit of 2026-11-15, after
        # jA-10). Said in the adjusted scope, where those inputs are read.
        if (identical(sfx, "adj") && length(iv_row)) {
          v53 <- iv_row[grepl("^\\[INVALID\\] ANCOVA residual df <= 0: ", iv_row)]
          if (length(v53)) {
            v53_txt <- paste0(
              "The ANCOVA model leaves no residual degrees of freedom (",
              sub("^\\[INVALID\\] ANCOVA residual df <= 0: (.*), so no adjusted estimate can be computed from this row$",
                  "\\1", v53[1]),
              "), so the adjusted inputs of this row give no effect size: check 'n_cov_ancova' ",
              "and the group sizes")
            res[[guidance_col]][i] <- .guidance_join(v53_txt, res[[guidance_col]][i])
          }
        }
        # An average-measures ICC whose label and n_measurements give two numbers of
        # measurements, or whose label gives two, has no estimate (Q-P3-1 of the audit of
        # 2026-11-06): say so, rather than ask for an n_measurements the row has, or one that
        # would not settle a label naming two numbers.
        k_clash_g <- FALSE
        if (!is.null(iv_all) && length(iv_all) >= raw_row_idx && !is.na(iv_all[raw_row_idx])) {
          k_msgs <- strsplit(iv_all[raw_row_idx], "; ", fixed = TRUE)[[1]]
          k_clash_g <- any(grepl(paste0("^\\[INVALID\\] ('n_measurements' = .* disagrees with the ",
                                        "'icc_type' value|'icc_type' value .* names two numbers ",
                                        "of measurements)"), k_msgs))
          if (k_clash_g) {
            res[[guidance_col]][i] <- paste0(
              "The 'icc_type' label and 'n_measurements' give two different numbers of ",
              "measurements (or the label gives two), so the average-measures ICC cannot be ",
              "converted to a single measurement: correct the label or 'n_measurements'")
          }
        }
        cell_bad_i <- !is.null(cell_bad) && length(cell_bad) >= raw_row_idx &&
          !is.na(cell_bad[raw_row_idx]) && nzchar(cell_bad[raw_row_idx])
        if (cell_bad_i) {
          res[[guidance_col]][i] <- .guidance_unread_option(cell_bad[raw_row_idx], opt_labels)
        }
        # A column a route of this measure reads, entered and set to missing by the input
        # checks, which the guidance does not name: said first (audit 2026-11-07b, kM-07: a
        # pearson_r of 1.2, removed, left "No partial input data found").
        gone <- character(0)
        if (!k_clash_g && !cell_bad_i && length(iv_row)) {
          # an inverted or zero-width interval names its triplet by the value column but sets
          # only the interval to missing (mE-06); the user columns are said above. Only the
          # columns the messages clear are read (.guidance_cleared_cols(): not the type a user
          # value is entered as, jA-03; the triples of the 2x2 check, which it writes without
          # quotes), and only those of the data: a column the data do not have was not entered
          v_set <- iv_row[grepl("set to (NA|missing)", iv_row) &
                            !grepl("^\\[INVALID\\] (Inverted CI|Zero-width CI|Zero-width SE bar) for ", iv_row)]
          q_cols <- unique(as.character(unlist(.guidance_cleared_cols(v_set))))
          q_cols <- q_cols[!startsWith(q_cols, "user_") & q_cols %in% names(raw_data)]
          # A column specific to a route counts on its own (a pearson_r of 1.2 cleared, kM-07);
          # a column the routes share (a group size) only beside a route whose own inputs the
          # row fills: once the 2x2 check had its columns read, its n_exp, cleared on a row
          # with no adjusted input, was said to be why the adjusted scope "gives no effect size"
          app_cols <- unique(unlist(lapply(cols_i[intersect(methods_i, names(cols_i))], function(mc) {
            spec <- mc$specific
            spec_l <- if (is.list(spec)) spec else as.list(spec)
            own <- length(spec_l) > 0 && any(vapply(spec_l, .has_any_value, logical(1), row_data = row_data))
            c(unlist(spec), if (own) c(mc$shared, unlist(mc$shared_any)))
          })))
          g0 <- res[[guidance_col]][i]
          gone <- q_cols[q_cols %in% app_cols & vapply(q_cols, function(cl) {
            vv <- row_data[[cl]]
            (is.null(vv) || all(is.na(vv))) && !grepl(paste0("'", cl, "'"), g0, fixed = TRUE)
          }, logical(1))]
          if (length(gone)) {
            s_txt <- paste0("The value", if (length(gone) > 1) "s" else "", " entered in ",
                            paste0("'", gone, "'", collapse = " and "),
                            if (length(gone) > 1) " were" else " was",
                            " set to missing by the input checks (see the flags)")
            res[[guidance_col]][i] <- if (.guidance_generic(g0)) {
              paste0(s_txt, ", so this row gives no effect size: correct the value")
            } else .guidance_join(s_txt, g0)
          }
        }
        # A column named here may have been entered and then set to missing by the input
        # checks (a negative SD, an inverted interval): say so rather than ask for it as if
        # it were absent (audit 2026-10-07).
        iv <- if (!is.null(object)) attr(object, "input_validation") else NULL
        g_txt <- res[[guidance_col]][i]
        if (!k_clash_g && !is.null(iv) && length(iv) >= raw_row_idx && !is.na(iv[raw_row_idx]) &&
            nzchar(iv[raw_row_idx]) && nzchar(g_txt)) {
          v_msgs <- strsplit(iv[raw_row_idx], "; ", fixed = TRUE)[[1]]
          v_msgs <- v_msgs[grepl("set to (NA|missing)", v_msgs)]
          named <- unique(regmatches(g_txt, gregexpr("'[A-Za-z0-9_.]+'", g_txt))[[1]])
          # the columns the messages clear (.guidance_cleared_cols(), jA-03 and the 2x2 triples)
          cleared <- paste0("'", unique(as.character(unlist(.guidance_cleared_cols(v_msgs)))), "'")
          rejected <- named[named %in% cleared]
          # the user value set to missing is already said above (nB-03), and so are the
          # columns of the note above (kM-07)
          if (isTRUE(u_dropped)) rejected <- setdiff(rejected, u_col)
          rejected <- setdiff(rejected, paste0("'", gone, "'"))
          if (length(rejected)) {
            res[[guidance_col]][i] <- paste0(
              g_txt, ". Entered, but set to missing by the input checks (see the flags): ",
              paste(rejected, collapse = ", "))
          }
        }
        # the sizes and counts read as missing (mE-03)
        if (nzchar(size_note)) {
          g0 <- res[[guidance_col]][i]
          res[[guidance_col]][i] <- if (startsWith(g0, "No partial input data found")) size_note else
            paste0(g0, ". ", size_note)
        }
      }
    }
  }

  return(res)
}

#' Group sizes of 0 or fewer, counts below 0 and person-times of 0 or fewer, read as
#' missing (audit 2026-11-07, mE-03; the person-time, audit 2026-11-07b, kD-09)
#'
#' Under correct_inputs = FALSE such a value stays in the data, and every route reads it
#' as missing: a group size through .size_or_na() (Q-P2-1 of 2026-11-06), a margin or a
#' cell of a 2x2 table through .count_or_na() (mM-03; a count of 0 is data), a person-time
#' through es_from_cases_time(). The guidance reads the row the same way and names those
#' values.
#' @param row_data one row of raw_data, as a list
#' @return the note ("" when nothing is read as missing), with attr "row_data", the row
#'   with those values set to NA
#' @noRd
.guidance_size_read_as_missing <- function(row_data) {
  num <- function(nm) {
    v <- row_data[[nm]]
    if (is.null(v) || length(v) != 1) NA_real_ else suppressWarnings(as.numeric(v))
  }
  fmt <- function(v) format(v, trim = TRUE, scientific = FALSE)
  sizes <- counts <- character(0)
  for (nm in c("n_exp", "n_nexp", "n_sample")) {
    v <- num(nm)
    if (is.finite(v) && v <= 0) {
      sizes <- c(sizes, paste0("'", nm, "' = ", fmt(v)))
      row_data[[nm]] <- NA
    }
  }
  for (nm in c("n_cases", "n_controls", "n_cases_exp", "n_cases_nexp",
               "n_controls_exp", "n_controls_nexp")) {
    v <- num(nm)
    if (is.finite(v) && v < 0) {
      counts <- c(counts, paste0("'", nm, "' = ", fmt(v)))
      row_data[[nm]] <- NA
    }
  }
  # a person-time of 0 or below, which es_from_cases_time() reads as missing (audit
  # 2026-11-07b, kD-09, the case mE-03 left)
  times <- character(0)
  for (nm in c("time_exp", "time_nexp")) {
    v <- num(nm)
    if (is.finite(v) && v <= 0) {
      times <- c(times, paste0("'", nm, "' = ", fmt(v)))
      row_data[[nm]] <- NA
    }
  }
  is_are <- function(x) if (length(x) > 1) " are" else " is"
  out <- c(
    if (length(sizes)) paste0(paste(sizes, collapse = " and "), is_are(sizes),
                              " read as missing (a group needs at least one participant)"),
    if (length(counts)) paste0(paste(counts, collapse = " and "), is_are(counts),
                               " read as missing (a count cannot be negative)"),
    if (length(times)) paste0(paste(times, collapse = " and "), is_are(times),
                              " read as missing (a person-time must be positive)"))
  note <- if (length(out)) paste(out, collapse = ". ") else ""
  attr(note, "row_data") <- row_data
  note
}

#' Guidance for a correlation at n_sample <= 3 (audit 2026-11-07, mE-04): a Pearson,
#' Spearman or Fisher's z correlation keeps no standard error there, so it gives no
#' effect size under any measure, and a user r or z converted to another measure none
#' either. nB-06 said so for cor_to_smd = "mathur" only.
#' @param n the sample size, `what` the columns or value concerned
#' @noRd
.guidance_cor_small_n <- function(n, what) {
  paste0("'n_sample' = ", format(n, trim = TRUE, scientific = FALSE),
         " is too small (a correlation needs n_sample above 3 for its standard error), so ",
         what, " gives no effect size")
}

#' Guidance that says nothing was found ("No partial input data found ...", or empty)
#' @noRd
.guidance_generic <- function(x) {
  length(x) != 1 || is.na(x) || !nzchar(x) || startsWith(x, "No partial input data found")
}

#' Two pieces of guidance joined into one (audit 2026-11-07b, kM-05)
#'
#' The generic "No partial input data found" is dropped beside another message, and a
#' message that ends with a full stop does not get a second one ("columns.. Alternatively").
#' @param a,b character scalars (NA for nothing)
#' @noRd
.guidance_join <- function(a, b) {
  ok <- function(x) length(x) == 1 && !is.na(x) && nzchar(x)
  if (.guidance_generic(a)) return(if (ok(b)) b else if (ok(a)) a else "")
  if (.guidance_generic(b)) return(a)
  paste0(sub("[.]+$", "", a), ". ", b)
}

#' The columns the input checks set to missing, read from their messages
#'
#' A "set to missing" message names the columns it clears between quotes, and the guidance
#' reads them (audit 2026-11-07b, kM-07). Two kinds of text are not such columns: the type a
#' user value is entered or read as ("entered as 'rd'", "read as 'icc'"), which the guidance
#' took for a column the user had filled (audit 2026-11-15, jA-03), and the sizes a check
#' names as derived, which are written without quotes on purpose. The 2x2 check of a group
#' names its three columns without quotes ("n_cases_exp + n_controls_exp != n_exp"), and they
#' were not read (C3's handoff of the audit of 2026-11-15): its five triples are read. Where
#' the total of the overall one is a sum .check_data() derived from the two groups (C4's
#' handoff H-C4-3), the check compares the margins with the two groups ("n_cases + n_controls
#' != n_exp + n_nexp") and clears the two margins only, which are read. The form "n_cases +
#' n_controls != n_sample" is therefore written only beside an 'n_sample' the user entered,
#' and its three columns are read (C3's handoff H-C3-2).
#' @param msgs the input-validation messages of a row
#' @return a character vector of column names, one element per message (a list)
#' @noRd
.guidance_cleared_cols <- function(msgs) {
  lapply(msgs, function(z) {
    if (!grepl("set to (NA|missing)", z)) return(character(0))
    z2 <- gsub("(entered|read|typed) as '[^']*'", "", z)
    cols <- gsub("'", "", unlist(regmatches(z2, gregexpr("'[A-Za-z0-9_.]+'", z2))), fixed = TRUE)
    v7 <- regmatches(z, regexec(
      "^\\[INVALID\\] 2x2 inconsistency: ([a-z_]+) \\+ ([a-z_]+) != ([a-z_]+) \\(sum=", z))[[1]]
    if (length(v7) == 4L) cols <- c(cols, v7[2:4])
    mg <- regmatches(z, regexec(
      "^\\[INVALID\\] 2x2 inconsistency: ([a-z_]+) \\+ ([a-z_]+) != n_exp \\+ n_nexp \\(sum=", z))[[1]]
    if (length(mg) == 3L) cols <- c(cols, mg[2:3])
    unique(cols)
  })
}

#' Guidance for a ratio whose 2x2 table could not be rebuilt (audit 2026-11-15, jI-02)
#'
#' convert_df() keeps the refusals of the reconstruction behind a converted odds ratio or
#' risk ratio (attr "or_rr_fit_refused", interface I-2). On a row without an estimate the
#' guidance says why the converted ratio is missing and what gives it, as the warning of
#' convert_df() does, rather than ask for the columns of another route of the same
#' reconstruction, which would give nothing either.
#' @param cause "none", "ambiguous", "rotation" or "too_large"
#' @param direction "or_to_rr" or "rr_to_or"
#' @param method the value of that option on the row
#' @param what who gave the ratio ("The odds ratio entered", a user value)
#' @noRd
.guidance_fit_refusal <- function(cause, direction, method, what) {
  or_rr <- identical(direction, "or_to_rr")
  other <- if (or_rr) "risk ratio" else "odds ratio"
  opt <- if (or_rr) "or_to_rr" else "rr_to_or"
  # the cause and the remedy are those of the warning (.fit_refusal_why(),
  # R/internal_or_rr_fit.R: one text for both, H-C4-2), without its final full stop
  why <- .fit_refusal_why(if (or_rr) "or_to_rr" else "rr_to_or", method, cause)
  sub("\\.$", "", paste0(what, " gives no ", other, " (", opt, " = '", method, "'): ",
                         why[["cause"]], " ", why[["remedy"]]))
}

#' The routes whose ratio goes through one direction of the 2x2 reconstruction (jI-02)
#' @param direction "or_to_rr" (the odds ratio routes) or "rr_to_or" (the risk ratio routes)
#' @param row_data the row, for the ratio the logistic-regression route carries
#' @noRd
.guidance_fit_routes <- function(direction, row_data) {
  has <- function(nm) {
    v <- row_data[[nm]]
    !is.null(v) && length(v) == 1 && !is.na(v)
  }
  if (identical(direction, "or_to_rr")) {
    c("or", "or_se", "or_ci", "or_pval", if (has("or") || has("logor") || !(has("rr") || has("logrr"))) "logreg_t")
  } else {
    c("rr_se", "rr_ci", "rr_pval", if (has("rr") || has("logrr")) "logreg_t")
  }
}

#' Guidance for a user value without an estimate, read on the record of the user route
#'
#' convert_df() records what the user route made of every value entered (attr
#' "user_no_se", interface I-1 of the audits of 2026-11-07b and 2026-11-15): the reason a
#' value gives no effect size, the columns that would give one (`needs`) and the degrees of
#' freedom the route read (`df`). The guidance says that reason and asks for those columns,
#' and nothing else: a value "cannot be converted" only when the route found the type
#' unable to give the measure requested (`reason` "unreachable"). It never restates a
#' condition of the route (jA-01: the probe of .user_type_reaches() asked for a sample size
#' where the margins or the baseline risk were missing; jA-06: the degrees of freedom were
#' computed again with the formula of a crude d).
#' @param rec one line of the record (this row and scope)
#' @param raw_lab the label as entered (NA for an empty one)
#' @param v the value, `measure` the measure of the object, `sfx` "crude" or "adj"
#' @param row_data the row (the covariate count, the sizes and the ICC columns it prints)
#' @param scale_val the analysis scale of measure (for a value the scale refuses)
#' @param fit_method the option of a refused 2x2 reconstruction on this row (attr
#'   "or_rr_fit_refused"), NA when unknown
#' @param mathur_small_n the n_sample of a row converted with cor_to_smd = "mathur" when it is
#'   3 or fewer (.row_required_columns()), NA otherwise
#' @return the message, or NA where the record gives no reason the guidance can say
#' @noRd
.guidance_user_record <- function(rec, raw_lab, v, measure, sfx, row_data,
                                  scale_val = NA_character_, fit_method = NA_character_,
                                  mathur_small_n = NA_real_) {
  mathur_small_n <- suppressWarnings(as.numeric(mathur_small_n))
  if (length(mathur_small_n) != 1) mathur_small_n <- NA_real_
  num <- function(nm) {
    x <- row_data[[nm]]
    if (is.null(x) || length(x) != 1) NA_real_ else suppressWarnings(as.numeric(x))
  }
  fmt <- function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE)
  reason <- as.character(rec$reason[1])
  if (is.na(reason)) return(NA_character_)
  needs <- as.character(rec$needs[1])
  df <- suppressWarnings(as.numeric(rec$df[1]))
  type <- as.character(rec$type[1])
  has_var <- isTRUE(rec$has_var[1])
  lab_set <- length(raw_lab) == 1 && !is.na(raw_lab) && nzchar(raw_lab)
  who <- if (lab_set) paste0("the value entered as '", raw_lab, "'") else
    paste0("the value in 'user_es_", sfx, "' (no type entered, read as '", type,
           "', the measure requested)")
  Who <- paste0(toupper(substr(who, 1, 1)), substring(who, 2))
  no_var <- paste0(Who, " has neither a usable standard error nor a usable confidence interval")
  cols_txt <- function(x) {
    cs <- if (length(x) != 1 || is.na(x) || !nzchar(x)) character(0) else
      trimws(strsplit(x, "+", fixed = TRUE)[[1]])
    cs <- cs[nzchar(cs)]
    if (!length(cs)) NA_character_ else paste0("'", cs, "'", collapse = " + ")
  }
  need_txt <- cols_txt(needs)
  unreach <- paste0("The value entered as '", if (lab_set) raw_lab else type, "' cannot be converted to '",
                    measure, "' (see ?es_from_user_", sfx, " for the conversions available)")
  se_cols <- paste0("the standard error ('user_se_", sfx, "') or the interval ('user_ci_lo_", sfx,
                    "' + 'user_ci_up_", sfx, "') the study reports")
  q_cov <- num("n_cov_ancova")
  smd <- type %in% c("d", "g", "md", "dw", "gw", "mdw")
  # a value without a variance (Q6) also gets an estimate from the standard error or the
  # interval the study reports, where its type gives the measure with them and no size: the
  # user route is asked (.user_type_reaches(), "none"), as on 0222fd2. A value converted to
  # another family needs the size whatever its SE, and is not offered it (kD-08)
  se_alt <- function(lead) {
    if (has_var || is.na(type)) return("")
    if (isTRUE(.user_type_reaches(if (lab_set) type else NA, measure, "none"))) paste0(lead, se_cols) else ""
  }
  switch(reason,
    unreachable = unreach,
    # dw, gw, mdw: a d under dw or a g under gw without a standard error, which the study's own
    # gives (needs "user_se_<scope>"): the search of the user route asks for it. A type that never
    # gives the measure is recorded "unreachable" by the route itself (C4's handoff H-C4-1)
    within_measure = NA_character_,
    no_se = paste0(no_var, ": add ", se_cols),
    no_sizes = if (is.na(need_txt)) NA_character_ else paste0(
      if (has_var) paste0(Who, " is converted to '", measure, "' with ") else
        paste0(no_var, ", and its standard error is computed from "),
      if (grepl("n_exp|n_nexp", needs)) "the group sizes" else "the sample size",
      ", which the row does not give: add ", need_txt, se_alt(", or ")),
    no_arms = if (is.na(need_txt)) NA_character_ else paste0(
      Who, " is converted to '", measure, "' with the sizes of the two groups, which the row ",
      "does not give: add ", need_txt),
    no_baseline_risk = paste0(
      Who, " is converted to '", measure, "' with the risk of the event in the non-exposed ",
      "group, which the row does not give: add ", if (is.na(need_txt)) "'baseline_risk'" else need_txt),
    no_margins = if (is.na(need_txt)) paste0(
      Who, " is converted to '", measure, "' through its 2x2 table, and the margins entered ",
      "leave a group empty: check 'n_cases', 'n_controls' and the group sizes") else paste0(
      Who, " is converted to '", measure, "' through its 2x2 table, which needs the margins ",
      "the row does not give: add ", need_txt),
    mathur_inputs = if (is.na(need_txt)) NA_character_ else paste0(
      Who, " is converted to '", measure, "' with cor_to_smd = 'mathur', which needs the ",
      "unit and the standard deviation of the predictor: add ", need_txt),
    no_cov_outcome_r = paste0(
      no_var, ", and its standard error computed from the group sizes needs the ",
      "correlation between the covariate and the outcome, as for 'cohen_d_adj': add ",
      if (is.na(need_txt)) "'cov_outcome_r'" else need_txt, se_alt(", or ")),
    no_residual_df = paste0(
      Who, " gives no effect size: ",
      if (is.finite(q_cov) && q_cov < 0) paste0("'n_cov_ancova' = ", fmt(q_cov),
                                                 " is not a number of covariates")
      else paste0(
        "'n_cov_ancova' = ", fmt(q_cov), " leaves no residual degrees of freedom (",
        if (smd) "n_exp + n_nexp - 2 - n_cov_ancova" else "n_sample - 3 - n_cov_ancova",
        if (is.finite(df)) paste0(" = ", fmt(df)) else " is 0 or less", ")"),
      ". Check 'n_cov_ancova' and the ", if (smd) "group sizes" else "sample size", se_alt(", or add ")),
    df_le_1 = paste0(
      "Hedges' correction needs more than 1 degree of freedom (",
      if (type %in% c("r", "z")) "n_sample - 2" else if (identical(rec$scope[1], "adjusted"))
        "n_exp + n_nexp - 2 - n_cov_ancova" else "n_exp + n_nexp - 2",
      if (is.finite(df)) paste0(" = ", fmt(df)) else " is 1 or less",
      "), so ", who, " gives no effect size: check the group sizes"),
    within_df_le_1 = paste0(
      "Hedges' correction of a within-group effect needs more than 1 degree of freedom ",
      "(n_exp - 1", if (is.finite(df)) paste0(" = ", fmt(df)) else " is 1 or less",
      "), so ", who, " gives no effect size: check the size of the group"),
    small_n = if (is.finite(mathur_small_n)) paste0(
      "'n_sample' = ", fmt(mathur_small_n), " is too small for cor_to_smd = 'mathur' (the variance ",
      "needs n_sample above 3), so ", who, " gives no effect size") else
      .guidance_cor_small_n(.user_cor_n(num("n_exp"), num("n_nexp"), num("n_sample")), who),
    table_none = , table_ambiguous = , table_rotation = , table_too_large = {
      # the direction of the conversion is that of the measure requested (a risk ratio from an
      # odds ratio under rr, the reverse under or), the option that of the refusal
      dir <- if (measure %in% c("or", "logor")) "rr_to_or" else "or_to_rr"
      meth <- fit_method
      if (length(meth) != 1 || is.na(meth) || !nzchar(meth)) {
        meth <- as.character(row_data[[dir]])
        if (length(meth) != 1 || is.na(meth) || !nzchar(meth)) {
          meth <- if (dir == "or_to_rr") "metaumbrella_cases" else "metaumbrella"
        }
      }
      .guidance_fit_refusal(sub("^table_", "", reason), dir, meth, Who)
    },
    scale_blocked = .guidance_scale_blocked(measure, scale_val, if (lab_set) raw_lab else type,
                                            blank = !lab_set, sfx = sfx),
    out_of_domain = , cor_edge = {
      fl <- if (identical(type, "icc")) {
        .user_icc_floor(num("n_measurements"), num("n_sample"), row_data[["icc_type"]])
      } else -1
      .guidance_user_out_of_range(type, v, raw_lab, sfx, icc_floor = fl)
    },
    cor_out_of_range = paste0(
      Who, " is converted to a correlation outside -1 to 1 (the biserial correlation of a large ",
      "d under smd_to_cor = 'viechtbauer'), which has no Fisher's z, so it gives no effect size ",
      "under measure = 'z'. Use smd_to_cor = 'lipsey_cooper', or check the value"),
    label_unknown = .guidance_unread_label(raw_lab, .user_normalise_type(raw_lab)$refused_kind, sfx),
    label_blank_refused = paste0(
      "The value in 'user_es_", sfx, "' has no type, and under measure = '", measure,
      "' an entered value is read only with its type (a ratio on its natural or its log ",
      "scale): add ", if (is.na(need_txt)) paste0("'user_es_original_measure_", sfx, "'") else need_txt),
    other_measure = paste0(
      "The value entered as '", if (lab_set) raw_lab else type, "' is a measure of its own, used ",
      "only under measure = ", if (type %in% c("rp", "zp")) "'rp' or 'zp'" else paste0("'", type, "'"),
      " (see ?es_from_user_", sfx, ")"),
    scope_not_read = paste0(
      "Under measure = '", measure, "' the adjusted user columns are not read, so the value in ",
      "'user_es_", sfx, "' gives no effect size"),
    no_user_route = paste0(
      "Under measure = '", measure, "' no user column is read, so the value in 'user_es_", sfx,
      "' gives no effect size", if (identical(measure, "sem")) paste0(
        ": enter the standard error of measurement in 'sem', with 'n_sample' (or its 'sem_se', ",
        "or 'sem_ci_lo' + 'sem_ci_up')") else ""),
    NA_character_)
}

# answers of .user_type_reaches(), per session
.guidance_reach_env <- new.env(parent = emptyenv())

#' Whether a user value of a given type gives the measure requested
#'
#' Read on the user route itself, es_from_user_crude(), and on the columns summary() reads
#' for the measure (.extract_es()), not on a copy of its conversion rules: the guidance asks
#' for a standard error, a label or a sample size only where adding it gives an estimate
#' (audit 2026-11-07b, kM-06, kD-10, kD-08, kD-03). The value carries a standard error;
#' with `sizes = "all"` the row has two groups of 50, n_sample, both margins and a baseline
#' risk, with "none" no size. The analysis scales are the identity: a value a transformed
#' scale refuses is said by its own message. The answer depends on the type and the
#' measure only, and is kept for the session. The value of a risk difference is 0.1: at 0.3
#' it equalled the baseline risk of the probe's row, the risk of the exposed group fell to
#' 0, and rd was said not to reach or and rr (audit 2026-11-15, jA-02). Since that audit the
#' guidance reads the record of the user route (.guidance_user_record()); the probe serves
#' an object of an earlier version, whose record holds only the values without a standard
#' error, and the permanent sweeps.
#' @param type canonical type (.user_normalise_type()), NA for an empty label (read as the
#'   measure requested)
#' @param measure the measure of the metaConvert object
#' @param sizes "all" or "none"
#' @return logical scalar
#' @noRd
.user_type_reaches <- function(type, measure, sizes = c("all", "none")) {
  sizes <- match.arg(sizes)
  if (length(type) != 1 || length(measure) != 1 || is.na(measure)) return(FALSE)
  key <- paste(if (is.na(type)) "<blank>" else type, measure, sizes, sep = "\r")
  hit <- .guidance_reach_env[[key]]
  if (!is.null(hit)) return(hit)
  tm <- if (is.na(type)) measure else type
  v <- if (tm %in% c("or", "rr", "irr", "hr")) 1.5 else if (tm %in% "nnt") 5 else
    if (tm %in% c("alpha", "omega", "icc")) 0.8 else if (tm %in% "rd") 0.1 else 0.3
  a <- list(user_es_original_measure_crude = if (is.na(type)) NA_character_ else type,
            user_es_crude = v, user_se_crude = 0.1,
            user_ci_lo_crude = NA_real_, user_ci_up_crude = NA_real_,
            user_es_target_measure_crude = measure,
            alpha_to_es = "raw", icc_to_es = "raw", omega_to_es = "raw", prop_to_es = "raw")
  if (identical(sizes, "all")) {
    a <- c(a, list(n_exp = 50, n_nexp = 50, n_sample = 100, n_cases = 40, n_controls = 60,
                   baseline_risk = 0.3))
  }
  r <- tryCatch(suppressWarnings(suppressMessages(do.call(es_from_user_crude, a))),
                error = function(e) NULL)
  ok <- FALSE
  if (is.data.frame(r) && nrow(r) > 0L) {
    e <- tryCatch(.extract_es(r, measure, FALSE), error = function(e) NULL)
    ok <- !is.null(e) && isTRUE(is.finite(e$value[1]) && is.finite(e$se_value[1]))
  }
  assign(key, ok, envir = .guidance_reach_env)
  ok
}

#' Guidance for the user value of one scope, on a row without an estimate
#'
#' What the route made of the value decides the message: convert_df()'s record of the
#' values without a usable standard error or interval (`q6`: the reason they give no
#' estimate and the columns that would give one, I-1 of the audit of 2026-11-07b), the
#' type and the measure (.user_type_reaches()), the checks of the value. Returns NA where
#' the near-miss search of .diagnose_missing_data() says what is missing (a standard error
#' the type can use, the inputs of cor_to_smd = "mathur" on a complete row).
#' @param q6 NULL, or the row of the record for this row and scope
#' @param u_typ .user_normalise_type() of the label
#' @param t_eff the type the value is read as (the measure requested for an empty label)
#' @param lab_set,has_var whether a label, and a standard error or both bounds, are entered
#' @param raw_lab the label as entered, `v` the value
#' @param cols_i .row_required_columns() of the row
#' @noRd
.guidance_user_value <- function(q6, u_typ, t_eff, lab_set, raw_lab, v, measure, sfx,
                                 has_var, row_data, cols_i, blocked = FALSE,
                                 scale_val = NA_character_) {
  num <- function(nm) {
    x <- row_data[[nm]]
    if (is.null(x) || length(x) != 1) NA_real_ else suppressWarnings(as.numeric(x))
  }
  who <- if (lab_set) paste0("the value entered as '", raw_lab, "'") else
    paste0("the value in 'user_es_", sfx, "' (no type entered, read as '", t_eff,
           "', the measure requested)")
  Who <- paste0(toupper(substr(who, 1, 1)), substring(who, 2))
  unreach <- paste0("The value entered as '", raw_lab, "' cannot be converted to '", measure,
                    "' (see ?es_from_user_", sfx, " for the conversions available)")
  no_var <- paste0(Who, " has neither a usable standard error nor a usable confidence interval")
  # the study's own standard error or interval, where the type gives the measure with it
  se_add <- function(lead) {
    if (!is.na(t_eff) && .user_type_reaches(if (lab_set) t_eff else NA, measure, "none")) {
      paste0(lead, "the standard error ('user_se_", sfx, "') or the interval ('user_ci_lo_", sfx,
             "' + 'user_ci_up_", sfx, "') the study reports")
    } else ""
  }
  cols_txt <- function(x) {
    cs <- if (length(x) != 1 || is.na(x) || !nzchar(x)) character(0) else
      trimws(strsplit(x, "+", fixed = TRUE)[[1]])
    cs <- cs[nzchar(cs)]
    if (!length(cs)) NA_character_ else paste0("'", cs, "'", collapse = " + ")
  }
  no_size <- !is.finite(num("n_sample")) && !(is.finite(num("n_exp")) && is.finite(num("n_nexp")))

  # a scale that refuses the value (F-07): said for a complete row of the measure itself
  if (isTRUE(blocked)) {
    return(if (lab_set && has_var && identical(u_typ$type, measure)) {
      .guidance_scale_blocked(measure, scale_val, raw_lab)
    } else NA_character_)
  }
  # a label that names no measure (C-02 / C-03), with a standard error or without
  if (lab_set && isTRUE(u_typ$unknown)) {
    return(.guidance_unread_label(raw_lab, u_typ$refused_kind, sfx))
  }
  # a value outside the range of the measure it is read as, or a correlation of 1 or -1
  # (nB-03), with a standard error or without (kD-07)
  out_rng <- .guidance_user_out_of_range(
    t_eff, v, raw_lab, sfx,
    icc_floor = if (identical(t_eff, "icc")) {
      .user_icc_floor(num("n_measurements"), num("n_sample"), row_data[["icc_type"]])
    } else -1)
  if (!is.na(out_rng)) return(out_rng)
  # Mathur's conversion of a user r or z at n_sample <= 3 (nB-06)
  if (isTRUE(is.finite(attr(cols_i, "mathur_small_n")))) {
    return(paste0("'n_sample' = ", format(attr(cols_i, "mathur_small_n"), trim = TRUE),
                  " is too small for cor_to_smd = 'mathur' (the variance needs n_sample above 3), ",
                  "so ", who, " gives no effect size"))
  }
  # a correlation at n_sample <= 3 (mE-04): no standard error is asked for where it would
  # give nothing either (kD-04)
  if (isTRUE(is.finite(attr(cols_i, "cor_small_n"))) &&
      isTRUE(startsWith(attr(cols_i, "cor_small_what"), "the value entered"))) {
    return(paste0(.guidance_cor_small_n(attr(cols_i, "cor_small_n"), who),
                  if (!has_var) se_add(": add ") else ""))
  }
  # what the route made of a value without a usable standard error or interval
  if (!is.null(q6) && !isTRUE(q6$estimate[1])) {
    reason <- as.character(q6$reason[1])
    needs <- if ("needs" %in% names(q6)) as.character(q6$needs[1]) else NA_character_
    reach <- .user_type_reaches(if (lab_set) t_eff else NA, measure)
    msg <- switch(if (is.na(reason)) "other" else reason,
      # dw, gw, mdw: a type that gives the measure with a standard error is asked for one
      # (the search does it); another cannot be converted to it, even with one (kD-10)
      within_measure = if (lab_set && !reach) unreach else NA_character_,
      unreachable = if (lab_set) unreach else NA_character_,
      no_cov_outcome_r = paste0(
        no_var, ", and its standard error computed from the group sizes needs the ",
        "correlation between the covariate and the outcome, as for 'cohen_d_adj': add ",
        if (is.na(cols_txt(needs))) "'cov_outcome_r'" else cols_txt(needs), se_add(", or ")),
      no_residual_df = paste0(
        no_var, ", and its standard error computed from the group sizes needs residual ",
        "degrees of freedom: with 'n_cov_ancova' = ",
        format(num("n_cov_ancova"), trim = TRUE, scientific = FALSE),
        " covariates none is left (n_exp + n_nexp - 2 - n_cov_ancova must be above 0). ",
        "Check 'n_cov_ancova' and the group sizes", se_add(", or add ")),
      no_sizes = if (is.na(cols_txt(needs))) NA_character_ else paste0(
        no_var, ", and its standard error is computed from the ",
        if (t_eff %in% c("r", "z")) "sample size" else "group sizes",
        ", which the row does not give: add ", cols_txt(needs), se_add(", or ")),
      mathur_inputs = if (is.na(cols_txt(needs))) NA_character_ else paste0(
        Who, " is converted to '", measure, "' with cor_to_smd = 'mathur', which needs the ",
        "unit and the standard deviation of the predictor: add ", cols_txt(needs)),
      df_le_1 = {
        ar <- .fill_arms(num("n_exp"), num("n_nexp"), num("n_sample"))
        df <- ar$n_exp + ar$n_nexp - 2
        paste0("The group sizes leave ",
               if (is.finite(df)) paste0(format(df, trim = TRUE), " degree", if (df == 1) "" else "s")
               else "too few degrees", " of freedom (n_exp + n_nexp - 2), too few for Hedges' ",
               "correction, so ", who, " gives no effect size: check the group sizes")
      },
      small_n = .guidance_cor_small_n(num("n_sample"), who),
      NA_character_)
    if (!is.na(msg)) return(msg)
  }
  # a type the user route never converts to this measure: a standard error would give no
  # estimate either (kM-06, kD-10)
  if (lab_set && !is.na(u_typ$type) && !.user_type_reaches(u_typ$type, measure)) return(unreach)
  # a complete row converted with cor_to_smd = "mathur": the search names its inputs and
  # n_sample (C-14, nE-05)
  if (has_var && lab_set && isTRUE(attr(cols_i, "mathur_user"))) return(NA_character_)
  # a value with its standard error converted with the sample size, which the row does not
  # give (kD-08): it can be converted
  if (has_var && lab_set && no_size && !.user_type_reaches(u_typ$type, measure, "none")) {
    return(paste0(Who, " is converted to '", measure, "' with the sample size, which the row ",
                  "does not give: add 'n_sample' (or 'n_exp' + 'n_nexp')"))
  }
  # a complete row otherwise not converted, for a reason the route does not record
  if (has_var && lab_set) return(unreach)
  NA_character_
}


#' The columns each method needs on ONE row, where that depends on the row
#'
#' .method_required_columns() is the same for every row; what a route needs beyond it
#' can depend on the conversion the row is read with (audit 2026-11-02b):
#' - B-05 / F-08: a ratio of another binary family. Under measure = "or" an RR route
#'   needs the margins (rr_to_or = "metaumbrella"), the arm sizes ("dipietrantonj") or
#'   baseline_risk ("grant"), and an RD route baseline_risk; under "rr" an OR route needs
#'   the margins (or_to_rr = "metaumbrella_cases" / "_exp", "dipietrantonj") or
#'   baseline_risk ("grant"), and an RD route baseline_risk. The logistic-regression
#'   route follows the ratio it carries. "transpose" needs nothing more.
#' - C-14: under cor_to_smd = "mathur" (measures d, g, or), a correlation needs
#'   unit_increase_iv and, unless unit_type = "sd", sd_iv: the correlation routes, and a
#'   user value entered as r or z.
#' - G-15: under icc_agreement_se = "drop", an agreement ICC (a blank type is agreement)
#'   needs its own SE or interval.
#' The per-row columns or_to_rr, rr_to_or, cor_to_smd and unit_type hold the argument of
#' convert_df() where the cell was blank.
#' @param user_type the type of the row's user value (.user_normalise_type())
#' @return method_cols, with attr "mathur_user" TRUE when the row's user value is a
#'   correlation that still lacks a column of the Mathur conversion
#' @noRd
.row_required_columns <- function(method_cols, row_data, measure,
                                  user_type = NA_character_, icc_drop = FALSE,
                                  sfx = "crude") {
  cell <- function(nm) {
    v <- row_data[[nm]]
    if (is.null(v) || !length(v)) NA else v[[1]]
  }
  txt <- function(nm) {
    v <- cell(nm)
    if (length(v) != 1 || is.na(v)) NA_character_ else tolower(trimws(as.character(v)))
  }
  has <- function(nm) {
    v <- cell(nm)
    length(v) == 1 && !is.na(v) && nzchar(as.character(v))
  }
  add_shared <- function(m, cols) {
    if (m %in% names(method_cols)) method_cols[[m]]$shared <<- union(method_cols[[m]]$shared, cols)
  }
  set_any <- function(m, sets) {
    if (m %in% names(method_cols)) method_cols[[m]]$shared_any <<- sets
  }
  # one complete set of margins identifies the table (any three determine the fourth)
  cases_sets <- list(c("n_cases", "n_controls"), c("n_exp", "n_nexp", "n_cases"),
                     c("n_exp", "n_nexp", "n_controls"))
  arms_sets <- list(c("n_exp", "n_nexp"), c("n_cases", "n_controls", "n_exp"),
                    c("n_cases", "n_controls", "n_nexp"))
  need_conv <- function(m, conv, sets) {
    if (identical(conv, "grant")) {
      add_shared(m, "baseline_risk")
    } else if (!is.null(sets)) {
      set_any(m, sets)
    }
  }
  has_or <- has("or") || has("logor")
  has_rr <- has("rr") || has("logrr")
  if (measure %in% c("or", "logor")) {
    conv <- txt("rr_to_or")
    if (is.na(conv)) conv <- "metaumbrella"
    sets <- switch(conv, metaumbrella = cases_sets, dipietrantonj = NULL, NULL)
    rr_routes <- c("rr_se", "rr_ci", "rr_pval", if (has_rr && !has_or) "logreg_t")
    for (m in rr_routes) {
      need_conv(m, conv, sets)
      if (identical(conv, "dipietrantonj")) add_shared(m, c("n_exp", "n_nexp"))
    }
    for (m in c("rd_se", "rd_ci", "rd_pval")) add_shared(m, "baseline_risk")
  } else if (measure %in% c("rr", "logrr")) {
    conv <- txt("or_to_rr")
    if (is.na(conv)) conv <- "metaumbrella_cases"
    sets <- switch(conv, metaumbrella_cases = cases_sets, metaumbrella_exp = arms_sets,
                   dipietrantonj = arms_sets, NULL)
    or_routes <- c("or", "or_se", "or_ci", "or_pval", if (has_or && !has_rr) "logreg_t")
    for (m in or_routes) need_conv(m, conv, sets)
    for (m in c("rd_se", "rd_ci", "rd_pval")) add_shared(m, "baseline_risk")
  }
  mathur_user <- FALSE
  mathur_small_n <- NA_real_
  if (measure %in% c("d", "g", "or", "logor") && identical(txt("cor_to_smd"), "mathur")) {
    need <- c("unit_increase_iv", if (!identical(txt("unit_type"), "sd")) "sd_iv")
    for (m in c("pearson_r", "fisher_z", "spearman_r")) add_shared(m, need)
    if (!is.na(user_type) && user_type %in% c("r", "z")) {
      # the user route reads Mathur's variance as 1 / (n_sample - 3), so it needs the
      # sample size too (n_sample, which .check_data() fills from the two arms): without
      # it the row followed the advice and stayed without an estimate (nE-05)
      need_user <- c(need, "n_sample")
      add_shared("user_input_crude", need_user)
      add_shared("user_input_adj", need_user)
      mathur_user <- !all(vapply(need_user, has, logical(1)))
      # an n_sample of 3 or fewer leaves that variance undefined, and the route gives no d
      # (audit 2026-11-06, nB-06, P2's handoff): said, not "cannot be converted"
      nn_m <- suppressWarnings(as.numeric(cell("n_sample")))
      if (length(nn_m) == 1 && is.finite(nn_m) && nn_m <= 3) mathur_small_n <- nn_m
    }
  }
  if (isTRUE(icc_drop) && "icc" %in% names(method_cols)) {
    ty <- suppressWarnings(.normalise_icc_type(cell("icc_type"), warn = FALSE))
    if (is.na(ty) || .icc_is_agreement(ty)) {
      set_any("icc", list("icc_se", c("icc_ci_lo", "icc_ci_up")))
    }
  }
  # A d or g entered without a standard error or an interval takes, under d and g, the
  # standard error its group sizes give two independent groups, and an r or z, under r and
  # z, the one its sample size gives (decision Q6 of the audit of 2026-11-07, mB-01): the
  # sizes are then a source of the variance like the SE or the interval, and a row with
  # them is not asked for an SE. An empty label is read as the measure requested.
  u_shared_any <- function(sets) {
    for (m in intersect(c("user_input_crude", "user_input_adj"), names(method_cols))) {
      method_cols[[m]]$shared_any <<- c(method_cols[[m]]$shared_any, sets)
    }
  }
  if (measure %in% c("d", "g") && (is.na(user_type) || user_type %in% c("d", "g"))) {
    u_shared_any(list(c("n_exp", "n_nexp"), "n_sample"))
  } else if (measure %in% c("r", "z") && (is.na(user_type) || user_type %in% c("r", "z"))) {
    u_shared_any(list("n_sample", c("n_exp", "n_nexp")))
  }
  # A correlation at n_sample <= 3 has no standard error (es_from_pearson_r() and its
  # siblings keep r without one), so it gives no effect size under any measure: a native
  # correlation column, a user r or z without a standard error under r or z (it takes the
  # one of its sample size), and a user r or z converted to another measure (audit
  # 2026-11-07, mE-04). Under cor_to_smd = "mathur" the user value has its own message.
  cor_small_n <- NA_real_
  cor_small_what <- NA_character_
  nn <- suppressWarnings(as.numeric(cell("n_sample")))
  if (length(nn) == 1 && is.finite(nn) && nn > 0 && nn <= 3) {
    u_se <- has(paste0("user_se_", sfx)) ||
      (has(paste0("user_ci_lo_", sfx)) && has(paste0("user_ci_up_", sfx)))
    native <- c("pearson_r", "fisher_z", "spearman_r")[vapply(c("pearson_r", "fisher_z", "spearman_r"), has, logical(1))]
    if (!is.na(user_type) && user_type %in% c("r", "z") && has(paste0("user_es_", sfx)) &&
        is.na(mathur_small_n) && (if (measure %in% c("r", "z")) !u_se else TRUE)) {
      cor_small_n <- nn
      cor_small_what <- paste0("the value entered as '", user_type, "'")
    } else if (length(native)) {
      cor_small_n <- nn
      cor_small_what <- paste0("'", paste(native, collapse = "' and '"), "'")
    }
  }
  attr(method_cols, "mathur_user") <- mathur_user
  attr(method_cols, "mathur_small_n") <- mathur_small_n
  attr(method_cols, "cor_small_n") <- cor_small_n
  attr(method_cols, "cor_small_what") <- cor_small_what
  method_cols
}

#' Guidance for a complete user row refused by the analysis scale (audit 2026-11-02b,
#' F-07): the value is read on the coefficient scale and not re-scaled, so it is not
#' used; the two ways out, as the route's warning gives them. A value entered without a
#' type is refused alike (it is read as the measure requested) and named by its column
#' (audit 2026-11-15, read on the record of the user route).
#' @noRd
.guidance_scale_blocked <- function(measure, scale_val, raw_lab, blank = FALSE, sfx = "crude") {
  native <- switch(measure,
    alpha = "'cronbach_alpha' with 'n_sample' + 'n_items' (or its reported 'cronbach_alpha_se' or interval)",
    omega = "'omega' with 'omega_se' (or 'omega_ci_lo' + 'omega_ci_up')",
    icc   = "'icc' with 'n_sample' + 'n_measurements' (or its reported 'icc_se' or interval)",
    "'prop' (or 'n_cases') with 'n_sample'")
  arg <- paste0(measure, "_to_es")
  paste0(if (isTRUE(blank)) paste0("The value in 'user_es_", sfx, "' (no type entered, read as '",
                                   measure, "', the measure requested)") else
    paste0("The value entered as '", raw_lab, "'"), " is not used: measure = '", measure,
         "' is analysed on the '", scale_val, "' scale (", arg, " = '", scale_val,
         "'), and an entered value is read on the scale of the coefficient. Enter the ",
         "coefficient in ", native, ", or set ", arg, " = 'raw', which changes the scale ",
         "of every row")
}

#' Guidance for a user value outside the range of the measure it is entered as (audit
#' 2026-11-06, nB-03 / nD-13): the user route refuses it (r, rp, rd outside [-1, 1], an
#' NNT inside (-1, 1)), and the guidance said the measure "cannot be converted" into
#' itself. The ranges are those of the input check on the same values: r, rp and rd in
#' [-1, 1], a proportion and omega in [0, 1], alpha at most 1, the ICC in [-1, 1], an NNT
#' not inside (-1, 1), a natural-scale or, rr, irr or hr above 0 (mD-03 / mE-07 of the
#' audit of 2026-11-07). A correlation of exactly 1 or -1 has no standard error (the route keeps r
#' without one). Returns NA when the value is inside its range or its type has none.
#' The lower bound of an ICC is the one the route and the input checks read,
#' .user_icc_floor() of the row (-1/(k - 1) for a consistency ICC of k measurements):
#' with the fixed -1, an ICC of -0.6 at k = 3 was told it "cannot be converted" into an ICC
#' (audit 2026-11-15, jA-05).
#' @param type the canonical type (.user_normalise_type()), `v` the value, `raw_lab` the
#'   label as entered, `sfx` "crude" or "adj", `icc_floor` the lower bound of the row's ICC
#' @noRd
.guidance_user_out_of_range <- function(type, v, raw_lab, sfx, icc_floor = -1) {
  v <- suppressWarnings(as.numeric(v))
  if (length(type) != 1 || is.na(type) || length(v) != 1 || !is.finite(v)) return(NA_character_)
  # A ratio entered on its natural scale (or, rr, irr, hr) is above 0, and an omega lies in
  # [0, 1] and an ICC in [-1, 1], the ranges of the input check and of the user route
  # (audit 2026-11-07, mD-03 / mE-07 and mD-02): those values were told the measure
  # "cannot be converted" into itself.
  spec <- switch(type,
    r     = list("a correlation", "[-1, 1]", abs(v) > 1),
    rp    = list("a partial correlation", "[-1, 1]", abs(v) > 1),
    rd    = list("a risk difference", "[-1, 1]", abs(v) > 1),
    prop  = list("a proportion", "[0, 1]", v < 0 || v > 1),
    alpha = list("an alpha coefficient", "at most 1", v > 1),
    omega = list("an omega coefficient", "[0, 1]", v < 0 || v > 1),
    icc   = {
      fl <- suppressWarnings(as.numeric(icc_floor))
      if (length(fl) != 1 || !is.finite(fl)) fl <- -1
      list("an ICC", paste0("[", format(signif(fl, 4), trim = TRUE, scientific = FALSE), ", 1]"),
           v < fl || v > 1)
    },
    nnt   = list("a number needed to treat", "1 or more in absolute value", abs(v) < 1),
    or    = list("an odds ratio", "above 0", v <= 0),
    rr    = list("a risk ratio", "above 0", v <= 0),
    irr   = list("an incidence rate ratio", "above 0", v <= 0),
    hr    = list("a hazard ratio", "above 0", v <= 0),
    NULL)
  if (is.null(spec)) return(NA_character_)
  col <- paste0("'user_es_", sfx, "'")
  # an empty label is read as the measure requested (the route's passthrough, mD-01). The
  # value is printed as entered: at four significant digits -1.0001 read "-1", a value
  # inside the range said to lie outside it (audit 2026-11-07b, kD-06)
  val <- paste0(format(v, digits = 15, trim = TRUE, scientific = FALSE, drop0trailing = TRUE),
                if (length(raw_lab) != 1 || is.na(raw_lab) || !nzchar(raw_lab)) {
                  paste0(", with no type entered, read as '", type, "', the measure requested")
                } else paste0(", entered as '", raw_lab, "'"))
  if (isTRUE(spec[[3]])) {
    return(paste0("The value entered in ", col, " (", val, ") lies outside the range of ",
                  spec[[1]], " (", spec[[2]], "), so it gives no effect size: check the ",
                  "value and its label"))
  }
  if (type %in% c("r", "rp") && abs(v) == 1) {
    return(paste0("The value entered in ", col, " (", val, ") is a perfect correlation, ",
                  "which has no standard error, so it gives no effect size: check the value"))
  }
  NA_character_
}

#' Guidance for a reliability coefficient that the SEM routes from a score SD refuse
#' (audit 2026-11-06, nD-11): SD x sqrt(1 - rho) needs rho in [0, 1), so a negative
#' coefficient (or one of 1) gives no SEM, and the guidance told the row to add another
#' coefficient. Returns the message, or NA.
#' A coefficient beyond the bounds of the input checks (an ICC above 1 or below its lower
#' bound, an alpha above 1, an omega outside [0, 1]) is set to missing by them under
#' correct_inputs = TRUE before the guidance reads the row, which then asked for the three
#' coefficients again (audit 2026-11-07, mE-08): its value is read from the message of the
#' check (`iv_msgs`, the row's input-validation messages).
#' @noRd
.guidance_sem_reliability_refused <- function(row_data, iv_msgs = character(0)) {
  labs <- c(icc = "ICC", cronbach_alpha = "Cronbach's alpha", omega = "omega")
  out <- character(0)
  for (cf in names(labs)) {
    v <- row_data[[cf]]
    v <- if (is.null(v) || length(v) != 1) NA_real_ else suppressWarnings(as.numeric(v))
    if (is.na(v) && length(iv_msgs)) {
      hit <- iv_msgs[grepl(paste0("^\\[INVALID\\] (Out-of-range|Impossible)[^:]*: '", cf, "' = "),
                           iv_msgs) & grepl("set to missing", iv_msgs, fixed = TRUE)]
      if (length(hit)) {
        num <- regmatches(hit[1], regexpr(paste0("'", cf, "' = [-+0-9.eE]+"), hit[1]))
        v <- suppressWarnings(as.numeric(sub("^.* = ", "", num)))
        if (!length(v)) v <- NA_real_
      }
    }
    if (is.finite(v) && (v < 0 || v >= 1)) {
      out <- c(out, paste0(
        "Score SD + ", labs[[cf]], ": the ", labs[[cf]], " entered ('", cf, "' = ",
        format(signif(v, 4), trim = TRUE, scientific = FALSE), ") is outside [0, 1), and ",
        "SD x sqrt(1 - ", labs[[cf]], ") gives no standard error of measurement from it: ",
        "check the value"))
    }
  }
  if (length(out)) paste(out, collapse = ". ") else NA_character_
}

#' Guidance for a complete user row whose label names no measure (audit 2026-11-02b,
#' C-02 / C-03: the route refuses it with a warning, the guidance names it)
#' @noRd
.guidance_unread_label <- function(raw_lab, kind, sfx) {
  col <- paste0("'user_es_original_measure_", sfx, "'")
  if (identical(kind, "smd")) {
    paste0("The label '", raw_lab, "' in ", col, " does not say whether the value is a ",
           "Cohen's d or a Hedges' g: type 'd' or 'g'")
  } else if (identical(kind, "vr")) {
    paste0("The label '", raw_lab, "' in ", col, " is a ratio of standard deviations on its ",
           "natural scale, which no route converts: enter its logarithm, typed 'logvr' (or ",
           "'logcvr' for a ratio of coefficients of variation)")
  } else {
    paste0("The label '", raw_lab, "' in ", col, " names no effect size measure the package ",
           "reads: type one of ",
           paste(c(.known_es_types(), .user_other_measures()), collapse = ", "))
  }
}

#' Guidance for a row whose formula-option cell could not be read (decision Q3: the row
#' gives no effect size; `txt` is "'cor_to_smd' = 'Cooperr'", from convert_df())
#' @noRd
.guidance_unread_option <- function(txt, labels = NULL) {
  cols <- gsub("' = $|^'", "", regmatches(txt, gregexpr("'[A-Za-z0-9_]+' = ", txt))[[1]])
  poss <- vapply(unique(cols), function(cl) {
    if (!is.null(labels) && cl %in% names(labels)) {
      paste0(" (possible values of '", cl, "': ", labels[[cl]], ")")
    } else ""
  }, character(1))
  paste0("No effect size for this row: the formula option ", txt, " cannot be read",
         paste(poss, collapse = ""),
         ". Correct the cell, or leave it empty to use the argument of convert_df()")
}
