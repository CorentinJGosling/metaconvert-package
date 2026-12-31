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
  out <- list(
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
    # The t or F that compares the changes of the two groups, and their p-values. The two mean
    # changes are optional: they set the direction, and give the mean difference, which is why
    # they are asked for under measure = "md" (.row_required_columns()).
    student_t_change = list(
      specific = c("student_t_change"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    anova_f_change = list(
      specific = c("anova_f_change"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    student_t_change_pval = list(
      specific = c("student_t_change_pval"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    anova_f_change_pval = list(
      specific = c("anova_f_change_pval"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    etasq_change = list(
      specific = c("etasq_change"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    # The difference of the mean changes of the two groups with its dispersion: its md and
    # standard error are those of the md routes, so under md and mdw the standard error needs no
    # group size (as md_se, hE-03); the d, g, correlations and OR need both
    md_change_se = list(
      specific = c("md_change", "md_change_se"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    md_change_ci = list(
      specific = c("md_change", "md_change_ci_lo", "md_change_ci_up"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    md_change_pval = list(
      specific = c("md_change", "md_change_pval"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    # A d or g that compares the changes of the two groups. cohen_d_change_type (how the value
    # was standardized) is required and has no default, as paired_d_type: listed as "shared", a
    # row that carries the value and its group sizes reads "[complete input]: only add
    # 'cohen_d_change_type'"
    cohen_d_change = list(
      specific = c("cohen_d_change"),
      shared   = c("n_exp", "n_nexp", "cohen_d_change_type"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    hedges_g_change = list(
      specific = c("hedges_g_change"),
      shared   = c("n_exp", "n_nexp", "cohen_d_change_type"),
      optional = c("mean_change_exp", "mean_change_nexp")
    ),
    # The z, U and p-value of a Mann-Whitney test, and its z on the changes (the pre-post
    # correlations are optional: they serve the raw-score metric of the changes only)
    mann_whitney_z = list(
      specific = c("mann_whitney_z"),
      shared   = c("n_exp", "n_nexp")
    ),
    mann_whitney_u = list(
      specific = c("mann_whitney_u"),
      shared   = c("n_exp", "n_nexp")
    ),
    mann_whitney_pval = list(
      specific = c("mann_whitney_pval"),
      shared   = c("n_exp", "n_nexp"),
      # whether the p-value is exact (2026-11-29): read when given, never asked for
      optional = c("mann_whitney_pval_exact")
    ),
    mann_whitney_z_change = list(
      specific = c("mann_whitney_z_change"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("r_pre_post_exp", "r_pre_post_nexp")
    ),
    mann_whitney_u_change = list(
      specific = c("mann_whitney_u_change"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("r_pre_post_exp", "r_pre_post_nexp")
    ),
    mann_whitney_pval_change = list(
      specific = c("mann_whitney_pval_change"),
      shared   = c("n_exp", "n_nexp"),
      optional = c("r_pre_post_exp", "r_pre_post_nexp", "mann_whitney_pval_change_exact")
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
    # A blank n_covariates is 0 (QH7 of the broad audit of 59f8bb0), so it is not asked for; it is
    # a column the routes read, `optional`, which the search of the cause of a complete input
    # reads (a negative n_covariates kept under correct_inputs = FALSE, fE-03 of the verification
    # of 2026-11-22: the guidance said that no check names the cause, where the sister ANCOVA
    # routes, whose n_cov_ancova is shared, named it)
    linreg_t = list(
      specific = c("linreg_t"),
      shared   = c("n_sample"),
      optional = "n_covariates"
    ),
    linreg_b_se = list(
      specific = c("linreg_b", "linreg_b_se"),
      shared   = c("n_sample"),
      optional = "n_covariates"
    ),
    linreg_b_ci = list(
      specific = c("linreg_b", "linreg_b_ci_lo", "linreg_b_ci_up"),
      shared   = c("n_sample"),
      optional = "n_covariates"
    ),
    linreg_b_pval = list(
      specific = c("linreg_b", "linreg_b_pval"),
      shared   = c("n_sample"),
      optional = "n_covariates"
    ),

    # 2x2 table
    "2x2" = list(
      specific = c("n_cases_exp", "n_cases_nexp",
                    "n_controls_exp", "n_controls_nexp"),
      shared   = character(0)
    ),
    # The difference between the two groups in slope: its duration is required and has no default;
    # under md the baseline SDs and the group sizes are not asked (.row_required_columns())
    slope_md_se = list(
      specific = c("slope_md", "slope_md_se"),
      shared   = c("slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp", "n_exp", "n_nexp")
    ),
    slope_md_ci = list(
      specific = c("slope_md", "slope_md_ci_lo", "slope_md_ci_up"),
      shared   = c("slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp", "n_exp", "n_nexp")
    ),
    slope_md_t = list(
      specific = c("slope_md", "slope_md_t"),
      shared   = c("slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp", "n_exp", "n_nexp")
    ),
    slope_md_pval = list(
      specific = c("slope_md", "slope_md_pval"),
      shared   = c("slope_duration", "mean_pre_sd_exp", "mean_pre_sd_nexp", "n_exp", "n_nexp")
    ),
    "2x2_sum" = list(
      specific = c("n_cases_exp", "n_cases_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    "2x2_prop" = list(
      specific = c("prop_cases_exp", "prop_cases_nexp"),
      shared   = c("n_exp", "n_nexp")
    ),
    # the categories a row needs depend on the last one it fills (.ordinal_required_columns())
    ordinal_counts = list(
      specific = c("n_cat1_exp", "n_cat2_exp", "n_cat1_nexp", "n_cat2_nexp"),
      shared   = character(0),
      optional = c(.ordinal_cols("exp")[3:7], .ordinal_cols("nexp")[3:7], "n_cat_improved")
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
    # the correlation with the covariate is not asked beside the unadjusted baseline SDs
    # (.row_required_columns())
    ancova_means_se_pre_post = list(
      specific = c("ancova_mean_pre_exp", "ancova_mean_exp", "ancova_mean_pre_nexp", "ancova_mean_nexp",
                    "ancova_mean_pre_se_exp", "ancova_mean_se_exp", "ancova_mean_pre_se_nexp", "ancova_mean_se_nexp"),
      shared    = c("n_exp", "n_nexp", "cov_outcome_r"),
      opened_by = .ancova_pre_cols()
    ),
    ancova_means_ci_pre_post = list(
      specific = c("ancova_mean_pre_exp", "ancova_mean_exp", "ancova_mean_pre_nexp", "ancova_mean_nexp",
                    "ancova_mean_pre_ci_lo_exp", "ancova_mean_pre_ci_up_exp", "ancova_mean_ci_lo_exp",
                    "ancova_mean_ci_up_exp", "ancova_mean_pre_ci_lo_nexp", "ancova_mean_pre_ci_up_nexp",
                    "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp"),
      shared    = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova"),
      opened_by = .ancova_pre_cols()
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
    # with the unadjusted SD of the outcome: offered on a row that gives an adjusted statistic, not
    # on every row that gives the SD of its crude means (`opened_by`)
    ancova_md_sd_pooled = list(
      specific  = c("ancova_md", "mean_sd_pooled"),
      shared    = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova"),
      opened_by = "ancova_md"
    ),
    ancova_md_sd_crude = list(
      specific  = c("ancova_md", "mean_sd_exp", "mean_sd_nexp"),
      shared    = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova"),
      opened_by = "ancova_md"
    ),
    ancova_means_sd_crude = list(
      specific  = c("ancova_mean_exp", "ancova_mean_nexp", "mean_sd_exp", "mean_sd_nexp"),
      shared    = c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova"),
      opened_by = c("ancova_mean_exp", "ancova_mean_nexp")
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
      # (the p-value: a ratio or a risk difference only, .row_required_columns())
      shared_any = list("user_se_adj", c("user_ci_lo_adj", "user_ci_up_adj"), "user_pval_adj")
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
  # The routes that complete a group from n_sample when at least two participants are left
  # (.n_sample_fill_routes(), interface I-J1, read and never copied): one group and n_sample give
  # their sizes as the two groups do, so the sizes are a set of alternatives (bF-05 of the
  # verification of 2026-11-27: a row with n_exp and n_sample was told to add n_nexp, which, added as
  # n_sample - n_exp, gave nothing more, and the cause of the row went unsaid). Whether a row read so
  # has both sizes is read on the sizes the route reads (.route_read_sizes(), in
  # .diagnose_missing_data()): n_sample beside a group that leaves fewer than two participants
  # completes nothing.
  for (m in intersect(.n_sample_fill_routes(), names(out))) {
    sz <- intersect(c("n_exp", "n_nexp"), out[[m]]$shared)
    if (length(sz) != 2L) next
    out[[m]]$shared <- setdiff(out[[m]]$shared, sz)
    out[[m]]$shared_any <- c(out[[m]]$shared_any,
                             list(c("n_exp", "n_nexp"), c("n_exp", "n_sample"), c("n_nexp", "n_sample")))
  }
  out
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

    student_t_change       = "Two-group t of the mean changes",
    anova_f_change         = "Group by time interaction F of a mixed ANOVA",
    student_t_change_pval  = "Two-group t of the mean changes, p-value",
    anova_f_change_pval    = "Group by time interaction F of a mixed ANOVA, p-value",
    etasq_change           = "Partial eta squared of the group by time interaction",
    md_change_se           = "Difference of the mean changes + its SE",
    md_change_ci           = "Difference of the mean changes + its 95% CI",
    md_change_pval         = "Difference of the mean changes + its p-value",
    cohen_d_change         = "Cohen's d of the changes of two groups (with cohen_d_change_type: 'change_score' or 'raw_score')",
    hedges_g_change        = "Hedges' g of the changes of two groups (with cohen_d_change_type: 'change_score' or 'raw_score')",

    slope_md_se            = "Difference between the groups in slope + its SE (with slope_duration)",
    slope_md_ci            = "Difference between the groups in slope + its CI (with slope_duration)",
    slope_md_t             = "Difference between the groups in slope + its t (with slope_duration)",
    slope_md_pval          = "Difference between the groups in slope + its p-value (with slope_duration)",

    mann_whitney_z         = "Mann-Whitney z",
    mann_whitney_u         = "Mann-Whitney U",
    mann_whitney_pval      = "Mann-Whitney p-value",
    mann_whitney_z_change  = "Mann-Whitney z of the changes",
    mann_whitney_u_change  = "Mann-Whitney U of the changes",
    mann_whitney_pval_change = "Mann-Whitney p-value of the changes",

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
    ordinal_counts         = "Ordered categories",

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
    ancova_means_se_pre_post = "ANCOVA adjusted means + SEs at baseline and at the end",
    ancova_means_ci_pre_post = "ANCOVA adjusted means + CIs at baseline and at the end",
    ancova_means_plot      = "ANCOVA adjusted means + error bars (SD, SE or CI) from plot",

    ancova_t               = "ANCOVA t-value",
    ancova_f               = "ANCOVA F-value",
    ancova_t_pval          = "ANCOVA t p-value",
    ancova_f_pval          = "ANCOVA F p-value",

    ancova_md_sd           = "ANCOVA mean difference + SD",
    ancova_md_se           = "ANCOVA mean difference + SE",
    ancova_md_ci           = "ANCOVA mean difference + CI",
    ancova_md_pval         = "ANCOVA mean difference + p-value",
    ancova_md_sd_pooled    = "ANCOVA mean difference + unadjusted pooled SD",
    ancova_md_sd_crude     = "ANCOVA mean difference + unadjusted SDs",
    ancova_means_sd_crude  = "ANCOVA adjusted means + unadjusted SDs",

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
    "paired_t", "paired_d", "paired_g", "paired_t_pval", "paired_f", "paired_f_pval",
    # the t or F that compares the changes of the two groups, the difference of their mean
    # changes and a d or g of their changes (.change_pooled_routes())
    .change_pooled_routes()
  )

  smd_adj <- c(
    "cohen_d_adj", "etasq_adj",
    "ancova_means_sd", "ancova_means_se", "ancova_means_ci",
    "ancova_means_sd_pooled", "ancova_means_sd_pooled_adj", "ancova_means_plot",
    "ancova_t", "ancova_f", "ancova_t_pval", "ancova_f_pval",
    "ancova_md_sd", "ancova_md_se", "ancova_md_ci", "ancova_md_pval",
    .ancova_crude_sd_routes(), .ancova_pre_post_routes()
  )

  # the routes of a rank test (R/es_from_MANN_WHITNEY.R): d, g, the correlations and the OR, no md
  rank_cat <- .mann_whitney_routes()
  # the difference in slope, after every other route
  slope_cat <- .slope_routes()

  or_cat  <- c("or", "or_se", "or_ci", "or_pval", "logreg_t")
  cor_cat <- c("pearson_r", "fisher_z", "spearman_r")
  cont_cat <- .table_2x2_routes()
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
                "mean_change_sd", "mean_change_se", "mean_change_ci", "mean_change_pval",
                # a t or F of the changes, or a d or g of the changes, gives the mean difference of
                # the two mean changes of its row, which .row_required_columns() asks for under
                # this measure; the difference of the mean changes is a mean difference
                .change_t_routes(), .md_change_routes(), .change_d_routes(),
                slope_cat)
  md_adj <- c("ancova_means_sd", "ancova_means_se", "ancova_means_ci",
              "ancova_means_sd_pooled", "ancova_means_sd_pooled_adj", "ancova_means_plot",
              "ancova_md_sd", "ancova_md_se", "ancova_md_ci", "ancova_md_pval",
              .ancova_crude_sd_routes(), .ancova_pre_post_routes())

  crude_cats <- switch(
    measure,
    "md" = md_crude,
    "d" =, "g" =
      c(smd_post, smd_paired, or_cat, cont_cat, cor_cat, phi_cat, rank_cat, slope_cat),
    # the pre/post, mean-change and paired routes give an OR from their d (audit
    # 2026-11-02b, G-01: the hierarchy runs them, the maintainer's decision Q11 A)
    "logor" =, "or" =
      c(or_cat, cont_cat, rr_cat, rd_cat, phi_cat, cor_cat, smd_post, smd_paired, rank_cat, slope_cat),
    "logrr" =, "rr" =
      c(rr_cat, cont_cat, or_cat, rd_cat, phi_cat),
    "logirr" =, "irr" =
      irr_cat,
    "nnt" =
      c(rd_cat, cont_cat, or_cat, rr_cat, irr_cat, phi_cat),
    "rd" =
      c(rd_cat, cont_cat, or_cat, rr_cat, irr_cat, phi_cat),
    "r" =, "z" =
      c(cor_cat, cont_cat, or_cat, phi_cat, smd_post, smd_paired, rank_cat, slope_cat),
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


#' The columns an input-check message cites
#'
#' The quoted names of the message, without the type a user value is entered or read as
#' ("entered as 'rd'"), and the group size a message on a group of one names without quotes
#' ("[INVALID] n_exp = 1: ...").
#' @param msg one message
#' @noRd
.guidance_msg_cols <- function(msg) {
  z <- gsub("(entered|read|typed) as '[^']*'", "", msg)
  cols <- gsub("'", "", unlist(regmatches(z, gregexpr("'[A-Za-z0-9_.]+'", z))), fixed = TRUE)
  lead <- regmatches(msg, regexec("^\\[[A-Z]+\\] (n_exp|n_nexp|n_sample) = ", msg))[[1]]
  if (length(lead) == 2L) cols <- c(cols, lead[2])
  # the check of the order of the quantiles (V24) names the group, not its columns: it cites the
  # quantiles of that group, which the routes of a median read (yE-01, lot 3 of 2.0.2: under
  # correct_inputs = FALSE the quantiles out of order stay in the data, and the guidance gave
  # another message as the cause of the median routes)
  q_grp <- regmatches(msg, regexec("^\\[INVALID\\] Non-monotonic quantile summary for '(exp|nexp)'", msg))[[1]]
  if (length(q_grp) == 2L) cols <- c(setdiff(cols, q_grp[2]), paste0(c("min", "q1", "med", "q3", "max"), "_", q_grp[2]))
  unique(cols)
}

#' The input-check message that says why a complete input gives no estimate
#'
#' Broad audit of 59f8bb0, hX-06 (interface I-2): a row that carries every column of a
#' method and gets no estimate was told "No partial input data found". The cause is read in
#' the messages of the input checks on the row: one that cites a column of the method and
#' says what happens to it (it gives no effect size, no standard error, a quantity that does
#' not exist), else an [INVALID] one that cites a column of the method. An [UNUSUAL] one serves
#' only where it says what happens, or where it states the property of the input that the routes
#' cannot read (a group of one participant, V16; a proportion no count of its group gives): an
#' [UNUSUAL] keeps the data, and the range against the interquartile range (V68) was given as the
#' cause of median routes that it does not stop (yE-01 of the verification of the change-t and
#' Mann-Whitney batches, lot 3 of 2.0.2).
#' @param cols the columns of the method
#' @param msgs the input-check messages of the row
#' @return the message, or NA
#' @noRd
.guidance_complete_cause <- function(cols, msgs) {
  if (!length(msgs)) return(NA_character_)
  tag <- sub("^\\[([A-Z]+)\\].*$", "\\1", msgs)
  cites <- vapply(msgs, function(m) any(.guidance_msg_cols(m) %in% cols), logical(1))
  says <- grepl(paste0("no effect size|gives? no |no estimate|does not exist|no standard error|",
                       "not defined|no degree of freedom|has no |cannot be "), msgs)
  fact <- grepl(paste0("^\\[UNUSUAL\\] (n_(exp|nexp) = 1: a group of a single participant|",
                       "Proportion not achievable for any integer count)"), msgs)
  ok <- cites & (says | tag %in% "INVALID" | (tag %in% "UNUSUAL" & fact))
  if (!any(ok)) return(NA_character_)
  ord <- order(!(ok & says), match(tag, c("INVALID", "UNUSUAL", "DISCORDANT", "INFO"), nomatch = 5L))
  msgs[ord[ok[ord]][1]]
}

#' The guidance of a complete input whose cause neither the record of the routes nor the input
#' checks name (the fallback of hX-06). It said "see the warnings of convert_df()", which
#' convert_df() had not given on 35 of the 52 rows of the audit's grid (second round of the broad
#' audit of 59f8bb0, gD-02). One text, read by test-sweep-mute-rows.R through this function.
#' @param lab the label of the method(s), `verb` " gives" or " give"
#' @noRd
.guidance_unnamed_cause <- function(lab = "", verb = " gives") {
  paste0(lab, " [complete input]", verb, " no effect size from the values entered, for a reason ",
         "the input checks do not name: check these values")
}

#' The three forms of an advice "only add" that is replayed on its route before it is written (lot 3
#' of 2.0.2): a route that corrects each group by its own Hedges' J (one that takes
#' `pre_post_to_smd`) under g and gw, where a group of 2 has no J(1) (aB-03); a route of the changes
#' of two groups under the measures it gives, whose value contradicts the sign of the two mean
#' changes (a d or g of the changes, whose sign is read only once the sizes give its t) or, under
#' md, is a statistic of no difference (yG-07); a route that converts a standardized mean
#' difference to a correlation (one that takes `smd_to_cor`) under z, whose biserial correlation can
#' pass 1 (Q-R2-1). The maintainer's
#' answer of 2026-12-02 asked to replay every advice "only add" if its cost stayed within 20% of
#' the guidance, and to fall back to these three forms otherwise: under or, the general rule replayed
#' 320 advices on 600 rows of risk ratios, all of which worked, and cost 52%. On the grid of the
#' guidance (gD, 26 932 records) the general rule withdrew no advice outside these forms.
#' @noRd
.guidance_replay_form <- function(method, measure) {
  fn <- .guidance_route_of()[method]
  if (is.na(fn)) return(FALSE)
  fm <- names(formals(get(fn, envir = asNamespace("metaConvert"))))
  (measure %in% c("g", "gw") && "pre_post_to_smd" %in% fm) ||
    (measure %in% .change_t_measures() && method %in% .change_pooled_routes()) ||
    (identical(measure, "z") && "smd_to_cor" %in% fm && !method %in% .table_2x2_routes())
}

#' The causes of the record of the routes (interface I-N) that the value of the row gives, not its
#' group sizes: such a note cites the sizes as the context of the value (the bound of a biserial
#' correlation depends on the split), so the near misses that read those sizes are not replayed for
#' it (fC-03: under z the advices stay, the cause there is the value; lot 3 of 2.0.2, Q-R2-1)
#' @noRd
.guidance_value_causes <- function() "cor_out_of_range"

#' The labels of several methods, "A", "A and B", "A, B and C"
#' @noRd
.guidance_labs <- function(labs) {
  if (length(labs) > 2) paste0(paste(labs[-length(labs)], collapse = ", "), " and ", labs[length(labs)]) else
    paste(labs, collapse = " and ")
}

#' The messages that a later block of the guidance says in its own words: a complete input
#' they explain is left to that block (the reliability interval the scale cannot read, the
#' ANCOVA model without residual degrees of freedom, two numbers of measurements of an ICC)
#' @noRd
.guidance_cause_said_elsewhere <- function(msg) {
  grepl(paste0("^\\[INFO\\] '(cronbach_alpha|omega|icc)' reported with ",
               "(a confidence interval that|one confidence bound only)|",
               "^\\[INVALID\\] ANCOVA residual df <= 0: |",
               "^\\[INVALID\\] ('n_measurements' = .* disagrees with the 'icc_type' value|",
               "'icc_type' value .* names two numbers of measurements)"), msg)
}

#' Every column a method reads, specific, shared and optional (a column the route reads that is
#' never asked for, such as n_covariates, a blank one read as 0)
#' @noRd
.guidance_method_cols <- function(mc) {
  unique(c(unlist(mc$specific), mc$shared, unlist(mc$shared_any), mc$optional))
}

# The groups of one participant that the input checks name (V16), "exp" / "nexp", under both of
# the texts of the check: "[INVALID] n_exp = 1: the SD of a single participant ..." on a row that
# reports a summary of that group, "[UNUSUAL] n_exp = 1: a group of a single participant ..." on
# a row that does not (question 5 of the Mann-Whitney batch, 2026-11-29). The three readers of the
# guidance read the [INVALID] text only, so on the second the guidance asked for the SD of a
# single participant (yG-03 of the verification of the change-t and Mann-Whitney batches).
.v16_one_arm_re <- paste0("^\\[(INVALID|UNUSUAL)\\] n_(exp|nexp) = 1: ",
                          "(the SD of a single participant|a group of a single participant)")
.v16_one_arms <- function(msgs) {
  msgs <- as.character(unlist(msgs))
  msgs <- msgs[!is.na(msgs)]
  unique(sub(paste0(.v16_one_arm_re, ".*$"), "\\2", msgs[grepl(.v16_one_arm_re, msgs)]))
}

#' near-miss methods for one row
#'
#' A method whose every column is present and that gave no estimate is a complete input
#' without estimate (hX-06, interface I-2): it is said first, with the cause the input checks
#' give on the row (`row_msgs`), and the near misses that read the column of that cause (a
#' sister route with the same cause: the same group of 2, the same empty cell) are not
#' offered. A cause no check names is said so.
#' @param row_data one row of raw_data
#' @param methods_to_check method names
#' @param method_cols output of .method_required_columns()
#' @param descriptions output of .method_descriptions()
#' @param max_suggestions max near-misses shown
#' @param row_msgs the input-check messages of the row
#' @param margin_row NULL, or the row with the margins of the 2x2 table completed by the rule
#'   of the margins (.complete_margins()), read for `margin_methods`, the routes that read it
#'   (interface I-1)
#' @param margin_methods the methods whose margins are read on `margin_row`
#' @param real_row NULL, or the row as entered, where `row_data` holds values read as present
#'   for the search (the SD of a group of one): a method is offered only when one of its own
#'   columns is entered
#' @param ne_lines NULL, or the lines of attr(<object>, "no_estimate") for this row and the
#'   scopes the guidance reads (interface I-N of the second round of the broad audit of
#'   59f8bb0): the cause of a complete method is read there first, from what the route
#'   returned, then in the input checks
#' @param measure NULL, or the measure as convert_df() stores it, with `conv_args` (attr
#'   "conversion_args" of the object): the advices that the cause of a complete method may share
#'   (they read a column the routes share that the cause cites: a group of 2, a covariate count, a
#'   baseline risk) and the advice of the logistic-regression statistic (it reads whichever ratio
#'   the row gives) are replayed on their route before they are written (.guidance_replay_gives();
#'   fC-03, fC-04 of the verification of 2026-11-22). NULL: no replay
#' @param mixed_methods the routes the row is reported under by the reading of its mixed
#'   dispersions (attr(<object>, "mixed_dispersion")$rows, interface I-H1): complete inputs in
#'   their dispersion columns, whatever of them the row lacks (cF-03 of the verification of
#'   2026-11-26)
#' @param mixed_n NULL, or list(n_exp, n_nexp), the group sizes the SD route received on this row
#'   (attr(<object>, "mixed_dispersion")$n, interface I-I1): a route of `mixed_methods` has its
#'   sizes only where these give them (bF-01 of the verification of 2026-11-27). NULL (an object
#'   of an earlier version, without `n`): the route is complete in its sizes too, as before
#' @return character
#' @noRd
.diagnose_missing_data <- function(row_data, methods_to_check, method_cols,
                                    descriptions = .method_descriptions(),
                                    max_suggestions = 3, row_msgs = character(0),
                                    margin_row = NULL, margin_methods = character(0),
                                    real_row = NULL, ne_lines = NULL,
                                    measure = NULL, conv_args = NULL,
                                    mixed_methods = character(0), mixed_n = NULL) {
  near_misses <- list()
  complete <- list()
  row_all <- row_data
  v16_arms <- .v16_one_arms(row_msgs)

  for (method in methods_to_check) {
    if (!method %in% names(method_cols)) next
    row_data <- if (!is.null(margin_row) && method %in% margin_methods) margin_row else row_all

    mc <- method_cols[[method]]
    spec <- mc$specific
    shared <- mc$shared
    # a group size of the row as the search reads it (NA when absent)
    size_of <- function(nm) {
      v <- row_data[[nm]]
      if (is.null(v) || length(v) != 1L) NA_real_ else suppressWarnings(as.numeric(v))
    }

    all_specific <- character(0)
    has_any_specific <- FALSE
    row_spec <- if (is.null(real_row)) row_data else real_row
    if (!is.null(mc$opened_by) && !.has_any_value(mc$opened_by, row_spec)) next

    if (is.list(spec)) {
      for (entry in spec) {
        if (.has_any_value(entry, row_spec)) {
          has_any_specific <- TRUE
        }
        all_specific <- c(all_specific, entry)
      }
    } else {
      all_specific <- spec
      for (col in spec) {
        if (col %in% names(row_spec) && !is.na(row_spec[[col]])) {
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
      # (a column the method needs anyway, already asked, completes a set too: the margins of
      # the odds ratio alone give the total of or_to_cor = "lipsey_cooper", gG-07)
      .present <- function(col) (col %in% names(row_data) && !is.na(row_data[[col]])) ||
        col %in% missing_cols
      miss_sets <- lapply(mc$shared_any, function(set) set[!vapply(set, .present, logical(1))])
      sets_done <- any(lengths(miss_sets) == 0)
      if (!sets_done) {
        missing_cols <- c(missing_cols, miss_sets[[which.min(lengths(miss_sets))]])
      }
      shared <- unique(c(shared, unlist(mc$shared_any)))
      # A route that completes a group from n_sample (.n_sample_fill_routes(), interface I-J1)
      # has its two sizes only where the sizes it reads (.route_read_sizes()) give them: one group
      # and an n_sample that leaves fewer than two participants complete nothing, and the size
      # still missing is asked (bF-05 of the verification of 2026-11-27)
      if (sets_done && method %in% .n_sample_fill_routes() &&
          any(c("n_exp", "n_nexp") %in% unlist(mc$shared_any))) {
        rs <- .route_read_sizes(method, size_of("n_exp"), size_of("n_nexp"), size_of("n_sample"))
        missing_cols <- c(missing_cols, c("n_exp", "n_nexp")[c(is.na(rs$n_exp), is.na(rs$n_nexp))])
      }
    }
    # a column of a shared_any set can already be in shared (the margins of an odds ratio
    # under measure = "rr"): it is named once (audit 2026-11-06, nE-06)
    missing_cols <- unique(missing_cols)
    # A route the row is reported under by the reading of its mixed dispersions (an SD in one
    # cell, an SE or an interval in another, read in each cell and computed by the SD route of the
    # family, attr "mixed_dispersion"$rows): complete in its dispersion columns, whatever of them
    # the row lacks. Its columns were read as missing, so the routes of the family were offered as
    # near misses and, followed, gave nothing (cF-03 of the verification of 2026-11-26). Its group
    # sizes are those the SD route received (`mixed_n`, the record's `n`, interface I-I1), on the
    # route's own reading of the sizes (.route_read_sizes(): an SE route completes a group from
    # n_sample, a CI route does not): a size missing there stays missing, and is asked (bF-01 of
    # the verification of 2026-11-27: a row with a group size missing was called complete "for a
    # reason the input checks do not name", where the same row in one kind was told to add it).
    # An object without `n` (an earlier version) keeps the route complete, as before.
    if (method %in% mixed_methods) {
      missing_cols <- character(0)
      if (!is.null(mixed_n)) {
        arms <- if (any(grepl("_nexp$", unlist(spec)))) c("exp", "nexp") else "exp"
        rs <- .route_read_sizes(method, size_of("n_exp"), size_of("n_nexp"), size_of("n_sample"))
        for (arm in arms) {
          n_col <- paste0("n_", arm)
          if (!is.finite(suppressWarnings(as.numeric(mixed_n[[n_col]]))) || !is.finite(rs[[n_col]])) {
            missing_cols <- c(missing_cols, n_col)
          }
        }
        shared <- union(shared, paste0("n_", arms))
      }
    }

    # A route that the record of the routes (interface I-N) already names on the row as it is gives
    # no estimate for that cause whatever is added (a t of the changes whose sign contradicts the
    # mean changes, without group sizes): it is not offered, and its cause is said (yG-07 of the
    # verification of the change-t and Mann-Whitney batches, lot 3 of 2.0.2: the row was told to
    # add the sizes, which gave nothing)
    ne_part <- if (length(missing_cols) && is.data.frame(ne_lines) && nrow(ne_lines)) {
      which(ne_lines$method == method)
    } else integer(0)
    if (length(ne_part)) {
      cause <- as.character(ne_lines$note[ne_part[1]])
      ne_cols <- trimws(strsplit(as.character(ne_lines$cols[ne_part[1]]), "+", fixed = TRUE)[[1]])
      msg_cols <- unique(c(ne_cols[nzchar(ne_cols)], .guidance_msg_cols(cause)))
      m_cols <- .guidance_method_cols(mc)
      complete[[length(complete) + 1]] <- list(
        method = method, cause = cause, partial = TRUE,
        cause_cols = intersect(msg_cols, unique(unlist(spec))),
        shared_cited = if (as.character(ne_lines$cause[ne_part[1]]) %in% .guidance_value_causes()) character(0) else
          setdiff(intersect(msg_cols, m_cols), unique(unlist(spec))))
      next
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
        n_missing = length(missing_cols),
        cols = .guidance_method_cols(mc),
        spec_cols = unique(unlist(spec))
      )
    } else {
      # a complete input without estimate (hX-06)
      m_cols <- .guidance_method_cols(mc)
      # The cause the record of the routes gives (interface I-N): the note written from what the
      # route returned, with the columns it cites
      ne_hit <- if (is.data.frame(ne_lines) && nrow(ne_lines)) which(ne_lines$method == method) else integer(0)
      ne_value <- length(ne_hit) && as.character(ne_lines$cause[ne_hit[1]]) %in% .guidance_value_causes()
      if (length(ne_hit)) {
        cause <- as.character(ne_lines$note[ne_hit[1]])
        ne_cols <- trimws(strsplit(as.character(ne_lines$cols[ne_hit[1]]), "+", fixed = TRUE)[[1]])
        msg_cols <- unique(c(ne_cols[nzchar(ne_cols)], .guidance_msg_cols(cause)))
      } else {
        # a route that reads the SD, SE or interval of a group of one is read by the message on
        # that group, which names its size (V16)
        for (arm in v16_arms) {
          if (any(grepl(paste0("_(sd|se|ci_lo|ci_up)_", arm, "$"), m_cols))) m_cols <- c(m_cols, paste0("n_", arm))
        }
        cause <- .guidance_complete_cause(m_cols, row_msgs)
        msg_cols <- if (is.na(cause)) character(0) else .guidance_msg_cols(cause)
      }
      if (length(ne_hit) || is.na(cause) || !.guidance_cause_said_elsewhere(cause)) {
        # The sisters of the cause are the near misses that read one of the columns of the
        # method the cause cites, among its own columns (the same group of 2 of a paired g, the
        # same empty cell), never a column the routes share (a group size), and none when no
        # cause is named: the near misses a correct row could follow were withdrawn with them
        # (second round of the broad audit of 59f8bb0, gD-07: the change SDs that give z beside
        # the change intervals of a group of 2)
        # The columns the routes share (a group size, a covariate count, a baseline risk) that a
        # named cause cites: a near miss that reads one of them may have the same cause, which
        # only its route can tell (a group of 2 gives no g on a route of changes, it gives one on
        # a route of endpoint means): such near misses are replayed below (fC-03 of the
        # verification of 2026-11-22: the sisters of an ANCOVA model with one residual degree of
        # freedom were offered, and, followed, gave nothing)
        complete[[length(complete) + 1]] <- list(
          method = method, cause = cause, partial = FALSE,
          cause_cols = intersect(msg_cols, unique(unlist(spec))),
          shared_cited = if (is.na(cause) || ne_value) character(0) else
            setdiff(intersect(msg_cols, m_cols), unique(unlist(spec))))
      }
    }
  }
  row_data <- row_all

  lab_of <- function(m) if (m %in% names(descriptions)) descriptions[[m]] else m
  complete_txt <- character(0)
  if (length(complete)) {
    # the near misses that read the column of a cause have that cause too; a group of one
    # participant (V16) is read by every route that reads its SD, SE or interval
    cause_cols <- unique(unlist(lapply(complete, `[[`, "cause_cols")))
    one_arm <- .v16_one_arms(lapply(complete, `[[`, "cause"))
    one_pat <- if (length(one_arm)) paste0("_(sd|se|ci_lo|ci_up)_(", paste(unlist(one_arm), collapse = "|"), ")$") else NA
    near_misses <- Filter(function(nm) !any(nm$spec_cols %in% cause_cols) &&
                            !(!is.na(one_pat) && any(grepl(one_pat, nm$cols))), near_misses)
    causes <- vapply(complete, function(x) if (is.na(x$cause)) "" else x$cause, character(1))
    # (a route the record names on a row it lacks columns of is not a complete input: said
    # without that label, rule 1 above)
    partial <- vapply(complete, function(x) isTRUE(x$partial), logical(1))
    keys <- paste(partial, causes, sep = "\r")
    for (ky in unique(keys)) {
      cz <- causes[keys == ky][1]
      labs <- vapply(complete[keys == ky], function(x) lab_of(x$method), character(1))
      lab <- .guidance_labs(labs)
      verb <- if (length(labs) > 1) " give" else " gives"
      complete_txt <- c(complete_txt, if (nzchar(cz)) {
        paste0(lab, if (partial[keys == ky][1]) "" else " [complete input]", verb, " no effect size. ",
               sub("^\\[[A-Z]+\\] ", "", cz))
      } else {
        # no record of the routes and no input check names the cause: the text says so, and
        # sends to no warning convert_df() may not have given (second round of the broad audit
        # of 59f8bb0, gD-02: 35 of 52 rows of the audit's grid had none)
        .guidance_unnamed_cause(lab, verb)
      })
    }
  }

  if (length(near_misses) == 0) {
    if (length(complete_txt)) return(paste(complete_txt, collapse = "; "))
    return("No partial input data found. See data_extraction_sheet() for required columns.")
  }

  # methods missing only shared cols first
  only_shared <- vapply(near_misses, function(x) x$only_shared, logical(1))
  n_miss <- vapply(near_misses, function(x) x$n_missing, integer(1))
  near_misses <- near_misses[order(!only_shared, n_miss)]

  # The replay of an advice before it is written (fC-03, fC-04 of the verification of
  # 2026-11-22): a near miss that reads a shared column a named cause cites, and under d, g, r and
  # z the advice of the logistic-regression statistic, whose route reads the odds ratio or the
  # risk ratio the row gives (a statistic read on a risk ratio gives no d, g, r or z), are offered
  # only when their route, given the row and the columns asked for, gives the measure. Under the
  # other measures the logistic route converts the ratio it reads with the columns of the other
  # routes of that ratio, which are not replayed, so its advice is replayed only by the general
  # rule (the maintainer's decision on eB-05 of the verification of 2026-11-23: the replay cost
  # four to six times the guidance of verif2/tree_qh under or, and withdrew advices that work). An
  # advice that cannot be replayed is kept. The replays stop once `max_suggestions` advices are
  # kept.
  # An advice "[complete input]: only add" of one of three forms is replayed too (lot 3 of 2.0.2,
  # the maintainer's answer of 2026-12-02 to question 1, aB-03, yG-07, Q-R2-1,
  # .guidance_replay_form()): such a route lacks only columns the routes share (a group size, the
  # two mean changes, cov_outcome_r), and, completed, it may give nothing for a cause no addition
  # removes (a group of 2 under g, a t of 0 under md, a biserial correlation above 1 under z). Such
  # an advice is withdrawn only where the record of the routes names the cause on the completed row
  # (.guidance_replay_gives(cause = TRUE)), and the guidance says that cause; the columns the routes
  # share that it cites have the advices that read them replayed in turn. Without a cause on the
  # completed row the advice is kept.
  withdrawn <- list()
  if (!is.null(measure)) {
    replay_cols <- unique(unlist(lapply(complete, `[[`, "shared_cited")))
    replay_row <- if (is.null(real_row)) row_data else real_row
    logreg_replay <- measure %in% c("d", "g", "r", "z")
    kept <- list()
    for (nm in near_misses) {
      if (length(kept) >= max_suggestions) break
      old_trigger <- (logreg_replay && identical(nm$method, "logreg_t")) || any(nm$cols %in% replay_cols)
      form <- nm$only_shared && .guidance_replay_form(nm$method, measure)
      if (form || old_trigger) {
        g_rep <- .guidance_replay_gives(nm$method, replay_row, nm$missing, measure, conv_args,
                                        cause = form)
        if (isFALSE(as.vector(g_rep))) {
          note <- attr(g_rep, "cause")
          if (is.null(note)) note <- NA_character_
          if (form && !is.na(note)) {
            withdrawn[[length(withdrawn) + 1]] <- list(method = nm$method, add = nm$missing_shared, cause = note)
            replay_cols <- union(replay_cols, setdiff(intersect(.guidance_msg_cols(note), nm$cols), nm$spec_cols))
            next
          }
          # (the advices of the replays before this lot are withdrawn as before, fC-03, eB-05)
          if (old_trigger) next
          # An advice that only this lot replays is withdrawn only where the record names why the
          # completed row gives nothing: the sizes and the margins the replay builds are not the
          # study's, and a table they do not give back said nothing of the advice (on the grid of
          # dB-03, 18 advices on the phi, chi-square, odds ratio and cases routes worked once
          # followed with the study's own values, none with a cause on the completed row)
        }
      }
      kept[[length(kept) + 1]] <- nm
    }
    near_misses <- kept
  }
  # the advices withdrawn, one text per cause and columns asked
  withdrawn_txt <- character(0)
  if (length(withdrawn)) {
    w_add <- vapply(withdrawn, function(x) paste0("'", x$add, "'", collapse = " and "), character(1))
    w_cause <- vapply(withdrawn, function(x) x$cause, character(1))
    w_key <- paste(w_add, w_cause, sep = "\r")
    for (ky in unique(w_key)) {
      labs <- vapply(withdrawn[w_key == ky], function(x) lab_of(x$method), character(1))
      verb <- if (length(labs) > 1) " give" else " gives"
      withdrawn_txt <- c(withdrawn_txt, paste0(
        .guidance_labs(labs), verb, " no effect size even with ", w_add[w_key == ky][1], " added. ",
        sub("^\\[[A-Z]+\\] ", "", w_cause[w_key == ky][1])))
    }
  }
  complete_txt <- c(complete_txt, withdrawn_txt)
  if (length(near_misses) == 0) {
    if (length(complete_txt)) return(paste(complete_txt, collapse = "; "))
    return("No partial input data found. See data_extraction_sheet() for required columns.")
  }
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

  paste(c(complete_txt, msgs), collapse = "; ")
}


#' The routes that read the margins of a 2x2 table through the rule of the margins
#' (.complete_margins(), interface I-1 of the broad audit of 59f8bb0): the odds-ratio and
#' risk-ratio routes and the phi and chi-square routes
#' @noRd
.guidance_margin_methods <- function() {
  c("or", "or_se", "or_ci", "or_pval", "logreg_t", "rr_se", "rr_ci", "rr_pval",
    "phi", "chisq", "chisq_pval")
}

#' A risk difference that gives no odds ratio or risk ratio beside its baseline risk
#' (broad audit of 59f8bb0, hF-03)
#'
#' The route of the risk difference is called on the row: where it gives the risk
#' difference but not the ratio requested, the risk of the event in the exposed group it
#' implies (baseline_risk minus the risk difference) lies outside 0 to 1, and the guidance
#' says so as the cause of the complete input, quoting 'rd' (the near misses that read it,
#' the other routes of the risk difference, have the same cause).
#' @param row_data the row, `measure` the measure requested, `probe` NULL or the frame of that
#'   route for this row computed with every row (.guidance_ratio_probes(), the same call)
#' @return a message in the form of an input check, or character(0)
#' @noRd
.guidance_rd_ratio_lost <- function(row_data, measure, probe = NULL) {
  num <- function(nm) {
    v <- row_data[[nm]]
    if (is.null(v) || length(v) != 1) NA_real_ else suppressWarnings(as.numeric(v))
  }
  rd <- num("rd"); br <- num("baseline_risk")
  if (!is.finite(rd) || !is.finite(br)) return(character(0))
  rev <- isTRUE(as.logical(row_data[["reverse_rd"]]))
  r <- if (!is.null(probe)) probe else
    .guidance_quietly(es_from_rd_se(rd = rd, rd_se = 0.05, baseline_risk = br, reverse_rd = rev), measure)
  if (!is.data.frame(r) || !is.finite(r$rd[1])) return(character(0))
  tgt <- if (measure %in% c("or", "logor")) "logor" else "logrr"
  if (!tgt %in% names(r) || is.finite(r[[tgt]][1])) return(character(0))
  # the risk difference as entered, before reverse_rd (the risk of the exposed group is
  # computed in that labelling); a baseline risk of 0 or 1 is not this case
  p_t <- br - rd
  if (!(br > 0 && br < 1) || (p_t > 0 && p_t < 1)) return(character(0))
  fmt <- function(x) format(signif(x, 4), trim = TRUE, scientific = FALSE)
  paste0("[INVALID] 'rd' = ", fmt(rd), " with 'baseline_risk' = ", fmt(br),
         " gives a risk of the event in the exposed group (baseline_risk - rd) of ",
         fmt(p_t), ", not strictly between 0 and 1, where no odds ratio or risk ratio is defined: ",
         "check 'rd' and 'baseline_risk'")
}

#' Which ratio the logistic-regression route reads on a row: "or", "rr" or NA
#'
#' Read on the route (es_from_logreg_t(), the ratio it records in attr "ratio_read", interface
#' I-F2 of the third correction round of the broad audit of 59f8bb0), called with the ratios of
#' the row and a stand-in statistic, not on a copy of its rule
#' @noRd
.guidance_logreg_ratio <- function(row_data) {
  num <- function(nm) {
    v <- row_data[[nm]]
    if (is.null(v) || length(v) != 1) NA_real_ else suppressWarnings(as.numeric(v))
  }
  if (!any(is.finite(c(num("or"), num("logor"), num("rr"), num("logrr"))))) return(NA_character_)
  # (the ratio read does not depend on a 2x2 reconstruction: none is run, measure NA)
  r <- .guidance_quietly(es_from_logreg_t(
    or = num("or"), logor = num("logor"), rr = num("rr"), logrr = num("logrr"), logreg_t = 2,
    n_exp = num("n_exp"), n_nexp = num("n_nexp"), n_sample = num("n_sample")))
  rd <- if (is.null(r)) NULL else attr(r, "ratio_read", exact = TRUE)
  if (length(rd) == 1 && !is.na(rd)) return(as.character(rd))
  # (a route without the record: the ratio its frame carries)
  if (is.data.frame(r) && "logor" %in% names(r) && is.finite(r$logor[1])) return("or")
  if (is.data.frame(r) && "logrr" %in% names(r) && is.finite(r$logrr[1])) return("rr")
  NA_character_
}

#' A ratio or a risk difference that its baseline risk cannot convert, on a row whose routes of
#' that value are partial (fA-06 and fA-03 of the verification of 2026-11-22, the sisters of
#' gD-03)
#'
#' The route of the value is called with the row and a stand-in standard error (the conversion
#' through the baseline risk does not depend on it, the bound of an interval under rr_to_or =
#' "grant" aside, which is left to the record of a complete row): where it gives the value but
#' not the measure requested, the cause is a baseline risk the route reads as missing or a risk
#' of the exposed group outside 0 to 1, said as a cause, and the routes of that value are not
#' offered (their standard error, p-value or interval, added, give nothing either). Read for a
#' risk ratio under rd and nnt (and under or with rr_to_or = "grant"), an odds ratio under rd
#' and nnt (and under rr with or_to_rr = "grant"), and a risk difference under or and rr, whose
#' exposed risk is gD-03's. Under nnt, a null effect too (eB-04 of the verification of
#' 2026-11-23, the sister of the user value of hB-03): a risk difference of 0, or a risk ratio or
#' an odds ratio whose route gives a risk difference of 0 with the baseline risk (with the stand-in
#' one where the row gives none the routes read: a ratio of 1 is null whatever the baseline risk),
#' has an infinite number needed to treat whatever its dispersion, so the routes of that value are
#' not offered, for every null value of the row (dB-01 of the verification of 2026-11-25).
#' @param row_data the row, `measure` the measure requested, `probe` NULL or the frames of the
#'   routes of the values for this row (rr, or, rd) and the ratio the logistic route reads (lg),
#'   computed once for every row by .guidance_ratio_probes() with the same calls (eB-05 of the
#'   verification of 2026-11-23: one call per row made the guidance under rd and nnt twice as
#'   slow as on verif2/tree_qh)
#' @return list(msg = a message in the form of an input check or character(0), routes = the
#'   methods not offered)
#' @noRd
.guidance_ratio_lost <- function(row_data, measure, probe = NULL) {
  none <- list(msg = character(0), routes = character(0))
  num <- function(nm) {
    v <- row_data[[nm]]
    if (is.null(v) || length(v) != 1) NA_real_ else suppressWarnings(as.numeric(v))
  }
  txt <- function(nm) {
    v <- row_data[[nm]]
    if (is.null(v) || length(v) != 1 || is.na(v)) NA_character_ else tolower(trimws(as.character(v)))
  }
  br_in <- num("baseline_risk")
  fmt <- function(x) format(signif(x, 4), trim = TRUE, scientific = FALSE)
  m_lab <- .guidance_measure_label(measure)
  rev <- function(nm) isTRUE(as.logical(row_data[[nm]]))
  first_of <- function(cols) {
    for (cc in cols) if (is.finite(num(cc))) return(list(col = cc, val = num(cc)))
    NULL
  }
  call_q <- function(expr) .guidance_quietly(expr, measure)
  # the frame a route of the value gives on this row: computed with every row by
  # .guidance_ratio_probes() (`probe`), or here, by the same call (a probe not computed for the
  # measure included)
  rr_opt <- if (identical(txt("rr_to_or"), "grant")) "grant" else "metaumbrella"
  or_opt <- if (identical(txt("or_to_rr"), "grant")) "grant" else "metaumbrella_cases"
  nat <- function(v) if (startsWith(v$col, "log")) exp(v$val) else v$val
  rr_frame <- function(v) if (!is.null(probe$rr)) probe$rr else
    call_q(es_from_rr_se(rr = nat(v), logrr_se = 1e-3, baseline_risk = br_in, rr_to_or = rr_opt,
                         reverse_rr = rev("reverse_rr")))
  or_frame <- function(v) if (!is.null(probe$or)) probe$or else
    call_q(es_from_or_se(or = nat(v), logor_se = 1e-3, baseline_risk = br_in, or_to_rr = or_opt,
                         reverse_or = rev("reverse_or")))
  rd_frame <- function(v) if (!is.null(probe$rd)) probe$rd else
    call_q(es_from_rd_se(rd = v$val, rd_se = 0.05, baseline_risk = br_in, reverse_rd = rev("reverse_rd")))
  lg <- NULL
  logreg_on <- function(ratio) {
    if (is.null(lg)) lg <<- if (!is.null(probe$lg)) probe$lg else .guidance_logreg_ratio(row_data)
    if (identical(lg, ratio)) "logreg_t" else character(0)
  }
  # (eB-04) under nnt, a null effect: the risk difference the route of the value gives, with a
  # stand-in standard error (the point does not depend on it), is 0. Every null value of the row is
  # read, and the routes of each are not offered: the routes of a second null value (an odds ratio
  # of 1 beside a risk ratio of 1, a risk ratio of 1 beside a risk difference of 0) were offered
  # and, followed, gave no NNT (dB-01 of the verification of 2026-11-25).
  if (identical(measure, "nnt")) {
    rd0 <- function(r) is.data.frame(r) && "rd" %in% names(r) && isTRUE(r$rd[1] == 0)
    nulls <- list()
    rd_v <- first_of("rd")
    if (!is.null(rd_v) && rd0(rd_frame(rd_v))) {
      nulls[[length(nulls) + 1]] <- list(v = rd_v, routes = c("rd_se", "rd_ci", "rd_pval"))
    }
    # (a ratio is a null effect at 1 only: a risk difference of 0 from a baseline risk of 0, an
    # open point of CLAUDE.md, is not called one, as for the user value). A ratio of 1 gives a risk
    # difference of 0 whatever the baseline risk, so without one (or beside one the routes read as
    # missing, as the user value is read) its route is called with the baseline risk of the
    # stand-in study (dB-01: the advices of a risk ratio of 1 without a baseline risk were offered
    # and, followed with any baseline risk, gave no NNT).
    br_ok <- is.finite(.baseline_risk_or_na(br_in))
    br_null <- if (br_ok) NULL else .guidance_stand_in()$baseline_risk
    rr_v <- first_of(c("rr", "logrr"))
    if (!is.null(rr_v) && isTRUE(nat(rr_v) == 1) &&
        rd0(if (is.null(br_null)) rr_frame(rr_v) else
          call_q(es_from_rr_se(rr = 1, logrr_se = 1e-3, baseline_risk = br_null, rr_to_or = rr_opt,
                               reverse_rr = rev("reverse_rr"))))) {
      nulls[[length(nulls) + 1]] <- list(v = rr_v, routes = c("rr_se", "rr_ci", "rr_pval", logreg_on("rr")))
    }
    or_v <- first_of(c("or", "logor"))
    if (!is.null(or_v) && isTRUE(nat(or_v) == 1) &&
        rd0(if (is.null(br_null)) or_frame(or_v) else
          call_q(es_from_or_se(or = 1, logor_se = 1e-3, baseline_risk = br_null, or_to_rr = or_opt,
                               reverse_or = rev("reverse_or"))))) {
      nulls[[length(nulls) + 1]] <- list(v = or_v, routes = c("or", "or_se", "or_ci", "or_pval", logreg_on("or")))
    }
    if (length(nulls)) {
      vals <- vapply(nulls, function(z) paste0("'", z$v$col, "' = ", fmt(z$v$val)), character(1))
      ratio_in <- any(vapply(nulls, function(z) z$v$col != "rd", logical(1)))
      msg <- paste0("[INFO] ", if (length(vals) > 1) paste0(paste(vals[-length(vals)], collapse = ", "),
                                                           " and ", vals[length(vals)]) else vals,
                    if (ratio_in && br_ok) paste0(" with 'baseline_risk' = ", fmt(br_in)) else "",
                    " under measure = 'nnt': ", .null_effect_nnt_txt())
      return(list(msg = msg, routes = unique(unlist(lapply(nulls, `[[`, "routes")))))
    }
  }
  if (!is.finite(br_in)) return(none)
  br_unread <- is.na(.baseline_risk_or_na(br_in))
  lost <- function(r, src, tgt) {
    is.data.frame(r) && all(c(src, tgt) %in% names(r)) && is.finite(r[[src]][1]) && !is.finite(r[[tgt]][1])
  }
  br_msg <- function(v) {
    paste0("[INFO] '", v$col, "' = ", fmt(v$val), " under measure = '", m_lab, "': ",
           .baseline_risk_read_txt(br_in))
  }
  # a risk ratio
  rr_v <- first_of(c("rr", "logrr"))
  grant_rr <- identical(txt("rr_to_or"), "grant")
  if (!is.null(rr_v) && (measure %in% c("rd", "nnt") || (measure %in% c("or", "logor") && grant_rr))) {
    rr <- nat(rr_v)
    tgt <- if (measure %in% c("or", "logor")) "logor" else "rd"
    r <- rr_frame(rr_v)
    if (lost(r, "logrr", tgt)) {
      routes <- c("rr_se", "rr_ci", "rr_pval", logreg_on("rr"))
      if (br_unread) return(list(msg = br_msg(rr_v), routes = routes))
      p_t <- rr * br_in
      if (br_in > 0 && (p_t <= 0 || p_t >= 1)) {
        return(list(msg = paste0(
          "[INVALID] '", rr_v$col, "' = ", fmt(rr_v$val), " with 'baseline_risk' = ", fmt(br_in),
          " gives a risk of the event in the exposed group (rr x baseline_risk) of ", fmt(p_t),
          ", not strictly between 0 and 1, where ",
          if (tgt == "logor") "rr_to_or = 'grant' gives no odds ratio" else
            "no risk difference or number needed to treat is defined",
          ": check '", rr_v$col, "' and 'baseline_risk'"), routes = routes))
      }
    }
  }
  # an odds ratio: its risk of the exposed group is inside 0 to 1 whatever the baseline risk, so
  # only a baseline risk read as missing is a cause
  or_v <- first_of(c("or", "logor"))
  grant_or <- identical(txt("or_to_rr"), "grant")
  if (!is.null(or_v) && br_unread && (measure %in% c("rd", "nnt") || (measure %in% c("rr", "logrr") && grant_or))) {
    tgt <- if (measure %in% c("rr", "logrr")) "logrr" else "rd"
    r <- or_frame(or_v)
    if (lost(r, "logor", tgt)) {
      return(list(msg = br_msg(or_v), routes = c("or", "or_se", "or_ci", "or_pval", logreg_on("or"))))
    }
  }
  # a risk difference under a ratio (gD-03, .guidance_rd_ratio_lost()), and beside a baseline risk
  # read as missing
  if (measure %in% c("or", "logor", "rr", "logrr")) {
    rd_v <- first_of("rd")
    if (!is.null(rd_v) && br_unread) {
      r <- rd_frame(rd_v)
      tgt <- if (measure %in% c("or", "logor")) "logor" else "logrr"
      if (lost(r, "rd", tgt)) return(list(msg = br_msg(rd_v), routes = c("rd_se", "rd_ci", "rd_pval")))
    }
    m_rd <- .guidance_rd_ratio_lost(row_data, measure, probe = probe$rd)
    # (gD-03's rule, said on a complete row too: kind "rd_exposed")
    if (length(m_rd)) return(list(msg = m_rd, routes = c("rd_se", "rd_ci", "rd_pval"), kind = "rd_exposed"))
  }
  none
}

#' The routes .guidance_ratio_lost() reads, called once for every row of the data (eB-05 of the
#' verification of 2026-11-23: one call per row and per scope made the guidance under rd and nnt
#' twice as slow as on verif2/tree_qh)
#'
#' The same calls as in .guidance_ratio_lost(), with the columns of every row: es_from_rr_se(),
#' es_from_or_se() and es_from_rd_se() with a stand-in standard error and the row's baseline risk,
#' formula option and reverse flag, and es_from_logreg_t() with a stand-in statistic for the ratio
#' it reads (attr "ratio_read"). The routes compute each row on its own. Only the routes the rule
#' reads under the measure are called (a frame left NULL is called by the row itself). NULL when
#' the data hold no ratio or risk difference, or when a call fails (each row then calls its routes
#' itself).
#' @param x the rows of the data (raw_data) the guidance reads, `measure` as convert_df() stores it
#' @return NULL, or list(rr, or, rd = route frames of nrow(x) rows or NULL, lg = character)
#' @noRd
.guidance_ratio_probes <- function(x, measure) {
  n <- nrow(x)
  num <- function(nm) if (nm %in% names(x)) suppressWarnings(as.numeric(x[[nm]])) else rep(NA_real_, n)
  txt <- function(nm) if (nm %in% names(x)) tolower(trimws(as.character(x[[nm]]))) else rep(NA_character_, n)
  rev <- function(nm) if (nm %in% names(x)) as.logical(x[[nm]]) %in% TRUE else rep(FALSE, n)
  first <- function(nat, lg) ifelse(is.finite(num(nat)), num(nat), ifelse(is.finite(num(lg)), exp(num(lg)), NA_real_))
  # the routes .guidance_ratio_lost() reads under the measure: a risk ratio under rd, nnt and or
  # (rr_to_or = "grant"), an odds ratio under rd, nnt and rr (or_to_rr = "grant"), a risk
  # difference under nnt, or and rr
  rr <- if (measure %in% c("rd", "nnt", "or", "logor")) first("rr", "logrr") else rep(NA_real_, n)
  or <- if (measure %in% c("rd", "nnt", "rr", "logrr")) first("or", "logor") else rep(NA_real_, n)
  rd <- if (measure %in% c("nnt", "or", "logor", "rr", "logrr")) ifelse(is.finite(num("rd")), num("rd"), NA_real_) else
    rep(NA_real_, n)
  if (!n || !any(is.finite(c(rr, or, rd)))) return(NULL)
  br <- num("baseline_risk")
  q <- function(expr) .guidance_quietly(expr, measure)
  out <- list(rr = NULL, or = NULL, rd = NULL, lg = rep(NA_character_, n))
  if (any(is.finite(rr))) {
    out$rr <- q(es_from_rr_se(rr = rr, logrr_se = rep(1e-3, n), baseline_risk = br,
                              rr_to_or = ifelse(txt("rr_to_or") %in% "grant", "grant", "metaumbrella"),
                              reverse_rr = rev("reverse_rr")))
    if (!is.data.frame(out$rr) || nrow(out$rr) != n) return(NULL)
  }
  if (any(is.finite(or))) {
    out$or <- q(es_from_or_se(or = or, logor_se = rep(1e-3, n), baseline_risk = br,
                              or_to_rr = ifelse(txt("or_to_rr") %in% "grant", "grant", "metaumbrella_cases"),
                              reverse_or = rev("reverse_or")))
    if (!is.data.frame(out$or) || nrow(out$or) != n) return(NULL)
  }
  if (any(is.finite(rd))) {
    out$rd <- q(es_from_rd_se(rd = rd, rd_se = rep(0.05, n), baseline_risk = br, reverse_rd = rev("reverse_rd")))
    if (!is.data.frame(out$rd) || nrow(out$rd) != n) return(NULL)
  }
  if (any(is.finite(c(first("rr", "logrr"), first("or", "logor"))))) {
    # (as .guidance_logreg_ratio(), measure NA: the ratio read needs no 2x2 reconstruction)
    r <- .guidance_quietly(es_from_logreg_t(
      or = num("or"), logor = num("logor"), rr = num("rr"), logrr = num("logrr"), logreg_t = rep(2, n),
      n_exp = num("n_exp"), n_nexp = num("n_nexp"), n_sample = num("n_sample")))
    if (!is.data.frame(r) || nrow(r) != n) return(NULL)
    lg <- attr(r, "ratio_read", exact = TRUE)
    if (length(lg) != n) {
      lg <- ifelse("logor" %in% names(r) & is.finite(suppressWarnings(as.numeric(r$logor))), "or",
                   ifelse("logrr" %in% names(r) & is.finite(suppressWarnings(as.numeric(r$logrr))), "rr", NA_character_))
    }
    lg <- as.character(lg)
    # (no ratio on the row: NA, as .guidance_logreg_ratio() returns)
    lg[!is.finite(num("or")) & !is.finite(num("logor")) & !is.finite(num("rr")) & !is.finite(num("logrr"))] <- NA_character_
    out$lg <- lg
  }
  out
}

#' The probes of .guidance_ratio_probes() for row i of the data (a frame of one row each)
#' @noRd
.guidance_probe_row <- function(probes, i) {
  if (is.null(probes) || length(i) != 1L || is.na(i)) return(NULL)
  one <- function(fr) if (is.data.frame(fr)) fr[i, , drop = FALSE] else NULL
  list(rr = one(probes$rr), or = one(probes$or), rd = one(probes$rd), lg = probes$lg[i])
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
  # The complete inputs that give no estimate, as convert_df() recorded them from what the
  # routes returned (interface I-N of the second round of the broad audit of 59f8bb0): the
  # cause of a complete method is read there first. An object of an earlier version has no
  # record: the input checks are read, as before.
  ne_rec <- if (is.null(object)) NULL else attr(object, "no_estimate")
  if (!(is.data.frame(ne_rec) && nrow(ne_rec) > 0L &&
        all(c("row", "scope", "method", "cols", "note") %in% names(ne_rec)))) {
    ne_rec <- NULL
  }
  # The rows of the SE and CI routes that the SD route of their family computed on the dispersion
  # read in each cell (interface I-H1, attr "mixed_dispersion"$rows, one logical column per route,
  # named as its info_used): such a route is a complete input of its row (cF-03 of the
  # verification of 2026-11-26). An object of an earlier version has no record: no route is.
  mix_rec <- if (is.null(object)) NULL else attr(object, "mixed_dispersion")
  mix_rows <- if (is.list(mix_rec) && is.data.frame(mix_rec$rows) &&
                  nrow(mix_rec$rows) == nrow(raw_data)) mix_rec$rows else NULL
  # the group sizes the SD route received on those rows (interface I-I1, the record's `n`): a route
  # of a mixed row has a size only where it received one (bF-01 of the verification of
  # 2026-11-27). An object without `n` (an earlier version) reads the route as complete in its sizes
  # too, as before.
  mix_n <- if (!is.null(mix_rows) && is.data.frame(mix_rec$n) && nrow(mix_rec$n) == nrow(raw_data) &&
               all(c("n_exp", "n_nexp") %in% names(mix_rec$n))) mix_rec$n else NULL

  res[[guidance_col]] <- rep("", n)

  # the routes .guidance_ratio_lost() reads, called once for every row of the data, under the
  # measures where it reads them and in a scope whose routes include them (eB-05)
  # (only the rows without an estimate, whose guidance is written: probe_at maps a row of the data
  # to its row in the probes)
  ratio_probes <- NULL
  probe_at <- rep(NA_integer_, nrow(raw_data))
  if (measure %in% c("rd", "nnt", "or", "logor", "rr", "logrr") && !identical(suffix, "_adjusted")) {
    na_rows <- which(raw_data$row_id %in% res$row_id[is.na(suppressWarnings(as.numeric(as.character(res[[es_col]]))))])
    if (length(na_rows)) {
      ratio_probes <- .guidance_ratio_probes(raw_data[na_rows, , drop = FALSE], measure)
      probe_at[na_rows] <- seq_along(na_rows)
    }
  }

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
            cols <- paste0(c("user_es_", "user_se_", "user_ci_lo_", "user_ci_up_", "user_pval_"), s)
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
        # (the p-value of an adjusted ratio or risk difference gives a variance too)
        has_var <- has_var || (u("user_pval_") && t_eff %in% .user_pval_types)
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
        # the record has a line for every value the user route read, a value read from its two
        # bounds alone included (Q-C2-3): it is read whether user_es_* is filled or not (broad
        # audit of 59f8bb0, hB-02)
        if (rec_full) {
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
              mathur_small_n = attr(cols_i, "mathur_small_n"),
              fit_detail = if (!is.null(fit_u) && nrow(fit_u) && "detail" %in% names(fit_u))
                as.character(fit_u$detail[1]) else NA_character_)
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
          fit_txt <- .guidance_fit_refusal(f1$cause, f1$direction, f1$method, what,
                                           detail = if (is.null(f1$detail)) NA_character_ else f1$detail)
          methods_near <- setdiff(methods_near, unlist(lapply(unique(fit_nat$direction),
                                                              .guidance_fit_routes, row_data = row_data)))
          u_txt <- .guidance_join(fit_txt, u_txt)
        }
        # A group of one participant (the input checks name it, V16): no route reads its SD,
        # SE or interval (a single value has none), so the guidance does not ask for them, and
        # a route complete without them says the cause the check gives (no standard error of a
        # difference, no pre/post estimate with one; broad audit of 59f8bb0, hE-09, I-4)
        # (read as present in the search below: a route complete but for them is complete, and
        # the routes that read them are the sisters of its cause)
        # (both texts of the check, .v16_one_arms(): yG-03, 2026-11-29)
        one_arm <- .v16_one_arms(iv_row)
        row_search <- row_data
        for (arm in one_arm) {
          disp_arm <- unique(unlist(lapply(cols_i, .guidance_method_cols)))
          disp_arm <- disp_arm[grepl(paste0("_(sd|se|ci_lo|ci_up)_", arm, "$"), disp_arm)]
          for (cl in disp_arm) {
            if (is.null(row_search[[cl]]) || is.na(row_search[[cl]])) row_search[[cl]] <- 1
          }
        }
        # Quantiles out of order (V24): the input checks set every quantile of the group to
        # missing, and its message names the group, not the columns, so the routes of a median
        # are not offered (the columns were entered): the guidance says what happened (hE-08)
        q_txt <- NA_character_
        q_grp <- sub("^\\[INVALID\\] Non-monotonic quantile summary for '(exp|nexp)'.*$", "\\1",
                     iv_row[grepl("^\\[INVALID\\] Non-monotonic quantile summary for '(exp|nexp)'.*set to missing", iv_row)])
        if (length(q_grp)) {
          methods_near <- setdiff(methods_near, c("med_quarts", "med_min_max", "med_min_max_quarts"))
          q_txt <- paste0(
            "The quantiles entered for the ", paste(ifelse(q_grp == "exp", "exposed", "non-exposed"),
                                                     collapse = " and the "),
            " group", if (length(q_grp) > 1) "s", " were",
            " set to missing by the input checks because they are out of order (see the flags), ",
            "so the routes of a median give no effect size: correct the quantiles")
        }
        # A risk difference that its baseline risk cannot give, under a ratio (hF-03): the
        # route of the risk difference is read on the row, and a ratio it does not give from a
        # risk of the exposed group outside 0 to 1 is said, as a cause of the complete input
        # the lines of the record of the routes for this row (any scope in a layout without a
        # suffix, as for the refusals of the 2x2 reconstruction)
        ne_i <- if (is.null(ne_rec)) NULL else
          ne_rec[ne_rec$row == row_id & (ne_rec$scope == scope_nm | !nzchar(suffix)), , drop = FALSE]
        # ... and said at once, on a partial row too, where the routes of the risk difference are
        # not offered: their standard error, p-value or interval, added, give no ratio either
        # (second round of the broad audit of 59f8bb0, gD-03; the cause served a complete row only).
        # The same for a risk ratio under rd and nnt (and under or with rr_to_or = "grant"), an
        # odds ratio beside a baseline risk read as missing, and a risk difference beside one
        # (fA-06, fA-03 of the verification of 2026-11-22): where a route of that value is complete,
        # the record of the routes says the cause (interface I-N) and this rule stays out. Read only
        # in a scope whose routes include those of the value (the native ratios and risk differences
        # are crude inputs): the adjusted column of the wide layout said the cause of a crude value,
        # and the probes on every row of that scope made the guidance twice as slow as on
        # verif2/tree_qh under rd and nnt (eB-05 of the verification of 2026-11-23).
        lost_routes <- c("or", "or_se", "or_ci", "or_pval", "rr_se", "rr_ci", "rr_pval",
                         "rd_se", "rd_ci", "rd_pval", "logreg_t")
        lost_i <- if (any(lost_routes %in% methods_i)) {
          .guidance_ratio_lost(row_data, measure, probe = .guidance_probe_row(ratio_probes, probe_at[raw_row_idx]))
        } else list(msg = character(0), routes = character(0))
        if (length(lost_i$msg) && !identical(lost_i$kind, "rd_exposed") && !is.null(ne_i) &&
            any(ne_i$method %in% lost_i$routes)) {
          lost_i <- list(msg = character(0), routes = character(0))
        }
        rd_msgs <- lost_i$msg
        if (length(rd_msgs)) {
          methods_near <- setdiff(methods_near, lost_i$routes)
          u_txt <- .guidance_join(u_txt, sub("^\\[[A-Z]+\\] ", "", rd_msgs[1]))
        }
        # The margins of a 2x2 table completed by the rule of the margins (interface I-1),
        # read for the routes that read them through .complete_margins()
        num_m <- function(nm) {
          v <- row_data[[nm]]
          if (is.null(v) || length(v) != 1) NA_real_ else suppressWarnings(as.numeric(v))
        }
        cm <- .complete_margins(num_m("n_exp"), num_m("n_nexp"), num_m("n_cases"),
                                num_m("n_controls"), num_m("n_sample"))
        margin_row <- row_search
        for (k in c("n_exp", "n_nexp", "n_cases", "n_controls", "n_sample")) {
          if (is.na(num_m(k)) && !is.na(cm[[k]][1])) margin_row[[k]] <- cm[[k]][1]
        }
        mixed_i <- if (is.null(mix_rows)) character(0) else
          names(mix_rows)[vapply(mix_rows, function(v) isTRUE(v[raw_row_idx]), logical(1))]
        res[[guidance_col]][i] <- .guidance_join(.guidance_join(u_txt, q_txt), .diagnose_missing_data(
          row_search, methods_near, cols_i, descriptions, row_msgs = c(iv_row, rd_msgs),
          margin_row = margin_row, margin_methods = .guidance_margin_methods(),
          real_row = row_data, ne_lines = ne_i,
          measure = measure, conv_args = if (is.null(object)) NULL else attr(object, "conversion_args"),
          mixed_methods = mixed_i,
          mixed_n = if (is.null(mix_n)) NULL else
            list(n_exp = mix_n$n_exp[raw_row_idx], n_nexp = mix_n$n_nexp[raw_row_idx])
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
        # jA-10). Said in the adjusted scope, where those inputs are read, and in a layout without
        # a suffix (split_adjusted = FALSE, format_adjusted = "long") on the row that carries the
        # adjusted inputs: the complete-input text leaves this cause to this block, which ran in
        # the wide layout only, so the two others said "No partial input data found" (second
        # round of the broad audit of 59f8bb0, gD-05)
        adj_row_elsewhere <- !nzchar(suffix) && "adjusted_input" %in% colnames(res) &&
          !isTRUE(res$adjusted_input[i]) && any(res$row_id == row_id & res$adjusted_input %in% TRUE)
        if ((identical(sfx, "adj") || (!nzchar(suffix) && !adj_row_elsewhere)) && length(iv_row)) {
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

#' The measure as convert_df() is asked for it: a ratio by its natural name ('or', 'rr', 'irr',
#' 'hr'), which convert_df() stores on the log scale ('logor'...). The notes of the routes say
#' it so, and the guidance of a user value named the stored one (eB-06 of the verification of
#' 2026-11-23). 'logvr' and 'logcvr' are measures of their own and keep their name.
#' @noRd
.guidance_measure_label <- function(measure) {
  m <- as.character(measure)
  ifelse(m %in% c("logor", "logrr", "logirr", "loghr"), sub("^log", "", m), m)
}

#' What the columns a conversion reads are, in words, for the guidance of a user value whose
#' record names them in `needs` (eB-02 of the verification of 2026-11-23)
#' @param cols column names
#' @noRd
.guidance_needs_what <- function(cols) {
  w <- c(if (any(cols %in% c("n_exp", "n_nexp"))) "the sizes of the two groups",
         if ("n_sample" %in% cols) "the sample size",
         if (any(cols %in% c("n_cases", "n_controls"))) "the margins of its 2x2 table",
         if ("baseline_risk" %in% cols) "the risk of the event in the non-exposed group",
         if ("cov_outcome_r" %in% cols) "the correlation between the covariate and the outcome",
         if (any(cols %in% c("sd_iv", "unit_increase_iv"))) "the unit and the standard deviation of the predictor")
  if (!length(w)) return("other columns")
  if (length(w) == 1L) w else paste0(paste(w[-length(w)], collapse = ", "), " and ", w[length(w)])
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
    # a column a message says is needed is a missing one, not a cleared one ("Average-measures
    # ICC needs 'n_measurements' ... set to NA": the ICC is dropped, n_measurements was never
    # entered; broad audit of 59f8bb0, hG-01)
    z2 <- gsub("(entered|read|typed) as '[^']*'|needs '[^']*'", "", z)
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
.guidance_fit_refusal <- function(cause, direction, method, what, detail = NA_character_) {
  or_rr <- identical(direction, "or_to_rr")
  other <- if (or_rr) "risk ratio" else "odds ratio"
  opt <- if (or_rr) "or_to_rr" else "rr_to_or"
  # the cause and the remedy are those of the warning (.fit_refusal_why(),
  # R/internal_or_rr_fit.R: one text for both, H-C4-2), without its final full stop; `detail`
  # is the record's ("read": a table read by its exact interval gives the values back, others
  # cannot be ruled out; L1's handoff of the second round of the broad audit of 59f8bb0)
  why <- .fit_refusal_why(if (or_rr) "or_to_rr" else "rr_to_or", method, cause, detail = detail)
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
                                  mathur_small_n = NA_real_, fit_detail = NA_character_) {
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
  # (every text names the measure as convert_df() is asked for it, .guidance_measure_label(): 'or',
  # not the 'logor' it stores, eB-06 of the verification of 2026-11-23)
  lab_set <- length(raw_lab) == 1 && !is.na(raw_lab) && nzchar(raw_lab)
  who <- if (lab_set) paste0("the value entered as '", raw_lab, "'") else
    paste0("the value in 'user_es_", sfx, "' (no type entered, read as '", .guidance_measure_label(type),
           "', the measure requested)")
  Who <- paste0(toupper(substr(who, 1, 1)), substring(who, 2))
  # the p-value of an adjusted ratio or risk difference gives its standard error (2026-12-31)
  p_read <- identical(sfx, "adj") && type %in% .user_pval_types
  no_var <- paste0(Who, if (p_read) " has no usable standard error, confidence interval or p-value" else
    " has neither a usable standard error nor a usable confidence interval")
  cols_txt <- function(x) {
    cs <- if (length(x) != 1 || is.na(x) || !nzchar(x)) character(0) else
      trimws(strsplit(x, "+", fixed = TRUE)[[1]])
    cs <- cs[nzchar(cs)]
    if (!length(cs)) NA_character_ else paste0("'", cs, "'", collapse = " + ")
  }
  need_txt <- cols_txt(needs)
  unreach <- paste0("The value entered as '", if (lab_set) raw_lab else .guidance_measure_label(type),
                    "' cannot be converted to '", .guidance_measure_label(measure), "' (see ?es_from_user_",
                    sfx, " for the conversions available)")
  se_cols <- paste0("the standard error ('user_se_", sfx, "')", if (p_read) ", " else " or ",
                    "the interval ('user_ci_lo_", sfx, "' + 'user_ci_up_", sfx, "')",
                    if (p_read) " or the p-value ('user_pval_adj')" else "", " the study reports")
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
  # a cause that reads the sizes (Hedges' correction on 1 df or less, a correlation of n_sample 3
  # or less, a model without residual df), where the record says that the study's standard error
  # gives the estimate (`needs`, read on the route with the row's own sizes): the two ways are
  # said, as for a missing size (cB-01 of the verification of 2026-11-26)
  se_rec <- function(lead) {
    if (has_var || is.na(needs) || !grepl(paste0("user_se_", sfx), needs, fixed = TRUE)) return("")
    paste0(lead, se_cols)
  }
  # an interval entered beside the value, which the route found unusable (zero width, a
  # value outside it)
  ci_entered <- !is.na(num(paste0("user_ci_lo_", sfx))) || !is.na(num(paste0("user_ci_up_", sfx)))
  switch(reason,
    unreachable = unreach,
    # dw, gw, mdw: a d under dw or a g under gw without a standard error, which the study's own
    # gives (needs "user_se_<scope>"). A type that never gives the measure is recorded
    # "unreachable" by the route itself (C4's handoff H-C4-1). Said from the record (broad
    # audit of 59f8bb0, hB-04): the near-miss search read an unusable interval as a variance
    within_measure = if (is.na(need_txt) || !ci_entered) NA_character_ else paste0(
      no_var, " (the interval entered cannot be used): add ", se_cols),
    # (with the column its conversion reads besides, which the row does not give: both are asked
    # at once, eB-02 of the verification of 2026-11-23)
    no_se = {
      extra <- if (is.na(needs)) character(0) else trimws(strsplit(needs, "+", fixed = TRUE)[[1]])
      extra <- extra[nzchar(extra) & !startsWith(extra, "user_")]
      if (!length(extra)) paste0(no_var, ": add ", se_cols) else paste0(
        no_var, ", and its conversion to '", .guidance_measure_label(measure), "' needs ",
        .guidance_needs_what(extra), ", which the row does not give: add ", se_cols, ", and ",
        paste0("'", extra, "'", collapse = " + "))
    },
    no_sizes = if (is.na(need_txt)) NA_character_ else paste0(
      if (has_var) paste0(Who, " is converted to '", .guidance_measure_label(measure), "' with ") else
        paste0(no_var, ", and its standard error is computed from "),
      if (grepl("n_exp|n_nexp", needs)) "the group sizes" else "the sample size",
      ", which the row does not give: add ", need_txt, se_alt(", or ")),
    no_arms = if (is.na(need_txt)) NA_character_ else paste0(
      Who, " is converted to '", .guidance_measure_label(measure), "' with ",
      .guidance_needs_what(trimws(strsplit(needs, "+", fixed = TRUE)[[1]])), ", which the row ",
      "does not give: add ", need_txt),
    no_baseline_risk = paste0(
      Who, " is converted to '", .guidance_measure_label(measure), "' with the risk of the event in the non-exposed ",
      "group, which the row does not give: add ", if (is.na(need_txt)) "'baseline_risk'" else need_txt),
    no_margins = if (is.na(need_txt)) paste0(
      Who, " is converted to '", .guidance_measure_label(measure), "' through its 2x2 table, and the margins entered ",
      "leave a group empty: check 'n_cases', 'n_controls' and the group sizes") else paste0(
      Who, " is converted to '", .guidance_measure_label(measure), "' through its 2x2 table, which needs the margins ",
      "the row does not give: add ", need_txt),
    mathur_inputs = if (is.na(need_txt)) NA_character_ else paste0(
      Who, " is converted to '", .guidance_measure_label(measure), "' with cor_to_smd = 'mathur', which needs the ",
      "unit and the standard deviation of the predictor: add ", need_txt),
    # an adjusted mean difference with its standard error (broad audit of 59f8bb0, hB-10, I-6):
    # its d is standardized by the SD of the outcome, which the SD of the residuals its
    # standard error gives reaches only with the correlation of the covariate
    no_cov_outcome_r = if (has_var) paste0(
      Who, " is an adjusted mean difference, whose d is standardized by the SD of the outcome: ",
      "its standard error gives the SD of the residuals, which needs the correlation between ",
      "the covariate and the outcome, as for 'ancova_md': add ",
      if (is.na(need_txt)) "'cov_outcome_r'" else need_txt) else paste0(
      no_var, ", and its standard error computed from the group sizes needs the ",
      "correlation between the covariate and the outcome, as for 'cohen_d_adj': add ",
      if (is.na(need_txt)) "'cov_outcome_r'" else need_txt, se_alt(", or ")),
    # the NNT of a null effect, a risk of the exposed group outside 0 to 1, a 2x2 table
    # without a real solution (broad audit of 59f8bb0, hB-03, interface I-6): no column lifts
    # these causes, the value and its companions are to be checked
    null_effect_nnt = paste0(
      Who, " is a null effect (a risk difference of 0, or a ratio of 1), whose number needed ",
      "to treat is infinite, so it gives no '", .guidance_measure_label(measure), "': pool the risk differences, odds ",
      "ratios or risk ratios instead"),
    exposed_risk_out_of_range = paste0(
      Who, " gives, with 'baseline_risk'",
      if (is.finite(num("baseline_risk"))) paste0(" = ", fmt(num("baseline_risk"))) else "",
      ", a risk of the event in the exposed group outside 0 to 1, where no ratio, risk ",
      "difference or number needed to treat is defined, so it gives no '", .guidance_measure_label(measure),
      "': check the value and 'baseline_risk'"),
    # a risk ratio converted to an odds ratio under rr_to_or = "grant" whose own exposed risk is
    # inside 0 to 1 and the upper bound of its interval is not (second round of the broad audit
    # of 59f8bb0, gB-01: the route refuses for the bound, the value is not out of range)
    exposed_risk_bound_out_of_range = paste0(
      Who, " gives, with 'baseline_risk'",
      if (is.finite(num("baseline_risk"))) paste0(" = ", fmt(num("baseline_risk"))) else "",
      ", a risk of the event in the exposed group inside 0 to 1, but the upper bound of its ",
      "interval gives one of 1 or more, which rr_to_or = 'grant' cannot convert to an odds ratio, ",
      "so it gives no '", .guidance_measure_label(measure), "': check the interval and 'baseline_risk'"),
    # a baseline risk entered and read as missing by the conversion, 1 or more or below 0 (fA-03 of
    # the verification of 2026-11-22): no column lifts it, the baseline risk is to be checked
    baseline_risk_out_of_range = paste0(
      Who, " is converted to '", .guidance_measure_label(measure), "' with the risk of the event in the non-exposed group, ",
      "and ", .baseline_risk_read_txt(num("baseline_risk"))),
    dipietrantonj_no_solution = {
      opt <- if (measure %in% c("or", "logor")) "rr_to_or" else "or_to_rr"
      paste0(Who, " gives no '", .guidance_measure_label(measure), "': the 2x2 table that ", opt, " = 'dipietrantonj' ",
             "rebuilds has no real solution for this value and these group sizes. Use another ",
             "value of '", opt, "' (its column or the argument of convert_df())")
    },
    # (no pointer to warnings convert_df() may not give, as for the fallback of a complete
    # input: a risk ratio beside a baseline risk of 0 gives none; gD-02 of the second round)
    other = paste0(
      Who, " is read but gives no '", .guidance_measure_label(measure), "', for a reason the input checks do not name: ",
      "check the value and the columns entered beside it"),
    no_residual_df = paste0(
      Who, " gives no effect size: ",
      if (is.finite(q_cov) && q_cov < 0) paste0("'n_cov_ancova' = ", fmt(q_cov),
                                                 " is not a number of covariates")
      else paste0(
        "'n_cov_ancova' = ", fmt(q_cov), " leaves no residual degrees of freedom (",
        # an adjusted r or z with its standard error reads the df of the model (QH2 of the broad
        # audit of 59f8bb0), one without the df of the variance of its Fisher's z
        if (smd) "n_exp + n_nexp - 2 - n_cov_ancova" else if (has_var) "n_sample - 2 - n_cov_ancova"
        else "n_sample - 3 - n_cov_ancova",
        if (is.finite(df)) paste0(" = ", fmt(df)) else " is 0 or less", ")"),
      ". Check 'n_cov_ancova' and the ", if (smd) "group sizes" else "sample size",
      # a typed d, g or md gives nothing without residual degrees of freedom, with its standard
      # error or without (jA-04, Q-C2-1, hB-10): the study's SE is offered only where the record
      # says that, entered, it gives the estimate (an adjusted r of n_sample - 2 - n_cov_ancova
      # above 0, a value with no type passed through; cB-01)
      se_rec(", or add ")),
    df_le_1 = paste0(
      "Hedges' correction needs more than 1 degree of freedom (",
      if (type %in% c("r", "z")) "n_sample - 2" else if (identical(rec$scope[1], "adjusted"))
        "n_exp + n_nexp - 2 - n_cov_ancova" else "n_exp + n_nexp - 2",
      if (is.finite(df)) paste0(" = ", fmt(df)) else " is 1 or less",
      "), so ", who, " gives no effect size: check the group sizes", se_rec(", or add ")),
    within_df_le_1 = paste0(
      "Hedges' correction of a within-group effect needs more than 1 degree of freedom ",
      "(n_exp - 1", if (is.finite(df)) paste0(" = ", fmt(df)) else " is 1 or less",
      "), so ", who, " gives no effect size: check the size of the group", se_rec(", or add ")),
    small_n = paste0(if (is.finite(mathur_small_n)) paste0(
      "'n_sample' = ", fmt(mathur_small_n), " is too small for cor_to_smd = 'mathur' (the variance ",
      "needs n_sample above 3), so ", who, " gives no effect size") else
      .guidance_cor_small_n(.user_cor_n(num("n_exp"), num("n_nexp"), num("n_sample")), who),
      se_rec(": add ")),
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
      # the detail of the refusal ("read": a table read by its exact interval gives the values
      # back, others cannot be ruled out), as the warning and the guidance of the native route
      # say it (H-C4-2; fA-05 of the verification of 2026-11-22: the user value had the general
      # text of a table too large to be searched)
      .guidance_fit_refusal(sub("^table_", "", reason), dir, meth, Who, detail = fit_detail)
    },
    scale_blocked = .guidance_scale_blocked(measure, scale_val, if (lab_set) raw_lab else type,
                                            blank = !lab_set, sfx = sfx),
    out_of_domain = , cor_edge = {
      fl <- if (identical(type, "icc")) {
        .user_icc_floor(num("n_measurements"), num("n_sample"), row_data[["icc_type"]])
      } else -1
      # said from the reason of the record, not by testing the value again (broad audit of
      # 59f8bb0, hB-04: a z of 20, whose correlation is 1 in double precision, and an infinite
      # value fell back to the generic text)
      .guidance_user_out_of_range(type, v, raw_lab, sfx, icc_floor = fl, reason = reason)
    },
    arm_above_total = {
      # a group larger than n_sample (tB-03 of the submission audit of 2.0.2, .arm_above_total())
      ns <- num("n_sample")
      big <- c(n_exp = num("n_exp"), n_nexp = num("n_nexp"))
      big <- big[is.finite(big) & is.finite(ns) & big > ns]
      paste0(
        if (length(big)) paste0(paste0("'", names(big), "' = ", fmt(big), collapse = " and "),
                                if (length(big) > 1) " are" else " is",
                                " larger than 'n_sample' = ", fmt(ns)) else
          "A group size is larger than 'n_sample'",
        ", and a group cannot be larger than the whole sample, so ", who,
        " gives no effect size: check the group sizes and 'n_sample'")
    },
    cor_out_of_range = paste0(
      Who, " is converted to a correlation outside -1 to 1 (the biserial correlation of a large ",
      "d under smd_to_cor = 'viechtbauer'), which has no Fisher's z, so it gives no effect size ",
      "under measure = 'z'. Use smd_to_cor = 'lipsey_cooper', or check the value"),
    label_unknown = .guidance_unread_label(raw_lab, .user_normalise_type(raw_lab)$refused_kind, sfx),
    label_blank_refused = {
      # (a value without a standard error is asked for it too, eB-02 of the verification of 2026-11-23)
      cs <- if (is.na(needs)) character(0) else trimws(strsplit(needs, "+", fixed = TRUE)[[1]])
      lab_need <- setdiff(cs[nzchar(cs)], paste0("user_se_", sfx))
      paste0(
        "The value in 'user_es_", sfx, "' has no type, and under measure = '", .guidance_measure_label(measure),
        "' an entered value is read only with its type (a ratio on its natural or its log ",
        "scale): add ", if (length(lab_need)) paste0("'", lab_need, "'", collapse = " + ") else
          paste0("'user_es_original_measure_", sfx, "'"),
        if (paste0("user_se_", sfx) %in% cs) paste0(", and ", se_cols) else "")
    },
    other_measure = paste0(
      "The value entered as '", if (lab_set) raw_lab else type, "' is a measure of its own, used ",
      "only under measure = ", if (type %in% c("rp", "zp")) "'rp' or 'zp'" else paste0("'", type, "'"),
      " (see ?es_from_user_", sfx, ")"),
    scope_not_read = paste0(
      "Under measure = '", .guidance_measure_label(measure), "' the adjusted user columns are not read, so the value in ",
      "'user_es_", sfx, "' gives no effect size"),
    no_user_route = paste0(
      "Under measure = '", .guidance_measure_label(measure), "' no user column is read, so the value in 'user_es_", sfx,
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
  r <- .guidance_quietly(do.call(es_from_user_crude, a), measure)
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
  unreach <- paste0("The value entered as '", raw_lab, "' cannot be converted to '", .guidance_measure_label(measure),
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
        Who, " is converted to '", .guidance_measure_label(measure), "' with cor_to_smd = 'mathur', which needs the ",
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
    return(paste0(Who, " is converted to '", .guidance_measure_label(measure), "' with the sample size, which the row ",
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
  # the unadjusted SDs of the baseline give what the covariate explains of the adjusted means
  base_sd <- function(arm) has(paste0("mean_pre_sd_", arm)) || has(paste0("mean_pre_se_", arm)) ||
    (has(paste0("mean_pre_ci_lo_", arm)) && has(paste0("mean_pre_ci_up_", arm)))
  if (base_sd("exp") && base_sd("nexp")) {
    for (m in intersect(.ancova_pre_post_routes(), names(method_cols))) {
      method_cols[[m]]$shared <- setdiff(method_cols[[m]]$shared, "cov_outcome_r")
    }
  }
  for (m in intersect(.ordinal_routes(), names(method_cols))) {
    method_cols[[m]] <- .ordinal_required_columns(method_cols[[m]], row_data)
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
  # or_to_cor = "lipsey_cooper" converts an odds ratio to a correlation with the total sample
  # size (n_sample, the two groups or the two margins): without it the odds-ratio routes give
  # no r or z, and the guidance called them complete (second round of the broad audit of
  # 59f8bb0, gG-07; the pattern of G-15 and F-08)
  if (measure %in% c("r", "z") && identical(txt("or_to_cor"), "lipsey_cooper")) {
    for (m in intersect(c("or", "or_se", "or_ci", "or_pval", "logreg_t"), names(method_cols))) {
      method_cols[[m]]$shared_any <- c(method_cols[[m]]$shared_any,
                                       list("n_sample", c("n_exp", "n_nexp"), c("n_cases", "n_controls")))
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
  # the p-value of an adjusted value gives a standard error for a ratio or a risk difference
  # only (.user_pval_types): it is not offered on another type
  if ("user_input_adj" %in% names(method_cols) &&
      !((if (is.na(user_type)) measure else user_type) %in% .user_pval_types)) {
    method_cols$user_input_adj$shared_any <- Filter(function(s) !identical(s, "user_pval_adj"),
                                                    method_cols$user_input_adj$shared_any)
  }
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
  # The log ratio of two SDs reads no mean: only the log ratio of two coefficients of
  # variation does (broad audit of 59f8bb0, hX-07: a row with the two SDs was asked for the
  # two means under logvr)
  if (identical(measure, "logvr")) {
    for (m in intersect(c("variability_means_sd", "variability_means_se", "variability_means_ci"),
                        names(method_cols))) {
      method_cols[[m]]$specific <- setdiff(method_cols[[m]]$specific, c("mean_exp", "mean_nexp"))
    }
  }
  # Under md and mdw a mean difference entered with standard errors keeps them: its SE is
  # computed from the SEs received, interval on 1.96 without a group size (broad audit of
  # 59f8bb0, hE-03, interface I-7). The group sizes are not asked there; the interval routes
  # still read them (the df of the interval), and the plotted means only from two SE bars.
  if (measure %in% c("md", "mdw")) {
    se_routes <- c("md_se", "ancova_md_se", "means_se", "ancova_means_se", "mean_change_se",
                   "means_se_pre_post", "mean_change_se_single_group", "means_se_pre_post_single_group",
                   # the difference of the mean changes with its standard error, read as md_se
                   "md_change_se")
    for (pl in c("means_plot", "ancova_means_plot")) {
      stem <- if (identical(pl, "means_plot")) "plot_mean_" else "plot_ancova_mean_"
      se_only <- vapply(c("exp", "nexp"), function(arm) {
        bars <- paste0(stem, c("sd_up_", "sd_lo_", "ci_up_", "ci_lo_"), arm)
        se_b <- paste0(stem, c("se_up_", "se_lo_"), arm)
        any(vapply(se_b, has, logical(1))) && !any(vapply(bars, has, logical(1)))
      }, logical(1))
      if (all(se_only)) se_routes <- c(se_routes, pl)
    }
    # (the routes that complete a group from n_sample carry their sizes as a set of alternatives,
    # bF-05, which are not asked either)
    sz_set <- function(s) any(s %in% c("n_exp", "n_nexp"))
    # a difference in slope times its duration is a mean difference, without any SD or group size
    for (m in intersect(.slope_routes(), names(method_cols))) method_cols[[m]]$shared <- "slope_duration"
    for (m in intersect(se_routes, names(method_cols))) {
      method_cols[[m]]$shared <- setdiff(method_cols[[m]]$shared, c("n_exp", "n_nexp"))
      sa <- Filter(Negate(sz_set), method_cols[[m]]$shared_any)
      method_cols[[m]]$shared_any <- if (length(sa)) sa else NULL
    }
    # A t or F that compares the changes of the two groups gives a mean difference only from the
    # two mean changes of its row (their difference, with the standard error |difference| / t):
    # they are asked for here, so a row with the statistic and the group sizes reads "only add
    # 'mean_change_exp' + 'mean_change_nexp'"
    if (identical(measure, "md")) {
      for (m in intersect(c(.change_t_routes(), .change_d_routes()), names(method_cols))) {
        method_cols[[m]]$shared <- union(method_cols[[m]]$shared, c("mean_change_exp", "mean_change_nexp"))
        method_cols[[m]]$optional <- setdiff(method_cols[[m]]$optional, c("mean_change_exp", "mean_change_nexp"))
      }
    }
    # The correlation between the covariate and the outcome cancels in the SE of a raw mean
    # difference (A-04, jE-03, Q-C6-2): the adjusted routes that give md without it are not
    # asked for it, read on the routes themselves (.guidance_md_without_r(); second round of
    # the broad audit of 59f8bb0, gD-11)
    for (m in intersect(.guidance_md_without_r(), names(method_cols))) {
      method_cols[[m]]$shared <- setdiff(method_cols[[m]]$shared, "cov_outcome_r")
    }
  }
  attr(method_cols, "mathur_user") <- mathur_user
  attr(method_cols, "mathur_small_n") <- mathur_small_n
  attr(method_cols, "cor_small_n") <- cor_small_n
  attr(method_cols, "cor_small_what") <- cor_small_what
  method_cols
}

#' The adjusted routes that give a mean difference with its standard error without
#' 'cov_outcome_r', read on the routes (second round of the broad audit of 59f8bb0, gD-11)
#'
#' Every exported route with a `cov_outcome_r` argument is called once per session on one
#' valid row with that correlation missing; the routes that return a finite md and md_se are
#' named by their `info_used`. Cached in `.guidance_cache`.
#' @return character vector of method names
#' @noRd
.guidance_md_without_r <- function() {
  if (!is.null(.guidance_cache$md_free)) return(.guidance_cache$md_free)
  v <- list(n_exp = 30, n_nexp = 30, n_cov_ancova = 1, cov_outcome_r = NA_real_,
            ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .78, ancova_md_ci_lo = .44,
            ancova_md_ci_up = 3.56, ancova_md_pval = .012, ancova_mean_exp = 10,
            ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3,
            ancova_mean_se_exp = .55, ancova_mean_se_nexp = .55, ancova_mean_ci_lo_exp = 8.9,
            ancova_mean_ci_up_exp = 11.1, ancova_mean_ci_lo_nexp = 6.9, ancova_mean_ci_up_nexp = 9.1,
            ancova_mean_sd_pooled = 3, mean_sd_pooled = 3.2, plot_ancova_mean_exp = 10,
            plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
            plot_ancova_mean_sd_lo_nexp = 5, plot_ancova_mean_sd_up_nexp = 11)
  ns <- asNamespace("metaConvert")
  fns <- grep("^es_from_", ls(ns), value = TRUE)
  fns <- setdiff(fns, c("es_from_user_crude", "es_from_user_adj"))
  out <- character(0)
  for (fn in fns) {
    f <- get(fn, envir = ns)
    fm <- names(formals(f))
    if (!"cov_outcome_r" %in% fm) next
    a <- v[intersect(names(v), fm)]
    r <- .guidance_quietly(do.call(f, a))
    if (is.data.frame(r) && all(c("md", "md_se", "info_used") %in% names(r)) &&
        is.finite(r$md[1]) && is.finite(r$md_se[1])) {
      out <- c(out, as.character(r$info_used[1]))
    }
  }
  .guidance_cache$md_free <- unique(out)
  .guidance_cache$md_free
}
.guidance_cache <- new.env(parent = emptyenv())

#' A call of a route made by the guidance (a probe or the replay of an advice), which changes no
#' state of the session (eB-01 of the verification of 2026-11-23)
#'
#' A route can mark the key of a note shown once per session (.notify_once()), set or take a
#' record of the values it was given (.or_rr_fit_env, .linreg_stat_env), and it reads the switches
#' convert_df() sets for the measure it converts to (.mcv_notices: quiet, skip_tetrachoric,
#' cor_not_read, skip_or_to_rr, skip_rr_to_or; .icc_notices: in_convert_df). The replay of an advice
#' swallowed the note of an out-of-range biserial correlation and marked its key, so the next
#' convert_df() of the session did not show it. The call here runs with the notes quiet (a quiet
#' note marks no key) and the switches set as convert_df() sets them for `measure`, so the route
#' reads the row as convert_df() reads it and rebuilds no 2x2 table the measure does not read; with
#' `measure` NA (a probe that reads no measure: the map of the routes, the ratio a route reads) the
#' optional parts are skipped. Every warning and message is muffled and an error is read as NULL.
#' On exit the four environments hold exactly what they held before.
#' @param expr the call (evaluated here)
#' @param measure the measure as convert_df() stores it ("logor" for "or"), or NA
#' @return the value of the call, or NULL on an error
#' @noRd
.guidance_quietly <- function(expr, measure = NA_character_) {
  envs <- list(.mcv_notices, .icc_notices, .or_rr_fit_env, .linreg_stat_env)
  snap <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  on.exit(for (k in seq_along(envs)) {
    e <- envs[[k]]
    rm(list = setdiff(ls(e, all.names = TRUE), names(snap[[k]])), envir = e)
    for (nm in names(snap[[k]])) assign(nm, snap[[k]][[nm]], envir = e)
  }, add = TRUE)
  m <- if (length(measure) == 1L && !is.na(measure)) as.character(measure) else NA_character_
  need <- if (is.na(m)) c(or_to_rr = FALSE, rr_to_or = FALSE) else .or_rr_fit_needed(m)
  assign("quiet", TRUE, envir = .mcv_notices)
  assign("skip_tetrachoric", !m %in% c("r", "z"), envir = .mcv_notices)
  assign("cor_not_read", !m %in% c("r", "z"), envir = .mcv_notices)
  assign("skip_or_to_rr", !isTRUE(need[["or_to_rr"]]), envir = .mcv_notices)
  assign("skip_rr_to_or", !isTRUE(need[["rr_to_or"]]), envir = .mcv_notices)
  assign("in_convert_df", TRUE, envir = .icc_notices)
  tryCatch(suppressWarnings(suppressMessages(expr)), error = function(e) NULL)
}

#' Stand-in values of the input columns, for the replay of an advice (fC-03, fC-04 of the
#' verification of 2026-11-22)
#'
#' One coherent study (two groups of 40 and 60, one 2x2 table 16/24 against 15/45, the statistics
#' they imply). A replay takes the row's own values, and for the columns the advice asks for the
#' values .guidance_replay_values() builds around them; these numbers serve where the row gives
#' nothing to build on (and as the width of an interval, the spread of the quantiles), so that what
#' decides is the row (its group sizes, its covariate count, its ratio and baseline risk).
#' @noRd
.guidance_stand_in <- function() {
  list(
    n_exp = 40, n_nexp = 60, n_sample = 100, n_cases = 31, n_controls = 69,
    n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45,
    prop_cases_exp = .4, prop_cases_nexp = .25, baseline_risk = .25, time_exp = 400, time_nexp = 600,
    mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47,
    mean_se_nexp = .41, mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2,
    mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
    md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
    student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06,
    etasq_adj = .07, pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5,
    hedges_g = .5, cov_outcome_r = .3, n_cov_ancova = 1,
    ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2,
    ancova_md_pval = .002, ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
    ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
    ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9,
    ancova_mean_ci_up_exp = 11, ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8,
    ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8, ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39,
    ancova_mean_pre_ci_lo_exp = 7, ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2,
    ancova_mean_pre_ci_up_nexp = 8.8,
    ancova_mean_sd_pooled = 3.1, beta_std = .25, beta_unstd = 2, sd_dv = 4,
    mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3,
    mean_pre_se_exp = .47, mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9,
    mean_pre_ci_lo_nexp = 7.2, mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
    mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
    mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05,
    mean_change_ci_up_exp = 2.95, mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27,
    mean_change_pval_exp = .001, mean_change_pval_nexp = .3, paired_t_exp = 4.2, paired_t_nexp = 1.1,
    paired_t_pval_exp = .0002, paired_t_pval_nexp = .28, paired_f_exp = 17.6, paired_f_nexp = 1.2,
    paired_f_pval_exp = .0002, paired_f_pval_nexp = .28, paired_d_exp = .67, paired_d_nexp = .15,
    paired_g_exp = .66, paired_g_nexp = .15, paired_d_type = "change_score",
    student_t_change = 2.45, student_t_change_pval = .016, anova_f_change = 6, anova_f_change_pval = .016,
    etasq_change = .058,
    # the difference of the mean changes and the d of the changes of the same two groups of 40 and 60
    md_change = 1.5, md_change_se = .612, md_change_ci_lo = .285, md_change_ci_up = 2.715,
    md_change_pval = .016, cohen_d_change = .5, hedges_g_change = .5,
    cohen_d_change_type = "change_score",
    # their difference in slope, 0.5 per unit of time over 3 units
    slope_md = .5, slope_md_se = .2, slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5,
    slope_md_pval = .012, slope_duration = 3,
    # a Mann-Whitney test of the two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
    mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
    mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
    med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
    med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
    plot_mean_exp = 10, plot_mean_nexp = 8, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13,
    plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2, plot_mean_se_lo_exp = 9.5,
    plot_mean_se_up_exp = 10.5, plot_mean_se_lo_nexp = 7.6, plot_mean_se_up_nexp = 8.4,
    plot_ancova_mean_exp = 10, plot_ancova_mean_nexp = 8, plot_ancova_mean_se_lo_exp = 9.5,
    plot_ancova_mean_se_up_exp = 10.5, plot_ancova_mean_se_lo_nexp = 7.6,
    plot_ancova_mean_se_up_nexp = 8.4, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
    plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
    pearson_r = .3, fisher_z = .31, spearman_r = .3,
    or = 2, logor_se = .4394, or_ci_lo = .845, or_ci_up = 4.73, or_pval = .115,
    rr = 1.6, logrr_se = .2958, rr_ci_lo = .896, rr_ci_up = 2.86, rr_pval = .112,
    rd = -.15, rd_se = .0955, rd_ci_lo = -.337, rd_ci_up = .037, rd_pval = .116,
    phi = .159, chisq = 2.53, chisq_pval = .112, logreg_t = 1.577,
    n_covariates = 1, linreg_t = 2.5, linreg_b = .8, linreg_b_se = .3, linreg_b_ci_lo = .21,
    linreg_b_ci_up = 1.39, linreg_b_pval = .009, sd_iv = 2, unit_increase_iv = 1)
}

#' The exported route of each method (its info_used), read on the routes: each is called once
#' per session with the stand-in values its formals take. Cached in `.guidance_cache`.
#' @noRd
.guidance_route_of <- function() {
  if (!is.null(.guidance_cache$route_of)) return(.guidance_cache$route_of)
  v <- .guidance_stand_in()
  ns <- asNamespace("metaConvert")
  fns <- setdiff(grep("^es_from_", ls(ns), value = TRUE),
                 c("es_from_user_crude", "es_from_user_adj", "es_from_sd_reliability"))
  out <- character(0)
  for (fn in fns) {
    f <- get(fn, envir = ns)
    if (!is.function(f)) next
    a <- v[intersect(names(v), names(formals(f)))]
    if (!length(a)) next
    r <- .guidance_quietly(do.call(f, a))
    if (is.data.frame(r) && "info_used" %in% names(r) && nrow(r)) {
      m <- as.character(r$info_used[1])
      if (!is.na(m) && !m %in% names(out)) out[m] <- fn
    }
  }
  .guidance_cache$route_of <- out
  out
}

#' The intervals .guidance_replay_values() builds and reads: per element, the column of the
#' estimate, of its lower bound and of its upper bound (a ratio, "or" or "rr", is read on the log
#' scale). One list, read by the replay and by the tests that scan it.
#' @noRd
.guidance_interval_triplets <- function() {
  list(c("mean_exp", "mean_ci_lo_exp", "mean_ci_up_exp"), c("mean_nexp", "mean_ci_lo_nexp", "mean_ci_up_nexp"),
       c("mean_pre_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp"),
       c("mean_pre_nexp", "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp"),
       c("mean_change_exp", "mean_change_ci_lo_exp", "mean_change_ci_up_exp"),
       c("mean_change_nexp", "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp"),
       c("ancova_mean_exp", "ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp"),
       c("ancova_mean_nexp", "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp"),
       c("ancova_mean_pre_exp", "ancova_mean_pre_ci_lo_exp", "ancova_mean_pre_ci_up_exp"),
       c("ancova_mean_pre_nexp", "ancova_mean_pre_ci_lo_nexp", "ancova_mean_pre_ci_up_nexp"),
       c("md", "md_ci_lo", "md_ci_up"), c("ancova_md", "ancova_md_ci_lo", "ancova_md_ci_up"),
       c("md_change", "md_change_ci_lo", "md_change_ci_up"),
       c("slope_md", "slope_md_ci_lo", "slope_md_ci_up"),
       c("linreg_b", "linreg_b_ci_lo", "linreg_b_ci_up"), c("rd", "rd_ci_lo", "rd_ci_up"),
       c("or", "or_ci_lo", "or_ci_up"), c("rr", "rr_ci_lo", "rr_ci_up"),
       c("plot_mean_exp", "plot_mean_sd_lo_exp", "plot_mean_sd_up_exp"),
       c("plot_mean_nexp", "plot_mean_sd_lo_nexp", "plot_mean_sd_up_nexp"),
       c("plot_mean_exp", "plot_mean_se_lo_exp", "plot_mean_se_up_exp"),
       c("plot_mean_nexp", "plot_mean_se_lo_nexp", "plot_mean_se_up_nexp"),
       c("plot_ancova_mean_exp", "plot_ancova_mean_sd_lo_exp", "plot_ancova_mean_sd_up_exp"),
       c("plot_ancova_mean_nexp", "plot_ancova_mean_sd_lo_nexp", "plot_ancova_mean_sd_up_nexp"),
       c("plot_ancova_mean_exp", "plot_ancova_mean_se_lo_exp", "plot_ancova_mean_se_up_exp"),
       c("plot_ancova_mean_nexp", "plot_ancova_mean_se_lo_nexp", "plot_ancova_mean_se_up_nexp"))
}

#' The values a replay gives the columns an advice asks for, built around the values of the row
#' (eB-03 and eG-01 of the verification of 2026-11-23)
#'
#' The stand-in study (.guidance_stand_in()) is read only where the row gives nothing to build
#' on: quartiles 8 to 12 beside a median of 25 are out of order, 16 cases beside a group of 2
#' exceed it, and the route then gave nothing for the stand-in values, not for the row, so an
#' advice that works was withdrawn. A group size is the total minus the other group (else the
#' other group, else half the total); the cells of a group are half of it (the other cell its
#' remainder); a margin is the sum of the cells of the row, else the total minus the other
#' margin, else a third of the total; a proportion is a count of its group; the quantiles of a
#' group are spread around those it gives (or its mean), with its SD when it gives no two; an
#' interval is centred on its estimate (on the log scale for a ratio), an estimate asked beside
#' its interval is the centre of it, and one asked beside a single bound lies half the width of
#' the stand-in interval inside that bound (dB-04 of the verification of 2026-11-25); an odds
#' ratio or a risk ratio beside the statistic of
#' a model has the sign of that statistic, and the reverse; a phi, a chi-square and its p-value
#' stay within what the margins allow; a baseline risk is that of the non-exposed cells, else
#' one with which the ratio or the risk difference of the row gives a risk of the exposed group
#' inside 0 to 1.
#' @param add the columns the advice asks for, `row_data` the row
#' @return a named list (one value per column of `add`), or NULL where the row itself rules out
#'   any coherent value (quantiles out of order, a group larger than its total, a negative cell):
#'   the replay then keeps the advice
#' @noRd
.guidance_replay_values <- function(add, row_data) {
  v <- .guidance_stand_in()
  if (!all(add %in% names(v))) return(NULL)
  num <- function(nm) {
    x <- row_data[[nm]]
    if (is.null(x) || length(x) != 1) NA_real_ else suppressWarnings(as.numeric(x))
  }
  out <- list()
  # the value of the row, or the value built for a column asked (NA while it is not built)
  cur <- function(nm) if (!is.null(out[[nm]])) out[[nm]] else if (nm %in% add) NA_real_ else num(nm)
  ok <- function(x) length(x) == 1 && !is.na(x) && is.finite(x)
  put <- function(nm, x) if (nm %in% add && is.null(out[[nm]])) out[[nm]] <<- x
  sides <- c("exp", "nexp")
  other <- c(exp = "nexp", nexp = "exp")
  # the sizes of the groups and the total
  for (s in sides) {
    n_s <- paste0("n_", s); n_o <- paste0("n_", other[[s]])
    cells <- cur(paste0("n_cases_", s)) + cur(paste0("n_controls_", s))
    # (the other group is copied only from 3 participants: a copy of a group of 1 or 2 built a
    # degenerate group the row does not give, and an advice that works was read as giving nothing,
    # lot 3 of 2.0.2)
    put(n_s, if (ok(cells)) cells else if (ok(cur("n_sample")) && ok(cur(n_o))) cur("n_sample") - cur(n_o) else
      if (ok(cur(n_o)) && cur(n_o) >= 3) cur(n_o) else
        if (ok(cur("n_sample")) && cur("n_sample") >= 4) floor(cur("n_sample") / 2) else v[[n_s]])
    if (n_s %in% add && ok(cur(n_s)) && cur(n_s) <= 0) return(NULL)
  }
  put("n_sample", if (ok(cur("n_exp")) && ok(cur("n_nexp"))) cur("n_exp") + cur("n_nexp") else
    if (ok(num("n_cases")) && ok(num("n_controls"))) num("n_cases") + num("n_controls") else
      if (ok(cur("n_exp"))) 2 * cur("n_exp") else if (ok(cur("n_nexp"))) 2 * cur("n_nexp") else v$n_sample)
  # the cells of each group: half the group, the other cell its remainder
  for (s in sides) {
    ca <- paste0("n_cases_", s); co <- paste0("n_controls_", s); n_s <- cur(paste0("n_", s))
    put(ca, if (ok(n_s) && ok(cur(co))) n_s - cur(co) else if (ok(n_s)) floor(n_s / 2) else
      if (ok(cur(co))) cur(co) else v[[ca]])
    put(co, if (ok(n_s) && ok(cur(ca))) n_s - cur(ca) else if (ok(cur(ca))) max(1, cur(ca)) else v[[co]])
    if ((ca %in% add && ok(cur(ca)) && cur(ca) < 0) || (co %in% add && ok(cur(co)) && cur(co) < 0)) return(NULL)
    p <- paste0("prop_cases_", s)
    put(p, if (ok(cur(ca)) && ok(n_s) && n_s > 0) cur(ca) / n_s else
      if (ok(n_s) && n_s > 0) max(1, round(v[[p]] * n_s)) / n_s else v[[p]])
  }
  # the margins: the cells of the row, else the total minus the other margin, else a third of it
  tot <- if (ok(cur("n_sample"))) cur("n_sample") else cur("n_exp") + cur("n_nexp")
  cc <- cur("n_cases_exp") + cur("n_cases_nexp"); kk <- cur("n_controls_exp") + cur("n_controls_nexp")
  put("n_cases", if (ok(cc)) cc else if (ok(tot) && ok(cur("n_controls"))) tot - cur("n_controls") else
    if (ok(tot)) max(1, round(tot / 3)) else if (ok(cur("n_controls"))) max(1, round(cur("n_controls") / 2)) else v$n_cases)
  put("n_controls", if (ok(kk)) kk else if (ok(tot) && ok(cur("n_cases"))) tot - cur("n_cases") else
    if (ok(cur("n_cases"))) 2 * cur("n_cases") else v$n_controls)
  if (("n_cases" %in% add && ok(cur("n_cases")) && cur("n_cases") < 0) ||
      ("n_controls" %in% add && ok(cur("n_controls")) && cur("n_controls") < 0)) return(NULL)
  # a ratio of the row on its natural scale
  ratio_of <- function(nat, lg) if (ok(cur(nat))) cur(nat) else if (ok(num(lg))) exp(num(lg)) else NA_real_
  # the baseline risk: that of the non-exposed cells, else one that converts the row's value
  if ("baseline_risk" %in% add) {
    br <- if (ok(cur("n_cases_nexp")) && ok(cur("n_nexp")) && cur("n_nexp") > 0) cur("n_cases_nexp") / cur("n_nexp") else v$baseline_risk
    rr <- ratio_of("rr", "logrr")
    if (ok(rr) && rr > 0 && rr * br >= 1) br <- 0.5 / rr
    rd <- cur("rd")
    if (ok(rd) && abs(rd) < 1 && !(br - rd > 0 && br - rd < 1)) br <- 0.5 + rd / 2
    put("baseline_risk", br)
  }
  # an estimate asked beside its two bounds is their centre (geometric for a ratio)
  ivs <- .guidance_interval_triplets()
  mult <- function(iv) iv[1] %in% c("or", "rr")
  for (iv in ivs) {
    lo <- cur(iv[2]); up <- cur(iv[3])
    if (ok(lo) && ok(up)) put(iv[1], if (mult(iv)) sqrt(lo * up) else (lo + up) / 2)
  }
  # An estimate the row does not give, beside the one bound of its interval the row gives: half
  # the width of the stand-in interval inside that bound (on the log scale for a ratio). The
  # stand-in estimate made the interval impossible beside a bound far from it (a mean of 8 beside
  # a lower bound of 25.1), the values were read as ruled out by the row and the advice was kept
  # although, followed, it gave nothing (dB-04 of the verification of 2026-11-25, a regression of
  # eB-03). Every estimate is built before any bound, because one estimate has two intervals (the
  # SD and the SE bars of a plotted mean).
  # A risk difference lies within -1 to 1 (its route gives nothing beyond, B-03) and, beside a
  # baseline risk the routes read, leaves the risk of the exposed group, baseline_risk - rd, inside
  # 0 to 1 (the rule the baseline risk built above follows): beside a bound nearer an end of that
  # range than the half-width, it lies half-way between the bound and that end (cB-03 of the
  # verification of 2026-11-26: -1.007 beside an upper bound of -0.82, the replay gave nothing and
  # an advice that works was withdrawn; -0.91 is inside -1 to 1 and gives no odds ratio beside a
  # baseline risk of 0.15, -0.835 does)
  # The range is kept on both sides of the bound given (bB-03 of the verification of 2026-11-27): a
  # bound beyond the end of the range on its own side (an upper bound of 0.40 beside a baseline risk
  # of 0.15, whose risk differences lie in -0.85 to 0.15) left the estimate half a width inside the
  # bound and still outside the range (0.213, an exposed risk of -0.063), the replay gave nothing and
  # an advice that works was withdrawn. The estimate is then read from that end of the range, as
  # from a bound there. A risk ratio beside a baseline risk the routes read lies below
  # 1 / baseline_risk (its exposed risk, the ratio times the baseline risk, below 1), on the log scale
  # its interval is built on.
  br_cur <- .baseline_risk_or_na(cur("baseline_risk"))
  bounded <- list(rd = if (ok(br_cur)) c(max(-1, br_cur - 1), min(1, br_cur)) else c(-1, 1),
                  rr = if (ok(br_cur) && br_cur > 0) c(-Inf, log(1 / br_cur)) else NULL)
  from_bound <- function(iv) {
    lo <- cur(iv[2]); up <- cur(iv[3])
    # (a ratio is built on the log scale: its bounds and the stand-in half-width there)
    if (mult(iv)) {
      lo <- if (ok(lo) && lo > 0) log(lo) else NA_real_
      up <- if (ok(up) && up > 0) log(up) else NA_real_
      h <- log(v[[iv[3]]] / v[[iv[2]]]) / 2
    } else {
      h <- (v[[iv[3]]] - v[[iv[2]]]) / 2
    }
    rg <- bounded[[iv[1]]]
    # (a bound beyond the far end of the range is the row's own incoherence: the estimate is left
    # half a width inside it)
    step <- function(room) if (is.null(rg) || !(room > 0)) h else min(h, room / 2)
    e <- if (ok(lo)) {
      b <- if (is.null(rg)) lo else max(lo, rg[1])
      b + step(if (is.null(rg)) NA else rg[2] - b)
    } else if (ok(up)) {
      b <- if (is.null(rg)) up else min(up, rg[2])
      b - step(if (is.null(rg)) NA else b - rg[1])
    } else NA_real_
    if (mult(iv)) exp(e) else e
  }
  for (iv in ivs) {
    if (iv[1] %in% add && !ok(cur(iv[1]))) {
      e <- from_bound(iv)
      if (ok(e)) put(iv[1], e)
    }
  }
  # The two mean changes and the t that compares them agree in sign (the route gives nothing
  # from a t whose sign contradicts them): a mean change asked beside a t of the row lies on the
  # side of the other mean change that the t names, the stand-in difference apart, and a t asked
  # beside the two mean changes of the row has the sign of their difference.
  # (and so do a difference of the mean changes and a d or g of the changes: the first of them the
  # row gives sets the side, 2026-12-01)
  signed_chg <- c("student_t_change", "md_change", "cohen_d_change", "hedges_g_change")
  tc_row <- NA_real_
  for (sc in signed_chg) if (!ok(tc_row) || tc_row == 0) tc_row <- cur(sc)
  mc_gap <- abs(v$mean_change_exp - v$mean_change_nexp)
  if (ok(tc_row) && tc_row != 0) {
    sg <- sign(tc_row)
    if ("mean_change_exp" %in% add && "mean_change_nexp" %in% add) {
      put("mean_change_nexp", v$mean_change_nexp)
      put("mean_change_exp", v$mean_change_nexp + sg * mc_gap)
    } else if ("mean_change_exp" %in% add && ok(cur("mean_change_nexp"))) {
      put("mean_change_exp", cur("mean_change_nexp") + sg * mc_gap)
    } else if ("mean_change_nexp" %in% add && ok(cur("mean_change_exp"))) {
      put("mean_change_nexp", cur("mean_change_exp") - sg * mc_gap)
    }
  }
  for (sc in intersect(signed_chg, add)) {
    dif <- cur("mean_change_exp") - cur("mean_change_nexp")
    if (ok(dif) && dif < 0) put(sc, -v[[sc]])
  }
  # an odds ratio or a risk ratio beside the statistic of a model has its sign, and the reverse
  t_row <- cur("logreg_t")
  for (nm in c("or", "rr")) {
    if (nm %in% add && ok(t_row)) put(nm, if (t_row < 0) 1 / v[[nm]] else v[[nm]])
  }
  if ("logreg_t" %in% add) {
    rt <- ratio_of("or", "logor")
    if (!ok(rt)) rt <- ratio_of("rr", "logrr")
    put("logreg_t", if (ok(rt) && rt > 0 && rt < 1) -v$logreg_t else v$logreg_t)
  }
  # the bounds of an interval, centred on its estimate (the other bound mirrored when it is given;
  # an estimate neither given nor asked is read from the bound given, as above, and the stand-in
  # estimate serves only where the row gives no bound of that interval)
  for (iv in ivs) {
    if (!any(iv[2:3] %in% add)) next
    est <- cur(iv[1])
    if (!ok(est)) est <- from_bound(iv)
    if (!ok(est)) est <- v[[iv[1]]]
    if (mult(iv)) {
      if (est <= 0) return(NULL)
      f <- sqrt(v[[iv[3]]] / v[[iv[2]]])
      put(iv[2], if (ok(cur(iv[3]))) est^2 / cur(iv[3]) else est / f)
      put(iv[3], if (ok(cur(iv[2]))) est^2 / cur(iv[2]) else est * f)
    } else {
      h <- (v[[iv[3]]] - v[[iv[2]]]) / 2
      put(iv[2], if (ok(cur(iv[3]))) 2 * est - cur(iv[3]) else est - h)
      put(iv[3], if (ok(cur(iv[2]))) 2 * est - cur(iv[2]) else est + h)
    }
    if (ok(cur(iv[2])) && ok(cur(iv[3])) && cur(iv[2]) >= cur(iv[3])) return(NULL)
  }
  # the quantiles of a group: spread around those the group gives, on the positions of a normal
  # five-number summary (minimum and maximum 3 half-IQRs from the median)
  pos <- c(min = -3, q1 = -1, med = 0, q3 = 1, max = 3)
  for (s in sides) {
    nms <- paste0(names(pos), "_", s)
    if (!any(nms %in% add)) next
    q <- vapply(nms, cur, numeric(1))
    kn <- which(is.finite(q))
    if (length(kn) >= 2 && is.unsorted(q[kn])) return(NULL)
    u <- if (length(kn) >= 2) (q[max(kn)] - q[min(kn)]) / (pos[max(kn)] - pos[min(kn)]) else NA_real_
    if (!ok(u) || u <= 0) {
      sd_s <- cur(paste0("mean_sd_", s))
      u <- if (ok(sd_s) && sd_s > 0) 0.6745 * sd_s else if (length(kn)) max(abs(q[kn[1]]) / 5, 1) else
        (v[[nms[4]]] - v[[nms[2]]]) / 2
    }
    m_s <- cur(paste0("mean_", s))
    c0 <- if (length(kn)) q[kn[1]] - pos[kn[1]] * u else if (ok(m_s)) m_s else v[[nms[3]]]
    for (k in seq_along(nms)) put(nms[k], unname(c0 + pos[k] * u))
    q2 <- vapply(nms, cur, numeric(1))
    if (is.unsorted(q2[is.finite(q2)])) return(NULL)
  }
  # a phi, a chi-square and its p-value within what the margins allow (the largest phi of the
  # margins, halved)
  if (any(c("phi", "chisq", "chisq_pval") %in% add)) {
    mg <- .complete_margins(cur("n_exp"), cur("n_nexp"), cur("n_cases"), cur("n_controls"), cur("n_sample"))
    n_t <- mg$n_exp + mg$n_nexp
    phi <- v$phi
    if (ok(n_t) && n_t > 0 && ok(mg$n_cases)) {
      a_p <- min(mg$n_exp, mg$n_cases) / n_t; b_p <- max(mg$n_exp, mg$n_cases) / n_t
      phi_max <- if (b_p > 0 && a_p < 1) sqrt(a_p * (1 - b_p) / (b_p * (1 - a_p))) else NA_real_
      if (ok(phi_max) && phi_max / 2 < phi) phi <- phi_max / 2
      put("chisq", n_t * phi^2)
      put("chisq_pval", stats::pchisq(n_t * phi^2, 1, lower.tail = FALSE))
    }
    put("phi", phi)
  }
  for (nm in add) put(nm, v[[nm]])
  out[add]
}

#' The standardizer convert_df() gives the routes that read no baseline SD, read in its body
#'
#' convert_df() calls the mean-change and paired routes with `pre_post_to_smd_restricted`, a
#' standardizer of the change in place of a baseline one ("cooper" for "bonett" or "morris_dav":
#' those routes refuse a baseline standardizer by an error). The replay of an advice calls a route
#' as convert_df() calls it (dB-03 of the verification of 2026-11-25: it passed "bonett", the route
#' stopped, the replay read NA and kept advices that, followed, gave nothing). The routes and the
#' rule are read in the body of convert_df(), not copied: the routes are the calls whose
#' `pre_post_to_smd` is that variable, the rule the expression assigned to it, evaluated on the
#' value the replay holds. Cached in `.guidance_cache` for the session.
#' @return list(routes = the names of the route functions called so, rule = function(value) the
#'   standardizer they receive; the identity where the body assigns no such variable)
#' @noRd
.guidance_pre_post_restricted <- function() {
  if (!is.null(.guidance_cache$pp_restricted)) return(.guidance_cache$pp_restricted)
  var <- as.name("pre_post_to_smd_restricted")
  routes <- character(0)
  rhs <- NULL
  walk <- function(e) {
    if (!is.call(e)) return(invisible(NULL))
    if (identical(e[[1]], as.name("<-")) && identical(e[[2]], var)) rhs <<- e[[3]]
    nms <- names(e)
    if (is.name(e[[1]]) && !is.null(nms) && "pre_post_to_smd" %in% nms &&
        identical(e[["pre_post_to_smd"]], var)) routes <<- c(routes, as.character(e[[1]]))
    for (k in seq_along(e)) {
      # (an empty argument cannot be read)
      if (identical(e[[k]], quote(expr = ))) next
      walk(e[[k]])
    }
    invisible(NULL)
  }
  walk(body(convert_df))
  rule <- if (is.null(rhs)) function(value) value else function(value) {
    # the expression reads the per-row option column of convert_df()'s data, x[, "pre_post_to_smd"]
    out <- tryCatch(eval(rhs, list(x = data.frame(pre_post_to_smd = as.character(value),
                                                  stringsAsFactors = FALSE)), environment(convert_df)),
                    error = function(e) value)
    if (length(out) == length(value)) as.character(out) else value
  }
  .guidance_cache$pp_restricted <- list(routes = unique(routes), rule = rule)
  .guidance_cache$pp_restricted
}

#' Whether an advice, followed, gives the measure: the route of the method is called with the
#' row's own values, values built around them for the columns the advice asks for (`add`,
#' .guidance_replay_values()), and the row's formula options (fC-03, fC-04 of the verification of
#' 2026-11-22: advices whose route, completed, gives nothing, a sister of a complete input on the
#' same group of 2, covariate count or ratio)
#'
#' The call changes no state of the session (.guidance_quietly(), eB-01). A route that convert_df()
#' calls with the standardizer of the change (the mean-change and paired routes, which refuse a
#' baseline standardizer) receives the standardizer convert_df() gives it
#' (.guidance_pre_post_restricted(), dB-03). A 2x2 table the route
#' refuses to rebuild because no table, or more than one, gives the values back, or after a size
#' or a margin was built, says nothing of the advice: those values are not the study's, so the
#' advice is kept (NA), as where a built value would contradict the row (eB-03, eG-01).
#' @param method the near miss, `row_data` the row (the per-row option columns included), `add`
#'   the columns the advice asks for, `measure` as convert_df() stores it, `args` the arguments
#'   of convert_df() the routes take (attr "conversion_args")
#' @param cause whether to read, on a FALSE, why the completed row gives nothing: the record of the
#'   inputs that give no estimate (.no_estimate_record(), interface I-N) is called on the frame the
#'   route returned and the completed row, and its note, which cites none of the values built for
#'   the replay (`hide`), is attached as attr "cause" (NA when the record names none; lot 3 of
#'   2.0.2). A route that corrects each group by its own J is one that standardizes a change (it
#'   takes `pre_post_to_smd`: the 35 routes of the lists convert_df() passes to the record), of one
#'   group when its function ends in "_single_group".
#' @return TRUE, FALSE, or NA where the advice cannot be replayed (no route, no value for an asked
#'   column, values that contradict the row, a refused 2x2 table, an error)
#' @noRd
.guidance_replay_gives <- function(method, row_data, add, measure, args = NULL, cause = FALSE) {
  fn <- .guidance_route_of()[method]
  if (is.na(fn)) return(NA)
  vals <- .guidance_replay_values(add, row_data)
  if (is.null(vals)) return(NA)
  f <- get(fn, envir = asNamespace("metaConvert"))
  fm <- names(formals(f))
  given <- function(nm) {
    x <- row_data[[nm]]
    !is.null(x) && length(x) == 1 && !is.na(x) && nzchar(as.character(x))
  }
  a <- list()
  for (nm in fm) {
    if (nm %in% add) a[[nm]] <- vals[[nm]] else if (given(nm)) a[[nm]] <- row_data[[nm]] else
      if (!is.null(args) && nm %in% names(args) && length(args[[nm]]) == 1 && !is.na(args[[nm]])) a[[nm]] <- args[[nm]]
  }
  if ("max_asymmetry" %in% fm) a$max_asymmetry <- Inf
  # a route convert_df() calls with the standardizer of the change receives it here too (dB-03 of
  # the verification of 2026-11-25)
  pp <- .guidance_pre_post_restricted()
  if ("pre_post_to_smd" %in% names(a) && unname(fn) %in% pp$routes) a$pre_post_to_smd <- pp$rule(a$pre_post_to_smd)
  # the refusals of the 2x2 reconstruction behind a converted ratio (interface I-2)
  causes <- character(0)
  r <- .guidance_quietly(withCallingHandlers(do.call(f, a), mcv_row_warning = function(w) {
    rec <- w$record
    if (is.data.frame(rec) && all(c("kind", "cause") %in% names(rec)) && any(rec$kind %in% "or_rr_fit")) {
      causes <<- c(causes, as.character(rec$cause))
    }
  }), measure)
  if (!is.data.frame(r) || !nrow(r)) return(NA)
  gives <- isTRUE(.frame_gives(r, measure)[1])
  if (!gives && length(causes) &&
      (any(causes %in% c("none", "ambiguous")) ||
       any(add %in% c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls")))) return(NA)
  if (gives || !isTRUE(cause)) return(gives)
  # the cause the record gives on the completed row (its first line), on the frame of the route
  x1 <- row_data
  x1[names(vals)] <- vals
  x1 <- tryCatch(as.data.frame(x1[vapply(x1, length, integer(1)) == 1L], stringsAsFactors = FALSE),
                 error = function(e) NULL)
  note <- NA_character_
  if (is.data.frame(x1) && nrow(x1) == 1L) {
    # (a scalar call gives one row; the attributes the record reads are kept on a first row)
    r1 <- r
    if (nrow(r) > 1L) {
      r1 <- r[1, , drop = FALSE]
      for (a_nm in c("sign_conflict", "md_no_se", "ratio_read")) {
        v_a <- attr(r, a_nm, exact = TRUE)
        if (length(v_a) >= 1L) attr(r1, a_nm) <- v_a[1]
      }
    }
    j_route <- "pre_post_to_smd" %in% fm
    one <- grepl("_single_group$", unname(fn))
    rec <- tryCatch(.no_estimate_record(
      list(r1), x1, measure, split_adjusted = TRUE,
      single = if (j_route && one) method else character(0),
      two = if (j_route && !one) method else character(0),
      exp = measure %in% c("logor", "logrr", "logirr", "loghr"), hide = add),
      error = function(e) NULL)
    if (is.data.frame(rec) && nrow(rec)) note <- as.character(rec$note[1])
  }
  structure(FALSE, cause = note)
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
    paste0("The value entered as '", raw_lab, "'"), " is not used: measure = '", .guidance_measure_label(measure),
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
.guidance_user_out_of_range <- function(type, v, raw_lab, sfx, icc_floor = -1, reason = NA_character_) {
  v <- suppressWarnings(as.numeric(v))
  col <- paste0("'user_es_", sfx, "'")
  lab_txt <- if (length(raw_lab) != 1 || is.na(raw_lab) || !nzchar(raw_lab)) {
    paste0(", with no type entered, read as '", type, "', the measure requested")
  } else paste0(", entered as '", raw_lab, "'")
  # The reason the user route recorded (hB-04): a value that is not a finite number, and a
  # Fisher's z whose correlation is 1 or -1, are said from it
  if (identical(reason, "out_of_domain") && length(v) == 1 && !is.na(v) && !is.finite(v)) {
    return(paste0("The value entered in ", col, " (", format(v), lab_txt, ") is not a finite ",
                  "number, so it gives no effect size: check the value"))
  }
  if (identical(reason, "cor_edge") && identical(type, "z") && length(v) == 1 && is.finite(v)) {
    return(paste0("The value entered in ", col, " (", format(v, digits = 15, trim = TRUE,
                  scientific = FALSE, drop0trailing = TRUE), lab_txt, ") is the Fisher's z of a ",
                  "perfect correlation (its correlation is 1 or -1 to the precision of the ",
                  "computation), which has no standard error, so it gives no effect size: check the value"))
  }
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
