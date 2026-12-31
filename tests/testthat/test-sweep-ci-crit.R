# Permanent sweep: the quantile each route records for its intervals is the one it used
# (second round of the broad audit of 59f8bb0, interface I-A6). A route that builds the
# interval of a d, g, md or mdw as estimate +/- quantile x SE records that quantile in
# attr(<output>, "ci_crit"), which the CI-width check of summary() reads in place of a rule it
# would guess. Every exported route found by its formals is called on valid rows (its inputs
# taken from the value table below, under several group sizes and every value of its method
# options), and on each row where the recorded quantile, the interval and the SE are finite,
# the width must be 2 x quantile x SE to 1e-8. A route that rebuilds an interval without
# updating its quantile fails here, and so does a finite interval of these columns with no
# quantile recorded. The two user routes are read through their record instead (they hand
# back the interval a study prints).
skip_on_cran()

.cc_vals <- function() {
  list(
    n_exp = 40, n_nexp = 60, n_sample = 100,
    mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47, mean_se_nexp = .41,
    mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2, mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
    md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
    student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06, etasq_adj = .07,
    student_t_change = 2.5, student_t_change_pval = .014, anova_f_change = 6.25, anova_f_change_pval = .014, etasq_change = .06, slope_md = .5, slope_md_se = .2,
    slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5, slope_md_pval = .012, slope_duration = 3, ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8,
    ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39, ancova_mean_pre_ci_lo_exp = 7,
    ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2, ancova_mean_pre_ci_up_nexp = 8.8,
    # the statistics of a Mann-Whitney test of two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
    mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
    mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
    # the difference of the mean changes of the same two groups (2 - 0.5) and the d of their changes
    md_change = 1.5, md_change_se = .6, md_change_ci_lo = .31, md_change_ci_up = 2.69, md_change_pval = .014,
    cohen_d_change = .51, hedges_g_change = .5, cohen_d_change_type = "change_score",
    pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5, hedges_g = .5,
    cov_outcome_r = .3, n_cov_ancova = 1,
    ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2,
    ancova_md_pval = .002, ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
    ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
    ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
    ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
    beta_std = .25, beta_unstd = 2, sd_dv = 4, sd_iv = 2, unit_increase_iv = 1,
    linreg_t = 2.5, linreg_b = 2, linreg_b_se = .8, linreg_b_ci_lo = .4, linreg_b_ci_up = 3.6,
    linreg_b_pval = .014, n_covariates = 1,
    n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45,
    prop_cases_exp = .4, prop_cases_nexp = .25, n_cases = 31, n_controls = 69,
    or = 2, logor_se = .4, or_ci_lo = .9, or_ci_up = 4.4, or_pval = .08, logreg_t = 1.7,
    rr = 1.6, logrr_se = .25, rr_ci_lo = 1, rr_ci_up = 2.6, rr_pval = .05, baseline_risk = .25,
    phi = .2, chisq = 4, chisq_pval = .045,
    pearson_r = .3, fisher_z = .31, spearman_r = .3,
    mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3, mean_pre_se_exp = .47,
    mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9, mean_pre_ci_lo_nexp = 7.2,
    mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
    mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
    mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
    mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001,
    mean_change_pval_nexp = .3, paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002,
    paired_t_pval_nexp = .28, paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002,
    paired_f_pval_nexp = .28, paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15,
    paired_d_type = "change_score",
    med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
    med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
    plot_mean_exp = 10, plot_mean_nexp = 8, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13,
    plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
    plot_ancova_mean_exp = 10, plot_ancova_mean_nexp = 8, plot_ancova_mean_se_lo_exp = 9.5,
    plot_ancova_mean_se_up_exp = 10.5, plot_ancova_mean_se_lo_nexp = 7.6, plot_ancova_mean_se_up_nexp = 8.4)
}

# group sizes of the rows (each a row of every call): the design read with its own df, small
# groups, a control group of two (Glass), one group and the total, the total alone, three
# covariates; and a row with a risk ratio and no odds ratio beside the rows that give both, so that
# a route reading the OR on some rows and the RR on others (es_from_logreg_t()) assembles its output
# from two frames (fC-05 of the verification of 2026-11-22: that assembly lost the quantiles)
.cc_sizes <- list(
  base = list(),
  small = list(n_exp = 3, n_nexp = 4, n_sample = 7),
  ctrl2 = list(n_nexp = 2, n_sample = 42),
  one_arm = list(n_nexp = NA, n_sample = 70),
  total_only = list(n_exp = NA, n_nexp = NA, n_sample = 12),
  covs = list(n_cov_ancova = 3, n_covariates = 3),
  rr_only = list(or = NA, logor = NA, logor_se = NA, or_ci_lo = NA, or_ci_up = NA, or_pval = NA)
)

# every value of the method options that set an interval
.cc_options <- list(
  smd_denom = c("pooled", "glass", "glass_robust"),
  smd_var = c("borenstein", "hedges_olkin"),
  pre_post_to_smd = c("bonett", "morris_drm", "morris_dz", "morris_dav"),
  pool_sd = c(FALSE, TRUE),
  smd_to_cor = c("viechtbauer", "lipsey_cooper"))

test_that("sweep: each recorded interval quantile gives back the width of its interval (I-A6)", {
  ns <- asNamespace("metaConvert")
  V <- .cc_vals()
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
  routes <- setdiff(routes, c("es_from_user_crude", "es_from_user_adj"))
  q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) NULL)
  defects <- character(0); n_checked <- 0L; n_routes <- 0L
  for (fn in routes) {
    f <- get(fn, envir = ns)
    fm <- names(formals(f))
    a <- V[intersect(names(V), fm)]
    if (!length(a)) next
    # one row per size variant, each variant applied to the formals the route has
    rows <- lapply(.cc_sizes, function(s) { b <- a; s <- s[intersect(names(s), fm)]; b[names(s)] <- s; b })
    args <- lapply(names(a), function(nm) vapply(rows, function(r) {
      v <- r[[nm]]; if (is.null(v)) NA else v }, if (is.character(a[[nm]])) "" else numeric(1)))
    names(args) <- names(a)
    calls <- list(base = list())
    for (op in intersect(names(.cc_options), fm)) {
      for (v in .cc_options[[op]]) calls[[paste0(op, "=", v)]] <- stats::setNames(list(v), op)
    }
    used <- FALSE
    for (cl in names(calls)) {
      out <- q(do.call(f, c(args, calls[[cl]])))
      if (!is.data.frame(out)) next
      cc <- attr(out, "ci_crit")
      for (col in c("d", "g", "md", "mdw")) {
        lo <- out[[paste0(col, "_ci_lo")]]; up <- out[[paste0(col, "_ci_up")]]
        se <- out[[paste0(col, "_se")]]
        if (is.null(lo) || is.null(up) || is.null(se)) next
        lo <- as.numeric(lo); up <- as.numeric(up); se <- as.numeric(se)
        crit <- if (is.list(cc) && length(cc[[col]]) == nrow(out)) as.numeric(cc[[col]]) else
          rep(NA_real_, nrow(out))
        built <- is.finite(lo) & is.finite(up) & is.finite(se) & se > 0
        for (i in which(built)) {
          used <- TRUE
          lab <- sprintf("%s [%s] %s row %s", fn, cl, col, names(.cc_sizes)[i])
          if (!is.finite(crit[i])) {
            defects <- c(defects, paste(lab, ": interval with no recorded quantile"))
            next
          }
          n_checked <- n_checked + 1L
          w <- up[i] - lo[i]
          if (abs(w - 2 * crit[i] * se[i]) > 1e-8 * max(1, abs(w))) {
            defects <- c(defects, sprintf("%s: width %.6f, 2 x %.6f x %.6f = %.6f", lab, w, crit[i],
                                          se[i], 2 * crit[i] * se[i]))
          }
        }
      }
    }
    if (used) n_routes <- n_routes + 1L
  }
  expect_gt(n_routes, 60L)
  expect_gt(n_checked, 3000L)
  expect_identical(defects, character(0), info = paste(head(defects, 15), collapse = "\n"))
})
