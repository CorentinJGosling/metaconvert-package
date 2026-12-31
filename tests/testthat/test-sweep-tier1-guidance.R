# Sweep: a value the input checks set to missing must leave, on a row that then has no
# estimate, a guidance that says why and asks for no column already filled (audit
# 2026-11-07b, kM-07, from its sweep of the guidance after the Tier-1 cleaning). For each
# single-value rule of the input checks (a column and an impossible value: negative, zero,
# outside its range, a p-value of 0 or above 1, a correlation of 1, an infinite value) and
# for each exported route that takes that column (found by its formals), a pair of rows
# carries that route's inputs (the value table below): one with the ordinary value, one with
# the impossible one. The pair is read under the first measure where the ordinary row has an
# estimate and the impossible one has none. The guidance of the impossible row must name the
# column or say that a value was set to missing, must not be "No partial input data found",
# must not ask for a column the row fills, and must not say a column was entered that the row
# does not fill.
skip_on_cran()

.sw_vals <- function() {
  V <- list(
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
    cov_outcome_r = .3, n_cov_ancova = 1, n_covariates = 1,
    ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2,
    ancova_md_pval = .002, ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
    ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
    ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
    ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
    linreg_b = 2, linreg_b_se = .6, linreg_b_ci_lo = .8, linreg_b_ci_up = 3.2, linreg_b_pval = .002, linreg_t = 3,
    logreg_t = 2.5, beta_std = .25, beta_unstd = 2, sd_dv = 4, sd_iv = 1.5, unit_increase_iv = 1,
    or = 2, logor_se = .3, or_ci_lo = 1.11, or_ci_up = 3.6, or_pval = .02,
    rr = 1.5, logrr_se = .2, rr_ci_lo = 1.01, rr_ci_up = 2.22, rr_pval = .04,
    rd = .15, rd_se = .05, rd_ci_lo = .05, rd_ci_up = .25, rd_pval = .003, baseline_risk = .3,
    n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45, n_cases = 31, n_controls = 69,
    prop_cases_exp = .4, prop_cases_nexp = .25, chisq = 3.2, chisq_pval = .07, phi = .18,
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
    plot_mean_exp = 10, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13, plot_mean_nexp = 8,
    plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
    plot_ancova_mean_exp = 10, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
    plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
    prop = .3, time_exp = 100, time_nexp = 120, baseline_rate = .1,
    cronbach_alpha = .85, n_items = 10, icc = .8, n_measurements = 2, omega = .85, omega_se = .02,
    sem = 3, sem_se = .3, sdc = 8, sdc_level = 95, sd_diff = 4, scale_sd = 10, small_margin_prop = .3,
    cronbach_alpha_se = .02, icc_se = .03, logirr_se = .2)
  V
}

test_that("sweep: a value set to missing by the input checks leaves a guidance that says why", {
  V <- .sw_vals()
  ns <- asNamespace("metaConvert")
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
  routes <- setdiff(routes, c("es_from_user_crude", "es_from_user_adj"))
  fm_of <- lapply(routes, function(f) names(formals(get(f, envir = ns))))
  names(fm_of) <- routes
  all_fm <- unique(unlist(fm_of))
  # the rule table: (column, impossible value)
  specs <- list()
  add <- function(col, bad, rule) specs[[length(specs) + 1]] <<- list(col = col, bad = bad, rule = rule)
  # the columns that cannot be negative (.positive_columns() and the counts), and those that
  # cannot be zero either
  pos <- c("n_cases", "n_controls", "n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp",
           "mean_sd_exp", "mean_sd_nexp", "mean_sd_pooled", "mean_pre_sd_exp", "mean_pre_sd_nexp",
           "mean_change_sd_exp", "mean_change_sd_nexp", "ancova_mean_sd_exp", "ancova_mean_sd_nexp",
           "ancova_mean_sd_pooled", "md_sd", "ancova_md_sd", "sd_dv", "sd_iv", "mean_se_exp", "mean_se_nexp",
           "mean_pre_se_exp", "mean_pre_se_nexp", "mean_change_se_exp", "mean_change_se_nexp",
           "ancova_mean_se_exp", "ancova_mean_se_nexp", "md_se", "ancova_md_se", "logor_se", "logrr_se",
           "logirr_se", "rd_se", "omega_se", "icc_se", "cronbach_alpha_se", "linreg_b_se", "n_items",
           "n_measurements", "anova_f", "chisq", "etasq", "etasq_adj", "time_exp", "time_nexp",
           "baseline_rate", "ancova_f", "paired_f_exp", "paired_f_nexp", "n_covariates", "n_cov_ancova",
           "sem", "sem_se", "sdc", "sd_diff", "scale_sd", "n_exp", "n_nexp", "n_sample")
  for (cl in pos) add(cl, -abs(if (is.null(V[[cl]])) 2 else V[[cl]]) - 1, "negative")
  for (cl in unique(c(grep("_sd|_se$|_se_", pos, value = TRUE), "sem", "sdc", "sd_diff", "scale_sd",
                      "time_exp", "time_nexp", "n_exp", "n_nexp", "n_sample"))) add(cl, 0, "zero")
  bnd <- list(cronbach_alpha = 1.2, omega = c(1.2, -0.1), icc = c(1.2, -1.2), prop = 1.2, prop_cases_exp = 1.2,
              prop_cases_nexp = 1.2, r_pre_post_exp = 1.2, r_pre_post_nexp = 1.2, small_margin_prop = c(0.6, 0),
              pearson_r = 1.2, spearman_r = 1.2, phi = 1.2, baseline_risk = 1.2, cov_outcome_r = 1.2,
              pt_bis_r = 1.2, or = -0.5, or_ci_lo = -0.5, or_ci_up = -0.5, rr = -0.5, rr_ci_lo = -0.5,
              rr_ci_up = -0.5, rd = 1.5, unit_increase_iv = 0, icc_ci_lo = -1.5, icc_ci_up = 1.5,
              cronbach_alpha_ci_lo = 1.2, cronbach_alpha_ci_up = 1.3, omega_ci_lo = -0.2, omega_ci_up = 1.3)
  for (cl in names(bnd)) for (b in bnd[[cl]]) add(cl, b, "out of range")
  pv <- grep("pval", all_fm, value = TRUE)
  for (cl in pv[!grepl("^reverse", pv)]) { add(cl, 1.2, "p > 1"); add(cl, 0, "p = 0") }
  for (cl in c("pearson_r", "spearman_r", "pt_bis_r", "r_pre_post_exp", "r_pre_post_nexp")) add(cl, 1, "r = 1")
  add("fisher_z", 25, "r = 1"); add("etasq", 1, "etasq = 1"); add("etasq_adj", 1, "etasq = 1")
  add("cov_outcome_r", 1, "R = 1"); add("beta_std", 1.2, "beta_std > 1")
  for (cl in c("mean_exp", "md", "or", "pearson_r", "student_t", "cohen_d", "rd", "logor_se", "cronbach_alpha"))
    add(cl, Inf, "Inf")
  # the pairs: the routes taking the column, with the inputs of the value table they take. A
  # column most routes read (a group size: 70 routes) keeps five of them, spread over the
  # alphabetical list, so that the sweep runs in under a minute; every rule keeps its routes
  # otherwise.
  pairs <- list()
  for (sp in specs) for (fn in {
    takers <- routes[vapply(fm_of, function(fm) sp$col %in% fm, logical(1))]
    if (length(takers) > 5) takers[unique(round(seq(1, length(takers), length.out = 5)))] else takers
  }) {
    fm <- fm_of[[fn]]
    if (!sp$col %in% fm) next
    a <- V[intersect(names(V), fm)]
    if (!length(a)) next
    bad <- a; bad[[sp$col]] <- sp$bad
    pairs[[length(pairs) + 1]] <- list(fn = fn, col = sp$col, bad = sp$bad, rule = sp$rule, good = a, badrow = bad)
  }
  cols <- unique(unlist(lapply(pairs, function(p) names(p$good))))
  mk <- function(lst, id) {
    lst[setdiff(cols, names(lst))] <- NA
    d <- as.data.frame(lst[cols], stringsAsFactors = FALSE)
    d$study_id <- id
    d
  }
  # the measures under which a pair is read: those of the sweep of the audit (16) where one at
  # least was; md, rr, nnt, irr, r, mdw and logvr read none (every route reaching them is read
  # under an earlier one, or loses no estimate)
  measures <- c("d", "or", "rd", "dw", "prop", "alpha", "omega", "icc", "sem")
  done <- rep(FALSE, length(pairs)); defects <- character(0); n_read <- 0L
  for (m in measures) {
    todo <- which(!done)
    if (!length(todo)) break
    df <- do.call(rbind, c(lapply(todo, function(i) mk(pairs[[i]]$good, paste0("g", i))),
                           lapply(todo, function(i) mk(pairs[[i]]$badrow, paste0("b", i)))))
    res <- suppressWarnings(suppressMessages(convert_df(df, measure = m, verbose = FALSE,
                                                        flag_options = list(enable_cross_row = FALSE))))
    s <- suppressWarnings(suppressMessages(summary(res, flags = FALSE)))
    for (i in todo) {
      gi <- which(s$study_id == paste0("g", i)); bi <- which(s$study_id == paste0("b", i))
      eg <- c(s$es_crude[gi], s$es_adjusted[gi]); eb <- c(s$es_crude[bi], s$es_adjusted[bi])
      sc <- which(!is.na(eg) & is.na(eb))
      if (!length(sc)) next
      done[i] <- TRUE; n_read <- n_read + 1L
      p <- pairs[[i]]
      g <- as.character(s[[paste0("es_guidance_", c("crude", "adjusted")[sc[1]])]][bi])
      asked <- regmatches(g, gregexpr("add '([^']+)'|\\+ '([^']+)'", g))[[1]]
      asked <- gsub("^add '|^\\+ '|'$", "", asked)
      asked_filled <- intersect(asked, setdiff(names(p$badrow), p$col))
      says_why <- grepl(p$col, g, fixed = TRUE) || grepl("set to missing", g, fixed = TRUE)
      generic <- grepl("No partial input data found", g, fixed = TRUE)
      # a value the guidance says was entered is one the row fills (audit 2026-11-15, jA-03: a
      # type quoted by a message was said to be an entered column)
      said_entered <- gsub("^.*'([^']+)'$", "\\1",
                           regmatches(g, gregexpr("(entered in|Entered, but set to missing[^:]*:) '[^']+'", g))[[1]])
      not_filled <- setdiff(said_entered, names(p$badrow))
      if (!says_why || generic || length(asked_filled) || length(not_filled)) {
        defects <- c(defects, sprintf("%s %s %s = %s (%s): %s", m, p$fn, p$col, format(p$bad), p$rule,
                                      substr(g, 1, 160)))
      }
    }
  }
  expect_gt(n_read, 150L)
  expect_identical(defects, character(0), info = paste(head(defects, 8), collapse = "\n"))
})
