# Audit of the diff 8b318e1..079b3b0 (2026-11-07), corrector F1 (orchestration): pool_arms(),
# .check_data(), convert_df(), data_extraction_sheet(), .size_or_na(). Every block FAILs or
# ERRORs on 079b3b0 and PASSes on the corrected tree (fix/run_test_tree.R pre|new).
skip_on_cran()

.f1_quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.f1_summ <- function(d, measure = "md", ...) {
  .f1_quiet(summary(convert_df(d, measure = measure, verbose = FALSE, ...)))
}
.f1_warnings <- function(expr) {
  w <- character(0)
  r <- withCallingHandlers(expr, warning = function(cnd) {
    w <<- c(w, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = r, warnings = w)
}
# Luo et al. (2018), mean from the median and the quartiles: w = 0.7 + 0.39 / n
.f1_luo <- function(q1, m, q3, n) {
  w <- 0.7 + 0.39 / n
  w * (q1 + q3) / 2 + (1 - w) * m
}

test_that("mA-07: a blank reverse_med leaves the reverse_means the user entered on the arms converted from quantiles", {
  # case 1: the shared control arm given by its quartiles, the two arms by mean and SD,
  # reverse_means = TRUE entered on both rows, reverse_med blank
  d <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                  mean_exp = c(12, 14), mean_sd_exp = c(2, 3),
                  q1_nexp = 7, med_nexp = 9, q3_nexp = 11,
                  reverse_means = TRUE, reverse_med = NA)
  mc <- .f1_luo(7, 9, 11, 30)
  expect_equal(mc, 9)   # symmetric quartiles: the Luo mean is the median
  sp <- .f1_quiet(pool_arms(d, "study_id", "pool_side", method = "split"))
  expect_true(all(sp$reverse_means %in% TRUE))
  expect_equal(.f1_summ(sp)$es_crude, -(c(12, 14) - mc), tolerance = 1e-8)
  expect_equal(.f1_summ(sp)$es_crude, c(-3, -5), tolerance = 1e-8)
  po <- .f1_quiet(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_equal(.f1_summ(po)$es_crude, -((20 * 12 + 25 * 14) / 45 - mc), tolerance = 1e-8)
  # no column at all for reverse_med: the same
  d$reverse_med <- NULL
  sp0 <- .f1_quiet(pool_arms(d, "study_id", "pool_side", method = "split"))
  expect_equal(.f1_summ(sp0)$es_crude, c(-3, -5), tolerance = 1e-8)
  # case 2: one arm by mean and SD, the other by its quartiles; the two comparisons of one
  # trial keep one direction
  d2 <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                   mean_exp = c(12, NA), mean_sd_exp = c(2, NA), q1_exp = c(NA, 10),
                   med_exp = c(NA, 12), q3_exp = c(NA, 14), mean_nexp = 9, mean_sd_nexp = 2.5,
                   reverse_means = TRUE)
  m2 <- .f1_luo(10, 12, 14, 25)
  ww <- .f1_warnings(pool_arms(d2, "study_id", "pool_side", method = "split"))
  expect_false(any(grepl("disagree", ww$warnings)))
  expect_equal(.f1_summ(ww$value)$es_crude, -(c(12, m2) - 9), tolerance = 1e-8)
  expect_equal(.f1_summ(ww$value)$es_crude, c(-3, -3), tolerance = 1e-8)
  wp <- .f1_warnings(pool_arms(d2, "study_id", "pool_side", method = "pool"))
  expect_false(any(grepl("direction", wp$warnings)))
  expect_equal(.f1_summ(wp$value)$es_crude, -((20 * 12 + 25 * m2) / 45 - 9), tolerance = 1e-8)
  # a reverse_med the user entered keeps the rule of nA-21: it is carried over, and a
  # reverse_means entered with another value is named
  d3 <- d2; d3$reverse_med <- c(NA, FALSE)
  w3 <- .f1_warnings(pool_arms(d3, "study_id", "pool_side", method = "split"))
  expect_true(any(grepl("'reverse_med' and 'reverse_means' disagree on row\\(s\\) 2 ", w3$warnings)))
  expect_equal(.f1_summ(w3$value)$es_crude, c(-3, 12 - 9), tolerance = 1e-8)
})

test_that("mA-02: the direction warning of the pooling names reverse_med when the user entered the disagreement there", {
  d <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                  q1_exp = c(8, 10), med_exp = c(10, 12), q3_exp = c(12, 14),
                  q1_nexp = 7, med_nexp = 9, q3_nexp = 11, reverse_med = c(TRUE, FALSE))
  w <- .f1_warnings(pool_arms(d, "study_id", "pool_side"))
  dw <- grep("same direction", w$warnings, value = TRUE)
  expect_length(dw, 1L)
  expect_match(dw, "'reverse_med' (row 1 = TRUE, row 2 = FALSE, read as 'reverse_means' on the arms converted from quantiles) for mean_exp, mean_sd_exp", fixed = TRUE)
  expect_false(grepl("'reverse_means' (row", dw, fixed = TRUE))
  expect_true(is.na(w$value$mean_exp))
  # one arm read through reverse_means, the other converted from quantiles with reverse_med
  dm <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(20, 25), n_nexp = 30,
                   mean_exp = c(12, NA), mean_sd_exp = c(2, NA), q1_exp = c(NA, 10),
                   med_exp = c(NA, 12), q3_exp = c(NA, 14), mean_nexp = 9, mean_sd_nexp = 2.5,
                   reverse_means = c(TRUE, NA), reverse_med = c(NA, FALSE))
  wm <- .f1_warnings(pool_arms(dm, "study_id", "pool_side"))
  dwm <- grep("same direction", wm$warnings, value = TRUE)
  expect_match(dwm, "'reverse_means' (row 1 = TRUE) and 'reverse_med' (row 2 = FALSE, read as 'reverse_means' on the arm converted from quantiles)", fixed = TRUE)
})

test_that("mA-01: pool_arms() builds no margin from a negative cell and does not divide a negative shared count", {
  # the rule of .check_data(): a margin from two cells that are not negative (0 is a cell)
  expect_equal(.margin_from_cells(c(13, 0, -1, 5, NA), c(-5, 0, 3, 7, 2)), c(NA, 0, NA, 12, NA))
  d <- data.frame(study_id = "a", pool_side = "exp", n_exp = c(20, 25), n_nexp = 50,
                  n_cases_exp = c(5, 8), n_controls_exp = c(15, 17),
                  n_cases_nexp = -5, n_controls_nexp = 55, or = c(0.5, 0.6),
                  n_cases = NA_real_, n_controls = NA_real_)
  w <- .f1_warnings(pool_arms(d, "study_id", "pool_side", method = "split"))
  sp <- w$value
  expect_true(any(grepl("'n_cases_nexp' = -5 cannot be a count", w$warnings, fixed = TRUE)))
  expect_true(all(is.na(sp$n_cases_nexp)))
  expect_true(all(is.na(sp$n_cases)))
  # the non-events of the shared arm are divided on their own (55 into 28 / 27), not derived
  # as n - events from the negative count (25 - (-2) = 27, 25 - (-3) = 28)
  expect_equal(sp$n_controls_nexp, c(28, 27))
  # no estimate: the odds ratios have no SE and no table (they had SE 1.30 / 0.96)
  expect_true(all(is.na(.f1_summ(sp, "or")$es_crude)))
  po <- .f1_quiet(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_true(is.na(po$n_cases))     # 13 + (-5) = 8 before
  expect_equal(po$n_controls, 32 + 55)
})

test_that("mA-05: .check_data() derives no total from the margins of a table with an empty or invalid group", {
  emp <- data.frame(study_id = "e", n_cases_exp = 0, n_controls_exp = 0, n_cases_nexp = 0,
                    n_controls_nexp = 50, chisq = 2.5)
  ce <- .f1_quiet(.check_data(emp))
  expect_true(is.na(ce$n_sample))
  # re-pinned by the audit of 2026-11-07b (kC-01): no margin is drawn from the cells of a
  # table with an arm of two zero cells, since the OR and RR routes rebuilt the total from them
  # (the margins were 0 and 50)
  expect_true(is.na(ce$n_cases)); expect_true(is.na(ce$n_controls))
  # no estimate, as the row's own message says (it was r = sqrt(2.5 / 50) = 0.2236)
  expect_true(is.na(.f1_summ(emp, "r")$es_crude))
  expect_true(is.na(.f1_summ(emp, "prop")$es_crude))
  # re-pinned by the audit of 2026-11-07b (QD = B, kC-02): two margins the user entered give
  # their total, 5 + 45, beside an arm size entered as 0 (it was NA)
  e2 <- data.frame(study_id = "e", n_exp = 0, n_cases = 5, n_controls = 45, chisq = 2.5)
  expect_equal(.f1_quiet(.check_data(e2))$n_sample, 5 + 45)
  e3 <- emp; e3$n_exp <- 0; e3$n_nexp <- 50
  expect_true(is.na(.f1_summ(e3, "r")$es_crude))
  # margins alone, with no group known empty, still give the total
  e4 <- data.frame(study_id = "e", n_cases = 5, n_controls = 45)
  expect_equal(.f1_quiet(.check_data(e4))$n_sample, 50)
  e5 <- data.frame(study_id = "e", n_cases_exp = 0, n_controls_exp = 45, n_cases_nexp = 0,
                   n_controls_nexp = 40)
  expect_equal(.f1_quiet(.check_data(e5))$n_sample, 85)
})

test_that("mA-06: an unreadable yates_chisq cell is computed as the warning says", {
  # chisq = 4.1, N = 40, margins 20 / 20: the uncorrected table is 13 / 7 (logOR
  # 2 log(13 / 7)), the Yates-corrected one 14 / 6 (2 log(14 / 6))
  d <- data.frame(study_id = c("a", "b", "c"), chisq = 4.1, n_sample = 40, n_cases = 20,
                  n_exp = 20, yates_chisq = c("oui", "FALSE", "TRUE"), stringsAsFactors = FALSE)
  for (yv in c(TRUE, FALSE)) {
    w <- .f1_warnings(convert_df(d, measure = "or", yates_chisq = yv, verbose = FALSE))
    msg <- grep("yates_chisq", w$warnings, value = TRUE)
    expect_length(msg, 1L)
    expect_false(grepl("treated as FALSE", msg))
    expect_match(msg, paste0("take the 'yates_chisq' argument of convert_df() (", yv, ")"), fixed = TRUE)
    lo <- log(.f1_quiet(summary(w$value))$es_crude)
    expect_equal(lo[2:3], c(2 * log(13 / 7), 2 * log(14 / 6)), tolerance = 1e-8)
    expect_equal(lo[1], if (yv) 2 * log(14 / 6) else 2 * log(13 / 7), tolerance = 1e-8)
  }
})

test_that("mB-02: a group size given as text or as a factor to an exported route is an error naming the argument", {
  expect_error(es_from_cohen_d(cohen_d = c(.5, .3), n_exp = c("40", "50"), n_nexp = c("60", "70")),
               "es_from_cohen_d(): the 'n_exp' argument must be numeric, and it was given as text ('40', '50').",
               fixed = TRUE)
  expect_error(es_from_pearson_r(pearson_r = .3, n_sample = factor(100)),
               "the 'n_sample' argument must be numeric, and it was given as a factor ('100')", fixed = TRUE)
  # a number, and a missing size, go on as before
  expect_equal(es_from_cohen_d(cohen_d = .5, n_exp = 40, n_nexp = 60)$d_se,
               sqrt(1 / 40 + 1 / 60 + .5^2 / 200), tolerance = 1e-10)
  expect_true(is.na(es_from_cohen_d(cohen_d = .5, n_exp = NA, n_nexp = 60)$d_se))
  # every exported route that takes a group size, found by its formals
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
    ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2, ancova_md_pval = .002,
    ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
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
    mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001, mean_change_pval_nexp = .3,
    paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002, paired_t_pval_nexp = .28,
    paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002, paired_f_pval_nexp = .28,
    paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15, paired_d_type = "change_score",
    med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
    med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
    plot_mean_exp = 10, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13, plot_mean_nexp = 8,
    plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
    plot_ancova_mean_exp = 10, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
    plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
    user_es_crude = .5, user_se_crude = .2, user_es_measure_crude = "d", user_es_original_measure_crude = "d",
    user_es_adj = .5, user_se_adj = .2, user_es_measure_adj = "d", user_es_original_measure_adj = "d"
  )
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports("metaConvert"), value = TRUE))
  n_cases <- 0L
  n_routes <- 0L
  for (fn in routes) {
    fm <- names(formals(getExportedValue("metaConvert", fn)))
    if (!any(c("n_exp", "n_nexp") %in% fm)) next
    n_routes <- n_routes + 1L
    a <- V[intersect(names(V), fm)]
    for (s in intersect(c("n_exp", "n_nexp", "n_sample"), fm)) {
      for (kind in c("text", "factor")) {
        a2 <- a
        a2[[s]] <- if (kind == "text") as.character(a[[s]]) else factor(a[[s]])
        msg <- tryCatch({
          suppressWarnings(suppressMessages(do.call(fn, a2)))
          "no error"
        }, error = function(e) conditionMessage(e))
        n_cases <- n_cases + 1L
        expect_true(grepl(paste0("the '", s, "' argument must be numeric"), msg, fixed = TRUE),
                    label = paste0(fn, " [", s, " as ", kind, "]: ", substr(msg, 1, 80)))
      }
    }
  }
  expect_gte(n_routes, 85L)
  expect_gte(n_cases, 350L)
})

test_that("mM-01: convert_df() folds the case and the surrounding spaces of every option, measure and table_2x2_to_cor included", {
  d <- data.frame(study_id = c("a", "b"), n_exp = c(20, 30), n_nexp = c(22, 28),
                  mean_exp = c(10, 11), mean_sd_exp = c(2, 3), mean_nexp = c(9, 9),
                  mean_sd_nexp = c(2, 2.5),
                  n_cases_exp = c(8, 12), n_cases_nexp = c(5, 6), n_controls_exp = c(12, 18),
                  n_controls_nexp = c(17, 22))
  run <- function(...) {
    tryCatch(as.data.frame(.f1_summ(d, ...)), error = function(e) paste("ERROR:", conditionMessage(e)))
  }
  # measure: every value convert_df() accepts, written in upper case with spaces around
  ms <- eval(formals(convert_df)$measure)
  for (m in ms) {
    ref <- run(measure = m)
    expect_identical(run(measure = paste0("  ", toupper(m), " ")), ref, label = paste0("measure '", m, "'"))
  }
  # every other option with a character default, found by the formals (the free-text
  # hierarchy excepted); r is the measure under which table_2x2_to_cor is read
  fm <- formals(convert_df)
  opts <- setdiff(names(fm)[vapply(fm, function(v) is.character(v) || is.call(v), logical(1))],
                  c("measure", "hierarchy", "x"))
  n_checked <- 0L
  for (o in opts) {
    v <- eval(fm[[o]])[1]
    if (!is.character(v)) next
    a_ref <- list(measure = "r"); a_ref[[o]] <- v
    a_var <- list(measure = "r"); a_var[[o]] <- paste0(" ", toupper(v), "  ")
    ref <- do.call(run, a_ref)
    expect_false(is.character(ref), label = paste0(o, " = '", v, "' runs"))
    expect_identical(do.call(run, a_var), ref, label = paste0(o, " = ' ", toupper(v), "  '"))
    n_checked <- n_checked + 1L
  }
  expect_true("table_2x2_to_cor" %in% opts)
  expect_gte(n_checked, 20L)
  # an unknown value is still an error naming the argument and the value as typed
  expect_error(convert_df(d, measure = "r", table_2x2_to_cor = "Banana", verbose = FALSE),
               "'Banana' not in tolerated values for the 'table_2x2_to_cor' argument", fixed = TRUE)
})

test_that("mA-04: the sheets say when the possible range of the score feeds the floor-effect check", {
  for (m in c("alpha", "omega")) {
    sh <- data_extraction_sheet(measure = m, verbose = FALSE)
    txt <- sh[1, "score_min_possible"]
    expect_match(txt, "'sum', blank or not reported", fixed = TRUE, info = m)
    expect_match(txt, "Under 'item_mean' without item_min and item_max it is read as the range of one item when scale_mean lies inside it", fixed = TRUE, info = m)
  }
  sh <- data_extraction_sheet(measure = "sem", verbose = FALSE)
  expect_match(sh[1, "score_min_possible"], "'sum', blank or not reported", fixed = TRUE)
})
