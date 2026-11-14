# Audit of the diff 079b3b0..0e78fae (2026-11-07b), corrector F4: Tier 2, summary() and the
# guidance. Every block fails on the tree of 0e78fae and passes on the corrected one
# (audit/2026-11-07b-diff-audit/fix/run_test_tree.R pre|new). Expected values come from the
# native column with the same inputs, from a hand computation, or from the row once the
# guidance is followed.
skip_on_cran()

.f4_run <- function(df, measure, ...) {
  r <- suppressWarnings(suppressMessages(convert_df(df, measure = measure, verbose = FALSE, ...)))
  suppressWarnings(suppressMessages(summary(r, guidance = TRUE)))
}
.f4_guid <- function(df, measure, ..., col = "es_guidance_crude") .f4_run(df, measure, ...)[[col]][1]

test_that("kD-02: D2 normalises every adjusted odds ratio by sqrt(N) when fewer than four have a table", {
  ce <- c(40, 45, 38, 50, 42, 47, 36, 44); cn <- c(30, 33, 28, 38, 31, 35, 27, 32)
  fac <- c(1.05, 1.1, 1.15, 1.0, 1.2, 1.08, 1.12, 1 / 3)
  se22 <- sqrt(1 / ce + 1 / (100 - ce) + 1 / cn + 1 / (100 - cn))
  or22 <- (ce * (100 - cn)) / ((100 - ce) * cn)
  sea <- se22 * fac
  mk <- function(n_tab) {
    tab <- seq_len(8) <= n_tab
    data.frame(study_id = paste0("S", 1:8), n_exp = 100, n_nexp = 100,
               n_cases_exp = ifelse(tab, ce, NA), n_controls_exp = ifelse(tab, 100 - ce, NA),
               n_cases_nexp = ifelse(tab, cn, NA), n_controls_nexp = ifelse(tab, 100 - cn, NA),
               user_es_adj = round(or22, 3), user_ci_lo_adj = round(exp(log(or22) - 1.96 * sea), 3),
               user_ci_up_adj = round(exp(log(or22) + 1.96 * sea), 3),
               user_es_original_measure_adj = "or")
  }
  # by hand: the SE of each row read from its printed interval, times sqrt(N) / 4, and the
  # IQR rule of D2 (3 x IQR from the median, and 3 times the median at least)
  d0 <- mk(0)
  se_hat <- (log(d0$user_ci_up_adj) - log(d0$user_ci_lo_adj)) / (2 * qnorm(0.975))
  nrm <- se_hat * sqrt(200) / 4
  out <- abs(nrm - median(nrm)) > 3 * IQR(nrm) & (nrm / median(nrm) <= 1 / 3 | nrm / median(nrm) >= 3)
  expect_identical(which(out), 8L)
  for (n_tab in c(0, 2, 3)) {
    s <- .f4_run(mk(n_tab), "or")
    expect_identical(which(grepl("SE outlier", s$flags_adjusted)), 8L, info = paste("wide", n_tab))
    l <- .f4_run(mk(n_tab), "or", format_adjusted = "long")
    hit <- l$row_id[grepl("SE outlier", l$flags) & l$adjusted_input %in% TRUE]
    expect_identical(as.integer(hit), 8L, info = paste("long", n_tab))
  }
  # from four rows with a table the tables are used, and the rows without one leave the check
  s4 <- .f4_run(mk(4), "or")
  expect_false(any(grepl("SE outlier", s4$flags_adjusted)))
})

test_that("kD-03: a value with an empty label is not asked for its label where the route reads it", {
  cases <- list(
    list(df = data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "", n_sample = 3), m = "r"),
    list(df = data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "", n_sample = 2), m = "z"),
    list(df = data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "", n_exp = 1, n_nexp = 1), m = "g"),
    list(df = data.frame(study_id = "a", user_es_crude = 0.4, user_es_original_measure_crude = ""), m = "d"))
  for (k in seq_along(cases)) {
    g <- .f4_guid(cases[[k]]$df, cases[[k]]$m)
    expect_false(grepl("user_es_original_measure_crude'", g, fixed = TRUE), info = paste(k, g))
    expect_false(grepl("No partial input data found", g, fixed = TRUE), info = paste(k, g))
  }
  g15 <- .f4_guid(data.frame(study_id = "a", user_es_crude = 1.5, user_es_original_measure_crude = "",
                             n_sample = 50), "r", correct_inputs = FALSE)
  expect_match(g15, "(1.5, with no type entered, read as 'r'", fixed = TRUE)
  expect_match(g15, "outside the range of a correlation", fixed = TRUE)
  # the small-sample rows are told why, and the standard error that would give the estimate
  g3 <- .f4_guid(cases[[1]]$df, "r")
  expect_match(g3, "'n_sample' = 3 is too small", fixed = TRUE)
  # following that advice gives the estimate: the entered value with its SE
  s_se <- .f4_run(transform(cases[[1]]$df, user_se_crude = 0.2), "r")
  expect_equal(s_se$es_crude[1], 0.3)
  # the label is still asked for where an empty one is not read (a natural-scale ratio)
  g_or <- .f4_guid(data.frame(study_id = "a", user_es_crude = 2, user_es_original_measure_crude = "",
                              user_se_crude = 0.2), "or")
  expect_match(g_or, "user_es_original_measure_crude", fixed = TRUE)
})

test_that("kD-04: a correlation at n_sample <= 3 is not told to add a standard error that gives nothing", {
  df <- data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "r", n_sample = 3)
  g <- .f4_guid(df, "d")
  expect_match(g, "'n_sample' = 3 is too small", fixed = TRUE)
  expect_false(grepl("user_se_crude", g, fixed = TRUE))
  # with the standard error the row has no estimate either
  expect_true(is.na(.f4_run(transform(df, user_se_crude = 0.1), "d")$es_crude[1]))
})

test_that("kD-06: the guidance prints a value outside its range as it was entered", {
  g <- .f4_guid(data.frame(study_id = "a", user_es_crude = -1.0001, user_se_crude = 0.1,
                           user_es_original_measure_crude = "r", n_sample = 50), "r", correct_inputs = FALSE)
  expect_match(g, "(-1.0001, entered as 'r')", fixed = TRUE)
  g2 <- .f4_guid(data.frame(study_id = "a", user_es_crude = 0.99999, user_se_crude = 0.1,
                            user_es_original_measure_crude = "nnt", n_sample = 50), "nnt", correct_inputs = FALSE)
  expect_match(g2, "(0.99999, entered as 'nnt')", fixed = TRUE)
})

test_that("kD-07: a value outside its range, or a correlation of 1, without a standard error is named", {
  g <- .f4_guid(data.frame(study_id = "a", user_es_crude = 1.5, user_es_original_measure_crude = "r",
                           n_sample = 50), "r", correct_inputs = FALSE)
  expect_match(g, "(1.5, entered as 'r') lies outside the range of a correlation", fixed = TRUE)
  g1 <- .f4_guid(data.frame(study_id = "a", user_es_crude = 1, user_es_original_measure_crude = "r",
                            n_sample = 50), "r", correct_inputs = FALSE)
  expect_match(g1, "is a perfect correlation", fixed = TRUE)
  gd <- .f4_guid(data.frame(study_id = "a", user_es_crude = 1.2, user_es_original_measure_crude = "r",
                            n_sample = 50), "d", correct_inputs = FALSE)
  expect_match(gd, "outside the range of a correlation", fixed = TRUE)
  expect_false(grepl("user_se_crude", gd, fixed = TRUE))
})

test_that("kD-08: a value converted to another family asks for the sample size, not a standard error", {
  base <- list(list(t = "r", m = "d", v = 0.3), list(t = "z", m = "g", v = 0.3),
               list(t = "r", m = "or", v = 0.3), list(t = "d", m = "r", v = 0.4),
               list(t = "g", m = "z", v = 0.4))
  for (b in base) {
    df <- data.frame(study_id = "a", user_es_crude = b$v, user_es_original_measure_crude = b$t)
    g <- .f4_guid(df, b$m)
    info <- paste(b$t, b$m, g)
    expect_match(g, "'n_sample'|'n_exp'", info = info)
    expect_false(grepl("user_se_crude", g, fixed = TRUE), info = info)
    # with its standard error but no size: the size is asked for, not "cannot be converted"
    g_se <- .f4_guid(transform(df, user_se_crude = 0.1), b$m)
    expect_false(grepl("cannot be converted", g_se, fixed = TRUE), info = paste(info, g_se))
    expect_match(g_se, "'n_sample'", fixed = TRUE, info = paste(info, g_se))
    # the advice followed: n_sample = 50 (r, z) or two groups of 25 (d, g) give the estimate
    added <- if (b$t %in% c("r", "z")) transform(df, n_sample = 50) else transform(df, n_exp = 25, n_nexp = 25)
    expect_true(is.finite(.f4_run(added, b$m)$es_crude[1]), info = info)
  }
  # the value with n_sample is what the pearson_r column gives with the same inputs
  s_u <- .f4_run(data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "r",
                            n_sample = 50), "d")
  s_n <- .f4_run(data.frame(study_id = "a", pearson_r = 0.3, n_sample = 50), "d")
  expect_equal(s_u$es_crude[1], s_n$es_crude[1])
  expect_equal(s_u$se_crude[1], s_n$se_crude[1])
})

test_that("kD-09: a person-time of 0 or below kept under correct_inputs = FALSE is named", {
  for (tt in c(0, -100)) {
    g <- .f4_guid(data.frame(study_id = "a", n_cases_exp = 10, n_cases_nexp = 12, time_exp = tt,
                             time_nexp = 500), "irr", correct_inputs = FALSE)
    expect_match(g, "add 'time_exp'", fixed = TRUE)
    expect_match(g, paste0("'time_exp' = ", tt, " is read as missing (a person-time must be positive)"),
                 fixed = TRUE)
  }
  # the advice followed: IRR = (10 / 400) / (12 / 500) by hand
  s <- .f4_run(data.frame(study_id = "a", n_cases_exp = 10, n_cases_nexp = 12, time_exp = 400,
                          time_nexp = 500), "irr", correct_inputs = FALSE)
  expect_equal(s$es_crude[1], (10 / 400) / (12 / 500), tolerance = 1e-6)
})

test_that("kD-10: under gw a d without SE is not asked for a standard error, nor given the E11 note", {
  df <- data.frame(study_id = "a", user_es_crude = 0.4, user_es_original_measure_crude = "d", n_exp = 20)
  for (d_i in list(df, transform(df, n_nexp = 20))) {
    s <- .f4_run(d_i, "gw")
    g <- s$es_guidance_crude[1]
    expect_false(grepl("user_se_crude", g, fixed = TRUE), info = g)
    expect_match(g, "cannot be converted to 'gw'", fixed = TRUE)
    expect_match(g, "'paired_d_exp' or 'paired_g_exp' with 'paired_d_type'", fixed = TRUE)
    expect_false(grepl("Entered effect not used", s$flags_crude[1], fixed = TRUE))
    # the standard error the guidance no longer asks for gives no gw (a d gives dw, not gw)
    expect_true(is.na(.f4_run(transform(d_i, user_se_crude = 0.15), "gw")$es_crude[1]))
  }
  # a d under dw is asked for its standard error, which gives dw = d
  g_dw <- .f4_guid(df, "dw")
  expect_match(g_dw, "only add 'user_se_crude'", fixed = TRUE)
  expect_equal(.f4_run(transform(df, user_se_crude = 0.15), "dw")$es_crude[1], 0.4)
  # an md typed under gw and a d typed under mdw cannot be converted either
  expect_match(.f4_guid(transform(df, user_es_original_measure_crude = "md"), "gw"),
               "cannot be converted to 'gw'", fixed = TRUE)
  g_mdw <- .f4_guid(df, "mdw")
  expect_match(g_mdw, "cannot be converted to 'mdw'", fixed = TRUE)
  expect_false(grepl("paired_d_exp", g_mdw, fixed = TRUE))
})

test_that("kM-03: an adjusted d without SE and without cov_outcome_r names cov_outcome_r", {
  df <- data.frame(study_id = "a", user_es_adj = 0.45, user_es_original_measure_adj = "d",
                   n_exp = 40, n_nexp = 60)
  for (m in c("d", "or")) {
    g <- .f4_guid(df, m, col = "es_guidance_adjusted")
    expect_match(g, "'cov_outcome_r'", fixed = TRUE, info = g)
    expect_false(grepl("No partial input data found", g, fixed = TRUE))
  }
  # following the advice gives what the cohen_d_adj column gives with the same inputs
  s_u <- .f4_run(transform(df, cov_outcome_r = 0.5), "d")
  s_n <- .f4_run(data.frame(study_id = "a", cohen_d_adj = 0.45, n_exp = 40, n_nexp = 60,
                            cov_outcome_r = 0.5), "d")
  expect_equal(s_u$es_adjusted[1], s_n$es_adjusted[1])
  expect_equal(s_u$se_adjusted[1], s_n$se_adjusted[1])
})

test_that("kM-04: a correlation under cor_to_smd = 'mathur' without SE is asked for the Mathur inputs only", {
  df <- data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "r",
                   n_sample = 100, cor_to_smd = "mathur")
  g <- .f4_guid(df, "d")
  expect_match(g, "'unit_increase_iv' + 'sd_iv'", fixed = TRUE)
  expect_false(grepl("user_se_crude", g, fixed = TRUE))
  # the advice followed: the pearson_r column with the same inputs (d 0.15724, SE 0.05438)
  s_u <- .f4_run(transform(df, sd_iv = 2, unit_increase_iv = 1), "d")
  s_n <- .f4_run(data.frame(study_id = "a", pearson_r = 0.3, n_sample = 100, cor_to_smd = "mathur",
                            sd_iv = 2, unit_increase_iv = 1), "d")
  expect_equal(s_u$es_crude[1], s_n$es_crude[1])
  expect_equal(s_u$es_crude[1], 0.15724, tolerance = 1e-4)
})

test_that("kM-05: under dw an adjusted value gets neither a double full stop nor the within-group pointer", {
  g <- .f4_guid(data.frame(study_id = "a", user_es_adj = 0.45, user_es_original_measure_adj = "d",
                           n_exp = 40, n_nexp = 60), "dw", col = "es_guidance_adjusted")
  expect_false(grepl("..", g, fixed = TRUE))
  expect_false(grepl("paired_d_exp", g, fixed = TRUE))
})

test_that("kM-06: a d, g, r or z without SE under a measure its type does not reach cannot be converted", {
  for (m in c("md", "rr", "nnt", "rp", "prop")) for (t in c("d", "r")) {
    df <- data.frame(study_id = "a", user_es_crude = 0.45, user_es_original_measure_crude = t,
                     n_exp = 40, n_nexp = 60)
    g <- .f4_guid(df, m)
    expect_match(g, paste0("The value entered as '", t, "' cannot be converted"), fixed = TRUE,
                 info = paste(t, m, g))
    expect_false(grepl("user_se_crude", g, fixed = TRUE), info = paste(t, m))
    # with a standard error there is no estimate either
    expect_true(is.na(.f4_run(transform(df, user_se_crude = 0.2), m)$es_crude[1]), info = paste(t, m))
  }
})

test_that("kM-07: a value the input checks set to missing is named by the guidance", {
  cases <- list(list(df = data.frame(study_id = "a", pearson_r = 1.2, n_sample = 100), m = "d", col = "pearson_r"),
                list(df = data.frame(study_id = "a", chisq = -4.2, n_exp = 40, n_nexp = 60, n_cases = 31,
                                     n_controls = 69), m = "d", col = "chisq"),
                list(df = data.frame(study_id = "a", cronbach_alpha = 1.2, n_sample = 100, n_items = 10),
                     m = "alpha", col = "cronbach_alpha"),
                list(df = data.frame(study_id = "a", sdc = -9, n_sample = 60), m = "sem", col = "sdc"))
  for (k in cases) {
    g <- .f4_guid(k$df, k$m)
    expect_match(g, paste0("'", k$col, "' was set to missing by the input checks"), fixed = TRUE, info = g)
    expect_false(grepl("No partial input data found", g, fixed = TRUE), info = g)
  }
})

test_that("kM-08: A6 gives a user interval printed in integers the pad of an integer (QK)", {
  # 5 [2, 9] with SE 1.62: the true interval 5.36 [2.18, 8.54] printed in integers
  s <- .f4_run(data.frame(study_id = "a", user_es_crude = 5, user_es_original_measure_crude = "md",
                          user_se_crude = 1.62, user_ci_lo_crude = 2, user_ci_up_crude = 9,
                          n_exp = 50, n_nexp = 50), "md")
  expect_false(grepl("CI width inconsistent", s$flags_crude[1], fixed = TRUE))
  # an odds ratio 2 [1, 4] with SE 0.30 (log width 1.386 against 1.176)
  s_or <- .f4_run(data.frame(study_id = "a", user_es_crude = 2, user_es_original_measure_crude = "or",
                             user_se_crude = 0.30, user_ci_lo_crude = 1, user_ci_up_crude = 4,
                             n_exp = 100, n_nexp = 100), "or")
  expect_false(grepl("CI width inconsistent", s_or$flags_crude[1], fixed = TRUE))
  # an SE half the true one is still caught on the integer triplet
  s_bad <- .f4_run(data.frame(study_id = "a", user_es_crude = 5, user_es_original_measure_crude = "md",
                              user_se_crude = 0.81, user_ci_lo_crude = 2, user_ci_up_crude = 9,
                              n_exp = 50, n_nexp = 50), "md")
  expect_match(s_bad$flags_crude[1], "CI width inconsistent with SE", fixed = TRUE)
  # a triplet with a decimal keeps the two-decimal floor: 6.4 against 2 x 1.96 x 1.50 = 5.88
  s_dec <- .f4_run(data.frame(study_id = "a", user_es_crude = 5.4, user_es_original_measure_crude = "md",
                              user_se_crude = 1.50, user_ci_lo_crude = 2.2, user_ci_up_crude = 8.6,
                              n_exp = 50, n_nexp = 50), "md")
  expect_match(s_dec$flags_crude[1], "CI width inconsistent with SE", fixed = TRUE)
})

test_that("kM-09: B5 allows the rounding of an NNT printed as an integer and of the baseline risk", {
  s <- .f4_run(data.frame(study_id = "a", user_es_crude = 4, user_es_original_measure_crude = "nnt",
                          user_se_crude = 0.9, baseline_risk = 0.24, n_exp = 200, n_nexp = 200), "nnt")
  expect_false(grepl("Minimum possible NNT", s$flags_crude[1], fixed = TRUE))
  # 3 is below 1 / 0.245 = 4.08 even at the end of its rounding (3.5): still impossible
  s3 <- .f4_run(data.frame(study_id = "a", user_es_crude = 3, user_es_original_measure_crude = "nnt",
                           user_se_crude = 0.9, baseline_risk = 0.24, n_exp = 200, n_nexp = 200), "nnt")
  expect_match(s3$flags_crude[1], "[INVALID] Minimum possible NNT = 4.2", fixed = TRUE)
})

test_that("kM-13: A6 expects the native interval of an adjusted value the route gave an SE (Q6)", {
  inp <- list(n_exp = 10, n_nexp = 10, cov_outcome_r = 0.5, n_cov_ancova = 12)
  s_u <- .f4_run(do.call(data.frame, c(list(study_id = "a", user_es_adj = 0.5,
                                            user_es_original_measure_adj = "d"), inp)), "d")
  s_n <- .f4_run(do.call(data.frame, c(list(study_id = "a", cohen_d_adj = 0.5), inp)), "d")
  expect_equal(s_u$se_adjusted[1], s_n$se_adjusted[1])
  expect_false(grepl("CI width inconsistent", s_n$flags_adjusted[1], fixed = TRUE))
  expect_false(grepl("CI width inconsistent", s_u$flags_adjusted[1], fixed = TRUE))
  # the same row with the study's own SE and that interval is a user entry, read as one
  s_e <- .f4_run(data.frame(study_id = "a", user_es_adj = 0.5, user_es_original_measure_adj = "d",
                            user_se_adj = s_n$se_adjusted[1], user_ci_lo_adj = s_n$es_ci_lo_adjusted[1],
                            user_ci_up_adj = s_n$es_ci_up_adjusted[1], n_exp = 10, n_nexp = 10,
                            cov_outcome_r = 0.5, n_cov_ancova = 12), "d")
  expect_match(s_e$flags_adjusted[1], "CI width inconsistent", fixed = TRUE)
})

test_that("I-2: the guidance of cohen_d, hedges_g and cohen_d_adj accepts n_sample", {
  for (col in c("cohen_d", "hedges_g")) {
    df <- data.frame(study_id = "a", x = 0.5); names(df)[2] <- col
    g <- .f4_guid(df, "d")
    expect_match(g, "only add 'n_sample'", fixed = TRUE, info = g)
    # following it gives the estimate: n_sample split into two groups of 50, the column with
    # the two groups entered
    s <- .f4_run(transform(df, n_sample = 100), "d")
    s2 <- .f4_run(transform(df, n_exp = 50, n_nexp = 50), "d")
    expect_true(is.finite(s$se_crude[1]))
    expect_equal(s$es_crude[1], s2$es_crude[1])
    expect_equal(s$se_crude[1], s2$se_crude[1])
    if (col == "cohen_d") expect_equal(s$se_crude[1], sqrt(1 / 50 + 1 / 50 + 0.25 / 200))
  }
  g_adj <- .f4_guid(data.frame(study_id = "a", cohen_d_adj = 0.5, cov_outcome_r = 0.5, n_cov_ancova = 1),
                    "d", col = "es_guidance_adjusted")
  expect_match(g_adj, "only add 'n_sample'", fixed = TRUE)
})
