# =============================================================================
# The within-group d / g reported by a study, inside convert_df() and summary().
#
# The four routes (test-paired-d-routes.R) are registered wherever the paired t ones
# are, and must be treated exactly as the paired t is: same place in the hierarchy
# (right after it), same notes on an assumed pre-post correlation, same
# standardizer-mixing and per-arm disclosures, same handling by pool_arms(). Two things
# have no paired-t counterpart and are pinned here as well:
#   * `paired_d_type` has no default. A row that carries a within-group d or g without
#     it gets no estimate from those columns, and is told so three ways: a warning, an
#     [INFO] in the flags and the guidance column;
#   * `cohen_d` / `hedges_g` are not read under dw / gw / mdw, which used to happen
#     without a word: an [INFO] now names the columns that do read a within-group value.
# No detection rule is added for these routes: the cross-method checks see them as they
# see any route.
# =============================================================================

skip_on_cran()

.J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
.sm <- function(x, measure, ..., sum_args = list()) {
  obj <- suppressWarnings(suppressMessages(convert_df(x, measure = measure, verbose = FALSE, ...)))
  utils::capture.output(
    s <- suppressMessages(as.data.frame(do.call(summary, c(list(obj), sum_args)))))
  s
}
.warnings_of <- function(expr) {
  w <- character(0)
  withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  })
  w
}
.tokens <- function(f) {
  lapply(strsplit(ifelse(is.na(f), "", as.character(f)), "; ", fixed = TRUE),
         function(z) z[nzchar(z)])
}
.pd_cols <- c("paired_d_exp", "paired_d_nexp", "reverse_paired_d",
              "paired_g_exp", "paired_g_nexp", "reverse_paired_g", "paired_d_type")

test_that("the seven columns are registered, typed and offered on the sheets", {
  x <- .check_data(data.frame(study_id = "a", n_exp = 20, paired_d_exp = "0.5",
                              paired_g_nexp = 0.2, paired_d_type = "d_z",
                              reverse_paired_d = "yes", stringsAsFactors = FALSE))
  expect_true(all(.pd_cols %in% colnames(x)))
  expect_type(x$paired_d_exp, "double"); expect_type(x$paired_g_nexp, "double")
  expect_type(x$paired_d_type, "character")
  expect_identical(x$reverse_paired_d, TRUE); expect_identical(x$reverse_paired_g, FALSE)

  # wherever the paired t columns are offered, and described
  for (m in c("d", "g", "all")) {
    sh <- data_extraction_sheet(m)
    expect_true(all(.pd_cols %in% names(sh)), info = m)
    expect_identical("paired_t_exp" %in% names(sh), TRUE, info = m)
    expect_false(anyNA(unlist(sh[1, .pd_cols])), info = m)
  }
  # Re-pinned on 2026-11-02 (FX5, audit G-11): the within-group sheets offer the columns of
  # the exposed group only, the one the within-group routes read; paired_d_nexp and
  # paired_g_nexp give no estimate under dw / gw / mdw and are no longer offered there.
  .pd_exp <- setdiff(.pd_cols, c("paired_d_nexp", "paired_g_nexp"))
  for (m in c("dw", "gw", "mdw")) {
    sh <- data_extraction_sheet(m)
    expect_true(all(.pd_exp %in% names(sh)), info = m)
    expect_false(any(c("paired_d_nexp", "paired_g_nexp") %in% names(sh)), info = m)
    expect_identical("paired_t_exp" %in% names(sh), TRUE, info = m)
    expect_false(anyNA(unlist(sh[1, .pd_exp])), info = m)
  }
  for (m in c("or", "r")) {
    expect_false(any(.pd_cols %in% names(data_extraction_sheet(m))), info = m)
    expect_true(all(.pd_cols %in% names(data_extraction_sheet(m, "natural+converted"))), info = m)
  }
  sh <- data_extraction_sheet("gw")
  expect_match(sh$paired_d_type, "'change_score'.*'raw_score'.*- character$")
  expect_match(sh$paired_d_exp, "- numeric$"); expect_match(sh$reverse_paired_g, "- logical$")

  # the routes read the pre-post correlation: their columns are in the one list that says so
  expect_true(all(c("paired_d_exp", "paired_d_nexp", "paired_g_exp", "paired_g_nexp") %in%
                    .r_consuming_columns()))
})

test_that("the routes sit right after the paired t in the two hierarchies", {
  x <- data.frame(study_id = "a", n_exp = 30, n_nexp = 32, paired_d_exp = 0.5,
                  paired_d_nexp = 0.2, paired_d_type = "raw_score", stringsAsFactors = FALSE)
  two <- suppressWarnings(convert_df(x, measure = "g", verbose = FALSE))
  one <- suppressWarnings(convert_df(x, measure = "gw", verbose = FALSE))
  # 104 methods since the adjusted means at both times, 102 since the routes of a slope, 98 since the eta squared of an interaction (2026-12-31), 97 since the ordered categories, 96 since the adjusted results with unadjusted SDs
  # (2026-12-29),
  # 93 since the d, the md and the U and p of a Mann-Whitney test of the changes (2026-12-01),
  # 86 since the four routes of a Mann-Whitney test (2026-11-29), 82 since the four routes of a
  # t or F comparing the changes of two groups (2026-11-28), 78 before
  expect_length(two, 104); expect_length(one, 11)
  ord2 <- as.character(vapply(two, function(z) z$info_used[1], ""))
  i <- match("paired_t", ord2)
  expect_identical(ord2[i + 0:5], c("paired_t", "paired_d", "paired_g", "paired_t_pval",
                                    "paired_f", "paired_f_pval"))
  ord1 <- as.character(vapply(one, function(z) z$info_used[1], ""))
  expect_identical(tail(ord1, 3), c("paired_t_single_group", "paired_d_single_group",
                                    "paired_g_single_group"))
  # neither name is taken for an adjusted route by summary()
  expect_false(any(grepl("adj|ancova", c("paired_d", "paired_g", "paired_d_single_group",
                                         "paired_g_single_group"))))
})

test_that("the hierarchy prefers the means and the paired t, and uses the d when alone", {
  x <- data.frame(
    study_id = c("means", "t", "d", "g", "both"), n_exp = 30, n_nexp = 32,
    mean_pre_exp = c(10, NA, NA, NA, NA), mean_pre_sd_exp = c(3, NA, NA, NA, NA),
    mean_exp = c(12, NA, NA, NA, NA), mean_sd_exp = c(3, NA, NA, NA, NA),
    paired_t_exp = c(NA, 3, NA, NA, NA), paired_t_nexp = c(NA, 1, NA, NA, NA),
    paired_d_exp = c(0.6, 0.5, 0.5, NA, 0.5), paired_d_nexp = c(NA, 0.2, 0.2, NA, 0.2),
    paired_g_exp = c(NA, NA, NA, 0.49, 0.49), paired_g_nexp = c(NA, NA, NA, 0.19, 0.19),
    paired_d_type = "raw_score", stringsAsFactors = FALSE)
  w <- .sm(x, "gw")
  expect_identical(w$info_used_crude,
                   c("means_sd_pre_post_single_group", "paired_t_single_group",
                     "paired_d_single_group", "paired_g_single_group", "paired_d_single_group"))
  expect_identical(w$info_measure_crude[2], "paired_t_single_group + paired_d_single_group")
  expect_identical(w$info_measure_crude[5], "paired_d_single_group + paired_g_single_group")
  expect_identical(as.numeric(w$n_estimations_crude), c(2, 2, 1, 1, 2))
  # a raw-score g on the default (raw-score) standardizer is the g that was entered
  expect_equal(w$es_crude[4], 0.49, tolerance = 1e-12)
  expect_equal(w$es_crude[3], 0.5 * .J(29), tolerance = 1e-12)

  b <- .sm(x, "g")
  expect_identical(b$info_used_crude[2:5], c("paired_t", "paired_d", "paired_g", "paired_d"))
  expect_equal(b$es_crude[4], 0.49 - 0.19, tolerance = 1e-12)

  # no mean difference from a standardized value
  m <- .sm(x, "mdw")
  expect_true(all(is.na(m$es_crude[2:5])))
  expect_false(any(grepl("paired_[dg]", m$es_guidance_crude)))
})

test_that("the real case: the published g and the pre/post means agree, without a flag", {
  # Meta-analysis 42652755: within-group g computed with the SD of the change at a
  # declared correlation. Entered as the study's g, of the change-score type, under
  # pre_post_to_smd = "morris_dz", it is returned as published, and the route of the
  # pre/post means at the declared correlation agrees with it to 0.005. Nothing is flagged.
  fx <- data.frame(
    study_id = c("Cetinarslan 2020 BCC", "Blackford 1996", "Blackford 1996", "Blackford 1996"),
    pool = c("r050", "r050", "r025", "r075"), n_exp = c(174, 44, 44, 44),
    mean_pre_exp = c(6.37, 5.3, 5.3, 5.3), mean_pre_sd_exp = c(6.28, 4.1, 4.1, 4.1),
    mean_exp = c(3.96, 1.3, 1.3, 1.3), mean_sd_exp = c(5.14, 2.1, 2.1, 2.1),
    # the published effects are baseline minus follow-up
    reverse_means_pre_post = TRUE, r_pre_post_exp = c(0.5, 0.5, 0.25, 0.75),
    paired_g_exp = c(0.41, 1.11, 0.96, 1.36), paired_d_type = "change_score",
    stringsAsFactors = FALSE)
  fo <- list(flag_group = "pool")
  s <- .sm(fx, "gw", pre_post_to_smd = "morris_dz", flag_options = fo,
           sum_args = list(digits = 10))
  expect_identical(s$info_measure_crude,
                   rep("means_sd_pre_post_single_group + paired_g_single_group", 4))
  lo <- as.numeric(s$min_es_value_crude); hi <- as.numeric(s$max_es_value_crude)
  expect_true(all(hi - lo <= 0.005))
  expect_equal(round(s$es_crude, 3), c(0.414, 1.107, 0.955, 1.364))
  expect_identical(s$flags_crude, rep("", 4))
  expect_identical(s$flags_adjusted, rep("", 4))

  r <- .sm(fx, "gw", pre_post_to_smd = "morris_dz", flag_options = fo, main_es = FALSE,
           sum_args = list(digits = 10))
  pg <- r[r$info_used == "paired_g_single_group", ]
  expect_equal(pg$es, fx$paired_g_exp, tolerance = 1e-12)
  expect_equal(round(pg$se, 3), c(0.079, 0.190, 0.180, 0.207))
  expect_identical(r$flags, rep("", 8))
})

test_that("paired_d_type is stored normalised, whatever spelling the sheet uses", {
  x <- data.frame(study_id = paste0("s", 1:5), n_exp = 40, paired_d_exp = 0.5,
                  paired_d_type = c("d_z", "SD of change", "Raw score", "baseline SD", NA),
                  stringsAsFactors = FALSE)
  obj <- suppressWarnings(convert_df(x, measure = "dw", pre_post_to_smd = "morris_dz",
                                     r_pre_post = 0.5, verbose = FALSE))
  expect_identical(attr(obj, "raw_data")$paired_d_type,
                   c("change_score", "change_score", "raw_score", "raw_score", NA))
  utils::capture.output(s <- suppressMessages(as.data.frame(summary(obj))))
  # at r = 0.5 the two metrics coincide (sqrt(2 (1 - r)) = 1)
  expect_equal(s$es_crude[1:4], rep(0.5, 4), tolerance = 1e-12)
  expect_true(is.na(s$es_crude[5]))
})

test_that("a value without its type gives no estimate, and the row is told so", {
  x <- data.frame(study_id = paste0("s", 1:4), n_exp = 40, n_nexp = 42,
                  paired_g_exp = c(0.5, 0.5, 0.5, NA), paired_g_nexp = c(0.2, 0.2, 0.2, NA),
                  paired_d_type = c(NA, "not reported", "hedges", NA), stringsAsFactors = FALSE)
  # one warning for the run, however many routes and rows
  w <- .warnings_of(convert_df(x, measure = "g", verbose = FALSE))
  expect_length(grep("'paired_d_type' is missing", w, fixed = TRUE), 1)

  for (m in c("g", "gw")) {
    s <- .sm(x, m)
    expect_true(all(is.na(s$es_crude)), info = m)
    tk <- .tokens(s$flags_crude)
    miss <- vapply(tk, function(z) sum(grepl("^\\[INFO\\] 'paired_d_type' is missing", z)), 1)
    unread <- vapply(tk, function(z)
      sum(grepl("^\\[UNUSUAL\\] Unrecognised 'paired_d_type' value 'hedges'", z)), 1)
    # a blank and a cell saying "not reported" get the note, an unreadable label its own
    # message, and no row gets both
    expect_identical(miss, c(1, 1, 0, 0), info = m)
    expect_identical(unread, c(0, 0, 1, 0), info = m)
    expect_match(s$flags_crude[1], "'change_score' \\(by the SD of the change, d_z\\) or 'raw_score'")
    expect_match(s$flags_crude[3], "gives no effect size. Use 'change_score'")
    # every token carries a severity tag: no message was cut by a "; " inside it
    expect_true(all(grepl("^\\[(INFO|UNUSUAL|INVALID|DISCORDANT)\\]", unlist(tk))), info = m)
    expect_identical(s$flags_adjusted, rep("", 4), info = m)
    expect_match(s$es_guidance_crude[1], "\\[complete input\\]: only add 'paired_d_type'")
  }
  # nothing is computed from such a value, so the row is not told, beside that note, that
  # an assumed pre-post correlation was used
  obj <- suppressWarnings(convert_df(x, measure = "g", verbose = FALSE))
  expect_identical(as.logical(attr(obj, "r_defaulted")), rep(FALSE, 4))
  expect_false(any(grepl("Default r_pre_post", .sm(x, "g")$flags_crude)))

  # the note names the columns of the row that wait for the type
  s <- .sm(x, "g")
  expect_match(s$flags_crude[1], "'paired_g_exp' and 'paired_g_nexp' give no effect size")
  expect_match(.sm(x[, setdiff(names(x), "paired_g_nexp")], "gw")$flags_crude[1],
               "'paired_g_exp' gives no effect size")

  # under a measure these routes cannot produce, nothing is said
  for (m in c("mdw", "md", "alpha")) {
    expect_false(any(grepl("paired_d_type", .sm(x, m)$flags_crude)), info = m)
  }
})

test_that("a cohen_d or hedges_g entered under a within-group measure is named", {
  x <- data.frame(study_id = c("a", "b", "c"), n_exp = 30, hedges_g = c(0.5, NA, NA),
                  cohen_d = c(NA, 0.6, NA), mean_pre_exp = 10, mean_pre_sd_exp = 3,
                  mean_exp = 12, mean_sd_exp = 3, r_pre_post_exp = 0.6)
  for (m in c("dw", "gw", "mdw")) {
    s <- .sm(x, m)
    expect_match(s$flags_crude[1], paste0(
      "^\\[INFO\\] 'hedges_g' is not read under a within-group measure.*",
      "'paired_g_exp', with 'paired_d_type'"), info = m)
    expect_match(s$flags_crude[2], "^\\[INFO\\] 'cohen_d' is not read.*'paired_d_exp'", info = m)
    expect_identical(s$flags_crude[3], "", info = m)
    expect_identical(s$flags_adjusted, rep("", 3), info = m)
    # the estimate is the one of the row's own within-group data, as before
    expect_identical(unique(s$info_used_crude), "means_sd_pre_post_single_group", info = m)
  }
  expect_match(.sm(x, "mdw")$flags_crude[1], "not a mean difference")
  # between groups the two columns are read, and nothing is said
  expect_false(any(grepl("not read under", .sm(x, "g")$flags_crude)))
})

test_that("in the pipeline a change-score d is the paired t that gives it", {
  # The same pool written twice: with the within-group d of each arm (change-score
  # type), and with the equivalent paired t (t = d sqrt(n)). Estimates, standard errors
  # and intervals must be the same, and so must the flags once the route is renamed:
  # the assumed-correlation note, the mixing of standardizers and the per-arm note.
  base <- data.frame(
    study_id = paste0("s", 1:9), n_exp = c(20, 35, 50, 28, 40, 60, 30, 45, 25),
    n_nexp = c(22, 33, 48, 30, 41, 58, 31, 44, 27),
    # three rows of another kind in the same pool: endpoint means, and mean changes
    mean_exp = c(rep(NA, 6), 12, NA, NA), mean_sd_exp = c(rep(NA, 6), 3, NA, NA),
    mean_nexp = c(rep(NA, 6), 10.5, NA, NA), mean_sd_nexp = c(rep(NA, 6), 3.2, NA, NA),
    mean_change_exp = c(rep(NA, 7), 3, 2.5), mean_change_sd_exp = c(rep(NA, 7), 4, 4.2),
    mean_change_nexp = c(rep(NA, 7), 1, 1.2), mean_change_sd_nexp = c(rep(NA, 7), 4, 3.8))
  d1 <- c(0.9, 0.6, 0.75, 0.5, 1.1, 0.4, NA, NA, NA)
  d2 <- c(0.2, 0.1, 0.3, 0.15, 0.25, 0.05, NA, NA, NA)
  pd <- cbind(base, paired_d_exp = d1, paired_d_nexp = d2,
              paired_d_type = ifelse(is.na(d1), NA, "change_score"), stringsAsFactors = FALSE)
  pt <- cbind(base, paired_t_exp = d1 * sqrt(base$n_exp), paired_t_nexp = d2 * sqrt(base$n_nexp))
  as_t <- function(f) {
    f <- gsub("a within-group d or g of each arm", "a paired t/F statistic", f, fixed = TRUE)
    # the one message a paired t has no counterpart for: the reported value came back rescaled
    f <- gsub("; \\[INFO\\] Within-group d of the change-score type returned on the raw-score metric[^;]*", "", f)
    gsub("paired_d", "paired_t", f, fixed = TRUE)
  }
  calls <- list(
    list("g"), list("g", pre_post_to_smd = "morris_dz"), list("g", pool_sd = TRUE),
    list("g", r_pre_post = 0.5), list("gw"), list("gw", pre_post_to_smd = "morris_dz"),
    list("r"))
  for (cl in calls) {
    info <- paste(unlist(cl), collapse = " ")
    a <- do.call(.sm, c(list(pd), cl, list(sum_args = list(digits = 10))))
    b <- do.call(.sm, c(list(pt), cl, list(sum_args = list(digits = 10))))
    for (cc in c("es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude")) {
      expect_equal(a[[cc]], b[[cc]], tolerance = 1e-12, info = paste(info, cc))
    }
    expect_identical(as_t(a$info_used_crude), b$info_used_crude, info = info)
    expect_identical(as_t(a$flags_crude), b$flags_crude, info = info)
    expect_identical(a$flags_adjusted, b$flags_adjusted, info = info)
  }
  # the three disclosures are reached, so the comparison above is not vacuous
  expect_true(any(grepl("Default r_pre_post", .sm(pd, "g")$flags_crude)))
  expect_true(any(grepl("Mixed SMD standardizers.*from paired_d",
                        .sm(pd, "g", pre_post_to_smd = "morris_dz")$flags_crude)))
  expect_true(any(grepl("Per-arm standardizer: a within-group d or g of each arm",
                        .sm(pd, "g", pool_sd = TRUE)$flags_crude)))
})

test_that("the assumed correlation is noted on these rows, and not when it is supplied", {
  x <- data.frame(study_id = c("a", "b"), n_exp = 40, paired_d_exp = 0.5,
                  paired_d_type = "raw_score", r_pre_post_exp = c(NA, 0.6),
                  stringsAsFactors = FALSE)
  obj <- convert_df(x, measure = "dw", verbose = FALSE)
  expect_identical(as.logical(attr(obj, "r_defaulted")), c(TRUE, FALSE))
  utils::capture.output(s <- suppressMessages(as.data.frame(summary(obj))))
  expect_match(s$flags_crude[1], "Default r_pre_post = 0.8 used")
  expect_identical(s$flags_crude[2], "")
  # the console notes of a verbose run name these rows too
  msgs <- character(0)
  withCallingHandlers(convert_df(x, measure = "dw", verbose = TRUE), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage")
  })
  expect_true(any(grepl("A within-group d or g reported by a study is converted", msgs)))
  expect_true(any(grepl("and a within-group d or g reported by a study, do not carry", msgs)))
  # a raw-score d on the default standardizer: the estimate is the d, its SE uses r
  expect_equal(s$es_crude, c(0.5, 0.5), tolerance = 1e-12)
  expect_equal(s$se_crude, sqrt(2 * (1 - c(0.8, 0.6)) / 40 + 0.25 / 80), tolerance = 1e-12)
})

test_that("the comparison of standard errors knows when these routes use the correlation", {
  # Two routes whose standard errors differ fourfold are reported, unless one of them is
  # built with an assumed correlation. A reported d or g is free of it only when it is of
  # the change-score type and the change-SD standardizer is requested.
  f <- function(free, route = "paired_d_single_group") .flag_internal_consistency(
    n_estimations = 2, dispersion = 0.01, overlap = 0.9, diff_mm = 0.02,
    opts = .default_flag_options(), measure = "gw", min_info = route,
    max_info = "user_input_crude", min_es = 0.50, max_es = 0.52, r_defaulted = TRUE,
    min_se = 0.05, max_se = 0.20, change_r_free = TRUE, paired_d_r_free = free)[[1]]
  for (rt in c("paired_d_single_group", "paired_g_single_group", "paired_d", "paired_g")) {
    expect_length(f(FALSE, rt), 0)
    expect_length(f(NULL, rt), 0)
    expect_match(f(TRUE, rt), "Precision disagreement between estimates")
  }
  # a paired t under the same options is read by its own rule
  expect_match(f(FALSE, "paired_t_single_group"), "Precision disagreement")
})

test_that("in the pipeline that comparison follows the type and the requested standardizer", {
  # an entered effect whose interval is far narrower than the study's value allows
  x <- data.frame(study_id = c("change", "raw", "raw, r known"), n_exp = 40,
                  user_es_original_measure_crude = "dw", user_es_crude = 0.5,
                  user_ci_lo_crude = 0.40, user_ci_up_crude = 0.60, paired_d_exp = 0.5,
                  paired_d_type = c("change_score", "raw_score", "raw_score"),
                  r_pre_post_exp = c(NA, NA, 0.8), stringsAsFactors = FALSE)
  s <- .sm(x, "dw", pre_post_to_smd = "morris_dz")
  # read where the study's route is free of the correlation (a change-score value on the
  # change-score metric) or where the correlation is known; not where it was assumed
  expect_identical(grepl("Precision disagreement between estimates", s$flags_crude),
                   c(TRUE, FALSE, TRUE))
  # On the first row the entered effect is the change-score d the study reports: the row
  # says so, the two estimates are no longer compared, and the comparison of their
  # standard errors is the one thing left between the two routes.
  expect_match(s$flags_crude[1], "Within-group SMD reproduced from the row's own change statistic (the within-group d of the change-score type, change-score standardizer, d_z)",
               fixed = TRUE)
  expect_false(grepl("CI overlap|High dispersion|Large min-max", s$flags_crude[1]))
})

test_that("pool_arms() handles the arm-level values as it handles the paired t", {
  x <- data.frame(study_id = "A", pool_side = "exp", n_exp = c(20, 20), n_nexp = c(30, 30),
                  paired_d_exp = c(0.5, 0.7), paired_d_nexp = 0.2,
                  paired_g_exp = c(0.48, 0.67), paired_g_nexp = 0.195,
                  paired_d_type = "change_score", stringsAsFactors = FALSE)
  # pooled: the within-group values of the pooled arms cannot be combined
  w <- .warnings_of(po <- pool_arms(x, study_id = "study_id", pool_side = "pool_side",
                                    method = "pool"))
  expect_true(any(grepl("paired_d_exp, paired_g_exp", w, fixed = TRUE)))
  expect_true(is.na(po$paired_d_exp) && is.na(po$paired_g_exp))
  expect_identical(po$paired_d_nexp, 0.2); expect_identical(po$paired_d_type, "change_score")

  # split: a d does not contain n and is kept, a g is rescaled so that its d is
  sp <- suppressWarnings(pool_arms(x, study_id = "study_id", pool_side = "pool_side",
                                   method = "split"))
  expect_identical(sp$n_nexp, c(15, 15))
  expect_identical(sp$paired_d_nexp, c(0.2, 0.2))
  expect_identical(sp$paired_d_exp, c(0.5, 0.7)); expect_identical(sp$paired_g_exp, c(0.48, 0.67))
  expect_equal(sp$paired_g_nexp, rep(0.195 * .J(14) / .J(29), 2), tolerance = 1e-12)
  expect_equal(sp$paired_g_nexp / .J(sp$n_nexp - 1), rep(0.195 / .J(29), 2), tolerance = 1e-12)
})

test_that("the guidance knows the four routes and what they need", {
  mc <- .method_required_columns()
  for (m in c("paired_d", "paired_g", "paired_d_single_group", "paired_g_single_group")) {
    expect_true("paired_d_type" %in% mc[[m]]$shared, info = m)
    expect_true(m %in% names(.method_descriptions()), info = m)
  }
  expect_identical(mc$paired_d$specific, c("paired_d_exp", "paired_d_nexp"))
  expect_identical(mc$paired_g_single_group$specific, "paired_g_exp")
  expect_true(all(c("paired_d", "paired_g") %in% .get_applicable_methods("g", "_crude")))
  expect_true(all(c("paired_d_single_group", "paired_g_single_group") %in%
                    .get_applicable_methods("gw", "_crude")))
  expect_false(any(grepl("paired_[dg]", .get_applicable_methods("mdw", "_crude"))))
  expect_false(any(grepl("paired_[dg]", .get_applicable_methods("md", "_crude"))))

  si <- see_input_data("all")
  expect_true(all(c("paired_d", "paired_g") %in% si$hierarch_name))
  expect_false(anyNA(si$name_input_data))
  expect_identical(si$corresponding_R_function[si$hierarch_name == "paired_g"],
                   "es_from_paired_g()")
})

test_that("explicit empty columns change nothing", {
  # the columns are added, empty, to every dataset: a sheet that carries them without a
  # value must give what a sheet without them gives
  x <- df.short[1:8, ]
  y <- x
  for (cc in setdiff(.pd_cols, "paired_d_type")) y[[cc]] <- NA
  y$paired_d_type <- NA_character_
  for (m in c("g", "gw")) {
    a <- .sm(x, m, sum_args = list(digits = 10)); b <- .sm(y, m, sum_args = list(digits = 10))
    expect_identical(a, b[, names(a)], info = m)
  }
})
