# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## A within-group effect entered by a review beside the study's own change statistic.
## A careful review takes the SD of the change where the study reports one and imputes a
## pre-post correlation for its other studies only. Such a row is correct, and it is off
## the convention of its pool by construction: its correlation is the study's, not the one
## the review imputed. When the sheet carries the statistic, the entered effect (or
## interval) that the statistic gives back is explained by the row's own data. The reading
## holds where the pool can be read with the same kind of formula (the change-score d for a
## pool on d_z, its rescaling to the raw-score metric for a pool on d_rm, either for a pool
## without a convention): an erroneous effect falls on the row's own d_z by chance often
## enough for a standardizer that uses no correlation not to admit it.

.od_summary <- function(d, measure, ..., flag_options = NULL) {
  obj <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)))
  suppressWarnings(suppressMessages(as.data.frame(
    summary(obj, flags = TRUE, flag_options = flag_options))))
}
.od_flags <- function(s) {
  lapply(strsplit(s$flags_crude, "; ", fixed = TRUE), function(f) f[!grepl("Default r_pre_post", f)])
}
.od_alarm <- function(f) any(grepl("^\\[(DISCORDANT|UNUSUAL)\\]", f))
.od_st <- data.frame(
  study_id = paste0("S", 1:6), n_exp = c(40, 25, 60, 32, 48, 55),
  mean_pre_exp = c(20.4, 31.2, 15.8, 44.1, 27.5, 18.9), mean_pre_sd_exp = c(5.2, 7.9, 4.1, 10.3, 6.6, 4.8),
  mean_exp = c(16.3, 26.0, 13.1, 36.9, 22.4, 15.2), mean_sd_exp = c(6.1, 7.2, 4.6, 11.8, 6.0, 5.5),
  stringsAsFactors = FALSE)
.od_D <- .od_st$mean_exp - .od_st$mean_pre_exp
# the SD of the change at a pre-post correlation of r
.od_sdc <- function(r, d = .od_st) sqrt(d$mean_pre_sd_exp^2 + d$mean_sd_exp^2 - 2 * r * d$mean_pre_sd_exp * d$mean_sd_exp)
.od_entered <- function(d, es, measure = "dw") {
  se <- sqrt(1 / d$n_exp + es^2 / (2 * d$n_exp))
  d$user_es_original_measure_crude <- measure
  d$user_es_crude <- round(es, 2)
  d$user_ci_lo_crude <- round(es - 1.96 * se, 2)
  d$user_ci_up_crude <- round(es + 1.96 * se, 2)
  d
}
# the study's mean change and its SD on some rows of the sheet
.od_own <- function(d, rows, r, sdc = .od_sdc(r, d)) {
  if (!"mean_change_exp" %in% names(d)) d$mean_change_exp <- d$mean_change_sd_exp <- NA_real_
  d$mean_change_exp[rows] <- .od_D[rows]
  d$mean_change_sd_exp[rows] <- round(sdc[rows], 2)
  d
}
.od_off <- ", unless the review used a change SD the study reports"
.od_row_r <- function(r) paste0(
  "[INFO] Pre-post correlation of this row from its own data: ", r, " (pre/post SDs and the SD of ",
  "the change) - r_pre_post_exp = ", r, " passes it to the calculation, which uses 0.80 here")
.od_own_dz <- function(r) paste0(
  "[INFO] Within-group SMD reproduced from the row's own change statistic (the SD of the change, ",
  "change-score standardizer, d_z), pre-post correlation of the row ", r)

test_that("a row computed with the study's own SD of the change is explained by it", {
  # a pool on the change-score standardizer at 0.5; the last study reports the SD of its
  # change (a correlation of 0.85), and the review used it
  es <- .od_D / .od_sdc(0.5)
  es[6] <- .od_D[6] / round(.od_sdc(0.85)[6], 2)
  d <- .od_entered(.od_st, es)
  # the sheet without the statistic: the row is far from its pool, and the message names
  # the one legitimate reason
  f <- .od_flags(.od_summary(d, "dw"))
  expect_identical(f[[6]], paste0(
    "[UNUSUAL] Implied pre-post correlation 0.85, against 0.50 for the 5 other rows of this ",
    "pool - this row was probably not computed from these means and SDs", .od_off))
  # with it: explained, with the correlation of the row
  for (call in list(list(), list(pre_post_to_smd = "morris_dz"))) {
    s <- do.call(.od_summary, c(list(.od_own(d, 6, 0.85), "dw"), call))
    f <- .od_flags(s)
    expect_identical(f[[6]], c(.od_own_dz("0.85"), .od_row_r("0.85")))
    expect_false(.od_alarm(unlist(f)))
    expect_identical(s$n_estimations_crude[6], 3)
    expect_true(any(grepl("5 of 6 rows with pre/post means and SDs agree on about 0.50", f[[1]], fixed = TRUE)))
  }
  # The statistic on every row, used by the review on the last one only: the five others
  # follow the convention, and each says what its own data give. No row is reported.
  f <- .od_flags(.od_summary(.od_own(d, 1:6, 0.85), "dw"))
  expect_false(.od_alarm(unlist(f)))
  for (i in 2:5) expect_identical(f[[i]], .od_row_r("0.85"))
  expect_identical(f[[6]], c(.od_own_dz("0.85"), .od_row_r("0.85")))
})

test_that("such rows are not counted among those the convention of the pool has to gather", {
  # two rows of six computed with their own SD of the change (0.2 and 0.85): four of six
  # is under three quarters, and the pool had no convention
  es <- .od_D / .od_sdc(0.5)
  es[5] <- .od_D[5] / round(.od_sdc(0.2)[5], 2)
  es[6] <- .od_D[6] / round(.od_sdc(0.85)[6], 2)
  d <- .od_entered(.od_st, es)
  f <- .od_flags(.od_summary(d, "dw"))
  expect_false(any(grepl("implied by this pool", unlist(f))))
  # with the two statistics on the sheet the four others are four of four
  d2 <- .od_own(.od_own(d, 5, 0.2), 6, 0.85)
  f <- .od_flags(.od_summary(d2, "dw"))
  expect_identical(f[[1]], paste0(
    "[INFO] Pre-post correlation implied by this pool: 4 of 6 rows with pre/post means and SDs ",
    "agree on about 0.50 under the change-score standardizer - r_pre_post = 0.50 with ",
    "pre_post_to_smd = 'morris_dz' reproduces the entered effects"))
  expect_identical(f[[5]], c(.od_own_dz("0.20"), .od_row_r("0.20")))
  expect_identical(f[[6]], c(.od_own_dz("0.85"), .od_row_r("0.85")))
  expect_false(.od_alarm(unlist(f)))
  # the share is an option: at 0.6 the four rows are a convention without the statistics,
  # and the two others are then far from it
  f <- .od_flags(.od_summary(d, "dw", flag_options = list(r_implied_share = 0.6)))
  expect_true(any(grepl("4 of 6 rows with pre/post means and SDs agree on about 0.50", f[[1]], fixed = TRUE)))
  expect_match(f[[5]], "^\\[UNUSUAL\\] Implied pre-post correlation 0\\.20, against 0\\.50 for the 4 other rows")
  expect_match(f[[6]], "^\\[UNUSUAL\\] Implied pre-post correlation 0\\.85, against 0\\.50 for the 4 other rows")
  expect_warning(
    suppressMessages(summary(convert_df(d, measure = "dw", verbose = FALSE),
                             flag_options = list(r_implied_share = 1.5))),
    "flag_options value\\(s\\) of the wrong type or length: 'r_implied_share'")
})

test_that("the reading holds where the pool is read with the same kind of formula", {
  # A pool on the baseline SD uses no correlation: a row that is the change-score d of its
  # own SD of the change is on another metric than its pool (1.28 against 0.77), with the
  # statistic on the sheet as without it. The row still says what its own data give.
  es <- .od_D / .od_st$mean_pre_sd_exp
  es[6] <- .od_D[6] / round(.od_sdc(0.85)[6], 2)
  d <- .od_entered(.od_st, es)
  msg <- paste0(
    "[UNUSUAL] Within-group SMD of 1.28 where the convention of this pool gives 0.771 (the ",
    "baseline SD and no pre-post correlation, 5 other rows) - this row was probably not ",
    "computed from these means and SDs", .od_off)
  expect_identical(.od_flags(.od_summary(d, "dw"))[[6]], msg)
  expect_identical(.od_flags(.od_summary(.od_own(d, 6, 0.85), "dw"))[[6]], c(msg, .od_row_r("0.85")))

  # A pool on d_z at 0.8: a row that is the raw-score rescaling of its own d (which is what
  # the pooled SD gives, whatever the correlation) is not a row of that pool either. An
  # SE taken for an SD lands there.
  es <- .od_D / .od_sdc(0.8)
  es[6] <- .od_D[6] / round(.od_sdc(0.85)[6], 2) * sqrt(2 * (1 - 0.85))
  d <- .od_entered(.od_st, es)
  msg <- paste0(
    "[UNUSUAL] Implied pre-post correlation 0.48, against 0.80 for the 5 other rows of this ",
    "pool - this row was probably not computed from these means and SDs", .od_off)
  expect_identical(.od_flags(.od_summary(d, "dw"))[[6]], msg)
  expect_identical(.od_flags(.od_summary(.od_own(d, 6, 0.85), "dw"))[[6]], c(msg, .od_row_r("0.85")))
  # alone, the row has no pool to be read against, and either reading explains it
  f <- .od_flags(.od_summary(.od_own(d, 6, 0.85)[6, ], "dw"))[[1]]
  expect_identical(f, c(paste0(
    "[INFO] Within-group SMD reproduced from the row's own change statistic (the SD of the ",
    "change, change-score standardizer rescaled to the raw-score metric, d_rm), pre-post ",
    "correlation of the row 0.85"), .od_row_r("0.85")))

  # A pool on d_rm at 0.7 (SDs that differ, so that the correlation shows): the row
  # computed at the study's own correlation, 0.95, is explained by it
  u <- .od_st
  u$mean_sd_exp <- round(u$mean_pre_sd_exp * c(1.5, 2.2, 1.8, 1.6, 2.0, 1.9), 1)
  es <- .od_D * sqrt(2 * (1 - 0.7)) / .od_sdc(0.7, u)
  es[6] <- .od_D[6] / round(.od_sdc(0.95, u)[6], 2) * sqrt(2 * (1 - 0.95))
  d <- .od_entered(u, es)
  f <- .od_flags(.od_summary(d, "dw"))
  expect_match(f[[6]], "^\\[UNUSUAL\\] Within-group SMD of 0\\.24 where the convention of this pool gives 0\\.43")
  f <- .od_flags(.od_summary(.od_own(d, 6, 0.95, .od_sdc(0.95, u)), "dw"))
  expect_identical(f[[6]], c(paste0(
    "[INFO] Within-group SMD reproduced from the row's own change statistic (the SD of the ",
    "change, change-score standardizer rescaled to the raw-score metric, d_rm), pre-post ",
    "correlation of the row 0.95"), .od_row_r("0.95")))
  expect_false(.od_alarm(unlist(f)))
})

test_that("mdw: an interval the SD of the change of the row gives back is explained", {
  m <- .od_st
  m$user_es_original_measure_crude <- "mdw"
  m$user_es_crude <- .od_D
  sdm <- .od_sdc(0.5)
  sdm[6] <- round(.od_sdc(0.85)[6], 2)
  m$user_ci_lo_crude <- round(.od_D - 1.96 * sdm / sqrt(m$n_exp), 2)
  m$user_ci_up_crude <- round(.od_D + 1.96 * sdm / sqrt(m$n_exp), 2)
  f <- .od_flags(.od_summary(m, "mdw"))
  expect_identical(f[[6]], paste0(
    "[UNUSUAL] Implied pre-post correlation 0.85, against 0.50 for the 5 other rows of this ",
    "pool - the interval of this row was probably not computed from these SDs and this ",
    "sample size", .od_off))
  own <- paste0("[INFO] Interval of the within-group mean change reproduced from the row's own ",
                "change statistic (the SD of the change)")
  s <- .od_summary(.od_own(m, 6, 0.85), "mdw")
  f <- .od_flags(s)
  expect_identical(f[[6]], c(own, .od_row_r("0.85")))
  expect_false(.od_alarm(unlist(f)))
  expect_true(any(grepl("5 of 6 rows with an entered interval and pre/post SDs agree on about 0.50", f[[1]], fixed = TRUE)))
  # an interval built on t with n - 1 degrees of freedom is the same interval
  mt <- .od_own(m, 6, 0.85)
  mt$user_ci_lo_crude[6] <- round(.od_D[6] - qt(0.975, 54) * sdm[6] / sqrt(55), 2)
  mt$user_ci_up_crude[6] <- round(.od_D[6] + qt(0.975, 54) * sdm[6] / sqrt(55), 2)
  expect_identical(.od_flags(.od_summary(mt, "mdw"))[[6]], c(own, .od_row_r("0.85")))
  # without pre/post means: the change and its SD beside the entered change and interval
  um <- data.frame(study_id = "u", n_exp = 40, mean_change_exp = -4.1, mean_change_sd_exp = 4.99,
                   user_es_original_measure_crude = "mdw", user_es_crude = -4.1,
                   user_ci_lo_crude = round(-4.1 - 1.96 * 4.99 / sqrt(40), 2),
                   user_ci_up_crude = round(-4.1 + 1.96 * 4.99 / sqrt(40), 2), stringsAsFactors = FALSE)
  expect_identical(.od_flags(.od_summary(um, "mdw"))[[1]], own)
  # another interval is compared with the one of the row as any two routes are
  um$user_ci_lo_crude <- -7.4
  um$user_ci_up_crude <- -0.8
  expect_match(.od_flags(.od_summary(um, "mdw"))[[1]], "^\\[DISCORDANT\\] Precision disagreement between estimates")
})

test_that("an entered effect beside a change statistic alone is its d_z, its d_rm, or not attainable", {
  # n = 40, paired t = 5.19: d_z = 0.82, and 0.26 to 1.16 once rescaled to the raw-score
  # metric with a correlation between 0.95 and 0
  u <- function(es, half = 0.36, measure = "dw") data.frame(
    study_id = "u", n_exp = 40, paired_t_exp = 5.19, user_es_original_measure_crude = measure,
    user_es_crude = es, user_ci_lo_crude = round(es - half, 2), user_ci_up_crude = round(es + half, 2),
    stringsAsFactors = FALSE)
  expect_identical(.od_flags(.od_summary(u(0.82), "dw"))[[1]], paste0(
    "[INFO] Within-group SMD reproduced from the row's own change statistic (the paired t, ",
    "change-score standardizer, d_z)"))
  expect_identical(.od_flags(.od_summary(u(0.52, 0.22), "dw"))[[1]], paste0(
    "[INFO] Within-group SMD reproduced from the row's own change statistic (the paired t, ",
    "change-score standardizer rescaled to the raw-score metric, d_rm) with a pre-post ",
    "correlation of 0.80"))
  for (es in c(1.5, 0.2)) {
    f <- .od_flags(.od_summary(u(es), "dw"))[[1]]
    expect_identical(f, paste0(
      "[DISCORDANT] Within-group SMD not attainable from the change statistic of this row: ",
      "|dw| = ", es, ", where the paired t gives 0.821 on the change-score metric and 0.26 to ",
      "1.16 on the raw-score metric for any pre-post correlation in [0, 0.95] - check the ",
      "outcome, the time point and the statistic entered"), info = es)
  }
  # a g: Hedges' correction on n - 1
  g <- round(5.19 / sqrt(40) * metaConvert:::.d_j(39), 2)
  expect_match(.od_flags(.od_summary(u(g, measure = "gw"), "gw"))[[1]],
               "reproduced from the row's own change statistic \\(the paired t, change-score standardizer, d_z\\)$")
  # Before, the two routes were compared at the default correlation: an entered d_z beside
  # the paired t it comes from was a "Zero CI overlap" on a correct row.
  s <- .od_summary(u(0.82), "dw")
  expect_identical(s$n_estimations_crude, 2)
  expect_false(grepl("CI overlap|High dispersion|Large min-max", s$flags_crude))
  # Once the entered effect is the d_z of the row, its interval has to be the interval of
  # that d: one six times too narrow is reported where the route does not use an assumed
  # correlation (the change-score standardizer), and not at the default, where it does
  f <- .od_flags(.od_summary(u(0.82, 0.05), "dw", pre_post_to_smd = "morris_dz"))[[1]]
  expect_true(any(grepl("^\\[DISCORDANT\\] Precision disagreement between estimates: SE = 0.026 \\(user_input_crude\\) vs 0.183 \\(paired_t_single_group\\)", f)))
  expect_true(any(grepl("reproduced from the row's own change statistic", f, fixed = TRUE)))
  f <- .od_flags(.od_summary(u(0.82, 0.05), "dw"))[[1]]
  expect_false(any(grepl("Precision disagreement", f)))
})

test_that("which route is the largest does not decide what is compared", {
  # An entered d of -0.82 beside the paired t it comes from (-0.8206) and the pre/post
  # means, under the change-score standardizer. Entered as -0.821 the paired t is the
  # largest estimate of the row, as -0.82 or -0.819 the entered effect is: the pair that
  # the checks compared, hence the flags, used to follow that last decimal.
  base <- data.frame(study_id = "s1", n_exp = 40, mean_pre_exp = 20.4, mean_pre_sd_exp = 5.2,
                     mean_exp = 16.3, mean_sd_exp = 6.1, paired_t_exp = -5.19,
                     user_es_original_measure_crude = "dw", stringsAsFactors = FALSE)
  out <- lapply(c(0.82, 0.821, 0.819), function(es) {
    d <- cbind(base, user_es_crude = -es, user_ci_lo_crude = round(-es - 0.36, 2),
               user_ci_up_crude = round(-es + 0.36, 2))
    s <- .od_summary(d, "dw", pre_post_to_smd = "morris_dz")
    list(max = s$max_info_crude, flags = .od_flags(s)[[1]])
  })
  expect_false(identical(out[[1]]$max, out[[2]]$max))
  for (k in 2:3) expect_identical(out[[k]]$flags, out[[1]]$flags)
  expect_identical(out[[1]]$flags, c(
    paste0("[INFO] Within-group SMD reproduced from the row's own change statistic (the paired t, ",
           "change-score standardizer, d_z), pre-post correlation of the row 0.62"),
    paste0("[INFO] Pre-post correlation of this row from its own data: 0.62 (pre/post SDs and the ",
           "paired t) - r_pre_post_exp = 0.62 passes it to the calculation, which uses 0.80 here")))
  # the helper behind it: the pair with the largest difference among those still open
  v <- c(a = 1.00, b = 1.05, c = 2.00)
  h <- matrix(FALSE, 3, 3)
  st <- metaConvert:::.within_e_stats(v, c(0.1, 0.1, 0.1), v - 0.2, v + 0.2, names(v), h)
  expect_identical(c(st$min_info, st$max_info), c("a", "c"))
  h[1, 3] <- h[3, 1] <- TRUE
  st <- metaConvert:::.within_e_stats(v, c(0.1, 0.1, 0.1), v - 0.2, v + 0.2, names(v), h)
  expect_identical(c(st$min_info, st$max_info), c("b", "c"))
  expect_equal(st$diff, 0.95, tolerance = 1e-12)
  h[2, 3] <- h[3, 2] <- TRUE
  st <- metaConvert:::.within_e_stats(v, c(0.1, 0.1, 0.1), v - 0.2, v + 0.2, names(v), h)
  expect_identical(c(st$min_info, st$max_info, st$n_est), c("a", "b", "2"))
  h[1, 2] <- h[2, 1] <- TRUE
  expect_null(metaConvert:::.within_e_stats(v, c(0.1, 0.1, 0.1), v - 0.2, v + 0.2, names(v), h))
})

test_that("an effect entered without interval or standard error is read, and gives no estimate", {
  # dw: attainable or not, on or off the convention of the pool, like any entered effect
  d <- .od_st
  d$user_es_original_measure_crude <- "dw"
  d$user_es_crude <- round(.od_D / .od_sdc(0.5), 2)
  unused <- paste0(
    "[INFO] Entered effect not used: 'user_es_crude' has neither a standard error nor a confidence ",
    "interval, so it gives no estimate (it is still read against the pre/post means of its row)")
  # Re-pinned on 2026-11-07 (decision Q6 of the audit of that day, mB-01): under dw and gw
  # the note names the columns of a within-group d or g reported by the study; under mdw it
  # stays as it was
  unused_dw <- paste0(unused, " - enter a within-group d reported by the study in 'paired_d_exp' ",
                      "with 'paired_d_type'")
  s <- .od_summary(d, "dw")
  f <- .od_flags(s)
  # it enters neither the routes nor the estimate
  expect_true(all(s$info_used_crude == "means_sd_pre_post_single_group"))
  expect_true(all(s$n_estimations_crude == 1))
  expect_equal(s$es_crude, .od_D / .od_st$mean_pre_sd_exp, tolerance = 1e-12)
  expect_true(any(grepl("6 of 6 rows with pre/post means and SDs agree on about 0.50", f[[1]], fixed = TRUE)))
  for (i in 2:6) expect_identical(f[[i]], unused_dw)
  expect_false(.od_alarm(unlist(f)))
  d$user_es_crude[6] <- 6.27
  f <- .od_flags(.od_summary(d, "dw"))
  expect_match(f[[6]][1], "^\\[DISCORDANT\\] Within-group SMD not attainable from the pre/post means and SDs: \\|dw\\| = 6\\.27")
  expect_identical(f[[6]][2], unused_dw)
  d$user_es_crude[6] <- round(.od_D[6] / .od_sdc(0.05)[6], 2)
  f <- .od_flags(.od_summary(d, "dw"))
  expect_identical(f[[6]], c(paste0(
    "[UNUSUAL] Implied pre-post correlation 0.05, against 0.50 for the 5 other rows of this ",
    "pool - this row was probably not computed from these means and SDs", .od_off), unused_dw))
  # no standard error, so nothing on the pairing nor on the intervals
  expect_false(any(grepl("pairing was ignored|CI overlap|Precision disagreement", unlist(f))))

  # mdw: the entered change against the difference of the two means, and nothing else
  m <- .od_st[1:2, ]
  m$user_es_original_measure_crude <- "mdw"
  m$user_es_crude <- c(.od_D[1], -9)
  f <- .od_flags(.od_summary(m, "mdw"))
  expect_identical(f[[1]], unused)
  expect_identical(f[[2]], c("[DISCORDANT] Mean change differs from the pre/post means: -9 against -5.2", unused))

  # alone on its row there is nothing to read it against, and the row says why it is empty
  g <- data.frame(study_id = "alone", n_exp = 40, user_es_original_measure_crude = "gw", user_es_crude = 0.6,
                  stringsAsFactors = FALSE)
  s <- .od_summary(g, "gw")
  expect_true(is.na(s$es_crude))
  expect_identical(s$flags_crude, paste0(
    "[INFO] Entered effect not used: 'user_es_crude' has neither a standard error nor a confidence ",
    "interval, so it gives no estimate - enter a within-group d or g reported by the study in ",
    "'paired_d_exp' or 'paired_g_exp' with 'paired_d_type'"))
})

test_that("the relative distance to a standardizer without correlation is an option", {
  # 8% away from what the baseline SD gives: between following the pool (5%) and being
  # reported (10%)
  es <- .od_D / .od_st$mean_pre_sd_exp
  es[6] <- es[6] * 1.08
  d <- .od_entered(.od_st, es)
  f <- .od_flags(.od_summary(d, "dw"))
  expect_false(.od_alarm(unlist(f)))
  f <- .od_flags(.od_summary(d, "dw", flag_options = list(r_implied_rel_tolerance = 0.07)))
  expect_identical(f[[6]], paste0(
    "[UNUSUAL] Within-group SMD of 0.83 where the convention of this pool gives 0.771 (the ",
    "baseline SD and no pre-post correlation, 5 other rows) - this row was probably not ",
    "computed from these means and SDs", .od_off))
  # and the distance to the row's own statistic: 3% away from its d_z is the row's own at
  # the default (5%), not at 1% (an SD of the change of 2.99: one of 2.9 would leave 3%
  # open by its rounding alone)
  es <- .od_D / .od_sdc(0.5)
  es[6] <- 1.03 * .od_D[6] / round(.od_sdc(0.84)[6], 2)
  d <- .od_own(.od_entered(.od_st, es), 6, 0.84)
  expect_false(.od_alarm(unlist(.od_flags(.od_summary(d, "dw")))))
  f <- .od_flags(.od_summary(d, "dw", flag_options = list(r_row_rel_tolerance = 0.01)))
  expect_match(f[[6]][1], "^\\[UNUSUAL\\] Implied pre-post correlation 0\\.8[0-9], against 0\\.50 for the 5 other rows")
  # the options are known to both tiers and typed
  opt <- metaConvert:::.default_flag_options()
  expect_identical(opt$r_implied_share, 0.75)
  expect_identical(opt$r_implied_rel_tolerance, 0.10)
  expect_identical(opt$r_row_rel_tolerance, 0.05)
  expect_identical(opt$r_row_range, c(0, 0.99))
  expect_identical(opt$se_route_ratio_max_empty_cell, 3)
  expect_warning(
    suppressMessages(summary(convert_df(d, measure = "dw", verbose = FALSE),
                             flag_options = list(r_implied_rel_tolerance = "a"))),
    "flag_options value\\(s\\) of the wrong type or length: 'r_implied_rel_tolerance'")
})
