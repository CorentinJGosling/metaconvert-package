# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## The pre-post correlation a within-group row states itself.
## On a within-group row the pre and post SDs and one statistic of the change (its SD, SE or
## confidence interval, a paired t, F or p-value, a within-group d or g of the change-score
## type) leave a single unknown, the pre-post correlation:
##   SD_chg = |change| sqrt(n) / |t| = |change| / |d_z|,  r = (s0^2 + s1^2 - SD_chg^2) / (2 s0 s1).
## The routes of such a row differ only by the correlation each was computed with (the
## default, 0.8, for the pre/post means; none for the change statistic), so comparing them
## flagged three correct rows in four. The row is read against itself instead: a statistic
## no correlation gives is reported for that, one that some correlation gives states that
## correlation, and the checks that compare routes are left with what the correlation does
## not explain.

.rc_summary <- function(d, measure, ..., flag_options = NULL) {
  obj <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)))
  suppressWarnings(suppressMessages(as.data.frame(
    summary(obj, flags = TRUE, flag_options = flag_options))))
}
.rc_flags <- function(s) {
  # the note on the default correlation is on every pre/post row and is not what is tested
  lapply(strsplit(s$flags_crude, "; ", fixed = TRUE), function(f) f[!grepl("Default r_pre_post", f)])
}
.rc_cross <- "High dispersion|CI overlap|Large min-max|Precision disagreement"
# one study: n = 40, 20.4 (5.2) before, 16.3 (6.1) after, a pre-post correlation of 0.62
.rc_base <- data.frame(study_id = "s1", n_exp = 40, mean_pre_exp = 20.4, mean_pre_sd_exp = 5.2,
                       mean_exp = 16.3, mean_sd_exp = 6.1, stringsAsFactors = FALSE)
.rc_sdc <- sqrt(5.2^2 + 6.1^2 - 2 * 0.62 * 5.2 * 6.1)       # 4.99, the SD of the change
.rc_se <- .rc_sdc / sqrt(40)
.rc_stats <- list(
  "the SD of the change" = list(mean_change_exp = -4.1, mean_change_sd_exp = round(.rc_sdc, 2)),
  "the standard error of the change" = list(mean_change_exp = -4.1, mean_change_se_exp = round(.rc_se, 2)),
  "the confidence interval of the change" = list(
    mean_change_exp = -4.1,
    mean_change_ci_lo_exp = round(-4.1 - qt(0.975, 39) * .rc_se, 2),
    mean_change_ci_up_exp = round(-4.1 + qt(0.975, 39) * .rc_se, 2)),
  "the paired t" = list(paired_t_exp = round(-4.1 / .rc_se, 2)),
  "the paired F" = list(paired_f_exp = round((4.1 / .rc_se)^2, 2)),
  "the within-group d of the change-score type" = list(
    paired_d_exp = round(-4.1 / .rc_sdc, 2), paired_d_type = "change_score"),
  "the within-group g of the change-score type" = list(
    paired_g_exp = round(-4.1 / .rc_sdc * metaConvert:::.d_j(39), 2), paired_d_type = "change_score"))
.rc_note <- function(label, r = "0.62", used = "0.80") paste0(
  "[INFO] Pre-post correlation of this row from its own data: ", r, " (pre/post SDs and ", label,
  ") - r_pre_post_exp = ", r, " passes it to the calculation, which uses ", used, " here")
# The same note on a row whose estimate comes from a route that reads no correlation (a mean
# change, retained before the pre/post means under mdw and under morris_dz since QH6): passing
# r changes nothing of it, and the note says so (fE-01 of the verification of 2026-11-22,
# re-pinned)
.rc_note_none <- function(label, route, r = "0.62", used = "0.80") paste0(
  "[INFO] Pre-post correlation of this row from its own data: ", r, " (pre/post SDs and ", label,
  ") - the estimate of this row (from ", route, ") uses no correlation, which only the pre/post ",
  "means route reads (", used, " here)")
# the note expected on a row: the advice to pass r where passing it moves the estimate or its
# SE, read on the summary of the row with r passed
.rc_expect <- function(d, m, label, ...) {
  s <- .rc_summary(d, m, ...)
  s2 <- .rc_summary(transform(d, r_pre_post_exp = 0.62), m, ...)
  moves <- !isTRUE(all.equal(c(s$es_crude, s$se_crude), c(s2$es_crude, s2$se_crude), tolerance = 1e-12))
  list(f = .rc_flags(s)[[1]], want = if (moves) .rc_note(label) else .rc_note_none(label, s$info_used_crude),
       moves = moves)
}

test_that("every change statistic gives the correlation of the row, and nothing else is said", {
  n_none <- 0L
  for (label in names(.rc_stats)) {
    d <- cbind(.rc_base, as.data.frame(.rc_stats[[label]], stringsAsFactors = FALSE))
    for (m in c("dw", "gw", "mdw")) {
      e <- .rc_expect(d, m, label)
      expect_identical(e$f, e$want, info = paste(label, m))
      n_none <- n_none + !e$moves
    }
    # the same under the change-score standardizer
    e <- .rc_expect(d, "gw", label, pre_post_to_smd = "morris_dz")
    expect_identical(e$f, e$want, info = paste(label, "morris_dz"))
    n_none <- n_none + !e$moves
  }
  # the rows whose estimate comes from a mean change (mdw, morris_dz) take the second form
  expect_gt(n_none, 4)
  # Before, the pre/post means at the default correlation and the change statistic were
  # two estimates of one row: -0.79 against -0.50 here, "Low CI overlap" on a correct row.
  s <- .rc_summary(cbind(.rc_base, paired_t_exp = -5.19), "dw")
  expect_identical(s$n_estimations_crude, 2)
  expect_false(grepl(.rc_cross, s$flags_crude))
  # the estimate is not changed: the note gives the argument, the user decides
  expect_identical(s$info_used_crude, "means_sd_pre_post_single_group")
  expect_equal(s$es_crude, -4.1 / 5.2, tolerance = 1e-12)
})

test_that("a p-value gives the correlation when it is a value, and none when it may be a bound", {
  # a smaller change, so that p is not below 0.001: t = 1.90, p = 0.065
  b <- .rc_base
  b$mean_exp <- 18.9
  p <- round(2 * pt(-1.5 / .rc_se, 39), 3)
  expect_identical(p, 0.065)
  f <- .rc_flags(.rc_summary(cbind(b, mean_change_exp = -1.5, mean_change_pval_exp = p), "dw"))[[1]]
  expect_identical(f, .rc_note("the p-value of the change"))
  f <- .rc_flags(.rc_summary(cbind(b, paired_t_pval_exp = p), "dw"))[[1]]
  expect_identical(f, .rc_note("the p-value of the paired t"))
  f <- .rc_flags(.rc_summary(cbind(b, paired_f_pval_exp = p), "dw"))[[1]]
  expect_identical(f, .rc_note("the p-value of the paired F"))
  # "p < 0.001" entered 0.001, or a conventional threshold: the SD of the change may be
  # anything below what the value gives, so no correlation is read and nothing is said
  for (pb in c(0.001, 0.0001, 0.05, 0.01)) {
    expect_identical(.rc_flags(.rc_summary(cbind(.rc_base, paired_t_pval_exp = pb), "dw"))[[1]],
                     character(0), info = pb)
  }
  expect_true(all(metaConvert:::.pval_is_bound(c(0.001, 0.0004, 0.05, 0.01, 0.1))))
  expect_false(any(metaConvert:::.pval_is_bound(c(0.065, 0.012, 0.2, 0.0011))))
})

test_that("a correlation supplied in the sheet is not repeated, and one that differs is shown", {
  d <- cbind(.rc_base, paired_t_exp = -5.19)
  d$r_pre_post_exp <- 0.62
  expect_identical(.rc_flags(.rc_summary(d, "mdw"))[[1]], character(0))
  d$r_pre_post_exp <- 0.30
  expect_identical(.rc_flags(.rc_summary(d, "mdw"))[[1]], paste0(
    "[INFO] Pre-post correlation of this row from its own data: 0.62 (pre/post SDs and the ",
    "paired t), where 'r_pre_post_exp' gives 0.30"))
  # passed to convert_df(): the note names the value the calculation used
  d$r_pre_post_exp <- NULL
  expect_identical(.rc_flags(.rc_summary(d, "dw", r_pre_post = 0.7))[[1]],
                   .rc_note("the paired t", used = "0.70"))
})

test_that("a statistic that no correlation gives from these SDs is a discordance of the row", {
  msg <- function(what, r) paste0(
    "[DISCORDANT] Change statistic not compatible with the pre/post SDs of this row: ", what,
    ", where pre and post SDs of 5.2 and 6.1 allow 0.9 to 11.3 for any pre-post correlation ",
    "(implied correlation ", r, ") - check whether an SE was entered as an SD, whether the ",
    "statistic or the SDs belong to another outcome or time point, and the sample size")
  # the standard error of the change entered as its SD: below |s0 - s1|
  d <- cbind(.rc_base, mean_change_exp = -4.1, mean_change_sd_exp = round(.rc_se, 2))
  for (m in c("dw", "mdw")) {
    f <- .rc_flags(.rc_summary(d, m))[[1]]
    expect_identical(f, msg("the SD of the change is 0.79", "1.00"), info = m)
  }
  # an SD of the change above s0 + s1
  d$mean_change_sd_exp <- 12.5
  expect_identical(.rc_flags(.rc_summary(d, "dw"))[[1]],
                   msg("the SD of the change is 12.5", "-1.45"))
  # a paired t of another outcome: 1.23 where the change is 4.1 with n = 40
  f <- .rc_flags(.rc_summary(cbind(.rc_base, paired_t_exp = -1.23), "gw"))[[1]]
  expect_identical(f, msg("the paired t gives an SD of the change of 21.1", "-5.99"))
  # one message: the routes of the row are not compared besides
  expect_false(grepl(.rc_cross, paste(f, collapse = " ")))
  # a p-value printed to one decimal leaves a wide interval: the bound is what is compared
  b <- .rc_base
  b$mean_exp <- 18.9
  f <- .rc_flags(.rc_summary(cbind(b, paired_t_pval_exp = 0.9), "dw"))[[1]]
  expect_match(f, "the p-value of the paired t gives an SD of the change of at least 4[0-9]\\.[0-9],")
  # the rounding of the printed SDs is part of the comparison: SDs printed as 5 and 6
  # allow a difference of 0 as well as 2, so an SD of the change of 0.79 is not refused
  # for that (it is unusual: see below)
  r0 <- data.frame(study_id = "r", n_exp = 40, mean_pre_exp = 20, mean_pre_sd_exp = 5, mean_exp = 16,
                   mean_sd_exp = 6, mean_change_exp = -4, mean_change_sd_exp = 0.79)
  expect_false(any(grepl("^\\[DISCORDANT\\]", .rc_flags(.rc_summary(r0, "dw"))[[1]])))
})

test_that("a correlation that is possible but not plausible for the sample size is unusual", {
  big <- .rc_base
  big$n_exp <- 200
  # SD of the change 0.95 where 0.8 is the smallest the printed SDs allow (5.25 and 6.05):
  # r = 0.9985, 0.9957 at least. (1.05 was used here before the rounding of the two SDs
  # entered the correlation of the row: it reaches 0.9926 then, inside what a sample of
  # 200 gives for a true 0.99, and the row gets the note with r = 0.995.)
  f <- .rc_flags(.rc_summary(cbind(big, mean_change_exp = -4.1, mean_change_sd_exp = 0.95), "dw"))[[1]]
  # printed with the decimals the rounding of the row allows (0.999), not 1.00, a
  # correlation the row cannot have (audit 2026-11-02b, F-16)
  expect_identical(f, paste0(
    "[UNUSUAL] Pre-post correlation of 0.999 from this row's own data (pre/post SDs and the ",
    "SD of the change): possible, but above what a sample of 200 gives for a true ",
    "correlation of 0.99 or less - check whether the SE of the change was entered as its SD, ",
    "and whether the statistic belongs to another outcome or time point"))
  # SD of the change 9.02: r = -0.27, which 200 participants do not give for a true
  # correlation of 0 or more, and 12 participants do
  f <- .rc_flags(.rc_summary(cbind(big, mean_change_exp = -4.1, mean_change_sd_exp = 9.02), "dw"))[[1]]
  expect_identical(f, paste0(
    "[UNUSUAL] Pre-post correlation of -0.27 from this row's own data (pre/post SDs and the ",
    "SD of the change): possible, but below what a sample of 200 gives for a true ",
    "correlation of 0 or more - check whether the statistic or the SDs belong to another ",
    "outcome or time point, and whether an SE was entered as an SD"))
  small <- .rc_base
  small$n_exp <- 12
  f <- .rc_flags(.rc_summary(cbind(small, mean_change_exp = -4.1, mean_change_sd_exp = 9.02), "dw"))[[1]]
  expect_identical(f, .rc_note("the SD of the change", r = "-0.27"))
  # the range is an option: with negative correlations admitted, the note comes back
  f <- .rc_flags(.rc_summary(cbind(big, mean_change_exp = -4.1, mean_change_sd_exp = 9.02), "dw",
                             flag_options = list(r_row_range = c(-0.9, 0.99))))[[1]]
  expect_identical(f, .rc_note("the SD of the change", r = "-0.27"))
  # weight, height: a correlation of 0.97 in 40 participants is not reported (the upper
  # end of the range is 0.99, not the 0.95 a review is expected to impute)
  sd97 <- round(sqrt(5.2^2 + 6.1^2 - 2 * 0.97 * 5.2 * 6.1), 2)
  f <- .rc_flags(.rc_summary(cbind(.rc_base, mean_change_exp = -4.1, mean_change_sd_exp = sd97), "dw"))[[1]]
  expect_identical(f, .rc_note("the SD of the change", r = "0.97"))
  expect_warning(
    suppressMessages(summary(convert_df(.rc_base, measure = "dw", verbose = FALSE),
                             flag_options = list(r_row_range = 0.9))),
    "'r_row_range' takes two increasing correlations between -1 and 1")
})

test_that("a mean change that is not the difference of the two means says nothing of the SDs", {
  # -9 reported where the means give -4.1 (another sample or another time point): its SD
  # is not the SD of the change of these two SDs, and the routes are compared as before
  d <- cbind(.rc_base, mean_change_exp = -9, mean_change_sd_exp = round(.rc_sdc, 2))
  f <- .rc_flags(.rc_summary(d, "dw"))[[1]]
  expect_false(any(grepl("from its own data|not compatible", f)))
  expect_true(any(grepl("^\\[DISCORDANT\\]", f)))
})

test_that("two change statistics are one pair when they give the same SD of the change", {
  # the SD of the change and the paired t of the same data: three routes, nothing to say
  d <- cbind(.rc_base, mean_change_exp = -4.1, mean_change_sd_exp = round(.rc_sdc, 2), paired_t_exp = -5.19)
  s <- .rc_summary(d, "dw", pre_post_to_smd = "morris_dz")
  expect_identical(s$n_estimations_crude, 3)
  # (the estimate comes from the SD of the change under morris_dz, which reads no correlation:
  # the second form of the note, fE-01 of the verification of 2026-11-22, re-pinned)
  e <- .rc_expect(d, "dw", "the SD of the change", pre_post_to_smd = "morris_dz")
  expect_false(e$moves)
  expect_identical(.rc_flags(s)[[1]], e$want)
  # a paired t that gives another SD of the change (6.5 against 4.99) is still compared
  # with it; each is a possible correlation, so neither is refused for itself
  d$paired_t_exp <- round(-4.1 / (6.5 / sqrt(40)), 2)
  f <- .rc_flags(.rc_summary(d, "dw", pre_post_to_smd = "morris_dz"))[[1]]
  # (a note since the version after 2.0.3: the difference is below overlap_alert_diff_smd)
  expect_true(any(grepl("^\\[INFO\\] Low CI overlap between min/max estimates: .* - min: mean_change_sd_single_group, max: paired_t_single_group", f)))
  expect_true(.rc_expect(d, "dw", "the SD of the change", pre_post_to_smd = "morris_dz")$want %in% f)
})

test_that("a within-group d or g of the raw-score type is read against the means and SDs", {
  # 4.1 / 5.2 = 0.79 (baseline SD), 0.67 (follow-up SD), 0.72 (pooled); d_rm from 0.72
  # (r = 0) down to 0.48 (r = 0.99)
  raw <- function(v, col = "paired_d_exp") {
    d <- .rc_base
    d[[col]] <- v
    d$paired_d_type <- "raw_score"
    d
  }
  f <- .rc_flags(.rc_summary(raw(-0.79), "dw"))[[1]]
  expect_identical(f, paste0("[INFO] Within-group d reported by the study reproduced from the ",
                             "pre/post means and SDs within 1% with the baseline SD as standardizer"))
  f <- .rc_flags(.rc_summary(raw(-0.72), "dw"))[[1]]
  expect_match(f, "within 1% with the (mean of the baseline and follow-up SDs|pooled baseline and follow-up SD \\(d_av\\)) as standardizer$")
  # below every standardizer without r: the change-score d rescaled, at a high correlation
  f <- .rc_flags(.rc_summary(raw(-0.55), "dw"))[[1]]
  expect_identical(f, paste0(
    "[INFO] Within-group d reported by the study reproduced from the pre/post means and SDs ",
    "with a pre-post correlation of 0.98 (change-score standardizer rescaled to the ",
    "raw-score metric, d_rm)"))
  # a g: Hedges' correction on n - 1 is taken off before the comparison
  f <- .rc_flags(.rc_summary(raw(round(-4.1 / 5.2 * metaConvert:::.d_j(39), 2), "paired_g_exp"), "gw",
                             pre_post_to_smd = "morris_dz"))[[1]]
  expect_identical(f, paste0("[INFO] Within-group g reported by the study reproduced from the ",
                             "pre/post means and SDs within 1% with the baseline SD as standardizer"))
  # not a value of this row
  for (call in list(list("dw"), list("dw", pre_post_to_smd = "morris_dz"))) {
    s <- do.call(.rc_summary, c(list(raw(-1.6)), call))
    f <- .rc_flags(s)[[1]]
    expect_identical(f, paste0(
      "[DISCORDANT] Within-group d reported by the study not attainable from the pre/post ",
      "means and SDs: |d| = 1.6, attainable range 0.482 to 0.788 for the standardizers of the ",
      "raw-score type and any pre-post correlation in [0, 0.99] - check the outcome, the time ",
      "point, the type given in 'paired_d_type', and whether an SE was entered as an SD"))
  }
  # Explained or not, the pair it forms with the pre/post means is dealt with: before, a
  # correct raw-score d converted at the assumed correlation was a "Low CI overlap" under
  # the change-score standardizer
  s <- .rc_summary(raw(-0.79), "dw", pre_post_to_smd = "morris_dz")
  expect_identical(s$n_estimations_crude, 2)
  expect_false(grepl(.rc_cross, s$flags_crude))
  # The study computed its d from its data, the sheet holds printed means and SDs: a
  # change of 0.2 between means printed to one decimal and SDs of 0.6 and 0.7 give 0.33,
  # 0.29 and 0.31, and a reported 0.25 is within what the rounding leaves open
  coarse <- data.frame(study_id = "c", n_exp = 30, mean_pre_exp = 3.2, mean_pre_sd_exp = 0.6,
                       mean_exp = 3.0, mean_sd_exp = 0.7, paired_d_exp = -0.25,
                       paired_d_type = "raw_score", stringsAsFactors = FALSE)
  f <- .rc_flags(.rc_summary(coarse, "dw"))[[1]]
  expect_identical(f, paste0(
    "[INFO] Within-group d reported by the study reproduced from the pre/post means and SDs ",
    "with the follow-up SD as standardizer, within the rounding of the printed means and SDs"))
})

test_that("a change-score d or g alone on its row says when it is returned rescaled", {
  # Cetinarslan 2020 in a published table: g = 0.41, n = 174
  al <- data.frame(study_id = "a", n_exp = 174, paired_g_exp = 0.41, paired_d_type = "change_score",
                   stringsAsFactors = FALSE)
  s <- .rc_summary(al, "gw")
  expect_equal(s$es_crude, 0.41 * sqrt(2 * (1 - 0.8)), tolerance = 1e-3)
  expect_identical(.rc_flags(s)[[1]], paste0(
    "[INFO] Within-group g of the change-score type returned on the raw-score metric: 0.41 ",
    "reported, 0.259 returned with a pre-post correlation of 0.80 (assumed) - ",
    "pre_post_to_smd = 'morris_dz' returns the value as reported"))
  # as reported under the change-score standardizer, and at a correlation of 0.5
  s <- .rc_summary(al, "gw", pre_post_to_smd = "morris_dz")
  expect_equal(s$es_crude, 0.41, tolerance = 1e-12)
  expect_identical(.rc_flags(s)[[1]], character(0))
  expect_identical(.rc_flags(.rc_summary(cbind(al, r_pre_post_exp = 0.5), "gw"))[[1]], character(0))
  # a correlation supplied in the sheet, or passed to convert_df(), is not an assumption
  expect_identical(.rc_flags(.rc_summary(cbind(al, r_pre_post_exp = 0.3), "gw"))[[1]], paste0(
    "[INFO] Within-group g of the change-score type returned on the raw-score metric: 0.41 ",
    "reported, 0.485 returned with a pre-post correlation of 0.30 - ",
    "pre_post_to_smd = 'morris_dz' returns the value as reported"))
  expect_identical(.rc_flags(.rc_summary(al, "gw", r_pre_post = 0.3))[[1]], paste0(
    "[INFO] Within-group g of the change-score type returned on the raw-score metric: 0.41 ",
    "reported, 0.485 returned with a pre-post correlation of 0.30 (the r_pre_post passed to ",
    "convert_df()) - pre_post_to_smd = 'morris_dz' returns the value as reported"))
  # a d, and nothing for a raw-score value (it is returned as it is)
  dd <- data.frame(study_id = "a", n_exp = 40, paired_d_exp = 0.9, paired_d_type = "change_score",
                   stringsAsFactors = FALSE)
  expect_match(.rc_flags(.rc_summary(dd, "dw"))[[1]],
               "^\\[INFO\\] Within-group d of the change-score type returned on the raw-score metric: 0.9 reported, 0.569 returned")
  dd$paired_d_type <- "raw_score"
  expect_identical(.rc_flags(.rc_summary(dd, "dw"))[[1]], character(0))
})

test_that("the r-sensitive note names a correlation passed to convert_df()", {
  # both the correlation and the standardizer stated: the entered effect is compared with
  # the route computed under them, and the note says which correlation that was
  d <- cbind(.rc_base, user_es_original_measure_crude = "dw", user_es_crude = -1.6,
             user_ci_lo_crude = -2.1, user_ci_up_crude = -1.1)
  f <- .rc_flags(.rc_summary(d, "dw", r_pre_post = 0.7, pre_post_to_smd = "morris_dz"))[[1]]
  expect_true(any(grepl(
    "(r-sensitive: computed at the r_pre_post passed to convert_df() (0.70) - re-check with the true pre-post correlation)",
    f, fixed = TRUE)))
  expect_false(any(grepl("depends on the default r_pre_post", f, fixed = TRUE)))
  # a defaulted correlation keeps its wording
  d$mean_change_exp <- -9
  d$mean_change_sd_exp <- 4.99
  d$user_es_crude <- d$user_ci_lo_crude <- d$user_ci_up_crude <- d$user_es_original_measure_crude <- NULL
  f <- .rc_flags(.rc_summary(d, "dw"))[[1]]
  expect_true(any(grepl("(r-sensitive: depends on the default r_pre_post - re-check with the true pre-post correlation)",
                        f, fixed = TRUE)))
  expect_identical(metaConvert:::.r_sensitive_note(TRUE), paste0(
    " (r-sensitive: depends on the default r_pre_post - re-check with the true pre-post correlation)"))
  expect_identical(metaConvert:::.r_sensitive_note(FALSE, " (x)"), "")
  expect_identical(metaConvert:::.r_sensitive_note(TRUE, " (x)"), " (x)")
})
