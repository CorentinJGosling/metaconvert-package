# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## Lot 3 of 2.0.3: the sign of a change statistic of one group (the code audit of 2026-12-06, uC-01), the rule
## confirmed by the maintainer on 2026-12-07. A paired t (SPSS prints the t of pre minus post when the baseline
## is entered first), a within-group d or g, or a mean change of the other sign than the change of its group
## gave the effect size of the other sign in silence when the pre/post means came without their SDs.
##   (A) Against the mean change of the same group (t = change / SE, an identity): the statistic gives no
##       estimate, [INVALID] written by convert_df(), a warning, a cause in attr(, "no_estimate"). Data kept.
##   (B) Against the change of the pre/post means of the same group (which can describe other participants):
##       [UNUSUAL] at Tier 1, beyond the rounding of the two means and beyond 4 standard errors of the
##       statistic (the gate of M2). Data kept.

.l3_run <- function(d, measure = "gw", ...) {
  w <- character(0)
  res <- withCallingHandlers(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  s <- suppressWarnings(suppressMessages(summary(res, flags = TRUE)))
  list(res = res, s = s, warn = w,
       flags = lapply(strsplit(s$flags_crude, "; ", fixed = TRUE), function(f) f[!grepl("Default r_pre_post", f)]))
}
.l3_base <- data.frame(study_id = "A", n_exp = 25, mean_pre_exp = 49.88, mean_exp = 44.31)
.l3_A_msg <- "[INVALID] Sign of 'paired_t_exp' (3.08) disagrees with 'mean_change_exp' (-5.57): one of them is wrong"
.l3_B_t <- paste0("[UNUSUAL] Sign of 'paired_t_exp' (3.08) disagrees with 'mean_exp' - 'mean_pre_exp' = -5.57: ",
                  "one of them is wrong, unless they describe different participants (the change of the completers ",
                  "beside the baseline mean of all participants). SPSS prints the t of the baseline minus the ",
                  "follow-up when the baseline is entered first")

test_that("(A) a paired t of the other sign than the mean change of its group gives no estimate, and is named", {
  # the mean change has its SD: the row keeps the estimate of its mean change route
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, mean_change_sd_exp = 9.04, paired_t_exp = 3.08))
  expect_identical(r$s$info_used_crude, "mean_change_sd_single_group")
  expect_true(.l3_A_msg %in% r$flags[[1]])
  # named once: not also against the means of the row
  expect_false(any(grepl("[UNUSUAL] Sign of 'paired_t_exp'", r$flags[[1]], fixed = TRUE)))
  expect_true(any(grepl("the sign of a paired t, or of a within-group d or g, disagrees with the mean change", r$warn)))
  # the mean change without its dispersion: no other route, no estimate, and the cause is recorded
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, paired_t_exp = 3.08))
  expect_true(is.na(r$s$es_crude))
  ne <- attr(r$res, "no_estimate")
  expect_true("paired_sign_conflict" %in% ne$cause)
  expect_identical(ne$note[ne$cause == "paired_sign_conflict"][1], .l3_A_msg)
  # of the same sign: nothing
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, paired_t_exp = -3.08))
  expect_equal(r$s$es_crude, -0.3773, tolerance = 1e-3)
  expect_false(any(grepl("Sign of", unlist(r$flags))))
})

test_that("(A) two groups, the reverse flags, a within-group d or g", {
  two <- data.frame(study_id = "B", n_exp = 25, n_nexp = 25, mean_change_exp = -5.57, mean_change_nexp = -1.1,
                    paired_t_exp = 3.08, paired_t_nexp = 0.9)
  r <- .l3_run(two, "g")
  expect_true(is.na(r$s$es_crude))
  # under md the paired t gives nothing to protect: no message
  expect_false(any(grepl("Sign of 'paired_t_", unlist(.l3_run(two, "md")$flags))))
  expect_true(.l3_A_msg %in% r$flags[[1]])
  # re-pinned by the round of the audit of 2.0.3 (sC-01): the t of the other group (0.9, within the gate
  # 2 |t| > 4) is not named on a row whose paired t route the exposed group's t emptied
  expect_false(any(grepl("'paired_t_nexp'", r$flags[[1]])))
  # the t corrected by reverse_paired_t beside a mean change without dispersion: the flags differ and
  # the mean change gives no effect size, so the signs are not compared and the row says so (re-pinned
  # by the round of the audit of 2.0.3, sC-09)
  .l3_flags_info <- function(t) paste0(
    "[INFO] Signs not compared: 'paired_t_exp' (", t, ") is read with 'reverse_paired_t' = TRUE, 'mean_change_exp' ",
    "(-5.57) with 'reverse_mean_change' = FALSE, and 'mean_change_exp' gives no effect size on this row. If a flag ",
    "reverses the scale, set the two flags alike. If it corrects the sign of one printed value, leave them as they are")
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, paired_t_exp = 3.08, reverse_paired_t = TRUE))
  expect_false(any(grepl("Sign of", unlist(r$flags))))
  expect_true(.l3_flags_info("3.08") %in% r$flags[[1]])
  expect_equal(r$s$es_crude, -0.3773, tolerance = 1e-3)
  # the same numbers read the other way by the two flags: the estimate is kept, and the note names the
  # flags (re-pinned by the round of the audit of 2.0.3, sC-09: it gave no estimate)
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, paired_t_exp = -3.08, reverse_paired_t = TRUE))
  expect_true(.l3_flags_info("-3.08") %in% r$flags[[1]])
  expect_equal(r$s$es_crude, 0.3773, tolerance = 1e-3)
  # with the dispersion of the mean change, which then gives an effect size, the rule stands
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, mean_change_sd_exp = 9.04, paired_t_exp = -3.08,
                     reverse_paired_t = TRUE))
  expect_true(paste0("[INVALID] Sign of 'paired_t_exp' (-3.08) disagrees with 'mean_change_exp' (-5.57), as ",
                     "'reverse_paired_t' and 'reverse_mean_change' read them: one of them is wrong") %in% r$flags[[1]])
  # a within-group d of the change-score type
  r <- .l3_run(cbind(.l3_base, mean_change_exp = -5.57, paired_d_exp = 0.62, paired_d_type = "change_score"))
  expect_true(is.na(r$s$es_crude))
  expect_true("[INVALID] Sign of 'paired_d_exp' (0.62) disagrees with 'mean_change_exp' (-5.57): one of them is wrong" %in%
                r$flags[[1]])
})

test_that("(B) the audit's case: a paired t of the other sign than the change of the means without SDs", {
  r <- .l3_run(cbind(.l3_base, paired_t_exp = 3.08))
  expect_true(.l3_B_t %in% r$flags[[1]])
  # the data are kept: the estimate is the one the t gives
  expect_equal(r$s$es_crude, 0.3773, tolerance = 1e-3)
  # of the same sign, a t that chance explains (2 |t| below 4), a change of the means within its rounding: nothing
  for (d in list(cbind(.l3_base, paired_t_exp = -3.08), cbind(.l3_base, paired_t_exp = 1.5),
                 transform(cbind(.l3_base, paired_t_exp = 3.08), mean_exp = 49.87))) {
    expect_false(any(grepl("Sign of", unlist(.l3_run(d)$flags))))
  }
  # two groups, the t of pre minus post in both: the exposed group (|t| 3.08) is named, the other (0.9) is not
  two <- data.frame(study_id = "B", n_exp = 25, n_nexp = 25, mean_pre_exp = 49.88, mean_exp = 44.31,
                    mean_pre_nexp = 50.2, mean_nexp = 49.1, paired_t_exp = 3.08, paired_t_nexp = 0.9)
  f <- .l3_run(two, "g")$flags[[1]]
  expect_true(.l3_B_t %in% f)
  expect_false(any(grepl("'paired_t_nexp'", f)))
  # reverse_paired_t, which reverses the contrast, reads both t the other way; the pre/post means give no
  # effect size (no SDs), so the signs are not compared and the exposed group (2 |t| above 4) is noted
  # (re-pinned by the round of the audit of 2.0.3, sC-10)
  f <- .l3_run(cbind(two, reverse_paired_t = TRUE), "g")$flags[[1]]
  expect_false(any(grepl("Sign of", f)))
  expect_true(paste0("[INFO] Signs not compared: 'paired_t_exp' (3.08) is read with 'reverse_paired_t' = TRUE, ",
                     "'mean_exp' - 'mean_pre_exp' (-5.57) with 'reverse_means_pre_post' = FALSE, and the pre/post ",
                     "means give no effect size on this row. If a flag reverses the scale, set the two flags alike. ",
                     "If it corrects the sign of one printed value, leave them as they are") %in% f)
  expect_false(any(grepl("'paired_t_nexp'", f)))
})

test_that("(B) a mean change, a d of the change, the reverse flag of the means, and the measures", {
  mc <- cbind(.l3_base, mean_change_exp = 5.57, mean_change_sd_exp = 9.04)
  msg <- paste0("[UNUSUAL] Sign of 'mean_change_exp' (5.57) disagrees with 'mean_exp' - 'mean_pre_exp' = -5.57: ",
                "one of them is wrong, unless they describe different participants (the change of the completers ",
                "beside the baseline mean of all participants)")
  expect_true(msg %in% .l3_run(mc)$flags[[1]])
  expect_true(msg %in% .l3_run(mc, "mdw")$flags[[1]])
  # reverse_means_pre_post reads the means the other way, the change keeps its sign, and the means give no
  # effect size (no SDs): the signs are not compared, and the note names the two flags (re-pinned by the
  # round of the audit of 2.0.3, sC-10)
  f <- .l3_run(cbind(mc, reverse_means_pre_post = TRUE))$flags[[1]]
  expect_false(any(grepl("Sign of", f)))
  expect_true(paste0("[INFO] Signs not compared: 'mean_change_exp' (5.57) is read with 'reverse_mean_change' = FALSE, ",
                     "'mean_exp' - 'mean_pre_exp' (-5.57) with 'reverse_means_pre_post' = TRUE, and the pre/post ",
                     "means give no effect size on this row. If a flag reverses the scale, set the two flags alike. ",
                     "If it corrects the sign of one printed value, leave them as they are") %in% f)
  # a paired t is not read under mdw (its routes give no mean difference)
  expect_false(any(grepl("Sign of", unlist(.l3_run(cbind(.l3_base, paired_t_exp = 3.08), "mdw")$flags))))
  # a within-group d of the change-score type
  f <- .l3_run(cbind(.l3_base, paired_d_exp = 0.62, paired_d_type = "change_score"))$flags[[1]]
  expect_true(any(startsWith(f, "[UNUSUAL] Sign of 'paired_d_exp' (0.62) disagrees with 'mean_exp' - 'mean_pre_exp'")))
  # a d without its type gives no estimate and is not read
  f <- .l3_run(cbind(.l3_base, paired_d_exp = 0.62))$flags[[1]]
  expect_false(any(grepl("Sign of 'paired_d_exp'", f)))
})

test_that("calibration pin: correct rows of a cell of the grid are never named", {
  # a cell of the grid of lot 3 (MESURES.md section 10): one group of 20, r = 0.8, a change of 0.2 SD, the
  # statistics printed to two decimals; the means with and without their SDs, the mean change and the t
  set.seed(20261208)
  R <- 200; n <- 20
  rows <- lapply(seq_len(R), function(i) {
    pre <- stats::rnorm(n, 50, 10)
    post <- 50 + 2 + 0.8 * (pre - 50) + sqrt(1 - 0.8^2) * stats::rnorm(n, 0, 10)
    ch <- post - pre
    data.frame(study_id = paste0("s", i), n_exp = n, mean_pre_exp = round(mean(pre), 2),
               mean_exp = round(mean(post), 2), mean_pre_sd_exp = round(stats::sd(pre), 2),
               mean_sd_exp = round(stats::sd(post), 2), mean_change_exp = round(mean(ch), 2),
               mean_change_sd_exp = round(stats::sd(ch), 2),
               paired_t_exp = round(mean(ch) / (stats::sd(ch) / sqrt(n)), 2))
  })
  d <- do.call(rbind, rows)
  named <- function(dd) {
    iv <- attr(suppressWarnings(suppressMessages(convert_df(dd, measure = "gw", verbose = FALSE))), "input_validation")
    iv <- vapply(iv, function(z) paste(z, collapse = "; "), character(1))
    sum(grepl("Sign of '", iv, fixed = TRUE))
  }
  expect_identical(named(d), 0L)
  expect_identical(named(d[, c("study_id", "n_exp", "mean_pre_exp", "mean_exp", "paired_t_exp")]), 0L)
  expect_identical(named(d[, c("study_id", "n_exp", "mean_pre_exp", "mean_exp", "mean_change_exp",
                               "mean_change_sd_exp")]), 0L)
  # and the t of pre minus post is seen beside the means without SDs on the rows where it is clear
  e <- d[, c("study_id", "n_exp", "mean_pre_exp", "mean_exp", "paired_t_exp")]
  e$paired_t_exp <- -e$paired_t_exp
  expect_gt(named(e), 0.25 * R)
})

test_that("L: (B) on a mean change is not repeated where cD-02 or E11 names that change against its means", {
  # the maintainer's L of 2026-12-08 (Owens2008 of Anchieta 2025 carried two messages for -0.5 against 5.34)
  b_exp <- paste0("[UNUSUAL] Sign of 'mean_change_exp' (-0.5) disagrees with 'mean_exp' - 'mean_pre_exp' = 5.34: ",
                  "one of them is wrong, unless they describe different participants (the change of the completers ",
                  "beside the baseline mean of all participants)")
  b_nexp <- paste0("[UNUSUAL] Sign of 'mean_change_nexp' (-0.5) disagrees with 'mean_nexp' - 'mean_pre_nexp' = 0.5: ",
                   "one of them is wrong, unless they describe different participants (the change of the completers ",
                   "beside the baseline mean of all participants)")
  iv_of <- function(r) strsplit(paste(attr(r$res, "input_validation")[[1]], collapse = "; "), "; ", fixed = TRUE)[[1]]
  two <- data.frame(study_id = "O", n_exp = 20, n_nexp = 20,
                    mean_pre_exp = 10, mean_exp = 15.34, mean_pre_sd_exp = 4, mean_sd_exp = 4,
                    mean_pre_nexp = 10.01, mean_nexp = 10.51, mean_pre_sd_nexp = 4, mean_sd_nexp = 4,
                    mean_change_exp = -0.5, mean_change_sd_exp = 0.6,
                    mean_change_nexp = -0.5, mean_change_sd_nexp = 0.5)
  r <- .l3_run(two, "g")
  # cD-02 names the exposed group's change: (B) of that group leaves the flags and stays in the input checks
  expect_true("[DISCORDANT] Mean change differs from the pre/post means: -0.5 against 5.34 (exposed group)" %in%
                r$flags[[1]])
  expect_false(b_exp %in% r$flags[[1]])
  expect_true(b_exp %in% iv_of(r))
  # the other group, the same value -0.5 of the other sign than its means, which cD-02 does not name (same
  # magnitude): its (B) stays
  expect_true(b_nexp %in% r$flags[[1]])
  # a paired t of the named group keeps its (B)
  r <- .l3_run(cbind(two, paired_t_exp = -3.73), "g")
  expect_true(any(startsWith(r$flags[[1]], "[UNUSUAL] Sign of 'paired_t_exp' (-3.73) disagrees with 'mean_exp'")))
  expect_false(b_exp %in% r$flags[[1]])
  # mdw: E11 names the value entered by the user against the pre/post means; (B) of the same value leaves the flags
  one <- data.frame(study_id = "M", n_exp = 20, mean_pre_exp = 10, mean_exp = 15.34, mean_pre_sd_exp = 4,
                    mean_sd_exp = 4, mean_change_exp = -0.5, mean_change_sd_exp = 0.6,
                    user_es_crude = -0.5, user_se_crude = 0.134, user_es_original_measure_crude = "mdw")
  r <- .l3_run(one, "mdw")
  expect_true("[DISCORDANT] Mean change differs from the pre/post means: -0.5 against 5.34" %in% r$flags[[1]])
  expect_false(b_exp %in% r$flags[[1]])
  expect_true(b_exp %in% iv_of(r))
  # E11 names another value (-0.7): 'mean_change_exp' is not named, so (B) stays
  r <- .l3_run(transform(one, user_es_crude = -0.7), "mdw")
  expect_true(b_exp %in% r$flags[[1]])
  # the check does not run (one group under gw): (B) stays
  expect_true(b_exp %in% .l3_run(one[, setdiff(names(one), c("user_es_crude", "user_se_crude",
                                                             "user_es_original_measure_crude"))], "gw")$flags[[1]])
})
