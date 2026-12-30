# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## The round of the audit of 2.0.3 (audit/2026-12-08-v203-cran/verif/RAPPORT.md, ids s; the maintainer's answers of
## 2026-12-10; audit/2026-12-08-v203-cran/ronde_s). Every block fails on the tree before the round
## (verif/tree_203 = db046c5, ronde_s/proof_pre.txt) and passes after it, but the guard pins declared as such.
##   2.1 sC-01: the rule of a paired t, d or g against the mean change of its group has the gate of the check against
##       the pre/post means (2 |t| > 4); below it the estimate is kept, with a note
##   2.2 sC-09, sC-10, sC-04: where the two reverse flags differ and the reference gives no effect size, the signs are
##       not compared (a note names the flags); where it gives one, the messages name the flags
##   2.3 sA-02: V72 names an SD only when its ratio to its mean is also below 0.4 times that of the other cells, and
##       never an SD whose mean is 0 (option CD, the maintainer's answer to question 3)
##   2.4 sA-03: under pool_sd = TRUE a route standardized group by group is not compared with the pooled mean changes,
##       but with the mean changes standardized group by group (option C, his answer to question 1)
##   2.5 sA-06, sG-06: E5 reads the pair of a route group by group and an endpoint route under md and without the
##       two baseline SDs
##   2.6 sA-08, sD-07: the md clause of E14 under md, the address of convert_df()'s error
##   3   sD-02 / sE-02, sC-05, sE-01, sF-01, sF-02: the pages and NEWS

.rs_run <- function(d, measure, ...) {
  w <- character(0)
  res <- withCallingHandlers(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  s <- suppressWarnings(suppressMessages(summary(res, flags = TRUE)))
  list(res = res, s = s, warn = w, flags = lapply(strsplit(s$flags_crude, "; ", fixed = TRUE), function(f) f[!is.na(f)]))
}
.rs_root <- function() getNamespaceInfo(asNamespace("metaConvert"), "path")
.rs_src <- function(...) {
  p <- file.path(.rs_root(), ...)
  if (!file.exists(p)) skip(paste("source file not available:", paste(..., sep = "/")))
  readLines(p, warn = FALSE, encoding = "UTF-8")
}
# the roxygen of a file, its lines joined (the leading #' dropped)
.rs_rox <- function(file) gsub("\\s+", " ", paste(sub("^#' ?", "", grep("^#'", .rs_src("R", file), value = TRUE)), collapse = " "))

.rs_c1 <- data.frame(study_id = "C1", n_exp = 20, n_nexp = 20, paired_t_exp = 3.39, paired_t_nexp = -0.32,
                     mean_change_exp = 5.10, mean_change_se_exp = 1.91, mean_change_nexp = 0.63, mean_change_se_nexp = 1.91)
.rs_small <- paste0("[INFO] Sign of 'paired_t_nexp' (-0.32) differs from 'mean_change_nexp' (0.63), a small change ",
                    "(|t| = 0.32, not above 2): a change estimated by a model (a least-squares mean, a change adjusted ",
                    "for baseline) or on other participants, beside a statistic of the raw change, can do this, or one ",
                    "of the two values has the wrong sign. The effect size from 'paired_t_nexp' is kept")

test_that("2.1 sC-01: within the gate the paired t keeps its estimate with a note, beyond it the rule stands", {
  # the audit's card: the raw paired t beside a mean change adjusted for baseline, 20 + 20
  r <- .rs_run(.rs_c1, "g")
  expect_equal(r$s$es_crude, 0.5036, tolerance = 1e-3)
  expect_identical(r$s$info_used_crude, "paired_t")
  expect_true(.rs_small %in% r$flags[[1]])
  expect_false(any(grepl("[INVALID] Sign of", unlist(r$flags), fixed = TRUE)))
  expect_false(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)))
  expect_false("paired_sign_conflict" %in% attr(r$res, "no_estimate")$cause)
  # without the SEs of the changes the row keeps its estimate (it had none)
  r <- .rs_run(.rs_c1[, setdiff(names(.rs_c1), c("mean_change_se_exp", "mean_change_se_nexp"))], "g")
  expect_equal(r$s$es_crude, 0.5036, tolerance = 1e-3)
  # the control group alone, under gw
  r <- .rs_run(data.frame(study_id = "C1b", n_exp = 20, paired_t_exp = -0.32, mean_change_exp = 0.63), "gw")
  expect_equal(r$s$es_crude, -0.0434, tolerance = 1e-3)
  expect_true(any(startsWith(r$flags[[1]], "[INFO] Sign of 'paired_t_exp' (-0.32) differs from 'mean_change_exp' (0.63)")))
  # beyond the gate (2 |t| above 4) nothing changes: no estimate, the [INVALID], the warning and the cause
  r <- .rs_run(data.frame(study_id = "L3", n_exp = 25, mean_change_exp = -5.57, paired_t_exp = 3.08), "gw")
  expect_true(is.na(r$s$es_crude))
  expect_true("[INVALID] Sign of 'paired_t_exp' (3.08) disagrees with 'mean_change_exp' (-5.57): one of them is wrong" %in%
                r$flags[[1]])
  expect_true(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)))
  expect_true("paired_sign_conflict" %in% attr(r$res, "no_estimate")$cause)
  # a d is read as its t, d sqrt(n): 0.3 sqrt(25) = 1.5 is within the gate, 0.62 sqrt(25) = 3.1 beyond
  d1 <- data.frame(study_id = "D", n_exp = 25, mean_change_exp = -5.57, paired_d_exp = 0.3, paired_d_type = "change_score")
  r <- .rs_run(d1, "gw")
  expect_false(is.na(r$s$es_crude))
  expect_true(any(startsWith(r$flags[[1]], "[INFO] Sign of 'paired_d_exp' (0.3) differs from 'mean_change_exp' (-5.57)")))
  r <- .rs_run(transform(d1, paired_d_exp = 0.62), "gw")
  expect_true(is.na(r$s$es_crude))
})

test_that("2.2 sC-09: where the flags differ and the mean change gives no effect size, the signs are not compared", {
  info <- function(t) paste0(
    "[INFO] Signs not compared: 'paired_t_exp' (", t, ") is read with 'reverse_paired_t' = TRUE, 'mean_change_exp' ",
    "(-5.57) with 'reverse_mean_change' = FALSE, and 'mean_change_exp' gives no effect size on this row. If a flag ",
    "reverses the scale, set the two flags alike. If it corrects the sign of one printed value, leave them as they are")
  r9 <- data.frame(study_id = "R9", n_exp = 30, mean_change_exp = -5.57, paired_t_exp = -3.08, reverse_paired_t = TRUE)
  r <- .rs_run(r9, "gw")
  expect_equal(r$s$es_crude, 0.3464, tolerance = 1e-3)
  expect_true(info("-3.08") %in% r$flags[[1]])
  expect_false(any(grepl("the sign of a paired t", r$warn, fixed = TRUE)))
  # two groups under g
  r <- .rs_run(data.frame(study_id = "R9b", n_exp = 30, n_nexp = 28, mean_change_exp = -5.57, mean_change_nexp = -0.85,
                          paired_t_exp = -3.08, paired_t_nexp = -0.48, reverse_paired_t = TRUE), "g")
  expect_equal(r$s$es_crude, 0.2906, tolerance = 1e-3)
  expect_true(info("-3.08") %in% r$flags[[1]])
  # the two flags alike: nothing
  r <- .rs_run(cbind(r9, reverse_mean_change = TRUE), "gw")
  expect_false(any(grepl("Sign", unlist(r$flags), fixed = TRUE)))
  # the mean change with its SD gives an effect size: the rule stands, and its message names the two flags
  r <- .rs_run(cbind(r9, mean_change_sd_exp = 9.9), "gw")
  expect_true(paste0("[INVALID] Sign of 'paired_t_exp' (-3.08) disagrees with 'mean_change_exp' (-5.57), as ",
                     "'reverse_paired_t' and 'reverse_mean_change' read them: one of them is wrong") %in% r$flags[[1]])
})

test_that("2.2 sC-10, sC-04: the check against the pre/post means reads whether they give an effect size", {
  r10 <- data.frame(study_id = "R10", n_exp = 30, mean_pre_exp = 50.20, mean_exp = 44.63, paired_t_exp = -3.08,
                    reverse_paired_t = TRUE)
  r <- .rs_run(r10, "gw")
  expect_equal(r$s$es_crude, 0.3464, tolerance = 1e-3)
  expect_false(any(grepl("[UNUSUAL] Sign of", unlist(r$flags), fixed = TRUE)))
  expect_true(paste0("[INFO] Signs not compared: 'paired_t_exp' (-3.08) is read with 'reverse_paired_t' = TRUE, ",
                     "'mean_exp' - 'mean_pre_exp' (-5.57) with 'reverse_means_pre_post' = FALSE, and the pre/post means ",
                     "give no effect size on this row. If a flag reverses the scale, set the two flags alike. If it ",
                     "corrects the sign of one printed value, leave them as they are") %in% r$flags[[1]])
  # the means with their SDs give an effect size: the rule stands, the message names the two flags and drops the
  # sentences on the participants and on SPSS, which describe values entered with opposite signs (sC-04)
  r <- .rs_run(cbind(r10[, setdiff(names(r10), "reverse_paired_t")], mean_pre_sd_exp = 10, mean_sd_exp = 10,
                     reverse_means_pre_post = TRUE), "gw")
  expect_true(paste0("[UNUSUAL] Sign of 'paired_t_exp' (-3.08) disagrees with 'mean_exp' - 'mean_pre_exp' = -5.57, as ",
                     "'reverse_paired_t' and 'reverse_means_pre_post' read them: one of them is wrong") %in% r$flags[[1]])
  expect_false(any(grepl("SPSS", unlist(r$flags), fixed = TRUE)))
  # values entered with opposite signs and no flag: the message of lot 3, its two sentences kept
  r <- .rs_run(data.frame(study_id = "B", n_exp = 25, mean_pre_exp = 49.88, mean_exp = 44.31, paired_t_exp = 3.08), "gw")
  expect_true(any(grepl("unless they describe different participants", unlist(r$flags), fixed = TRUE)))
  expect_true(any(grepl("SPSS prints the t of the baseline", unlist(r$flags), fixed = TRUE)))
})

.rs_v72 <- data.frame(study_id = "V", n_exp = 50, n_nexp = 50, mean_pre_exp = 27.2, mean_pre_sd_exp = 16.7, mean_exp = 7.7,
                      mean_sd_exp = 4.6, mean_pre_nexp = 29.9, mean_pre_sd_nexp = 15.8, mean_nexp = 28.6, mean_sd_nexp = 19.0)
.rs_v72_hit <- function(d) {
  iv <- attr(suppressWarnings(suppressMessages(convert_df(d, measure = "g", verbose = FALSE))), "input_validation")
  vapply(iv, function(z) any(grepl("divided by the square root of its group size", z, fixed = TRUE)), logical(1))
}

test_that("2.3 sA-02: V72 does not name an SD that fell with its mean", {
  # the audit's card: a marker divided by 3.5 in the treated group, the four ratios SD / mean 0.53 to 0.66
  expect_false(.rs_v72_hit(.rs_v72))
  # an SE entered as the SD, the mean in place: named as before
  expect_true(.rs_v72_hit(transform(.rs_v72, mean_exp = 26.0, mean_sd_exp = 2.3)))
  # a mean of 0 or below: the rule as it was
  expect_true(.rs_v72_hit(transform(.rs_v72, mean_pre_exp = -27.2, mean_exp = -7.7)))
  # the other three means below 0: the rule as it was, so an SE entered as the SD of the one positive cell is named
  expect_true(.rs_v72_hit(transform(.rs_v72, mean_pre_exp = -27.2, mean_exp = 26.0, mean_sd_exp = 2.3,
                                    mean_pre_nexp = -29.9, mean_nexp = -28.6)))
  # option CD: the factor is 0.4, so a ratio of 0.45 times the median of the others is not named, and 0.35 is
  expect_false(.rs_v72_hit(transform(.rs_v72, mean_sd_exp = 2.13)))
  expect_true(.rs_v72_hit(transform(.rs_v72, mean_sd_exp = 1.65)))
  # option CD: a score at its floor (a mean printed 0.0) is never named, the ratio rule still applies to the other cells
  flo <- data.frame(study_id = "F", n_exp = 50, n_nexp = 50, mean_pre_exp = 3.1, mean_pre_sd_exp = 2.1, mean_exp = 0.0,
                    mean_sd_exp = 0.3, mean_pre_nexp = 3.0, mean_pre_sd_nexp = 2.0, mean_nexp = 2.9, mean_sd_nexp = 2.2)
  expect_false(.rs_v72_hit(flo))
  expect_true(.rs_v72_hit(transform(flo, mean_pre_sd_nexp = 0.28)))
})

test_that("2.4 sA-03: under pool_sd = TRUE the paired t is compared with the mean changes standardized group by group", {
  p3 <- data.frame(study_id = "P", n_exp = 30, n_nexp = 30, mean_pre_exp = 5.7, mean_pre_sd_exp = 1.8, mean_pre_nexp = 5.4,
                   mean_pre_sd_nexp = 2.1, mean_exp = 1.3, mean_sd_exp = 1.5, mean_nexp = 4.3, mean_sd_nexp = 1.9,
                   mean_change_exp = -4.4, mean_change_sd_exp = 1.6, mean_change_nexp = -1.2, mean_change_sd_nexp = 2.2,
                   paired_t_exp = -14.97, paired_t_nexp = -2.89)
  r <- .rs_run(p3, "g", pool_sd = TRUE)
  expect_false(any(grepl("paired_t and mean_change|mean_change_[a-z]+ and paired_t", unlist(r$flags))))
  expect_false(any(grepl("^\\[(UNUSUAL|DISCORDANT)\\]", unlist(r$flags))))
  # a sign error of the paired t is still seen, against the pre/post means of its group
  r <- .rs_run(transform(p3, paired_t_exp = 14.97), "g", pool_sd = TRUE)
  expect_true(any(grepl("Sign of 'paired_t_exp'", unlist(r$flags), fixed = TRUE)))
  # option C: the SE of the change entered as its SD is seen against the mean changes standardized group by group
  f <- unlist(.rs_run(transform(p3, mean_change_sd_exp = 0.29), "g", pool_sd = TRUE)$flags)
  expect_true(any(grepl(paste0("[DISCORDANT] Zero CI overlap between two change estimates - mean_change_sd with each ",
                               "group standardized by its own SD and paired_t"), f, fixed = TRUE)))
  expect_false(any(grepl("one SD pooled over the two groups", f, fixed = TRUE)))
})

test_that("2.5 sA-06, sG-06: E5 reads the pair of a route group by group and an endpoint route under md and without baseline SDs", {
  # the endpoint means exchanged between the groups, no baseline means, 20 + 20 (the right row is 55.5 / 50.0)
  g6 <- data.frame(study_id = "G", n_exp = 20, n_nexp = 20, mean_exp = 50.0, mean_sd_exp = 10.12, mean_nexp = 55.5,
                   mean_sd_nexp = 9.87, mean_change_exp = 8.4, mean_change_sd_exp = 8.31, mean_change_nexp = 2.9,
                   mean_change_sd_nexp = 8.42)
  r <- .rs_run(g6, "g")
  expect_true(any(startsWith(unlist(r$flags), "[DISCORDANT] Direction disagreement: min ES = -0.539, max ES = 0.405")))
  expect_false(any(grepl("Direction disagreement", unlist(.rs_run(transform(g6, mean_exp = 55.5, mean_nexp = 50.0), "g")$flags))))
  # under md, a change entered with the wrong sign (-2.17 for +2.17), 40 + 40, with the baseline SDs
  a6 <- data.frame(study_id = "A6", n_exp = 40, n_nexp = 40, mean_pre_exp = 52.58, mean_pre_sd_exp = 11.53,
                   mean_pre_nexp = 48.56, mean_pre_sd_nexp = 11.35, mean_exp = 54.75, mean_sd_exp = 11.01,
                   mean_nexp = 48.46, mean_sd_nexp = 9.01, mean_change_exp = -2.17, mean_change_sd_exp = 7.82,
                   mean_change_nexp = -0.10, mean_change_sd_nexp = 7.83, paired_t_exp = 1.75, paired_t_nexp = -0.08)
  r <- .rs_run(a6, "md")
  expect_true(any(startsWith(unlist(r$flags), "[DISCORDANT] Direction disagreement: min ES = -2.07, max ES = 6.29")))
  expect_false(any(grepl("Direction disagreement", unlist(.rs_run(transform(a6, mean_change_exp = 2.17), "md")$flags))))
})

test_that("2.6 sA-08: under md the message of E14 does not repeat the two mean differences", {
  a8 <- data.frame(study_id = "A8", n_exp = 30, n_nexp = 30, mean_pre_exp = 50.0, mean_pre_sd_exp = 10.0, mean_pre_nexp = 40.0,
                   mean_pre_sd_nexp = 10.0, mean_exp = 55.0, mean_sd_exp = 11.0, mean_nexp = 50.2, mean_sd_nexp = 10.5)
  # (at the thresholds of 2.0.3: they rose after it)
  f <- unlist(.rs_run(a8, "md", flag_options = list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58))$flags)
  e14 <- f[startsWith(f, "[DISCORDANT] Endpoint and change estimates differ beyond chance")]
  expect_length(e14, 1L)
  expect_true(startsWith(e14, paste0("[DISCORDANT] Endpoint and change estimates differ beyond chance: md = -5.2 ",
                                     "(means_sd_pre_post) and 4.8 (means_sd), a difference of 10")))
  # under g the clause gives the mean differences beside the g
  f <- unlist(.rs_run(a8, "g", flag_options = list(estimand_gap_z = 3.29, estimand_gap_z_small = 2.58))$flags)
  expect_true(any(grepl("(means_sd), md = -5.2 and 4.8, a difference of 10", f, fixed = TRUE)))
})

test_that("2.6 sD-07: the error of convert_df() gives the maintainer's address, and zzz.R has no commented old block", {
  b <- paste(deparse(body(convert_df)), collapse = "\n")
  expect_false(grepl("cgosling@", b, fixed = TRUE))
  expect_true(grepl("please contact corentin.gosling@parisnanterre.fr", b, fixed = TRUE))
  z <- .rs_src("R", "zzz.R")
  expect_false(any(grepl("cgosling@", z, fixed = TRUE)))
  expect_false(any(grepl("test_version_check", z, fixed = TRUE)))
})

test_that("3 sC-05: the six pages of a paired t, d or g give the gate of the sign rule", {
  for (st in c("d", "g")) {
    rox <- .rs_rox("es_from_PAIRED_D.R")
    expect_identical(lengths(regmatches(rox, gregexpr(paste0(
      "In [convert_df()], a ", st, " of the opposite sign to the mean change of its group gives no effect size when the ",
      "t it implies is above 2 in absolute value. Below, it keeps its effect size and the row carries a note."),
      rox, fixed = TRUE))), 2L)
  }
  t_sent <- paste0("In [convert_df()], a t of the opposite sign to the mean change of its group gives no effect size ",
                   "when it is above 2 in absolute value. Below, it keeps its effect size and the row carries a note.")
  expect_true(grepl(t_sent, .rs_rox("es_from_PAIRED_STATISTICS.R"), fixed = TRUE))
  expect_true(grepl(t_sent, .rs_rox("es_from_PAIRED_SINGLE_GROUP.R"), fixed = TRUE))
})

test_that("3 sD-02 / sE-02, sC-05: the NEWS bullets on the group sizes and on the paired statistics", {
  news <- .rs_src("NEWS.md")
  dev <- news[seq(2, grep("^# metaConvert 2.0.2", news) - 1)]
  expect_false(any(grepl("A group size larger than n_sample now gives no effect size and a warning", dev, fixed = TRUE)))
  expect_true("- Correlation, regression, odds ratio and user input functions called directly refuse a group exceeding n_sample" %in% dev)
  expect_false(any(grepl("paired statistics of the wrong sign", dev, fixed = TRUE)))
  expect_true("- A paired t, d or g clearly contradicting its group's mean change gives no estimate" %in% dev)
})

test_that("3 sE-01, sF-01, sF-02, and the pages of the checks the round changes", {
  rs <- .rs_rox("functions_summary.R")
  expect_false(grepl("The thresholds ending in `_smd` also apply", rs, fixed = TRUE))
  expect_true(grepl("`dispersion_max_smd` and `diff_max_smd` also apply to the measures other than the SMDs, r and the log ratios.",
                    rs, fixed = TRUE))
  # the direction under pool_sd = TRUE (sA-03) and the rule eF read only with the baseline SDs (sA-06, sG-06)
  expect_true(grepl("is not compared for direction with an endpoint estimate when the row gives the two baseline SDs.",
                    rs, fixed = TRUE))
  expect_true(grepl(paste0("With `pool_sd = TRUE`, the mean changes pool one SD of the change over the two groups. A paired t, ",
                           "F, d or g standardizes each group by its own SD, and it is compared with the mean changes computed ",
                           "that way."), rs, fixed = TRUE))
  # V72 and the ratio SD / mean (sA-02, option CD)
  expect_true(grepl(paste0("When no mean is negative, the ratio of the SD to its mean must also be below 0.4 times the median ",
                           "ratio of the other cells. A cell whose mean is 0 is not flagged."), rs, fixed = TRUE))
  expect_false(grepl("below half the median ratio", rs, fixed = TRUE))
  sem <- .rs_rox("es_from_SEM.R")
  expect_false(grepl("It matters only under", sem, fixed = TRUE))
  expect_true(grepl(paste0("It changes no number under the default `sem_df = \"n\"`. Under `\"nk\"` it decides which k enters ",
                           "the degrees of freedom. `summary(flags = TRUE)` notes an internal-consistency SEM, and a pool that ",
                           "mixes the two"), sem, fixed = TRUE))
  or <- .rs_rox("es_from_stand_OR.R")
  expect_false(grepl("the last two also need the margins", or, fixed = TRUE))
  expect_true(grepl("the risk difference and the NNT, and all three also need the margins that give the standard error",
                    or, fixed = TRUE))
})

## Calibration pins: one cell at a fixed seed per check the round changes (under a minute each)

test_that("calibration pin, 2.1: correct trials printing a raw paired t beside an adjusted mean change keep every estimate", {
  # the generator of the audit (verif/replay/p_sC01_gate.R): baseline N(50, 10), follow-up correlated 0.5, the treated
  # group changes by 0.5 SD, the control not; the study prints the raw paired t of each group and the mean change of
  # an ANCOVA of the change on the group and the baseline (least-squares mean at the grand baseline mean)
  set.seed(20261212)
  n <- 20; R <- 150
  one <- function() {
    g <- function(delta) { b <- stats::rnorm(n, 50, 10); e <- 50 + delta * 10 + 0.5 * (b - 50) + stats::rnorm(n, 0, 10 * sqrt(0.75)); cbind(b, e) }
    x <- g(0.5); y <- g(0)
    dd <- data.frame(grp = rep(c(1, 0), each = n), b = c(x[, 1], y[, 1]), ch = c(x[, 2] - x[, 1], y[, 2] - y[, 1]))
    fit <- stats::lm(ch ~ grp + b, dd)
    adj <- stats::predict(fit, data.frame(grp = c(1, 0), b = mean(dd$b)))
    tt <- c(stats::t.test(dd$ch[dd$grp == 1])$statistic, stats::t.test(dd$ch[dd$grp == 0])$statistic)
    round(c(tt, adj), 2)
  }
  m <- t(replicate(R, one()))
  d <- data.frame(study_id = paste0("s", seq_len(R)), n_exp = n, n_nexp = n, paired_t_exp = m[, 1], paired_t_nexp = m[, 2],
                  mean_change_exp = m[, 3], mean_change_nexp = m[, 4])
  conf <- sign(m[, 1]) * sign(m[, 3]) < 0 | sign(m[, 2]) * sign(m[, 4]) < 0
  expect_gt(sum(conf), 5L)
  r <- .rs_run(d, "g", flag_options = list(enable_cross_row = FALSE))
  expect_identical(sum(is.na(r$s$es_crude)), 0L)
  expect_false(any(grepl("[INVALID] Sign of", unlist(r$flags), fixed = TRUE)))
  expect_identical(sum(vapply(r$flags, function(f) any(startsWith(f, "[INFO] Sign of")), logical(1))), sum(conf))
})

test_that("calibration pin, 2.3: V72 on a marker divided by 4 and on an SE entered as the SD", {
  # the generator of the audit (verif/replay/p_v72_cv.R): a positive marker (lognormal, CV 0.67, baseline 30) multiplied
  # by 0.25 in the treated group at the end, 50 per group, one decimal; then the marker unchanged (f = 1) with the SE
  # entered as the SD of the treated group at the end (the audit measured 98.8% named, before and after the condition)
  set.seed(20261213)
  n <- 50; R <- 150
  arm <- function(f) {
    b <- stats::rlnorm(n, log(30) - 0.5 * log(1 + 0.67^2), sqrt(log(1 + 0.67^2)))
    e <- b * f * exp(stats::rnorm(n, 0, 0.35))
    c(mean(b), stats::sd(b), mean(e), stats::sd(e))
  }
  cell <- function(f) {
    m <- round(t(replicate(R, c(arm(f), arm(1)))), 1)
    data.frame(study_id = paste0("s", seq_len(R)), n_exp = n, n_nexp = n, mean_pre_exp = m[, 1], mean_pre_sd_exp = m[, 2],
               mean_exp = m[, 3], mean_sd_exp = m[, 4], mean_pre_nexp = m[, 5], mean_pre_sd_nexp = m[, 6],
               mean_nexp = m[, 7], mean_sd_nexp = m[, 8])
  }
  expect_identical(sum(.rs_v72_hit(cell(0.25))), 0L)
  e <- cell(1)
  e$mean_sd_exp <- round(e$mean_sd_exp / sqrt(n), 1)
  expect_gt(mean(.rs_v72_hit(e)), 0.95)
})

test_that("calibration pin, 2.4: correct rows under pool_sd = TRUE, two groups whose SDs differ", {
  set.seed(20261214)
  R <- 150; ne <- 20; nn <- 20
  arm <- function(n, s0, s1, chg, r) {
    z0 <- stats::rnorm(n); z1 <- r * z0 + sqrt(1 - r^2) * stats::rnorm(n)
    pre <- 50 + s0 * z0; post <- 50 + chg + s1 * z1; ch <- post - pre
    c(mean(pre), stats::sd(pre), mean(post), stats::sd(post), mean(ch), stats::sd(ch), mean(ch) / (stats::sd(ch) / sqrt(n)))
  }
  m <- round(t(replicate(R, c(arm(ne, 6, 10, 6, 0.5), arm(nn, 10, 9, 1, 0.5)))), 2)
  d <- data.frame(study_id = paste0("s", seq_len(R)), n_exp = ne, n_nexp = nn,
                  mean_pre_exp = m[, 1], mean_pre_sd_exp = m[, 2], mean_exp = m[, 3], mean_sd_exp = m[, 4],
                  mean_change_exp = m[, 5], mean_change_sd_exp = m[, 6], paired_t_exp = m[, 7],
                  mean_pre_nexp = m[, 8], mean_pre_sd_nexp = m[, 9], mean_nexp = m[, 10], mean_sd_nexp = m[, 11],
                  mean_change_nexp = m[, 12], mean_change_sd_nexp = m[, 13], paired_t_nexp = m[, 14])
  # a non-INFO message naming the paired t and the mean changes (option C: 0 of 150 correct rows, 16 before the round)
  pair <- function(fl) vapply(fl, function(x) {
    z <- unlist(strsplit(x, "; ", fixed = TRUE))
    any(grepl("^\\[(UNUSUAL|DISCORDANT|INVALID)\\]", z) & grepl("paired_t", z, fixed = TRUE) &
          grepl("mean_change", z, fixed = TRUE))
  }, logical(1))
  r <- .rs_run(d, "g", pool_sd = TRUE, flag_options = list(enable_cross_row = FALSE))
  expect_identical(sum(pair(r$flags)), 0L)
  # the SE of the change of the treated group entered as its SD: 150 of 150 rows seen (84 before the round, 0 without C)
  e <- d
  e$mean_change_sd_exp <- round(e$mean_change_sd_exp / sqrt(ne), 2)
  r <- .rs_run(e, "g", pool_sd = TRUE, flag_options = list(enable_cross_row = FALSE))
  expect_gt(mean(pair(r$flags)), 0.95)
})

test_that("calibration pin, 2.5: E5 on rows without baseline means, correct rows and changes entered before minus after", {
  # the generator of the audit (verif/scripts/G/19_e5_rate.R): two groups, endpoint means and SDs, mean changes and
  # their SDs, no baseline means, r = 0.6, a true change of 3 in both groups plus d SD in the treated group
  gen <- function(R, n, d) {
    S <- chol(matrix(c(100, 60, 60, 100), 2))
    m <- t(replicate(R, {
      xe <- matrix(stats::rnorm(2 * n), n) %*% S + rep(c(50, 53 + 10 * d), each = n)
      xn <- matrix(stats::rnorm(2 * n), n) %*% S + rep(c(50, 53), each = n)
      round(c(mean(xe[, 2]), stats::sd(xe[, 2]), mean(xn[, 2]), stats::sd(xn[, 2]), mean(xe[, 2] - xe[, 1]),
              stats::sd(xe[, 2] - xe[, 1]), mean(xn[, 2] - xn[, 1]), stats::sd(xn[, 2] - xn[, 1])), 2)
    }))
    data.frame(study_id = paste0("s", seq_len(R)), n_exp = n, n_nexp = n, mean_exp = m[, 1], mean_sd_exp = m[, 2],
               mean_nexp = m[, 3], mean_sd_nexp = m[, 4], mean_change_exp = m[, 5], mean_change_sd_exp = m[, 6],
               mean_change_nexp = m[, 7], mean_change_sd_nexp = m[, 8])
  }
  e5 <- function(d, measure) {
    r <- .rs_run(d, measure, flag_options = list(enable_cross_row = FALSE))
    vapply(r$flags, function(f) any(startsWith(f, "[DISCORDANT] Direction disagreement")), logical(1))
  }
  set.seed(20261215)
  # correct rows, 10 per group, d = 0.5, under md (the worst cell of the audit's grid on 500 rows: 1.4%)
  ok <- gen(150, 10, 0.5)
  expect_lte(sum(e5(ok, "md")), 4L)
  # the two mean changes entered before minus after, 20 per group, d = 0.5, under g (0 seen before the round)
  bad <- gen(150, 20, 0.5)
  bad$mean_change_exp <- -bad$mean_change_exp; bad$mean_change_nexp <- -bad$mean_change_nexp
  expect_gt(mean(e5(bad, "g")), 0.35)
})
