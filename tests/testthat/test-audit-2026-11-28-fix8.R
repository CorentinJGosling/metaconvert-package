# Eighth fix round of the broad audit of 59f8bb0 (verification of the seventh round, 2026-11-28, findings a; the
# maintainer's answers in verif7/DECISIONS_A.md). One block per point: aE-01, aE-02, aE-04, aM-01 (answer 2) and aD-03
# (answer 3). Every block fails on verif7/tree_fix7 (the tree before the round) and passes on the working tree; the
# expected values are computed by hand in the comments, without the functions corrected.
skip_on_cran()

.f8_q <- function(e) suppressWarnings(suppressMessages(e))
.f8_w <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
.f8_s <- function(df, measure, ...) .f8_q(summary(.f8_q(convert_df(df, measure = measure, verbose = FALSE, ...))))
.f8_f <- function(df, measure, ...) {
  s <- .f8_q(summary(.f8_q(convert_df(df, measure = measure, verbose = FALSE, ...)), flags = TRUE))
  f <- s$flags_crude
  if (is.null(f)) f <- s$flags
  f[is.na(f)] <- ""
  as.character(f)
}
.f8_msgs <- function(f) trimws(strsplit(f, "; ", fixed = TRUE)[[1]])
# an alert (not an [INFO]) that names the value the user entered
.f8_names_value <- function(f) {
  m <- .f8_msgs(f)
  any(grepl("^\\[(DISCORDANT|UNUSUAL|INVALID)\\]", m) & grepl("user_input_crude|entered value", m))
}
# card 18 of bF-06: arm A n 40, mean 12, SD 5 beside arm B n 20, mean 9 (SD 6), shared control n 50, mean 6, SD 5.5.
# Cochrane (Table 6.5.a) by hand: N 60, mean 11, S^2 = (39 x 25 + 19 x 36 + 40 x 1 + 20 x 4) / 59 = 1779 / 59, md 5,
# SE sqrt(S^2 / 60 + 5.5^2 / 50) = 1.052398
.f8_S <- sqrt(1779 / 59)
.f8_md_se <- sqrt(1779 / 59 / 60 + 5.5^2 / 50)
.f8_card <- function(lo, up, mB = 9, stem = "mean_") {
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(40, 20), n_nexp = 50)
  d[[paste0(stem, "exp")]] <- c(12, mB); d[[paste0(stem, "sd_exp")]] <- c(5, NA)
  d[[paste0(stem, "ci_lo_exp")]] <- c(NA, lo); d[[paste0(stem, "ci_up_exp")]] <- c(NA, up)
  d[[paste0(stem, "nexp")]] <- 6; d[[paste0(stem, "sd_nexp")]] <- 5.5
  d
}

test_that("aE-01: pool_arms() does not read as an SD an interval the input checks of convert_df() refuse, and names it", {
  h <- qt(0.975, 19) * 6 / sqrt(20)   # the half-width of an SD of 6 at n = 20, on t(19): 2.808
  bad <- list(inverted = list(c(9 + h, 9 - h, 9), "mean_"),
              mean_below = list(c(10, 10 + 2 * h, 9), "mean_"),
              mean_above = list(c(1, 1 + 2 * h, 9), "mean_"),
              change_inverted = list(c(9 + h, 9 - h, 9), "mean_change_"))
  for (nm in names(bad)) {
    cc <- bad[[nm]][[1]]; st <- bad[[nm]][[2]]
    lo_c <- paste0(st, "ci_lo_exp"); up_c <- paste0(st, "ci_up_exp")
    for (o in list(1:2, 2:1)) {
      r <- .f8_w(pool_arms(.f8_card(cc[1], cc[2], cc[3], st)[o, ], "study_id", "ps"))
      # no composite SD (every arm or nothing), and the interval named among the values read as missing
      expect_true(is.na(r$value[[paste0(st, "sd_exp")]]), info = nm)
      nw <- grep("reads as missing", r$w, value = TRUE, fixed = TRUE)
      expect_true(length(nw) == 1L && grepl(lo_c, nw, fixed = TRUE) && grepl(up_c, nw, fixed = TRUE), info = nm)
      for (ci in c(TRUE, FALSE)) expect_true(is.na(.f8_s(r$value, "md", correct_inputs = ci)$es_crude), info = nm)
    }
  }
  # a correct interval and an asymmetric valid one (2:1 around the mean, the same width) are still read (bF-06)
  good <- list(correct = c(9 - h, 9 + h), asymmetric = c(9 - h * 4 / 3, 9 + h * 2 / 3))
  for (nm in names(good)) for (st in c("mean_", "mean_change_")) for (o in list(1:2, 2:1)) {
    r <- .f8_w(pool_arms(.f8_card(good[[nm]][1], good[[nm]][2], 9, st)[o, ], "study_id", "ps"))
    expect_equal(r$value[[paste0(st, "sd_exp")]], .f8_S, tolerance = 1e-8, info = nm)
    expect_false(any(grepl("reads as missing|cannot be pooled", r$w)), info = nm)
    s <- .f8_s(r$value, "md")
    expect_equal(c(s$es_crude, s$se_crude), c(5, .f8_md_se), tolerance = 1e-6, info = nm)
  }
  # an interval leaves the list of the columns lost only when the SD was read from it: arm A gives its SD 5 and its
  # interval, arm B its SE 6 / sqrt(20), so A's SD is read first and its interval is named as lost, the pooled SD
  # being card 18's
  d <- .f8_card(NA, NA)
  d$mean_ci_lo_exp[1] <- 12 - qt(0.975, 39) * 5 / sqrt(40); d$mean_ci_up_exp[1] <- 12 + qt(0.975, 39) * 5 / sqrt(40)
  d$mean_se_exp <- c(NA, 6 / sqrt(20))
  for (o in list(1:2, 2:1)) {
    r <- .f8_w(pool_arms(d[o, ], "study_id", "ps"))
    expect_equal(r$value$mean_sd_exp, .f8_S, tolerance = 1e-8)
    lost <- grep("cannot be pooled", r$w, value = TRUE, fixed = TRUE)
    expect_true(length(lost) == 1L && grepl("mean_ci_lo_exp, mean_ci_up_exp", lost, fixed = TRUE))
  }
  # One rule: pool_arms() refuses exactly the intervals that V2 and V3 refuse on the same arm unpooled, the rounding
  # included (printed to 2 decimals, one unit of 0.01 between the two values compared)
  grid <- list(c(9, 6.19, 11.81), c(9, 11.81, 6.19), c(6.2, 6.2, 6.19), c(9, 9.01, 14.6), c(9, 9.03, 14.6),
               c(9, 5.2, 11))
  refused_by_hand <- c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
  for (k in seq_along(grid)) {
    g <- grid[[k]]
    d <- .f8_card(g[2], g[3], g[1])
    f2 <- .f8_f(d, "md", correct_inputs = FALSE)[2]
    v23 <- grepl("Inverted CI for 'mean_exp'", f2, fixed = TRUE) || grepl("Value outside CI for 'mean_exp'", f2, fixed = TRUE)
    named <- any(grepl("mean_ci_lo_exp", grep("reads as missing", .f8_w(pool_arms(d, "study_id", "ps"))$w, value = TRUE),
                       fixed = TRUE))
    expect_identical(v23, refused_by_hand[k], info = paste("V2 / V3, triplet", k))
    expect_identical(named, v23, info = paste("pool_arms(), triplet", k))
  }
  # the split passes each row on as entered, and convert_df() checks it: the inverted interval is kept and not named
  r <- .f8_w(pool_arms(.f8_card(9 + h, 9 - h, 9), "study_id", "ps", method = "split"))
  expect_equal(c(r$value$mean_ci_lo_exp[2], r$value$mean_ci_up_exp[2]), c(9 + h, 9 - h), tolerance = 1e-12)
  expect_false(any(grepl("reads as missing", r$w, fixed = TRUE)))
})

test_that("aE-02: the error bars pool_arms(method = 'pool') cannot pool are named", {
  base <- function() {
    d <- data.frame(study_id = "S", ps = "exp", n_exp = c(40, 20), n_nexp = 50, plot_mean_exp = c(12, 9),
                    plot_mean_sd_lo_exp = c(7, NA), plot_mean_sd_up_exp = c(17, NA), plot_mean_se_lo_exp = NA_real_,
                    plot_mean_se_up_exp = NA_real_, plot_mean_nexp = 6, plot_mean_sd_lo_nexp = 0.5,
                    plot_mean_sd_up_nexp = 11.5)
    d
  }
  # an SD bar in arm A beside an SE bar in arm B (answer 1 of DECISIONS_A.md, B: not pooled), and beside no bar
  c1 <- base(); c1$plot_mean_se_lo_exp[2] <- 9 - 6 / sqrt(20); c1$plot_mean_se_up_exp[2] <- 9 + 6 / sqrt(20)
  c2 <- base()
  for (o in list(1:2, 2:1)) {
    for (cc in list(list(c1, TRUE), list(c2, FALSE))) {
      r <- .f8_w(pool_arms(cc[[1]][o, ], "study_id", "ps"))
      lost <- grep("cannot be pooled", r$w, value = TRUE, fixed = TRUE)
      expect_length(lost, 1L)
      for (b in c("plot_mean_sd_lo_exp", "plot_mean_sd_up_exp")) {
        expect_true(grepl(b, lost, fixed = TRUE), info = b)
        expect_true(is.na(r$value[[b]]), info = b)
      }
      for (b in c("plot_mean_se_lo_exp", "plot_mean_se_up_exp")) {
        expect_identical(grepl(b, lost, fixed = TRUE), cc[[2]], info = b)
      }
      expect_true(is.na(.f8_s(r$value, "md")$es_crude))
    }
  }
  # every arm an SD bar (3 / 15 gives arm B its SD of 6): pooled, md 5 and the SE of card 18, nothing named
  c3 <- base(); c3$plot_mean_sd_lo_exp[2] <- 3; c3$plot_mean_sd_up_exp[2] <- 15
  r <- .f8_w(pool_arms(c3, "study_id", "ps"))
  expect_false(any(grepl("cannot be pooled", r$w, fixed = TRUE)))
  s <- .f8_s(r$value, "md")
  expect_equal(c(s$es_crude, s$se_crude), c(5, .f8_md_se), tolerance = 1e-6)
})

test_that("aE-04: the page of pool_arms() says the rule of bF-06 as the code holds it", {
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  rd_f <- file.path(root, "man", "pool_arms.Rd"); news_f <- file.path(root, "NEWS.md")
  skip_if_not(file.exists(rd_f) && file.exists(news_f), "no sources in an installed package")
  rd <- paste(readLines(rd_f, warn = FALSE), collapse = " ")
  rd <- gsub("\\code{\\link[=convert_df]{convert_df()}}", "convert_df()", rd, fixed = TRUE)
  rd <- gsub("\\s+", " ", gsub("\\\\code\\{([^}]*)\\}", "\\1", rd))
  news <- gsub("\\s+", " ", paste(readLines(news_f, warn = FALSE, encoding = "UTF-8"), collapse = " "))
  # the page part re-pinned on 2026-12-02 (the help pages in the maintainer's style): same rules, shorter wording
  rule <- paste0("For the endpoint means, the baseline means and the mean changes, the arms can report different ",
                 "kinds of dispersion (an SD, an SE or a confidence interval). When every arm reports one, the SD of ",
                 "each arm is computed from what it reports (as in convert_df())")
  ci_only <- "When every arm reports only a confidence interval for a mean, the intervals are set to NA because they cannot be pooled"
  refused <- paste0("An interval that is inverted or does not contain its mean is treated as missing (as in the input ",
                    "checks of convert_df())")
  for (t in c(rule, ci_only, refused)) {
    expect_true(grepl(t, rd, fixed = TRUE), info = substr(t, 1, 40))
    expect_false(grepl("[;:]", t))   # the rules of the public pages: no semicolon, no colon in running text
  }
  expect_false(grepl("When one arm gives an SD and another arm gives an SE or a confidence interval", rd, fixed = TRUE))
  expect_false(grepl("Confidence intervals and paired statistics are set to NA", rd, fixed = TRUE))
  # re-pinned on 2026-12-03 (the maintainer: NEWS in the style of 2.0.0, a few short lines per version): the
  # detailed sentence pinned here left NEWS, the false wording stays absent
  expect_false(grepl("pools an arm reported with an SD and an arm reported with an SE", news, fixed = TRUE))
  # and the code does what the page says: an arm with an SE beside an arm with an interval, no SD, is pooled
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(40, 20), n_nexp = 50, mean_exp = c(12, 9),
                  mean_se_exp = c(5 / sqrt(40), NA), mean_ci_lo_exp = c(NA, 9 - qt(0.975, 19) * 6 / sqrt(20)),
                  mean_ci_up_exp = c(NA, 9 + qt(0.975, 19) * 6 / sqrt(20)), mean_nexp = 6, mean_sd_nexp = 5.5)
  r <- .f8_w(pool_arms(d, "study_id", "ps"))
  expect_equal(r$value$mean_sd_exp, .f8_S, tolerance = 1e-8)
  expect_equal(unlist(.f8_s(r$value, "md")[c("es_crude", "se_crude")], use.names = FALSE), c(5, .f8_md_se),
               tolerance = 1e-6)
})

test_that("aM-01: the band of the twin is the larger of the two tolerances, not their product", {
  # Row 23 of the grid of cA-03 (seed 1901): 118 / 43, endpoints 55.4 / 47.7, the SE of the exposed group 10.6 /
  # sqrt(118) = 0.98 entered as its SD, the review's md 7.7 [4.1, 11.3] right. Value SE 7.2 / 3.92 = 1.8368, twin
  # (means_sd read with 0.98) sqrt(0.98^2 / 118 + 9.5^2 / 43) = 1.4515, ratio 1.2654: inside the product 1.25 x
  # qt(.975, 42) / qnorm(.975) = 1.2871, outside the larger of the two, 1.25 from 7 per group
  ratio <- (11.3 - 4.1) / (2 * qnorm(0.975)) / sqrt(0.98^2 / 118 + 9.5^2 / 43)
  expect_equal(round(ratio, 4), 1.2654)
  expect_gt(ratio, max(1.25, qt(0.975, 42) / qnorm(0.975)))
  expect_lt(ratio, 1.25 * qt(0.975, 42) / qnorm(0.975))
  r23 <- data.frame(study_id = "s023", n_exp = 118, n_nexp = 43, mean_exp = 55.4, mean_nexp = 47.7, mean_sd_exp = 0.98,
                    mean_sd_nexp = 9.5, mean_pre_exp = 49.9, mean_pre_nexp = 46.2, mean_pre_sd_exp = 10,
                    mean_pre_sd_nexp = 10.5, user_es_crude = 7.7, user_ci_lo_crude = 4.1, user_ci_up_crude = 11.3,
                    user_es_original_measure_crude = "md")
  end_only <- r23[, setdiff(names(r23), c("mean_pre_exp", "mean_pre_nexp", "mean_pre_sd_exp", "mean_pre_sd_nexp"))]
  for (m in c("g", "d")) for (dd in list(r23, end_only)) {
    f <- .f8_f(dd, m)
    # the value is compared with means_sd, which the wrong SD makes wrong, and an alert names it
    expect_true(.f8_names_value(f), info = m)
    expect_false(grepl("Entered value converted", f, fixed = TRUE), info = m)
  }
  for (m in c("r", "or")) expect_true(.f8_names_value(.f8_f(r23, m)), info = m)
  # 3 per group: a correct md printed with its Welch interval (6.5 [-14.1, 27.1], SDs 7.5 / 10), ratio 1.456 between
  # 1.25 and qt(.975, 2) / qnorm(.975) = 2.195, is still represented by means_sd: the note of bA-02, no alert on it
  t3 <- data.frame(study_id = "s3", n_exp = 3, n_nexp = 3, mean_exp = 64.8, mean_nexp = 58.3, mean_sd_exp = 7.5,
                   mean_sd_nexp = 10, mean_pre_exp = 52.7, mean_pre_nexp = 59, mean_pre_sd_exp = 3.4, mean_pre_sd_nexp = 4.7,
                   user_es_crude = 6.5, user_ci_lo_crude = -14.1, user_ci_up_crude = 27.1,
                   user_es_original_measure_crude = "md")
  r3 <- (27.1 + 14.1) / (2 * qnorm(0.975)) / sqrt(7.5^2 / 3 + 10^2 / 3)
  expect_gt(r3, 1.25)
  expect_lt(r3, max(1.25, qt(0.975, 2) / qnorm(0.975)))
  for (m in c("g", "d")) {
    f <- .f8_f(t3, m)
    expect_true(grepl(paste0("[INFO] Entered value converted to ", m, " = "), f, fixed = TRUE), info = m)
    expect_false(.f8_names_value(f), info = m)
  }
})

test_that("aD-03: the completers' sentence says 'all participants assessed at baseline', under mdw as under morris_dz", {
  # one group, n 100, 50.3 -> 52.1 (1.8), baseline SD 10: the SE of the baseline mean is 1, twice it 2
  e <- data.frame(study_id = "w", n_exp = 100, mean_pre_exp = 50.3, mean_pre_sd_exp = 10, mean_exp = 52.1,
                  mean_sd_exp = 10.5, user_es_crude = 3.6, user_ci_lo_crude = 2.2, user_ci_up_crude = 5,
                  user_es_original_measure_crude = "mdw")
  expect_lt(abs(3.6 - 1.8), 2 * 10 / sqrt(100))
  expect_gt(abs(4.1 - 1.8), 2 * 10 / sqrt(100))
  f <- .f8_f(e, "mdw")
  expect_match(f, paste0("[UNUSUAL] Mean change differs from the pre/post means: 3.6 against 1.8 - a change of the ",
                         "completers beside the baseline mean of all participants assessed at baseline, or a change estimated by a ",
                         "model (least-squares mean), gives such a gap, ",
                         "check which participants each value describes"), fixed = TRUE)
  expect_false(grepl("randomised", f, fixed = TRUE))
  f2 <- .f8_f(transform(e, user_es_crude = 4.1, user_ci_lo_crude = 2.7, user_ci_up_crude = 5.5), "mdw")
  expect_match(f2, "[DISCORDANT] Mean change differs from the pre/post means: 4.1 against 1.8", fixed = TRUE)
  expect_false(grepl("[UNUSUAL] Mean change differs", f2, fixed = TRUE))
})
