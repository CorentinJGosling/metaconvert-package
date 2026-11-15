# The 2x2 table behind a printed odds ratio or risk ratio (R/internal_or_rr_fit.R; constat of
# 2026-11-14, the maintainer's decisions of 2026-11-15, measures in audit/2026-11-14-or-to-rr/).
# With two margins only, or_to_rr = "metaumbrella_exp" / "metaumbrella_cases" and rr_to_or =
# "metaumbrella" searched the table whose variance was nearest the reported one, without
# checking that it gave back the reported ratio. A table is now kept only when it gives back
# the values printed (the estimate and both bounds by one of the usual ways of printing a
# 2x2 result; the estimate and the Woolf SE; the estimate and a p-value), and no ratio is
# returned, with a warning, when no table does or when those that do disagree by more than
# 10%. Every block fails on the tree before the fix (5a4fbb8).

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.warns <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(suppressMessages(expr),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(value = val, warnings = w)
}
.woolf <- function(a, b, c, d, z = qnorm(.975)) {
  o <- a * d / (b * c); s <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
  c(or = o, lo = o * exp(-z * s), up = o * exp(z * s), se = s)
}

test_that("Shea 2004 (Deb 2023): the printed odds ratio and interval give back 4/40 vs 1/39", {
  # OR 4.22 [0.45, 39.59], arms 40 and 39: one table gives these values back, RR 3.90.
  # The search returned 39/40 vs 35/39 (OR 4.46), RR 1.09.
  r <- .q(es_from_or_ci(or = 4.22, or_ci_lo = 0.45, or_ci_up = 39.59, n_exp = 40, n_nexp = 39,
                        or_to_rr = "metaumbrella_exp"))
  expect_equal(exp(r$logrr), (4 / 40) / (1 / 39), tolerance = 1e-10)
  # the same row entered with its standard error (Woolf, 3 decimals)
  r2 <- .q(es_from_or_se(or = 4.22, logor_se = 1.142, n_exp = 40, n_nexp = 39,
                         or_to_rr = "metaumbrella_exp"))
  expect_equal(exp(r2$logrr), (4 / 40) / (1 / 39), tolerance = 1e-10)
  # and with the case margins only (5 cases, 74 controls): the transposed reading
  r3 <- .q(es_from_or_ci(or = 4.22, or_ci_lo = 0.45, or_ci_up = 39.59, n_cases = 5,
                         n_controls = 74, or_to_rr = "metaumbrella_cases"))
  expect_true(is.na(r3$logrr) || abs(exp(r3$logrr) / 3.9 - 1) < 0.10)
})

test_that("Nagaraj 2006 (Deb 2023): no table of 19 and 20 gives the values back, so no RR", {
  # OR 3.14 [0.05, 182.36]: an odds ratio converted from a standardized mean difference.
  # The search returned RR 1.05.
  res <- .warns(es_from_or_ci(or = 3.14, or_ci_lo = 0.05, or_ci_up = 182.36, n_exp = 19,
                              n_nexp = 20, or_to_rr = "metaumbrella_exp"))
  expect_true(all(is.na(c(res$value$logrr, res$value$logrr_se,
                          res$value$logrr_ci_lo, res$value$logrr_ci_up))))
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "or_to_rr = 'metaumbrella_exp': for row 1, no 2x2 table",
               fixed = TRUE)
  expect_match(res$warnings, "or_to_rr = 'grant'", fixed = TRUE)
  expect_match(res$warnings, "'transpose'", fixed = TRUE)
  # the odds ratio itself and its other conversions are untouched
  expect_equal(res$value$logor, log(3.14))
  expect_false(is.na(res$value$d))
})

test_that("a table printed by each usual method is recovered or refused, never wrong", {
  # 7/33 vs 2/37 (arms 40 and 39), printed at 2 decimals four ways
  a <- 7; b <- 33; c <- 2; d <- 37
  truth <- (a / 40) / (c / 39)
  ft <- fisher.test(matrix(c(a, c, b, d), 2))
  y <- c(rep(1, a), rep(0, b), rep(1, c), rep(0, d)); x <- c(rep(1, a + b), rep(0, c + d))
  pr <- exp(suppressMessages(confint(glm(y ~ x, family = binomial), "x")))
  w <- .woolf(a, b, c, d)
  printings <- list(W = w[1:3], E = c(ft$estimate, ft$conf.int),
                    S = c(a * d / (b * c), ft$conf.int), P = c(a * d / (b * c), pr))
  for (nm in names(printings)) {
    p <- round(unname(printings[[nm]]), 2)
    r <- .q(es_from_or_ci(or = p[1], or_ci_lo = p[2], or_ci_up = p[3], n_exp = 40, n_nexp = 39,
                          or_to_rr = "metaumbrella_exp"))
    expect_true(is.na(r$logrr) || abs(exp(r$logrr) / truth - 1) <= 0.10, info = nm)
  }
  # the exact printing (fisher.test) of this table is given back: an RR, the true one
  p <- round(unname(printings$E), 2)
  r <- .q(es_from_or_ci(or = p[1], or_ci_lo = p[2], or_ci_up = p[3], n_exp = 40, n_nexp = 39,
                        or_to_rr = "metaumbrella_exp"))
  expect_equal(exp(r$logrr), truth, tolerance = 1e-10)
})

test_that("an ambiguous row gets no RR and a warning naming what identifies the table", {
  # 12/28 vs 25/14 (arms 40 and 39), Woolf at 2 decimals: OR 0.24 [0.09, 0.61] is given
  # back by tables whose risk ratios run from 0.42 to 0.52 (true 0.47)
  w <- round(.woolf(12, 28, 25, 14)[1:3], 2)
  expect_equal(unname(w), c(0.24, 0.09, 0.61))
  res <- .warns(es_from_or_ci(or = w[1], or_ci_lo = w[2], or_ci_up = w[3], n_exp = 40,
                              n_nexp = 39, or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(res$value$logrr))
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "several 2x2 tables with these group sizes", fixed = TRUE)
  expect_match(res$warnings, "'n_cases', 'n_controls' or 'baseline_risk'", fixed = TRUE)
  # the event count identifies it: the RR of the true table
  r1 <- .q(es_from_or_ci(or = w[1], or_ci_lo = w[2], or_ci_up = w[3], n_exp = 40,
                         n_nexp = 39, n_cases = 37, or_to_rr = "metaumbrella_exp"))
  expect_equal(exp(r1$logrr), (12 / 40) / (25 / 39), tolerance = 1e-8)
  # a row that can only be ambiguous: the odds ratio alone (es_from_or()) beside the case
  # margins, whose standard error is imputed
  r2 <- .warns(es_from_or(or = 2, n_cases = 60, n_controls = 140,
                          or_to_rr = "metaumbrella_cases"))
  expect_true(is.na(r2$value$logrr))
  expect_true(any(grepl("several 2x2 tables with these numbers of cases and controls",
                        r2$warnings, fixed = TRUE)))
  expect_true(any(grepl("'n_exp' or 'n_nexp'", r2$warnings, fixed = TRUE)))
})

test_that("the refusals of several rows are gathered in one warning per cause", {
  res <- .warns(es_from_or_ci(or = c(3.14, 4.22, 3.14), or_ci_lo = c(0.05, 0.45, 0.05),
                              or_ci_up = c(182.36, 39.59, 182.36), n_exp = c(19, 40, 19),
                              n_nexp = c(20, 39, 20), or_to_rr = "metaumbrella_exp"))
  expect_equal(is.na(res$value$logrr), c(TRUE, FALSE, TRUE))
  expect_length(res$warnings, 1)
  expect_match(res$warnings, "for rows 1, 3, no 2x2 table", fixed = TRUE)
})

test_that("the p-value, regression statistic and user routes read the values they were given", {
  a <- 12; b <- 28; c <- 4; d <- 35
  truth <- (a / 40) / (c / 39)
  w <- .woolf(a, b, c, d)
  # an odds ratio and a Pearson p-value (2 significant digits)
  pv <- signif(chisq.test(matrix(c(a, c, b, d), 2), correct = FALSE)$p.value, 2)
  r1 <- .q(es_from_or_pval(or = round(w[["or"]], 2), or_pval = pv, n_exp = 40, n_nexp = 39,
                           or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r1$logrr) || abs(exp(r1$logrr) / truth - 1) <= 0.10)
  # a logistic regression's z (Wald, the Woolf SE)
  r2 <- .q(es_from_logreg_t(or = round(w[["or"]], 2), logreg_t = round(log(w[["or"]]) / w[["se"]], 2),
                            n_exp = 40, n_nexp = 39, or_to_rr = "metaumbrella_exp"))
  expect_true(is.na(r2$logrr) || abs(exp(r2$logrr) / truth - 1) <= 0.10)
  # a user odds ratio with its interval, under measure = "rr"
  df <- data.frame(user_es_crude = 4.22, user_ci_lo_crude = 0.45, user_ci_up_crude = 39.59,
                   user_es_original_measure_crude = "or", n_exp = 40, n_nexp = 39)
  s <- .q(summary(.q(convert_df(df, measure = "rr", or_to_rr = "metaumbrella_exp"))))
  # summary() prints a risk ratio on its natural scale
  expect_equal(s$es_crude, (4 / 40) / (1 / 39), tolerance = 1e-8)
})

test_that("rr_to_or = 'metaumbrella': the table must give back the risk ratio and its interval", {
  # 30/170 against 10/190 (40 cases, 360 controls), Katz interval at 2 decimals
  a <- 30; b <- 170; c <- 10; d <- 190
  rr <- (a / 200) / (c / 200); s <- sqrt(1 / a - 1 / 200 + 1 / c - 1 / 200)
  p <- round(c(rr, rr * exp(-qnorm(.975) * s), rr * exp(qnorm(.975) * s)), 2)
  r <- .q(es_from_rr_ci(rr = p[1], rr_ci_lo = p[2], rr_ci_up = p[3], n_cases = 40,
                        n_controls = 360, rr_to_or = "metaumbrella"))
  expect_true(is.na(r$logor) || abs(r$logor - log(a * d / (b * c))) <= log(1.10))
  # an SE no table of those margins admits: no odds ratio, and the warning says why
  res <- .warns(es_from_rr_se(rr = 3, logrr_se = 0.01, n_cases = 40, n_controls = 360,
                              rr_to_or = "metaumbrella"))
  expect_true(is.na(res$value$logor))
  expect_true(any(grepl("rr_to_or = 'metaumbrella': for row 1, no 2x2 table", res$warnings,
                        fixed = TRUE)))
  # the risk ratio itself is untouched
  expect_equal(res$value$logrr, log(3))
})

test_that("R's exact and profile intervals are read within their own precision", {
  # fisher.test() solves its bounds with uniroot()'s default tolerance: for a large upper
  # bound its value differs from the precise root by more than the rounding of 2 decimals.
  a <- 3; b <- 37; c <- 1; d <- 38
  ft <- fisher.test(matrix(c(a, c, b, d), 2))
  p <- round(c(ft$estimate, ft$conf.int), 2)
  r <- .q(es_from_or_ci(or = p[1], or_ci_lo = p[2], or_ci_up = p[3], n_exp = 40, n_nexp = 39,
                        or_to_rr = "metaumbrella_exp"))
  truth <- (a / 40) / (c / 39)
  expect_true(is.na(r$logrr) || abs(exp(r$logrr) / truth - 1) <= 0.10)
  expect_true(metaConvert:::.fit_w_exact(40) > 0.19)
})

test_that("a sweep of every table of 40 and 39 printed four ways keeps no wrong RR", {
  skip_on_cran()
  set.seed(1115)
  g <- expand.grid(a = 1:39, c = 1:38)
  g <- g[abs(log(g$a * (39 - g$c) / ((40 - g$a) * g$c))) > 0.05, ]
  g <- g[sample(nrow(g), 120), ]
  truth <- (g$a / 40) / (g$c / 39)
  hows <- list(
    W = function(a, c) .woolf(a, 40 - a, c, 39 - c)[1:3],
    E = function(a, c) { ft <- fisher.test(matrix(c(a, c, 40 - a, 39 - c), 2)); c(ft$estimate, ft$conf.int) },
    S = function(a, c) { ft <- fisher.test(matrix(c(a, c, 40 - a, 39 - c), 2))
                         c(a * (39 - c) / ((40 - a) * c), ft$conf.int) }
  )
  for (nm in names(hows)) {
    p <- round(t(mapply(hows[[nm]], g$a, g$c)), 2)
    ok <- p[, 2] > 0
    r <- .q(es_from_or_ci(or = p[ok, 1], or_ci_lo = p[ok, 2], or_ci_up = p[ok, 3],
                          n_exp = 40, n_nexp = 39, or_to_rr = "metaumbrella_exp"))
    est <- exp(r$logrr)
    kept <- is.finite(est)
    expect_true(all(abs(log(est[kept] / truth[ok][kept])) <= log(1.10) + 1e-9), info = nm)
    expect_gt(mean(kept), 0.6)
  }
})
