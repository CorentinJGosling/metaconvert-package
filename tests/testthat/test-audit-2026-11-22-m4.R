## Third correction round of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large/fix3), corrector M4:
## pool_arms(). One block per finding of the verification of the QH answers (verif2/RAPPORT.md, ids "f"):
## fB-04 (a group size read from n_sample before the split, and before the pooling), fB-05 (the warning on
## sizes of 0 or fewer says the size the 2x2 cells give), fB-01 (pool_arms() reads the rule of a group
## without spread, .flat_arm(), whose every given quantile must have one value) and fB-02 (the help page
## says that rule). Every block fails or errors on verif2/tree_qh (fix3/M4/proof_pre.txt) unless it says
## it is a guard pin. The expected values are computed here without pool_arms(): Hedges' g by hand with
## the exact J, the SE of r as (1 - r^2) / sqrt(n - 1), the Cochrane composite of Table 6.5.a by hand,
## risk ratios from the 2x2 cells by hand.
skip_on_cran()

.m4_q <- function(expr) suppressMessages(suppressWarnings(expr))
.m4_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
.m4_sum <- function(x, measure = "g") .m4_q(summary(.m4_q(convert_df(x, measure = measure, verbose = FALSE))))
.m4_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
# Hedges' g and its SE from two arms with the pooled SD (Borenstein's variance), by hand
.m4_g <- function(m1, s1, n1, m2, s2, n2) {
  df <- n1 + n2 - 2
  sp <- sqrt(((n1 - 1) * s1^2 + (n2 - 1) * s2^2) / df)
  d <- (m1 - m2) / sp
  c(g = .m4_J(df) * d, se = .m4_J(df) * sqrt(1 / n1 + 1 / n2 + d^2 / (2 * (n1 + n2))))
}

test_that("fB-04: under split, a row that gives n_sample and one group size is read as convert_df() reads it before the division", {
  # (i) the shared arm given (n_nexp = 40) with each comparison's total, n_exp blank
  d1 <- data.frame(study_id = "S", ps = "exp", n_nexp = 40, n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  r1 <- .m4_warns(pool_arms(d1, "study_id", "ps", method = "split"))
  expect_equal(r1$value$n_exp, c(20, 25))
  expect_equal(r1$value$n_nexp, c(20, 20))
  expect_equal(r1$value$n_sample, c(40, 45))
  expect_false(any(grepl("n_sample", r1$w, fixed = TRUE)))
  g_hand <- c(0.5 * .m4_J(38), 0.3 * .m4_J(43))
  expect_equal(g_hand, c(0.490055, 0.294732), tolerance = 1e-6)
  s1 <- .m4_sum(r1$value)
  expect_equal(s1$es_crude, g_hand, tolerance = 1e-10)
  expect_equal(s1$se_crude, .m4_J(c(38, 43)) * sqrt(1 / c(20, 25) + 1 / 20 + c(0.5, 0.3)^2 / (2 * c(40, 45))),
               tolerance = 1e-10)
  # (ii) the arm of the side with several arms given, the shared arm blank: the same rows
  d2 <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25), n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  r2 <- .m4_warns(pool_arms(d2, "study_id", "ps", method = "split"))
  expect_equal(r2$value$n_nexp, c(20, 20))
  expect_equal(r2$value$n_sample, c(40, 45))
  expect_equal(.m4_sum(r2$value)$es_crude, g_hand, tolerance = 1e-10)
  # (iii) a correlation: its SE at the divided totals 40 and 45
  d3 <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25), n_sample = c(60, 65), pearson_r = c(0.3, 0.2))
  s3 <- .m4_sum(.m4_q(pool_arms(d3, "study_id", "ps", method = "split")), "r")
  expect_equal(s3$es_crude, c(0.3, 0.2))
  expect_equal(s3$se_crude, c((1 - 0.3^2) / sqrt(39), (1 - 0.2^2) / sqrt(44)), tolerance = 1e-10)
  expect_equal(s3$se_crude, c(0.145717, 0.144725), tolerance = 1e-5)
  # means and SDs (the 03 replay): the shared arm of 50 - 20 = 30 divided in two
  dm <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25), n_sample = c(50, 55), mean_exp = c(12, 14),
                   mean_sd_exp = c(3, 4), mean_nexp = 10, mean_sd_nexp = 3.5)
  rm <- .m4_q(pool_arms(dm, "study_id", "ps", method = "split"))
  expect_equal(rm$n_nexp, c(15, 15))
  expect_equal(.m4_sum(rm)$es_crude, c(.m4_g(12, 3, 20, 10, 3.5, 15)[["g"]], .m4_g(14, 4, 25, 10, 3.5, 15)[["g"]]),
               tolerance = 1e-10)
  # the neighbours: n_sample equal to the group given or smaller gives no other group, and the total that
  # cannot be rebuilt is named; one more than the group gives a group of 1, as .fill_arms() reads it
  dn <- data.frame(study_id = "S", ps = "exp", n_nexp = 40, n_sample = c(40, 41), cohen_d = c(0.5, 0.3))
  rn <- .m4_warns(pool_arms(dn, "study_id", "ps", method = "split"))
  expect_equal(rn$value$n_exp, c(NA, 1))
  expect_equal(rn$value$n_sample, c(NA, 21))
  expect_true(any(grepl("row 1 ('n_sample' = 40 beside a group of 40)", rn$w, fixed = TRUE) &
                    grepl("so 'n_sample' was set to NA there", rn$w, fixed = TRUE)))
  expect_false(any(grepl("row 2 ('n_sample'", rn$w, fixed = TRUE)))
  sn <- .m4_sum(rn$value)
  expect_true(is.na(sn$es_crude[1]))
  expect_equal(sn$es_crude[2], 0.3 * .m4_J(19), tolerance = 1e-10)
  ds <- data.frame(study_id = "S", ps = "exp", n_nexp = 40, n_sample = c(30, 65), cohen_d = c(0.5, 0.3))
  rs <- .m4_warns(pool_arms(ds, "study_id", "ps", method = "split"))
  expect_equal(rs$value$n_exp, c(NA, 25))
  expect_true(any(grepl("row 1 ('n_sample' = 30 beside a group of 40)", rs$w, fixed = TRUE)))
  # n_sample alone: nothing divided, and said
  da <- data.frame(study_id = "S", ps = "exp", n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  ra <- .m4_warns(pool_arms(da, "study_id", "ps", method = "split"))
  expect_equal(ra$value$n_sample, c(NA_real_, NA_real_))
  expect_true(any(grepl("row 1 ('n_sample' = 60, no group size), row 2 ('n_sample' = 65, no group size) do not give them",
                        ra$w, fixed = TRUE)))
  # an arm whose two 2x2 cells give its size is not read from n_sample (convert_df() derives it from
  # the cells first): row 2's cells give 25 where n_sample 80 minus 40 would give 40
  dc <- data.frame(study_id = "S", ps = "exp", n_cases_exp = c(10, 5), n_controls_exp = c(20, 20), n_nexp = 40,
                   n_cases_nexp = 8, n_controls_nexp = 32, n_sample = c(70, 80))
  rc <- .m4_warns(pool_arms(dc, "study_id", "ps", method = "split"))
  expect_true(is.null(rc$value$n_exp) || all(is.na(rc$value$n_exp)))
  expect_false(any(grepl("n_sample", rc$w, fixed = TRUE)))
  expect_equal(.m4_sum(rc$value, "rr")$es_crude, c((10 / 30) / (4 / 20), (5 / 25) / (4 / 20)), tolerance = 1e-10)
})

test_that("fB-04 (pool): the pooling reads a group size from n_sample the same way", {
  dm <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 25), n_sample = c(50, 55), mean_exp = c(12, 14),
                   mean_sd_exp = c(3, 4), mean_nexp = 10, mean_sd_nexp = 3.5)
  p <- .m4_q(pool_arms(dm, "study_id", "ps", method = "pool"))
  expect_equal(c(p$n_exp, p$n_nexp, p$n_sample), c(45, 30, 75))
  N <- 45; M <- (20 * 12 + 25 * 14) / N
  S <- sqrt(((20 - 1) * 3^2 + (25 - 1) * 4^2 + 20 * 25 / N * (12 - 14)^2) / (N - 1))
  g <- .m4_g(M, S, 45, 10, 3.5, 30)
  expect_equal(g[["g"]], 0.851416, tolerance = 1e-6)
  s <- .m4_sum(p)
  expect_equal(s$es_crude, g[["g"]], tolerance = 1e-10)
  expect_equal(s$se_crude, g[["se"]], tolerance = 1e-10)
  # the shared arm given, the other group read from n_sample on each row
  d1 <- data.frame(study_id = "S", ps = "exp", n_nexp = 40, n_sample = c(60, 65), mean_exp = c(12, 14),
                   mean_sd_exp = c(3, 4), mean_nexp = 10, mean_sd_nexp = 3.5)
  p1 <- .m4_q(pool_arms(d1, "study_id", "ps", method = "pool"))
  expect_equal(c(p1$n_exp, p1$n_nexp, p1$n_sample), c(45, 40, 85))
  expect_equal(.m4_sum(p1)$es_crude, .m4_g(M, S, 45, 10, 3.5, 40)[["g"]], tolerance = 1e-10)
  # a total that gives no shared arm (not larger than the arm given): the pooled row has none, and the
  # warning names n_sample among the columns set to NA, as the split names it
  d0 <- dm; d0$n_sample <- c(20, 25)
  r0 <- .m4_warns(pool_arms(d0, "study_id", "ps", method = "pool"))
  expect_true(is.na(r0$value$n_sample))
  expect_true(any(grepl("cannot be pooled and were set to NA", r0$w, fixed = TRUE) &
                    grepl("n_sample", r0$w, fixed = TRUE)))
  # a total the pooled row's 2x2 cells rebuild in convert_df() is not named
  dc <- data.frame(study_id = "S", ps = "exp", n_cases_exp = c(10, 5), n_controls_exp = c(20, 20),
                   n_cases_nexp = 8, n_controls_nexp = 32, n_sample = c(70, 65))
  rc <- .m4_warns(pool_arms(dc, "study_id", "ps", method = "pool"))
  expect_false(any(grepl("n_sample", rc$w, fixed = TRUE)))
  expect_equal(.m4_sum(rc$value, "rr")$es_crude, (15 / 55) / (8 / 40), tolerance = 1e-10)
})

test_that("fB-05: the warning on sizes of 0 or fewer says the size the 2x2 cells or n_sample give", {
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(30, 0), n_cases_exp = c(10, 5), n_controls_exp = c(20, 20),
                  n_nexp = 40, n_cases_nexp = 8, n_controls_nexp = 32)
  rp <- .m4_warns(pool_arms(d, "study_id", "ps", method = "pool"))
  wp <- grep("Sample sizes of 0 or fewer", rp$w, value = TRUE)
  expect_length(wp, 1)
  expect_false(grepl("pooled as an arm that does not report its size", wp, fixed = TRUE))
  expect_true(grepl("On the side with several arms, the arm of row 2 (25) is pooled with the size its two 2x2 cells give.",
                    wp, fixed = TRUE))
  # what the text says is what is done: the composite arm of 30 + 25
  expect_equal(rp$value$n_exp, 55)
  expect_equal(.m4_sum(rp$value, "rr")$es_crude, (15 / 55) / (8 / 40), tolerance = 1e-10)
  rs <- .m4_warns(pool_arms(d, "study_id", "ps", method = "split"))
  ws <- grep("Sample sizes of 0 or fewer", rs$w, value = TRUE)
  expect_false(grepl("keeps no size", ws, fixed = TRUE))
  expect_true(grepl("On the side with several arms, convert_df() takes the size of the arm of row 2 (25) from its two 2x2 cells.",
                    ws, fixed = TRUE))
  expect_equal(.m4_sum(rs$value, "rr")$es_crude[2], (5 / 25) / (4 / 20), tolerance = 1e-10)
  # the shared arm read as missing on every row, its 2x2 cells given: the split divides them and
  # convert_df() takes the size from them, the pooled row takes them from the rows that give them
  dn <- data.frame(study_id = "S", ps = "exp", n_exp = c(40, 40), n_cases_exp = c(12, 9), n_controls_exp = c(28, 31),
                   n_nexp = c(0, -3), n_cases_nexp = 8, n_controls_nexp = 32)
  rns <- .m4_warns(pool_arms(dn, "study_id", "ps", method = "split"))
  wns <- grep("Sample sizes of 0 or fewer", rns$w, value = TRUE)
  expect_false(grepl("keeps no size", wns, fixed = TRUE))
  expect_true(grepl("has no size of its own on these rows ('n_nexp' of row 1, 'n_nexp' of row 2), and convert_df() takes its size from the 2x2 cells that the split divides.",
                    wns, fixed = TRUE))
  expect_equal(.m4_sum(rns$value, "rr")$es_crude, c((12 / 40) / (4 / 20), (9 / 40) / (4 / 20)), tolerance = 1e-10)
  rnp <- .m4_warns(pool_arms(dn, "study_id", "ps", method = "pool"))
  wnp <- grep("Sample sizes of 0 or fewer", rnp$w, value = TRUE)
  expect_false(grepl("so that arm has none", wnp, fixed = TRUE))
  expect_true(grepl("so convert_df() takes the size of that arm from the 2x2 cells of the pooled row (40).", wnp, fixed = TRUE))
  expect_equal(.m4_sum(rnp$value, "rr")$es_crude, (21 / 80) / (8 / 40), tolerance = 1e-10)
  # an arm of 0 on a row that gives n_sample: read from it (fB-04), and said
  do <- data.frame(study_id = "S", ps = "exp", n_exp = c(20, 0), n_nexp = 40, n_sample = c(60, 65), cohen_d = c(0.5, 0.3))
  ro <- .m4_warns(pool_arms(do, "study_id", "ps", method = "split"))
  wo <- grep("Sample sizes of 0 or fewer", ro$w, value = TRUE)
  # re-pinned in the fourth round (eE-03): the sentence no longer says "as convert_df() reads the row",
  # which the routes of the means, medians, pre/post means and changes do not
  expect_true(grepl("read as 'n_sample' minus the size of the other group ('n_exp' = 25 on row 2).",
                    wo, fixed = TRUE))
  expect_false(grepl("as convert_df() reads the row", wo, fixed = TRUE))
  expect_false(grepl("keeps no size", wo, fixed = TRUE))
  expect_equal(.m4_sum(ro$value)$es_crude, c(0.5 * .m4_J(38), 0.3 * .m4_J(43)), tolerance = 1e-10)
  # without cells nor a total, the sentence of an arm without a size stays
  dz <- data.frame(study_id = "S", ps = "exp", n_exp = c(0, 25), mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5),
                   n_nexp = 30, mean_nexp = 10, mean_sd_nexp = 3.2)
  rz <- .m4_warns(pool_arms(dz, "study_id", "ps", method = "pool"))
  expect_true(any(grepl("An arm of the side with several arms is pooled as an arm that does not report its size.",
                        rz$w, fixed = TRUE)))
  expect_true(is.na(rz$value$n_exp))
})

# the mean and the SD the five numbers 0 / 0 / 0 / 0 / 12 give at n = 50, by hand: Luo et al. (2018),
# w1 = 2.2 / (2.2 + n^0.75) on the mid-range, w2 = 0.7 - 0.72 / n^0.55 on the mid-quartile range, and the
# SD of Wan et al. (2014), the mean of range / xi(n) and IQR / eta(Q), xi(n) the expected range of n
# normal values by integration, printed to 3 decimals as in their Table 1
.m4_xi <- function(n) 2 * integrate(function(x) x * n * dnorm(x) * pnorm(x)^(n - 1), -Inf, Inf)$value
.m4_five_0_12 <- function() {
  w1 <- 2.2 / (2.2 + 50^0.75); w2 <- 0.7 - 0.72 / 50^0.55
  c(mean = w1 * (0 + 12) / 2 + w2 * (0 + 0) / 2 + (1 - w1 - w2) * 0, sd = ((12 - 0) / round(.m4_xi(50), 3) + 0) / 2)
}

test_that("fB-01: pool_arms() reads an arm as without spread only when every quantile it gives has one value", {
  h <- .m4_five_0_12()
  expect_equal(unname(h), c(0.62848, 1.33393), tolerance = 1e-5)
  # an SD of 0 entered beside equal quartiles and a range of 0 to 12 is no group without spread: read
  # as missing and named, and the arm, left with neither a mean nor an SD, is converted by its five numbers
  d <- data.frame(study_id = "S", ps = "exp", n_exp = c(50, 40), mean_sd_exp = c(0, 1.4), mean_exp = c(NA, 2),
                  q1_exp = c(0, NA), med_exp = c(0, NA), q3_exp = c(0, NA), min_exp = c(0, NA), max_exp = c(12, NA),
                  n_nexp = 50, mean_nexp = 1.2, mean_sd_nexp = 1.5)
  rs <- .m4_warns(pool_arms(d, "study_id", "ps", method = "split"))
  expect_true(any(grepl("Values that convert_df() reads as missing", rs$w, fixed = TRUE) &
                    grepl("'mean_sd_exp' = 0 (row 1)", rs$w, fixed = TRUE)))
  expect_equal(c(rs$value$mean_exp[1], rs$value$mean_sd_exp[1]), unname(h), tolerance = 1e-10)
  ss <- .m4_sum(rs$value)
  expect_equal(ss$es_crude[1], .m4_g(h[["mean"]], h[["sd"]], 50, 1.2, 1.5, 25)[["g"]], tolerance = 1e-10)
  rp <- .m4_warns(pool_arms(d, "study_id", "ps", method = "pool"))
  expect_true(any(grepl("'mean_sd_exp' = 0 (row 1)", rp$w, fixed = TRUE)))
  N <- 90; M <- (50 * h[["mean"]] + 40 * 2) / N
  S <- sqrt((49 * h[["sd"]]^2 + 39 * 1.4^2 + 50 * 40 / N * (h[["mean"]] - 2)^2) / (N - 1))
  expect_equal(.m4_sum(rp$value)$es_crude, .m4_g(M, S, 90, 1.2, 1.5, 50)[["g"]], tolerance = 1e-10)
  # equal quartiles out of order beside a minimum above them (q1 = q3 = 0, min 1): not without spread
  du <- d; du$min_exp <- c(1, NA); du$max_exp <- c(NA, NA)
  ru <- .m4_warns(pool_arms(du, "study_id", "ps", method = "split"))
  expect_true(any(grepl("'mean_sd_exp' = 0 (row 1)", ru$w, fixed = TRUE)))
  expect_true(is.na(ru$value$mean_sd_exp[1]))
  # the guard pins of a group without spread (gE-07, Q-L2-1): equal quartiles with nothing wider beside
  # them, or every quantile at one value, keep the SD of 0 and the quantiles beside it
  for (rng in list(c(NA, NA), c(0, 0))) {
    df0 <- d; df0$mean_exp <- c(0, 2); df0$min_exp <- c(rng[1], NA); df0$max_exp <- c(rng[2], NA)
    r0 <- .m4_warns(pool_arms(df0, "study_id", "ps", method = "split"))
    expect_false(any(grepl("'mean_sd_exp' = 0 (row 1)", r0$w, fixed = TRUE)))
    expect_equal(r0$value$mean_sd_exp[1], 0)
    expect_equal(c(r0$value$q1_exp[1], r0$value$q3_exp[1]), c(0, 0))
  }
  # the quantile-only arm of fB-02 (equal quartiles and a range of 0 to 12): converted by its five numbers
  d2 <- d; d2$mean_sd_exp <- c(NA, 1.4)
  r2 <- .m4_q(pool_arms(d2, "study_id", "ps", method = "split"))
  expect_equal(c(r2$mean_exp[1], r2$mean_sd_exp[1]), unname(h), tolerance = 1e-10)
})

test_that("fB-02: the help page of pool_arms() says the rule of an arm without spread", {
  # the sources of the tree the package is loaded from (an installed package has none)
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  f <- file.path(root, "R", "main_pool_arms.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  rox <- gsub("\\s+", " ", paste(sub("^#' ?", "", grep("^#'", readLines(f, warn = FALSE), value = TRUE)),
                                 collapse = " "))
  expect_false(grepl("When the first and third quartiles of an arm, or its minimum and maximum, are equal", rox,
                     fixed = TRUE))
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): same rule, shorter wording
  expect_true(grepl(paste0("When the median, the quartiles and the range of an arm all have one value, the arm has ",
                           "no spread and is given an SD of 0"), rox, fixed = TRUE))
  # and the reading of a group size from the total (fB-04), re-pinned in the fourth round (eE-03): the
  # page says the rule, without claiming that convert_df() reads every row so
  expect_true(grepl(paste0("a group size left blank on a row that gives `n_sample` and the other group size ",
                           "is taken as `n_sample` minus that size."),
                    rox, fixed = TRUE))
  expect_false(grepl("read as [convert_df()] reads it", rox, fixed = TRUE))
})
