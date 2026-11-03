# Long-running file (about 20 s): run locally and by checks.R, which set NOT_CRAN = "true",
# and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## Review of 2026-11-02, within-group checks that read the pre-post correlation of a row
## (the correlation a row states itself, and the convention of a pool). Every block fails on
## the tree before the fixes (5f36c9a).

.w_summary <- function(d, measure, ...) {
  obj <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)))
  suppressWarnings(suppressMessages(as.data.frame(summary(obj, flags = TRUE))))
}
.w_flags <- function(d, measure, ...) {
  s <- .w_summary(d, measure, ...)
  lapply(strsplit(s$flags_crude, "; ", fixed = TRUE),
         function(f) f[!grepl("Default r_pre_post", f)])
}
.w_has <- function(f, pat) any(grepl(pat, f))
.w_J <- function(m) exp(lgamma(m / 2) - 0.5 * log(m / 2) - lgamma((m - 1) / 2))

test_that("an SD read from an SE or an interval carries the rounding of its source", {
  # SE 0.3 and 0.2 at n = 100 are SDs of 2.5 to 3.5 and 1.5 to 2.5: the SD of the change
  # 0.81 (true SDs 2.6 and 2.4, r = 0.95) is attainable. It was "not compatible": the
  # SDs were taken as exact (3 and 2, |s0 - s1| = 1).
  d <- data.frame(study_id = "a", n_exp = 100, mean_pre_exp = 27.3, mean_pre_se_exp = 0.3,
                  mean_exp = 26.5, mean_se_exp = 0.2,
                  mean_change_exp = -0.8, mean_change_sd_exp = 0.81)
  for (m in c("mdw", "dw")) {
    f <- .w_flags(d, m)[[1]]
    expect_false(.w_has(f, "Change statistic not compatible"), info = m)
  }
  p <- metaConvert:::.within_sd_pad(d, 1, 100)
  expect_equal(c(p$pre, p$post), c(0.5, 0.5))
  # an interval: the two bounds leave a full unit on the width, over 2 qt(.975, n - 1)
  ci <- data.frame(n_exp = 25, mean_pre_ci_lo_exp = 10.1, mean_pre_ci_up_exp = 13.9,
                   mean_sd_exp = 4.53)
  p <- metaConvert:::.within_sd_pad(ci, 1, 25)
  expect_equal(p$pre, 0.1 / (2 * qt(0.975, 24)) * 5)
  expect_equal(p$post, 0.005)
  # SEs printed to two decimals leave +-0.05 on these SDs: 3.1 and 1.9 allow 1.1 at least,
  # and the same SD of the change is still not compatible
  d2 <- d
  d2$mean_pre_se_exp <- 0.31; d2$mean_se_exp <- 0.19
  f <- .w_flags(d2, "mdw")[[1]]
  expect_true(.w_has(f, "^\\[DISCORDANT\\] Change statistic not compatible"))
})

test_that("the correlation of a row carries the rounding of its two SDs", {
  # an item-mean scale: SDs 0.65 and 0.549 printed 0.7 and 0.5, r = 0.97, n = 100, the SD
  # of the change 0.18. Read at 0.7 and 0.5 exactly the correlation is 1.008 to 1.013,
  # "above what a sample of 100 gives"; the box of the printed values reaches 0.966.
  d <- data.frame(study_id = "x", n_exp = 100, mean_pre_exp = 3.2, mean_pre_sd_exp = 0.7,
                  mean_exp = 2.9, mean_sd_exp = 0.5,
                  mean_change_exp = -0.3, mean_change_sd_exp = 0.18)
  f <- .w_flags(d, "mdw")[[1]]
  expect_false(.w_has(f, "^\\[UNUSUAL\\] Pre-post correlation of"))
  # the extremes of the box against a fine grid
  g <- expand.grid(a = seq(0.65, 0.75, length.out = 201), b = seq(0.45, 0.55, length.out = 201))
  rg <- function(cc) (g$a^2 + g$b^2 - cc^2) / (2 * g$a * g$b)
  expect_equal(metaConvert:::.r_box(0.7, 0.5, 0.05, 0.05, 0.185, "min"), min(rg(0.185)), tolerance = 1e-6)
  expect_equal(metaConvert:::.r_box(0.7, 0.5, 0.05, 0.05, 0.175, "max"), max(rg(0.175)), tolerance = 1e-6)
  # an interior minimum (a = sqrt(b^2 - c^2) on an edge)
  g <- expand.grid(a = seq(1.0, 3.0, length.out = 401), b = seq(2.5, 2.7, length.out = 41))
  expect_equal(metaConvert:::.r_box(2, 2.6, 1, 0.1, 1.9, "min"), min(rg(1.9)), tolerance = 1e-4)
  # an SE of the change taken for its SD is still above the band
  d$mean_pre_sd_exp <- 1.4; d$mean_sd_exp <- 1.4; d$n_exp <- 30; d$mean_change_sd_exp <- 0.01
  f <- .w_flags(d, "mdw")[[1]]
  # printed with the decimals the row allows, 0.99997, not 1.00 (audit 2026-11-02b, F-16)
  expect_true(.w_has(f, "^\\[UNUSUAL\\] Pre-post correlation of 0.99997 .* above what a sample of 30"))
})

test_that("a raw-score g of two groups of n is a standardizer of the raw-score type", {
  # The Hedges' g of the two time points as two groups of n (pooled SD, J on 2n - 2), as an
  # independent-samples calculator gives it: 6 to 13% above J(n - 1) at n = 8 to 5, it was
  # "not attainable".
  for (n in 5:8) {
    g2 <- .w_J(2 * n - 2) * (12.17 - 10.13) / 2.03
    d <- data.frame(study_id = "x", n_exp = n, mean_pre_exp = 10.13, mean_pre_sd_exp = 2.03,
                    mean_exp = 12.17, mean_sd_exp = 2.03, paired_g_exp = round(g2, 2),
                    paired_d_type = "raw_score")
    f <- .w_flags(d, "gw")[[1]]
    expect_false(.w_has(f, "not attainable"), info = paste("n =", n))
    expect_true(.w_has(f, paste0(
      "^\\[INFO\\] Within-group g reported by the study reproduced .* two groups of n ",
      "\\(Hedges' correction on 2n - 2\\) as standardizer")), info = paste("n =", n))
  }
  # a g that no standardizer gives is still reported, and a d has no fifth (no NA printed)
  d$paired_g_exp <- 1.5
  f <- .w_flags(d, "gw")[[1]]
  expect_true(.w_has(f, "^\\[DISCORDANT\\] Within-group g reported by the study not attainable"))
  d$paired_g_exp <- NULL; d$paired_d_exp <- 1.5
  f <- .w_flags(d, "dw")[[1]]
  expect_true(.w_has(f, "^\\[DISCORDANT\\] Within-group d reported by the study not attainable"))
  expect_false(.w_has(f, "NA"))
})

test_that("an entered effect of 0 is never given a correlation of NA", {
  d <- data.frame(study_id = "y", n_exp = 50, mean_pre_exp = 10.00, mean_pre_sd_exp = 1.0,
                  mean_exp = 10.03, mean_sd_exp = 3.0, user_es_original_measure_crude = "dw",
                  user_es_crude = 0.00, user_ci_lo_crude = -0.20, user_ci_up_crude = 0.20)
  f <- .w_flags(d, "dw")[[1]]
  expect_false(.w_has(f, "\\bNA\\b"))
  # d_rm of 0 is the limit of a correlation of 1, shown at the top of the range
  expect_true(.w_has(f, "with a pre-post correlation of 0.95 \\(change-score standardizer rescaled"))
})

test_that("the correlation a row is advised to pass reproduces it, and is never 1", {
  # r = 0.9961: "1.00" was advised, and passing it removed the row's estimate
  d <- data.frame(study_id = "w", n_exp = 12, mean_pre_exp = 80.3, mean_pre_sd_exp = 10.4,
                  mean_exp = 79.6, mean_sd_exp = 10.6, mean_change_exp = -0.7,
                  mean_change_sd_exp = 0.95)
  f <- .w_flags(d, "dw")[[1]]
  expect_true(.w_has(f, "own data: 0.996 .* r_pre_post_exp = 0.996 passes it to the calculation"))
  expect_false(.w_has(f, "1\\.00"))
  d$r_pre_post_exp <- 0.996
  expect_true(is.finite(.w_summary(d, "dw")$es_crude))
  # a point correlation of -1.07, possible only within the rounding: no value to pass
  d <- data.frame(study_id = "v", n_exp = 20, mean_pre_exp = 3.1, mean_pre_sd_exp = 0.5,
                  mean_exp = 3.6, mean_sd_exp = 0.5, paired_t_exp = 2.2)
  f <- .w_flags(d, "dw")[[1]]
  expect_false(.w_has(f, "r_pre_post_exp = -1"))
  expect_true(.w_has(f, paste0(
    "^\\[INFO\\] Pre-post correlation of this row from its own data: -1 or less \\(pre/post SDs ",
    "and the paired t\\), reached only within the rounding of the printed values - no ",
    "correlation to pass in r_pre_post_exp, the calculation uses 0.80 here$")))
  # two decimals are kept where they are among the correlations the row allows
  expect_identical(metaConvert:::.r_advice_txt(0.6188, 0.58, 0.66), "0.62")
  expect_identical(metaConvert:::.r_advice_txt(0.99609, 0.9957, 0.9964), "0.996")
  expect_identical(metaConvert:::.r_advice_txt(1.03, 0.97, 1.09), NA_character_)
})

.w_mdw_pool <- function(n, s0, s1, se, crit) {
  m0 <- 20 + seq_along(n) * 0.37; m1 <- m0 - 4.2 - seq_along(n) * 0.11
  data.frame(study_id = paste0("s", seq_along(n)), n_exp = n, mean_pre_exp = round(m0, 2),
             mean_pre_sd_exp = s0, mean_exp = round(m1, 2), mean_sd_exp = s1,
             user_es_original_measure_crude = "mdw",
             user_es_crude = round(m1, 2) - round(m0, 2),
             user_ci_lo_crude = round(round(m1, 2) - round(m0, 2) - crit * se, 2),
             user_ci_up_crude = round(round(m1, 2) - round(m0, 2) + crit * se, 2))
}

test_that("an entered interval of a mean change is read on 1.96 and on t", {
  # one correlation (0.5) for every row, the interval of the change on t(n - 1): read on
  # 1.96 alone the n = 6 row implied 0.13 and was off the pool's 0.47
  n <- c(6, 30, 40, 60, 100)
  s0 <- c(5.2, 4.8, 6.1, 5.5, 5.0); s1 <- c(6.1, 5.0, 5.9, 6.3, 5.4)
  se <- sqrt(s0^2 + s1^2 - s0 * s1) / sqrt(n)
  f <- .w_flags(.w_mdw_pool(n, s0, s1, se, qt(0.975, n - 1)), "mdw")
  expect_false(any(vapply(f, .w_has, logical(1), "^\\[(UNUSUAL|DISCORDANT)\\]")))
  # on 1.96 four rows agree on 0.46 to 0.49, on t(n - 1) all five on 0.50: the reading that
  # gives more rows back is the pool's
  expect_true(.w_has(f[[1]], paste0("^\\[INFO\\] Pre-post correlation implied by this pool: 5 of 5 rows ",
                                    "with an entered interval and pre/post SDs agree on about 0.50")))
  # small samples only: on 1.96 the rows spread from 0.13 to 0.38 and no correlation
  # gathers them, on t(n - 1) they agree on 0.50, and an interval of another SD of the
  # change is off it
  n <- c(6, 8, 10, 12, 7, 9)
  s0 <- c(5.2, 4.8, 6.1, 5.5, 5.0, 5.8); s1 <- c(6.1, 5.0, 5.9, 6.3, 5.4, 5.6)
  se <- sqrt(s0^2 + s1^2 - s0 * s1) / sqrt(n)
  se[6] <- se[6] * 0.45
  f <- .w_flags(.w_mdw_pool(n, s0, s1, se, qt(0.975, n - 1)), "mdw")
  expect_false(any(vapply(f[1:5], .w_has, logical(1), "^\\[(UNUSUAL|DISCORDANT)\\]")))
  expect_true(.w_has(f[[1]], "agree on about 0.50 - r_pre_post = 0.50 reproduces"))
  expect_true(.w_has(f[[6]], "^\\[UNUSUAL\\] Implied pre-post correlation"))
  # pre and post as two independent groups, the interval of an independent-samples t test
  # (t(2n - 2)): it was "not attainable", it is the independent-groups pattern
  n <- c(10, 12, 9, 11)
  s0 <- s0[1:4]; s1 <- s1[1:4]
  se <- sqrt((s0^2 + s1^2) / n)
  f <- .w_flags(.w_mdw_pool(n, s0, s1, se, qt(0.975, 2 * n - 2)), "mdw")
  expect_false(any(vapply(f, .w_has, logical(1), "^\\[DISCORDANT\\]")))
  expect_true(all(vapply(f, .w_has, logical(1),
                         "^\\[UNUSUAL\\] Reported interval matches pre and post treated as two independent groups")))
  # an SE entered as such is not an interval: it is read as it is
  n <- c(6, 30, 40, 60, 100)
  s0 <- c(5.2, 4.8, 6.1, 5.5, 5.0); s1 <- c(6.1, 5.0, 5.9, 6.3, 5.4)
  se <- sqrt(s0^2 + s1^2 - s0 * s1) / sqrt(n)
  d <- .w_mdw_pool(n, s0, s1, se, qt(0.975, n - 1))
  d$user_se_crude <- round(se * qt(0.975, n - 1) / qnorm(0.975), 3)
  d$user_ci_lo_crude <- NULL; d$user_ci_up_crude <- NULL
  f <- .w_flags(d, "mdw")
  expect_true(.w_has(f[[1]], "^\\[UNUSUAL\\] Implied pre-post correlation 0.1"))
})

test_that("a mean change its own SD of the change explains is not called two independent groups", {
  # three rows analysed as two independent groups, a fourth whose interval its own SD of the
  # change gives, the study's correlation being 0.01: that is a paired interval
  n <- c(30, 40, 35, 50)
  s0 <- c(5.2, 4.8, 6.1, 5.5); s1 <- c(6.1, 5.0, 5.9, 6.3)
  se <- sqrt((s0^2 + s1^2) / n)
  sdc4 <- round(sqrt(s0[4]^2 + s1[4]^2 - 2 * 0.01 * s0[4] * s1[4]), 2)
  se[4] <- sdc4 / sqrt(n[4])
  d <- .w_mdw_pool(n, s0, s1, se, qnorm(0.975))
  d$mean_change_exp <- c(NA, NA, NA, d$user_es_crude[4])
  d$mean_change_sd_exp <- c(NA, NA, NA, sdc4)
  f <- .w_flags(d, "mdw")
  indep <- "^\\[UNUSUAL\\] Reported interval matches pre and post treated as two independent groups"
  expect_identical(vapply(f, .w_has, logical(1), indep), c(TRUE, TRUE, TRUE, FALSE))
})
