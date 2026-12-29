# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## The within-group correlation of a single covariate from its own F or t in the ANCOVA (cov_ancova_f,
## cov_ancova_t): r = t / sqrt(t^2 + df), df = n_exp + n_nexp - 3. And the correlation that a row implies
## (the SE of the adjusted difference against the unadjusted SDs), which is shown and never used.

.cf_sum <- function(d, measure = "g", ...) {
  as.data.frame(suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...)))))
}
.cf_msg <- function(d, pattern, ...) {
  f <- .cf_sum(d, ...)$flags_adjusted
  grep(pattern, unlist(strsplit(f[!is.na(f)], "; ", fixed = TRUE)), value = TRUE)
}
.cf_a <- data.frame(study_id = "study 1", n_exp = 18, n_nexp = 16, n_cov_ancova = 1, ancova_f = 24.391, cov_ancova_f = 592.963)
.cf_b <- data.frame(study_id = "study 2", n_exp = 18, n_nexp = 18, n_cov_ancova = 1, ancova_f = 18.557, cov_ancova_f = 34.379)

test_that("r from the F or the t of one covariate is that of the data", {
  set.seed(11)
  for (k in 1:25) {
    n1 <- 12; n2 <- 17; g <- rep(1:0, c(n1, n2)); b <- stats::rnorm(29) + g
    y <- stats::runif(1, -1, 1) * b + stats::rnorm(29)
    tt <- summary(stats::lm(y ~ g + b))$coefficients["b", "t value"]
    r <- stats::cor(stats::resid(stats::lm(y ~ g)), stats::resid(stats::lm(b ~ g)))
    x <- data.frame(n_exp = n1, n_nexp = n2, n_cov_ancova = 1, cov_outcome_r = NA_real_, ancova_f = 4,
                    cov_ancova_f = c(tt^2, NA), cov_ancova_t = c(NA, tt))
    v <- metaConvert:::.cov_r_from_statistic(x)$r
    expect_equal(v, c(abs(r), r), tolerance = 1e-9)
  }
})

test_that("the F of the covariate gives the adjusted effect size, and the row says so", {
  s <- .cf_sum(.cf_a)
  ref <- .cf_sum(transform(.cf_a, cov_ancova_f = NULL, cov_outcome_r = sqrt(592.963 / (592.963 + 31))))
  expect_equal(c(s$es_adjusted, s$se_adjusted), c(ref$es_adjusted, ref$se_adjusted), tolerance = 1e-8)
  h <- .cf_msg(.cf_a, "cov_ancova_f")
  expect_length(h, 1)
  expect_match(h, "^\\[INFO\\] 'cov_outcome_r' = 0\\.975 computed from 'cov_ancova_f' = 592\\.963")
  expect_match(h, "31 degrees of freedom", fixed = TRUE)
  expect_match(h, "positive", fixed = TRUE)
  expect_match(.cf_msg(.cf_b, "cov_ancova_f"), "'cov_outcome_r' = 0\\.714 ")
  # nothing in the crude scope, no note of a missing correlation
  expect_true(is.na(s$flags_crude) || !grepl("cov_ancova", s$flags_crude))
  expect_length(.cf_msg(.cf_a, "is missing: no adjusted"), 0)
})

test_that("the t of the covariate gives the same correlation with its sign", {
  d <- transform(.cf_a, cov_ancova_f = NULL, cov_ancova_t = -sqrt(592.963))
  expect_equal(.cf_sum(d)$es_adjusted, .cf_sum(.cf_a)$es_adjusted, tolerance = 1e-8)
  h <- .cf_msg(d, "cov_ancova_t")
  expect_match(h, "'cov_outcome_r' = -0\\.975 computed from 'cov_ancova_t'")
  expect_no_match(h, "positive")
})

test_that("an entered correlation is kept and compared on what it does to the effect size", {
  # 0.975 of the article beside its F: silent, and unchanged
  d <- transform(.cf_a, cov_outcome_r = 0.975)
  expect_length(.cf_msg(d, "cov_ancova_f"), 0)
  expect_equal(.cf_sum(d)$es_adjusted, .cf_sum(transform(d, cov_ancova_f = NULL))$es_adjusted)
  # 0.93 is 0.045 away, and gives an effect size 65% larger
  h <- .cf_msg(transform(.cf_a, cov_outcome_r = 0.93), "cov_ancova_f")
  expect_length(h, 1)
  expect_match(h, "^\\[DISCORDANT\\] 'cov_outcome_r' = 0\\.93 .*'cov_ancova_f' = 592\\.963 gives 0\\.975")
  # 0.30 for 0.20: 3% on the effect size, silent
  e <- transform(.cf_b, cov_ancova_f = 33 * 0.04 / 0.96, cov_outcome_r = 0.3)
  expect_length(.cf_msg(e, "cov_ancova_f"), 0)
  # a negative correlation beside an F: the F has no sign
  expect_length(.cf_msg(transform(.cf_a, cov_outcome_r = -0.975), "cov_ancova_f"), 0)
})

test_that("the statistic of one covariate among several is not used", {
  for (q in c(2, NA, 0)) {
    d <- transform(.cf_a, n_cov_ancova = q)
    s <- .cf_sum(d)
    expect_true(is.na(s$es_adjusted))
    h <- .cf_msg(d, "^\\[INFO\\] 'cov_ancova_f' is not used")
    expect_length(h, 1)
    expect_match(h, if (q %in% 2) "multiple correlation" else "enter 1 in 'n_cov_ancova'")
  }
})

test_that("an F and a t of the covariate that disagree are not used", {
  d <- transform(.cf_a, cov_ancova_t = 5)
  expect_true(is.na(.cf_sum(d)$es_adjusted))
  expect_length(.cf_msg(d, "^\\[DISCORDANT\\] 'cov_ancova_f' = 592\\.963 and 'cov_ancova_t' = 5"), 1)
  expect_length(.cf_msg(transform(.cf_a, cov_ancova_t = 24.35), "DISCORDANT"), 0)
})

test_that("wrong values and unread rows", {
  # a negative F is set to missing as any other F
  s <- .cf_sum(transform(.cf_a, cov_ancova_f = -3))
  expect_match(s$flags_adjusted, "\\[INVALID\\].*cov_ancova_f")
  expect_true(is.na(s$es_adjusted))
  # no adjusted statistic: nothing to convert, nothing said
  d <- data.frame(study_id = "study 1", n_exp = 18, n_nexp = 16, n_cov_ancova = 1, cov_ancova_f = 592.963,
                  mean_exp = 12, mean_sd_exp = 5, mean_nexp = 10, mean_sd_nexp = 5)
  expect_length(.cf_msg(d, "cov_"), 0)
  # text in the column stops the call as in the others
  expect_error(suppressWarnings(convert_df(transform(.cf_a, cov_ancova_f = "abc"), measure = "g", verbose = FALSE)), "cov_ancova_f")
})

test_that("the two columns are in the extraction sheet", {
  x <- suppressMessages(data_extraction_sheet(measure = "g", extension = "data.frame"))
  expect_true(all(c("cov_ancova_f", "cov_ancova_t") %in% names(x)))
  expect_match(x$cov_ancova_f[1], "single covariate")
})

test_that("an entered correlation is read with two decimals at least", {
  # sqrt(96.53 / (96.53 + 31)) = 0.87: 0.80, stored as 0.8, is read as 0.795 to 0.805 and not as 0.75 to 0.85
  d <- transform(.cf_a, ancova_f = 5, cov_ancova_f = 96.53)
  for (r in c(0.80, 0.81)) expect_match(.cf_msg(transform(d, cov_outcome_r = r), "cov_ancova_f"), "^\\[DISCORDANT\\] 'cov_outcome_r' = 0\\.8")
  # silent: 0.85, 0.87 and 0.9 for a correlation of 0.898, all within 10% on the effect size
  for (r in c(0.85, 0.87)) expect_length(.cf_msg(transform(d, cov_outcome_r = r), "cov_ancova_f"), 0)
  expect_length(.cf_msg(transform(d, cov_ancova_f = 129, cov_outcome_r = 0.9), "cov_ancova_f"), 0)
})

test_that("beside an entered correlation, a statistic that is not compared is said, and one that contradicts it whatever the covariates is discordant", {
  # the statistic of the only covariate, 'n_cov_ancova' left blank
  d <- transform(.cf_a, n_cov_ancova = NULL, cov_outcome_r = 0.3)
  h <- .cf_msg(d, "cov_ancova_f")
  expect_length(h, 1)
  expect_match(h, "^\\[DISCORDANT\\] 'cov_outcome_r' = 0\\.3 is used, where 'cov_ancova_f' = 592\\.963 gives at least 0\\.975")
  expect_match(h, "whatever the number of covariates", fixed = TRUE)
  expect_match(h, "77% smaller", fixed = TRUE)
  # a correlation above that of one covariate can be the one of several: not compared, and said
  for (r in c(0.975, 0.99)) {
    expect_match(.cf_msg(transform(d, cov_outcome_r = r), "cov_ancova_f"),
                 "^\\[INFO\\] 'cov_ancova_f' is not compared with 'cov_outcome_r': enter 1 in 'n_cov_ancova'")
  }
  e <- transform(.cf_b, n_cov_ancova = 3, cov_outcome_r = 0.85)
  expect_match(.cf_msg(e, "cov_ancova_f"), "^\\[INFO\\] 'cov_ancova_f' is not compared with 'cov_outcome_r': with 3 covariates")
  expect_match(.cf_msg(transform(e, cov_outcome_r = 0.2), "cov_ancova_f"), "^\\[DISCORDANT\\]")
  # silent: the only covariate, with its own correlation
  expect_length(.cf_msg(transform(d, n_cov_ancova = 1, cov_outcome_r = 0.975), "cov_ancova_f"), 0)
  # the entered value gives the effect size in every case
  expect_equal(.cf_sum(d)$es_adjusted, .cf_sum(transform(d, cov_ancova_f = NULL))$es_adjusted)
})

test_that("the F of one covariate among several never contradicts their multiple correlation", {
  set.seed(21)
  bad <- vapply(1:200, function(k) {
    n <- sample(6:30, 2, replace = TRUE); N <- sum(n); q <- sample(2:4, 1); g <- rep(1:0, n)
    X <- matrix(stats::rnorm(N * q), N); X[, 2] <- 0.7 * X[, 1] + X[, 2]; colnames(X) <- paste0("c", 1:q)
    y <- g + c(X %*% stats::runif(q, -1, 1)) + stats::rnorm(N)
    f <- stats::drop1(stats::lm(y ~ g + X[, 1] + X[, -1]), test = "F")[["F value"]][3]
    R <- sqrt(1 - stats::deviance(stats::lm(y ~ g + X)) / stats::deviance(stats::lm(y ~ g)))
    x <- data.frame(n_exp = n[1], n_nexp = n[2], ancova_f = 4, cov_outcome_r = round(R, 2), cov_ancova_f = round(f, 2), n_cov_ancova = c(q, NA))
    any(grepl("DISCORDANT", unlist(metaConvert:::.cov_r_from_statistic(x)$msg)))
  }, NA)
  expect_identical(sum(bad), 0L)
})

# ---- the correlation the row implies ----
test_that("the SE of the adjusted difference and the unadjusted SDs give the correlation of the data", {
  set.seed(5)
  for (k in 1:20) {
    n1 <- 15; n2 <- 22; g <- rep(1:0, c(n1, n2)); a <- g == 1; b <- 50 + 10 * stats::rnorm(37) + 2 * g
    y <- 10 + stats::runif(1, 0.2, 0.9) * b + 6 * stats::rnorm(37)
    co <- summary(stats::lm(y ~ g + b))$coefficients
    r <- stats::cor(stats::resid(stats::lm(y ~ g)), stats::resid(stats::lm(b ~ g)))
    d <- data.frame(n_exp = n1, n_nexp = n2, n_cov_ancova = 1, ancova_md = co["g", 1], ancova_md_se = co["g", 2],
                    mean_exp = mean(y[a]), mean_sd_exp = stats::sd(y[a]), mean_nexp = mean(y[!a]), mean_sd_nexp = stats::sd(y[!a]),
                    mean_pre_exp = mean(b[a]), mean_pre_sd_exp = stats::sd(b[a]), mean_pre_nexp = mean(b[!a]),
                    mean_pre_sd_nexp = stats::sd(b[!a]))
    expect_equal(metaConvert:::.ancova_r_implied(d)$r, abs(r), tolerance = 1e-6)
  }
})

test_that("the implied correlation is shown in the note, and never used", {
  d <- data.frame(study_id = "study 1", n_exp = 40, n_nexp = 40, n_cov_ancova = 1, ancova_md = 3, ancova_md_se = 1.36,
                  mean_exp = 13, mean_sd_exp = 8.1, mean_nexp = 10, mean_sd_nexp = 7.9)
  h <- .cf_msg(d, "^\\[INFO\\] 'cov_outcome_r' is missing")
  expect_match(h, "correspond to a correlation of about 0\\.66")
  expect_match(h, "'cov_ancova_f'", fixed = TRUE)
  expect_true(is.na(.cf_sum(d)$es_adjusted))
  # an SE above what the unadjusted SDs allow, or too coarse to say anything: nothing shown
  expect_no_match(.cf_msg(transform(d, ancova_md_se = 2.4), "is missing"), "about")
  # SDs of 3 printed as integers: 0 to 0.65
  expect_no_match(.cf_msg(transform(d, ancova_md_se = 0.6, mean_sd_exp = 3, mean_sd_nexp = 3), "is missing"), "about")
})

test_that("the CIs of two adjusted means are read with the degrees of freedom of the model, as their route reads them", {
  # 6.6 = 3.055 * qt(0.975, 13): one result, with its CIs and with its SEs
  d <- data.frame(study_id = "study 1", n_exp = 8, n_nexp = 8, n_cov_ancova = 1, mean_exp = 60, mean_sd_exp = 10, mean_nexp = 50,
                  mean_sd_nexp = 10, ancova_mean_exp = 60, ancova_mean_nexp = 50)
  ci <- transform(d, ancova_mean_ci_lo_exp = 53.4, ancova_mean_ci_up_exp = 66.6, ancova_mean_ci_lo_nexp = 43.4, ancova_mean_ci_up_nexp = 56.6)
  se <- transform(d, ancova_mean_se_exp = 3.055, ancova_mean_se_nexp = 3.055)
  expect_match(.cf_msg(se, "is missing"), "the SEs of the adjusted means .* of about 0\\.55")
  expect_match(.cf_msg(ci, "is missing"), "the CIs of the adjusted means .* of about 0\\.55")
  # that correlation gives the two routes one adjusted effect
  a <- .cf_sum(transform(ci, cov_outcome_r = 0.55)); b <- .cf_sum(transform(se, cov_outcome_r = 0.55))
  expect_equal(a$es_adjusted, b$es_adjusted, tolerance = 1e-3)
  # small trials, as lm() gives the adjusted means: no bias against the correlation of the data
  set.seed(12)
  v <- t(vapply(1:150, function(k) {
    n <- sample(6:12, 2, replace = TRUE); g <- factor(rep(1:0, n), levels = 0:1); b <- stats::rnorm(sum(n))
    y <- 0.55 * b + sqrt(1 - 0.55^2) * stats::rnorm(sum(n)) + (g == 1)
    pr <- stats::predict(stats::lm(y ~ g + b), data.frame(g = factor(1:0, levels = 0:1), b = mean(b)), se.fit = TRUE)
    h <- stats::qt(0.975, sum(n) - 3) * pr$se.fit; e <- g == 1
    x <- data.frame(n_exp = n[1], n_nexp = n[2], n_cov_ancova = 1, mean_exp = mean(y[e]), mean_sd_exp = stats::sd(y[e]), mean_nexp = mean(y[!e]),
                    mean_sd_nexp = stats::sd(y[!e]), ancova_mean_exp = pr$fit[1], ancova_mean_nexp = pr$fit[2])
    ci <- data.frame(ancova_mean_ci_lo_exp = pr$fit[1] - h[1], ancova_mean_ci_up_exp = pr$fit[1] + h[1],
                     ancova_mean_ci_lo_nexp = pr$fit[2] - h[2], ancova_mean_ci_up_nexp = pr$fit[2] + h[2])
    se <- data.frame(ancova_mean_se_exp = pr$se.fit[1], ancova_mean_se_nexp = pr$se.fit[2])
    tm <- function(z) { w <- metaConvert:::.ancova_t_values(cbind(x, z))[[1]]; w$t[w$means] }
    c(metaConvert:::.ancova_r_implied(cbind(x, ci))$r, metaConvert:::.ancova_r_implied(cbind(x, se))$r, tm(ci), tm(se),
      stats::cor(stats::resid(stats::lm(y ~ g)), stats::resid(stats::lm(b ~ g))))
  }, numeric(5)))
  expect_equal(v[, 1], v[, 2], tolerance = 1e-8)
  expect_equal(v[, 3], v[, 4], tolerance = 1e-8)
  ok <- is.finite(v[, 1])
  expect_gt(sum(ok), 100)
  expect_lt(abs(stats::median(v[ok, 1]) - stats::median(v[ok, 5])), 0.06)
})

test_that("the SEs and CIs of two adjusted means give the correlation of the data when the groups differ at baseline", {
  set.seed(14)
  v <- t(vapply(1:60, function(k) {
    n <- sample(6:20, 2, replace = TRUE); g <- factor(rep(1:0, n), levels = 0:1); e <- g == 1
    b <- 50 + 10 * stats::rnorm(sum(n)) + 12 * e; y <- 20 + 0.6 * b + 7 * stats::rnorm(sum(n))
    m <- stats::lm(y ~ g + b); co <- summary(m)$coefficients["g1", ]
    pr <- stats::predict(m, data.frame(g = factor(1:0, levels = 0:1), b = mean(b)), se.fit = TRUE); h <- stats::qt(0.975, sum(n) - 3) * pr$se.fit
    x <- data.frame(n_exp = n[1], n_nexp = n[2], n_cov_ancova = 1, mean_exp = mean(y[e]), mean_sd_exp = stats::sd(y[e]), mean_nexp = mean(y[!e]),
                    mean_sd_nexp = stats::sd(y[!e]), mean_pre_exp = mean(b[e]), mean_pre_sd_exp = stats::sd(b[e]), mean_pre_nexp = mean(b[!e]),
                    mean_pre_sd_nexp = stats::sd(b[!e]))
    ad <- data.frame(ancova_mean_exp = pr$fit[1], ancova_mean_nexp = pr$fit[2])
    r <- function(...) metaConvert:::.ancova_r_implied(cbind(x, ...))$r
    c(r(ancova_md = co[1], ancova_md_se = co[2]), r(ad, ancova_mean_se_exp = pr$se.fit[1], ancova_mean_se_nexp = pr$se.fit[2]),
      r(ad, ancova_mean_ci_lo_exp = pr$fit[1] - h[1], ancova_mean_ci_up_exp = pr$fit[1] + h[1], ancova_mean_ci_lo_nexp = pr$fit[2] - h[2],
        ancova_mean_ci_up_nexp = pr$fit[2] + h[2]),
      abs(stats::cor(stats::resid(stats::lm(y ~ g)), stats::resid(stats::lm(b ~ g)))))
  }, numeric(4)))
  expect_gt(sum(is.finite(v[, 1])), 50)
  for (j in 1:3) { ok <- is.finite(v[, j]); expect_equal(v[ok, j], v[ok, 4], tolerance = 1e-6) }
  # one trial of 10 and 6, rounded: its difference and its adjusted means propose one correlation
  d <- data.frame(study_id = "study 1", n_exp = 10, n_nexp = 6, n_cov_ancova = 1, mean_exp = 59.49, mean_sd_exp = 10.67, mean_nexp = 41.25,
                  mean_sd_nexp = 5.67, mean_pre_exp = 54.44, mean_pre_sd_exp = 6.49, mean_pre_nexp = 39.59, mean_pre_sd_nexp = 7.22)
  expect_match(.cf_msg(transform(d, ancova_md = 7.52, ancova_md_se = 6.33), "is missing"), "the SE of 'ancova_md' .* of about 0\\.53")
  expect_match(.cf_msg(transform(d, ancova_mean_exp = 55.47, ancova_mean_nexp = 47.95, ancova_mean_se_exp = 3.12, ancova_mean_se_nexp = 4.44),
                       "is missing"), "the SEs of the adjusted means .* of about 0\\.53")
})

# ---- pool_arms() ----
.cf_arms <- data.frame(study_id = "study 1", n_exp = c(20, 24), n_nexp = 30, ancova_mean_exp = c(12.1, 13.4), ancova_mean_se_exp = c(0.9, 0.8),
                       ancova_mean_nexp = 10.2, ancova_mean_se_nexp = 0.7, n_cov_ancova = 1, cov_ancova_f = c(25, 31), pool_side = "exp")

test_that("splitting the shared arm keeps the correlation of the covariate, and pooling drops its statistic", {
  arms <- function(m, d = .cf_arms) suppressWarnings(suppressMessages(pool_arms(d, study_id = "study_id", pool_side = "pool_side", method = m, verbose = FALSE)))
  r <- function(f, d) sqrt(f / (f + d$n_exp + d$n_nexp - 3))
  s <- arms("split")
  expect_equal(s$n_nexp, c(15, 15))
  expect_equal(r(s$cov_ancova_f, s), r(.cf_arms$cov_ancova_f, .cf_arms))
  tt <- arms("split", transform(.cf_arms, cov_ancova_t = -sqrt(cov_ancova_f), cov_ancova_f = NULL))
  expect_equal(tt$cov_ancova_t, -sqrt(s$cov_ancova_f))
  # the estimates are those of the correlation entered as such
  es <- function(d) suppressWarnings(suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE))))[, c("es_adjusted", "se_adjusted")]
  e <- transform(.cf_arms, cov_outcome_r = r(cov_ancova_f, .cf_arms), cov_ancova_f = NULL)
  expect_false(anyNA(es(s)$es_adjusted))
  expect_equal(es(s), es(arms("split", e)))
  # pooled: the statistic of one comparison says nothing of the pooled row
  p <- arms("pool")
  expect_identical(nrow(p), 1L)
  expect_true(is.na(p$cov_ancova_f))
})
