# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## An ANCOVA against the means and SDs of its own row (R/internal_flags_ancova.R). With the baseline score as the
## only covariate, F depends on the four means, the four SDs, the sizes and one unknown, the within-group
## correlation r between the baseline score and the outcome: the row gives a range of possible F, and the
## direction of the adjusted difference. Read whether or not an adjusted effect size is computed.

.am_flags <- function(d, measure = "g", scope = "adjusted", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  f <- if (scope %in% names(s)) s[[scope]] else if ("flags" %in% names(s)) s$flags else s[[paste0("flags_", scope)]]
  lapply(strsplit(f, "; ", fixed = TRUE), function(x) x[!is.na(x)])
}
.am_row <- function(f, n1, n2, m1, s1, m2, s2, p1, sp1, p2, sp2, ...) {
  data.frame(study_id = "study 1", n_exp = n1, n_nexp = n2, ancova_f = f, mean_exp = m1, mean_sd_exp = s1,
             mean_nexp = m2, mean_sd_nexp = s2, mean_pre_exp = p1, mean_pre_sd_exp = sp1, mean_pre_nexp = p2,
             mean_pre_sd_nexp = sp2, reverse_ancova_f = m1 < m2, ...)
}
.am_f <- "^\\[(UNUSUAL|DISCORDANT)\\] F of the ANCOVA too (large|small)"
.am_hit <- function(d, ...) grep(.am_f, .am_flags(d, ...)[[1]], value = TRUE)

# the five rows of the request, under neutral labels
.am_1 <- .am_row(121.32, 32, 30, 47.5, 8.56, 43.46, 9.8, 43.71, 9.33, 43.13, 10.26)
.am_2 <- .am_row(195.71, 32, 30, 41.46, 6.43, 48.36, 5.75, 43.84, 6.74, 45.53, 6.24)
.am_3 <- .am_row(8.47, 15, 15, 14.1, 2.4, 20.5, 3.1, 21.2, 3.1, 20.9, 3.2)
.am_4 <- .am_row(18.557, 18, 18, 63.39, 8.76, 76.83, 10.38, 68.78, 12.14, 74.78, 12.48)
.am_5 <- .am_row(24.391, 18, 16, 12.94, 7.26, 12.5, 9.34, 8.89, 6.82, 11.44, 7.97)

test_that("the F computed from the means is that of lm() at the within-group correlation", {
  set.seed(20261228)
  worst <- 0
  for (k in 1:200) {
    n1 <- 12; n2 <- 17
    g <- rep(1:0, c(n1, n2)); a <- g == 1
    b <- 50 + 10 * stats::rnorm(n1 + n2) + 3 * g
    y <- 20 + stats::runif(1, -1, 1) * b + 8 * stats::rnorm(n1 + n2) + 4 * g
    f_lm <- summary(stats::lm(y ~ g + b))$coefficients["g", "t value"]^2
    r <- stats::cor(stats::resid(stats::lm(y ~ g)), stats::resid(stats::lm(b ~ g)))
    f <- metaConvert:::.ancova_f_at(r, n1, n2, mean(y[a]) - mean(y[!a]), mean(b[a]) - mean(b[!a]),
                                    metaConvert:::.pool2(stats::sd(y[a]), stats::sd(y[!a]), n1, n2),
                                    metaConvert:::.pool2(stats::sd(b[a]), stats::sd(b[!a]), n1, n2))
    worst <- max(worst, abs(f / f_lm - 1))
  }
  expect_lt(worst, 1e-9)
})

test_that("an F too large for the means is unusual, with the range and the correlation it needs", {
  h1 <- .am_hit(.am_1)
  expect_length(h1, 1)
  expect_match(h1, "^\\[UNUSUAL\\] F of the ANCOVA too large for the means and SDs of its row: 'ancova_f' = 121\\.32")
  expect_match(h1, "give an F of 2\\.89 to 23 ")
  expect_match(h1, "a correlation of 0\\.991")
  expect_match(h1, "another covariate", fixed = TRUE)
  expect_match(h1, "an F of the interaction or of time, a multilevel model or cluster-robust SEs give this", fixed = TRUE)
  h2 <- .am_hit(.am_2)
  expect_match(h2, "too large .* an F of 18\\.1 to 119 .*a correlation of 0\\.97")
  # without cov_outcome_r the last row is flagged, and told the correlation of the article
  expect_match(.am_hit(.am_5), "^\\[UNUSUAL\\] .* an F of 0 to 11\\.9 .*a correlation of 0\\.975")
})

test_that("an F below what any correlation gives is discordant with one covariate", {
  h <- .am_hit(transform(.am_3, n_cov_ancova = 1))
  expect_length(h, 1)
  expect_match(h, "^\\[DISCORDANT\\] F of the ANCOVA too small .*'ancova_f' = 8\\.47.* an F of 38\\.4 to 426 .*no correlation gives it")
})

test_that("cov_outcome_r narrows the range", {
  expect_match(.am_hit(transform(.am_1, cov_outcome_r = 0.7, n_cov_ancova = 1)),
               "^\\[DISCORDANT\\] F of the ANCOVA too large .*at 'cov_outcome_r' = 0\\.7")
  # the correlations of the article: silent
  expect_length(.am_hit(transform(.am_4, cov_outcome_r = 0.714, n_cov_ancova = 1)), 0)
  expect_length(.am_hit(transform(.am_5, cov_outcome_r = 0.975, n_cov_ancova = 1)), 0)
  # an F the whole range allows and the entered correlation does not
  expect_match(.am_hit(transform(.am_4, ancova_f = 60, cov_outcome_r = 0.3, n_cov_ancova = 1)),
               "^\\[DISCORDANT\\] .*at 'cov_outcome_r' = 0\\.3.*a correlation of 0\\.9")
})

test_that("with a blank n_cov_ancova, an F out of the range is unusual and names the other covariates", {
  other <- "With no error, another covariate than the baseline score, several covariates \\(then fill 'n_cov_ancova'\\)"
  # too small, too large, and against an entered correlation
  expect_match(.am_hit(.am_3), paste0("^\\[UNUSUAL\\] F of the ANCOVA too small .*no correlation gives it.*", other))
  expect_match(.am_hit(.am_1), paste0("^\\[UNUSUAL\\] F of the ANCOVA too large .*", other))
  expect_match(.am_hit(transform(.am_1, cov_outcome_r = 0.7)), paste0("^\\[UNUSUAL\\] .*at 'cov_outcome_r' = 0\\.7.*", other))
  # a correct row of lm() with the baseline score and two other covariates, and what each count gives
  d <- .am_row(NA, 24, 22, 52.83, 12.28, 45.44, 11.55, 53.29, 10.75, 47.95, 9.34, ancova_md = 7.3, ancova_md_se = 1.72, cov_outcome_r = 0.89)
  d$ancova_f <- NULL; d$reverse_ancova_f <- NULL
  expect_match(.am_hit(d), "^\\[UNUSUAL\\]")
  expect_match(.am_hit(transform(d, n_cov_ancova = 1)), "^\\[DISCORDANT\\]")
  expect_length(.am_hit(transform(d, n_cov_ancova = 3)), 0)
})

test_that("a correct F stays silent, with and without the correlation", {
  expect_length(.am_hit(.am_4), 0)
  set.seed(7)
  rows <- do.call(rbind, lapply(1:120, function(k) {
    n <- sample(c(8, 15, 40), 1); rho <- sample(c(0.2, 0.5, 0.8), 1); g <- rep(1:0, each = n); a <- g == 1
    b <- 50 + 10 * stats::rnorm(2 * n)
    y <- 50 + rho * (b - 50) + 10 * sqrt(1 - rho^2) * stats::rnorm(2 * n) + sample(c(0, 5), 1) * g
    tt <- summary(stats::lm(y ~ g + b))$coefficients["g", "t value"]
    v <- c(mean(y[a]), stats::sd(y[a]), mean(y[!a]), stats::sd(y[!a]), mean(b[a]), stats::sd(b[a]), mean(b[!a]), stats::sd(b[!a]))
    d <- do.call(.am_row, as.list(c(round(tt^2, 2), n, n, round(v, sample(0:2, 1)))))
    d$reverse_ancova_f <- tt < 0
    d$study_id <- paste("study", k)
    d
  }))
  f <- .am_flags(rows, flag_options = list(enable_cross_row = FALSE))
  expect_lte(sum(vapply(f, function(x) any(grepl(.am_f, x)), logical(1))), 1)
})

test_that("a mean that lost its trailing zeros has the decimals of the other means of its row", {
  # 13.00 is stored as 13: read to the unit, it would leave 12.5 to 13.5 open and hide the F
  d <- .am_row(5.032, 8, 8, 13, 11.98, 15.75, 10.29, 16.63, 12.49, 15.87, 12.52)
  h <- .am_hit(d)
  expect_length(h, 1)
  expect_identical(sub(", where.*", "", h), sub(", where.*", "", .am_hit(transform(d, mean_exp = 13.01))))
  # a baseline mean as well (the same difference of 0.76 at baseline)
  expect_length(.am_hit(transform(d, mean_exp = 13.01, mean_pre_exp = 17, mean_pre_nexp = 16.24)), 1)
  # four means in whole numbers are read to the unit: 13 and 16 leave a difference of 2 to 4 open
  tm <- function(x) metaConvert:::.ancova_row_terms(x)
  w <- transform(d, mean_nexp = 16, mean_pre_exp = 17, mean_pre_nexp = 16)
  expect_equal(c(tm(w)$pad1, tm(w)$pad0), c(1, 1))
  expect_equal(c(tm(d)$pad1, tm(d)$pad0), c(0.01, 0.01))
  expect_equal(tm(transform(d, mean_nexp = 15.7, mean_pre_exp = 16.6, mean_pre_nexp = 15.9))$pad1, 0.1)
  expect_length(.am_hit(w), 0)
})

test_that("ancova_t is read as its square, and an exact p-value as its F", {
  d <- .am_1; d$ancova_f <- NULL; d$reverse_ancova_f <- NULL
  expect_match(.am_hit(transform(d, ancova_t = 11.01)), "'ancova_t' = 11\\.01 \\(F = 121\\)")
  # study 3: the means allow no p-value of .007, and .001 is a bound
  e <- .am_3; e$ancova_f <- NULL; e$reverse_ancova_f <- NULL
  e$reverse_ancova_f_pval <- TRUE
  expect_match(.am_hit(transform(e, ancova_f_pval = 0.007)), "too small .*'ancova_f_pval' = 0\\.007 \\(F = ")
  expect_length(.am_hit(transform(e, ancova_f_pval = 0.001)), 0)
  expect_length(.am_hit(transform(e, ancova_f_pval = 0.05)), 0)
})

test_that("an adjusted difference with its SE or CI, and a partial eta-squared, are read as their F", {
  # study 1: the impossible F of 121, as each of these forms, with the correlation and without
  d <- .am_1; d$ancova_f <- NULL; d$reverse_ancova_f <- NULL
  for (r in c(0.7, NA)) {
    e <- transform(d, n_cov_ancova = 1, cov_outcome_r = r)
    sev <- if (is.na(r)) "^\\[UNUSUAL\\] " else "^\\[DISCORDANT\\] "
    h <- .am_hit(transform(e, ancova_md = 3.65, ancova_md_se = 0.331))
    expect_length(h, 1)
    expect_match(h, paste0(sev, "F of the ANCOVA too large .*'ancova_md' = 3\\.65 with its SE \\(F = 122\\), .*a correlation of 0\\.991"))
    expect_match(h, "a mixed model on several time points, a multilevel model or cluster-robust SEs give this", fixed = TRUE)
    expect_match(.am_hit(transform(e, ancova_md = 3.65, ancova_md_ci_lo = 2.99, ancova_md_ci_up = 4.31)),
                 paste0(sev, ".*'ancova_md' = 3\\.65 with its CI \\(F = 122\\)"))
    expect_match(.am_hit(transform(e, etasq_adj = 0.673)), paste0(sev, ".*'etasq_adj' = 0\\.673 \\(F = 121\\)"))
  }
  # study 3: an SD entered as the SE of the difference
  e <- .am_3; e$ancova_f <- NULL; e$reverse_ancova_f <- NULL
  expect_match(.am_hit(transform(e, ancova_md = -6.5, ancova_md_se = 2.8)), "too small .*'ancova_md' = -6\\.5 with its SE \\(F = 5\\.39\\)")
  # an F, a t or their p-value is read first, and a row is named once
  expect_length(.am_hit(transform(.am_4, ancova_md = -10.4, ancova_md_se = 0.4)), 0)
  # study 4 as a difference, silent; a difference without dispersion; the SEs of two adjusted means, which
  # are not always that of their difference
  g <- .am_4; g$ancova_f <- NULL; g$reverse_ancova_f <- NULL
  expect_length(.am_hit(transform(g, ancova_md = -10.4, ancova_md_se = 2.42)), 0)
  expect_length(.am_hit(transform(d, ancova_md = 3.65)), 0)
  expect_length(.am_hit(transform(d, ancova_mean_exp = 47.3, ancova_mean_nexp = 43.65, ancova_mean_se_exp = 0.23, ancova_mean_se_nexp = 0.23)), 0)
  # several covariates
  expect_length(.am_hit(transform(d, ancova_md = 3.65, ancova_md_se = 0.331, n_cov_ancova = 3)), 0)
})

test_that("the exact p-value of an adjusted difference is read as its F", {
  # study 6: 17 points apart at the end point and none at baseline, for a p-value of 0.62
  d <- .am_row(NA, 32, 30, 60.5, 8.56, 43.46, 9.8, 43.2, 9.33, 43.13, 10.26, n_cov_ancova = 1, cov_outcome_r = 0.7)
  d$ancova_f <- NULL; d$reverse_ancova_f <- NULL
  h <- .am_hit(transform(d, ancova_md = 17, ancova_md_pval = 0.62))
  expect_length(h, 1)
  expect_match(h, "^\\[DISCORDANT\\] F of the ANCOVA too small .*'ancova_md_pval' = 0\\.62 \\(F = 0\\.248\\)")
  expect_match(h, "Check the p-value of the difference, the means", fixed = TRUE)
  # the same F as the p-value of the F
  expect_match(.am_hit(transform(d, ancova_f_pval = 0.62)), "'ancova_f_pval' = 0\\.62 \\(F = 0\\.248\\)")
  # a p-value that may be a bound, and several covariates
  for (p in c(0.0001, 0.001, 0.05)) expect_length(.am_hit(transform(d, ancova_md = 17, ancova_md_pval = p)), 0)
  expect_length(.am_hit(transform(d, ancova_md = 17, ancova_md_pval = 0.62, n_cov_ancova = 3)), 0)
  # the SE of the difference is read before its p-value
  expect_length(.am_hit(transform(d, ancova_md = 17, ancova_md_se = 1.9, ancova_md_pval = 0.62)), 0)
})

test_that("correct rows of lm() stay silent in each form, rounded, with and without the correlation", {
  set.seed(33)
  rows <- do.call(rbind, lapply(1:300, function(k) {
    n <- sample(6:50, 2, replace = TRUE); N <- sum(n); rho <- stats::runif(1, 0.2, 0.8); g <- rep(1:0, n); a <- g == 1
    b <- 50 + 10 * stats::rnorm(N); y <- 50 + rho * (b - 50) + 10 * sqrt(1 - rho^2) * stats::rnorm(N) + sample(c(0, 5), 1) * g
    m <- stats::lm(y ~ g + b); co <- summary(m)$coefficients["g", ]; ci <- stats::confint(m)["g", ]; dg <- sample(1:2, 1)
    v <- round(c(mean(y[a]), stats::sd(y[a]), mean(y[!a]), stats::sd(y[!a]), mean(b[a]), stats::sd(b[a]), mean(b[!a]), stats::sd(b[!a])), dg)
    d <- do.call(.am_row, as.list(c(NA, n, v)))
    d$r <- round(stats::cor(stats::resid(stats::lm(y ~ g)), stats::resid(stats::lm(b ~ g))), 2)
    cbind(d, round(data.frame(md = co[1], se = co[2], lo = ci[1], up = ci[2]), dg), eta = round(co[3]^2 / (co[3]^2 + N - 3), 2), p = round(co[4], sample(2:3, 1)))
  }))
  base <- rows[, setdiff(names(.am_1), c("ancova_f", "reverse_ancova_f"))]
  named <- function(form, r) {
    x <- cbind(base, form); if (r) x$cov_outcome_r <- rows$r
    sum(vapply(metaConvert:::.flag_ancova_rows(x), function(z) any(grepl(.am_f, z)), NA))
  }
  for (r in c(FALSE, TRUE)) {
    expect_identical(named(data.frame(ancova_md = rows$md, ancova_md_se = rows$se), r), 0L)
    expect_identical(named(data.frame(ancova_md = rows$md, ancova_md_ci_lo = rows$lo, ancova_md_ci_up = rows$up), r), 0L)
    expect_identical(named(data.frame(etasq_adj = rows$eta), r), 0L)
    expect_identical(named(data.frame(ancova_md = rows$md, ancova_md_pval = rows$p), r), 0L)
  }
})

test_that("the check is not run where the formula does not hold", {
  expect_length(.am_hit(transform(.am_1, n_cov_ancova = 2)), 0)
  expect_length(.am_hit(transform(.am_1, n_exp = 2)), 0)
  expect_length(.am_hit(.am_1[, setdiff(names(.am_1), "mean_pre_sd_exp")]), 0)
  expect_length(.am_hit(.am_1, measure = "gw", scope = "crude"), 0)
})

test_that("SEs and confidence intervals are read as the SDs they give", {
  d <- .am_1
  d$mean_se_exp <- 8.56 / sqrt(32); d$mean_sd_exp <- NULL
  expect_match(.am_hit(d), "an F of 2\\.89 to 23 ")
})

test_that("the limits are options of convert_df()", {
  o <- function(...) list(flag_options = list(...))
  hit <- function(d, opt) do.call(.am_hit, c(list(d), opt))
  expect_length(hit(.am_2, o(ancova_f_hi_mult = 2)), 0)
  expect_length(hit(.am_3, o(ancova_f_lo_mult = 0.1)), 0)
  expect_length(hit(.am_5, o(ancova_f_r_range = c(-0.2, 0.98))), 0)
  expect_length(hit(.am_1, o(ancova_f_min = 200)), 0)
  expect_length(hit(.am_3, o(ancova_f_lo_min = 50)), 0)
  expect_warning(suppressMessages(summary(convert_df(.am_1, measure = "g", verbose = FALSE),
                                          flag_options = list(ancova_f_hi_mult = 3))), "convert_df")
  expect_warning(suppressMessages(convert_df(.am_1, measure = "g", verbose = FALSE,
                                             flag_options = list(ancova_f_r_range = 0.9))), "ancova_f_r_range")
})

# ---- the direction ----
.am_dir <- "^\\[(UNUSUAL|DISCORDANT)\\] Direction of the adjusted result"

test_that("an F read in the direction the means exclude is named with its reverse column", {
  # study 2: the exposed group is lower at any correlation, an F has no sign and is read as positive
  d <- transform(.am_2, ancova_f = 40, reverse_ancova_f = FALSE)
  f <- grep(.am_dir, .am_flags(d)[[1]], value = TRUE)
  expect_length(f, 1)
  expect_match(f, "'ancova_f' has no sign and is read as a higher score in the exposed group", fixed = TRUE)
  expect_match(f, "set 'reverse_ancova_f' to TRUE", fixed = TRUE)
  expect_length(grep(.am_dir, .am_flags(transform(d, reverse_ancova_f = TRUE))[[1]]), 0)
  # a sheet that reverses the means as well reads both in one direction
  expect_length(grep(.am_dir, .am_flags(transform(d, reverse_means = TRUE))[[1]]), 0)
  expect_length(grep(.am_dir, .am_flags(transform(d, reverse_means = TRUE, reverse_ancova_f = TRUE))[[1]]), 1)
})

test_that("an adjusted difference and adjusted means are read with their sign", {
  d <- .am_2; d$ancova_f <- NULL; d$reverse_ancova_f <- NULL
  expect_length(grep(.am_dir, .am_flags(transform(d, ancova_md = 5.6, ancova_md_se = 1.2))[[1]]), 1)
  expect_length(grep(.am_dir, .am_flags(transform(d, ancova_md = -5.6, ancova_md_se = 1.2))[[1]]), 0)
  up <- transform(d, ancova_mean_exp = 48, ancova_mean_nexp = 42, ancova_mean_se_exp = 0.9, ancova_mean_se_nexp = 0.9)
  f <- grep(.am_dir, .am_flags(up)[[1]], value = TRUE)
  expect_length(f, 1)
  expect_match(f, "'ancova_mean_exp' - 'ancova_mean_nexp' = 6", fixed = TRUE)
  expect_length(grep(.am_dir, .am_flags(transform(d, ancova_t = 4.1))[[1]]), 1)
})

test_that("the direction of a partial eta-squared and of an adjusted d is read", {
  d <- transform(.am_2[, !grepl("ancova_f", names(.am_2))], n_cov_ancova = 1)
  dir <- function(...) grep(.am_dir, .am_flags(transform(d, ...))[[1]], value = TRUE)
  # a partial eta-squared has no sign, as an F
  h <- dir(etasq_adj = 0.40)
  expect_length(h, 1)
  expect_match(h, "^\\[DISCORDANT\\] .*'etasq_adj' has no sign and is read as a higher score in the exposed group.*set 'reverse_etasq_adj' to TRUE")
  expect_length(dir(etasq_adj = 0.40, reverse_etasq_adj = TRUE), 0)
  # an adjusted d has its own, and follows 'reverse_d'
  h <- dir(cohen_d_adj = 0.9)
  expect_length(h, 1)
  expect_match(h, "^\\[DISCORDANT\\] .*'cohen_d_adj' = 0\\.9, where .*check the sign, the labels of the two groups and 'reverse_d'")
  expect_length(dir(cohen_d_adj = -0.9), 0)
  expect_length(dir(cohen_d_adj = 0.9, reverse_d = TRUE), 0)
  expect_match(dir(cohen_d_adj = -0.9, reverse_d = TRUE), "(reversed by 'reverse_d')", fixed = TRUE)
  # an F below 1 (0.016 is F = 0.96), and a d below its SE (0.25, and 0.18 at a correlation of 0.7), say nothing
  expect_identical(c(length(dir(etasq_adj = 0.018)), length(dir(etasq_adj = 0.016))), 1:0)
  expect_identical(c(length(dir(cohen_d_adj = 0.27)), length(dir(cohen_d_adj = 0.23))), 1:0)
  expect_identical(c(length(dir(cohen_d_adj = 0.23, cov_outcome_r = 0.7)), length(dir(cohen_d_adj = 0.17, cov_outcome_r = 0.7))), 1:0)
  # other covariates can turn it over
  for (q in c(NA, 3)) {
    expect_match(dir(etasq_adj = 0.40, n_cov_ancova = q), "^\\[UNUSUAL\\] .*covariates")
    expect_match(dir(cohen_d_adj = 0.9, n_cov_ancova = q), "^\\[UNUSUAL\\] .*covariates")
  }
})

test_that("the direction of a partial eta-squared and of an adjusted d of lm() is never against its row", {
  set.seed(52)
  rows <- do.call(rbind, lapply(1:300, function(k) {
    n <- sample(6:40, 2, replace = TRUE); N <- sum(n); rho <- stats::runif(1, 0.2, 0.9); g <- rep(1:0, n); a <- g == 1
    b <- 50 + 10 * stats::rnorm(N) + sample(c(-6, 0, 6), 1) * g
    y <- 50 + rho * (b - 50) + 10 * sqrt(1 - rho^2) * stats::rnorm(N) + sample(c(-7, 0, 7), 1) * g
    tt <- summary(stats::lm(y ~ g + b))$coefficients["g", ]
    d <- do.call(.am_row, as.list(c(NA, n, round(c(mean(y[a]), stats::sd(y[a]), mean(y[!a]), stats::sd(y[!a]), mean(b[a]), stats::sd(b[a]),
                                                   mean(b[!a]), stats::sd(b[!a])), 1))))
    data.frame(d[, !grepl("ancova_f", names(d))], n_cov_ancova = 1, up = tt[1] > 0, eta = round(tt[3]^2 / (tt[3]^2 + N - 3), 2),
               d = round(tt[1] / metaConvert:::.pool2(stats::sd(y[a]), stats::sd(y[!a]), n[1], n[2]), 2))
  }))
  hits <- function(...) sum(grepl(.am_dir, unlist(metaConvert:::.flag_ancova_rows(transform(rows, ...)))))
  expect_identical(hits(etasq_adj = eta, reverse_etasq_adj = !up), 0L)
  expect_identical(hits(cohen_d_adj = d), 0L)
  # the same rows with the direction turned over
  expect_gt(hits(etasq_adj = eta, reverse_etasq_adj = up), 80)
  expect_gt(hits(cohen_d_adj = -d), 80)
})

test_that("without baseline scores, only a direction no chance difference at baseline explains is read", {
  d <- .am_2[, !grepl("_pre_|ancova_f", names(.am_2))]
  expect_length(grep(.am_dir, .am_flags(transform(d, ancova_md = 5.6, ancova_md_se = 1.2))[[1]]), 1)
  expect_length(grep(.am_dir, .am_flags(transform(d, ancova_md = -5.6, ancova_md_se = 1.2))[[1]]), 0)
  # 0.4 SD at the end point: a difference at baseline can turn it over
  e <- transform(d, mean_nexp = 44)
  expect_length(grep(.am_dir, .am_flags(transform(e, ancova_md = 3, ancova_md_se = 1.2))[[1]]), 0)
})

test_that("a direction the means do not settle raises nothing", {
  # the baseline difference changes the sign of the adjusted difference with the correlation
  d <- .am_row(3, 30, 30, 21, 5, 20.4, 5, 22, 5, 20, 5)
  d$reverse_ancova_f <- TRUE
  expect_length(grep(.am_dir, .am_flags(d)[[1]]), 0)
  # a small adjusted difference
  e <- .am_2; e$ancova_f <- NULL; e$reverse_ancova_f <- NULL
  expect_length(grep(.am_dir, .am_flags(transform(e, ancova_md = 0.3, ancova_md_se = 1.2))[[1]]), 0)
  # a small F says little of its direction
  expect_length(grep(.am_dir, .am_flags(transform(.am_2, ancova_f = 0.4, reverse_ancova_f = FALSE))[[1]]), 0)
})

test_that("other covariates than the baseline score can turn the direction over: unusual, and named", {
  d <- .am_2; d$ancova_f <- NULL; d$reverse_ancova_f <- NULL
  d <- transform(d, ancova_md = 5.6, ancova_md_se = 1.2)
  dir <- function(x) grep(.am_dir, .am_flags(x)[[1]], value = TRUE)
  h <- dir(transform(d, n_cov_ancova = 1))
  expect_match(h, "^\\[DISCORDANT\\]")
  expect_no_match(h, "other covariates")
  expect_match(dir(d), "^\\[UNUSUAL\\] .*With no error, other covariates than the baseline score give this .*\\(then fill 'n_cov_ancova'\\)")
  expect_match(dir(transform(d, n_cov_ancova = 3)), "^\\[UNUSUAL\\] .*the 3 covariates of 'n_cov_ancova' give this when the groups differ on them")
  # an F has the same two levels
  f <- transform(.am_2, ancova_f = 40, reverse_ancova_f = FALSE)
  expect_match(dir(transform(f, n_cov_ancova = 1)), "^\\[DISCORDANT\\]")
  expect_match(dir(transform(f, n_cov_ancova = 2)), "^\\[UNUSUAL\\] .*the 2 covariates")
})

test_that("a difference smaller than its SE says nothing of its direction", {
  d <- .am_2; d$ancova_f <- NULL; d$reverse_ancova_f <- NULL; d$n_cov_ancova <- 1
  dir <- function(...) length(grep(.am_dir, metaConvert:::.flag_ancova_rows(transform(d, ...))[[1]]))
  # above, then below its SE: with the SE, the CI, the p-value and the residual SD of the difference
  expect_identical(c(dir(ancova_md = 1.5, ancova_md_se = 1.2), dir(ancova_md = 1.15, ancova_md_se = 1.42)), 1:0)
  expect_identical(c(dir(ancova_md = 1.5, ancova_md_ci_lo = -0.9, ancova_md_ci_up = 3.9),
                     dir(ancova_md = 1.5, ancova_md_ci_lo = -2.5, ancova_md_ci_up = 5.5)), 1:0)
  expect_identical(c(dir(ancova_md = 1.5, ancova_md_pval = 0.2), dir(ancova_md = 1.5, ancova_md_pval = 0.5)), 1:0)
  expect_identical(c(dir(ancova_md = 1.5, ancova_md_sd = 5), dir(ancova_md = 1.5, ancova_md_sd = 7)), 1:0)
  # two adjusted means with theirs
  m <- function(...) dir(ancova_mean_exp = 45.5, ancova_mean_nexp = 44, ...)
  expect_identical(c(m(ancova_mean_se_exp = 0.8, ancova_mean_se_nexp = 0.8), m(ancova_mean_se_exp = 1.2, ancova_mean_se_nexp = 1.2)), 1:0)
  expect_identical(c(m(ancova_mean_sd_exp = 5, ancova_mean_sd_nexp = 5), m(ancova_mean_sd_exp = 7, ancova_mean_sd_nexp = 7)), 1:0)
  # without its SE, the size of the difference decides, as before
  expect_identical(c(dir(ancova_md = 1.5), dir(ancova_md = 0.3)), 1:0)
})

test_that("a correct model with several covariates is never discordant", {
  set.seed(41)
  rows <- do.call(rbind, lapply(1:300, function(k) {
    n <- sample(8:40, 2, replace = TRUE); N <- sum(n); g <- rep(1:0, n); a <- g == 1
    b <- 50 + 10 * stats::rnorm(N); X <- matrix(stats::rnorm(2 * N), N) + 0.8 * g
    y <- 20 + 0.6 * b + 10 * c(X %*% stats::runif(2, -1, 1)) + 6 * stats::rnorm(N) + sample(c(-3, 0, 3), 1) * g
    m <- stats::lm(y ~ g + b + X); co <- summary(m)$coefficients["g", ]
    d <- do.call(.am_row, as.list(c(NA, n, round(c(mean(y[a]), stats::sd(y[a]), mean(y[!a]), stats::sd(y[!a]), mean(b[a]), stats::sd(b[a]),
                                                   mean(b[!a]), stats::sd(b[!a])), 2))))
    cbind(d, ancova_md = round(co[1], 2), ancova_md_se = round(co[2], 2), n_cov_ancova = sample(c(3, NA), 1),
          r = round(sqrt(1 - stats::deviance(m) / stats::deviance(stats::lm(y ~ g))), 2))
  }))
  rows$ancova_f <- NULL; rows$reverse_ancova_f <- NULL
  h <- unlist(metaConvert:::.flag_ancova_rows(rows))
  expect_gt(sum(grepl(.am_dir, h)), 5)
  expect_identical(sum(grepl("^\\[DISCORDANT\\] Direction", h)), 0L)
  # nor on the size of its F, with the multiple correlation of the model entered or not
  for (f in list(h, unlist(metaConvert:::.flag_ancova_rows(transform(rows, cov_outcome_r = r))))) {
    expect_gt(sum(grepl(.am_f, f)), 5)
    expect_identical(sum(grepl("^\\[DISCORDANT\\] F of the ANCOVA", f)), 0L)
  }
})

test_that("the messages go to the adjusted scope, and no estimate moves", {
  d <- transform(.am_1, cov_outcome_r = 0.7, n_cov_ancova = 1)
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE))))
  expect_false(grepl("F of the ANCOVA", s$flags_crude))
  expect_true(grepl("F of the ANCOVA", s$flags_adjusted))
  expect_equal(c(s$es_crude, s$es_adjusted), c(0.434546, 1.973457), tolerance = 1e-5)
  u <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = "g", verbose = FALSE, split_adjusted = FALSE))))
  expect_true(grepl("F of the ANCOVA", u$flags))
})
