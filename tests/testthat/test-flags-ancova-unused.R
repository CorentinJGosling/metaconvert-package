# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## An adjusted result without 'cov_outcome_r' (R/internal_flags_ancova.R): it gives no adjusted effect size, and
## the row says so. Two adjusted statistics are compared without any correlation chosen: the F, the t, the
## p-value, the partial eta-squared and the difference with its SE carry the same factor sqrt(1 - r^2), which
## cancels between them, and only an adjusted d (over the raw SD) depends on r.

.au_sum <- function(d, measure = "g", ...) {
  as.data.frame(suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...)))))
}
.au_msg <- function(d, ...) {
  f <- .au_sum(d, ...)
  f <- if ("flags_adjusted" %in% names(f)) f$flags_adjusted else f$flags
  lapply(strsplit(f, "; ", fixed = TRUE), function(x) x[!is.na(x) & nzchar(x)])
}
.au_info <- function(d, ...) grep("^\\[INFO\\] 'cov_outcome_r' is missing", .au_msg(d, ...)[[1]], value = TRUE)
.au_disc <- function(d, ...) grep("^\\[DISCORDANT\\] Adjusted statistics", .au_msg(d, ...)[[1]], value = TRUE)
.au_base <- data.frame(study_id = "study 1", n_exp = 18, n_nexp = 16, n_cov_ancova = 1)

test_that("an adjusted statistic left without a correlation is said, and still gives no estimate", {
  d <- cbind(.au_base, ancova_f = 24.391)
  s <- .au_sum(d)
  expect_true(is.na(s$es_adjusted))
  h <- .au_info(d)
  expect_length(h, 1)
  expect_match(h, "no adjusted effect size is computed from 'ancova_f'", fixed = TRUE)
  expect_match(h, "within-group correlation", fixed = TRUE)
  expect_true(is.na(s$flags_crude) || !grepl("cov_outcome_r", s$flags_crude))
  # under each measure the correlation opens, and in the single column
  for (m in c("d", "r", "z", "logor")) expect_length(.au_info(d, measure = m), 1)
  expect_length(.au_info(d, split_adjusted = FALSE), 1)
  # an unadjusted effect beside it does not hide the note
  expect_length(.au_info(cbind(d, mean_exp = 12, mean_sd_exp = 5, mean_nexp = 10, mean_sd_nexp = 5)), 1)
})

test_that("the note names what the correlation would open, and only that", {
  expect_match(.au_info(cbind(.au_base, ancova_md = 3, ancova_md_se = 1.2, etasq_adj = 0.1)),
               "from 'etasq_adj', 'ancova_md'|from 'ancova_md', 'etasq_adj'")
  expect_match(.au_info(cbind(.au_base, ancova_mean_exp = 13, ancova_mean_nexp = 10, ancova_mean_se_exp = 1,
                              ancova_mean_se_nexp = 1)), "from 'ancova_mean_exp'", fixed = TRUE)
  # a difference alone needs more than a correlation
  expect_length(.au_info(cbind(.au_base, ancova_md = 3)), 0)
  # so does a row without its group sizes
  expect_length(.au_info(transform(cbind(.au_base, ancova_f = 24.391), n_exp = NA_real_)), 0)
  # a raw mean difference needs no correlation, and an F gives none
  expect_length(.au_info(cbind(.au_base, ancova_md = 3, ancova_md_se = 1.2), measure = "md"), 0)
  expect_length(.au_info(cbind(.au_base, ancova_f = 24.391), measure = "md"), 0)
  # a row with its correlation, a row without adjusted statistics
  expect_length(.au_info(cbind(.au_base, ancova_f = 24.391, cov_outcome_r = 0.5)), 0)
  expect_length(.au_info(cbind(.au_base, mean_exp = 12, mean_sd_exp = 5, mean_nexp = 10, mean_sd_nexp = 5)), 0)
})

test_that("a residual SD keeps its own message, and the note comes with it", {
  d <- cbind(.au_base, ancova_mean_exp = 13, ancova_mean_nexp = 10, ancova_mean_sd_exp = 4, ancova_mean_sd_nexp = 4)
  p <- cbind(.au_base, ancova_mean_exp = 13, ancova_mean_nexp = 10, ancova_mean_sd_pooled = 4)
  e <- cbind(.au_base, ancova_md = 3, ancova_md_sd = 4)
  for (x in list(d, p, e)) {
    expect_length(grep("ANCOVA residual SD provided", .au_msg(x)[[1]]), 1)
    expect_length(.au_info(x), 1)
    # one adjusted statistic, nothing to compare it with; and a raw mean difference needs no correlation
    expect_length(.au_disc(x), 0)
    expect_length(.au_info(x, measure = "md"), 0)
    expect_length(.au_info(transform(x, cov_outcome_r = 0.5)), 0)
  }
  expect_match(.au_info(d), "computed from 'ancova_mean_exp'", fixed = TRUE)
  expect_match(.au_info(cbind(e, ancova_f = 5.1)), "computed from 'ancova_f', 'ancova_md'", fixed = TRUE)
})

test_that("two adjusted means with their residual SDs are compared with the other statistics of the row", {
  # t = 3 / (4 * sqrt(1 / 18 + 1 / 16)) = 2.18, whatever the correlation
  d <- cbind(.au_base, ancova_mean_exp = 13, ancova_mean_nexp = 10, ancova_mean_sd_exp = 4, ancova_mean_sd_nexp = 4)
  h <- .au_disc(cbind(d, ancova_f = 24.391))
  expect_length(h, 1)
  expect_match(h, "'ancova_f' = 24.391 and the adjusted means with their SDs give a t of 4.94 and 2.18", fixed = TRUE)
  # the pooled SD, and the difference with its residual SD
  p <- cbind(.au_base, ancova_mean_exp = 13, ancova_mean_nexp = 10, ancova_mean_sd_pooled = 4, ancova_f = 24.391)
  expect_match(.au_disc(p), "the adjusted means with their pooled SD give a t of 4.94 and 2.18", fixed = TRUE)
  expect_match(.au_disc(cbind(.au_base, ancova_md = 3, ancova_md_sd = 4, ancova_f = 24.391)),
               "'ancova_md' = 3 with its residual SD give a t of 4.94 and 2.18", fixed = TRUE)
  # an SE entered as the SD of the adjusted means: 3 / (0.94 * k) = 9.29
  expect_length(.au_disc(cbind(transform(d, ancova_mean_sd_exp = 0.94, ancova_mean_sd_nexp = 0.94), ancova_f = 4.75)), 1)
  # silent: their own F, and a t less than twice as large, as for their SEs
  expect_length(.au_disc(cbind(d, ancova_f = 4.77)), 0)
  expect_length(.au_disc(cbind(d, ancova_f = 16)), 0)
  # one row with the SDs and the SEs of the same adjusted means
  expect_length(.au_disc(cbind(d, ancova_mean_se_exp = 0.94, ancova_mean_se_nexp = 1)), 0)
})

test_that("the t of the residual SDs is that of lm()", {
  set.seed(4)
  bad <- vapply(1:150, function(k) {
    n <- sample(6:40, 2, replace = TRUE); g <- rep(1:0, n); b <- stats::rnorm(sum(n))
    y <- sample(c(0, 1), 1) * g + 0.7 * b + stats::rnorm(sum(n))
    m <- stats::lm(y ~ g + b); co <- summary(m)$coefficients["g", ]; s <- summary(m)$sigma
    x <- data.frame(study_id = "study 1", n_exp = n[1], n_nexp = n[2], n_cov_ancova = 1, ancova_f = round(co[3]^2, 2),
                    ancova_mean_exp = round(co[1], 2), ancova_mean_nexp = 0, ancova_mean_sd_exp = round(s, 2), ancova_mean_sd_nexp = round(s, 2))
    any(grepl("DISCORDANT", metaConvert:::.ancova_unused_notes(x, "g", FALSE)[[1]]))
  }, NA)
  expect_identical(sum(bad), 0L)
})

test_that("two adjusted statistics give the correlation at which they agree", {
  # the row of the request: they agree at the correlation of the article
  d <- cbind(.au_base, ancova_f = 24.391, cohen_d_adj = 0.39)
  h <- .au_info(d)
  expect_match(h, "'cohen_d_adj' and 'ancova_f' agree at a correlation of 0.97", fixed = TRUE)
  expect_length(.au_disc(d), 0)
  # the correlation of the note makes the two routes agree
  r <- as.numeric(sub(".*correlation of ([0-9.]+[0-9]).*", "\\1", h))
  k <- .au_sum(transform(d, cov_outcome_r = r))
  expect_false(grepl("DISCORDANT", k$flags_adjusted))
  expect_length(.au_disc(transform(d, cov_outcome_r = 0.975)), 0)
})

test_that("a d over the residual SD is not read as a correlation of 0", {
  # t * sqrt(1 / n1 + 1 / n2) = 1.697
  h <- .au_info(cbind(.au_base, ancova_f = 24.391, cohen_d_adj = 1.69))
  expect_match(h, "divided by the residual SD", fixed = TRUE)
  expect_false(grepl("agree at a correlation", h))
})

test_that("statistics that no correlation reconciles are discordant", {
  # an adjusted d above what the F gives at any correlation
  h <- .au_disc(cbind(.au_base, ancova_f = 4.2, cohen_d_adj = 1.4))
  expect_length(h, 1)
  expect_match(h, "no correlation with the covariate reconciles 'cohen_d_adj' = 1.4 with 'ancova_f' = 4.2", fixed = TRUE)
  expect_match(h, "0.7 at most", fixed = TRUE)
  # an F and a difference with its SE: the correlation cancels between them
  g <- .au_disc(cbind(.au_base, ancova_f = 24.391, ancova_md = 3, ancova_md_se = 1.4))
  expect_length(g, 1)
  expect_match(g, "'ancova_f' = 24.391 and 'ancova_md' = 3 with its SE", fixed = TRUE)
  expect_match(g, "t of 4.94 and 2.14", fixed = TRUE)
  # an exact p-value, and one that may be a bound
  expect_length(.au_disc(cbind(.au_base, ancova_f = 24.391, ancova_f_pval = 0.21)), 1)
  expect_length(.au_disc(cbind(.au_base, ancova_f = 24.391, ancova_f_pval = 0.05)), 0)
})

test_that("statistics of one analysis stay silent, rounding allowed for", {
  # F = 5.06, t = 2.25, difference 2.7 (1.2), p = .032 of one ANCOVA
  d <- cbind(.au_base, ancova_f = 5.06, ancova_t = 2.25, ancova_md = 2.7, ancova_md_se = 1.2, ancova_f_pval = 0.032,
             etasq_adj = 0.14)
  expect_length(.au_disc(d), 0)
  # a partial eta-squared computed with a few participants less: 23 error degrees of freedom for 31
  expect_length(.au_disc(cbind(.au_base, ancova_f = 59.62, etasq_adj = 0.7)), 0)
  # one decimal: 0.5 (0.2) is a t of 1.8 to 3.67
  expect_length(.au_disc(cbind(.au_base, ancova_f = 11.5, ancova_md = 0.5, ancova_md_se = 0.2)), 0)
  # the SEs of two adjusted means are not that of their difference in a model with more terms
  e <- cbind(.au_base, ancova_mean_exp = 13, ancova_mean_nexp = 10, ancova_mean_se_exp = 1.1, ancova_mean_se_nexp = 1.1,
             ancova_f = 6.5)
  expect_length(.au_disc(e), 0)
  # an SD entered as the SE of the adjusted means is far beyond that
  expect_length(.au_disc(transform(e, ancova_mean_se_exp = 4.7, ancova_mean_se_nexp = 4.4)), 1)
  # an F of another sign convention, a negative t or d
  expect_length(.au_disc(cbind(.au_base, ancova_f = 5.06, ancova_t = -2.25, cohen_d_adj = -0.6)), 0)
})

test_that("with the correlation entered, the comparison is that of the routes", {
  d <- cbind(.au_base, ancova_f = 4.2, cohen_d_adj = 1.4, cov_outcome_r = 0.5)
  expect_length(.au_disc(d), 0)
  expect_true(grepl("DISCORDANT", .au_sum(d)$flags_adjusted))
})
