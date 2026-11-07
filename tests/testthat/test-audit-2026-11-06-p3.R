## Audit of the diff d2d8d14..8b318e1 (2026-11-06), psychometric fixes (corrector P3):
## nC-01 (Q4 of the maintainer), nC-02, nC-03, nC-04, nC-05 (Q1 = A), nC-06. Every block
## fails on 8b318e1 (audit/2026-11-06-diff-audit/fix/P3/proof_pre.txt). The expected values
## are computed here by hand (inverse Spearman-Brown, Bonett's closed form, the trigamma
## variance, the variance components of a two-way table), not by the functions under test.

skip_on_cran()

.q <- function(expr) suppressMessages(suppressWarnings(expr))

# The sources of the package actually loaded (the audited tree on a "pre" run), so that the
# documentation blocks read the roxygen of the tree under test; NULL in an installed package.
.p3_src <- function(...) {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  if (!(length(r) == 1L && nzchar(r))) return(NULL)
  f <- file.path(r, ...)
  if (!file.exists(f)) return(NULL)
  readLines(f, warn = FALSE)
}
# the roxygen block written just above `fun <- function`, as one string
.p3_rox <- function(lines, fun) {
  i <- grep(paste0("^", gsub(".", "\\.", fun, fixed = TRUE), " <- function"), lines)[1]
  if (is.na(i)) return("")
  j <- i - 1L
  while (j >= 1L && grepl("^#'", lines[j])) j <- j - 1L
  gsub("\\s+", " ", paste(sub("^#' ?", "", lines[(j + 1L):(i - 1L)]), collapse = " "))
}

# Spearman-Brown, inverted, and Bonett's closed-form SE of ln(1 - ICC), by hand
.sb1 <- function(rk, k) rk / (k - (k - 1) * rk)
.bonett_se <- function(rho, n, k) sqrt(2 * (1 + (k - 1) * rho)^2 / (k * (k - 1) * (n - 1)))

# ---------------------------------------------------------------------------------------
test_that("nC-01: a two-way model named with average measures and no definition is stepped down (Q4)", {
  rk <- 0.90; k <- 3; n <- 100
  r1 <- .sb1(rk, k)                                   # 0.75
  expect_equal(r1, 0.75, tolerance = 1e-12)
  labs <- c("Two-Way Random, Average Measures", "two-way mixed, average measures",
            "Two-way mixed effects, multiple raters/measurements", "two-way random average")
  # read as average measures: the default definition (absolute agreement) under the random
  # model, consistency under the mixed one (Q1 of the audit of 2026-11-07, mC-04)
  defs <- c("agreement", "consistency", "consistency", "agreement")
  expect_identical(.icc_type_resolve(labs), paste0(defs, "_average"))
  # ... and still known to name the model without the definition, read or not
  expect_identical(.icc_type_model_only(c(labs, "two-way mixed", "two-way random",
                                          "two-way mixed, single measures",
                                          "agreement", "Two-Way Mixed, Absolute Agreement, Average Measures",
                                          NA)),
                   c(rep(TRUE, 7), FALSE, FALSE, FALSE))
  # a two-way model alone, or with the single unit, stays unread (S6): never agreement in
  # silence
  expect_true(all(is.na(.icc_type_resolve(c("two-way mixed", "two-way random",
                                            "two-way mixed, single measures")))))
  expect_true(all(.icc_type_unrecognised(c("two-way mixed", "two-way random"))))
  # the route steps the ICC down and says that the definition is missing
  for (j in seq_along(labs)) {
    lab <- labs[j]
    expect_warning(i <- es_from_icc(rk, n_sample = n, n_measurements = k, icc_type = lab),
                   "not the definition", label = lab)
    expect_equal(i$icc, log(1 - r1), tolerance = 1e-12, label = lab)        # -1.3863
    expect_equal(i$icc_se, .bonett_se(r1, n, k), tolerance = 1e-12, label = lab)
    expect_identical(i$icc_type, defs[j], label = lab)
  }
  expect_equal(log(1 - r1), -1.3863, tolerance = 1e-4)
  # the SEM route too: SD 10 gives 10 sqrt(1 - 0.75) = 5, not 10 sqrt(0.1) = 3.16
  expect_warning(s <- es_from_sd_reliability(scale_sd = 10, reliability = rk, n_sample = n,
                                             k = k, reliability_type = "icc",
                                             icc_type = "Two-Way Random, Average Measures"),
                 "not the definition")
  expect_equal(s$sem_natural, 5, tolerance = 1e-12)
  # through convert_df(): the stepped-down estimate (-2.3026 on 8b318e1), and the
  # unreadable-label flag still says that the definition is missing
  d <- data.frame(study_id = "a", icc = rk, n_sample = n, n_measurements = k,
                  icc_type = "Two-Way Random, Average Measures")
  x <- .q(convert_df(d, measure = "icc", verbose = FALSE, split_adjusted = FALSE))
  sm <- .q(summary(x))
  expect_equal(sm$es, log(1 - r1), tolerance = 1e-12)
  expect_equal(sm$se, .bonett_se(r1, n, k), tolerance = 1e-12)
  iv <- paste(unlist(attr(x, "input_validation")), collapse = " | ")
  expect_match(iv, "'icc_type'", fixed = TRUE)
  expect_match(iv, "definition", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("nC-02: an icc_type label is read word by word, and ICC(a,b) with b > 1 is average measures", {
  labs <- c("consistency ICC", "agreement ICC", "absolute agreement ICC",
            "ICC(3,1) consistency", "ICC(2,1) absolute agreement",
            "Average measures ICC", "ICC average measures", "ICC(3,k) consistency",
            "two-way mixed consistency single measures",
            "two-way random absolute agreement average measures",
            "ICC(2,3)", "ICC(3,2)", "ICC(C,3)", "ICC(A,4)", "ICC(1,3)")
  expected <- c("consistency", "agreement", "agreement", "consistency", "agreement",
                "agreement_average", "agreement_average", "consistency_average",
                "consistency", "agreement_average",
                "agreement_average", "consistency_average", "consistency_average",
                "agreement_average", "agreement_average")
  expect_identical(.icc_type_resolve(labs), expected)
  expect_false(any(.icc_type_unrecognised(labs)))
  # the same as the labels the punctuation made readable before
  expect_identical(.icc_type_resolve(c("ICC consistency", "ICC(3,1) consistency")),
                   .icc_type_resolve(c("ICC - consistency", "ICC(3,1) - consistency")))
  # contradictions, unknown words, and a lone 'mixed' stay unread; the codes keep their
  # reading
  expect_true(all(is.na(.icc_type_resolve(c("agreement ICC(3,1)", "ICC(2,1) consistency",
                                            "mixed consistency", "ICC(2,1) 3 raters",
                                            "ICC(4,1)", "ICC(2,0)", "test-retest ICC")))))
  expect_identical(.icc_type_resolve(c("ICC(1,1)", "ICC(2,1)", "ICC(3,1)", "ICC(2,k)",
                                       "ICC(3,k)", "ICC(A,1)", "ICC(C,1)")),
                   c("agreement", "agreement", "consistency", "agreement_average",
                     "consistency_average", "agreement", "consistency"))
  # through convert_df(): an ICC(3,k) of 0.90 over 3 measurements is stepped down
  # (log(1 - 0.75) = -1.3863, -2.3026 on 8b318e1), with no unreadable-label flag
  d <- data.frame(study_id = c("a", "b"), icc = 0.90, n_sample = 100, n_measurements = 3,
                  icc_type = c("ICC(3,k) consistency", "ICC(2,3)"))
  x <- .q(convert_df(d, measure = "icc", verbose = FALSE, split_adjusted = FALSE))
  sm <- .q(summary(x, flags = TRUE))
  expect_equal(sm$es, rep(log(1 - .sb1(0.9, 3)), 2), tolerance = 1e-12)
  expect_false(any(grepl("Unrecognised 'icc_type'", unlist(attr(x, "input_validation")),
                         fixed = TRUE)))
  # a consistency ICC so labelled takes the consistency variance of the Fisher scale
  # (the exact variance of ln(F)/2), not the agreement one
  n <- 100; k <- 3
  v_exact <- (trigamma((n - 1) / 2) + trigamma((n - 1) * (k - 1) / 2)) / 4
  f <- es_from_icc(0.8, n_sample = n, n_measurements = k, icc_type = "consistency ICC",
                   icc_to_es = "fisher_tf")
  expect_equal(f$icc_se, sqrt(v_exact), tolerance = 1e-12)
  expect_identical(f$icc_type, "consistency")
})

# ---------------------------------------------------------------------------------------
test_that("nC-03: es_from_sd_reliability() names an unreadable alpha_type, omega_matrix or omega_type", {
  # the SEM of the default reading is returned (6 sqrt(1 - rho)), with a warning
  expect_warning(a <- es_from_sd_reliability(6, 0.85, n_sample = 200, k = 10,
                                             reliability_type = "alpha",
                                             alpha_type = "polychorc"),
                 "alpha_type")
  expect_equal(a$sem_natural, 6 * sqrt(1 - 0.85), tolerance = 1e-12)
  expect_warning(m <- es_from_sd_reliability(6, 0.85, n_sample = 200, k = 10,
                                             reliability_type = "omega",
                                             omega_matrix = "polycoric"),
                 "omega_matrix")
  expect_equal(m$sem_natural, 6 * sqrt(1 - 0.85), tolerance = 1e-12)
  expect_warning(o <- es_from_sd_reliability(6, 0.70, n_sample = 200, k = 10,
                                             reliability_type = "omega",
                                             omega_type = "omega-h (general factor)"),
                 "omega_type")
  expect_equal(o$sem_natural, 6 * sqrt(1 - 0.70), tolerance = 1e-12)
  # readable labels are silent, and a refused one still gives no SEM
  expect_no_warning(p <- es_from_sd_reliability(6, 0.85, n_sample = 200, k = 10,
                                                reliability_type = "alpha",
                                                alpha_type = "ordinal alpha"))
  expect_true(is.na(p$sem_natural))
  expect_no_warning(es_from_sd_reliability(6, 0.70, n_sample = 200, k = 10,
                                           reliability_type = "omega", omega_type = "total",
                                           omega_matrix = "pearson"))
  # convert_df() stores the columns normalised: its run does not repeat the warning
  d <- data.frame(study_id = "a", cronbach_alpha = 0.85, scale_sd = 6, n_sample = 200,
                  n_items = 10, alpha_type = "polychorc")
  w <- testthat::capture_warnings(convert_df(d, measure = "sem", verbose = FALSE))
  expect_false(any(grepl("alpha_type", w, fixed = TRUE)))
})

# ---------------------------------------------------------------------------------------
test_that("nC-04: a location-scale model is refused with a message, not an internal error", {
  skip_if_not_installed("metafor")
  set.seed(20261106)
  k <- 30
  d <- data.frame(x = stats::rnorm(k))
  d$vi <- 2 * 10 / ((10 - 1) * (200 - 2))
  d$yi <- log(1 - 0.85) + stats::rnorm(k, 0, 0.12) + stats::rnorm(k, 0, sqrt(d$vi))
  f_x <- metafor::rma(yi, vi, scale = ~ x, data = d)
  f_1 <- metafor::rma(yi, vi, scale = ~ 1, data = d)
  expect_length(f_x$tau2, k)
  for (f in list(f_x, f_1)) {
    expect_error(reliability_heterogeneity(f, threshold = 0.80), "location-scale")
    expect_error(reliability_heterogeneity(f, threshold = 0.80), "between-study variance")
    expect_error(sdc_mic_probability(f, mic = 5), "location-scale")
  }
  # the model without scale is still read: the share of true alphas at or above 0.80,
  # pnorm((mu - ln(1 - 0.8)) / tau) on the decreasing Bonett scale
  f0 <- metafor::rma(yi, vi, data = d)
  h <- reliability_heterogeneity(f0, threshold = 0.80)
  expect_equal(h$p_above, stats::pnorm((log(1 - 0.8) - as.numeric(f0$beta)) / sqrt(f0$tau2)),
               tolerance = 1e-10)
})

# ---------------------------------------------------------------------------------------
test_that("nC-05: compute_sem() steps an average-measures ICC down to one measurement (Q1 = A)", {
  # SD 10, ICC_k 0.90, k 3: ICC_1 = 0.75 and SEM = 10 sqrt(0.25) = 5.00 (3.16 on 8b318e1),
  # the value of es_from_sd_reliability()
  s <- compute_sem(sd = 10, icc = 0.90, n_sample = 100, n_measurements = 3, icc_type = "ICC(2,k)")
  expect_equal(s$sem, 10 * sqrt(1 - .sb1(0.90, 3)), tolerance = 1e-12)
  expect_equal(s$sem, 5, tolerance = 1e-12)
  r <- es_from_sd_reliability(10, 0.90, n_sample = 100, k = 3, reliability_type = "icc",
                              icc_type = "ICC(2,k)")
  expect_equal(s$sem, r$sem_natural, tolerance = 1e-12)
  # same-sample regime: df (n - 1)(k - 1) = 198, the exact chi-square interval
  df <- 99 * 2
  expect_equal(s$sem_se, 5 / sqrt(2 * df), tolerance = 1e-12)
  expect_equal(s$sem_ci_lo, 5 * sqrt(df / stats::qchisq(0.975, df)), tolerance = 1e-12)
  expect_equal(s$sem_ci_up, 5 * sqrt(df / stats::qchisq(0.025, df)), tolerance = 1e-12)
  # a reported SE of the average ICC goes with it, by the derivative k / (k - (k - 1) rho)^2
  se1 <- 0.02 * 3 / (3 - 2 * 0.90)^2
  t <- compute_sem(sd = 10, icc = 0.90, n_sample = 100, n_measurements = 3,
                   icc_type = "ICC(3,k)", icc_se = 0.02)
  expect_equal(t$sem, 5, tolerance = 1e-12)
  expect_equal(t$sem_se, sqrt(10^2 / (4 * 0.25) * se1^2 + 0.25 * 10^2 / (2 * 99)),
               tolerance = 1e-12)
  # the other average-measures spellings, row by row, beside a single-measurement row
  v <- compute_sem(sd = 10, icc = c(0.90, 0.90, 0.90), n_sample = 100, n_measurements = 3,
                   icc_type = c("average measures", "consistency, average measures",
                                "consistency"))
  expect_equal(v$sem, c(5, 5, 10 * sqrt(0.1)), tolerance = 1e-12)
  # without the k the ICC averages over: NA with a one-line warning
  w <- testthat::capture_warnings(
    u <- compute_sem(sd = 10, icc = 0.90, n_sample = 100, icc_type = "ICC(2,k)"))
  expect_length(w, 1L)
  expect_match(w, "n_measurements", fixed = TRUE)
  expect_false(grepl("\n", w, fixed = TRUE))
  expect_true(all(is.na(unlist(u))))
  # a single-measurement ICC is untouched
  expect_equal(compute_sem(sd = 10, icc = 0.85, n_sample = 100)$sem, 10 * sqrt(0.15),
               tolerance = 1e-12)
  src <- .p3_src("R", "psychometric_utils.R")
  skip_if(is.null(src), "package sources not available")
  rox <- .p3_rox(src, "compute_sem")
  expect_match(rox, "Spearman-Brown", fixed = TRUE)
  expect_match(rox, "average-measures", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("nC-06: ?es_from_sd_reliability says which SD goes with retest_mean_diff", {
  # Two occasions, variance components by hand: the agreement SEM is
  # sqrt(MSE + (MSC - MSE)/n). The correction sqrt(SD^2 + d^2/2) sqrt(1 - ICC_A) gives it
  # with the SD of each occasion pooled, and overshoots with the SD of all the scores.
  set.seed(1106)
  n <- 4000
  s <- stats::rnorm(n, 0, 8)
  y1 <- 50 + s + stats::rnorm(n, 0, 4)
  y2 <- 54 + s + stats::rnorm(n, 0, 4)                 # a shift of one error SD
  y <- cbind(y1, y2)
  gm <- mean(y)
  msr <- 2 * sum((rowMeans(y) - gm)^2) / (n - 1)
  msc <- n * sum((colMeans(y) - gm)^2) / (2 - 1)
  sse <- sum((y - outer(rowMeans(y), c(1, 1)) - outer(rep(1, n), colMeans(y)) + gm)^2)
  mse <- sse / ((n - 1) * (2 - 1))
  icc_a <- (msr - mse) / (msr + mse + 2 * (msc - mse) / n)
  sem_a <- sqrt(mse + (msc - mse) / n)
  dbar <- mean(y2 - y1)
  sd_w <- sqrt((stats::var(y1) + stats::var(y2)) / 2)
  sd_all <- stats::sd(c(y1, y2))
  sem_w <- es_from_sd_reliability(sd_w, icc_a, n_sample = n, k = 2, reliability_type = "icc",
                                  icc_type = "agreement", retest_mean_diff = dbar)$sem_natural
  sem_all <- es_from_sd_reliability(sd_all, icc_a, n_sample = n, k = 2,
                                    reliability_type = "icc", icc_type = "agreement",
                                    retest_mean_diff = dbar)$sem_natural
  expect_equal(sem_w / sem_a, 1, tolerance = 1e-3)
  expect_gt(sem_all / sem_a, 1.01)
  # the SD of all the scores alone still falls short
  expect_lt(sd_all * sqrt(1 - icc_a) / sem_a, 0.99)
  # and the page says it
  src <- .p3_src("R", "es_from_SEM.R")
  skip_if(is.null(src), "package sources not available")
  rox <- .p3_rox(src, "es_from_sd_reliability")
  expect_match(rox, "SD of one occasion", fixed = TRUE)
  expect_match(rox, "not the SD of all the scores", fixed = TRUE)
  expect_match(rox, "only half of that variance", fixed = TRUE)
  expect_match(rox, "would overstate the SEM", fixed = TRUE)
})
