## Lot 3 (2026-09-28), the standard error of measurement:
##   A3  V60 for a reported SEM or SDC interval too narrow for its n (benchmark: the SE at
##       the largest df the design allows, (n - 1)(k - 1); with sem_basis blank, k is the
##       larger of n_items and n_measurements, and the check is silent without n_items);
##   A5  E9b, a pool mixing SD x sqrt(1 - alpha) and SD x sqrt(1 - omega);
##   A6  V62, the scale SD computed on another sample than the reliability (scale_sd_n);
##   A7  retest_mean_diff: the agreement SEM sqrt(SD^2 + d^2/2) x sqrt(1 - ICC_A) at k = 2,
##       and C12 saying which case a row is in.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.sem_sum <- function(d, ...) {
  as.data.frame(.q(summary(.q(convert_df(d, measure = "sem", verbose = FALSE,
                                          split_adjusted = FALSE, ...)), flags = TRUE)))
}
.exact_ci <- function(sem, df) sem * sqrt(df / qchisq(c(0.975, 0.025), df))

test_that("V60 (SEM): an exact chi-square interval never fires, one three times too narrow does", {
  ci55 <- .exact_ci(2, 54)
  w <- log(ci55[2]) - log(ci55[1])
  narrow <- 2 * exp(c(-1, 1) * w / 6)
  d <- data.frame(study_id = c("exact", "narrow"), sem = 2, sem_ci_lo = c(ci55[1], narrow[1]),
                  sem_ci_up = c(ci55[2], narrow[2]), n_sample = 55, sem_basis = "test_retest")
  s <- .sem_sum(d)
  expect_false(grepl("narrower than the sample size", s$flags[1], fixed = TRUE))
  expect_match(s$flags[2], "[UNUSUAL] 'sem_ci_lo' / 'sem_ci_up' give a log-scale standard error",
               fixed = TRUE)
  expect_match(s$flags[2], "narrower than the sample size allows", fixed = TRUE)
  # every n from 5 to 1000, exact intervals at df = n - 1: silent
  ns <- c(5, 8, 10, 20, 50, 100, 300, 1000)
  cis <- t(vapply(ns, function(n) .exact_ci(3, n - 1), numeric(2)))
  de <- data.frame(study_id = paste0("n", ns), sem = 3, sem_ci_lo = cis[, 1], sem_ci_up = cis[, 2],
                   n_sample = ns, sem_basis = "test_retest")
  expect_false(any(grepl("narrower than the sample size", .sem_sum(de)$flags, fixed = TRUE)))
})

test_that("V60 (SEM) reads an SDC interval, and a reported SEM standard error", {
  d <- data.frame(study_id = c("sdc", "se"), sdc = c(5.5, NA), sdc_level = c(95, NA),
                  sdc_ci_lo = c(5.4, NA), sdc_ci_up = c(5.6, NA), sem = c(NA, 2),
                  sem_se = c(NA, 0.01), n_sample = 60, sem_basis = "test_retest")
  s <- .sem_sum(d)
  expect_match(s$flags[1], "'sdc_ci_lo' / 'sdc_ci_up' give", fixed = TRUE)
  expect_match(s$flags[2], "'sem_se' gives", fixed = TRUE)
})

test_that("V60 (SEM) uses the design's largest df", {
  # an internal-consistency SEM over 9 items with a bootstrap interval half as wide as the
  # n - 1 benchmark: legitimate (it is wider than the (n - 1)(k - 1) one)
  n <- 100
  half <- 0.45 * sqrt(1 / (2 * (n - 1))) * 2 * qnorm(0.975)
  d <- data.frame(study_id = c("ic", "blank"), sem = 2, sem_ci_lo = 2 * exp(-half / 2),
                  sem_ci_up = 2 * exp(half / 2), n_sample = n, n_items = 9,
                  sem_basis = c("internal_consistency", NA))
  expect_false(any(grepl("narrower than the sample size", .sem_sum(d)$flags, fixed = TRUE)))
  # the same interval declared test-retest over two occasions is too narrow
  d$sem_basis <- "test_retest"
  expect_true(all(grepl("narrower than the sample size", .sem_sum(d)$flags, fixed = TRUE)))
})

test_that("V60 (SEM) with sem_basis blank takes the larger count on the row, silent without n_items", {
  # (2026-09-29) an interval 0.3 times the benchmark at (n - 1)(9 - 1) df is too narrow
  # whichever basis the SEM has; the tree before this change said nothing on a blank basis
  n <- 100
  half <- 0.3 * sqrt(1 / (2 * (n - 1) * 8)) * 2 * qnorm(0.975)
  d <- data.frame(study_id = c("items", "no_items", "both"), sem = 2,
                  sem_ci_lo = 2 * exp(-half / 2), sem_ci_up = 2 * exp(half / 2),
                  n_sample = n, n_items = c(9, NA, 3), n_measurements = c(NA, NA, 9))
  s <- .sem_sum(d)
  expect_match(s$flags[1], "(9 items or occasions, the larger count on the row, as 'sem_basis' is blank, at n_sample = 100)",
               fixed = TRUE)
  expect_false(grepl("narrower than the sample size", s$flags[2], fixed = TRUE))
  expect_match(s$flags[3], "(9 items or occasions, the larger count", fixed = TRUE)
  # no false alarm from the fallback: exact intervals of a test-retest SEM (n - 1 df) and
  # of an internal-consistency one over 9 items ((n - 1) x 8 df), basis blank, n_items = 9
  ns <- c(5, 10, 30, 100, 1000)
  for (dfun in list(function(n) n - 1, function(n) (n - 1) * 8)) {
    cis <- t(vapply(ns, function(n) .exact_ci(3, dfun(n)), numeric(2)))
    de <- data.frame(study_id = paste0("n", ns), sem = 3, sem_ci_lo = cis[, 1],
                     sem_ci_up = cis[, 2], n_sample = ns, n_items = 9)
    expect_false(any(grepl("narrower than the sample size", .sem_sum(de)$flags, fixed = TRUE)))
  }
})

test_that("V62: an SD from another sample than the ICC is named, missing data are not", {
  d <- data.frame(study_id = c("kosters", "near", "none"), scale_sd = 5, icc = 0.8,
                  n_sample = 1019, n_measurements = 2, icc_type = "consistency",
                  scale_sd_n = c(3601, 1012, NA))
  s <- .sem_sum(d)
  expect_match(s$flags[1], "[UNUSUAL] 'scale_sd_n' = 3601 differs from 'n_sample' = 1019", fixed = TRUE)
  expect_false(grepl("scale_sd_n", s$flags[2], fixed = TRUE))
  expect_false(grepl("scale_sd_n", s$flags[3], fixed = TRUE))
  # it describes the SD route actually used: a reported SEM on the row is left alone
  d2 <- d[1, ]; d2$sem <- 2.1
  expect_false(grepl("scale_sd_n", .sem_sum(d2)$flags[1], fixed = TRUE))
  # and an alpha-based SEM gets it too
  d3 <- data.frame(study_id = "a", scale_sd = 5, cronbach_alpha = 0.85, n_items = 10,
                   n_sample = 300, scale_sd_n = 900)
  expect_match(.sem_sum(d3)$flags[1], "SD x sqrt(1 - alpha)", fixed = TRUE)
  # no number moves
  expect_equal(.sem_sum(d)$es, .sem_sum(d[, setdiff(names(d), "scale_sd_n")])$es, tolerance = 1e-15)
})

test_that("retest_mean_diff: the agreement SEM at k = 2, agreement ICCs only", {
  sd <- 5; icc <- 0.8; dbar <- -2
  r <- es_from_sd_reliability(scale_sd = sd, reliability = icc, n_sample = 100, k = 2,
                              reliability_type = "icc", icc_type = c("agreement", "consistency", NA),
                              retest_mean_diff = dbar, sem_to_es = "raw")
  expect_equal(r$sem[1], sqrt(sd^2 + dbar^2 / 2) * sqrt(1 - icc), tolerance = 1e-14)
  expect_equal(r$sem[2], sd * sqrt(1 - icc), tolerance = 1e-14)            # consistency: ignored
  expect_equal(r$sem[3], sqrt(sd^2 + dbar^2 / 2) * sqrt(1 - icc), tolerance = 1e-14)  # blank = agreement
  # more than two occasions: ignored (d is the contrast of two)
  r3 <- es_from_sd_reliability(scale_sd = sd, reliability = icc, n_sample = 100, k = 3,
                               reliability_type = "icc", icc_type = "agreement",
                               retest_mean_diff = dbar, sem_to_es = "raw")
  expect_equal(r3$sem, sd * sqrt(1 - icc), tolerance = 1e-14)
  # the identity behind it (audit script 62): with the pooled SD and McGraw-Wong's ICC(A,1),
  # (SD_p^2 + d^2/2 - MSE/n)(1 - ICC_A) is the variance-component agreement SEM^2
  set.seed(62)
  n <- 80
  p <- rnorm(n, 0, 1); y1 <- p + rnorm(n, 0, 0.5) + 0.3; y2 <- p + rnorm(n, 0, 0.5) - 0.3
  msr <- 2 * var((y1 + y2) / 2); mse <- var(y1 - y2) / 2; db <- mean(y1 - y2); msc <- n * db^2 / 2
  icc_a <- (msr - mse) / (msr + mse + 2 * (msc - mse) / n)
  sdp <- sqrt((var(y1) + var(y2)) / 2)
  expect_equal((sdp^2 + db^2 / 2 - mse / n) * (1 - icc_a), (msc - mse) / n + mse, tolerance = 1e-12)
  route <- es_from_sd_reliability(scale_sd = sdp, reliability = icc_a, n_sample = n, k = 2,
                                  reliability_type = "icc", icc_type = "agreement",
                                  retest_mean_diff = db, sem_to_es = "raw")$sem
  expect_equal(route^2, (msc - mse) / n + mse + mse / n * (1 - icc_a), tolerance = 1e-12)
})

test_that("retest_mean_diff reaches the pipeline, and C12 says which case the row is in", {
  d <- data.frame(study_id = c("with", "without"), scale_sd = 5, icc = 0.8, n_sample = 100,
                  n_measurements = 2, icc_type = "agreement", retest_mean_diff = c(-2, NA))
  s <- .sem_sum(d, sem_to_es = "raw")
  expect_equal(s$es[1], sqrt(25 + 2) * sqrt(0.2), tolerance = 1e-12)
  expect_equal(s$es[2], 5 * sqrt(0.2), tolerance = 1e-12)
  expect_match(s$flags[1], "[INFO] SEM from an absolute-agreement ICC, with the mean retest difference",
               fixed = TRUE)
  expect_match(s$flags[2], "[INFO] SEM from an absolute-agreement ICC: SD x sqrt(1 - ICC) sits below",
               fixed = TRUE)
  expect_match(s$flags[2], "'retest_mean_diff'", fixed = TRUE)
})

test_that("E9b: a pool mixing alpha- and omega-based SEMs is named, one coefficient is not", {
  d <- data.frame(study_id = c("a", "b", "c"), scale_sd = c(5, 6, 5.5),
                  cronbach_alpha = c(.85, NA, .82), omega = c(NA, .88, NA), n_items = 8,
                  n_sample = 200)
  s <- .sem_sum(d)
  expect_true(all(grepl("Pool mixes the coefficients behind internal-consistency SEMs", s$flags)))
  expect_match(s$flags[2], "SD x sqrt(1 - omega) (from sd_omega), but the pool also holds SD x sqrt(1 - alpha)",
               fixed = TRUE)
  s1 <- .sem_sum(d[c(1, 3), ])
  expect_false(any(grepl("Pool mixes the coefficients", s1$flags)))
  # scoped by flag_group, like E9
  d$grp <- c("x", "y", "x")
  s2 <- .sem_sum(d, flag_options = list(flag_group = "grp"))
  expect_false(any(grepl("Pool mixes the coefficients", s2$flags)))
})
