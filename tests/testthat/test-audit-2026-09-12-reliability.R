# Independent regression cases for F1/F2/F3 and S2/S3 of the release audit.

test_that("HW reliability intervals retain the finite endpoint at one", {
  expected_bounds <- 1 - (1 - c(.8, 1))^(1 / 3)
  expected_se <- diff(expected_bounds) / (2 * qnorm(.975))
  for (nk in list(list(), list(n_sample = 100, n_items = 10))) {
    a <- do.call(es_from_cronbach_alpha, c(list(
      cronbach_alpha = .9, cronbach_alpha_ci_lo = .8,
      cronbach_alpha_ci_up = 1, alpha_to_es = "hakstian_whalen"), nk))
    w <- do.call(es_from_omega, c(list(
      omega = .9, omega_ci_lo = .8, omega_ci_up = 1,
      omega_to_es = "hakstian_whalen"), nk))
    expect_equal(a$alpha_se, as.numeric(expected_se), tolerance = 1e-12)
    expect_equal(w$omega_se, as.numeric(expected_se), tolerance = 1e-12)
    expect_equal(c(a$alpha_ci_lo, a$alpha_ci_up), expected_bounds)
    expect_equal(c(w$omega_ci_lo, w$omega_ci_up), expected_bounds)
    expect_identical(a$alpha_se_source, "reported_ci")
    expect_identical(w$omega_se_source, "reported_ci")
  }
  a_se <- es_from_cronbach_alpha(.9, cronbach_alpha_se = .02,
    cronbach_alpha_ci_lo = .8, cronbach_alpha_ci_up = 1,
    alpha_to_es = "hakstian_whalen")
  expect_equal(a_se$alpha_se, .02 / (3 * .1^(2 / 3)))
  expect_identical(a_se$alpha_se_source, "reported_se")
  expect_equal(a_se$alpha_ci_up, 1)
})

test_that("HW endpoint repair retains coefficient and logarithmic boundary guards", {
  for (method in c("bonett", "hakstian_whalen")) {
    a <- es_from_cronbach_alpha(1, 100, 10,
      cronbach_alpha_ci_lo = .8, cronbach_alpha_ci_up = 1, alpha_to_es = method)
    w <- es_from_omega(1, n_sample = 100, n_items = 10,
      omega_ci_lo = .8, omega_ci_up = 1, omega_to_es = method,
      omega_se_source = "closed_form")
    expect_true(is.na(a$alpha_se))
    expect_true(is.na(w$omega_se))
  }
  a <- es_from_cronbach_alpha(.9, 100, 10,
    cronbach_alpha_ci_lo = .8, cronbach_alpha_ci_up = 1)
  w <- es_from_omega(.9, omega_ci_lo = .8, omega_ci_up = 1)
  expect_identical(a$alpha_se_source, "closed_form")
  expect_true(is.na(w$omega_se))
  for (up in c(1.01, Inf)) {
    bad <- es_from_cronbach_alpha(.9, cronbach_alpha_ci_lo = .8,
      cronbach_alpha_ci_up = up, alpha_to_es = "hakstian_whalen")
    expect_true(is.na(bad$alpha_se))
  }
})

test_that("negative average ICCs match independently derived ANOVA ICCs", {
  # Two centred orthogonal vectors give MSR = 2, MSE = 6: ICC(3,k) = -2
  # and ICC(3,1) = (2 - 6) / (2 + 6) = -.5. No package helper is the oracle.
  s <- as.numeric(scale(seq(-1, 1, length.out = 30)))
  d <- as.numeric(scale(s^2)) * sqrt(3)
  y <- cbind(s + d, s - d)
  n <- nrow(y); k <- ncol(y)
  msr <- k * sum((rowMeans(y) - mean(y))^2) / (n - 1)
  resid <- sweep(sweep(y, 1, rowMeans(y)), 2, colMeans(y)) + mean(y)
  mse <- sum(resid^2) / ((n - 1) * (k - 1))
  rho_avg <- 1 - mse / msr
  rho_single <- (msr - mse) / (msr + (k - 1) * mse)
  expect_equal(rho_avg, -2)
  expect_equal(rho_single, -.5)
  for (method in c("raw", "bonett")) {
    avg <- es_from_icc(rho_avg, n, k, icc_type = "ICC(3,k)", icc_to_es = method)
    single <- es_from_icc(rho_single, n, k, icc_type = "ICC(3,1)", icc_to_es = method)
    expect_equal(avg[c("icc", "icc_se", "icc_ci_lo", "icc_ci_up")],
                 single[c("icc", "icc_se", "icc_ci_lo", "icc_ci_up")])
    expected_se <- sqrt(2 * (1 + (k - 1) * rho_single)^2 /
                          (k * (k - 1) * (n - 1)))
    if (method == "raw") expected_se <- (1 - rho_single) * expected_se
    expect_equal(avg$icc_se, expected_se)
  }
  sheet <- data.frame(study_id = c("average", "single"),
    icc = c(rho_avg, rho_single), n_sample = n, n_measurements = k,
    icc_type = c("ICC(3,k)", "ICC(3,1)"))
  result <- suppressMessages(summary(convert_df(sheet, measure = "icc",
    icc_to_es = "raw", verbose = FALSE, split_adjusted = FALSE), flags = TRUE))
  expect_equal(result$es, rep(rho_single, 2))
  expect_false(any(grepl("Out-of-range ICC|Impossible ICC", result$flags)))
  expect_true(grepl("stepped down", result$flags[1]))
})

test_that("average ICC confidence bounds below minus one retain their reported precision", {
  n <- 10; k <- 2; rho <- .5
  # Exact F limits for the ratio MSR/MSE, hence for ICC(3,k) = 1 - MSE/MSR.
  bounds <- 1 - (1 - rho) * qf(c(.975, .025), n - 1, (n - 1) * (k - 1))
  expect_lt(bounds[1], -1)
  single_bounds <- bounds / (k - (k - 1) * bounds)
  for (method in c("raw", "bonett")) {
    got <- es_from_icc(rho, n, k, icc_type = "ICC(3,k)",
      icc_ci_lo = bounds[1], icc_ci_up = bounds[2], icc_to_es = method)
    expected_bounds <- if (method == "raw") single_bounds else sort(log(1 - single_bounds))
    expect_identical(got$icc_se_source, "reported_ci")
    expect_equal(got$icc_se, diff(expected_bounds) / (2 * qnorm(.975)))
    expect_equal(c(got$icc_ci_lo, got$icc_ci_up), expected_bounds)
  }
  sheet <- data.frame(icc = rho, n_sample = n, n_measurements = k,
    icc_type = "ICC(3,k)", icc_ci_lo = bounds[1], icc_ci_up = bounds[2])
  result <- suppressMessages(summary(convert_df(sheet, measure = "icc",
    icc_to_es = "raw", verbose = FALSE, split_adjusted = FALSE), flags = TRUE))
  expect_equal(result$se, diff(single_bounds) / (2 * qnorm(.975)), tolerance = 1e-4)
  expect_false(grepl("Out-of-range ICC", result$flags))
  # An average-scale reported SE must also be mapped by its own derivative.
  got <- es_from_icc(-2, n_measurements = 2, icc_type = "ICC(3,k)",
    icc_se = .4, icc_to_es = "raw")
  expect_equal(got$icc_se, .4 * 2 / (2 - (-2))^2)
})

test_that("ICC validation distinguishes average and single coefficient domains", {
  for (rho in c(-100, -2, -1, 0, .999)) {
    got <- es_from_icc(rho, 30, 3, icc_type = "ICC(3,k)", icc_to_es = "raw")
    expect_equal(got$icc, rho / (3 - 2 * rho))
  }
  for (rho in c(-Inf, Inf, 1.01, 1.5, 2)) {
    got <- es_from_icc(rho, 30, 3, icc_type = "ICC(3,k)")
    expect_true(is.na(got$icc))
  }
  expect_true(is.na(es_from_icc(-2, 30, 2, icc_type = "ICC(3,1)")$icc))
  expect_true(is.na(es_from_icc(-2, 30, icc_type = "ICC(3,k)")$icc))
  expect_equal(es_from_icc(-1, 30, 2, icc_type = "ICC(3,1)", icc_to_es = "raw")$icc, -1)
  x <- data.frame(icc = c(-2, -2, 1.01), n_sample = 30, n_measurements = 2,
    icc_type = c("ICC(3,k)", "ICC(3,1)", "ICC(3,k)"))
  checked <- .validate_input_data(x, measure = "icc", verbose = FALSE)
  expect_equal(checked$data$icc[1], -2)
  expect_true(all(is.na(checked$data$icc[2:3])))
})

test_that("direct RD routes recycle scalars before computing converted effects", {
  rd <- .1; se <- c(.01, .02); p0 <- c(.2, .3); p1 <- p0 - rd
  expected <- data.frame(logor = log(p1 * (1 - p0) / (p0 * (1 - p1))),
    logor_se = se / (p1 * (1 - p1)), logrr = log(p1 / p0),
    logrr_se = se / p1, rd = rep(rd, 2), rd_se = se,
    nnt = rep(1 / rd, 2), nnt_se = se / rd^2)
  got <- es_from_rd_se(rd, se, baseline_risk = p0)
  expect_equal(got[names(expected)], expected)
  for (route in c("se", "ci", "pval")) {
    fn <- get(paste0("es_from_rd_", route))
    args <- switch(route, se = list(rd_se = se),
      ci = list(rd_ci_lo = rd - qnorm(.975) * se, rd_ci_up = rd + qnorm(.975) * se),
      pval = list(rd_pval = 2 * pnorm(-abs(rd / se))))
    got <- do.call(fn, c(list(rd = rd, baseline_risk = p0), args))
    expect_equal(got[names(expected)], expected, info = route)
    # one direction flag per estimate column, its p-value route included (QH9 of the broad audit of
    # 59f8bb0, 2026-11-22: reverse_rd_pval is gone)
    reverse_name <- "reverse_rd"
    args[[reverse_name]] <- c(FALSE, TRUE)
    reversed <- do.call(fn, c(list(rd = rd, baseline_risk = p0), args))
    expect_equal(reversed$nnt, c(10, -10), info = route)
    expect_equal(reversed$nnt_se, c(1, 2), info = route)
    expect_error(do.call(fn, c(list(rd = rep(.1, 3), baseline_risk = p0), args)),
      "length", info = route)
  }
})

test_that("V44 treats a score distribution and its reversal symmetrically", {
  x <- data.frame(study_id = c("floor", "ceiling", "middle"), cronbach_alpha = .88,
    n_sample = 300, n_items = 8, n_response_categories = 5,
    item_min = 1, scale_mean = c(12.8, 48 - 12.8, 24))
  result <- suppressMessages(summary(convert_df(x, measure = "alpha",
    verbose = FALSE, split_adjusted = FALSE), flags = TRUE))
  flagged <- grepl("[Ff]loor effect|[Cc]eiling effect", result$flags)
  expect_identical(flagged, c(TRUE, TRUE, FALSE))
  expect_true(grepl("Ceiling effect", result$flags[2]))
  expect_equal(result$es[1], result$es[2])
  expect_equal(result$se[1], result$se[2])
  expect_true(all(grepl("\\[UNUSUAL\\]", result$flags[1:2])))
})

test_that("V44 uses only the requested coefficient and the SE source actually available", {
  x <- data.frame(cronbach_alpha = .88, omega = .9, omega_se = .01,
    n_sample = 300, n_items = 8, n_response_categories = 5,
    item_min = 1, scale_mean = 12.8)
  flagged <- function(x, measure, ...) {
    s <- suppressMessages(summary(convert_df(x, measure = measure, verbose = FALSE,
      split_adjusted = FALSE, ...), flags = TRUE))
    grepl("[Ff]loor effect|[Cc]eiling effect", s$flags)
  }
  expect_false(flagged(x, "omega"))
  expect_false(flagged(x, "omega", omega_se_source = "closed_form"))
  expect_true(flagged(x, "alpha"))
  x$cronbach_alpha_se <- .01
  x$omega_se <- NA_real_
  expect_true(flagged(x, "omega", omega_se_source = "closed_form"))
  expect_false(flagged(x, "alpha"))
  # A single CI endpoint does not supply an uncertainty; the fallback still runs.
  x$cronbach_alpha_se <- NA_real_
  x$cronbach_alpha_ci_lo <- .8
  expect_true(flagged(x, "alpha"))
  x$cronbach_alpha_ci_up <- 1
  expect_false(flagged(x, "alpha", alpha_to_es = "hakstian_whalen"))
  expect_true(flagged(x, "alpha", alpha_to_es = "bonett"))
  x$n_sample <- 2
  checked <- .validate_input_data(x, measure = "alpha", verbose = FALSE)
  expect_false(any(grepl("Floor effect", checked$issues)))
})
