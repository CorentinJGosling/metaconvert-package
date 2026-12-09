# Fixes of the audit of 2026-11-02 (second round), binary / correlation / user-input routes
# (FX2). Every block fails on d2d8d14. Expected values are computed by hand (formulas in
# the comments) or with metafor, never by the function under test.

J_exact <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))
z975 <- qnorm(.975)
# the R sources of the loaded package (pre_tree or the working tree); absent once installed
src_lines <- function(file) {
  p <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", file)
  if (!file.exists(p)) return(NULL)
  paste(readLines(p, warn = FALSE), collapse = "\n")
}
# summary() of convert_df(), without its console header and its warnings
summ <- function(dat, ...) {
  out <- NULL
  utils::capture.output(out <- suppressWarnings(suppressMessages(
    summary(convert_df(dat, verbose = FALSE, ...)))))
  out
}

test_that("C-02 / E-04: a user label with surrounding spaces is read as the label", {
  r <- suppressWarnings(suppressMessages(es_from_user_crude(
    "or ", 2.5, user_ci_lo_crude = 1.2, user_ci_up_crude = 5.2,
    user_es_target_measure_crude = "g", n_exp = 120, n_nexp = 44)))
  se_log <- (log(5.2) - log(1.2)) / (2 * z975)
  expect_equal(r$g, log(2.5) * sqrt(3) / pi * J_exact(162), tolerance = 1e-10)
  expect_equal(r$g_se, se_log * sqrt(3) / pi * J_exact(162), tolerance = 1e-10)
  # E-04: 'prop ' under measure = "r" is refused like 'prop', not pooled as r = 0.88
  dat <- data.frame(study_id = c("A", "B"), user_es_crude = c(0.88, NA),
                    user_ci_lo_crude = c(0.75, NA), user_ci_up_crude = c(1.01, NA),
                    user_es_original_measure_crude = c("prop ", NA),
                    pearson_r = c(NA, 0.3), n_sample = c(100, 80))
  s <- summ(dat, measure = "r")
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 0.3)
})

test_that("C-03: a synonym is read, a label that names no measure is refused (Q2 = A)", {
  se_log <- (log(5.2) - log(1.2)) / (2 * z975)
  r <- suppressWarnings(suppressMessages(es_from_user_crude(
    "Odds Ratio", 2.5, user_ci_lo_crude = 1.2, user_ci_up_crude = 5.2,
    user_es_target_measure_crude = "g", n_exp = 120, n_nexp = 44)))
  expect_equal(r$g, log(2.5) * sqrt(3) / pi * J_exact(162), tolerance = 1e-10)
  u <- es_from_user_crude("Cohen's d", 0.5, 0.2, user_es_target_measure_crude = "g",
                          n_exp = 50, n_nexp = 50)
  expect_equal(u$g, 0.5 * J_exact(98), tolerance = 1e-10)
  u <- es_from_user_crude("hedges g", 0.45, 0.2, user_es_target_measure_crude = "d",
                          n_exp = 60, n_nexp = 60)
  expect_equal(u$d, 0.45 / J_exact(118), tolerance = 1e-10)
  # unknown, ambiguous and natural-scale VR labels: NA with a warning naming the label
  expect_warning(u <- es_from_user_crude("banana", 0.45, 0.1, user_es_target_measure_crude = "r",
                                         n_sample = 100), "'banana' names no effect size measure")
  expect_true(is.na(u$r))
  expect_warning(u <- es_from_user_crude("smd", 0.45, 0.1, user_es_target_measure_crude = "r",
                                         n_sample = 100), "type 'd' or 'g'")
  expect_true(is.na(u$r))
  expect_warning(u <- es_from_user_crude("vr", 1.6, 0.1, user_es_target_measure_crude = "logvr"),
                 "'logvr'")
  expect_true(is.na(u$logvr))
  # a label naming a non-converted measure is refused under another measure, by its synonym
  dat <- data.frame(user_es_original_measure_crude = "cronbach_alpha", user_es_crude = 0.88,
                    user_ci_lo_crude = 0.85, user_ci_up_crude = 0.91, n_exp = 60, n_nexp = 60)
  s <- summ(dat, measure = "r")
  expect_true(is.na(s$es_crude))
  # an empty label keeps the passthrough
  u <- es_from_user_crude("", 0.45, 0.1, user_es_target_measure_crude = "r", n_sample = 100)
  expect_equal(u$r, 0.45)
})

test_that("C-04: a partial correlation entered with its interval is read on Fisher's z", {
  r <- es_from_user_crude("rp", user_ci_lo_crude = 0.442, user_ci_up_crude = 0.851,
                          user_es_target_measure_crude = "rp", n_sample = 30)
  rp <- tanh(mean(atanh(c(0.442, 0.851))))
  expect_equal(r$rp, rp, tolerance = 1e-10)
  expect_equal(r$rp_se, (atanh(0.851) - atanh(0.442)) / (2 * z975) * (1 - rp^2), tolerance = 1e-10)
  # the interval handed back is the reported one
  expect_equal(c(r$rp_ci_lo, r$rp_ci_up), c(0.442, 0.851))
})

test_that("C-05: a user r or z at or beyond the bound gets the native guard", {
  r <- es_from_user_crude("r", 1, 0.05, user_es_target_measure_crude = "d", n_sample = 50)
  expect_equal(r$r, 1)
  expect_true(is.na(r$r_se) && is.na(r$z) && is.na(r$z_se) && is.na(r$d) && is.na(r$d_se))
  r <- es_from_user_crude("r", 1.2, 0.05, user_es_target_measure_crude = "d", n_sample = 50)
  expect_true(is.na(r$r) && is.na(r$z_se) && is.na(r$d))
  r <- es_from_user_crude("z", 25, 0.1, user_es_target_measure_crude = "d", n_sample = 50)
  expect_true(is.na(r$r_se) && is.na(r$d_se) && is.na(r$z))
  dat <- data.frame(user_es_original_measure_crude = "r", user_es_crude = 1,
                    user_se_crude = 0.05, n_sample = 50)
  s <- summ(dat, measure = "z")
  expect_true(is.na(s$es_crude))
  # an ordinary value is unchanged: z = atanh(r), z_se = r_se / (1 - r^2)
  r <- es_from_user_crude("r", 0.3, 0.09, user_es_target_measure_crude = "z", n_sample = 100)
  expect_equal(c(r$z, r$z_se), c(atanh(0.3), 0.09 / (1 - 0.09)), tolerance = 1e-12)
})

test_that("C-06: a user r or z gives a Mathur d when its inputs are supplied", {
  r <- 0.35; n <- 120; c_sd <- 1 / 4
  d_hand <- r * c_sd / sqrt(1 - r^2)
  se_hand <- c_sd / sqrt(1 - r^2) * sqrt(1 / (n - 3) + r^2 / (2 * (n - 1)))
  u <- es_from_user_crude("r", r, 0.07789, user_es_target_measure_crude = "d", n_sample = n,
                          cor_to_smd = "mathur", sd_iv = 4, unit_increase_iv = 1,
                          unit_type = "raw_scale")
  expect_equal(c(u$d, u$d_se), c(d_hand, se_hand), tolerance = 1e-10)
  a <- es_from_user_adj("z", atanh(r), 0.09, user_es_target_measure_adj = "d", n_sample = n,
                        cor_to_smd = "mathur", sd_iv = 4, unit_increase_iv = 1)
  expect_equal(a$d, d_hand, tolerance = 1e-10)
})

test_that("C-07: the Note of the user pages says what the code does", {
  # re-pinned 2026-11-14: the help pages were rewritten and the Note became the Details
  # subsection "Type of the value"; the sentence says the same thing
  src <- src_lines("es_from_USER.R")
  skip_if(is.null(src))
  expect_false(grepl("outside the list above is exported", src, fixed = TRUE))
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06): "(with a warning)"
  expect_true(grepl("A type that names no measure gives `NA` (with a warning)", src, fixed = TRUE))
})

test_that("C-08: the natural-scale SE warning covers hr and irr", {
  expect_warning(es_from_user_crude("hr", 2.5, 3.0, user_es_target_measure_crude = "loghr"),
                 "log scale")
  expect_warning(es_from_user_adj("irr", 2.5, 3.0, user_es_target_measure_adj = "logirr"),
                 "log scale")
})

test_that("C-09: Mathur under unit_type = 'sd' needs no sd_iv", {
  r <- 0.3; n <- 100
  p <- es_from_pearson_r(r, n_sample = n, cor_to_smd = "mathur", unit_increase_iv = 1,
                         unit_type = "sd")
  expect_equal(c(p$d, p$d_se), c(r / sqrt(1 - r^2), 1 / sqrt(1 - r^2) * sqrt(1 / (n - 3))),
               tolerance = 1e-10)
  l <- es_from_linreg_t(2, n_sample = 100, n_covariates = 0, cor_to_smd = "mathur",
                        unit_increase_iv = 1, unit_type = "sd")
  rp <- 2 / sqrt(4 + 98)
  expect_equal(l$d, rp / sqrt(1 - rp^2), tolerance = 1e-10)
  sp <- es_from_spearman_rho(0.3, n_sample = 100, cor_to_smd = "mathur",
                             unit_increase_iv = 1, unit_type = "sd")
  expect_false(is.na(sp$d))
})

test_that("C-10: under smd_to_cor = 'viechtbauer' z is the Fisher z of the biserial r (metafor ZBIS)", {
  e <- es_from_cohen_d(cohen_d = 0.5, n_exp = 40, n_nexp = 160)
  zb <- metafor::escalc(measure = "ZBIS", m1i = 0.5, m2i = 0, sd1i = 1, sd2i = 1,
                        n1i = 40, n2i = 160)
  rb <- metafor::escalc(measure = "RBIS", m1i = 0.5, m2i = 0, sd1i = 1, sd2i = 1,
                        n1i = 40, n2i = 160)
  expect_equal(e$z, as.numeric(zb$yi), tolerance = 1e-10)
  expect_equal(e$z_se^2, as.numeric(zb$vi), tolerance = 1e-10)
  # r and its variance unchanged
  expect_equal(e$r, as.numeric(rb$yi), tolerance = 1e-10)
  expect_equal(e$r_se^2, as.numeric(rb$vi), tolerance = 1e-10)
  expect_equal(c(e$z_ci_lo, e$z_ci_up), e$z + c(-1, 1) * z975 * e$z_se, tolerance = 1e-12)
})

test_that("C-11: method arguments of the routes are read case- and space-blind", {
  r <- 0.3
  # through a variable: test-method-defaults-consistency.R takes a census of the literal
  # unit_type spellings written in the sources
  sd_upper <- "SD"
  p <- es_from_pearson_r(r, n_sample = 100, cor_to_smd = "Mathur", sd_iv = 10,
                         unit_increase_iv = 1, unit_type = sd_upper)
  expect_equal(p$d, r / sqrt(1 - r^2), tolerance = 1e-10)
  o1 <- es_from_or_se(or = 2, logor_se = 0.3, or_to_cor = " Digby", or_to_rr = "Transpose")
  expect_equal(o1$logrr, log(2))
  expect_equal(o1$r, (2^0.75 - 1) / (2^0.75 + 1), tolerance = 1e-12)
  rr <- es_from_rr_se(rr = 2, logrr_se = 0.3, rr_to_or = "Transpose ")
  expect_equal(rr$logor, log(2))
  pr <- es_from_prop_single_group(prop = 0.3, n_sample = 100, prop_to_es = "Logit")
  expect_equal(pr$prop, log(0.3 / 0.7), tolerance = 1e-12)
  l <- es_from_linreg_t(2, n_sample = 100, n_covariates = 0, cor_to_smd = "Cooper")
  rp <- 2 / sqrt(4 + 98)
  expect_equal(l$d, 2 * rp / sqrt(1 - rp^2), tolerance = 1e-10)
})

test_that("C-12: a Mathur contrast that is not positive gives no d", {
  p0 <- es_from_pearson_r(0.3, n_sample = 100, sd_iv = 2, unit_increase_iv = 0,
                          cor_to_smd = "mathur")
  expect_true(is.na(p0$d) && is.na(p0$d_se))
  p1 <- es_from_pearson_r(0.3, n_sample = 100, sd_iv = 2, unit_increase_iv = -1,
                          cor_to_smd = "mathur")
  expect_true(is.na(p1$d))
})

test_that("C-01: Mathur on a partial r uses the Fisher variance 1/(N - q - 3)", {
  p <- es_from_linreg_t(0, n_sample = 50, n_covariates = 10, cor_to_smd = "mathur",
                        sd_iv = 2.5, unit_increase_iv = 1.5, unit_type = "sd")
  expect_equal(p$d_se, 1.5 / sqrt(50 - 10 - 3), tolerance = 1e-10)
  # raw units: the s_x term keeps N - 1
  t <- 2; N <- 60; q <- 4; df <- N - q - 2
  rp <- t / sqrt(t^2 + df)
  b <- es_from_linreg_t(t, n_sample = N, n_covariates = q, cor_to_smd = "mathur",
                        sd_iv = 2, unit_increase_iv = 1)
  expect_equal(b$d_se, 0.5 / sqrt(1 - rp^2) * sqrt(1 / (N - q - 3) + rp^2 / (2 * (N - 1))),
               tolerance = 1e-10)
})

test_that("C-13: the regression routes complete n_sample from the arms", {
  df <- 100 - 2 - 2
  l <- es_from_linreg_t(2.5, n_sample = NA, n_covariates = 2, n_exp = 50, n_nexp = 50)
  expect_equal(l$rp, 2.5 / sqrt(2.5^2 + df), tolerance = 1e-12)
  ci <- es_from_linreg_b_ci(linreg_b = 1.5, linreg_b_ci_lo = 0.3, linreg_b_ci_up = 2.7,
                            n_covariates = 2, n_exp = 50, n_nexp = 50)
  t_ci <- 1.5 / ((2.7 - 0.3) / (2 * qt(.975, df)))
  expect_equal(ci$rp, t_ci / sqrt(t_ci^2 + df), tolerance = 1e-12)
  pv <- es_from_linreg_b_pval(linreg_b = 1.5, linreg_b_pval = 0.01, n_covariates = 2,
                              n_exp = 50, n_nexp = 50)
  t_p <- qt(0.005, df, lower.tail = FALSE)
  expect_equal(pv$rp, t_p / sqrt(t_p^2 + df), tolerance = 1e-12)
})

test_that("G-04: es_from_beta_std() needs no sd_dv, which cancels from d", {
  b <- 0.3797; n1 <- 23; n2 <- 31; N <- n1 + n2
  s_x <- sqrt(n1 * n2 / (N * (N - 1)))
  d_hand <- b / (s_x * sqrt((N - 1) * (1 - b^2) / (N - 2)))
  e <- es_from_beta_std(beta_std = b, n_exp = n1, n_nexp = n2)
  expect_equal(e$d, d_hand, tolerance = 1e-10)
  expect_equal(es_from_beta_std(beta_std = b, sd_dv = NA, n_exp = n1, n_nexp = n2)$d, d_hand,
               tolerance = 1e-10)
  expect_equal(es_from_beta_std(beta_std = b, sd_dv = 50, n_exp = n1, n_nexp = n2)$d, d_hand,
               tolerance = 1e-10)
  s <- summ(data.frame(study_id = "a", beta_std = b, n_exp = n1, n_nexp = n2), measure = "d")
  expect_equal(s$es_crude, d_hand, tolerance = 1e-10)
})

test_that("H-08 / Q6: a partial correlation converts to its Fisher z and back", {
  u <- es_from_user_crude("rp", 0.3, 0.09, user_es_target_measure_crude = "zp", n_sample = 100)
  expect_equal(c(u$zp, u$zp_se), c(atanh(0.3), 0.09 / (1 - 0.3^2)), tolerance = 1e-12)
  z <- atanh(0.3)
  v <- es_from_user_adj("zp", z, 0.1, user_es_target_measure_adj = "rp")
  expect_equal(c(v$rp, v$rp_se), c(0.3, 0.1 * (1 - 0.3^2)), tolerance = 1e-12)
  expect_equal(c(v$rp_ci_lo, v$rp_ci_up), tanh(z + c(-1, 1) * z975 * 0.1), tolerance = 1e-12)
  # still refused under any other measure
  expect_warning(w <- es_from_user_crude("rp", 0.3, 0.09, user_es_target_measure_crude = "r"),
                 "not passed through")
  expect_true(is.na(w$r))
  dat <- data.frame(study_id = "a", n_sample = 100, user_es_crude = 0.3, user_se_crude = 0.09,
                    user_es_original_measure_crude = "rp")
  s <- summ(dat, measure = "zp")
  expect_equal(s$es_crude, atanh(0.3), tolerance = 1e-12)
})

test_that("B-03: a risk difference outside [-1, 1] gives no estimate", {
  e <- es_from_rd_se(rd = 15, rd_se = 5)
  expect_true(is.na(e$rd) && is.na(e$rd_se) && is.na(e$nnt))
  expect_true(is.na(es_from_rd_ci(rd = 15, rd_ci_lo = 5, rd_ci_up = 25)$nnt))
  expect_true(is.na(es_from_rd_pval(rd = -1.5, rd_pval = 0.01)$rd))
  dat <- data.frame(rd = c(0.10, 0.12, 0.08, 15), rd_se = c(0.04, 0.05, 0.03, 5))
  s <- summ(dat, measure = "nnt")
  expect_true(is.na(s$es_crude[4]))
  expect_equal(s$es_crude[1:3], 1 / c(0.10, 0.12, 0.08), tolerance = 1e-12)
})

test_that("B-04: an empty arm under or_to_cor = 'lipsey_cooper' gives no zero SE", {
  e <- es_from_or_se(or = 2, logor_se = 0.3, n_nexp = 50, n_sample = 50,
                     or_to_cor = "lipsey_cooper")
  expect_true(is.na(e$z_se) && is.na(e$z) && is.na(e$r))
  e0 <- es_from_or_se(or = 2, logor_se = 0.3, n_exp = 0, n_nexp = 50,
                      or_to_cor = "lipsey_cooper")
  expect_false(isTRUE(e0$z_se == 0))
  # an ordinary row is unchanged: r = d / sqrt(d^2 + 1/(p(1-p)))
  d <- log(2) * sqrt(3) / pi
  e1 <- es_from_or_se(or = 2, logor_se = 0.3, n_exp = 50, n_nexp = 50,
                      or_to_cor = "lipsey_cooper")
  expect_equal(e1$r, d / sqrt(d^2 + 4), tolerance = 1e-12)
})

test_that("B-08 / B-10: binary pages cite the right works and warn about case-control studies", {
  irr <- src_lines("es_from_stand_IRR.R"); or <- src_lines("es_from_stand_OR.R")
  skip_if(is.null(irr) || is.null(or))
  expect_false(grepl("Rost, K.", irr, fixed = TRUE))
  expect_true(grepl("Whalen, E., & Vu, A. (2006)", irr, fixed = TRUE))
  expect_false(grepl("Royal Statistical Society of London", or, fixed = TRUE))
  expect_true(grepl("Royal Society of London, Series A, 195, 1-47", or, fixed = TRUE))
  expect_true(grepl("In a case-control study", or, fixed = TRUE))
})

test_that("MAIN-01: es_from_pt_bis_r_pval() refuses a length-2 p-value over 3 rows", {
  expect_error(es_from_pt_bis_r_pval(pt_bis_r_pval = c(0.01, 0.2), n_exp = c(20, 30, 40),
                                     n_nexp = c(20, 30, 40)), "pt_bis_r_pval")
})

test_that("MAIN-02: the binary, proportion and regression routes follow the recycling contract", {
  # a vector reverse flag beside a scalar statistic is recycled
  pr <- es_from_prop_single_group(prop = 0.3, n_sample = 100, reverse_prop = c(FALSE, TRUE, FALSE))
  expect_equal(pr$prop, c(0.3, 0.7, 0.3), tolerance = 1e-12)
  pc <- es_from_prop_single_group_counts(n_cases = 30, n_sample = 100,
                                         reverse_prop = c(FALSE, TRUE))
  expect_equal(pc$prop, c(0.3, 0.7), tolerance = 1e-12)
  ph <- suppressMessages(es_from_phi(phi = 0.3, n_cases = 40, n_exp = 50, n_sample = 100,
                                     reverse_phi = c(FALSE, TRUE)))
  expect_equal(ph$logor[2], -ph$logor[1], tolerance = 1e-12)
  ch <- suppressMessages(es_from_chisq(chisq = 9, n_sample = 100, n_cases = 50, n_exp = 50,
                                       reverse_chisq = c(FALSE, TRUE)))
  expect_equal(ch$logor[2], -ch$logor[1], tolerance = 1e-12)
  cp <- suppressMessages(es_from_chisq_pval(chisq_pval = 0.01, n_sample = 100, n_cases = 50,
                                            n_exp = 50, reverse_chisq_pval = c(FALSE, TRUE)))
  expect_equal(cp$logor[2], -cp$logor[1], tolerance = 1e-12)
  b <- es_from_beta_std(beta_std = 0.3, n_exp = 20, n_nexp = 22, reverse_beta_std = c(FALSE, TRUE))
  expect_equal(b$d[2], -b$d[1], tolerance = 1e-12)
  # a length-2 argument over 3 rows is an error naming it, not R's recycling warning
  expect_error(es_from_beta_std(beta_std = c(0.3, 0.2, 0.1), sd_dv = c(1, 2),
                                n_exp = c(20, 30, 40), n_nexp = c(20, 30, 40)), "sd_dv")
  expect_error(es_from_beta_unstd(beta_unstd = c(0.3, 0.2, 0.1), sd_dv = c(1, 2),
                                  n_exp = c(20, 30, 40), n_nexp = c(20, 30, 40)), "sd_dv")
})

test_that("MAIN-03: no 'unknown type' warning for a value typed as the measure analysed", {
  expect_no_warning(a <- es_from_user_crude("alpha", 0.85, 0.02,
                                            user_es_target_measure_crude = "alpha",
                                            alpha_to_es = "raw"))
  expect_equal(a$alpha, 0.85)
  expect_no_warning(es_from_user_crude("logvr", 0.4, 0.1, user_es_target_measure_crude = "logvr"))
})
