# measure = "sem": the standard error of measurement pooled as a standard deviation.
#
# The routes (es_from_sem, es_from_sdc, es_from_sd_diff, es_from_sd_reliability), the
# back-transform (sem_backtransform), the convert_df()/summary() wiring, and the
# flags written for it: Tier-1 V56 (an SEM above the score SD) and V57 (an SDC whose
# level is missing or unreadable), Tier-2 C11 (internal-consistency SEM) and E9 (a pool
# mixing SEM bases).

.sem_df_q <- function(d, ...) {
  suppressWarnings(summary(convert_df(d, measure = "sem", verbose = FALSE, ...),
                           verbose = FALSE))
}
.sem_flags <- function(s) {
  cols <- grep("^flags", names(s), value = TRUE)
  apply(s[, cols, drop = FALSE], 1, paste, collapse = "; ")
}

test_that("a reported SEM is metafor's SDLN at df = n - 1, bit for bit", {
  skip_if_not_installed("metafor")
  sd <- c(2.1, 3.4, 0.8); n <- c(120, 35, 400)
  e <- metafor::escalc(measure = "SDLN", sdi = sd, ni = n)
  r <- es_from_sem(sem = sd, n_sample = n)
  expect_equal(r$sem, as.numeric(e$yi), tolerance = 1e-14)
  expect_equal(r$sem_se^2, as.numeric(e$vi), tolerance = 1e-14)
  expect_equal(r$sem_natural, sd)
  expect_equal(r$sem_df, n - 1)
  expect_equal(r$sem_se_source, rep("df", 3))
  expect_equal(r$info_used, rep("sem", 3))
  # the interval is the symmetric one on the log scale
  expect_equal(r$sem_ci_lo, r$sem - qnorm(.975) * r$sem_se)
  expect_equal(r$sem_ci_up, r$sem + qnorm(.975) * r$sem_se)
})

test_that("SE precedence: a reported SE, then the reported CI at its bounds, then df", {
  # reported SE, delta-mapped onto the log scale
  r1 <- es_from_sem(sem = 2, sem_se = 0.1, n_sample = 100)
  expect_equal(r1$sem_se, 0.1 / 2)
  expect_equal(r1$sem_se_source, "reported_se")
  expect_equal(r1$sem, log(2) + 1 / (2 * 99))          # the bias term still applies
  # reported CI: the SE is read off the log width and the interval handed back
  r2 <- es_from_sem(sem = 2, sem_ci_lo = 1.8, sem_ci_up = 2.3, n_sample = 100)
  expect_equal(r2$sem_se, (log(2.3) - log(1.8)) / (2 * qnorm(.975)))
  # handed back through the same map as the point, bias term included (re-pinned
  # 2026-09-28: log(c(1.8, 2.3)) alone could leave the corrected point outside)
  expect_equal(c(r2$sem_ci_lo, r2$sem_ci_up), log(c(1.8, 2.3)) + 1 / (2 * 99))
  expect_equal(r2$sem_se_source, "reported_ci")
  # a transposed interval is the same interval
  r3 <- es_from_sem(sem = 2, sem_ci_lo = 2.3, sem_ci_up = 1.8, n_sample = 100)
  expect_equal(r3$sem_se, r2$sem_se)
  # an interval that does not contain the SEM is refused; df takes over
  r4 <- es_from_sem(sem = 2, sem_ci_lo = 2.1, sem_ci_up = 2.4, n_sample = 100)
  expect_equal(r4$sem_se_source, "df")
  # no n, no SE, no CI: the estimate is kept without a weight
  r5 <- es_from_sem(sem = 2)
  expect_equal(r5$sem, log(2))
  expect_true(is.na(r5$sem_se))
  # a non-positive SEM gives nothing
  expect_true(all(is.na(es_from_sem(sem = c(0, -1), n_sample = 50)$sem)))
})

test_that("sem_to_es = 'raw' and sem_df = 'nk' do what they say", {
  r <- es_from_sem(sem = 2, n_sample = 101, sem_to_es = "raw")
  expect_equal(r$sem, 2)
  expect_equal(r$sem_se, 2 / sqrt(2 * 100))
  # nk: df = (n - 1)(k - 1) with k = occasions/raters ...
  r_nk <- es_from_sem(sem = 2, n_sample = 101, n_measurements = 3, sem_df = "nk")
  expect_equal(r_nk$sem_df, 200)
  expect_equal(r_nk$sem_se, sqrt(1 / 400))
  # ... or the item count for an internal-consistency SEM, and the SE shrinks by
  # sqrt(k - 1) against the default
  r_ic_n  <- es_from_sem(sem = 2, n_sample = 101, n_items = 10,
                         sem_basis = "internal_consistency")
  r_ic_nk <- es_from_sem(sem = 2, n_sample = 101, n_items = 10,
                         sem_basis = "internal_consistency", sem_df = "nk")
  expect_equal(r_ic_n$sem_se / r_ic_nk$sem_se, sqrt(9))
  # k missing under nk reads as 2 occasions, i.e. df = n - 1
  expect_equal(es_from_sem(sem = 2, n_sample = 101, sem_df = "nk")$sem_df, 100)
  expect_error(es_from_sem(sem = 2, n_sample = 50, sem_to_es = "ln"), "sem_to_es")
  expect_error(es_from_sem(sem = 2, n_sample = 50, sem_df = "k"), "sem_df")
})

test_that("an SDC is converted back to its SEM at its own level", {
  z95 <- qnorm(.975); z90 <- qnorm(.95)
  r <- es_from_sdc(sdc = c(5.7, 5.7, 5.7, 5.7, 5.7, 5.7),
                   sdc_level = c(95, 0.95, 90, 67, 68, NA), n_sample = 400)
  expect_equal(r$sem_natural, 5.7 / (c(z95, z95, z90, 1, 1, z95) * sqrt(2)))
  expect_equal(r$info_used, rep("sdc", 6))
  # an unreadable level gives no estimate, silently at the route (V57 names it)
  expect_warning(bad <- es_from_sdc(sdc = 5.7, sdc_level = 150, n_sample = 400), NA)
  expect_true(is.na(bad$sem))
  # the SDC interval is rescaled with it
  ci <- es_from_sdc(sdc = 5.7, sdc_level = 95, sdc_ci_lo = 5.0, sdc_ci_up = 6.6, n_sample = 400)
  expect_equal(c(ci$sem_ci_lo, ci$sem_ci_up), log(c(5.0, 6.6) / (z95 * sqrt(2))) + 1 / (2 * 399))
})

test_that("the SD of differences and the limits of agreement give the same SEM", {
  sdd <- 3.0
  lo <- -1.2 - qnorm(.975) * sdd; up <- -1.2 + qnorm(.975) * sdd
  a <- es_from_sd_diff(sd_diff = sdd, n_sample = 80)
  b <- es_from_sd_diff(loa_lo = lo, loa_up = up, n_sample = 80)
  expect_equal(a$sem_natural, sdd / sqrt(2))
  expect_equal(b$sem_natural, a$sem_natural)
  expect_equal(b$sem_se, sqrt(1 / (2 * 79)))
  expect_equal(a$sem_basis, "test_retest")
  expect_equal(a$sem_type, "consistency")
  # transposed limits are the same limits
  expect_equal(es_from_sd_diff(loa_lo = up, loa_up = lo, n_sample = 80)$sem, b$sem)
  # a reported SD of differences wins over the limits
  expect_equal(es_from_sd_diff(sd_diff = sdd, loa_lo = -20, loa_up = 20, n_sample = 80)$sem, a$sem)
})

test_that("SD x sqrt(1 - reliability): ICC step-down, bases, and the refused range", {
  r_icc <- es_from_sd_reliability(scale_sd = 5.4, reliability = 0.86, n_sample = 214,
                                  k = 2, reliability_type = "icc", icc_type = "agreement")
  expect_equal(r_icc$sem_natural, 5.4 * sqrt(1 - 0.86))
  expect_equal(r_icc$sem_basis, "test_retest")
  expect_equal(r_icc$sem_type, "agreement")
  expect_equal(r_icc$info_used, "sd_icc")
  # an average-measures ICC is stepped down to one measurement first
  rk <- 0.90; k <- 3
  r_avg <- es_from_sd_reliability(scale_sd = 5.4, reliability = rk, n_sample = 214, k = k,
                                  reliability_type = "icc", icc_type = "ICC(2,k)")
  expect_equal(r_avg$sem_natural, 5.4 * sqrt(1 - rk / (k - (k - 1) * rk)))
  # ... and without its k there is nothing to step down with
  expect_true(is.na(es_from_sd_reliability(scale_sd = 5.4, reliability = rk, n_sample = 214,
                                           reliability_type = "icc",
                                           icc_type = "ICC(2,k)")$sem))
  r_a <- es_from_sd_reliability(scale_sd = 5.4, reliability = 0.87, n_sample = 1562, k = 10,
                                reliability_type = "alpha")
  expect_equal(r_a$sem_basis, "internal_consistency")
  expect_equal(r_a$info_used, "sd_alpha")
  expect_equal(r_a$sem_df, 1561)
  expect_equal(es_from_sd_reliability(scale_sd = 5.4, reliability = 0.87, n_sample = 1562,
                                      k = 10, reliability_type = "alpha", sem_df = "nk")$sem_df,
               1561 * 9)
  # a coefficient outside [0, 1) gives no SEM
  out <- es_from_sd_reliability(scale_sd = 5.4, reliability = c(-0.1, 1, 1.2), n_sample = 100,
                                reliability_type = "omega")
  expect_true(all(is.na(out$sem)))
  # a scalar n_sample recycles across a vector of SDs
  v <- es_from_sd_reliability(scale_sd = c(5, 6), reliability = 0.8, n_sample = 50,
                              reliability_type = "alpha")
  expect_equal(v$sem_se, rep(sqrt(1 / 98), 2))
})

test_that("sem_backtransform(): numeric, rma, predict, and the SDC at any level", {
  bt <- sem_backtransform(log(2), log(1.8), log(2.2))
  expect_equal(c(bt$sem, bt$sem_ci_lo, bt$sem_ci_up), c(2, 1.8, 2.2))
  expect_equal(bt$sdc, qnorm(.975) * sqrt(2) * 2)
  expect_equal(sem_backtransform(log(2), level = 90)$sdc, qnorm(.95) * sqrt(2) * 2)
  expect_equal(sem_backtransform(log(2), level = 0.67)$sdc, sqrt(2) * 2)
  expect_equal(sem_backtransform(2, sem_to_es = "raw")$sem, 2)
  expect_error(sem_backtransform(log(2), level = 150), "level")
  skip_if_not_installed("metafor")
  r <- es_from_sem(sem = c(2.1, 3.4, 0.8, 2.6), n_sample = c(120, 35, 400, 90))
  m <- metafor::rma(yi = r$sem, sei = r$sem_se)
  b <- sem_backtransform(m)
  expect_equal(b$sem, exp(as.numeric(m$beta)))
  expect_equal(c(b$sem_ci_lo, b$sem_ci_up), exp(c(m$ci.lb, m$ci.ub)))
  expect_true(all(c("sem_pi_lo", "sem_pi_up", "sdc_pi_lo", "sdc_pi_up") %in% names(b)))
  expect_equal(sem_backtransform(predict(m))$sem, b$sem)
  mr <- metafor::rma(yi = r$sem, sei = r$sem_se, mods = ~ c(1, 2, 3, 4))
  expect_error(sem_backtransform(mr), "meta-regression")
})

test_that("convert_df(measure = 'sem') follows the hierarchy and keeps each route's value", {
  d <- data.frame(
    study_id = paste0("S", 1:6),
    n_sample = c(120, 400, 80, 214, 1562, 300),
    sem = c(2.1, NA, NA, NA, NA, NA),
    sdc = c(NA, 5.7, NA, NA, NA, NA), sdc_level = c(NA, 95, NA, NA, NA, NA),
    sd_diff = c(NA, NA, 3.0, NA, NA, NA),
    scale_sd = c(5.4, NA, NA, 5.4, 5.4, 5.4),
    icc = c(NA, NA, NA, 0.86, NA, NA),
    cronbach_alpha = c(0.87, NA, NA, NA, 0.87, NA),
    omega = c(NA, NA, NA, NA, NA, 0.89),
    n_items = c(10, NA, NA, NA, 10, 10))
  s <- .sem_df_q(d)
  expect_equal(s$info_used_crude, c("sem", "sdc", "sd_diff", "sd_icc", "sd_alpha", "sd_omega"))
  expect_equal(as.numeric(s$es_crude[1]), log(2.1) + 1 / (2 * 119))
  expect_equal(as.numeric(s$es_crude[4]), log(5.4 * sqrt(0.14)) + 1 / (2 * 213))
  expect_equal(as.numeric(s$se_crude[5]), sqrt(1 / (2 * 1561)))
  # no adjusted scope
  expect_true(all(is.na(suppressWarnings(as.numeric(s$es_adjusted)))))
  # the analysis scale and df rule are stored, and 'raw' reaches the summary
  res_raw <- convert_df(d, measure = "sem", sem_to_es = "raw", sem_df = "nk", verbose = FALSE)
  expect_equal(attr(res_raw, "sem_to_es"), "raw")
  expect_equal(attr(res_raw, "sem_df"), "nk")
  s_raw <- suppressWarnings(summary(res_raw, verbose = FALSE))
  expect_equal(as.numeric(s_raw$es_crude[1]), 2.1)
})

test_that("V56 flags an SEM above the score SD, beyond rounding only", {
  d <- data.frame(study_id = c("A", "B", "C", "D"), n_sample = 100,
                  sem = c(9.5, 2.0, 5.44, NA), scale_sd = c(8, 8, 5.4, 5.4),
                  sdc = c(NA, NA, NA, 16), sdc_level = c(NA, NA, NA, 95))
  f <- .sem_flags(.sem_df_q(d))
  expect_match(f[1], "[UNUSUAL] SEM above the score SD: 'sem' gives an SEM of 9.5", fixed = TRUE)
  expect_false(grepl("SEM above the score SD", f[2]))
  # 5.44 against 5.4: past the SD by more than the two roundings (0.005 + 0.05)? no
  expect_false(grepl("SEM above the score SD", f[3]))
  # an SDC95 of 16 is an SEM of 5.77, above 5.4
  expect_match(f[4], "'sdc' gives an SEM of 5.772", fixed = TRUE)
  # the limits of agreement are named when they supply the SD of the differences
  d2 <- data.frame(n_sample = 50, loa_lo = -20, loa_up = 20, scale_sd = 5)
  expect_match(.sem_flags(.sem_df_q(d2)), "'loa_lo' and 'loa_up' give an SEM", fixed = TRUE)
})

test_that("V57 names a missing or unreadable SDC level", {
  d <- data.frame(n_sample = 100, sdc = c(5.7, 5.7, 5.7), sdc_level = c(NA, 150, 90))
  s <- .sem_df_q(d)
  f <- .sem_flags(s)
  expect_match(f[1], "[INFO] 'sdc' reported without 'sdc_level'", fixed = TRUE)
  expect_match(f[2], "[INVALID] 'sdc_level' = 150 is not a confidence level", fixed = TRUE)
  expect_true(is.na(suppressWarnings(as.numeric(s$es_crude[2]))))
  expect_false(grepl("sdc_level", f[3]))
})

test_that("C11 notes an internal-consistency SEM and E9 flags a pool mixing bases", {
  d <- data.frame(
    study_id = paste0("S", 1:5), n_sample = c(120, 80, 214, 1562, 100),
    sem = c(2.1, NA, NA, NA, 1.9),
    sem_basis = c("ICC test-retest", NA, NA, NA, "Cronbach alpha"),
    sd_diff = c(NA, 3.0, NA, NA, NA),
    scale_sd = c(NA, NA, 5.4, 5.4, NA), icc = c(NA, NA, 0.86, NA, NA),
    cronbach_alpha = c(NA, NA, NA, 0.87, NA))
  f <- .sem_flags(.sem_df_q(d))
  ic <- grepl("[INFO] Internal-consistency SEM", f, fixed = TRUE)
  expect_equal(ic, c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_match(f[4], "SD x sqrt(1 - alpha)", fixed = TRUE)
  expect_match(f[5], "recorded as sem_basis = 'internal_consistency'", fixed = TRUE)
  expect_true(all(grepl("[INFO] Pool mixes SEM bases", f, fixed = TRUE)))
  expect_match(f[4], "this row is an internal-consistency SEM (from sd_alpha)", fixed = TRUE)
  expect_match(f[1], "this row is a test-retest SEM (from sem)", fixed = TRUE)
  # one basis only: C11 stays, E9 is silent
  f_ic <- .sem_flags(.sem_df_q(d[4:5, ]))
  expect_true(all(grepl("Internal-consistency SEM", f_ic)))
  expect_false(any(grepl("Pool mixes SEM bases", f_ic)))
  # 'unspecified' is not a level: a blank basis beside test-retest rows is no mix
  d_un <- d[1:3, ]; d_un$sem_basis <- NA
  expect_false(any(grepl("Pool mixes SEM bases", .sem_flags(.sem_df_q(d_un)))))
  # E9 is a cross-row check
  f_off <- .sem_flags(.sem_df_q(d, flag_options = list(enable_cross_row = FALSE)))
  expect_false(any(grepl("Pool mixes SEM bases", f_off)))
  # the flags are single tokens: none carries a "; " of its own
  toks <- unlist(strsplit(f, "; "))
  toks <- toks[nzchar(toks)]
  expect_true(all(grepl("^\\[(INFO|UNUSUAL|INVALID|DISCORDANT)\\]", toks)))
})

test_that("within a row, an SDC entered as an SEM is caught by E1/E3, and E2/E2b stay out", {
  d <- data.frame(n_sample = c(200, 200), sem = c(2.1, 5.82), scale_sd = 5.4,
                  cronbach_alpha = 0.87, n_items = 10)
  f <- .sem_flags(.sem_df_q(d))
  # the honest row: a test-retest SEM 8% above the internal-consistency one
  expect_false(grepl("DISCORDANT", f[1]))
  expect_match(f[2], "Large min-max difference", fixed = TRUE)
  expect_false(any(grepl("CI overlap", f)))
  # on the raw scale the SEM is in score points: E1/E3 do not apply
  f_raw <- .sem_flags(.sem_df_q(d, sem_to_es = "raw"))
  expect_false(any(grepl("min-max difference|High dispersion", f_raw)))
})

test_that("a bare SEM names what it lacks, and the extraction sheet carries the SEM block", {
  s <- suppressWarnings(summary(convert_df(data.frame(sem = 2.0), measure = "sem",
                                           verbose = FALSE),
                                guidance = TRUE, verbose = FALSE))
  expect_match(s$es_guidance_crude, "Reported SEM", fixed = TRUE)
  expect_match(s$es_guidance_crude, "'n_sample'", fixed = TRUE)
  sh <- data_extraction_sheet(measure = "sem", extension = "data.frame", verbose = FALSE)
  expect_true(all(c("sem", "sem_se", "sem_ci_lo", "sem_ci_up", "sem_basis", "sdc",
                    "sdc_level", "sd_diff", "loa_lo", "loa_up", "scale_sd", "icc",
                    "cronbach_alpha", "omega", "n_items", "n_sample") %in% colnames(sh)))
  all_sh <- data_extraction_sheet(measure = "all", extension = "data.frame", verbose = FALSE)
  expect_false(any(duplicated(colnames(all_sh))))
  expect_true("sem_basis" %in% colnames(all_sh))
})

test_that("an unreadable sem_basis warns once, and only when the SEM is analysed", {
  d <- data.frame(sem = 2, n_sample = 100, sem_basis = "from the manual")
  w <- character(0)
  withCallingHandlers(convert_df(d, measure = "sem", verbose = FALSE),
                      warning = function(cnd) {
                        w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning")
                      })
  expect_equal(sum(grepl("Unrecognised sem_basis", w)), 1L)
  d$cronbach_alpha <- 0.8; d$n_items <- 10
  w2 <- character(0)
  withCallingHandlers(convert_df(d, measure = "alpha", verbose = FALSE),
                      warning = function(cnd) {
                        w2 <<- c(w2, conditionMessage(cnd)); invokeRestart("muffleWarning")
                      })
  expect_false(any(grepl("sem_basis", w2)))
})

test_that("a negative SDC level is refused, not read as 95%", {
  d <- data.frame(n_sample = 100, sdc = c(5.7, 5.7), sdc_level = c(-95, 95))
  s <- .sem_df_q(d)
  f <- .sem_flags(s)
  expect_match(f[1], "[INVALID] 'sdc_level' = -95 is not a confidence level", fixed = TRUE)
  expect_false(grepl("Negative input", f[1]))
  expect_true(is.na(suppressWarnings(as.numeric(s$es_crude[1]))))
  expect_false(is.na(suppressWarnings(as.numeric(s$es_crude[2]))))
})

test_that("V37 names an SEM whose item count differs from its pool (a different score range)", {
  # the COLIVE case: a 5-item GAD subscale among 6-item ones
  d <- data.frame(study_id = paste0("S", 1:5), n_sample = c(300, 250, 511, 400, 350),
                  cronbach_alpha = c(.84, .82, .79, .83, .81), n_items = c(6, 6, 5, 6, 6),
                  scale_sd = c(3.6, 3.3, 3.6, 3.5, 3.1))
  f <- .sem_flags(.sem_df_q(d))
  expect_match(f[3], "[UNUSUAL] Item count differs from the rest of the pool: 'n_items' = 5",
               fixed = TRUE)
  expect_match(f[3], "different score range", fixed = TRUE)
  expect_false(any(grepl("Item count differs", f[-3])))
  # the alpha wording is unchanged on an alpha pool
  fa <- apply(suppressWarnings(summary(convert_df(d, measure = "alpha", verbose = FALSE,
                                                  split_adjusted = FALSE), verbose = FALSE))[, "flags", drop = FALSE],
              1, paste, collapse = "")
  expect_match(fa[3], "k enters the sampling variance", fixed = TRUE)
})

test_that("C11 and E9 claim no direction between the two SEM bases", {
  # an internal-consistency SEM counts item-specific variance as error and ignores
  # transient error; a test-retest SEM the reverse, so neither bounds the other
  d <- data.frame(study_id = paste0("S", 1:4), n_sample = c(200, 150, 300, 250),
                  scale_sd = 4, icc = c(.85, NA, .80, NA), cronbach_alpha = c(NA, .80, NA, .88),
                  n_items = c(NA, 9, NA, 9))
  f <- .sem_flags(.sem_df_q(d))
  expect_true(any(grepl("Internal-consistency SEM", f)))
  expect_true(any(grepl("Pool mixes SEM bases", f)))
  expect_false(any(grepl("runs lower|runs below", f)))
  expect_true(any(grepl("above it (short subscales) or below it (long scales)", f, fixed = TRUE)))
})
