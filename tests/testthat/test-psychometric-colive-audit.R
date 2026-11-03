## Four findings from the COLIVE adversarial audit of the psychometric functions
## (M1-M4). Each test asserts the CORRECT behaviour and failed before the fix.

.q <- function(expr) suppressMessages(suppressWarnings(expr))

# --- M1: the compute_sem() scale guard is blind at large n ----------------------------
#
# The guard was `icc_se > 1 - icc`. A Bonett-scale SE (of ln(1 - rho)) shrinks like
# 1/sqrt(n) while 1 - rho does not, so for any reliability the guard goes blind once n
# is large enough: at rho = 0.944 (Grothus, ratio 1/(1 - rho) = 17.8x) the Bonett SE
# is 0.050 at n = 1500 against a gate of 0.056 -- no warning, and the SEM SE is
# inflated 17.8x. A RAW-scale SE has a ceiling of its own that DOES scale with n:
# for alpha and for a k-measurement ICC alike, se_raw <= 2 (1 - rho) / sqrt(n - 2),
# so anything above 3 (1 - rho) / sqrt(n - 2) cannot be a raw SE from that sample.
test_that("M1: compute_sem() detects a Bonett-scale SE that is smaller than 1 - rho", {
  cases <- list(c(rho = 0.944, n = 1500, ratio = 17.8),   # Grothus-like
                c(rho = 0.889, n = 2000, ratio = 9.0),    # Carlander-like
                c(rho = 0.902, n = 1200, ratio = 10.2))   # Ebesutani-like
  for (cs in cases) {
    rho <- cs[["rho"]]; n <- cs[["n"]]; k <- 2
    bon <- sqrt(2 * (1 + (k - 1) * rho)^2 / (k * (k - 1) * (n - 1)))   # es_from_icc() default output
    raw <- bon * (1 - rho)
    expect_lt(bon, 1 - rho)                          # the old gate is blind here
    expect_equal(bon / raw, 1 / (1 - rho), tolerance = 1e-10)
    expect_equal(round(1 / (1 - rho), 1), cs[["ratio"]], tolerance = 0.06)
    # icc_type = "consistency" re-pinned on 2026-11-02 (audit D-07): the sample-size
    # ceiling holds for a consistency ICC, an alpha or an omega, not for an agreement ICC
    # (the default icc_type), whose correct SE can exceed it (V47's rule)
    expect_warning(compute_sem(sd = 10, icc = rho, n_sample = n, icc_se = bon,
                               n_measurements = k, icc_type = "consistency"),
                   "transformed-scale")
    # ... while the genuine raw SE from the same sample passes silently
    expect_silent(compute_sem(sd = 10, icc = rho, n_sample = n, icc_se = raw,
                              n_measurements = k, icc_type = "consistency"))
    # the same alpha-sized cases given as an alpha keep the ceiling
    expect_warning(compute_sem(sd = 10, reliability = rho, n_sample = n, reliability_se = bon,
                               n_measurements = k), "transformed-scale")
  }
  # the original absolute gate still holds when n is unknown
  expect_warning(compute_sem(sd = 10, icc = 0.9, icc_se = 0.2), "transformed-scale")
  expect_silent(compute_sem(sd = 10, icc = 0.9, icc_se = 0.02))
})

test_that("M1: icc_se_scale = 'bonett' converts the es_from_icc() default output itself", {
  rho <- 0.944; n <- 1500; k <- 2
  e <- es_from_icc(icc = rho, n_sample = n, n_measurements = k)          # bonett scale
  raw <- e$icc_se * (1 - rho)
  a <- compute_sem(sd = 10, icc = rho, n_sample = n, icc_se = raw, n_measurements = k)
  b <- expect_silent(compute_sem(sd = 10, icc = rho, n_sample = n, icc_se = e$icc_se,
                                 n_measurements = k, icc_se_scale = "bonett"))
  expect_equal(b$sem_se, a$sem_se, tolerance = 1e-12)
  expect_equal(b$sem_ci_lo, a$sem_ci_lo, tolerance = 1e-12)
  expect_error(compute_sem(sd = 10, icc = rho, n_sample = n, icc_se = 0.05,
                           icc_se_scale = "logit"), "icc_se_scale")
})

# --- M2: compute_sdc() has no confidence level; MDC90 / MDC67 were unreachable -------
test_that("M2: compute_sdc(level = ) gives MDC95 / MDC90 / MDC67", {
  sem <- 5
  expect_equal(compute_sdc(sem = sem)$sdc, qnorm(0.975) * sqrt(2) * sem)            # default
  expect_equal(compute_sdc(sem = sem, level = 0.95)$sdc, qnorm(0.975) * sqrt(2) * sem)
  expect_equal(compute_sdc(sem = sem, level = 0.90)$sdc, qnorm(0.95) * sqrt(2) * sem)
  # MDC67 is the z = 1 convention (de Vet 2011): level = 2 pnorm(1) - 1 = 0.6827
  l67 <- 2 * pnorm(1) - 1
  expect_equal(compute_sdc(sem = sem, level = l67)$sdc, sqrt(2) * sem, tolerance = 1e-12)
  # the SE and the rescaled interval carry the same multiplier
  s <- compute_sem(sd = 10, icc = 0.85, n_sample = 100)
  d90 <- compute_sdc(sem = s$sem, sem_se = s$sem_se, sem_ci_lo = s$sem_ci_lo,
                     sem_ci_up = s$sem_ci_up, level = 0.90)
  m90 <- qnorm(0.95) * sqrt(2)
  expect_equal(d90$sdc_se, m90 * s$sem_se, tolerance = 1e-12)
  expect_equal(d90$sdc_ci_lo, m90 * s$sem_ci_lo, tolerance = 1e-12)
  expect_equal(d90$sdc_ci_up, m90 * s$sem_ci_up, tolerance = 1e-12)
  expect_error(compute_sdc(sem = sem, level = 1.5), "level")
  expect_error(compute_sdc(sem = sem, level = 0), "level")
})

# --- M3: es_from_icc() rebuilt a reported CI symmetrically and reported no provenance -
test_that("M3: a reported ICC interval is handed back at its own bounds, with its source named", {
  # raw scale: the bounds come back exactly as reported, not re-centred on the estimate
  r <- es_from_icc(icc = 0.85, icc_ci_lo = 0.74, icc_ci_up = 0.92, icc_to_es = "raw")
  expect_equal(c(r$icc_ci_lo, r$icc_ci_up), c(0.74, 0.92))
  expect_equal(r$icc_se, (0.92 - 0.74) / (2 * qnorm(0.975)))
  expect_equal(r$icc_se_source, "reported_ci")
  # bonett scale: the same bounds mapped through ln(1 - .), which is decreasing, so
  # they swap; the width is still 2 z se by construction
  b <- es_from_icc(icc = 0.85, icc_ci_lo = 0.74, icc_ci_up = 0.92)
  expect_equal(c(b$icc_ci_lo, b$icc_ci_up), c(log(1 - 0.92), log(1 - 0.74)))
  expect_equal(b$icc_ci_up - b$icc_ci_lo, 2 * qnorm(0.975) * b$icc_se, tolerance = 1e-12)
  expect_equal(b$icc_se_source, "reported_ci")
  # the other two regimes are named too, and keep their Wald construction
  s <- es_from_icc(icc = 0.85, icc_se = 0.03, icc_to_es = "raw")
  expect_equal(s$icc_se_source, "reported_se")
  expect_equal(c(s$icc_ci_lo, s$icc_ci_up), 0.85 + c(-1, 1) * qnorm(0.975) * 0.03)
  n <- es_from_icc(icc = 0.85, n_sample = 100, n_measurements = 2, icc_to_es = "raw")
  expect_equal(n$icc_se_source, "closed_form")
  z <- es_from_icc(icc = 0.85, icc_to_es = "raw")
  expect_true(is.na(z$icc_se) && is.na(z$icc_se_source))
  # a reported SE beside a reported CI: the SE is the weight, the CI is handed back
  both <- es_from_icc(icc = 0.85, icc_se = 0.03, icc_ci_lo = 0.74, icc_ci_up = 0.92,
                      icc_to_es = "raw")
  expect_equal(both$icc_se, 0.03)
  expect_equal(c(both$icc_ci_lo, both$icc_ci_up), c(0.74, 0.92))
  expect_equal(both$icc_se_source, "reported_se")
  # the pipeline still selects the route and carries the reported bounds
  df <- data.frame(study_id = c("A", "B"), icc = c(0.85, 0.80),
                   icc_ci_lo = c(0.74, NA), icc_ci_up = c(0.92, NA),
                   n_sample = c(NA, 60), n_measurements = c(NA, 2))
  sm <- .q(summary(.q(convert_df(df, measure = "icc", icc_to_es = "raw", verbose = FALSE))))
  expect_equal(sm$info_used_crude, c("icc", "icc"))
  expect_equal(c(sm$es_ci_lo_crude[1], sm$es_ci_up_crude[1]), c(0.74, 0.92), tolerance = 1e-10)
})

# --- M4: compute_sem() takes an ICC only, but SEM = SD sqrt(1 - rel) for any reliability
test_that("M4: compute_sem(reliability = ) is an alias of icc, with reliability_se for icc_se", {
  a <- compute_sem(sd = 10, icc = 0.85, n_sample = 100)
  b <- compute_sem(sd = 10, reliability = 0.85, n_sample = 100)
  expect_identical(a, b)
  a2 <- compute_sem(sd = 10, icc = 0.85, n_sample = 100, icc_se = 0.02)
  b2 <- compute_sem(sd = 10, reliability = 0.85, n_sample = 100, reliability_se = 0.02)
  expect_identical(a2, b2)
  expect_error(compute_sem(sd = 10, icc = 0.85, reliability = 0.80, n_sample = 100),
               "reliability")
  expect_error(compute_sem(sd = 10, n_sample = 100), "reliability")
})

.audit_pkg_root_colive <- function() {
  d <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 1:6) {
    desc <- file.path(d, "DESCRIPTION")
    if (file.exists(desc) &&
        any(grepl("^Package:[[:space:]]*metaConvert", readLines(desc, warn = FALSE)))) return(d)
    parent <- dirname(d); if (identical(parent, d)) break; d <- parent
  }
  NA_character_
}

# --- M5: for an alpha-based SEM, n_measurements is the number of ITEMS ------------------
#
# SEM^2 = SD_total^2 (1 - alpha) = k * MSE from the persons x items two-way ANOVA
# (Hoyt: alpha = 1 - MSE / MS_persons, Var(total) = k MS_persons), so the residual
# behind the same-sample chi-square variance carries (n - 1)(k - 1) df with k = the
# number of items -- not the k = 2 occasions of a test-retest ICC. Left at the default
# on a 47-item scale the SEM standard error is sqrt(46) = 6.8x too large, and that goes
# straight into the weights of a pooled MDC. Nothing in the code changes; the argument's
# documentation must say so.
test_that("M5: an alpha-based SEM uses n_measurements = n_items in the same-sample regime", {
  sd <- 5.159; alpha <- 0.84; n <- 42548; k <- 47
  s2  <- compute_sem(sd = sd, reliability = alpha, n_sample = n)                       # default k = 2
  s47 <- compute_sem(sd = sd, reliability = alpha, n_sample = n, n_measurements = k)
  expect_equal(s47$sem, s2$sem)                                                        # the SEM itself is k-free
  expect_equal(s47$sem_se, s47$sem / sqrt(2 * (n - 1) * (k - 1)), tolerance = 1e-12)
  expect_equal(s2$sem_se / s47$sem_se, sqrt(k - 1), tolerance = 1e-10)                 # 6.78x at k = 47
  # the same-sample df is what the exact chi-square interval is built on
  df <- (n - 1) * (k - 1)
  expect_equal(s47$sem_ci_lo, s47$sem * sqrt(df / qchisq(0.975, df)), tolerance = 1e-10)
  expect_equal(s47$sem_ci_up, s47$sem * sqrt(df / qchisq(0.025, df)), tolerance = 1e-10)
  # and the documentation says which k an alpha needs
  root <- .audit_pkg_root_colive()
  skip_if(is.na(root), "package sources not beside the tests")
  # an INSTALLED package has a root (DESCRIPTION) but no R/ sources: skip, do not error
  # (this is what broke the first covr run)
  skip_if_not(file.exists(file.path(root, "R", "psychometric_utils.R")),
              "R/ sources not available (installed package)")
  src <- readLines(file.path(root, "R", "psychometric_utils.R"), warn = FALSE)
  i <- grep("@param n_measurements", src)[1]
  expect_false(is.na(i))
  block <- src[i:(i + 12)]
  block <- block[seq_len(match(FALSE, grepl("^#'   ", block[-1])) )]   # the @param's own lines
  expect_true(any(grepl("n_items", block)), label = "@param n_measurements names n_items for an alpha")
})

# --- M6: a bare omega leaves the pool with no word ------------------------------------
#
# es_from_omega() takes its SE from the study (omega_se_source = "reported", the
# default) and, with neither an SE nor a CI, returns se = NA: the row keeps its
# estimate and summary() drops it from the pool. That is the documented convention,
# but nothing NAMED it: no flag, no warning, only the "Missing ES" count and -- with
# guidance = TRUE -- a text that asks for omega_se without mentioning that
# omega_se_source = "closed_form" exists. Measured on the COLIVE sheet: 28 omega rows
# (9.8% of the corpus), none with a CI, all dropped silently.
test_that("M6: an omega row with neither SE nor CI carries an [INFO] flag naming the way out", {
  df <- data.frame(study_id = c("A", "B", "C"), omega = c(0.90, 0.85, 0.88),
                   n_sample = 200, n_items = 10,
                   omega_se = c(NA, NA, 0.02),
                   omega_ci_lo = c(NA, 0.80, NA), omega_ci_up = c(NA, 0.89, NA))
  s <- .q(summary(.q(convert_df(df, measure = "omega", verbose = FALSE)), flags = TRUE))
  expect_true(is.na(s$es_crude[1]))
  expect_true(startsWith(s$flags_crude[1], "[INFO]"))
  expect_match(s$flags_crude[1], "omega_se_source")
  expect_match(s$flags_crude[1], "closed_form")
  expect_false(grepl("omega_se_source", s$flags_crude[2]))
  expect_false(grepl("omega_se_source", s$flags_crude[3]))
  # under closed_form the row is pooled and the flag is gone
  s2 <- .q(summary(.q(convert_df(df, measure = "omega", omega_se_source = "closed_form",
                                 verbose = FALSE)), flags = TRUE))
  expect_false(is.na(s2$es_crude[1]))
  expect_false(grepl("omega_se_source", s2$flags_crude[1]))
  # the guidance text names the option too
  g <- .q(summary(.q(convert_df(df, measure = "omega", verbose = FALSE)), guidance = TRUE))
  expect_match(g$es_guidance_crude[1], "closed_form")
})

# --- M7: alpha and omega still rebuild a reported CI symmetrically (M3 was ICC-only) ---
test_that("M7: es_from_cronbach_alpha() / es_from_omega() hand a reported CI back at its bounds and name the SE source", {
  a <- es_from_cronbach_alpha(0.85, cronbach_alpha_ci_lo = 0.74, cronbach_alpha_ci_up = 0.92,
                              alpha_to_es = "raw")
  expect_equal(c(a$alpha_ci_lo, a$alpha_ci_up), c(0.74, 0.92))
  expect_equal(a$alpha_se, (0.92 - 0.74) / (2 * qnorm(0.975)))
  expect_equal(a$alpha_se_source, "reported_ci")
  ab <- es_from_cronbach_alpha(0.85, cronbach_alpha_ci_lo = 0.74, cronbach_alpha_ci_up = 0.92)
  expect_equal(c(ab$alpha_ci_lo, ab$alpha_ci_up), c(log(1 - 0.92), log(1 - 0.74)))
  expect_equal(ab$alpha_ci_up - ab$alpha_ci_lo, 2 * qnorm(0.975) * ab$alpha_se, tolerance = 1e-12)
  ah <- es_from_cronbach_alpha(0.85, cronbach_alpha_ci_lo = 0.74, cronbach_alpha_ci_up = 0.92,
                               alpha_to_es = "hakstian_whalen")         # increasing: no swap
  expect_equal(c(ah$alpha_ci_lo, ah$alpha_ci_up), 1 - (1 - c(0.74, 0.92))^(1/3))
  expect_equal(es_from_cronbach_alpha(0.85, n_sample = 100, n_items = 10)$alpha_se_source, "closed_form")
  expect_equal(es_from_cronbach_alpha(0.85, cronbach_alpha_se = 0.02)$alpha_se_source, "reported_se")
  expect_true(is.na(es_from_cronbach_alpha(0.85, alpha_se_source = "reported")$alpha_se_source))

  o <- es_from_omega(0.85, omega_ci_lo = 0.74, omega_ci_up = 0.92, omega_to_es = "raw")
  expect_equal(c(o$omega_ci_lo, o$omega_ci_up), c(0.74, 0.92))
  expect_equal(o$omega_se_source, "reported_ci")
  ob <- es_from_omega(0.85, omega_ci_lo = 0.74, omega_ci_up = 0.92)
  expect_equal(c(ob$omega_ci_lo, ob$omega_ci_up), c(log(1 - 0.92), log(1 - 0.74)))
  expect_equal(es_from_omega(0.85, omega_se = 0.02)$omega_se_source, "reported_se")
  expect_equal(es_from_omega(0.85, n_sample = 100, n_items = 10,
                             omega_se_source = "closed_form")$omega_se_source, "closed_form")
  expect_true(is.na(es_from_omega(0.85)$omega_se_source))
  # through the pipeline, the reported bounds survive
  df <- data.frame(study_id = "A", cronbach_alpha = 0.85, cronbach_alpha_ci_lo = 0.74,
                   cronbach_alpha_ci_up = 0.92, n_sample = 100, n_items = 10)
  s <- .q(summary(.q(convert_df(df, measure = "alpha", alpha_to_es = "raw", verbose = FALSE))))
  expect_equal(c(s$es_ci_lo_crude, s$es_ci_up_crude), c(0.74, 0.92), tolerance = 1e-10)
})

# --- M8: a reported reliability SE on the wrong scale passes every check -------------
#
# alpha = 0.90 with cronbach_alpha_se = 0.20 (n = 500): the closed form is 0.067, the
# supplied value is 30x that and, as a RAW-scale SE, exceeds 1 - alpha -- the
# signature of a Bonett-scale SE (or a CI half-width, or a variance) entered in the
# natural-scale column. The "clean" rows carry ~1.5x the raw closed form, the room a
# bootstrap SE under non-normality legitimately takes; 3x is the gate. Nothing flagged it: Tier-1 only sign-checks *_se, D2 needs a
# pool, F2 covers d/g/r/z and the log ratios only. Same on icc and omega.
test_that("M8: a reported alpha / icc / omega SE above its raw-scale ceiling is flagged [UNUSUAL], data preserved", {
  fl <- function(df, m) as.data.frame(.q(summary(.q(convert_df(df, measure = m, verbose = FALSE)), flags = TRUE)))
  s <- fl(data.frame(study_id = c("A", "B", "C"), cronbach_alpha = 0.9,
                     cronbach_alpha_se = c(0.2, 0.01, NA), n_sample = 500, n_items = 10), "alpha")   # 0.01 = 1.5x the raw closed form 0.0067
  expect_true(grepl("[UNUSUAL]", s$flags_crude[1], fixed = TRUE) && grepl('cronbach_alpha_se', s$flags_crude[1], fixed = TRUE) && grepl("above the ceiling", s$flags_crude[1], fixed = TRUE))
  expect_match(s$flags_crude[1], "Bonett")
  expect_false(grepl("above the ceiling", s$flags_crude[2], fixed = TRUE))
  expect_false(grepl("above the ceiling", s$flags_crude[3], fixed = TRUE))
  expect_equal(s$se_crude[1], 0.2 / (1 - 0.9), tolerance = 1e-10)        # preserved, delta-mapped
  # the n-aware ceiling: 0.05 is below 1 - alpha but 3x above the raw closed form at n = 500
  s2 <- fl(data.frame(study_id = c("A", "B"), cronbach_alpha = 0.9,
                      cronbach_alpha_se = c(0.05, 0.008), n_sample = 500, n_items = 10), "alpha")
  expect_true(grepl("above the ceiling", s2$flags_crude[1], fixed = TRUE))
  expect_false(grepl("above the ceiling", s2$flags_crude[2], fixed = TRUE))
  # without n the absolute gate alone applies
  s3 <- fl(data.frame(study_id = c("A", "B"), cronbach_alpha = 0.9,
                      cronbach_alpha_se = c(0.05, 0.2)), "alpha")
  expect_false(grepl("above the ceiling", s3$flags_crude[1], fixed = TRUE))
  expect_true(grepl("above the ceiling", s3$flags_crude[2], fixed = TRUE))
  si <- fl(data.frame(study_id = c("A", "B"), icc = 0.9, icc_se = c(0.2, 0.012),
                      n_sample = 500, n_measurements = 2), "icc")
  expect_true(grepl("[UNUSUAL]", si$flags_crude[1], fixed = TRUE) && grepl('icc_se', si$flags_crude[1], fixed = TRUE) && grepl("above the ceiling", si$flags_crude[1], fixed = TRUE))
  expect_false(grepl("above the ceiling", si$flags_crude[2], fixed = TRUE))
  so <- fl(data.frame(study_id = c("A", "B"), omega = 0.9, omega_se = c(0.2, 0.01),
                      n_sample = 500, n_items = 10), "omega")
  expect_true(grepl("[UNUSUAL]", so$flags_crude[1], fixed = TRUE) && grepl('omega_se', so$flags_crude[1], fixed = TRUE) && grepl("above the ceiling", so$flags_crude[1], fixed = TRUE))
  expect_false(grepl("above the ceiling", so$flags_crude[2], fixed = TRUE))
})

# --- M9: no near-perfect check for omega (C7 alpha / C8 ICC only) --------------------
test_that("M9: a near-perfect omega is flagged like a near-perfect alpha", {
  fl <- function(df, m, ...) as.data.frame(.q(summary(.q(convert_df(df, measure = m, verbose = FALSE, ...)), flags = TRUE)))
  df <- data.frame(study_id = c("A", "B"), omega = c(0.995, 0.80), omega_se = 0.01)
  s <- fl(df, "omega")                                   # bonett default: compared on the coefficient scale
  expect_true(grepl("Near-perfect omega", s$flags_crude[1], fixed = TRUE))
  expect_false(grepl("Near-perfect", s$flags_crude[2], fixed = TRUE))
  s2 <- fl(df, "omega", omega_to_es = "raw")
  expect_true(grepl("Near-perfect omega", s2$flags_crude[1], fixed = TRUE))
  s3 <- fl(df, "omega", flag_options = list(omega_max = 0.999))
  expect_false(grepl("Near-perfect", s3$flags_crude[1], fixed = TRUE))
})
