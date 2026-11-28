## Audit of the diff 8b318e1..079b3b0 (2026-11-07), psychometric fixes (corrector F3):
## mC-01, mC-02, mC-03, mC-04 (Q1 = yes), mC-05, mC-06 and the reliability part of mM-01.
## Every block fails on 079b3b0 (audit/2026-11-07-diff-audit/fix/F3/proof_pre.txt). The
## expected values are computed here by hand (inverse Spearman-Brown, Bonett's closed form,
## the trigamma variance of ln(F)/2), not by the functions under test.

skip_on_cran()

.q <- function(expr) suppressMessages(suppressWarnings(expr))
# the warnings an expression raises, its value returned in `value`
.w <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(x) {
    w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning")
  })
  list(value = v, warnings = w)
}
.sb1 <- function(rk, k) rk / (k - (k - 1) * rk)
.bonett_se <- function(rho, n, k) sqrt(2 * (1 + (k - 1) * rho)^2 / (k * (k - 1) * (n - 1)))
.en <- intToUtf8(0x2013)

# ---------------------------------------------------------------------------------------
test_that("mC-01: a range or a decimal of raters in an icc_type label gives no k", {
  rk <- 0.90; n <- 40
  labs <- c("average of 2-3 raters", paste0("average of 2", .en, "3 raters"), "mean of 2.5 raters",
            "average of 10-15 raters", "average of 2 3 raters",
            "agreement, average of 2-3 raters", "consistency average of 2-3 raters")
  pr <- .icc_type_parse(labs)
  # still read as average measures, but no number of measurements read from the label
  expect_identical(pr$out, c(rep("agreement_average", 6), "consistency_average"))
  expect_true(all(is.na(pr$k)))
  expect_true(all(is.na(pr$k_conflict)))
  kl <- .icc_k_from_label(labs, c(NA, 3, NA, 3, NA, 3, NA))
  expect_false(any(kl$filled))
  expect_false(any(kl$clash))
  # a whole number standing alone is still read, and two numbers are still a conflict
  pr2 <- .icc_type_parse(c("average of 3 raters", "ICC(2,3)", "mean of 4 judges",
                           "agreement, average of 3 raters", "ICC(2,3), average of 4 raters",
                           "average of 10 raters"))
  expect_identical(pr2$k, c(3, 3, 4, 3, NA, 10))
  expect_identical(pr2$k_conflict, c(NA, NA, NA, NA, "3 and 4", NA))
  # the route: with n_measurements = 3 the ICC is stepped down at k = 3 (0.75 by hand, it was
  # NA: a false clash with k = 23), without it the row is NA and named (it was 0.2813, k = 23)
  r1 <- .w(es_from_icc(icc = rk, n_sample = n, n_measurements = 3,
                       icc_type = "average of 2-3 raters", icc_to_es = "raw"))
  expect_equal(r1$value$icc, .sb1(rk, 3), tolerance = 1e-12)
  expect_equal(.sb1(rk, 3), 0.75, tolerance = 1e-12)
  expect_equal(r1$value$n_measurements, 3)
  r2 <- .w(es_from_icc(icc = rk, n_sample = n, icc_type = "mean of 2.5 raters", icc_to_es = "raw"))
  expect_true(is.na(r2$value$icc))
  expect_true(any(grepl("needs n_measurements", r2$warnings, fixed = TRUE)))
  # the SEM routes: SD 10 at an ICC_1 of 0.75 gives 10 sqrt(0.25) = 5
  s1 <- .q(es_from_sd_reliability(scale_sd = 10, reliability = rk, n_sample = n, k = 3,
                                  reliability_type = "icc", icc_type = "average of 10-15 raters"))
  expect_equal(s1$sem_natural, 5, tolerance = 1e-12)
  s2 <- .q(compute_sem(sd = 10, icc = rk, n_sample = n, n_measurements = 3,
                       icc_type = "average of 2-3 raters"))
  expect_equal(s2$sem, 5, tolerance = 1e-12)
  # convert_df(): the blank n_measurements is not filled (it was 23), the row gives no
  # estimate and says it needs n_measurements; with 3 the row gives 0.75
  d <- data.frame(study_id = c("a", "b"), icc = rk, n_sample = n, n_measurements = c(NA, 3),
                  icc_type = "average of 2-3 raters")
  x <- .q(convert_df(d, measure = "icc", icc_to_es = "raw", verbose = FALSE))
  sm <- .q(summary(x, flags = TRUE))
  expect_true(is.na(sm$es_crude[1]))
  expect_true(is.na(sm$n_measurements[1]))
  expect_match(sm$flags_crude[1], "needs 'n_measurements'", fixed = TRUE)
  expect_equal(sm$es_crude[2], 0.75, tolerance = 1e-12)
  expect_false(grepl("disagrees", sm$flags_crude[2], fixed = TRUE))
})

# ---------------------------------------------------------------------------------------
test_that("mC-02: the back-transforms refuse a location-scale fit and one tau2 per level", {
  skip_if_not_installed("metafor")
  k <- 12
  n <- c(60, 85, 120, 150, 210, 260, 300, 340, 380, 95, 175, 230)
  x <- c(-1.2, -0.8, -0.5, -0.2, 0, 0.1, 0.3, 0.5, 0.8, 1.1, 1.4, -1.5)
  semy <- log(c(2.1, 2.5, 3.0, 2.8, 3.3, 2.2, 3.7, 2.9, 3.1, 2.4, 3.5, 2.6))
  semv <- 1 / (2 * (n - 1))
  a <- c(0.81, 0.78, 0.86, 0.90, 0.75, 0.83, 0.88, 0.79, 0.84, 0.87, 0.80, 0.92)
  yi <- log(1 - a); vi <- 2 * 10 / (9 * (n - 2))
  grp <- rep(c("g1", "g2"), each = 6); sid <- seq_len(k)
  lsS <- .q(metafor::rma(semy, vi = semv, scale = ~ x))
  lsA <- .q(metafor::rma(yi, vi = vi, scale = ~ x))
  mvS <- .q(metafor::rma.mv(semy, semv, random = ~ grp | sid, struct = "DIAG"))
  mvA <- .q(metafor::rma.mv(yi, vi, random = ~ grp | sid, struct = "DIAG"))
  expect_error(sem_backtransform(lsS), "location-scale model", fixed = TRUE)
  expect_error(reliability_backtransform(lsA), "location-scale model", fixed = TRUE)
  expect_error(sem_backtransform(mvS), "one between-study variance per level", fixed = TRUE)
  expect_error(reliability_backtransform(mvA), "one between-study variance per level", fixed = TRUE)
  # the message is the one the heterogeneity helpers give
  e1 <- tryCatch(reliability_heterogeneity(lsA), error = conditionMessage)
  e2 <- tryCatch(reliability_backtransform(lsA), error = conditionMessage)
  expect_identical(e1, e2)
  # an intercept-only fit with one tau2, univariate or multilevel, is still back-transformed
  m1 <- .q(metafor::rma(semy, vi = semv))
  b1 <- sem_backtransform(m1)
  expect_equal(b1$sem, exp(as.numeric(m1$beta)), tolerance = 1e-12)
  expect_true(all(c("sem_pi_lo", "sem_pi_up") %in% names(b1)))
  m2 <- .q(metafor::rma.mv(yi, vi, random = ~ 1 | sid))
  b2 <- reliability_backtransform(m2)
  expect_equal(b2$reliability, 1 - exp(as.numeric(m2$beta)), tolerance = 1e-12)
})

# ---------------------------------------------------------------------------------------
test_that("mC-03: the route warning says 'converted' only of rows that are, and names a missing k", {
  lab <- "Two-Way Random, Average Measures"
  # no k: NA, and the warnings say why, not "converted"
  r <- .w(es_from_icc(icc = 0.9, n_sample = 40, icc_type = lab, icc_to_es = "raw"))
  expect_true(is.na(r$value$icc))
  expect_false(any(grepl("converted to a single-measurement ICC", r$warnings, fixed = TRUE) &
                     !grepl("needs n_measurements", r$warnings, fixed = TRUE)))
  expect_true(any(grepl("needs n_measurements", r$warnings, fixed = TRUE)))
  expect_true(any(grepl("not the definition", r$warnings, fixed = TRUE)))
  # a k that disagrees with the label: NA, the clash warning, no "converted"
  r <- .w(es_from_icc(icc = 0.9, n_sample = 40, n_measurements = 4,
                      icc_type = "Two-Way Random, Average of 3 raters", icc_to_es = "raw"))
  expect_true(is.na(r$value$icc))
  expect_false(any(grepl(", and converted to a single-measurement ICC", r$warnings, fixed = TRUE)))
  # with k: stepped down, and then the warning says so
  r <- .w(es_from_icc(icc = 0.9, n_sample = 40, n_measurements = 3, icc_type = lab,
                      icc_to_es = "raw"))
  expect_equal(r$value$icc, 0.75, tolerance = 1e-12)
  expect_true(any(grepl("and converted to a single-measurement ICC", r$warnings, fixed = TRUE)))
  # the SEM route names its missing k by its own argument
  s <- .w(es_from_sd_reliability(scale_sd = 10, reliability = 0.9, n_sample = 40,
                                 reliability_type = "icc", icc_type = lab))
  expect_true(is.na(s$value$sem))
  expect_true(any(grepl("needs k (2 or more)", s$warnings, fixed = TRUE)))
  expect_false(any(grepl("converted to a single-measurement ICC", s$warnings, fixed = TRUE) &
                     !grepl("needs k", s$warnings, fixed = TRUE)))
  # compute_sem() keeps its own warning, and no longer adds a contradictory "converted"
  cs <- .w(compute_sem(sd = 10, icc = 0.9, n_sample = 40, icc_type = lab))
  expect_true(is.na(cs$value$sem))
  expect_false(any(grepl(", and converted to a single-measurement ICC", cs$warnings, fixed = TRUE)))
  # inside convert_df() Tier 1 names the row: no route warning there, whatever the measure
  d <- data.frame(study_id = "a", icc = 0.9, n_sample = 40, scale_sd = 10,
                  icc_type = "average measures")
  for (m in c("icc", "sem", "d")) {
    w <- .w(suppressMessages(convert_df(d, measure = m, verbose = FALSE)))$warnings
    expect_false(any(grepl("needs n_measurements|needs k", w)), label = m)
  }
})

# ---------------------------------------------------------------------------------------
test_that("mC-04 (Q1): a two-way mixed model with average measures and no definition is consistency", {
  mixed <- c("Two-Way Mixed, Average Measures", "two-way mixed effects, multiple raters",
             "two-way mixed average", "Two-Way Mixed Effects, Average Measures",
             "two way mixed average measures", "average measures - two-way mixed")
  random <- c("Two-Way Random, Average Measures", "two-way random effects, multiple raters",
              "two-way random average", "two-way, average measures")
  expect_identical(.icc_type_resolve(mixed), rep("consistency_average", length(mixed)))
  expect_identical(.icc_type_resolve(random), rep("agreement_average", length(random)))
  expect_true(all(.icc_type_model_only(c(mixed, random))))
  # alone or with a single measurement it stays unread (Q-P3-2), and a definition named
  # beside the model still decides
  expect_true(all(is.na(.icc_type_resolve(c("two-way mixed", "two-way mixed, single measures")))))
  expect_identical(.icc_type_resolve(c("Two-Way Mixed, Absolute Agreement, Average Measures",
                                       "Two-Way Mixed, Consistency, Average Measures")),
                   c("agreement_average", "consistency_average"))
  # the warning of a direct call says which definition is taken
  w <- .w(es_from_icc(icc = 0.9, n_sample = 10, n_measurements = 3, icc_type = mixed[1]))$warnings
  expect_true(any(grepl("read as a consistency ICC", w, fixed = TRUE)))
  # route / pipeline parity on the three scales, against values computed by hand at
  # ICC_k 0.90, k = 3, n = 10 (ICC_1 0.75): Bonett ln(0.25), raw 0.75, Fisher
  # z = ln((1 + 2 x 0.75)/0.25)/2 with the consistency variance (psi'(4.5) + psi'(9))/4
  rk <- 0.9; k <- 3; n <- 10; r1 <- .sb1(rk, k)
  fz <- 0.5 * log((1 + (k - 1) * r1) / (1 - r1))
  fse <- sqrt((trigamma((n - 1) / 2) + trigamma((n - 1) * (k - 1) / 2)) / 4)
  expect_equal(fse, 0.3026, tolerance = 1e-4)                   # 0.2838 as agreement
  exp_es <- c(bonett = log(1 - r1), raw = r1, fisher_tf = fz)
  exp_se <- c(bonett = .bonett_se(r1, n, k), raw = (1 - r1) * .bonett_se(r1, n, k), fisher_tf = fse)
  d <- data.frame(study_id = "a", icc = rk, n_sample = n, n_measurements = k, icc_type = mixed[1])
  for (sc in names(exp_es)) {
    e <- .q(es_from_icc(icc = rk, n_sample = n, n_measurements = k, icc_type = mixed[1],
                        icc_to_es = sc))
    sm <- .q(summary(convert_df(d, measure = "icc", icc_to_es = sc, verbose = FALSE)))
    expect_equal(e$icc, exp_es[[sc]], tolerance = 1e-10, label = sc)
    expect_equal(e$icc_se, exp_se[[sc]], tolerance = 1e-10, label = sc)
    expect_equal(sm$es_crude, exp_es[[sc]], tolerance = 1e-10, label = sc)
    expect_equal(sm$se_crude, exp_se[[sc]], tolerance = 1e-10, label = sc)
    expect_identical(e$icc_type, "consistency", label = sc)
  }
  # a consistency ICC keeps its computed SE under icc_agreement_se = "drop", and gets no
  # agreement-SE note
  x <- .q(convert_df(d, measure = "icc", icc_agreement_se = "drop", verbose = FALSE))
  sm <- .q(summary(x, flags = TRUE))
  expect_equal(sm$se_crude, .bonett_se(r1, n, k), tolerance = 1e-10)
  expect_false(grepl("ICC agreement-type SE", sm$flags_crude, fixed = TRUE))
  # the random model keeps the default definition, so "drop" leaves it out of the pool
  d2 <- transform(d, icc_type = random[1])
  sm2 <- .q(summary(convert_df(d2, measure = "icc", icc_agreement_se = "drop", verbose = FALSE)))
  expect_true(is.na(sm2$se_crude))
})

# ---------------------------------------------------------------------------------------
test_that("mC-05: a Shrout-Fleiss code without parentheses or with a semicolon is read", {
  codes <- c("ICC2,3", "ICC 2,3", "ICC(2;3)", "ICC2;3", "ICC (2,3)", "ICC(2, 3)")
  pr <- .icc_type_parse(codes)
  expect_identical(pr$out, rep("agreement_average", length(codes)))
  expect_identical(pr$k, rep(3, length(codes)))
  expect_false(any(.icc_type_unrecognised(codes)))
  expect_identical(.icc_type_resolve(c("ICC 3,4", "ICC A,3", "ICC 3,1 consistency",
                                       "ICC 2,1 agreement", "ICC2,1", "ICC 3,1", "ICC 2,k")),
                   c("consistency_average", "agreement_average", "consistency", "agreement",
                     "agreement", "consistency", "agreement_average"))
  # still a contradiction, still unread
  expect_true(all(is.na(.icc_type_resolve(c("ICC 3,1 agreement", "ICC 2,3,4")))))
  # through convert_df(): the ICC of a mean of 3 ratings is stepped down, ln(1 - 0.75)
  d <- data.frame(study_id = paste0("s", seq_along(codes)), icc = 0.9, n_sample = 40,
                  n_measurements = 3, icc_type = codes)
  sm <- .q(summary(convert_df(d, measure = "icc", verbose = FALSE), flags = TRUE))
  expect_equal(sm$es_crude, rep(log(1 - .sb1(0.9, 3)), length(codes)), tolerance = 1e-10)
  expect_equal(log(1 - .sb1(0.9, 3)), -1.3863, tolerance = 1e-4)
  expect_false(any(grepl("Unrecognised 'icc_type'", sm$flags_crude, fixed = TRUE)))
  # and the number in the code fills a blank n_measurements, as 'ICC(2,3)' does
  d$n_measurements <- NA
  sm <- .q(summary(convert_df(d, measure = "icc", verbose = FALSE)))
  expect_equal(sm$es_crude, rep(log(1 - .sb1(0.9, 3)), length(codes)), tolerance = 1e-10)
})

# ---------------------------------------------------------------------------------------
test_that("mC-06: McGraw & Wong's ICC(k) is the average-measures ICC of the one-way model", {
  expect_identical(.icc_type_resolve(c("ICC(k)", "ICCk", "ICC (k)", "icc(K)")),
                   rep("agreement_average", 4))
  expect_identical(.icc_type_resolve("ICC(1)"), "agreement")
  expect_false(any(.icc_type_unrecognised(c("ICC(k)", "ICCk"))))
  d <- data.frame(study_id = "s", icc = 0.9, n_sample = 40, n_measurements = 3,
                  icc_type = "ICC(k)")
  sm <- .q(summary(convert_df(d, measure = "icc", verbose = FALSE), flags = TRUE))
  expect_equal(sm$es_crude, log(1 - .sb1(0.9, 3)), tolerance = 1e-10)    # -1.3863, was -2.3026
  expect_false(grepl("Unrecognised 'icc_type'", sm$flags_crude, fixed = TRUE))
  e <- .q(es_from_icc(icc = 0.9, n_sample = 40, n_measurements = 3, icc_type = "ICC(k)"))
  expect_equal(e$icc, log(0.25), tolerance = 1e-10)
})

# ---------------------------------------------------------------------------------------
test_that("mM-01: every option of the reliability functions folds case and surrounding spaces", {
  skip_if_not_installed("metafor")
  # The functions defined in the six psychometric files of the tree under test, found by
  # parsing those files: an option added later is swept without being listed here.
  root <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  files <- c("es_from_ICC.R", "es_from_SEM.R", "es_from_ALPHA.R", "es_from_OMEGA.R",
             "psychometric_utils.R", "internal_labels.R")
  # an installed package has an R/ folder without any .R file: test the files, not the
  # folder (gH-03 of the verification of 2026-11-17)
  skip_if(!(length(root) == 1L && nzchar(root) && all(file.exists(file.path(root, "R", files)))),
          "package sources not available")
  defs <- unlist(lapply(file.path(root, "R", files), function(f) {
    ex <- parse(f, keep.source = FALSE)
    nm <- vapply(ex, function(e) {
      if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
          is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) as.character(e[[2]]) else ""
    }, character(1))
    nm[nzchar(nm)]
  }))
  fns <- intersect(defs, getNamespaceExports(asNamespace("metaConvert")))
  expect_true(length(fns) >= 15)
  opts <- list(sem_to_es = c("log", "raw"), sem_df = c("n", "nk"),
               alpha_to_es = c("bonett", "raw", "hakstian_whalen"),
               omega_to_es = c("bonett", "raw", "hakstian_whalen"),
               icc_to_es = c("bonett", "raw", "fisher_tf"), agreement_se = c("compute", "drop"),
               alpha_se_source = c("closed_form", "reported"),
               omega_se_source = c("reported", "closed_form"),
               reliability_type = c("icc", "alpha", "omega"), icc_se_scale = c("raw", "bonett"),
               pi_type = c("riley", "default", "simple", "t"),
               method = c("bonett", "raw", "hakstian_whalen", "fisher_tf"))
  # labels, read through the shared vocabulary rather than matched as options
  labels <- c("icc_type", "alpha_type", "omega_type", "omega_matrix", "omega_estimator",
              "sem_basis", "scale_metric")
  n <- c(60, 85, 120, 150, 210, 260, 300, 340)
  a <- c(0.81, 0.78, 0.86, 0.90, 0.75, 0.83, 0.88, 0.79)
  fitA <- .q(metafor::rma(log(1 - a), vi = 2 * 10 / (9 * (n - 2))))
  fitS <- .q(metafor::rma(log(c(2.1, 2.5, 3.0, 2.8, 3.3, 2.2, 3.7, 2.9)), vi = 1 / (2 * (n - 1))))
  base <- list(
    es_from_cronbach_alpha = list(cronbach_alpha = 0.85, n_sample = 100, n_items = 10),
    es_from_omega = list(omega = 0.85, omega_se = 0.02, n_sample = 100, n_items = 10),
    es_from_icc = list(icc = 0.8, n_sample = 50, n_measurements = 2),
    es_from_sem = list(sem = 3, sem_se = 0.3, n_sample = 50, n_measurements = 2),
    es_from_sdc = list(sdc = 8, sdc_level = 95, n_sample = 50, n_measurements = 2),
    es_from_sd_diff = list(sd_diff = 4, n_sample = 50),
    es_from_sd_reliability = list(scale_sd = 10, reliability = 0.8, n_sample = 50, k = 2),
    compute_sem = list(sd = 10, icc = 0.8, n_sample = 100, icc_se = 0.02),
    reliability_backtransform = list(x = fitA, n_measurements = 2),
    reliability_heterogeneity = list(x = fitA, n_measurements = 2),
    sem_backtransform = list(x = fitS),
    sdc_mic_probability = list(x = fitS, mic = 8))
  run <- function(fn, args) tryCatch(.q(do.call(fn, args)), error = function(e) structure(
    conditionMessage(e), class = "err"))
  checked <- 0L
  for (fn in fns) {
    fm <- formals(get(fn, envir = asNamespace("metaConvert")))
    is_opt <- vapply(fm, function(v) is.character(v) && length(v) >= 1L, logical(1))
    o_fn <- setdiff(names(fm)[is_opt], labels)
    if (!length(o_fn)) next
    # an option this sweep does not know would escape it: list it in `opts`
    expect_true(all(o_fn %in% names(opts)), label = paste(fn, paste(o_fn, collapse = ", ")))
    expect_true(fn %in% names(base), label = paste("base arguments for", fn))
    if (!fn %in% names(base)) next
    for (o in intersect(o_fn, names(opts))) {
      for (v in opts[[o]]) {
        a1 <- base[[fn]]; a1[[o]] <- v
        r0 <- run(fn, a1)
        if (inherits(r0, "err")) next          # not usable with these inputs
        for (vv in c(toupper(v), paste0("  ", v, " "), paste0(toupper(substr(v, 1, 1)), substring(v, 2)))) {
          a2 <- base[[fn]]; a2[[o]] <- vv
          r2 <- run(fn, a2)
          checked <- checked + 1L
          expect_false(inherits(r2, "err"), label = paste(fn, o, shQuote(vv)))
          if (!inherits(r2, "err")) expect_equal(r2, r0, label = paste(fn, o, shQuote(vv)))
        }
      }
    }
  }
  expect_true(checked > 80)
  # the four of the finding by name, with an rma fit so that pi_type reaches predict()
  expect_equal(reliability_backtransform(fitA, method = " Bonett ", pi_type = "RILEY"),
               reliability_backtransform(fitA))
  expect_equal(.q(sem_backtransform(fitS, pi_type = " Default ")),
               .q(sem_backtransform(fitS, pi_type = "default")))
  expect_equal(.q(compute_sem(sd = 10, icc = 0.8, n_sample = 100, icc_se = 0.05,
                              icc_se_scale = "Bonett")),
               .q(compute_sem(sd = 10, icc = 0.8, n_sample = 100, icc_se = 0.05,
                              icc_se_scale = "bonett")))
  expect_equal(es_from_sd_reliability(scale_sd = 10, reliability = 0.8, n_sample = 50, k = 10,
                                      reliability_type = "Alpha"),
               es_from_sd_reliability(scale_sd = 10, reliability = 0.8, n_sample = 50, k = 10,
                                      reliability_type = "alpha"))
  # an unknown value is still an error
  expect_error(reliability_backtransform(-1.9, method = "bonet"), "not in tolerated values")
  expect_error(es_from_sd_reliability(scale_sd = 10, reliability = 0.8, n_sample = 50,
                                      reliability_type = "kappa"))
})
