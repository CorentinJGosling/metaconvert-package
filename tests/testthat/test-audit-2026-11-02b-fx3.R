## Audit of 2026-11-02 (second round), psychometric fixes (corrector FX3): D-01 to D-13,
## E-15, H-04, H-05, H-12 (vignette), H-15 (compute_sdc, vignette). Every block fails on
## d2d8d14 (audit/2026-11-02-audit/fix/FX3/proof_pre.txt). The expected values are
## computed here by hand (closed forms, Spearman-Brown, trigamma) or by a Monte Carlo of
## two-way ANOVA tables, not by the functions under test.

skip_on_cran()

.q <- function(expr) suppressMessages(suppressWarnings(expr))

# The sources of the package actually loaded (the audited tree on a "pre" run), so that
# the documentation blocks read the roxygen of the tree under test. NA in an installed
# package, whose R/ holds no sources.
.fx3_root <- function() {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"),
                error = function(e) "")
  if (length(r) == 1L && nzchar(r) && file.exists(file.path(r, "R", "es_from_ICC.R"))) return(r)
  NA_character_
}
.fx3_src <- function(...) {
  root <- .fx3_root()
  if (is.na(root)) return(NULL)
  f <- file.path(root, ...)
  if (!file.exists(f)) return(NULL)
  readLines(f, warn = FALSE)
}
# the roxygen block written just above `fun <- function`
.fx3_rox <- function(lines, fun) {
  i <- grep(paste0("^", gsub(".", "\\.", fun, fixed = TRUE), " <- function"), lines)[1]
  if (is.na(i)) return(character(0))
  j <- i - 1L
  while (j >= 1L && grepl("^#'", lines[j])) j <- j - 1L
  paste(lines[(j + 1L):(i - 1L)], collapse = " ")
}

# ---------------------------------------------------------------------------------------
test_that("D-01: an interval that gives no standard error leaves the closed form to the three routes", {
  se_ab <- sqrt(2 * 10 / ((10 - 1) * (200 - 2)))                    # Bonett, alpha/omega
  se_icc <- sqrt(2 * (1 + (2 - 1) * 0.9)^2 / (2 * (2 - 1) * (200 - 1)))  # Bonett, ICC k = 2
  # a zero-width interval (a 2-dp print of [0.899, 0.901] at a very large n)
  a <- es_from_cronbach_alpha(0.9, n_sample = 200, n_items = 10,
                              cronbach_alpha_ci_lo = 0.9, cronbach_alpha_ci_up = 0.9)
  expect_equal(a$alpha_se, se_ab, tolerance = 1e-10)
  expect_identical(a$alpha_se_source, "closed_form")
  expect_lt(a$alpha_ci_lo, a$alpha); expect_gt(a$alpha_ci_up, a$alpha)
  a_raw <- es_from_cronbach_alpha(0.9, n_sample = 200, n_items = 10, alpha_to_es = "raw",
                                  cronbach_alpha_ci_lo = 0.9, cronbach_alpha_ci_up = 0.9)
  expect_equal(a_raw$alpha_se, (1 - 0.9) * se_ab, tolerance = 1e-10)
  # an infinite bound gives no standard error either (alpha alone accepted it)
  a_inf <- es_from_cronbach_alpha(0.9, n_sample = 200, n_items = 10,
                                  cronbach_alpha_ci_lo = -Inf, cronbach_alpha_ci_up = 0.95)
  expect_equal(a_inf$alpha_se, se_ab, tolerance = 1e-10)
  expect_identical(a_inf$alpha_se_source, "closed_form")
  # omega: the closed form only where omega_se_source asks for it
  w <- es_from_omega(0.9, omega_ci_lo = 0.9, omega_ci_up = 0.9, n_sample = 200, n_items = 10,
                     omega_se_source = "closed_form")
  expect_equal(w$omega_se, se_ab, tolerance = 1e-10)
  expect_identical(w$omega_se_source, "closed_form")
  w0 <- es_from_omega(0.9, omega_ci_lo = 0.9, omega_ci_up = 0.9, n_sample = 200, n_items = 10)
  expect_true(is.na(w0$omega_se))
  # ICC, on the three scales
  i <- es_from_icc(0.9, n_sample = 200, n_measurements = 2, icc_ci_lo = 0.9, icc_ci_up = 0.9)
  expect_equal(i$icc_se, se_icc, tolerance = 1e-10)
  expect_identical(i$icc_se_source, "closed_form")
  i_raw <- es_from_icc(0.9, n_sample = 200, n_measurements = 2, icc_ci_lo = 0.9,
                       icc_ci_up = 0.9, icc_to_es = "raw")
  expect_equal(i_raw$icc_se, (1 - 0.9) * se_icc, tolerance = 1e-10)
  # a usable interval still sets the standard error
  ok <- es_from_cronbach_alpha(0.9, n_sample = 200, n_items = 10,
                               cronbach_alpha_ci_lo = 0.88, cronbach_alpha_ci_up = 0.92)
  expect_identical(ok$alpha_se_source, "reported_ci")
  expect_equal(ok$alpha_se, abs(log(1 - 0.92) - log(1 - 0.88)) / (2 * qnorm(0.975)),
               tolerance = 1e-10)
  # through convert_df() with correct_inputs = FALSE (the interval is not cleaned there)
  d <- data.frame(study_id = "a", cronbach_alpha = 0.9, n_sample = 200, n_items = 10,
                  cronbach_alpha_ci_lo = 0.9, cronbach_alpha_ci_up = 0.9)
  s <- .q(summary(.q(convert_df(d, measure = "alpha", correct_inputs = FALSE, verbose = FALSE,
                                split_adjusted = FALSE))))
  expect_equal(s$se, se_ab, tolerance = 1e-10)
})

# ---------------------------------------------------------------------------------------
test_that("D-02, D-03: icc_type reads the model and the definition as two axes", {
  # McGraw & Wong (1996), in the words of Koo & Li (2016, table 3): the ten forms
  kl <- c(
    "One-way random effects, absolute agreement, single rater/measurement" = "agreement",
    "Two-way random effects, consistency, single rater/measurement" = "consistency",
    "Two-way random effects, absolute agreement, single rater/measurement" = "agreement",
    "Two-way mixed effects, consistency, single rater/measurement" = "consistency",
    "Two-way mixed effects, absolute agreement, single rater/measurement" = "agreement",
    "One-way random effects, absolute agreement, multiple raters/measurements" = "agreement_average",
    "Two-way random effects, consistency, multiple raters/measurements" = "consistency_average",
    "Two-way random effects, absolute agreement, multiple raters/measurements" = "agreement_average",
    "Two-way mixed effects, consistency, multiple raters/measurements" = "consistency_average",
    "Two-way mixed effects, absolute agreement, multiple raters/measurements" = "agreement_average")
  for (lab in names(kl)) {
    expect_identical(.icc_type_resolve(lab), kl[[lab]], label = lab)
  }
  expect_false(any(.icc_type_unrecognised(names(kl))))
  # SPSS's spelling: the definition named beside the model is the definition
  spss <- c("Two-Way Mixed, Absolute Agreement, Average Measures" = "agreement_average",
            "Two-Way Random, Consistency, Average Measures" = "consistency_average",
            "Two-Way Mixed, Absolute Agreement, Single Measures" = "agreement",
            "Two-Way Random, Consistency, Single Measures" = "consistency",
            "two-way mixed, absolute agreement" = "agreement",
            "two-way random, consistency" = "consistency")
  expect_identical(.icc_type_resolve(names(spss)), unname(spss))
  # Koo & Li's unit words
  expect_identical(.icc_type_resolve(c("absolute agreement, multiple raters",
                                       "consistency, multiple measurements",
                                       "single measurement", "consistency, mean of raters",
                                       "agreement, average of 3 raters")),
                   c("agreement_average", "consistency_average", "agreement",
                     "consistency_average", "agreement_average"))
  # a two-way model named alone does not say which definition was used: unread (flagged),
  # and the default applies; the Shrout & Fleiss codes keep their documented reading
  expect_true(all(is.na(.icc_type_resolve(c("two-way random", "Two-Way Mixed")))))
  # ... but the average unit named beside it is read, so that the ICC is stepped down (nC-01
  # of the audit of 2026-11-06, Q4 of the maintainer), as consistency under the mixed model
  # (Q1 of the audit of 2026-11-07, mC-04) and as the default definition under the random one
  expect_identical(.icc_type_resolve(c("two-way mixed effects, average measures",
                                       "two-way random effects, average measures")),
                   c("consistency_average", "agreement_average"))
  expect_true(all(.icc_type_unrecognised(c("two-way random", "two-way mixed"))))
  expect_identical(.icc_type_model_only(c("two-way mixed", "Two-Way Random, Average Measures",
                                          "banana", "agreement", NA,
                                          "two-way mixed, single measures, average measures")),
                   c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_warning(out <- .normalise_icc_type("two-way mixed"), "Unrecognised icc_type")
  expect_identical(out, "agreement")
  expect_identical(.icc_type_resolve(c("ICC(2,1)", "ICC(3,1)", "ICC(2,k)", "ICC(3,k)",
                                       "agreement - ICC(2,1)", "consistency - ICC(3,1)",
                                       "one-way random")),
                   c("agreement", "consistency", "agreement_average", "consistency_average",
                     "agreement", "consistency", "agreement"))
  # two definitions in one label remain a contradiction
  expect_true(is.na(.icc_type_resolve("agreement - ICC(3,1)")))
  # the estimate: an ICC_k of 0.90 on k = 3 is stepped down to 0.75
  i1 <- es_from_icc(0.90, n_sample = 30, n_measurements = 3,
                    icc_type = "Two-Way Random, Consistency, Average Measures")
  expect_equal(i1$icc, log(1 - 0.90 / (3 - 2 * 0.90)), tolerance = 1e-12)
  expect_identical(i1$icc_type, "consistency")
  i2 <- es_from_icc(0.90, n_sample = 30, n_measurements = 3,
                    icc_type = "Two-way mixed effects, absolute agreement, multiple raters/measurements")
  expect_equal(i2$icc, log(0.25), tolerance = 1e-12)
  expect_identical(i2$icc_type, "agreement")
  # the SEM route steps it down too: 6 sqrt(1 - 0.75) = 3
  r <- es_from_sd_reliability(scale_sd = 6, reliability = 0.90, n_sample = 100, k = 3,
                              reliability_type = "icc",
                              icc_type = "Two-way random effects, absolute agreement, multiple raters/measurements")
  expect_equal(r$sem_natural, 3, tolerance = 1e-12)
  # through convert_df(): no unreadable-label flag, the stepped-down estimate
  d <- data.frame(study_id = c("a", "b"), icc = 0.90, n_sample = 30, n_measurements = 3,
                  icc_type = c("Two-way mixed effects, consistency, multiple raters/measurements",
                               "Two-Way Mixed, Absolute Agreement, Average Measures"))
  s <- .q(summary(.q(convert_df(d, measure = "icc", verbose = FALSE, split_adjusted = FALSE)),
                  flags = TRUE))
  expect_equal(s$es, rep(log(0.25), 2), tolerance = 1e-12)
  expect_false(any(grepl("Unrecognised 'icc_type'", s$flags, fixed = TRUE)))
})

test_that("D-02: ?es_from_icc no longer says that a model name fixes the type", {
  src <- .fx3_src("R", "es_from_ICC.R")
  skip_if(is.null(src), "package sources not available")
  rox <- .fx3_rox(src, "es_from_icc")
  expect_false(grepl('\\code{"two-way mixed"} as the second', rox, fixed = TRUE))
  expect_match(rox, "McGraw", fixed = TRUE)
  expect_match(rox, "Koo", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("D-06: label keys do not depend on word order or a possessive", {
  expect_identical(.normalise_omega_type(c("hierarchical omega", "total omega", "subscale omega",
                                           "asymptotic omega", "omega asymptotic",
                                           "omega hierarchical subscale"), warn = FALSE),
                   c("hierarchical", "total", "subscale", "asymptotic", "asymptotic",
                     "hierarchical_subscale"))
  expect_identical(.normalise_alpha_type(c("alpha polychoric", "alpha ordinal", "Cronbach's alpha",
                                           "alpha standardized", "alpha (Cronbach)"), warn = FALSE),
                   c("polychoric", "polychoric", "covariance", "correlation", "covariance"))
  expect_identical(.normalise_omega_matrix(c("omega ordinal", "omega categorical"), warn = FALSE),
                   c("polychoric", "categorical"))
  apo <- intToUtf8(0x2019)       # a typographic apostrophe, built so that this file stays ASCII
  expect_identical(.normalise_sem_basis(c("Cronbach's alpha", paste0("McDonald", apo, "s omega")),
                                        warn = FALSE),
                   c("internal_consistency", "internal_consistency"))
  # the consequence under measure = "sem": no SEM from an omega_h, in either word order
  for (lab in c("omega hierarchical", "hierarchical omega")) {
    expect_true(is.na(es_from_sd_reliability(scale_sd = 6, reliability = 0.70, n_sample = 200,
                                             k = 10, reliability_type = "omega",
                                             omega_type = lab)$sem_natural), label = lab)
  }
  # and the unreadable-label flag no longer names such a cell
  u <- .label_unrecognised(data.frame(omega_type = "hierarchical omega",
                                      alpha_type = "Cronbach's alpha"))
  expect_false(u$omega_type$flag)
  expect_false(u$alpha_type$flag)
  # labels already read stay read: every key of every table gives its own value (the
  # "not reported" keys aside, which are blanks), and the normalisers stay idempotent
  maps <- list(.alpha_type_map, .omega_type_map, .omega_matrix_map, .omega_estimator_map,
               .sem_basis_map, .paired_d_type_map, .scale_metric_map)
  for (m in maps) {
    dg <- identical(m, .scale_metric_map)
    keep <- !names(m) %in% .label_blank_keys
    expect_identical(.label_resolve(names(m)[keep], m, digits = dg)$out, unname(m)[keep])
    v <- unname(m)[unname(m) %in% names(m)[keep]]
    expect_identical(.label_resolve(v, m, digits = dg)$out, v)
  }
  for (f in list(.normalise_alpha_type, .normalise_omega_type, .normalise_omega_matrix,
                 .normalise_omega_estimator, .normalise_sem_basis, .normalise_scale_metric)) {
    x <- c("hierarchical omega", "Cronbach's alpha", "alpha ordinal", "omega categorical",
           "bifactor CFA", "test-retest", "item mean", "?", NA)
    once <- f(x, warn = FALSE)
    expect_identical(f(once, warn = FALSE), once)
  }
  # a word order the tables do not hold stays unread
  expect_true(.label_resolve("total hierarchical", .omega_type_map)$bad)
})

# ---------------------------------------------------------------------------------------
test_that("E-15: a cell made of punctuation only says the value was not reported", {
  expect_identical(.normalise_scale_metric(c("?", "-", "/", NA, "", "sum", "not reported"),
                                           warn = FALSE),
                   c("unspecified", "unspecified", "unspecified", "sum", "sum", "sum",
                     "unspecified"))
  r <- .label_resolve(c("?", "-"), .alpha_type_map)
  expect_identical(r$blank, c(TRUE, TRUE))
  expect_identical(r$bad, c(FALSE, FALSE))
  expect_true(all(.icc_type_is_blank(c("?", "-", "/"))))
  expect_false(any(.icc_type_unrecognised(c("?", "-"))))
  # the floor check skips a row whose metric is a symbol, as it skips "not reported"
  d <- data.frame(study_id = c("A", "B"), cronbach_alpha = c(0.85, 0.80), n_items = 36,
                  n_sample = 200, scale_mean = 35, item_min = 0, n_response_categories = 5,
                  scale_metric = c("?", "not reported"))
  x <- .q(convert_df(d, measure = "alpha", verbose = FALSE))
  expect_identical(attr(x, "raw_data")$scale_metric, c("unspecified", "unspecified"))
  iv <- attr(x, "input_validation")
  expect_false(any(grepl("Floor effect", unlist(iv), fixed = TRUE)))
  # an icc_type of '?' is stored as a blank, like 'not reported'
  di <- data.frame(study_id = c("a", "b"), icc = 0.8, n_sample = 50, n_measurements = 2,
                   icc_type = c("?", "not reported"))
  xi <- .q(convert_df(di, measure = "icc", verbose = FALSE))
  expect_true(all(is.na(attr(xi, "raw_data")$icc_type)))
})

# ---------------------------------------------------------------------------------------
test_that("D-05: a fit with one between-study variance per level is refused", {
  set.seed(20261102)
  d <- expand.grid(sub = c("A", "B"), study = seq_len(40))
  vi <- 2 * 10 / ((10 - 1) * (200 - 2))
  d$yi <- ifelse(d$sub == "A", log(1 - 0.85), log(1 - 0.80)) +
    stats::rnorm(nrow(d), 0, ifelse(d$sub == "A", 0.14, 0.40)) + stats::rnorm(nrow(d), 0, sqrt(vi))
  d$vi <- vi
  m_diag <- metafor::rma.mv(yi, vi, random = ~ sub | study, struct = "DIAG", data = d)
  expect_length(m_diag$tau2, 2L)
  expect_error(reliability_heterogeneity(m_diag, threshold = 0.80),
               "one between-study variance per level")
  expect_error(sdc_mic_probability(m_diag, mic = 5), "one between-study variance per level")
  # nested components still add up, and one tau2 (struct = "CS") is still read
  m_nest <- metafor::rma.mv(yi, vi, random = ~ 1 | study / sub, data = d)
  expect_equal(reliability_heterogeneity(m_nest, threshold = 0.80)$tau,
               sqrt(sum(m_nest$sigma2)), tolerance = 1e-12)
  m_cs <- metafor::rma.mv(yi, vi, random = ~ sub | study, struct = "CS", data = d)
  expect_equal(reliability_heterogeneity(m_cs, threshold = 0.80)$tau, sqrt(m_cs$tau2),
               tolerance = 1e-12)
})

# ---------------------------------------------------------------------------------------
test_that("D-07: compute_sem() reads an agreement ICC's standard error against 1 - ICC only", {
  # the standard error of an ICC(A,1) of 0.80 at n = 200, k = 2, with 10% occasion variance
  # (Monte Carlo of the audit, 4000 two-way tables): 0.0918, above 3 (1 - 0.8)/sqrt(198)
  expect_gt(0.0918, 3 * (1 - 0.8) / sqrt(200 - 2))
  expect_no_warning(compute_sem(sd = 10, icc = 0.8, n_sample = 200, icc_se = 0.0918))
  expect_no_warning(compute_sem(sd = 10, icc = 0.8, n_sample = 200, icc_se = 0.0918,
                                icc_type = "agreement"))
  # the sample-size ceiling stays for a consistency ICC and for an alpha or an omega
  expect_warning(compute_sem(sd = 10, icc = 0.8, n_sample = 200, icc_se = 0.0918,
                             icc_type = "consistency"), "transformed-scale")
  expect_warning(compute_sem(sd = 10, reliability = 0.8, n_sample = 200, reliability_se = 0.0918),
                 "transformed-scale")
  # ... and the assumption-free bound 1 - ICC for an agreement ICC
  expect_warning(compute_sem(sd = 10, icc = 0.8, n_sample = 200, icc_se = 0.25),
                 "transformed-scale")
  # the value is used as supplied either way (delta method of the documented case 1)
  s <- compute_sem(sd = 10, icc = 0.8, n_sample = 200, icc_se = 0.0918)
  expect_equal(s$sem_se, sqrt(10^2 / (4 * 0.2) * 0.0918^2 + 0.2 * 10^2 / (2 * 199)),
               tolerance = 1e-12)
  src <- .fx3_src("R", "psychometric_utils.R")
  skip_if(is.null(src), "package sources not available")
  rox <- .fx3_rox(src, "compute_sem")
  expect_false(grepl("which no coefficient-scale standard error", rox, fixed = TRUE))
})

# ---------------------------------------------------------------------------------------
test_that("D-08: fisher_tf gives a consistency ICC the exact variance of ln(F)/2", {
  v_exact <- function(n, k) (trigamma((n - 1) / 2) + trigamma((n - 1) * (k - 1) / 2)) / 4
  v_bb <- function(n, k) 0.5 * (1 / (n - 1) + 1 / (n * (k - 1)))
  for (nk in list(c(10, 2), c(20, 3), c(50, 2))) {
    n <- nk[1]; k <- nk[2]
    cs <- es_from_icc(0.7, n_sample = n, n_measurements = k, icc_type = "consistency",
                      icc_to_es = "fisher_tf")
    expect_equal(cs$icc_se, sqrt(v_exact(n, k)), tolerance = 1e-12)
    ag <- es_from_icc(0.7, n_sample = n, n_measurements = k, icc_type = "agreement",
                      icc_to_es = "fisher_tf")
    expect_equal(ag$icc_se, sqrt(v_bb(n, k)), tolerance = 1e-12)
  }
  expect_equal(es_from_icc(0.7, n_sample = 10, n_measurements = 2, icc_type = "consistency",
                           icc_to_es = "fisher_tf")$icc_se, 0.3527, tolerance = 1e-3)
  # a stepped-down ICC(3,k) is the same F ratio
  ck <- es_from_icc(0.8, n_sample = 20, n_measurements = 3, icc_type = "ICC(3,k)",
                    icc_to_es = "fisher_tf")
  expect_equal(ck$icc_se, sqrt(v_exact(20, 3)), tolerance = 1e-12)
  # Monte Carlo of two-way tables, n = 10, k = 2, ICC(3,1) = 0.70
  set.seed(1102)
  R <- 20000; n <- 10; k <- 2; rho <- 0.7
  subj <- matrix(stats::rnorm(R * n, 0, sqrt(rho / (1 - rho))), R, n)
  y <- array(subj, c(R, n, k)) + array(stats::rnorm(R * n * k), c(R, n, k)) +
    aperm(array(c(0, 0.5), c(k, R, n)), c(2, 3, 1))           # fixed rater shift
  rm <- apply(y, c(1, 2), mean); cm <- apply(y, c(1, 3), mean); gm <- apply(y, 1, mean)
  msr <- k * rowSums((rm - gm)^2) / (n - 1)
  res <- y - array(rm, c(R, n, k)) - aperm(array(cm, c(R, k, n)), c(1, 3, 2)) + array(gm, c(R, n, k))
  mse <- rowSums(res^2, dims = 1) / ((n - 1) * (k - 1))
  icc_hat <- (msr - mse) / (msr + (k - 1) * mse)
  z <- es_from_icc(icc_hat, n_sample = n, n_measurements = k, icc_type = "consistency",
                   icc_to_es = "fisher_tf")
  sd_emp <- stats::sd(z$icc, na.rm = TRUE)
  expect_equal(sd_emp / sqrt(v_exact(n, k)), 1, tolerance = 0.02)
  expect_gt(sd_emp / sqrt(v_bb(n, k)), 1.05)
  src <- .fx3_src("R", "es_from_ICC.R")
  skip_if(is.null(src), "package sources not available")
  expect_match(.fx3_rox(src, "es_from_icc"), "trigamma", fixed = TRUE)
})

# ---------------------------------------------------------------------------------------
test_that("D-12: es_from_sd_reliability() names an unreadable icc_type on a direct call", {
  # 'ICC(2,3)' is read as ICC(2,k) since nC-02 of the audit of 2026-11-06: a code that no
  # table holds stands for the unreadable label
  expect_warning(r <- es_from_sd_reliability(scale_sd = 6, reliability = 0.9, n_sample = 100,
                                             k = 3, reliability_type = "icc",
                                             icc_type = "ICC(4,1)"),
                 "Unrecognised icc_type")
  expect_equal(r$sem_natural, 6 * sqrt(1 - 0.9), tolerance = 1e-12)   # read as the default
  expect_no_warning(es_from_sd_reliability(scale_sd = 6, reliability = 0.9, n_sample = 100,
                                           k = 3, reliability_type = "icc",
                                           icc_type = "ICC(2,k)"))
  # convert_df() stores the column normalised, so its run does not repeat the warning
  d <- data.frame(study_id = "a", icc = 0.9, scale_sd = 6, n_sample = 100, n_measurements = 3,
                  icc_type = "ICC(4,1)")
  w <- testthat::capture_warnings(convert_df(d, measure = "sem", verbose = FALSE))
  expect_false(any(grepl("Unrecognised icc_type", w, fixed = TRUE)))
})

# ---------------------------------------------------------------------------------------
test_that("D-04, D-09, D-11, H-05, H-12, H-15: the vignette and the help pages say what is true", {
  vig <- .fx3_src("vignettes", "Psychometrics.Rmd")
  om <- .fx3_src("R", "es_from_OMEGA.R")
  sem <- .fx3_src("R", "es_from_SEM.R")
  pu <- .fx3_src("R", "psychometric_utils.R")
  skip_if(is.null(vig) || is.null(om) || is.null(sem) || is.null(pu), "package sources not available")
  v <- paste(vig, collapse = " ")
  rox_om <- .fx3_rox(om, "es_from_omega")
  # D-04: no direction of the closed form's error for omega
  expect_false(grepl("formula is too small", rox_om, fixed = TRUE))
  expect_false(grepl("too small where omega is chosen", v, fixed = TRUE))
  # D-09: a large-sample variance, not an exact one
  expect_false(grepl("It is exact for ICC(3,1).", v, fixed = TRUE))
  # D-11: "n" is not conservative whatever the items
  expect_false(grepl('The default \\code{"n"} is conservative.', .fx3_rox(sem, "es_from_sem"),
                     fixed = TRUE))
  expect_false(grepl('The default, `sem_df = "n"`, is conservative.', v, fixed = TRUE))
  # H-05: Flora (2020): the semTools 'omega' row of a bifactor model is not a total-score
  # reliability, and the openness example's omega is 0.61 (0.60 is its alpha)
  expect_false(grepl("the total (0.97", rox_om, fixed = TRUE))
  expect_false(grepl("is the total omega (0.97", v, fixed = TRUE))
  expect_false(grepl("whose omega is 0.60", rox_om, fixed = TRUE))
  expect_false(grepl("whose omega is 0.60", v, fixed = TRUE))
  # H-12: no bold in the prose of the vignette
  expect_false(any(grepl("**Do not use", vig, fixed = TRUE)))
  # H-15: no pointer to a coverage figure ?compute_sem no longer gives, no internal figure
  expect_false(grepl("about 0.90 instead of the nominal 0.95", .fx3_rox(pu, "compute_sdc"),
                     fixed = TRUE))
  expect_false(grepl("0.48 to 1.68", v, fixed = TRUE))
})

test_that("D-10, D-13, H-04: references and advice of the SEM and ICC pages", {
  icc <- .fx3_src("R", "es_from_ICC.R")
  sem <- .fx3_src("R", "es_from_SEM.R")
  skip_if(is.null(icc) || is.null(sem), "package sources not available")
  rox_icc <- .fx3_rox(icc, "es_from_icc")
  # D-10: convert with the single-measurement ICC the function returns
  expect_false(grepl("using the ICC you entered", rox_icc, fixed = TRUE))
  # D-13: the works cited have their entries
  rb <- .fx3_rox(sem, "sem_backtransform")
  expect_match(rb, "@references", fixed = TRUE)
  expect_match(rb, "e100119", fixed = TRUE)
  expect_match(rb, "Spiegelhalter", fixed = TRUE)
  expect_match(rb, "Riley", fixed = TRUE)
  sd_diff <- .fx3_rox(sem, "es_from_sd_diff")
  expect_match(sd_diff, "@references", fixed = TRUE)
  expect_match(sd_diff, "de Vet, H. C. W.", fixed = TRUE)
  expect_match(sd_diff, "1033-1039", fixed = TRUE)
  # H-04: the exact title of the COSMIN entry, and no support claimed from it that it does
  # not give; the 2018 manual is cited where its Fisher z is
  sdr <- .fx3_rox(sem, "es_from_sd_reliability")
  expect_false(grepl("outcome measurement instruments: user manual", sdr, fixed = TRUE))
  expect_false(grepl("see also Mokkink et al.,", sdr, fixed = TRUE))
  expect_match(sdr, "10.1007/s11136-024-03761-6", fixed = TRUE)
  expect_match(rox_icc, "version 1.0", fixed = TRUE)
})
