## Audit of the diff 0e78fae..0222fd2 (2026-11-15), corrector C5: icc_type labels, pool_arms(),
## psychometric routes and pages. Every block fails on tree_0222fd2 (fix/C5/proof_pre.txt). The
## expected values are computed here by hand (Cochrane's combination of arms, Bonett's closed
## form, the definition of a prediction interval), never by the function under test.
skip_on_cran()

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  })
  list(value = v, w = w)
}
# The sources of the package loaded (the audited tree on a "pre" run), so the page blocks read
# the roxygen of the tree under test; NULL in an installed package.
.c5_root <- function() {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  if (length(r) == 1L && nzchar(r) && file.exists(file.path(r, "R", "es_from_ICC.R"))) r else NA_character_
}
.c5_text <- function(...) {
  root <- .c5_root()
  if (is.na(root)) return(NULL)
  f <- file.path(root, ...)
  if (!file.exists(f)) return(NULL)
  s <- sub("^#' ?", "", readLines(f, warn = FALSE))
  gsub("\\s+", " ", paste(s, collapse = " "))
}

test_that("jC-02 (QJ25): a code followed by a number and a rater word is unread in every spelling", {
  sisters <- c("ICC(2, 3 raters)", "ICC(2; 3 raters)", "ICC 2 (3 raters)", "ICC 2 3 raters",
               "ICC(2) 3 raters", "ICC 2: 3 raters", "ICC_2_3_raters", "ICC 3 (2 measurements)",
               "ICC 1 (4 raters)")
  expect_true(all(is.na(.q(.icc_type_resolve(sisters)))))
  expect_true(all(.q(.icc_type_unrecognised(sisters))))
  # end to end, beside n_measurements = 3: the ICC is kept as the single-measures value
  # entered (0.90, not the stepped-down 0.9 / (3 - 2 x 0.9) = 0.75), and the label is flagged
  for (lb in sisters[1:3]) {
    d <- data.frame(study_id = "a", icc = 0.90, n_sample = 50, n_measurements = 3, icc_type = lb)
    s <- .q(summary(.q(convert_df(d, measure = "icc", icc_to_es = "raw", verbose = FALSE)), flags = TRUE))
    expect_equal(s$es_crude, 0.90, tolerance = 1e-12, info = lb)
    expect_match(s$flags_crude, "Unrecognised 'icc_type'", fixed = TRUE, info = lb)
  }
  # the code alone is the mean of 3 ratings, as Shrout and Fleiss write it
  pr <- .q(.icc_type_parse(c("ICC(2,3)", "ICC 2,3", "ICC(2;3)", "ICC(2,3) raters")))
  expect_identical(pr$out, rep("agreement_average", 4))
  expect_identical(pr$k, rep(3, 4))
})

test_that("jC-06: pool_arms() reads a size column stored as a factor or as text by its values", {
  d <- data.frame(study_id = "s1", pool_side = "exp", n_exp = factor(c("20", "25")),
                  mean_exp = c(12, 14), mean_sd_exp = c(3, 3.5), n_nexp = 30, mean_nexp = 9,
                  mean_sd_nexp = 3.2)
  # Cochrane Handbook, table 6.5.a, by hand
  m <- (20 * 12 + 25 * 14) / 45
  s <- sqrt((19 * 3^2 + 24 * 3.5^2 + (20 * 25 / 45) * (12 - 14)^2) / 44)
  p <- .q(pool_arms(d, "study_id", "pool_side", method = "pool"))
  expect_equal(p$n_exp, 45)
  expect_equal(p$mean_exp, m, tolerance = 1e-12)
  expect_equal(p$mean_sd_exp, s, tolerance = 1e-12)
  dt <- d; dt$n_exp <- c("20", "25")
  expect_equal(.q(pool_arms(dt, "study_id", "pool_side", method = "pool"))$mean_exp, m, tolerance = 1e-12)
  # a missing-value spelling is a missing size, every arm or nothing, and named
  dn <- d; dn$n_exp <- factor(c("20", "N/A"))
  r <- .warns(pool_arms(dn, "study_id", "pool_side", method = "pool"))
  expect_true(is.na(r$value$n_exp) && is.na(r$value$mean_exp))
  expect_true(any(grepl("set to NA: n_exp", r$w, fixed = TRUE)))
  # a cell that is no number stops, naming the column and the row
  dx <- d; dx$n_exp <- c("20", "NR")
  expect_error(pool_arms(dx, "study_id", "pool_side", method = "pool"),
               "numeric column 'n_exp' (row(s) 2)", fixed = TRUE)
})

test_that("jC-07: pool_arms() reads a person-time of 0 or less, a negative SD and an infinite count as missing, and names them", {
  base <- data.frame(study_id = "s1", pool_side = "exp", n_cases_exp = c(5, 7), time_exp = c(100, 80),
                     n_cases_nexp = c(6, 6), time_nexp = c(120, 120))
  # the two valid arms: (12 / 180) / (6 / 120) = 1.3333
  p <- .q(pool_arms(base, "study_id", "pool_side", method = "pool"))
  expect_equal(p$time_exp, 180)
  for (tt in c(-50, 0, Inf)) {
    b <- base; b$time_exp <- c(100, tt)
    r <- .warns(pool_arms(b, "study_id", "pool_side", method = "pool"))
    expect_true(is.na(r$value$time_exp), info = tt)
    expect_true(any(grepl(paste0("'time_exp' = ", format(tt), " (row 2)"), r$w, fixed = TRUE)), info = tt)
    s <- .q(summary(.q(convert_df(r$value, measure = "irr", verbose = FALSE))))
    expect_true(is.na(s$es_crude), info = tt)
  }
  # a negative SD is not squared into the composite
  sdn <- data.frame(study_id = "s1", pool_side = "exp", n_exp = c(20, 25), mean_exp = c(12, 14),
                    mean_sd_exp = c(-3, 3.5), n_nexp = 30, mean_nexp = 9, mean_sd_nexp = 3.2)
  r <- .warns(pool_arms(sdn, "study_id", "pool_side", method = "pool"))
  expect_true(is.na(r$value$mean_sd_exp))
  expect_true(any(grepl("'mean_sd_exp' = -3 (row 1)", r$w, fixed = TRUE)))
  # split: an infinite shared count is not divided, and the run goes on
  ps <- data.frame(study_id = "s1", pool_side = "exp", n_exp = c(20, 25), n_nexp = 40,
                   n_cases_exp = c(5, 7), n_cases_nexp = Inf, n_controls_exp = c(15, 18),
                   n_controls_nexp = 30)
  r <- .warns(pool_arms(ps, "study_id", "pool_side", method = "split"))
  expect_true(all(is.na(r$value$n_cases_nexp)))
  expect_true(any(grepl("'n_cases_nexp' = Inf (row 1)", r$w, fixed = TRUE)))
})

test_that("QJ21: verbose = FALSE silences only the two notes that lose nothing", {
  d <- data.frame(study_id = "s1", pool_side = "exp", n_exp = c(20, 25), mean_exp = c(12, 14),
                  mean_sd_exp = c(3, 3.5), n_nexp = 30, mean_nexp = c(9, 9.5), mean_sd_nexp = 3.2,
                  mean_ci_lo_exp = c(10, 12), mean_ci_up_exp = c(14, 16),
                  reverse_means = c(TRUE, FALSE))
  r <- .warns(pool_arms(d, "study_id", "pool_side", method = "pool", verbose = FALSE))
  expect_true(is.na(r$value$mean_exp))
  expect_true(any(grepl("do not give the comparison the same direction", r$w, fixed = TRUE)))
  expect_true(any(grepl("cannot be pooled and were set to NA", r$w, fixed = TRUE)))
  expect_true(any(grepl("Shared-side column 'mean_nexp' differs", r$w, fixed = TRUE)))
  # split: the statistics set to NA after the split are named whatever verbose
  ds <- data.frame(study_id = "s1", pool_side = "exp", n_exp = c(20, 25), n_nexp = 40,
                   student_t = c(2.1, 1.8))
  r <- .warns(pool_arms(ds, "study_id", "pool_side", method = "split", verbose = FALSE))
  expect_true(any(grepl("depend on the shared arm's original sample size", r$w, fixed = TRUE)))
  # the two notes that lose nothing: a study with one tagged row, the arms converted from a median
  one <- data.frame(study_id = "s1", pool_side = "exp", n_exp = 20, mean_exp = 12, mean_sd_exp = 3,
                    n_nexp = 30, mean_nexp = 9, mean_sd_nexp = 3.2)
  expect_length(.warns(pool_arms(one, "study_id", "pool_side", verbose = FALSE))$w, 0)
  qd <- data.frame(study_id = "s1", pool_side = "exp", n_exp = c(20, 25), med_exp = c(12, 14),
                   q1_exp = c(10, 12), q3_exp = c(15, 17), n_nexp = 30, mean_nexp = 9, mean_sd_nexp = 3.2)
  expect_length(.warns(pool_arms(qd, "study_id", "pool_side", verbose = FALSE))$w, 0)
  expect_gt(length(.warns(pool_arms(qd, "study_id", "pool_side", verbose = TRUE))$w), 0)
  # and the page says so
  txt <- .c5_text("R", "main_pool_arms.R")
  if (!is.null(txt)) {
    expect_match(txt, "are always given", fixed = TRUE)
    expect_false(grepl("the function warns about the columns it sets to `NA`", txt, fixed = TRUE))
  }
})

test_that("Q-F2-3: a possessive followed by '_' is dropped like one followed by a space", {
  expect_identical(.label_words("cronbach's_alpha")[[1]], c("cronbach", "alpha"))
  expect_identical(.normalise_alpha_type("Cronbach's_alpha", warn = FALSE),
                   .normalise_alpha_type("Cronbach's alpha", warn = FALSE))
  expect_identical(.normalise_sem_basis("McDonald's_omega", warn = FALSE),
                   .normalise_sem_basis("McDonald's omega", warn = FALSE))
  # a possessive before a letter or a digit is not one
  expect_identical(.label_words("it'sa")[[1]], c("it", "sa"))
})

test_that("jH-01: p_above_new and p_below_new follow the distribution of the prediction interval of the same row", {
  skip_if_not_installed("metafor")
  alphas <- c(0.78, 0.82, 0.85, 0.80, 0.88, 0.84, 0.79, 0.86, 0.83, 0.81, 0.87, 0.77, 0.90, 0.84, 0.82)
  ns <- c(120, 300, 210, 150, 400, 260, 180, 330, 140, 220, 280, 160, 350, 240, 190)
  es <- es_from_cronbach_alpha(alphas, ns, 10)
  dat <- data.frame(yi = es$alpha, vi = es$alpha_se^2, study = c(1:12, 1, 2, 3), sample = 1:15)
  fmv <- metafor::rma.mv(yi, vi, random = ~ 1 | study / sample, data = dat)
  # by definition, a new population lies above the lower bound of the 95% interval with
  # probability 0.975 under the distribution of that interval
  lo <- reliability_backtransform(fmv)$reliability_pi_lo
  expect_equal(reliability_heterogeneity(fmv, threshold = lo)$p_above_new, 0.975, tolerance = 1e-8)
  # robust() gives its own degrees of freedom (metafor's own estimator: the clubSandwich one would be an
  # undeclared dependency of the tests)
  frob <- .q(metafor::robust(fmv, cluster = study))
  lo <- reliability_backtransform(frob)$reliability_pi_lo
  expect_equal(reliability_heterogeneity(frob, threshold = lo)$p_above_new, 0.975, tolerance = 1e-8)
  # the SEM pool: the SDC lies below the upper bound of its 95% interval with probability 0.975
  s <- es_from_sem(sem = c(1.6, 2.1, 1.4, 1.9, 2.4, 1.7, 2.0, 1.5, 2.2, 1.8, 1.9, 2.3, 1.6, 2.0, 1.7),
                   n_sample = ns)
  smv <- metafor::rma.mv(s$sem, s$sem_se^2, random = ~ 1 | study / sample, data = dat)
  up <- sem_backtransform(smv)$sdc_pi_up
  expect_equal(sdc_mic_probability(smv, mic = up)$p_below_new, 0.975, tolerance = 1e-8)
})

test_that("jH-02: the pages give the degrees of freedom of the prediction interval of an rma.mv fit", {
  txt <- .c5_text("R", "psychometric_utils.R")
  skip_if(is.null(txt))
  expect_match(txt, "minus 1 per variance component", fixed = TRUE)
  expect_match(txt, "with k - 2 degrees of freedom for an `rma` fit of k studies", fixed = TRUE)
  expect_false(grepl("uses a t distribution with k - 2 degrees of freedom (Higgins", txt, fixed = TRUE))
  sem <- .c5_text("R", "es_from_SEM.R")
  expect_false(grepl("t on k - 2 degrees of freedom under `pi_type = \"riley\"`", sem, fixed = TRUE))
  expect_match(sem, "distribution of the prediction interval returned on the same row", fixed = TRUE)
})

test_that("jH-03: a size given as text or as a factor stops the reliability routes, naming the argument", {
  expect_error(es_from_cronbach_alpha(c(0.80, 0.90), c(100, 200), "10"), "'n_items' argument must be numeric")
  expect_error(es_from_cronbach_alpha(c(0.80, 0.90), c("100", "200"), 10), "'n_sample' argument must be numeric")
  expect_error(es_from_omega(omega = c(0.80, 0.90), n_sample = c(100, 200), n_items = "10",
                             omega_se_source = "closed_form"), "'n_items' argument must be numeric")
  expect_error(es_from_icc(0.8, n_sample = "50", n_measurements = 2), "'n_sample' argument must be numeric")
  expect_error(es_from_icc(0.8, n_sample = 50, n_measurements = factor("3")), "'n_measurements' argument must be numeric")
  expect_error(es_from_sem(2.1, n_sample = "120"), "'n_sample' argument must be numeric")
  expect_error(es_from_sdc(5.7, sdc_level = 95, n_sample = 400, n_items = "12"), "'n_items' argument must be numeric")
  expect_error(es_from_sd_diff(3, n_sample = factor("60")), "'n_sample' argument must be numeric")
  expect_error(es_from_sd_reliability(5.4, 0.87, n_sample = 300, k = factor("10"), reliability_type = "alpha"),
               "'k' argument must be numeric")
  expect_error(compute_sem(sd = 10, icc = 0.85, n_sample = "100"), "'n_sample' argument must be numeric")
  expect_error(es_disattenuate(0.3, reliability_x = 0.8, reliability_y = 0.9, n_sample = "100"),
               "'n_sample' argument must be numeric")
  # the numbers themselves: Bonett's closed form sqrt(2k / ((k - 1)(n - 2))), by hand
  a <- es_from_cronbach_alpha(c(0.80, 0.90, 0.85), c(100, 200, 300), 10)
  expect_equal(a$alpha_se, sqrt(2 * 10 / (9 * (c(100, 200, 300) - 2))), tolerance = 1e-12)
})

test_that("jH-04 and jH-07 (QJ10): omega_estimator reads the higher-order and correlated-factor models", {
  est <- function(x) .q(es_from_omega(omega = 0.8, omega_se = 0.02, omega_type = "hierarchical",
                                      omega_estimator = x)$omega_estimator)
  expect_identical(est("HO-CF"), "cfa_higher_order")
  expect_identical(est("higher-order"), "cfa_higher_order")
  expect_identical(est("HO-PF"), "efa_schmid_leiman")
  expect_identical(est("correlated factors"), "cfa_correlated")
  expect_identical(est("cfa_correlated"), "cfa_correlated")
  expect_identical(est("cfa_higher_order"), "cfa_higher_order")
  # 'CFA' alone does not say which model: unread, so 'unspecified' with a warning
  expect_warning(o <- es_from_omega(omega = 0.8, omega_se = 0.02, omega_estimator = "CFA"),
                 "Unrecognised omega_estimator")
  expect_identical(o$omega_estimator, "unspecified")
  # no number moves: omega 0.85, n 300, k 47 on the Bonett scale, by hand
  o2 <- es_from_omega(omega = 0.85, n_sample = 300, n_items = 47, omega_estimator = "correlated factors",
                      omega_se_source = "closed_form")
  expect_equal(o2$omega, log(1 - 0.85), tolerance = 1e-12)
  expect_equal(o2$omega_se, sqrt(2 * 47 / (46 * 298)), tolerance = 1e-12)
})

test_that("jH-06 (QJ9): alpha_type and omega_matrix read the plurals of the extraction sheet", {
  expect_identical(.normalise_alpha_type(c("covariances", "raw (covariances)", "correlations",
                                           "standardized (correlations)"), warn = FALSE),
                   c("covariance", "covariance", "correlation", "correlation"))
  expect_identical(.normalise_omega_matrix(c("covariances", "correlations", "raw (covariances)"), warn = FALSE),
                   rep("pearson", 3))
})

test_that("jG-01, jG-02, jG-03, jG-05: the psychometric pages say what the code does at its edges", {
  pu <- .c5_text("R", "psychometric_utils.R")
  skip_if(is.null(pu))
  # jG-01 ?compute_sem
  expect_false(grepl("can be given here or as", pu, fixed = TRUE))
  expect_match(pu, "give an alpha or an omega as `reliability`", fixed = TRUE)
  expect_match(pu, "does not depend on k, except for an average-measures ICC", fixed = TRUE)
  # jG-03 (c) and jG-05 ?reliability_caliper
  expect_match(pu, "values in the two windows together are flagged", fixed = TRUE)
  expect_match(pu, "Anything when a flanking window is empty", fixed = TRUE)
  expect_match(pu, "It extends the caliper test of Gerber and Malhotra (2008)", fixed = TRUE)
  expect_match(pu, "not with one half", fixed = TRUE)
  sem <- .c5_text("R", "es_from_SEM.R")
  # jG-02: the reference leads to a section that exists on every page carrying the text
  expect_false(grepl("(n - 1)(k - 1)} (see Details)", sem, fixed = TRUE))
  expect_match(sem, "see the section Degrees of freedom of [es_from_sem()]", fixed = TRUE)
  # jG-03 (d) and (f)
  expect_false(grepl("Anything else, or a blank, is", sem, fixed = TRUE))
  expect_match(sem, "`sdc_ci_up` and `level`", fixed = TRUE)
  # the labels the page names are read as it says
  expect_identical(.normalise_sem_basis(c("ICC", "retest", "Cronbach alpha"), warn = FALSE),
                   c("test_retest", "test_retest", "internal_consistency"))
  # jG-03 (a) ?es_from_omega, (b) ?es_from_icc
  expect_match(.c5_text("R", "es_from_OMEGA.R"), "with a reported standard error or interval", fixed = TRUE)
  expect_match(.c5_text("R", "es_from_ICC.R"), "slightly lower when `n_sample` is given, and -1 without it",
               fixed = TRUE)
  # and the code does what (a) and (b) say: an omega of 1 with a reported interval is weighted on
  # the raw scale (SE (1 - 0.95) / (2 x 1.96)), an agreement ICC of -0.8 at k = 3 without n is kept
  o <- es_from_omega(1, omega_ci_lo = 0.95, omega_ci_up = 1, omega_to_es = "raw")
  expect_equal(o$omega_se, 0.05 / (2 * qnorm(0.975)), tolerance = 1e-12)
  expect_false(is.na(es_from_icc(-0.8, n_measurements = 3, icc_se = 0.10)$icc))
})

test_that("jG-03 (e) and jG-04: the Psychometrics vignette", {
  vig <- .c5_text("vignettes", "Psychometrics.Rmd")
  skip_if(is.null(vig))
  expect_match(vig, "An omega with neither an SE nor a CI is not pooled. `summary()` shows its row with `es` and `se` at `NA`",
               fixed = TRUE)
  expect_match(vig, "df.psychom has one ICC per study, so on these rows the call returns them unchanged",
               fixed = TRUE)
  expect_match(vig, "`cfa_correlated`", fixed = TRUE)
})
