# Audit of the diff 0e78fae..0222fd2 (2026-11-15), corrector C4: Tier 2, summary(), the guidance.
# One block per finding, named by its id; expected values computed by hand (formula, the inputs of a
# native column, the record the route wrote). Every block fails on tree_0222fd2.
skip_on_cran()

.c4_run <- function(d, m, ..., flag_options = NULL) {
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = m, verbose = FALSE, ...)))
  s <- suppressWarnings(suppressMessages(summary(res, flags = TRUE, guidance = TRUE,
                                                 flag_options = flag_options)))
  list(res = res, s = s)
}
.c4_g <- function(d, m, ..., col = "es_guidance_crude") as.character(.c4_run(d, m, ...)$s[[col]])
# the roxygen of the package loaded (its source, under load_all), else of the source tree
.c4_src <- function(file) {
  p <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", file)
  if (!file.exists(p)) p <- testthat::test_path("..", "..", "R", file)
  skip_if_not(file.exists(p), "the R sources are not available")
  paste(readLines(p, warn = FALSE), collapse = "\n")
}

test_that("jA-01: the guidance of a user value asks for what its conversion needs, read on the record", {
  # an odds ratio with its SE under nnt needs the risk of the non-exposed group, not a sample size
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "or", user_es_crude = 2,
                  user_se_crude = 0.3)
  g <- .c4_g(d, "nnt")
  expect_match(g, "add 'baseline_risk'", fixed = TRUE)
  expect_false(grepl("n_sample", g, fixed = TRUE))
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
  # followed, it gives the NNT: treated risk OR p0 / (1 - p0 + OR p0) = 0.6 / 1.3, |NNT| = 1 / |p0 - pt|
  pt <- 2 * 0.3 / (1 - 0.3 + 2 * 0.3)
  s <- .c4_run(transform(d, baseline_risk = 0.3), "nnt")$s
  expect_equal(abs(s$es_crude), 1 / abs(0.3 - pt), tolerance = 1e-6)
  # a mean difference under d needs both group sizes; beside n_sample one of them gives the other (lot 1 of
  # 2.0.2, aG-03; re-pinned from "add n_exp + n_nexp")
  d_md <- data.frame(study_id = "a", user_es_original_measure_crude = "md", user_es_crude = 2,
                     user_se_crude = 0.8, n_sample = 100)
  g_md <- .c4_g(d_md, "d")
  expect_match(g_md, "add 'n_exp'", fixed = TRUE)
  expect_false(grepl("'n_exp' + 'n_nexp'", g_md, fixed = TRUE))
  expect_false(grepl("cannot be converted", g_md, fixed = TRUE))
  # followed (two groups of 50): d = md / SD with SD = SE / sqrt(1/50 + 1/50)
  s_md <- .c4_run(transform(d_md, n_exp = 50, n_nexp = 50), "d")$s
  expect_equal(s_md$es_crude, 2 / (0.8 / sqrt(1 / 50 + 1 / 50)), tolerance = 1e-6)
  # an odds ratio under rr needs the margins of its table
  g_rr <- .c4_g(d, "rr")
  expect_match(g_rr, "add 'n_cases' + 'n_controls'", fixed = TRUE)
  expect_false(grepl("n_sample", g_rr, fixed = TRUE))
})

test_that("jA-02: a risk difference reaches or and rr with the baseline risk, and the guidance says so", {
  expect_true(metaConvert:::.user_type_reaches("rd", "logor"))
  expect_true(metaConvert:::.user_type_reaches("rd", "logrr"))
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "rd", user_es_crude = 0.15,
                  user_se_crude = 0.05, n_exp = 50, n_nexp = 50)
  g <- .c4_g(d, "or")
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
  expect_match(g, "add 'baseline_risk'", fixed = TRUE)
  # with it: exposed risk 0.30 - 0.15, OR = (0.15 / 0.85) / (0.30 / 0.70)
  s <- .c4_run(transform(d, baseline_risk = 0.30), "or")$s
  expect_equal(s$es_crude, (0.15 / 0.85) / (0.30 / 0.70), tolerance = 1e-5)
})

test_that("jA-03: the type a user value is entered as is not read as a column the checks cleared", {
  for (tp in c("rd", "prop")) {
    d <- data.frame(study_id = "a", user_es_crude = 1.5, user_se_crude = 0.1,
                    user_es_original_measure_crude = tp)
    g <- .c4_g(d, tp)
    expect_false(grepl(paste0("entered in '", tp, "'"), g, fixed = TRUE), info = g)
    expect_match(g, "The value entered in 'user_es_crude' was set to missing by the input checks", fixed = TRUE)
  }
})

test_that("jA-05: the guidance reads the lower bound of the row's ICC, -1/(k - 1) for a consistency ICC", {
  d <- data.frame(study_id = c("a", "b"), user_es_crude = -0.6, user_se_crude = 0.1,
                  user_es_original_measure_crude = c("icc", NA), n_measurements = 3, n_sample = 30,
                  icc_type = "consistency")
  g <- .c4_g(d, "icc", icc_to_es = "raw", correct_inputs = FALSE)
  floor_k3 <- -1 / (3 - 1)
  for (x in g) {
    expect_match(x, paste0("outside the range of an ICC ([", floor_k3, ", 1])"), fixed = TRUE)
    expect_false(grepl("cannot be converted", x, fixed = TRUE))
    expect_false(grepl("No partial input data found", x, fixed = TRUE))
  }
})

test_that("jA-06: the guidance prints the degrees of freedom the route read", {
  d <- data.frame(study_id = c("a", "b"), user_es_adj = c(0.5, 0.3), user_es_original_measure_adj = c("g", "r"),
                  n_exp = c(2, NA), n_nexp = c(2, NA), n_sample = c(NA, 5), cov_outcome_r = 0.4,
                  n_cov_ancova = c(1, 2))
  g_g <- .c4_g(d, "g", col = "es_guidance_adjusted")[1]
  # 2 + 2 - 2 - 1 = 1 degree of freedom for Hedges' correction of an adjusted g
  expect_false(grepl("leave 2 degrees", g_g, fixed = TRUE))
  expect_match(g_g, paste0("n_exp + n_nexp - 2 - n_cov_ancova = ", 2 + 2 - 2 - 1), fixed = TRUE)
  g_r <- .c4_g(d, "r", col = "es_guidance_adjusted")[2]
  # the variance of a partial correlation reads n_sample - 3 - q: 5 - 3 - 2 = 0
  expect_match(g_r, paste0("n_sample - 3 - n_cov_ancova = ", 5 - 3 - 2), fixed = TRUE)
  expect_false(grepl("n_exp + n_nexp - 2 - n_cov_ancova", g_r, fixed = TRUE))
})

test_that("jI-02: a ratio whose 2x2 table is refused gets the cause and the remedies, not other routes", {
  # Nagaraj 2006 (an OR converted from an SMD, no table of 19 / 20 gives it back)
  d <- data.frame(study_id = "a", or = 3.14, or_ci_lo = 0.05, or_ci_up = 182.36, n_exp = 19, n_nexp = 20)
  g <- .c4_g(d, "rr", or_to_rr = "metaumbrella_exp")
  expect_false(grepl("add 'logor_se'", g, fixed = TRUE))
  expect_false(grepl("or_pval", g, fixed = TRUE))
  expect_match(g, "gives no risk ratio", fixed = TRUE)
  expect_match(g, "'baseline_risk'", fixed = TRUE)
  expect_match(g, "'transpose'", fixed = TRUE)
  # the remedies: Grant's formula RR = OR / (1 - p0 + p0 OR) at p0 = 0.1, and the transposition
  s_g <- .c4_run(transform(d, baseline_risk = 0.1), "rr", or_to_rr = "grant")$s
  expect_equal(s_g$es_crude, 3.14 / (1 - 0.1 + 0.1 * 3.14), tolerance = 1e-4)
  s_t <- .c4_run(d, "rr", or_to_rr = "transpose")$s
  expect_equal(s_t$es_crude, 3.14, tolerance = 1e-6)
  # the same odds ratio entered as a user value: not "cannot be converted"
  d_u <- data.frame(study_id = "a", user_es_crude = 3.14, user_ci_lo_crude = 0.05, user_ci_up_crude = 182.36,
                    user_es_original_measure_crude = "or", n_exp = 19, n_nexp = 20)
  g_u <- .c4_g(d_u, "rr", or_to_rr = "metaumbrella_exp")
  expect_false(grepl("cannot be converted", g_u, fixed = TRUE))
  expect_match(g_u, "gives no risk ratio", fixed = TRUE)
})

test_that("jB-03: B5 reads an NNT computed from an entered risk difference at the rounding of that rd", {
  b5 <- function(rd, br) {
    d <- data.frame(study_id = "s", user_es_crude = rd, user_se_crude = 0.05,
                    user_es_original_measure_crude = "rd", baseline_risk = br, n_exp = 100, n_nexp = 100)
    grepl("Minimum possible NNT", .c4_run(d, "nnt")$s$flags_crude, fixed = TRUE)
  }
  # impossible within the rounding of both printed values: rd >= 0.245 > risk <= 0.225 (or 0.185)
  expect_true(0.25 - 0.005 > 0.22 + 0.005)
  expect_true(b5(0.25, 0.22)); expect_true(b5(0.25, 0.23)); expect_true(b5(0.20, 0.18))
  expect_true(b5(0.24, 0.22))
  # possible within the rounding: rd 0.25 beside a risk of 0.25
  expect_false(b5(0.25, 0.25))
  # an NNT entered as an integer keeps the pad of an integer (kM-09): 4 beside 0.24 (floor 4.17)
  d <- data.frame(study_id = "s", user_es_crude = 4, user_se_crude = 1, user_es_original_measure_crude = "nnt",
                  baseline_risk = 0.24, n_exp = 100, n_nexp = 100)
  expect_false(grepl("Minimum possible NNT", .c4_run(d, "nnt")$s$flags_crude, fixed = TRUE))
})

test_that("jB-08 (QJ13): under four solved tables, every ratio of a crude or unsplit pool is read on sqrt(N)", {
  # eight tables of 100 / 100, each SE the Woolf (Katz) SE of its table times 1.02 to 1.12, row 8's / 3
  cases <- c(40, 45, 38, 50, 42, 47, 36, 44); ctrl <- c(30, 33, 28, 38, 31, 35, 27, 32)
  fac <- c(1.05, 1.08, 1.02, 1.10, 1.06, 1.12, 1.04, 1 / 3)
  for (tp in c("or", "rr")) {
    es <- if (tp == "or") (cases / (100 - cases)) / (ctrl / (100 - ctrl)) else cases / ctrl
    se <- if (tp == "or") sqrt(1 / cases + 1 / (100 - cases) + 1 / ctrl + 1 / (100 - ctrl)) * fac else
      sqrt(1 / cases - 1 / 100 + 1 / ctrl - 1 / 100) * fac
    # by hand, on the sqrt(N) scale: row 8 beyond 3 IQRs of the median and 3 times below it
    norm <- se * sqrt(200) / (if (tp == "or") 4 else 2)
    expect_gt(abs(norm[8] - median(norm)) / IQR(norm), 3)
    expect_gt(median(norm) / norm[8], 3)
    for (k in 1:3) {
      d <- data.frame(study_id = paste0("s", 1:8), n_exp = 100, n_nexp = 100, n_cases = NA_real_,
                      n_controls = NA_real_, user_es_crude = round(es, 3),
                      user_ci_lo_crude = round(exp(log(es) - 1.96 * se), 3),
                      user_ci_up_crude = round(exp(log(es) + 1.96 * se), 3),
                      user_es_original_measure_crude = tp)
      d$n_cases[1:k] <- (cases + ctrl)[1:k]; d$n_controls[1:k] <- (200 - cases - ctrl)[1:k]
      s <- .c4_run(d, tp)$s
      expect_match(s$flags_crude[8], "SE outlier", fixed = TRUE)
      s2 <- .c4_run(d, tp, split_adjusted = FALSE)$s
      expect_match(s2$flags[8], "SE outlier", fixed = TRUE)
    }
  }
})

test_that("jD-01, jD-02, jD-07 (QJ16): ?summary.metaConvert gives the scale of se and of the overlap", {
  src <- .c4_src("functions_summary.R")
  expect_match(src, "it is the standard error of the log ratio, so pool the logarithm of `es` with it", fixed = TRUE)
  expect_false(grepl("Percentage of overlap", src, fixed = TRUE))
  expect_match(src, "Overlap of their 95% CIs, as a proportion between 0 and 1", fixed = TRUE)
  expect_match(src, "Smallest overlap of their confidence intervals, between 0 and 1", fixed = TRUE)
  expect_match(src, "convert them with `as.numeric()` before a", fixed = TRUE)
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the two sentences
  # now sit in a subsection and span roxygen lines, so they are read on the joined text
  flat <- gsub("\\s+", " ", gsub("\n#'\\s?", " ", src))
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zA-42): the sentence names
  # the thresholds it speaks of; re-pinned by the round of the audit of 2.0.3 (sE-01): overlap_min_diff_smd
  # is not a fallback for the other measures, so the sentence names the two thresholds that are
  expect_false(grepl("The thresholds ending in `_smd` also apply", flat, fixed = TRUE))
  expect_match(flat, "`dispersion_max_smd` and `diff_max_smd` also apply to the measures other than the SMDs, r and the log ratios. The measures that no `overlap_min_diff` option covers have no smallest difference.",
               fixed = TRUE)
  expect_match(flat, "Two intervals that do not overlap at all are reported without these two conditions",
               fixed = TRUE)
  # what the pages say: se of the log OR (Woolf, 30/70 against 15/85), the overlap a proportion
  d <- data.frame(study_id = "a", n_cases_exp = 30, n_controls_exp = 70, n_cases_nexp = 15, n_controls_nexp = 85)
  s <- .c4_run(d, "or")$s
  expect_equal(s$se_crude, sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85), tolerance = 1e-6)
  d2 <- data.frame(study_id = "a", mean_exp = 10, mean_nexp = 8, mean_sd_exp = 4, mean_sd_nexp = 4,
                   n_exp = 30, n_nexp = 30, student_t = 1.5)
  s2 <- .c4_run(d2, "g")$s
  num <- function(x) as.numeric(as.character(x))
  lo <- max(num(s2$min_es_ci_lo_crude), num(s2$max_es_ci_lo_crude))
  up <- min(num(s2$min_es_ci_up_crude), num(s2$max_es_ci_up_crude))
  un <- max(num(s2$min_es_ci_up_crude), num(s2$max_es_ci_up_crude)) -
    min(num(s2$min_es_ci_lo_crude), num(s2$max_es_ci_lo_crude))
  expect_equal(num(s2$overlap_min_max_crude), max(0, up - lo) / un, tolerance = 0.01)
  expect_lte(num(s2$overlap_min_max_crude), 1)
})

test_that("Q-F4b-2 (I-1): 'cannot be converted' only when the type cannot give the measure", {
  one <- function(tp, m, v = 0.3, se = 0.1, ...) {
    d <- data.frame(study_id = "a", user_es_crude = v, user_se_crude = se, user_es_original_measure_crude = tp, ...)
    .c4_g(d, m)
  }
  # a type the table does not take to the measure
  expect_match(one("rd", "d", 0.15, 0.05, n_exp = 40, n_nexp = 40), "cannot be converted to 'd'", fixed = TRUE)
  # a measure of its own, used only under its measure
  g_p <- one("prop", "r", n_sample = 50)
  expect_false(grepl("cannot be converted", g_p, fixed = TRUE))
  expect_match(g_p, "used only under measure = 'prop'", fixed = TRUE)
  # an adjusted value under a measure without an adjusted scope, and any value under sem
  d_dw <- data.frame(study_id = "a", user_es_adj = 0.5, user_se_adj = 0.2, user_es_original_measure_adj = "d",
                     n_exp = 20)
  expect_match(.c4_g(d_dw, "dw", col = "es_guidance_adjusted"),
               "the adjusted user columns are not read", fixed = TRUE)
  d_sem <- data.frame(study_id = "a", user_es_crude = 3, user_se_crude = 0.3, n_sample = 50)
  expect_match(.c4_g(d_sem, "sem"), "no user column is read", fixed = TRUE)
  # a value with no type refused by the analysis scale, as the typed one
  d_a <- data.frame(study_id = "a", user_es_crude = 0.85, user_se_crude = 0.02, n_sample = 50, n_items = 10)
  expect_match(.c4_g(d_a, "alpha"), "is not used: measure = 'alpha' is analysed on the 'bonett' scale",
               fixed = TRUE)
})

test_that("C3 handoff: the 2x2 triples are read as cleared columns, the overall one beside an entered n_sample too (H-C3-2)", {
  d <- data.frame(study_id = "a", n_cases_exp = 0, n_controls_exp = 0, n_cases_nexp = 8, n_controls_nexp = 22,
                  n_exp = 30, or = 2, logor_se = 0.3)
  r <- .c4_run(d, "g")$s
  expect_true(is.na(r$es_crude))
  expect_match(r$es_guidance_crude, "Entered, but set to missing by the input checks (see the flags): 'n_exp'",
               fixed = TRUE)
  # a group size the checks cleared on a row with no input of the adjusted scope says nothing there
  expect_false(grepl("set to missing", r$es_guidance_adjusted, fixed = TRUE))
  # the form "!= n_sample" is written only beside an n_sample the user entered (a derived total gives
  # "!= n_exp + n_nexp", which clears the two margins only), so its three columns are read (H-C3-2)
  cc <- metaConvert:::.guidance_cleared_cols(c(
    "[INVALID] 2x2 inconsistency: n_cases_exp + n_controls_exp != n_exp (sum=0, total=30), all three set to missing",
    "[INVALID] 2x2 inconsistency: n_cases + n_controls != n_sample (sum=90, total=100), all three set to missing",
    "[INVALID] Out-of-range risk difference: 'user_es_crude' = 1.5 entered as 'rd' (valid: [-1, 1]), set to missing",
    "[INVALID] 2x2 inconsistency: n_cases + n_controls != n_exp + n_nexp (sum=80, total=100), n_cases and n_controls set to missing and the two groups kept"))
  expect_identical(cc, list(c("n_cases_exp", "n_controls_exp", "n_exp"), c("n_cases", "n_controls", "n_sample"),
                            "user_es_crude", c("n_cases", "n_controls")))
})

test_that("C3 handoff: an ANCOVA model without residual df is said by the guidance of the adjusted scope", {
  d <- data.frame(study_id = "a", cohen_d_adj = 0.5, n_sample = 6, n_cov_ancova = 4, cov_outcome_r = 0.5)
  g <- .c4_g(d, "d", col = "es_guidance_adjusted")
  expect_false(grepl("No partial input data found", g, fixed = TRUE))
  # n_sample - 2 = 4 against four covariates
  expect_match(g, paste0("'n_cov_ancova' = 4 with n_sample - 2 = ", 6 - 2), fixed = TRUE)
  expect_match(g, "leaves no residual degrees of freedom", fixed = TRUE)
})
