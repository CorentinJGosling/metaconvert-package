## A CI bound entered through the user columns outside the range of the measure entered
## (audit of 47 published meta-analyses, 2026-10-09): [0, 1] for a proportion, [-1, 1]
## for r, rp and rd, at most 1 for alpha, omega and the ICC. [UNUSUAL], data kept: the
## estimate is valid, and the interval is usually an untransformed Wald one whose SE is
## the one the pipeline would compute (Sabeq 2022: 0.0783 from the interval, 0.0781 from
## the counts). Where the row keeps its measure, the output-interval checks already name
## the bound (B1b's [INFO] for a correlation, pinned in test-r-ci-out-of-bounds.R, and the
## [UNUSUAL] RD and raw-scale reliability checks): their message stays as it was and the
## input check is not repeated in the flags. It is the one message wherever nothing else
## sees the bound: a proportion, a measure converted to another, the Bonett scale.

.ur_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.ur_issues <- function(d, measure, ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...))),
       "input_validation")
}
.ur_msg <- "Reported CI bound outside the valid range"

test_that("a proportion's Wald bound above 1 is named, the row kept as it was", {
  d <- data.frame(study_id = c("Sabeq 2022 a", "Sabeq 2022 b"), user_es_crude = c(0.882, 0.200),
                  user_ci_lo_crude = c(0.729, 0.067), user_ci_up_crude = c(1.036, 0.333),
                  n_sample = c(17, 15), n_cases = c(15, 3), user_es_original_measure_crude = "prop")
  s <- .ur_summary(d, "prop")
  expect_identical(s$flags_crude[1], paste0(
    "[UNUSUAL] Reported CI bound outside the valid range of a proportion: 'user_ci_up_crude' = ",
    "1.036 (valid: [0, 1]) - likely an untransformed (Wald) interval or a transcription error, ",
    "and an SE derived from this interval may be biased"))
  expect_false(grepl(.ur_msg, s$flags_crude[2]))
  # estimate, SE and interval as before: the SE of the interval's width
  expect_equal(s$es_crude, c(0.882, 0.200))
  expect_equal(s$se_crude[1], (1.036 - 0.729) / (2 * stats::qnorm(.975)), tolerance = 1e-12)
  expect_equal(c(s$es_ci_lo_crude[1], s$es_ci_up_crude[1]), c(0.729, 1.036))
})

test_that("r, rp and rd: named on the input, said once in the flags", {
  r <- data.frame(study_id = c("r out", "r ok"), user_es_crude = 0.40,
                  user_ci_lo_crude = c(-0.10, 0.10), user_ci_up_crude = c(1.02, 0.63),
                  n_sample = 30, user_es_original_measure_crude = "r")
  iv <- .ur_issues(r, "r")
  expect_identical(iv[1], paste0(
    "[UNUSUAL] Reported CI bound outside the valid range of a correlation: 'user_ci_up_crude' = ",
    "1.02 (valid: [-1, 1]) - likely an untransformed (Wald) interval or a transcription error, ",
    "and an SE derived from this interval may be biased"))
  expect_identical(iv[2], "")
  # kept as r: the correlation interval note names the bound, as it did, and alone
  f <- .ur_summary(r, "r")$flags_crude
  expect_match(f[1], "[INFO] Correlation CI upper bound exceeds 1 (1.02)", fixed = TRUE)
  expect_false(grepl(.ur_msg, f[1]))
  expect_false(grepl(.ur_msg, f[2]))
  # converted to z or to d, nothing else sees it
  expect_match(.ur_summary(r, "z")$flags_crude[1], "valid range of a correlation", fixed = TRUE)
  expect_match(.ur_summary(r, "d")$flags_crude[1], "valid range of a correlation", fixed = TRUE)

  rd <- data.frame(study_id = c("rd out", "rd ok", "both out"), user_es_crude = c(-0.20, -0.20, 0),
                   user_ci_lo_crude = c(-1.10, -0.35, -1.2), user_ci_up_crude = c(0.30, -0.05, 1.2),
                   n_exp = 40, n_nexp = 40, user_es_original_measure_crude = "rd")
  iv <- .ur_issues(rd, "rd")
  expect_match(iv[1], "valid range of a risk difference: 'user_ci_lo_crude' = -1.1 (valid: [-1, 1])",
               fixed = TRUE)
  expect_false(grepl(.ur_msg, iv[2]))
  expect_match(iv[3], "'user_ci_lo_crude' = -1.2, 'user_ci_up_crude' = 1.2 (valid: [-1, 1])",
               fixed = TRUE)
  f <- .ur_summary(rd, "rd")$flags_crude
  expect_match(f[1], "[UNUSUAL] RD CI bound outside [-1, 1]: CI lower = -1.1", fixed = TRUE)
  expect_false(grepl(.ur_msg, f[1]))
  # analysed as an NNT, the RD interval is not checked downstream
  expect_match(.ur_summary(rd, "nnt")$flags_crude[1], "valid range of a risk difference",
               fixed = TRUE)

  rp <- data.frame(study_id = "rp out", user_es_crude = 0.5, user_ci_lo_crude = 0.1,
                   user_ci_up_crude = 1.1, n_sample = 40, user_es_original_measure_crude = "rp")
  expect_match(.ur_issues(rp, "rp"), "valid range of a partial correlation", fixed = TRUE)
})

test_that("alpha, omega and the ICC are bounded above only", {
  a <- data.frame(study_id = c("alpha out", "alpha low"), user_es_crude = c(0.90, 0.10),
                  user_ci_lo_crude = c(0.80, -0.60), user_ci_up_crude = c(1.05, 0.50),
                  n_sample = 50, user_es_original_measure_crude = "alpha")
  iv <- .ur_issues(a, "alpha")
  # re-pinned 2026-11-02 (audit FX4a, E-03): no apostrophe before the quoted column, which
  # routes the message
  expect_match(iv[1], "valid range of an alpha coefficient: 'user_ci_up_crude' = 1.05 (valid: <= 1)",
               fixed = TRUE)
  # a negative lower bound is not out of range for alpha
  expect_false(grepl(.ur_msg, iv[2]))
  # on the Bonett scale (the default) nothing downstream reads the bound
  expect_match(.ur_summary(a, "alpha")$flags_crude[1], .ur_msg, fixed = TRUE)
  # on the raw scale the raw-scale interval check names it, alone
  f_raw <- .ur_summary(a, "alpha", alpha_to_es = "raw")$flags_crude[1]
  expect_match(f_raw, "Raw-scale alpha CI upper bound exceeds 1 (1.05)", fixed = TRUE)
  expect_false(grepl(.ur_msg, f_raw))
  # re-pinned 2026-11-07 (audit of the diff 8b318e1..079b3b0, mD-02): omega is bounded below
  # by 0, as V11 bounds the native omega and its interval, so its range is [0, 1]
  for (m in c("omega", "icc")) {
    d <- data.frame(study_id = "out", user_es_crude = 0.9, user_ci_lo_crude = 0.8,
                    user_ci_up_crude = 1.05, n_sample = 50, user_es_original_measure_crude = m)
    expect_match(.ur_issues(d, m), if (m == "omega") "(valid: [0, 1])" else "(valid: <= 1)",
                 fixed = TRUE, info = m)
  }
})

test_that("an adjusted bound routes to the adjusted flags, and valid rows are unchanged", {
  d <- data.frame(study_id = c("adj out", "adj ok"), user_es_adj = -0.2,
                  user_ci_lo_adj = c(-1.1, -0.35), user_ci_up_adj = c(0.3, -0.05),
                  n_exp = 40, n_nexp = 40, user_es_original_measure_adj = "rd")
  iv <- .ur_issues(d, "rd")
  expect_match(iv[1], "'user_ci_lo_adj' = -1.1 (valid: [-1, 1])", fixed = TRUE)
  expect_false(grepl(.ur_msg, iv[2]))
  expect_true(metaConvert:::.v_flag_matches_scope(iv[1], "_adjusted"))
  expect_false(metaConvert:::.v_flag_matches_scope(iv[1], "_crude"))
  # an unbounded measure is never read: an SMD interval may lie anywhere
  g <- data.frame(study_id = "g", user_es_crude = 1.5, user_ci_lo_crude = 0.2,
                  user_ci_up_crude = 2.8, n_exp = 20, n_nexp = 20, user_es_original_measure_crude = "g")
  expect_identical(.ur_issues(g, "g"), "")
  # the package's own correlation interval keeps its note, with no input-range message
  pkg <- data.frame(study_id = "means", mean_exp = 12, mean_sd_exp = 4, mean_nexp = 2,
                    mean_sd_nexp = 4, n_exp = 20, n_nexp = 20)
  f <- .ur_summary(pkg, "r")$flags_crude
  expect_match(f, "escapes the parameter space", fixed = TRUE)
  expect_false(grepl(.ur_msg, f))
})
