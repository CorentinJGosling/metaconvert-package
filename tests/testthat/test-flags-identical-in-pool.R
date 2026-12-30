## Identical results inside one pool (metaDETECT bench, 2026-11-03, point 2). A block of
## means and SDs shared by two studies of one pool (flag_group, the whole dataset without
## it) is [UNUSUAL], and [INFO] between two pools, where one trial can be entered under two
## labels. An entered effect size and CI shared by two studies of one pool is [UNUSUAL]
## when chance would give such a pair in fewer than 1 pool of its size in 100 (it was "3 decimals or
## more" before the calibration of 2026-12-30: .chance_matches()), except for
## the count-based measures (prop, or, rr, rd, nnt), whose interval follows from the counts.
## The rows are the bench's: Gao 2025 fig. S3B, Mano-Sousa 2021 fig. 8C, Anchieta 2025 fig. 2.

.ip_issues <- function(d, measure = "g", ...) {
  attr(suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE,
                                                    ...))), "input_validation")
}

.ip_gao <- data.frame(
  study_id = c("Yurteri2019", "ZhaoYH2020", "Other2021"), outcome = c("a", "a", "a"),
  n_exp = 24, n_nexp = 24,
  mean_exp = c(-11.92, -11.92, -10.10), mean_sd_exp = c(17.11, 17.11, 15.20),
  mean_nexp = c(-2.16, -2.16, -3.40), mean_sd_nexp = c(12.30, 12.30, 13.10))

test_that("a block of means and SDs shared inside one pool is unusual", {
  iv <- .ip_issues(.ip_gao)
  expect_identical(iv[2], paste0(
    "[UNUSUAL] Identical endpoint summary statistics shared with Yurteri2019 (row 1) ",
    "('mean_exp'=-11.92, 'mean_sd_exp'= 17.11, 'mean_nexp'= -2.16, 'mean_sd_nexp'= 12.30). ",
    "Independent studies of one pool are unlikely to report the same multi-decimal means and ",
    "SDs - verify this row was not copied from another study, or that both rows do not ",
    "describe the same trial (rows that share a 'trial_id' are not compared)"))
  expect_match(iv[1], "[UNUSUAL] Identical endpoint summary statistics shared with ZhaoYH2020 (row 2)",
               fixed = TRUE)
  expect_false(grepl("Identical", iv[3]))
  # in the crude flags of the summary, not the adjusted ones
  s <- suppressWarnings(suppressMessages(summary(convert_df(.ip_gao, measure = "g", verbose = FALSE),
                                                 flags = TRUE)))
  expect_true(all(grepl("[UNUSUAL] Identical endpoint", s$flags_crude[1:2], fixed = TRUE)))
  expect_false(any(grepl("Identical endpoint", s$flags_adjusted)))
})

test_that("between two pools the same block is a note", {
  d <- .ip_gao
  d$outcome <- c("a", "b", "a")
  iv <- .ip_issues(d, flag_options = list(flag_group = "outcome"))
  expect_match(iv[2], paste0(
    "[INFO] Identical endpoint summary statistics shared with Yurteri2019 (row 1), in another ",
    "flag_group pool ('mean_exp'=-11.92"), fixed = TRUE)
  expect_match(iv[2], "One trial entered in two pools under two labels repeats its statistics",
               fixed = TRUE)
  expect_false(any(grepl("[UNUSUAL] Identical", iv, fixed = TRUE)))
  # a row sharing its block with one row of its pool and one of another gets both messages
  d3 <- rbind(.ip_gao, .ip_gao[1, ])
  d3$study_id[4] <- "Copy2022"; d3$outcome <- c("a", "a", "a", "b")
  iv3 <- .ip_issues(d3, flag_options = list(flag_group = "outcome"))
  expect_match(iv3[1], "[UNUSUAL] Identical endpoint summary statistics shared with ZhaoYH2020 (row 2) (",
               fixed = TRUE)
  expect_match(iv3[1], "[INFO] Identical endpoint summary statistics shared with Copy2022 (row 4), in another",
               fixed = TRUE)
  # rows of one study are still left to the duplicate check
  d1 <- .ip_gao; d1$study_id[2] <- "Yurteri2019"
  expect_false(any(grepl("Identical endpoint", .ip_issues(d1)[1:2])))
})

test_that("an effect and its interval printed to 3 decimals are unusual inside one pool", {
  d <- data.frame(study_id = c("Anderson2007", "McCracken2002"), outcome = c("a", "a"),
                  user_es_crude = 0.741, user_ci_lo_crude = 0.338, user_ci_up_crude = 1.145,
                  user_es_original_measure_crude = "d")
  iv <- .ip_issues(d, "d")
  expect_identical(iv[1], paste0(
    "[UNUSUAL] Identical effect size and CI in 'user_es_crude' shared with 'McCracken2002' ",
    "(row 2): d = 0.741 [0.338, 1.145], with no sample size to compare, printed to 3 decimals. ",
    "Independent studies of a pool of this size (2 rows) are unlikely to share an estimate and both ",
    "bounds - verify this row was not copied from another study, or that both reports do not ",
    "describe the same sample"))
  expect_match(iv[2], "shared with 'Anderson2007' (row 1): d = 0.741 [0.338, 1.145]", fixed = TRUE)
  # the most precise member sets the precision: a 2-decimal estimate with 4-decimal bounds
  d4 <- data.frame(study_id = c("A", "B"), n_exp = 66, n_nexp = 18, user_es_crude = -0.93,
                   user_ci_lo_crude = -1.2436, user_ci_up_crude = -0.6164,
                   user_es_original_measure_crude = "g")
  expect_match(.ip_issues(d4)[1], "with similar sample sizes (84 vs 84), printed to 4 decimals",
               fixed = TRUE)
  # between two pools: a note
  d$outcome <- c("a", "b")
  iv2 <- .ip_issues(d, "d", flag_options = list(flag_group = "outcome"))
  expect_true(all(startsWith(iv2, "[INFO] Identical effect size and CI")))
})

test_that("in a large pool at 2 decimals, and for a count-based measure, it stays a note", {
  # two correct pairs of a 24-row forest, re-pinned on 2026-12-30 with the other rows of the forest (invented),
  # since the size of the pool decides
  set.seed(24)
  es <- round(rnorm(20, 0.4, 0.35), 2); hw <- runif(20, 0.4, 0.9)
  d <- data.frame(study_id = c("Yoo2014", "McVey2016", "Rabin2020", "Chien2021", paste0("Other", 1:20)),
                  n_exp = c(47, 47, 76, 77, rep(50, 20)), n_nexp = c(47, 47, 76, 76, rep(50, 20)),
                  user_es_crude = c(0.65, 0.65, 0.46, 0.46, es),
                  user_ci_lo_crude = c(0.06, 0.06, 0.01, 0.01, round(es - hw, 2)),
                  user_ci_up_crude = c(1.24, 1.24, 0.92, 0.92, round(es + hw, 2)),
                  user_es_original_measure_crude = "g")
  iv <- .ip_issues(d)
  expect_true(all(startsWith(iv[1:4], "[INFO] Identical effect size and CI")))
  # one of the pairs alone is unusual
  expect_true(all(startsWith(.ip_issues(d[1:2, ]), "[UNUSUAL] Identical effect size and CI")))
  # a proportion of the same 14/18, an odds ratio of the same table
  p <- data.frame(study_id = c("Xue 2021", "Xu 2021"), user_es_crude = 0.778,
                  user_ci_lo_crude = 0.535, user_ci_up_crude = 0.914, n_sample = 18,
                  user_es_original_measure_crude = "prop")
  ivp <- .ip_issues(p, "prop")
  expect_true(all(grepl("[INFO] Identical effect size and CI", ivp, fixed = TRUE)))
  expect_false(any(grepl("[UNUSUAL] Identical", ivp, fixed = TRUE)))
  o <- data.frame(study_id = c("A", "B"), user_es_crude = 2.345, user_ci_lo_crude = 1.123,
                  user_ci_up_crude = 4.897, n_sample = 60, user_es_original_measure_crude = "or")
  expect_true(all(startsWith(.ip_issues(o, "or"), "[INFO] Identical effect size and CI")))
  # a blank type is read as the measure requested
  ob <- o; ob$user_es_original_measure_crude <- NA
  expect_false(any(grepl("[UNUSUAL] Identical effect size", .ip_issues(ob, "or"), fixed = TRUE)))
  # different sample sizes keep their own rule, at any precision and any pool
  dn <- d[1:2, ]; dn$n_exp <- c(47, 150); dn$n_nexp <- c(47, 150)
  expect_true(all(startsWith(.ip_issues(dn), "[UNUSUAL] Identical effect size and CI")))
  expect_match(.ip_issues(dn)[1], "despite different sample sizes (94 vs 300)", fixed = TRUE)
})
