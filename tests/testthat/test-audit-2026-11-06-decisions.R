# The maintainer's answers of 2026-11-07 to the questions the fixes of the audit of the
# diff d2d8d14..8b318e1 left open (audit/2026-11-06-diff-audit). Q-P2-1 (a group size of
# 0 or fewer read as missing) is checked route by route in test-input-guards.R. Every
# block here fails on tree_8b318e1.

test_that("Q-P3-1: the b of an ICC(a,b) label is the k of the step-down, and a label that disagrees with n_measurements gives no estimate", {
  # the number a label states
  pr <- metaConvert:::.icc_type_parse(c("ICC(2,3)", "ICC(C,4)", "average of 3 raters",
                                        "ICC(2,3) - average of 4 raters", "ICC(2,k)", "ICC(2,1)"))
  expect_identical(pr$out, c("agreement_average", "consistency_average", "agreement_average",
                             "agreement_average", "agreement_average", "agreement"))
  expect_equal(pr$k, c(3, 4, 3, NA, NA, NA))
  expect_identical(pr$k_conflict, c(NA, NA, NA, "3 and 4", NA, NA))

  # direct call: b fills a blank n_measurements; a different one, or two numbers, give NA
  expect_warning(
    r <- es_from_icc(icc = rep(0.9, 4), n_sample = 50, n_measurements = c(NA, 2, 3, NA),
                     icc_type = c("ICC(2,3)", "ICC(2,3)", "ICC(2,3)", "ICC(2,3) - average of 4 raters")),
    "disagrees with n_measurements, or the label names two")
  expect_equal(r$icc, c(log(0.25), NA, log(0.25), NA))
  expect_equal(r$n_measurements, c(3, 2, 3, NA))
  expect_equal(r$icc_se[1], r$icc_se[3])

  # compute_sem() and es_from_sd_reliability() read the label in the same way
  expect_equal(compute_sem(sd = 10, icc = 0.9, n_sample = 50, icc_type = "ICC(2,3)")$sem, 5)
  expect_warning(s2 <- compute_sem(sd = 10, icc = 0.9, n_sample = 50, icc_type = "ICC(2,3)",
                                   n_measurements = 2), "disagrees with n_measurements")
  expect_true(is.na(s2$sem))
  expect_equal(es_from_sd_reliability(scale_sd = 10, reliability = 0.9, n_sample = 50,
                                      icc_type = "ICC(2,3)", sem_to_es = "raw")$sem, 5)

  # convert_df(): filled, then flagged and blanked under correct_inputs = TRUE
  d <- data.frame(study_id = paste0("s", 1:4), icc = 0.9, n_sample = 50,
                  n_measurements = c(NA, 2, 3, NA),
                  icc_type = c("ICC(2,3)", "ICC(2,3)", "ICC(2,3)", "ICC(2,3) - average of 4 raters"))
  s <- suppressWarnings(summary(convert_df(d, measure = "icc", verbose = FALSE), flags = TRUE))
  expect_equal(s$es_crude, c(log(0.25), NA, log(0.25), NA))
  expect_match(s$flags_crude[1], "k = 3, read from the 'icc_type' label", fixed = TRUE)
  expect_match(s$flags_crude[2], paste0("[INVALID] 'n_measurements' = 2 disagrees with the 'icc_type' ",
                                        "value 'ICC(2,3)', which names the mean of 3 measurements"), fixed = TRUE)
  # re-pinned 2026-11-07 (audit of the diff 8b318e1..079b3b0, mD-08): the ICC is set to
  # missing, not n_measurements, which a reported SEM or SDC of the row reads
  expect_match(s$flags_crude[2], "('icc' set to missing)", fixed = TRUE)
  expect_match(s$flags_crude[4], "names two numbers of measurements (3 and 4)", fixed = TRUE)
  # no second message on those rows, and the guidance names the contradiction
  expect_false(any(grepl("needs 'n_measurements' to be stepped down", s$flags_crude[c(2, 4)], fixed = TRUE)))
  expect_false(any(grepl("closed-form ICC variance cannot be computed", s$flags_crude[c(2, 4)], fixed = TRUE)))
  expect_match(s$es_guidance_crude[2], "give two different numbers of measurements", fixed = TRUE)
  # under correct_inputs = FALSE the entered n_measurements is used, and the flag says so
  s0 <- suppressWarnings(summary(convert_df(d, measure = "icc", verbose = FALSE, correct_inputs = FALSE),
                                 flags = TRUE))
  expect_equal(s0$es_crude[2], log(1 - 0.9 / (2 - 0.9)))
  expect_match(s0$flags_crude[2], "kept as entered", fixed = TRUE)
})

test_that("Q-P1-3: pool_arms() sets to NA the pooled statistics whose direction flag differs between the rows pooled", {
  d <- data.frame(study_id = c("A", "A", "B", "B"), pool_side = "exp",
                  n_exp = 30, n_nexp = 40,
                  mean_exp = c(12, 14, 12, 14), mean_sd_exp = 4, mean_nexp = 10, mean_sd_nexp = 4,
                  n_cases_exp = c(10, 12, 10, 12), n_controls_exp = c(20, 18, 20, 18),
                  n_cases_nexp = 15, n_controls_nexp = 25,
                  reverse_means = c(FALSE, TRUE, FALSE, FALSE),
                  reverse_2x2 = c(TRUE, TRUE, FALSE, TRUE))
  w <- character(0)
  p <- withCallingHandlers(pool_arms(d, method = "pool", study_id = "study_id", pool_side = "pool_side"),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  # study A: the means were read in two directions, the counts in one
  expect_true(is.na(p$mean_exp[1]) && is.na(p$mean_sd_exp[1]))
  expect_equal(p$n_cases_exp[1], 22)
  # study B: the other way round
  expect_equal(p$mean_exp[2], 13)
  expect_true(is.na(p$n_cases_exp[2]) && is.na(p$n_controls_exp[2]))
  expect_true(any(grepl("'reverse_means' (row 1 = FALSE, row 2 = TRUE) for mean_exp, mean_sd_exp", w, fixed = TRUE)))
  expect_true(any(grepl("'reverse_2x2' (row 3 = FALSE, row 4 = TRUE) for n_cases_exp, n_controls_exp", w, fixed = TRUE)))
  # the same rows with one direction: pooled as before
  d1 <- d; d1$reverse_means <- FALSE; d1$reverse_2x2 <- FALSE
  p1 <- suppressWarnings(pool_arms(d1, method = "pool", study_id = "study_id", pool_side = "pool_side"))
  expect_equal(p1$mean_exp, c(13, 13))
  expect_equal(p1$n_cases_exp, c(22, 22))
  # split keeps each row with its own flag
  p2 <- suppressWarnings(pool_arms(d, method = "split", study_id = "study_id", pool_side = "pool_side"))
  expect_equal(p2$mean_exp, d$mean_exp)
  expect_equal(as.logical(p2$reverse_means), d$reverse_means)
})

test_that("Q5: the choice options fold case and spaces, in convert_df() and in the routes", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(.8, .85), n_sample = 100, n_items = 10,
                  icc = c(.7, .8), n_measurements = 2)
  ref <- suppressWarnings(summary(convert_df(d, measure = "alpha", alpha_to_es = "raw",
                                             verbose = FALSE), flags = FALSE, guidance = FALSE))
  got <- suppressWarnings(summary(convert_df(d, measure = "alpha", alpha_to_es = " Raw ",
                                             verbose = FALSE), flags = FALSE, guidance = FALSE))
  expect_equal(got$es_crude, ref$es_crude)
  expect_equal(got$se_crude, ref$se_crude)
  got_icc <- suppressWarnings(summary(convert_df(d, measure = "icc", icc_to_es = "Fisher_TF",
                                                 icc_agreement_se = "Drop", verbose = FALSE),
                                      flags = FALSE, guidance = FALSE))
  ref_icc <- suppressWarnings(summary(convert_df(d, measure = "icc", icc_to_es = "fisher_tf",
                                                 icc_agreement_se = "drop", verbose = FALSE),
                                      flags = FALSE, guidance = FALSE))
  expect_equal(got_icc$es_crude, ref_icc$es_crude)
  expect_error(convert_df(d, measure = "alpha", alpha_to_es = "rw", verbose = FALSE),
               "not in tolerated values for the 'alpha_to_es' argument")
  # the routes called directly
  expect_equal(es_from_cronbach_alpha(.85, n_sample = 100, n_items = 10, alpha_to_es = "Hakstian_Whalen"),
               es_from_cronbach_alpha(.85, n_sample = 100, n_items = 10, alpha_to_es = "hakstian_whalen"))
  expect_equal(es_from_icc(.8, n_sample = 50, n_measurements = 2, icc_to_es = "RAW", agreement_se = " Compute"),
               es_from_icc(.8, n_sample = 50, n_measurements = 2, icc_to_es = "raw"))
  expect_equal(es_from_omega(.85, omega_se = .02, omega_to_es = "Bonett", omega_se_source = "Reported"),
               es_from_omega(.85, omega_se = .02))
  expect_equal(es_from_sem(sem = 2, n_sample = 50, sem_to_es = "Raw", sem_df = "N"),
               es_from_sem(sem = 2, n_sample = 50, sem_to_es = "raw", sem_df = "n"))
  # a user value under a 'Raw' option is the identity, not refused
  expect_false(metaConvert:::.user_passthrough_blocked("alpha", alpha_to_es = "Raw"))
  expect_false(metaConvert:::.user_passthrough_blocked("icc", icc_to_es = " raw"))
  expect_true(metaConvert:::.user_passthrough_blocked("omega", omega_to_es = "Bonett"))
})
