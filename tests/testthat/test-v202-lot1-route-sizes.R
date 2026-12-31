# Lot 1 of 2.0.2 (branch dev/2.0.2, 2026-11-30): the group sizes the checks read are those the route of the row read
# (interface I-J1), on every route that completes a group from n_sample and on a value entered by the user. Findings
# aF-01 to aF-06 and aG-03 of the verification of 2026-11-28 (audit/2026-11-16-audit-large/verif7/RAPPORT.md).
# Every block fails on the tree of v2.0.1 (audit/2026-11-30-v202/pre_tree).
skip_on_cran()

.l1_s <- function(d, m, ...) {
  utils::capture.output(s <- suppressMessages(suppressWarnings(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE))))
  s
}
# the threshold of the imbalance (20 since the version after 2.0.3) is set below the ratio of these rows
.l1_f <- function(d, m, ..., flag_options = list()) {
  s <- .l1_s(d, m, ..., flag_options = c(flag_options, list(group_ratio_max = 10)))
  paste(c(s$flags_crude, s$flags_adjusted, s$flags), collapse = "; ")
}

test_that("aF-01: a value entered by the user is read with the sizes of the native column of its type", {
  # a d with its SE beside n_exp and n_sample: F5 reads the two groups, as with n_nexp entered
  d <- data.frame(study_id = "u3", n_exp = 10, n_sample = 200, user_es_crude = 0.5, user_se_crude = 0.15,
                  user_es_original_measure_crude = "d")
  f_ns <- .l1_f(d, "d")
  f_nn <- .l1_f(transform(d, n_nexp = 190), "d")
  expect_match(f_ns, "floor = 0.323 for n_exp = 10, n_nexp = 190", fixed = TRUE)
  expect_match(f_nn, "floor = 0.323 for n_exp = 10, n_nexp = 190", fixed = TRUE)
  # an md with its SE under d: C10 names the imbalance either way
  m <- data.frame(study_id = "u4", n_exp = 10, n_sample = 200, user_es_crude = 5, user_se_crude = 0.65,
                  user_es_original_measure_crude = "md")
  expect_match(.l1_f(m, "d"), "Extreme group size imbalance: 10 vs 190", fixed = TRUE)
  expect_match(.l1_f(transform(m, n_nexp = 190), "d"), "Extreme group size imbalance: 10 vs 190", fixed = TRUE)
  # an md at 2 / 398 is not "Implausibly large" when n_nexp comes from n_sample (it is not with n_nexp entered)
  m2 <- data.frame(study_id = "u5", n_exp = 2, n_sample = 400, user_es_crude = 5, user_se_crude = 7.1,
                   user_es_original_measure_crude = "md")
  expect_false(grepl("Implausibly large SE", .l1_f(m2, "d"), fixed = TRUE))
  expect_false(grepl("Implausibly large SE", .l1_f(transform(m2, n_nexp = 398), "d"), fixed = TRUE))
})

test_that("aF-02: the routes of .fill_arms() complete a group from n_sample for the checks too", {
  x <- data.frame(study_id = paste0("s", 1:7), n_exp = c(40, 55, 60, 48, 70, 52, 8),
                  n_nexp = c(42, 50, 58, 50, 66, 55, NA), n_sample = c(82, 105, 118, 98, 136, 107, 400),
                  cohen_d = c(0.42, 0.55, 0.38, 0.61, 0.47, 0.50, 0.45))
  s <- .l1_s(x, "d")
  expect_false(grepl("SE outlier", s$flags_crude[7], fixed = TRUE))
  # a correct d at 2 / 398 has no "Implausibly large SE", n_nexp entered or not
  y <- data.frame(study_id = "c3", n_exp = 2, n_sample = 400, cohen_d = 0.5)
  expect_false(grepl("Implausibly large SE", .l1_f(y, "d"), fixed = TRUE))
  # C10 reads the imbalance of the design on cohen_d, hedges_g and pearson_r
  for (col in c("cohen_d", "hedges_g", "pearson_r")) {
    z <- data.frame(study_id = "c10", n_exp = 10, n_sample = 200)
    z[[col]] <- if (col == "pearson_r") 0.2 else 0.4
    expect_match(.l1_f(z, "d"), "Extreme group size imbalance: 10 vs 190",
                 fixed = TRUE, info = col)
  }
  # the halves of n_sample alone are an assumption of the route, never read as the design
  sz <- metaConvert:::.route_read_sizes(c("cohen_d", "pearson_r", "cohen_d"), c(10, 10, NA), NA, c(200, 11, 200))
  expect_equal(sz$n_nexp, c(190, 1, NA))
  expect_equal(sz$n_exp, c(10, 10, NA))
})

test_that("aF-03: F4 and C10 read the groups the margins give beside the odds ratio and risk ratio routes", {
  o <- data.frame(study_id = "o1", n_exp = 10, n_sample = 200, n_cases = 40, or = 2, logor_se = 0.25)
  for (dd in list(o, transform(o, n_nexp = 190))) {
    f <- .l1_f(dd, "or")
    expect_match(f, "floor = 0.649 (n_exp = 10, n_nexp = 190)", fixed = TRUE)
    expect_match(f, "Extreme group size imbalance: 10 vs 190", fixed = TRUE)
  }
  sz <- metaConvert:::.route_read_sizes(c("or_se", "rr_ci", "phi", "logreg_t"), 10, NA, 200, n_cases = 40)
  expect_equal(sz$n_nexp, rep(190, 4))
  # without n_sample the two outcome margins give the total
  sz2 <- metaConvert:::.route_read_sizes("or_se", 10, NA, NA, n_cases = 40, n_controls = 160)
  expect_equal(sz2$n_nexp, 190)
})

test_that("aF-04: a row with an SD and an SE in every cell and n_nexp blank is read with the SEs, as its route reads it", {
  d <- data.frame(n_exp = 30, n_sample = 60, mean_change_exp = 10, mean_change_nexp = 1, mean_change_sd_exp = 2,
                  mean_change_sd_nexp = 8, mean_change_se_exp = 0.37, mean_change_se_nexp = 1.46)
  f <- .l1_f(d, "d")
  expect_match(f, "d = 3.04 with each arm standardized by its own SD (pool_sd = FALSE, from mean_change_se)",
               fixed = TRUE)
  mx <- metaConvert:::.mixed_dispersion(d, c(chg = "mean_change"), all_rows = TRUE)
  expect_equal(mx$read_kind, 2L)
  expect_equal(c(mx$n$exp, mx$n$nexp), c(30, 30))
  # with n_nexp entered the SD route has its sizes and is read first, as before
  mx2 <- metaConvert:::.mixed_dispersion(transform(d, n_nexp = 30), c(chg = "mean_change"), all_rows = TRUE)
  expect_equal(mx2$read_kind, 1L)
})

test_that("aF-05: E5's guard reads an estimate without a d with the sizes its route read", {
  d <- data.frame(study_id = "e5", n_exp = 10, n_sample = 200, ancova_md = 0.4, ancova_md_se = 0.9,
                  user_es_adj = -0.45, user_se_adj = 0.95, user_es_original_measure_adj = "md")
  expect_match(.l1_f(d, "md"), "Direction disagreement", fixed = TRUE)
  expect_match(.l1_f(transform(d, n_nexp = 190), "md"), "Direction disagreement", fixed = TRUE)
})

test_that("aF-06: .route_read_sizes() reads a size of 0 or fewer as missing, as the routes do", {
  expect_equal(unlist(metaConvert:::.route_read_sizes("md_se", 10, 0, 200)), c(n_exp = 10, n_nexp = 190))
  expect_equal(unlist(metaConvert:::.route_read_sizes("md_se", 10, -5, 200)), c(n_exp = 10, n_nexp = 190))
  expect_equal(unlist(metaConvert:::.route_read_sizes("means_sd", 10, 0, 200)), c(n_exp = 10, n_nexp = NA))
  d <- data.frame(study_id = "a", n_exp = 10, n_nexp = 0, n_sample = 200, md = 5, md_se = 0.65)
  expect_match(.l1_f(d, "d", correct_inputs = FALSE), "Extreme group size imbalance: 10 vs 190", fixed = TRUE)
})

test_that("aG-03: a user md with its SE beside n_sample alone asks for one group, as md + md_se does", {
  d <- data.frame(study_id = "u", n_sample = 80, user_es_crude = 4, user_se_crude = 1.6,
                  user_es_original_measure_crude = "md")
  o <- suppressWarnings(convert_df(d, measure = "d", verbose = FALSE))
  rec <- attr(o, "user_no_se")
  expect_identical(rec$needs[rec$row == 1 & rec$scope == "crude"], "n_exp")
  # followed, it gives the estimate of the native route
  o2 <- suppressWarnings(convert_df(transform(d, n_exp = 40), measure = "d", verbose = FALSE))
  utils::capture.output(s2 <- suppressMessages(summary(o2)))
  expect_equal(s2$es_crude[1], 4 / (1.6 / sqrt(1 / 40 + 1 / 40)), tolerance = 1e-6)
})

test_that("aD-04: the own correlation of a group is read with the sizes of the change route that gives the estimate", {
  # an SD and an SE of the change in every cell, n_nexp blank beside n_sample: the change route is mean_change_se, which
  # completes n_nexp; the own correlation of the control group, (10^2 + 11^2 - 6.3^2) / (2 x 10 x 11) = 0.8241, is read
  d <- data.frame(study_id = "v4", n_exp = 40, n_sample = 80, mean_pre_exp = 50, mean_exp = 44, mean_pre_nexp = 58,
                  mean_nexp = 49, mean_pre_sd_exp = 10, mean_sd_exp = 11, mean_pre_sd_nexp = 10, mean_sd_nexp = 11,
                  mean_change_exp = -6, mean_change_nexp = -9, mean_change_sd_exp = 6.3, mean_change_sd_nexp = 6.3,
                  mean_change_se_exp = 0.9961, mean_change_se_nexp = 0.9961, md = -5, md_se = 2.2361)
  # (at the threshold of 2.0.3, 3.29 standard errors: 3.89 after it)
  f <- .l1_f(d, "d", pre_post_to_smd = "morris_dz", flag_options = list(estimand_gap_z = 3.29))
  expect_match(f, paste0("Endpoint and change estimates differ beyond chance: d = -0.5 (md_se) and 0.4762 (mean_change_se), ",
                         "the change estimate brought to the SD of the scores with the pre-post correlation of the row (0.8241)"),
               fixed = TRUE)
})
