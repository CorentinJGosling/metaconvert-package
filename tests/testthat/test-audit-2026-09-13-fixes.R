# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

# Regression tests for the P2 findings of the 2026-09-13 targeted audit
# (audit/2026-09-13-targeted/REPORT.md). Each block names the finding it pins and fails
# on the pre-fix tree.

# ---- P2-7 / P2-8: es_from_means_sd() arm-SD guard ------------------------------------

test_that("P2-7: a non-finite or negative arm SD blanks the row instead of d = 0 / sign flip", {
  a <- es_from_means_sd(11, Inf, 10, 2, 20, 20)
  expect_true(is.na(a$d)); expect_true(is.na(a$d_se)); expect_true(is.na(a$md))
  b <- es_from_means_sd(11, 2, 10, -Inf, 20, 20)
  expect_true(is.na(b$d))
  n <- es_from_means_sd(11, -2, 10, 2, 20, 20)
  expect_true(is.na(n$d)); expect_true(is.na(n$g))
})

test_that("P2-7: both arm SDs zero gives NA (as es_from_means_sd_pooled() already did), one zero arm is kept", {
  both <- es_from_means_sd(11, 0, 10, 0, 20, 20)
  expect_true(is.na(both$d)); expect_true(is.na(both$d_se))
  pooled <- es_from_means_sd_pooled(11, 10, 0, 20, 20)
  expect_true(is.na(pooled$d))
  one <- es_from_means_sd(11, 0, 10, 2, 20, 20)
  expect_equal(one$d, 1 / sqrt((19 * 4) / 38), tolerance = 1e-12)
})

test_that("P2-7: a floor-effect IQR of 0 in both arms no longer carries -Inf into summary()", {
  df <- data.frame(study_id = c("floor_both", "normal"),
                   q1_exp = c(0, 1), med_exp = c(0, 2), q3_exp = c(0, 3), n_exp = 30,
                   q1_nexp = c(1, 2), med_nexp = c(1, 3), q3_nexp = c(1, 4), n_nexp = 30)
  s <- summary(convert_df(df, measure = "d", verbose = FALSE))
  expect_true(is.na(s$es_crude[1]))
  expect_true(is.na(s$se_crude[1]))
  expect_true(is.finite(s$es_crude[2]))
})

test_that("P2-8: es_from_med_min_max_quarts() refuses a transposed q1/q3 (negative recreated SD)", {
  mono <- es_from_med_min_max_quarts(min_exp = 5, q1_exp = 12, med_exp = 20, q3_exp = 31, max_exp = 60, n_exp = 30,
                                     min_nexp = 10, q1_nexp = 20, med_nexp = 30, q3_nexp = 40, max_nexp = 65, n_nexp = 30)
  swap <- es_from_med_min_max_quarts(min_exp = 5, q1_exp = 31, med_exp = 20, q3_exp = 12, max_exp = 60, n_exp = 30,
                                     min_nexp = 10, q1_nexp = 20, med_nexp = 30, q3_nexp = 40, max_nexp = 65, n_nexp = 30)
  expect_true(is.finite(mono$d))
  expect_true(is.na(swap$d)); expect_true(is.na(swap$d_se))
})

# ---- P2-10: OR-family routes recycle a scalar `or` ------------------------------------

test_that("P2-10: es_from_or_se / _ci / _pval / es_from_logreg_t recycle a length-1 or", {
  r <- es_from_or_se(or = 2, logor_se = c(.2, .3))
  expect_equal(nrow(r), 2L)
  expect_equal(r$logor_se, c(.2, .3))
  expect_equal(r$logor, rep(log(2), 2))
  r2 <- es_from_or_pval(or = 2, or_pval = c(.01, .05), n_exp = 50, n_nexp = 50)
  expect_equal(nrow(r2), 2L)
  r3 <- es_from_or_ci(or = 2, or_ci_lo = c(1.2, 1.1), or_ci_up = c(3.3, 3.6))
  expect_equal(nrow(r3), 2L)
  r4 <- es_from_logreg_t(or = 2, logreg_t = c(2.5, 3, 4), n_cases = 50, n_controls = 150)
  expect_equal(nrow(r4), 3L)
  expect_equal(r4$logor_se, log(2) / c(2.5, 3, 4))
  # a genuine mismatch still errors, naming the route
  expect_error(es_from_or_se(or = c(2, 3), logor_se = c(.2, .3, .4)), "es_from_or_se")
})

# ---- P2-2 / P2-3: es_formulas() ----------------------------------------------------

test_that("P2-2: es_formulas() recognises every smd_var / smd_denom spelling convert_df() accepts", {
  df <- data.frame(study_id = c("a", "b"), mean_exp = c(11, 12), mean_sd_exp = c(2, 3),
                   mean_nexp = c(10, 10), mean_sd_nexp = c(2, 2.5), n_exp = 25, n_nexp = 25)
  for (sv in c("hedges-olkin", "Hedges_Olkin", "BORENSTEIN")) {
    res <- convert_df(df, measure = "g", smd_var = sv, verbose = FALSE)
    f <- es_formulas(res, parameters = "smd_var")
    expect_equal(sum(f$is_active & f$parameter == "smd_var"), 2L, info = sv)
    expect_true(all(f$deviation[f$is_active] == 0), info = sv)
  }
  res <- convert_df(df, measure = "g", smd_denom = "Glass", verbose = FALSE)
  f <- es_formulas(res, parameters = "smd_denom")
  expect_true(all(f$formula[f$is_active] == "glass"))
  # per-row column with a capitalised spelling
  df$smd_denom <- c("Glass", NA)
  res <- convert_df(df, measure = "g", verbose = FALSE)
  f <- es_formulas(res, parameters = "smd_denom")
  s <- summary(res)
  act <- f[f$is_active, ]
  expect_equal(act$formula[order(act$row_id)], c("glass", "pooled"))
  expect_equal(round(act$es[order(act$row_id)], 3), round(s$es_crude, 3))
})

test_that("P2-3: a one-unit spread at the displayed precision is reported, whatever the binary representation", {
  # find an n where the two smd_var SEs round to adjacent 3-dp values (one unit apart)
  pick <- NA
  for (n in 100:800) {
    b  <- es_from_means_sd(11, 2.5, 10, 2.6, n, n, smd_var = "borenstein")$g_se
    ho <- es_from_means_sd(11, 2.5, 10, 2.6, n, n, smd_var = "hedges_olkin")$g_se
    if (round(b, 3) != round(ho, 3)) { pick <- n; break }
  }
  expect_false(is.na(pick))
  df <- data.frame(study_id = "a", mean_exp = 11, mean_sd_exp = 2.5, mean_nexp = 10,
                   mean_sd_nexp = 2.6, n_exp = pick, n_nexp = pick)
  res <- convert_df(df, measure = "g", verbose = FALSE)
  f <- es_formulas(res, parameters = "smd_var", digits = 3)
  expect_equal(nrow(f), 2L)
  df2 <- data.frame(study_id = "b", pearson_r = 0.24, n_sample = 40)
  res2 <- convert_df(df2, measure = "g", verbose = FALSE)
  expect_gt(nrow(es_formulas(res2, parameters = "cor_to_smd", digits = 1)), 0L)
})

test_that("P2-1: es_formulas() re-runs under the object's split_adjusted and never tabulates an adjusted route as a crude formula's result", {
  df <- data.frame(study_id = "s1", pearson_r = 0.24, n_sample = 60, n_exp = 30, n_nexp = 30,
                   ancova_mean_exp = 12, ancova_mean_nexp = 10, ancova_mean_sd_pooled = 3.5,
                   cov_outcome_r = 0.5, n_cov_ancova = 1)
  res <- convert_df(df, measure = "g", verbose = FALSE)                  # split_adjusted = TRUE
  f <- es_formulas(res, parameters = "cor_to_smd", verbose = FALSE)
  expect_true("scope" %in% names(f))
  expect_true(all(f$scope == "crude"))
  mathur <- f[f$formula == "mathur", ]
  expect_true(is.na(mathur$es))                                            # the user's own mathur call gives es_crude = NA
  expect_false(any(grepl("_adj$", f$info_used[!is.na(f$info_used)])))
  # the user's own analysis under each formula reproduces the table
  for (op in c("viechtbauer", "cooper")) {
    own <- summary(convert_df(df, measure = "g", cor_to_smd = op, verbose = FALSE))
    expect_equal(round(own$es_crude, 3), f$es[f$formula == op])
  }
  # the crude column's sensitivity is reported even when the adjusted column is selected
  res_adj <- convert_df(df, measure = "g", selection_auto = "adjusted", verbose = FALSE)
  f_adj <- es_formulas(res_adj, verbose = FALSE)
  expect_true(any(f_adj$scope == "crude" & f_adj$parameter == "cor_to_smd"))
  s_adj <- summary(res_adj, flags = TRUE, formulas = TRUE)
  expect_true(grepl("cor_to_smd", s_adj$flags_crude))
  expect_false(grepl("cor_to_smd", s_adj$flags_adjusted))
  # an unsplit object is tagged "all" and reports what its own combined ordering does
  res_all <- convert_df(df, measure = "g", split_adjusted = FALSE, verbose = FALSE)
  f_all <- es_formulas(res_all, parameters = "cor_to_smd", verbose = FALSE)
  expect_true(all(f_all$scope == "all"))
  expect_true(grepl("cor_to_smd", summary(res_all, flags = TRUE, formulas = TRUE)$flags))
  # long format: each row gets the note of its own scope
  res_long <- convert_df(df, measure = "g", format_adjusted = "long", verbose = FALSE)
  s_long <- summary(res_long, flags = TRUE, formulas = TRUE)
  expect_true(grepl("cor_to_smd", s_long$flags[!s_long$adjusted_input]))
  expect_false(grepl("cor_to_smd", s_long$flags[s_long$adjusted_input]))
})

# ---- P2-4 / P2-5 / P2-6: compare_df() ------------------------------------------------

test_that("P2-4: an NA ordering key is refused instead of dropping the row", {
  d1 <- data.frame(author = c("A", NA), year = c(2000, 2001), mean_exp = c(1.2, 2.5))
  d2 <- d1; d2$mean_exp[2] <- 99
  expect_error(compare_df(d1, d2, ordering_columns = "author", output = "long"), "missing values")
})

test_that("P2-5: a column that differs in type but not in value is the agree case, not an error", {
  d3 <- data.frame(author = c("A", "B"), mean_exp = c("1.2", "2.5"), stringsAsFactors = FALSE)
  d4 <- data.frame(author = c("A", "B"), mean_exp = c(1.2, 2.5))
  expect_message(x <- compare_df(d3, d4, output = "long"), "identical")
  expect_equal(nrow(x), 0L)
  d5 <- data.frame(author = factor(c("A", "B")), mean_exp = c(1.2, 2.5))
  d6 <- data.frame(author = c("A", "B"), mean_exp = c(1.2, 2.5), stringsAsFactors = FALSE)
  expect_message(compare_df(d5, d6, output = "long"), "identical")
})

test_that("P2-6: user columns named rowname / ID_metaConvert are refused, not overwritten", {
  d <- data.frame(rowname = c("x", "y"), mean_exp = c(1, 2))
  expect_error(compare_df(d, d, output = "long"), "reserved")
  d2 <- data.frame(author = c("A", "B"), ID_metaConvert = 1:2, mean_exp = c(1, 2))
  expect_error(compare_df(d2, d2, ordering_columns = "author", output = "long"), "reserved")
})

# ---- P2-11: blank-string cluster IDs ------------------------------------------------

test_that("P2-11: aggregate_df() and pool_arms() treat \"\" as a missing ID", {
  ag <- data.frame(study = c("", "", "A", "A"), es = c(.2, .9, .3, .5), se = .1)
  expect_error(aggregate_df(ag, dependence = "outcomes", agg_fact = "study", cor_unit = .5),
               "missing cluster IDs in rows: 1, 2")
  ag$study <- c(" ", "B", "A", "A")
  expect_error(aggregate_df(ag, dependence = "outcomes", agg_fact = "study", cor_unit = .5),
               "missing cluster IDs in rows: 1")
  pa <- data.frame(study_id = c("", "", "B"), pool_side = c("exp", "exp", NA),
                   n_exp = c(20, 30, 20), mean_exp = c(1, 2, 1), mean_sd_exp = 1,
                   n_nexp = c(40, 40, 50), mean_nexp = 0, mean_sd_nexp = 1)
  expect_error(pool_arms(pa, study_id = "study_id", pool_side = "pool_side", method = "pool"),
               "missing study IDs in tagged rows: 1, 2")
})

# ---- P2-12: A6 and the partial-r interval at residual df = 1 ----------------------------

test_that("P2-12: A6 does not flag the package's own partial-r interval at df = 1", {
  lr <- data.frame(study_id = "s", linreg_t = 2, n_sample = 5, n_covariates = 2)
  s <- summary(convert_df(lr, measure = "rp", verbose = FALSE), flags = TRUE)
  expect_false(grepl("CI width inconsistent", s$flags_crude))
  lr2 <- data.frame(study_id = "s", linreg_t = 2, n_sample = 6, n_covariates = 2)
  s2 <- summary(convert_df(lr2, measure = "rp", verbose = FALSE), flags = TRUE)
  expect_false(grepl("CI width inconsistent", s2$flags_crude))
})

# ---- P2-14 / P2-15: argument validation ------------------------------------------------

test_that("P2-14: convert_df() validates max_asymmetry", {
  df <- data.frame(study_id = "a", mean_exp = 1, mean_sd_exp = 1, mean_nexp = 0,
                   mean_sd_nexp = 1, n_exp = 20, n_nexp = 20)
  expect_error(convert_df(df, measure = "d", max_asymmetry = "foo", verbose = FALSE), "max_asymmetry")
  expect_error(convert_df(df, measure = "d", max_asymmetry = NA, verbose = FALSE), "max_asymmetry")
  expect_error(convert_df(df, measure = "d", max_asymmetry = c(10, 50), verbose = FALSE), "max_asymmetry")
  expect_error(convert_df(df, measure = "d", max_asymmetry = -5, verbose = FALSE), "max_asymmetry")
  expect_s3_class(convert_df(df, measure = "d", max_asymmetry = 25, verbose = FALSE), "metaConvert")
})

test_that("P2-15: data_extraction_sheet() refuses a misspelt type_of_measure", {
  expect_error(data_extraction_sheet("d", type_of_measure = "foo"), "Incorrect type_of_measure")
  expect_error(data_extraction_sheet("d", type_of_measure = "natrual"), "Incorrect type_of_measure")
  expect_lt(ncol(data_extraction_sheet("d", type_of_measure = "natural")),
            ncol(data_extraction_sheet("d", type_of_measure = "natural+converted")))
})
