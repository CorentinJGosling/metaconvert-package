# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

# AUDIT-2026-09-07: the majors outside fix-plan items 1-11. Every assertion below
# fails on the pre-fix tree.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ...) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, verbose = FALSE, ...)),
                               flags = TRUE)))
}

# ---- pool_arms ---------------------------------------------------------------------------
test_that("pool_arms(method = 'pool') keeps a mean + SE study, and 'split' divides the shared person-time", {
  set.seed(1); a <- rnorm(30, 12.5, 3.1); b <- rnorm(25, 14.2, 2.8)
  d <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"), n_exp = c(30, 25), n_nexp = c(28, 28),
                  mean_exp = c(mean(a), mean(b)), mean_se_exp = c(sd(a) / sqrt(30), sd(b) / sqrt(25)),
                  mean_nexp = 10.1, mean_se_nexp = 0.5)
  p <- pool_arms(d, study_id = "study_id", pool_side = "pool_side", method = "pool", verbose = FALSE)
  expect_equal(p$mean_se_exp, sd(c(a, b)) / sqrt(55), tolerance = 1e-6)
  s <- .smry(p, "g")
  expect_equal(as.character(s$info_used_crude), "means_se")
  expect_false(is.na(s$es_crude))

  ir <- data.frame(study_id = c("S1", "S1"), pool_side = c("exp", "exp"),
                   n_cases_exp = c(20, 25), time_exp = c(500, 600), n_cases_nexp = 40, time_nexp = 1000,
                   n_exp = c(100, 120), n_nexp = 200)
  sp <- pool_arms(ir, study_id = "study_id", pool_side = "pool_side", method = "split", verbose = FALSE)
  expect_equal(sp$time_nexp, c(500, 500))
  expect_equal(sp$n_cases_nexp / sp$time_nexp, c(0.04, 0.04))
  si <- .smry(sp, "irr")
  expect_equal(si$es_crude, c(1, 25 / 600 / 0.04), tolerance = 1e-8)
})

# ---- extraction sheet ------------------------------------------------------------------------
test_that("every extraction-sheet column carries its own description, and the IRR sheet can produce an IRR", {
  sh <- data_extraction_sheet(measure = "dw", extension = "data.frame")
  # Re-pinned on 2026-11-02 (FX5, audit G-11): the within-group sheets offer the exposed
  # group's columns only, so the second group's baseline columns are checked on the d sheet
  shd <- data_extraction_sheet(measure = "d", extension = "data.frame")
  expect_match(shd[["mean_pre_nexp"]], "^mean of the non-experimental")
  expect_match(shd[["mean_pre_sd_nexp"]], "^standard deviation of the non-experimental")
  expect_match(shd[["mean_pre_se_nexp"]], "^standard error of the non-experimental")
  expect_false("mean_pre_nexp" %in% names(sh))
  expect_match(sh[["mean_pre_ci_lo_exp"]], "^lower bound .* experimental/exposed")
  expect_match(sh[["mean_pre_ci_up_exp"]], "^upper bound .* experimental/exposed")
  expect_match(sh[["mean_exp"]], "^mean of participants in the experimental")   # the natural dw sheet now carries the endpoint means
  sg <- data_extraction_sheet(measure = "g", extension = "data.frame")
  expect_match(sg[["ancova_mean_nexp"]], "^adjusted mean of participants in the non-experimental")
  expect_match(sg[["ancova_mean_sd_exp"]], "^adjusted standard deviation .* experimental/exposed")
  expect_match(sg[["ancova_mean_se_nexp"]], "^adjusted standard error .* non-experimental")
  expect_match(sg[["ancova_mean_ci_lo_exp"]], "^lower bound .* experimental/exposed")
  expect_match(sg[["ancova_mean_ci_up_nexp"]], "^upper bound .* non-experimental")
  # a generic scan: the arm named in the description matches the column suffix
  for (m in c("d", "g", "md", "or", "dw")) {
    x <- data_extraction_sheet(measure = m, extension = "data.frame")
    for (cn in names(x)) {
      desc <- x[[cn]]
      if (grepl("_nexp$", cn)) expect_true(grepl("non-exp|non exp", desc), info = paste(m, cn))
      if (grepl("_exp$", cn)) expect_false(grepl("non-exp|non exp", desc), info = paste(m, cn))
    }
  }
  irr <- data_extraction_sheet(measure = "irr", extension = "data.frame")
  expect_true(all(c("n_cases_exp", "n_cases_nexp") %in% names(irr)))
  row <- data.frame(n_cases_exp = 20, n_cases_nexp = 35, time_exp = 500, time_nexp = 500, n_exp = 100, n_nexp = 100)
  expect_equal(.smry(row, "irr")$es_crude, 20 / 35, tolerance = 1e-8)
})

# ---- .check_data(): reverse coding, NaN, Inf, labels ------------------------------------------------
test_that("reverse_* coded 1/0 or yes/no is honoured; NaN is missing; Inf is flagged; labels survive", {
  base <- data.frame(study_id = "S", n_exp = 20, n_nexp = 20, mean_exp = 5, mean_nexp = 4, mean_sd_exp = 1, mean_sd_nexp = 1)
  ref <- .smry(cbind(base, reverse_means = TRUE), "g")$es_crude
  expect_lt(ref, 0)
  expect_equal(.smry(cbind(base, reverse_means = 1), "g")$es_crude, ref)
  expect_equal(.smry(cbind(base, reverse_means = "yes"), "g")$es_crude, ref)
  expect_equal(.smry(cbind(base, reverse_means = "0"), "g")$es_crude, -ref)
  expect_warning(convert_df(cbind(base, reverse_means = "maybe"), measure = "g", verbose = FALSE),
                 "cannot be read as TRUE/FALSE")

  d <- data.frame(study_id = c("a", "b", "c"), mean_exp = c(10, 10, 12), mean_nexp = c(6, 6, 7),
                  mean_sd_pooled = sqrt(c(4, -1, 9)), n_exp = c(50, 50, 60), n_nexp = c(50, 50, 60))
  expect_no_error(s <- .smry(d, "g"))
  expect_true(is.na(s$es_crude[2])); expect_false(is.na(s$es_crude[3]))
  d$mean_sd_pooled[2] <- Inf
  s2 <- .smry(d, "g")
  expect_true(is.na(s2$es_crude[2]))
  expect_true(grepl("[INVALID] Non-finite input: 'mean_sd_pooled' = Inf", s2$flags_crude[2], fixed = TRUE))
  s3 <- .smry(d, "g", correct_inputs = FALSE)
  expect_true(grepl("Non-finite input", s3$flags_crude[2]))
  # a label that spells an infinity is a label
  lab <- data.frame(study_id = c("inf", "Infinity", "ok"), mean_exp = 10, mean_nexp = 6, mean_sd_pooled = 2,
                    n_exp = 50, n_nexp = 50)
  expect_equal(as.character(.smry(lab, "g")$study_id), c("inf", "Infinity", "ok"))
})

# ---- D2 ---------------------------------------------------------------------------------------
test_that("D2 keeps one normalisation scale per pool and normalises r by its true SE", {
  # every SE is the exact Katz SE of its own table; row 7 has a 100%-event control arm
  tabs <- list(c(90, 100, 92, 100), c(80, 100, 85, 100), c(70, 90, 72, 90), c(60, 80, 62, 80),
               c(29, 31, 26, 27), c(53, 55, 46, 47), c(56, 57, 54, 54))
  rows <- lapply(seq_along(tabs), function(i) {
    t <- tabs[[i]]; a <- t[1]; n1 <- t[2]; cc <- t[3]; n2 <- t[4]
    rr <- (a / n1) / (cc / n2); se <- sqrt(1 / a - 1 / n1 + 1 / cc - 1 / n2)
    data.frame(study_id = paste0("S", i), user_es_original_measure_crude = "rr", user_es_crude = rr,
               user_se_crude = se, n_exp = n1, n_nexp = n2, n_cases = a + cc)
  })
  s <- .smry(do.call(rbind, rows), "rr")
  expect_false(any(grepl("SE outlier", s$flags_crude)))

  set.seed(5)
  r <- c(runif(19, 0.66, 0.74), 0.92)
  dr <- data.frame(study_id = paste0("S", 1:20), pearson_r = r, n_sample = 150)
  sr <- .smry(dr, "r")
  expect_false(any(grepl("SE outlier", sr$flags_crude)))
  # a genuinely wrong r SE is still caught
  du <- data.frame(study_id = paste0("S", 1:20), user_es_original_measure_crude = "r", user_es_crude = r,
                   user_se_crude = (1 - r^2) / sqrt(149) * c(rep(1, 19), 0.15), n_sample = 150)
  expect_true(grepl("SE outlier", .smry(du, "r")$flags_crude[20]))
})

# ---- E-family -----------------------------------------------------------------------------------
test_that("E1/E3 skip arbitrary-unit measures and E2/E2b skip coincident estimates", {
  md <- data.frame(study_id = "S", mean_exp = 15230, mean_nexp = 14100, mean_sd_exp = 4200, mean_sd_nexp = 4100,
                   n_exp = 180, n_nexp = 175, md = 1134, md_se = 440.5)
  f <- .smry(md, "md")$flags_crude
  expect_false(grepl("High dispersion|Large min-max", f))
  nn <- data.frame(study_id = "S", n_cases_exp = 44, n_controls_exp = 456, n_cases_nexp = 50, n_controls_nexp = 450,
                   or = 0.86, logor_se = 0.20, baseline_risk = 0.10)
  expect_false(grepl("High dispersion|Large min-max", .smry(nn, "nnt")$flags_crude))
  # coincident point estimates with different variance conventions
  n1 <- 200; n2 <- 200; a <- 40; c0 <- 70
  or <- (a / (n1 - a)) / (c0 / (n2 - c0)); se <- sqrt(1 / a + 1 / (n1 - a) + 1 / c0 + 1 / (n2 - c0))
  rd <- data.frame(study_id = "S1", n_exp = n1, n_nexp = n2, n_cases_exp = a, n_controls_exp = n1 - a,
                   n_cases_nexp = c0, n_controls_nexp = n2 - c0, or = or, logor_se = se, baseline_risk = c0 / n2)
  expect_false(grepl("CI overlap", .smry(rd, "rd")$flags_crude))
  w <- data.frame(study_id = "S1", n_exp = 20, n_nexp = 200, mean_exp = 10, mean_sd_exp = 12, mean_nexp = 12,
                  mean_sd_nexp = 2, md = -2, md_sd = sqrt(((19) * 144 + 199 * 4) / 218))
  expect_false(grepl("CI overlap", .smry(w, "md")$flags_crude))
  # a genuine disagreement is still reported
  dis <- data.frame(study_id = "S", n_exp = 30, n_nexp = 30, mean_exp = 5, mean_nexp = 4, mean_sd_exp = 1,
                    mean_sd_nexp = 1, cohen_d = 3)
  expect_true(grepl("Large min-max|High dispersion", .smry(dis, "g")$flags_crude))
  # overlap is measure-name invariant for the ratios, and an infinite bound is unknown, not zero
  cells <- data.frame(study_id = "S", n_cases_exp = 40, n_controls_exp = 160, n_cases_nexp = 20,
                      n_controls_nexp = 180, or = 2.05, logor_se = 0.30)
  expect_equal(.smry(cells, "or")$overlap_min_max_crude, .smry(cells, "logor")$overlap_min_max_crude,
               tolerance = 1e-8)
  inf <- data.frame(study_id = "S1", n_exp = 0, n_nexp = 100, mean_exp = 10, mean_sd_exp = 3, mean_nexp = 12,
                    mean_sd_nexp = 3, md = -2, md_sd = 3)
  expect_false(grepl("Zero CI overlap", .smry(inf, "g")$flags_crude))
})

# ---- V44 -----------------------------------------------------------------------------------------
test_that("V44's arithmetic range check fires whatever the SE source", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = 0.85, n_sample = 100, n_items = 10,
                  n_response_categories = 5, scale_min = 1, scale_mean = c(26, 5),
                  cronbach_alpha_se = 0.02)
  s <- .smry(d, "alpha")
  expect_true(grepl("Scale mean outside its own range", s$flags_crude[2]))
  expect_false(grepl("Scale mean outside", s$flags_crude[1]))
})

# ---- sd_iv --------------------------------------------------------------------------------------
test_that("cor_to_smd = 'mathur' blanks a non-positive sd_iv instead of flipping the sign", {
  pos <- es_from_pearson_r(pearson_r = .4, n_sample = 100, sd_iv = 2, unit_increase_iv = 1, cor_to_smd = "mathur")
  neg <- es_from_pearson_r(pearson_r = .4, n_sample = 100, sd_iv = -2, unit_increase_iv = 1, cor_to_smd = "mathur")
  zer <- es_from_pearson_r(pearson_r = .4, n_sample = 100, sd_iv = 0, unit_increase_iv = 1, cor_to_smd = "mathur")
  expect_gt(pos$d, 0); expect_true(is.na(neg$d)); expect_true(is.na(zer$d))
  lb <- es_from_linreg_b_se(linreg_b = 2, linreg_b_se = .5, n_sample = 100, n_covariates = 1, sd_iv = -1.5,
                            unit_increase_iv = 1, cor_to_smd = "mathur")
  expect_true(is.na(lb$d))
  d <- data.frame(study_id = c("ok", "bad"), pearson_r = .4, n_sample = 100, sd_iv = c(2, -2), unit_increase_iv = 1)
  s <- .smry(d, "g", cor_to_smd = "mathur", correct_inputs = FALSE)
  expect_gt(s$es_crude[1], 0); expect_true(is.na(s$es_crude[2]))
})

# ---- compare_df ----------------------------------------------------------------------------------
test_that("compare_df() returns an empty result, not an error, when the sheets agree", {
  d <- data.frame(author = c("A", "B", "C"), year = c(2000, 2001, 2002), mean_exp = c(1.2, 2.5, 3.1), n_exp = c(10, 20, 30))
  for (o in c("wide", "long")) {
    expect_no_error(r <- suppressMessages(compare_df(d, d, ordering_columns = "author", output = o)))
    expect_equal(nrow(r), 0)
  }
  expect_message(compare_df(d, d, ordering_columns = "author", output = "wide"), "identical")
  d2 <- d; d2$mean_exp[2] <- 9
  r2 <- suppressMessages(compare_df(d, d2, ordering_columns = "author", output = "long"))
  expect_gt(nrow(r2), 0)
})

# ---- es_formulas -----------------------------------------------------------------------------------
test_that("es_formulas() evaluates yates_chisq, pool_sd and unit_type", {
  chi <- data.frame(study_id = "S", chisq = 4.2, n_cases = 40, n_exp = 50, n_sample = 100)
  fx <- suppressMessages(es_formulas(.quiet(convert_df(chi, measure = "or", verbose = FALSE)), verbose = FALSE))
  expect_true("yates_chisq" %in% fx$parameter)
  y <- fx[fx$parameter == "yates_chisq", ]
  expect_equal(nrow(y), 2)
  expect_true(abs(diff(y$es)) > 0.1)
  pp <- data.frame(study_id = "S", n_exp = 40, n_nexp = 40, mean_pre_exp = 10, mean_exp = 14, mean_pre_sd_exp = 4,
                   mean_sd_exp = 6, mean_pre_nexp = 10, mean_nexp = 11, mean_pre_sd_nexp = 4, mean_sd_nexp = 5,
                   r_pre_post_exp = .5, r_pre_post_nexp = .5)
  fp <- suppressMessages(es_formulas(.quiet(convert_df(pp, measure = "g", verbose = FALSE,
                                                       hierarchy = "means_sd_pre_post", es_selected = "hierarchy")),
                                     verbose = FALSE))
  expect_true("pool_sd" %in% fp$parameter)
  expect_true(any(fp$parameter == "pool_sd" & fp$is_active & fp$formula == "FALSE"))
})
