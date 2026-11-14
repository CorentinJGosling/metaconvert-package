# Integration of the corrections of the audit of the diff 079b3b0..0e78fae (audit/2026-11-07b-diff-audit):
# the handoffs the main session routed between the correctors' files. Every block fails on
# tree_0e78fae (fix/run_test_tree.R pre) and passes on the corrected tree.

# summary() without its printed header
.sq_int <- function(res) {
  out <- NULL
  invisible(capture.output(out <- suppressMessages(suppressWarnings(summary(res)))))
  out
}

test_that("F3 parity handoff: a non-finite input gives what a missing one gives (proportion, 2x2 cell, regression coefficient)", {
  q <- function(expr) suppressWarnings(suppressMessages(expr))
  # n_sample = Inf gave the proportion with a standard error of 0 (an infinite weight)
  a <- q(es_from_prop_single_group(prop = 0.3, n_sample = Inf))
  b <- q(es_from_prop_single_group(prop = 0.3, n_sample = NA))
  expect_identical(is.na(a$prop_se), is.na(b$prop_se))
  expect_true(is.na(a$prop_se))
  # an infinite control cell gave a risk difference 16/Inf vs 15/60 with its SE
  a <- q(es_from_2x2(n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = Inf, n_controls_nexp = 45))
  b <- q(es_from_2x2(n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = NA, n_controls_nexp = 45))
  for (v in c("rd", "rd_se", "logor", "logor_se", "logrr", "logrr_se"))
    expect_identical(is.na(a[[v]]), is.na(b[[v]]), info = v)
  expect_true(is.na(a$rd_se))
  a <- q(es_from_2x2(n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 44, n_controls_nexp = Inf))
  expect_true(is.na(a$rd_se))
  # linreg_b = Inf only signed the t (sign(Inf) = 1): d with its SE
  a <- q(es_from_linreg_b_pval(linreg_b = Inf, linreg_b_pval = 0.03, n_sample = 100, n_covariates = 2,
                               n_exp = 50, n_nexp = 50))
  expect_true(is.na(a$d) && is.na(a$d_se))
})

test_that("H-F2-1: beside an empty group the Tier-1 message says that no margin is taken from its cells, and the OR row loses its conversions", {
  d <- data.frame(study_id = "s", or = 2, logor_se = 0.3, n_cases_exp = 0, n_controls_exp = 0,
                  n_cases_nexp = 8, n_controls_nexp = 22)
  res <- suppressWarnings(convert_df(d, measure = "rr", verbose = FALSE))
  iv <- attr(res, "input_validation")[[1]]
  expect_true(any(grepl("[INVALID] Empty group: 'n_cases_exp' = 0 and 'n_controls_exp' = 0", iv, fixed = TRUE)))
  expect_true(any(grepl("and no margin is taken from its cells", iv, fixed = TRUE)))
  # what the message says is what becomes of the row: no risk ratio from a table with an empty group
  expect_true(is.na(.sq_int(res)$es_crude))
})

test_that("I-3: one lower bound of a user ICC, the same in the input checks and in the route, under correct_inputs = FALSE", {
  # floors by hand: consistency -1/(k - 1); agreement (blank label too) -1/(k - 1 - k/n); never below -1
  grid <- expand.grid(k = c(2, 3, 5), n = c(10, 40), type = c("consistency", "agreement", NA),
                      stringsAsFactors = FALSE)
  for (i in seq_len(nrow(grid))) {
    k <- grid$k[i]; nn <- grid$n[i]; tp <- grid$type[i]
    fl <- if (identical(tp, "consistency")) -1 / (k - 1) else -1 / (k - 1 - k / nn)
    fl <- max(-1, fl)
    for (v in c(fl - 0.01, fl + 0.01)) {
      d <- data.frame(study_id = "a", user_es_original_measure_crude = "icc", user_es_crude = v,
                      user_se_crude = 0.1, n_sample = nn, n_measurements = k, icc_type = tp)
      res <- suppressWarnings(convert_df(d, measure = "icc", icc_to_es = "raw", correct_inputs = FALSE,
                                         verbose = FALSE))
      iv <- paste(attr(res, "input_validation")[[1]], collapse = " | ")
      es <- .sq_int(res)$es_crude
      info <- sprintf("k = %g, n = %g, type = %s, value = %.4f", k, nn, tp, v)
      below <- v < fl
      expect_identical(grepl("Out-of-range ICC", iv, fixed = TRUE), below, info = info)
      expect_identical(is.na(es), below, info = info)
    }
  }
})
