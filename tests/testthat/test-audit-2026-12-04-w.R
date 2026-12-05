# The short round of the verification of 2.0.2 (audit/2026-12-04-verif-202/RAPPORT.md, ids "w"),
# with the maintainer's answers of 2026-12-04 (records in audit/2026-12-04-ronde-w/):
# - wB-01: a risk difference, an NNT, an odds ratio or a risk ratio entered with
#   reverse_user_es_crude / _adj is reversed before its conversion, so the conversions at a
#   baseline risk and the 2x2 tables rebuilt at the group sizes read the value in the package's
#   direction, with the precision of its printing (the windows of the reconstruction and the
#   snap of the exact solve read the values as printed, turned back);
# - wB-02: B5 and B6c read the value the route returns;
# - the native reverse_rd / reverse_or / reverse_rr keep the 2.0.1 calculation (way (b)), and the
#   sentence that sent an RD printed the other way to reverse_rd left the three RD pages;
# - wC-04: pool_arms() reads a pre-post correlation of 1 or -1 as missing in the composite r;
# - wB-03: an adjusted mean difference entered with its SE, beside a model without residual df,
#   gives no estimate, as the ancova_md columns.
# Every block fails on audit/2026-12-04-verif-202/tree_202 (= ff80ca4).
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
sm <- function(x, m, ...) q(summary(convert_df(x, measure = m, verbose = FALSE, ...), flags = TRUE))

test_that("wB-01: a risk difference printed exposed minus control, reversed, converts at the baseline risk", {
  # exposed 30 / 100, non-exposed 20 / 100: package rd = 0.2 - 0.3 = -0.10, RR 1.5, OR 1.714
  x <- data.frame(user_es_original_measure_crude = "rd", user_es_crude = 0.10, user_se_crude = 0.06,
                  baseline_risk = 0.2, n_exp = 100, n_nexp = 100, reverse_user_es_crude = TRUE)
  r <- sm(x, "rr")
  expect_equal(r$es_crude, 1.5, tolerance = 1e-9)
  expect_equal(r$se_crude, 0.06 / 0.3, tolerance = 1e-9)   # it was RR 2.0 with a log SE of 0.60
  expect_equal(sm(x, "or")$es_crude, (0.3 / 0.7) / (0.2 / 0.8), tolerance = 1e-9)
  expect_equal(sm(x, "rd")$es_crude, -0.10, tolerance = 1e-12)
  expect_equal(sm(x, "nnt")$es_crude, -10, tolerance = 1e-9)
  # the same value typed in the package's direction gives every number of the flagged row
  x0 <- transform(x, user_es_crude = -0.10, reverse_user_es_crude = FALSE)
  for (m in c("rr", "or", "rd", "nnt")) {
    a <- sm(x, m); b <- sm(x0, m)
    for (cl in c("es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude")) {
      expect_equal(a[[cl]], b[[cl]], tolerance = 1e-10, info = paste(m, cl))
    }
  }
  # the adjusted scope reads reverse_user_es_adj the same way
  xa <- data.frame(user_es_original_measure_adj = "rd", user_es_adj = 0.10, user_se_adj = 0.06,
                   baseline_risk = 0.2, n_exp = 100, n_nexp = 100, reverse_user_es_adj = TRUE)
  ra <- sm(xa, "rr")
  expect_equal(ra$es_adjusted, 1.5, tolerance = 1e-9)
  expect_equal(ra$se_adjusted, 0.2, tolerance = 1e-9)
  # a risk ratio printed non-exposed over exposed (0.667 for 1.5): the risk difference and the NNT
  # at the baseline risk, within the rounding of the printed value (it gave -0.0666 and -15)
  xr <- data.frame(user_es_original_measure_crude = "rr", user_es_crude = 0.667, user_ci_lo_crude = 0.45,
                   user_ci_up_crude = 0.99, baseline_risk = 0.2, n_exp = 100, n_nexp = 100,
                   reverse_user_es_crude = TRUE)
  expect_equal(sm(xr, "rd")$es_crude, -0.10, tolerance = 0.002)
  expect_equal(sm(xr, "nnt")$es_crude, -10, tolerance = 0.002)
})

test_that("wB-01: an odds ratio printed the other way rebuilds the 2x2 table of the package's direction", {
  # exposed 50 / 100, non-exposed 5 / 50 (OR 9, RR 5), the OR printed non-exposed over exposed with
  # its Woolf interval, the four margins entered: RR 5 (it gave 3.44)
  se9 <- sqrt(1 / 50 + 1 / 50 + 1 / 5 + 1 / 45)
  x <- data.frame(user_es_original_measure_crude = "or", user_es_crude = round(1 / 9, 3),
                  user_ci_lo_crude = round(exp(-log(9) - 1.96 * se9), 3),
                  user_ci_up_crude = round(exp(-log(9) + 1.96 * se9), 3),
                  n_exp = 100, n_nexp = 50, n_cases = 55, n_controls = 95, reverse_user_es_crude = TRUE)
  expect_equal(sm(x, "rr")$es_crude, 5, tolerance = 0.002)
  # equal arms and the four margins (exposed 30 / 100, non-exposed 20 / 100), the OR printed 0.58
  # [0.30, 1.12]: the exact solve snaps to the whole table on the value as printed (1/0.58 has the
  # decimals of a computed number and gave the fractional table of RR 1.5065)
  x <- data.frame(user_es_original_measure_crude = "or", user_es_crude = 0.58, user_ci_lo_crude = 0.30,
                  user_ci_up_crude = 1.12, n_exp = 100, n_nexp = 100, n_cases = 50, n_controls = 150,
                  reverse_user_es_crude = TRUE)
  expect_equal(sm(x, "rr")$es_crude, 1.5, tolerance = 1e-12)
  # no exact solve: the table is read on the windows of the values as printed, turned back.
  # Exposed 30 / 100, non-exposed 10 / 50 (OR 1.714, RR 1.5), the OR printed 0.58 [0.26, 1.32]
  base <- data.frame(user_es_original_measure_crude = "or", user_es_crude = 0.58, user_ci_lo_crude = 0.26,
                     user_ci_up_crude = 1.32, reverse_user_es_crude = TRUE)
  r <- sm(cbind(base, n_cases = 40, n_controls = 110), "rr", or_to_rr = "metaumbrella_cases")
  expect_equal(r$es_crude, 1.5, tolerance = 1e-9)
  r3 <- sm(cbind(transform(base, user_es_crude = 0.583, user_ci_lo_crude = 0.258, user_ci_up_crude = 1.317),
                 n_exp = 100, n_nexp = 50), "rr", or_to_rr = "metaumbrella_exp")
  expect_equal(r3$es_crude, 1.5, tolerance = 1e-9)
  # at two decimals the arms admit tables whose risk ratios differ by more than 10%: no ratio, and the
  # refusal is named, rather than a ratio of another table
  w <- character(0)
  cv <- withCallingHandlers(convert_df(cbind(base, n_exp = 100, n_nexp = 50), measure = "rr", verbose = FALSE,
                                       or_to_rr = "metaumbrella_exp"),
                            warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(is.na(q(summary(cv))$es_crude))
  expect_true(any(grepl("several 2x2 tables with these group sizes", w, fixed = TRUE)))
  # a risk ratio printed non-exposed over exposed, to an odds ratio through the table of the arms
  x <- data.frame(user_es_original_measure_crude = "rr", user_es_crude = 0.2, user_ci_lo_crude = 0.08,
                  user_ci_up_crude = 0.47, n_exp = 100, n_nexp = 50, n_cases = 55, n_controls = 95,
                  reverse_user_es_crude = TRUE)
  expect_equal(sm(x, "or")$es_crude, 9, tolerance = 1e-9)
})

test_that("the native reverse_rd keeps the calculation of 2.0.1, and its pages no longer prescribe it", {
  # way (b) of the maintainer: the flag reverses the output of the route (RR 2.0 beside baseline
  # risk 0.2 for an RD of 0.10 flagged); the pages no longer send an RD printed the other way to it
  r <- q(es_from_rd_se(rd = 0.10, rd_se = 0.06, baseline_risk = 0.2, reverse_rd = TRUE))
  expect_equal(exp(r$logrr), 2, tolerance = 1e-9)
  rd_dir <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "man")
  skip_if_not(dir.exists(rd_dir), "the help sources are not available on an installed package")
  for (f in c("es_from_rd_se.Rd", "es_from_rd_ci.Rd", "es_from_rd_pval.Rd")) {
    txt <- paste(readLines(file.path(rd_dir, f), warn = FALSE), collapse = " ")
    expect_false(grepl("printed the other way", txt, fixed = TRUE), info = f)
    expect_true(grepl("the risk of the non-exposed group minus that of", txt, fixed = TRUE), info = f)
  }
})

test_that("wB-02: B5 and B6c read the value the route returns", {
  # an RD of -0.30 printed exposed minus control beside a control risk of 0.20 is impossible (a risk
  # of -0.10 among the exposed): [INVALID] as when it is typed 0.30 in the package's direction
  x <- data.frame(user_es_original_measure_crude = "rd", user_es_crude = -0.30, user_se_crude = 0.05,
                  baseline_risk = 0.2, n_exp = 100, n_nexp = 100, reverse_user_es_crude = TRUE)
  x0 <- transform(x, user_es_crude = 0.30, reverse_user_es_crude = FALSE)
  r <- sm(x, "rd"); r0 <- sm(x0, "rd")
  expect_equal(r$es_crude, 0.30, tolerance = 1e-12)
  expect_match(r$flags_crude, "[INVALID] Risk difference beyond what the baseline risk allows", fixed = TRUE)
  expect_identical(r$flags_crude, r0$flags_crude)
  r <- sm(x, "nnt"); r0 <- sm(x0, "nnt")
  expect_match(r$flags_crude, "[INVALID] Minimum possible NNT = 5", fixed = TRUE)
  expect_identical(r$flags_crude, r0$flags_crude)
  # the user routes are not in the map of the native reversals
  expect_false(any(.route_reversed(c("user_input_crude", "user_input_adj"),
                                   data.frame(reverse_user_es_crude = TRUE, reverse_user_es_adj = TRUE), 1:2)))
})

test_that("wC-04: pool_arms() reads a pre-post correlation of 1 or -1 as missing in the composite r", {
  mk <- function(r1) data.frame(study_id = "T", pool_side = "exp", n_exp = c(30, 32), n_nexp = 34,
    mean_pre_exp = c(50, 51), mean_exp = c(44, 45), mean_pre_sd_exp = c(10, 11), mean_sd_exp = c(10.5, 11.5),
    mean_pre_nexp = 51, mean_nexp = 49, mean_pre_sd_nexp = 12, mean_sd_nexp = 12.5,
    r_pre_post_exp = c(r1, 0.6), r_pre_post_nexp = 0.6)
  pool <- function(r1) {
    w <- character(0)
    p <- withCallingHandlers(pool_arms(mk(r1), study_id = "study_id", pool_side = "pool_side", method = "pool"),
                             warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    list(p = p, w = w)
  }
  none <- pool(NA)
  se_none <- sm(none$p, "gw")$se_crude
  for (r1 in c(1, -1)) {
    a <- pool(r1)
    expect_true(is.na(a$p$r_pre_post_exp), info = paste(r1))
    expect_true(any(grepl("r_pre_post_exp", a$w, fixed = TRUE)), info = paste(r1))
    # the pooled row then takes the r_pre_post of convert_df(), as an arm without r gives it (at r = -1 the
    # composite r of -0.097 gave an SE of 0.1985)
    expect_equal(sm(a$p, "gw")$se_crude, se_none, tolerance = 1e-12, info = paste(r1))
  }
  # a correlation inside (-1, 1) is still composed
  expect_true(is.finite(pool(0.8)$p$r_pre_post_exp))
})

test_that("wB-03: an adjusted mean difference with its SE and no residual df gives no estimate", {
  u <- function(qq) data.frame(study_id = "S", user_es_original_measure_adj = "md", user_es_adj = 2,
                               user_se_adj = 0.8, n_exp = 50, n_nexp = 50, n_cov_ancova = qq, cov_outcome_r = 0.5)
  for (qq in c(98, 120)) {
    w <- character(0)
    cv <- withCallingHandlers(convert_df(u(qq), measure = "md", verbose = FALSE),
                              warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    s <- q(summary(cv, flags = TRUE))
    expect_true(is.na(s$es_adjusted), info = paste(qq))
    expect_match(s$flags_adjusted, "leaves no residual degrees of freedom", fixed = TRUE)
    expect_true(any(grepl("adjusted mean difference(s) give no estimate", w, fixed = TRUE)), info = paste(qq))
    expect_identical(attr(cv, "user_no_se")$reason[attr(cv, "user_no_se")$scope == "adjusted"], "no_residual_df")
    # as the native columns give none
    n <- sm(data.frame(study_id = "S", ancova_md = 2, ancova_md_se = 0.8, n_exp = 50, n_nexp = 50,
                       n_cov_ancova = qq, cov_outcome_r = 0.5), "md")
    expect_true(is.na(n$es_adjusted))
    # nor any standardized measure
    expect_true(is.na(sm(u(qq), "d")$es_adjusted))
  }
  # one residual df left: the md is kept, as on the native columns
  s <- sm(u(97), "md")
  expect_equal(s$es_adjusted, 2)
  expect_equal(s$se_adjusted, 0.8)
})
