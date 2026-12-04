# The direction of a value entered by the user: reverse_user_es_crude / reverse_user_es_adj
# (2.0.2, asked by the maintainer on 2026-12-03, his answers in
# audit/2026-12-03-reverse-user/DECISIONS.md). A value printed the other way (a risk difference
# as exposed minus control, a d of the control group minus the treated one) was retyped with its
# sign changed. The flag reverses what the route returns, as the native reverse_* do: the sign of
# a difference, a correlation or a log measure (so 1/x for a ratio on its natural scale), 1 - p for
# a proportion, the interval [lo, up] turned to [f(up), f(lo)], the standard error unchanged. A
# reliability coefficient and a standard error of measurement have no direction: the flag is left
# without effect, with an [INFO] note and a route warning. A blank label follows the measure
# requested. pool_arms() is unchanged (the pin below). Every block fails on a6d0d89.
# Re-pinned on 2026-12-04 (wB-01 of the verification of that day, the maintainer's answer): a
# risk difference, an NNT, an odds ratio or a risk ratio is reversed BEFORE its conversion, so
# its conversions at a baseline risk give what the value typed in the package's direction gives
# (RR 1.5 for an RD of 0.10 exposed minus control beside baseline_risk = 0.2, where reversing the
# output gave 2.0); the other types keep the mirror of the output, the same thing for their
# conversions. The native reverse_* flags keep the reversal of the output (way (b)).
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))

# the estimate columns of a route's output (those with an _se), reliability measures aside
est_cols <- function(res) {
  e <- sub("_se$", "", grep("_se$", names(res), value = TRUE))
  setdiff(intersect(e, names(res)), c("alpha", "omega", "icc", "sem"))
}
mirror_ok <- function(a, b, prop_raw = FALSE, info = "") {
  n_flip <- 0L
  for (e in est_cols(a)) {
    f <- if (identical(e, "prop") && prop_raw) function(v) 1 - v else function(v) -v
    expect_equal(b[[e]], f(a[[e]]), tolerance = 1e-12, info = paste(info, e))
    expect_equal(b[[paste0(e, "_se")]], a[[paste0(e, "_se")]], tolerance = 1e-12, info = paste(info, e, "se"))
    lo <- paste0(e, "_ci_lo"); up <- paste0(e, "_ci_up")
    if (all(c(lo, up) %in% names(a))) {
      expect_equal(b[[lo]], f(a[[up]]), tolerance = 1e-12, info = paste(info, lo))
      expect_equal(b[[up]], f(a[[lo]]), tolerance = 1e-12, info = paste(info, up))
    }
    if (any(is.finite(a[[e]]) & a[[e]] != f(a[[e]]))) n_flip <- n_flip + 1L
  }
  n_flip
}

test_that("a value entered reversed gives the mirror of every estimate, kept or converted", {
  cases <- list(
    list(type = "d", es = .5, se = .2, m = "d"), list(type = "d", es = .5, se = .2, m = "r"),
    list(type = "d", es = .5, se = .2, m = "or"), list(type = "g", es = .4, se = .2, m = "g"),
    list(type = "md", es = 3, se = 1, m = "md"), list(type = "md", es = 3, se = 1, m = "g"),
    list(type = "r", es = .3, se = .1, m = "r"), list(type = "r", es = .3, se = .1, m = "d"),
    list(type = "z", es = .31, se = .1, m = "z"), list(type = "rd", es = .1, se = .04, m = "rd"),
    list(type = "rd", es = .1, se = .04, m = "nnt"), list(type = "nnt", es = 10, lo = 6, up = 25, m = "nnt"),
    list(type = "or", es = 2.5, lo = 1.2, up = 5.2, m = "or"), list(type = "or", es = 2.5, lo = 1.2, up = 5.2, m = "g"),
    list(type = "logor", es = log(2.5), se = .3, m = "or"), list(type = "rr", es = 1.8, lo = 1.1, up = 2.9, m = "rr"),
    list(type = "hr", es = .7, lo = .5, up = .98, m = "hr"), list(type = "irr", es = 1.5, lo = 1.1, up = 2, m = "irr"),
    list(type = "dw", es = .6, se = .15, m = "dw"), list(type = "mdw", es = 2, se = .5, m = "mdw"))
  binary <- c("or", "logor", "rr", "logrr", "rd", "nnt")
  for (cc in cases) {
    one <- function(rev, es = cc$es, lo = cc$lo, up = cc$up) q(es_from_user_crude(
      user_es_original_measure_crude = cc$type, user_es_crude = es,
      user_se_crude = if (is.null(cc$se)) NA else cc$se,
      user_ci_lo_crude = if (is.null(lo)) NA else lo, user_ci_up_crude = if (is.null(up)) NA else up,
      n_exp = 40, n_nexp = 40, n_sample = 80, baseline_risk = .3,
      user_es_target_measure_crude = cc$m, reverse_user_es_crude = rev))
    lab <- paste(cc$type, "->", cc$m)
    if (!cc$type %in% binary) {
      expect_gt(mirror_ok(one(FALSE), one(TRUE), info = lab), 0)
      next
    }
    # a binary value: what the value typed in the package's direction gives, every column
    f <- if (cc$type %in% c("or", "rr")) function(v) 1 / v else function(v) -v
    pk <- one(FALSE, es = f(cc$es), lo = if (is.null(cc$up)) NULL else f(cc$up),
              up = if (is.null(cc$lo)) NULL else f(cc$lo))
    b <- one(TRUE)
    for (e in est_cols(pk)) {
      for (v in paste0(e, c("", "_se", "_ci_lo", "_ci_up"))) {
        if (v %in% names(pk)) expect_equal(b[[v]], pk[[v]], tolerance = 1e-10, info = paste(lab, v))
      }
    }
    expect_true(any(is.finite(b[[est_cols(b)[1]]])), info = lab)
  }
  # the adjusted route reads its own flag
  a <- q(es_from_user_adj(user_es_original_measure_adj = "d", user_es_adj = .5, user_se_adj = .2,
                          n_exp = 40, n_nexp = 40, cov_outcome_r = .5, n_cov_ancova = 1,
                          user_es_target_measure_adj = "d", reverse_user_es_adj = FALSE))
  b <- q(es_from_user_adj(user_es_original_measure_adj = "d", user_es_adj = .5, user_se_adj = .2,
                          n_exp = 40, n_nexp = 40, cov_outcome_r = .5, n_cov_ancova = 1,
                          user_es_target_measure_adj = "d", reverse_user_es_adj = TRUE))
  expect_gt(mirror_ok(a, b, info = "adjusted d"), 0)
})

test_that("a ratio becomes 1/x, a proportion 1 - p, as the native flags give them", {
  # an odds ratio and its interval: the native es_from_or_ci() with reverse_or
  u <- q(es_from_user_crude(user_es_original_measure_crude = "or", user_es_crude = 2.5, user_ci_lo_crude = 1.2,
                            user_ci_up_crude = 5.2, baseline_risk = .3, n_exp = 40, n_nexp = 40,
                            user_es_target_measure_crude = "or", reverse_user_es_crude = TRUE))
  expect_equal(exp(u$logor), 1 / 2.5, tolerance = 1e-12)
  expect_equal(exp(c(u$logor_ci_lo, u$logor_ci_up)), 1 / c(5.2, 1.2), tolerance = 1e-12)
  nat <- q(es_from_or_ci(or = 2.5, or_ci_lo = 1.2, or_ci_up = 5.2, baseline_risk = .3, n_exp = 40,
                         n_nexp = 40, reverse_or = TRUE))
  expect_equal(u$logor, nat$logor, tolerance = 1e-10)
  # its risk difference and NNT at the baseline risk are those of the odds ratio 1/2.5 typed in the
  # package's direction (wB-01 of 2026-12-04): the native reverse_or reverses its output, which is
  # not the same thing at a baseline risk (way (b) of the maintainer, the 2.0.1 behaviour kept)
  pk <- q(es_from_or_ci(or = 1 / 2.5, or_ci_lo = 1 / 5.2, or_ci_up = 1 / 1.2, baseline_risk = .3,
                        n_exp = 40, n_nexp = 40))
  for (e in c("logor", "rd", "nnt")) expect_equal(u[[e]], pk[[e]], tolerance = 1e-10, info = e)
  expect_false(isTRUE(all.equal(u$rd, nat$rd)))
  # a risk difference: the native es_from_rd_se() with reverse_rd
  u <- q(es_from_user_crude(user_es_original_measure_crude = "rd", user_es_crude = -.1, user_se_crude = .04,
                            user_es_target_measure_crude = "rd", reverse_user_es_crude = TRUE))
  nat <- q(es_from_rd_se(rd = -.1, rd_se = .04, reverse_rd = TRUE))
  for (e in c("rd", "rd_se", "rd_ci_lo", "rd_ci_up", "nnt")) expect_equal(u[[e]], nat[[e]], tolerance = 1e-12, info = e)
  expect_equal(u$rd, .1)
  # a proportion: 1 - p, as reverse_prop gives it (a user proportion is passed on the raw scale only)
  a <- q(es_from_user_crude(user_es_original_measure_crude = "prop", user_es_crude = .3, user_se_crude = .05,
                            user_es_target_measure_crude = "prop", reverse_user_es_crude = FALSE))
  b <- q(es_from_user_crude(user_es_original_measure_crude = "prop", user_es_crude = .3, user_se_crude = .05,
                            user_es_target_measure_crude = "prop", reverse_user_es_crude = TRUE))
  expect_gt(mirror_ok(a, b, prop_raw = TRUE, info = "prop"), 0)
  expect_equal(b$prop, .7)
  nat <- q(es_from_prop_single_group(prop = .3, n_sample = 84, reverse_prop = TRUE))
  expect_equal(nat$prop, b$prop)
})

test_that("convert_df(): a risk difference printed exposed minus control comes back as typed the other way", {
  x <- data.frame(user_es_original_measure_crude = "rd", user_es_crude = c(-.10, .10),
                  user_se_crude = .04, n_exp = 50, n_nexp = 50, baseline_risk = .3,
                  reverse_user_es_crude = c(TRUE, FALSE))
  for (m in c("rd", "nnt")) {
    r <- q(summary(convert_df(x, measure = m, verbose = FALSE), flags = TRUE))
    for (cl in c("es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude")) {
      expect_equal(r[[cl]][1], r[[cl]][2], tolerance = 1e-12, info = paste(m, cl))
    }
    expect_equal(r$es_crude[1], if (m == "rd") .1 else 10, tolerance = 1e-12)
  }
  # the adjusted scope reads reverse_user_es_adj
  x <- data.frame(user_es_original_measure_adj = "or", user_es_adj = c(2, .5), user_se_adj = .3,
                  n_exp = 50, n_nexp = 50, reverse_user_es_adj = c(TRUE, FALSE))
  r <- q(summary(convert_df(x, measure = "or", verbose = FALSE), flags = TRUE))
  expect_equal(r$es_adjusted, c(.5, .5), tolerance = 1e-12)
  # the column given as text, as read from a spreadsheet
  x <- data.frame(user_es_original_measure_crude = "d", user_es_crude = .5, user_se_crude = .2,
                  n_exp = 40, n_nexp = 40, reverse_user_es_crude = c("yes", "no", "1", NA))
  r <- q(summary(convert_df(x, measure = "d", verbose = FALSE)))
  expect_equal(r$es_crude, c(-.5, .5, -.5, .5), tolerance = 1e-12)
})

test_that("a blank label follows the measure requested", {
  x <- data.frame(user_es_crude = c(.5, -.1), user_se_crude = c(.2, .04), n_exp = 40, n_nexp = 40,
                  reverse_user_es_crude = TRUE)
  r <- q(summary(convert_df(x[1, ], measure = "g", verbose = FALSE)))
  expect_lt(r$es_crude, 0)
  r <- q(summary(convert_df(x[2, ], measure = "rd", verbose = FALSE)))
  expect_equal(r$es_crude, .1, tolerance = 1e-12)
})

test_that("a reliability value keeps its value, with a note and a route warning, under its own measure only", {
  x <- data.frame(user_es_original_measure_crude = c("alpha", "alpha", NA), user_es_crude = .85,
                  user_se_crude = .03, n_sample = 100, reverse_user_es_crude = c(TRUE, FALSE, TRUE))
  w <- character(0)
  res <- withCallingHandlers(convert_df(x, measure = "alpha", alpha_to_es = "raw", verbose = FALSE),
                             warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
  r <- q(summary(res, flags = TRUE))
  expect_equal(r$es_crude, rep(.85, 3))
  expect_match(r$flags_crude[1], "[INFO] 'reverse_user_es_crude' is TRUE beside a value entered as 'alpha', and an alpha coefficient has no direction, so the flag is not applied", fixed = TRUE)
  expect_false(grepl("reverse_user_es_crude", r$flags_crude[2], fixed = TRUE))
  expect_match(r$flags_crude[3], "with no type entered, read as 'alpha'", fixed = TRUE)
  expect_true(any(grepl("'reverse_user_es_crude' has no effect on a reliability coefficient", w, fixed = TRUE)))
  expect_true(any(grepl("(rows 1, 3)", w, fixed = TRUE)))
  # under another measure the value gives nothing, and nothing is said about the flag
  w <- character(0)
  res <- withCallingHandlers(convert_df(x[1, ], measure = "rd", verbose = FALSE),
                             warning = function(cw) { w <<- c(w, conditionMessage(cw)); invokeRestart("muffleWarning") })
  r <- q(summary(res, flags = TRUE))
  expect_false(grepl("reverse_user_es_crude", r$flags_crude, fixed = TRUE))
  expect_false(any(grepl("reverse_user_es_crude", w, fixed = TRUE)))
})

test_that("the flag is read like the other logical arguments, and recycled", {
  r <- q(es_from_user_crude(user_es_original_measure_crude = "d", user_es_crude = c(.5, .5, .5), user_se_crude = .2,
                            user_es_target_measure_crude = "d", reverse_user_es_crude = c("yes", "no", "maybe")))
  expect_equal(r$d, c(-.5, .5, .5))
  expect_warning(es_from_user_crude(user_es_original_measure_crude = "d", user_es_crude = .5, user_se_crude = .2,
                                    user_es_target_measure_crude = "d", reverse_user_es_crude = "maybe"),
                 "'reverse_user_es_crude' value 'maybe' (row 1) is neither TRUE nor FALSE, so read as FALSE",
                 fixed = TRUE)
  r <- q(es_from_user_crude(user_es_original_measure_crude = "d", user_es_crude = c(.5, .3), user_se_crude = .2,
                            user_es_target_measure_crude = "d", reverse_user_es_crude = TRUE))
  expect_equal(r$d, c(-.5, -.3))
  expect_error(q(es_from_user_crude(user_es_original_measure_crude = "d", user_es_crude = c(.5, .3, .2),
                                    user_se_crude = .2, user_es_target_measure_crude = "d",
                                    reverse_user_es_crude = c(TRUE, FALSE))), "reverse_user_es_crude")
})

test_that("the checks after the computation read a reversed value in the direction the route returns it", {
  # B5 reads the NNT the route returns (re-pinned on 2026-12-04, wB-02): the value is reversed
  # before its conversion, so the user routes are not in the map of the native reversals
  expect_equal(.route_reversed(c("user_input_crude", "user_input_adj", "user_input_crude"),
                               data.frame(reverse_user_es_crude = c(TRUE, FALSE, FALSE),
                                          reverse_user_es_adj = c(FALSE, TRUE, NA)), 1:3),
               c(FALSE, FALSE, FALSE))
  # an NNT of 2 printed the other way is an NNH of 2, a risk of 0.8 among the exposed beside a
  # baseline risk of 0.3: possible (harm floor 1 / 0.7), so no B5; it was read as a benefit of 2
  # below the floor 1 / 0.3 and called [INVALID]
  x <- data.frame(user_es_original_measure_crude = "nnt", user_es_crude = 2, user_ci_lo_crude = 1.5,
                  user_ci_up_crude = 3, baseline_risk = .3, n_exp = 50, n_nexp = 50,
                  reverse_user_es_crude = TRUE)
  r <- q(summary(convert_df(x, measure = "nnt", verbose = FALSE), flags = TRUE))
  expect_equal(r$es_crude, -2)
  expect_false(grepl("Minimum possible NNT", r$flags_crude, fixed = TRUE))
  # beside a baseline risk of 0.7 the same NNH needs a risk of 1.2 among the exposed: [INVALID],
  # as the value typed in the package's direction (-2) gets it
  r <- q(summary(convert_df(transform(x, baseline_risk = .7), measure = "nnt", verbose = FALSE),
                 flags = TRUE))
  r0 <- q(summary(convert_df(transform(x, baseline_risk = .7, user_es_crude = -2, user_ci_lo_crude = -3,
                                       user_ci_up_crude = -1.5, reverse_user_es_crude = FALSE),
                             measure = "nnt", verbose = FALSE), flags = TRUE))
  expect_match(r$flags_crude, "[INVALID] Minimum possible NNT", fixed = TRUE)
  expect_match(r0$flags_crude, "[INVALID] Minimum possible NNT", fixed = TRUE)
  # the twin of an entered mean difference (the note of bA-02 is written only where a route gives
  # the value back): md 3 entered reversed beside means giving -3
  x <- data.frame(mean_exp = 10, mean_nexp = 13, mean_sd_exp = 2, mean_sd_nexp = 6, n_exp = 20, n_nexp = 60,
                  user_es_original_measure_crude = "md", user_es_crude = 3,
                  user_se_crude = .894, reverse_user_es_crude = TRUE)
  r <- q(summary(convert_df(x, measure = "g", verbose = FALSE), flags = TRUE))
  expect_match(r$flags_crude, "[INFO] Entered value converted to g = -0.8581, where means_sd gives -0.5594", fixed = TRUE)
  # an odds ratio printed 1.96 the other way beside its table (15/97 against 13/43, OR 0.5115): the
  # rounding box of that note moves the value as printed (1.96 +- 0.005), not its inverse (+- 0.0013),
  # and the r of the table is within 10% of what that box gives, so no note
  x <- data.frame(n_cases_exp = 15, n_controls_exp = 97, n_cases_nexp = 13, n_controls_nexp = 43,
                  user_es_original_measure_crude = "or", user_es_crude = 1.96, user_se_crude = .42,
                  reverse_user_es_crude = TRUE)
  r <- q(summary(convert_df(x, measure = "r", verbose = FALSE), flags = TRUE))
  expect_lt(r$es_crude, 0)
  expect_false(grepl("Entered value converted", r$flags_crude, fixed = TRUE))
  # a proportion at the bound of the counts: 1 entered reversed is the 0 events of the row, so the
  # two routes differ by the continuity correction alone and are not compared
  x <- data.frame(n_cases = 0, n_sample = 30, user_es_original_measure_crude = "prop",
                  user_es_crude = 1, user_ci_lo_crude = .884, user_ci_up_crude = 1, reverse_user_es_crude = TRUE)
  r <- q(summary(convert_df(x, measure = "prop", verbose = FALSE), flags = TRUE))
  expect_equal(r$es_crude, 0)
  expect_false(grepl("CI overlap", r$flags_crude))
})

test_that("pool_arms() leaves the flag as it is (the maintainer's answer 4)", {
  pa <- data.frame(study_id = c("S", "S"), pool_side = "exp", n_exp = c(20, 25), n_nexp = 40,
                   mean_exp = c(10, 11), mean_sd_exp = 2, mean_nexp = 9, mean_sd_nexp = 2,
                   user_es_original_measure_crude = "d", user_es_crude = c(.4, .5), user_se_crude = .2,
                   reverse_user_es_crude = c(TRUE, FALSE))
  # pooled: the value entered is a statistic of each comparison and is set to NA
  r <- q(pool_arms(pa, study_id = "study_id", pool_side = "pool_side", method = "pool"))
  expect_true(is.na(r$user_es_crude))
  expect_true("reverse_user_es_crude" %in% names(r))
  # split: each row keeps its value and its flag
  r <- q(pool_arms(pa, study_id = "study_id", pool_side = "pool_side", method = "split"))
  expect_equal(r$user_es_crude, c(.4, .5))
  expect_equal(r$reverse_user_es_crude, c(TRUE, FALSE))
  # and the comparison of each split row is reversed by its own flag
  s <- q(summary(convert_df(r, measure = "d", verbose = FALSE)))
  expect_equal(sign(s$es_crude), c(-1, 1))
})

test_that("the sheet offers the two columns", {
  for (sc in c("crude", "adj")) {
    sh <- q(data_extraction_sheet(measure = "d", type_of_measure = "natural", extension = "data.frame",
                                  verbose = FALSE))
    expect_true(paste0("reverse_user_es_", sc) %in% names(sh), info = sc)
  }
  chk <- .check_data(data.frame(user_es_crude = .5, reverse_user_es_crude = "yes", reverse_user_es_adj = "0"))
  expect_identical(chk$reverse_user_es_crude, TRUE)
  expect_identical(chk$reverse_user_es_adj, FALSE)
})
