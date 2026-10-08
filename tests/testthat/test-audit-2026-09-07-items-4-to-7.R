# AUDIT-2026-09-07, fix plan items 4-7. Every assertion below fails on the pre-fix tree.
#
# 4. A logor / logrr / logirr / loghr entered with a log-scale CI containing a
#    non-positive bound lost its SE: the 2.0.1 guard against log(0) on a NATURAL-scale
#    ratio CI also matched the log-scale types, where a negative bound is ordinary.
# 5. or_to_rr = "metaumbrella_cases": n_nexp never closed the four margins (only n_exp
#    did), so a fully identified table was searched, or refused as "not identified"
#    when n_cases == n_controls; and n_cases + n_exp + n_nexp returned NA.
# 6. measure = "nnt": the first route with a point estimate won even with se = NA, so
#    an OR with a CI or a p-value, or an RR with an SE, came back with nnt_se = NA.
# 7. convert_df() normalised icc_type with warn = FALSE, so an unrecognised label
#    (psych::ICC()'s own, McGraw-Wong's, ...) was silently read as single-measures
#    agreement: an ICC(2,k) entered as 'Average_random_raters' was pooled un-stepped.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ...) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, ...)),
                               flags = TRUE)))
}

# ---- item 4 -------------------------------------------------------------------
test_that("a log-scale ratio CI with a non-positive bound keeps its SE; a natural-scale one does not", {
  se_ok <- (0.8 - (-0.2)) / (2 * qnorm(.975))
  for (typ in c("logor", "logrr", "logirr", "loghr")) {
    r <- .quiet(es_from_user_crude(user_es_original_measure_crude = typ, user_es_crude = 0.3,
                                   user_ci_lo_crude = -0.2, user_ci_up_crude = 0.8,
                                   user_es_target_measure_crude = typ))
    expect_equal(r[[paste0(typ, "_se")]], se_ok, tolerance = 1e-10, info = typ)
    a <- .quiet(es_from_user_adj(user_es_original_measure_adj = typ, user_es_adj = 0.3,
                                 user_ci_lo_adj = -0.2, user_ci_up_adj = 0.8,
                                 user_es_target_measure_adj = typ))
    expect_equal(a[[paste0(typ, "_se")]], se_ok, tolerance = 1e-10, info = paste("adj", typ))
  }
  # CI-only on the log scale
  co <- .quiet(es_from_user_crude(user_es_original_measure_crude = "logor",
                                  user_ci_lo_crude = -0.2, user_ci_up_crude = 0.8,
                                  user_es_target_measure_crude = "logor"))
  expect_equal(co$logor, 0.3); expect_equal(co$logor_se, se_ok, tolerance = 1e-10)
  # the natural-scale guard the 2.0.1 fix was written for still holds: a negative bound
  # gives no SE. A bound of exactly 0 is a printed 0.00 and is read from the upper half
  # of the interval (re-pinned on purpose, pre-release audit 2026-10-07).
  nat <- .quiet(es_from_user_crude(user_es_original_measure_crude = "or", user_es_crude = 2,
                                   user_ci_lo_crude = -0.5, user_ci_up_crude = 4.5,
                                   user_es_target_measure_crude = "logor"))
  expect_true(is.na(nat$logor_se))
  nat0 <- .quiet(es_from_user_crude(user_es_original_measure_crude = "or", user_es_crude = 2,
                                    user_ci_lo_crude = 0, user_ci_up_crude = 4.5,
                                    user_es_target_measure_crude = "logor"))
  expect_equal(nat0$logor_se, (log(4.5) - log(2)) / qnorm(.975), tolerance = 1e-12)
  # end to end
  d <- data.frame(study_id = c("spans_zero", "all_positive"), user_es_original_measure_crude = "logor",
                  user_es_crude = 0.5, user_ci_lo_crude = c(-0.2, 0.1), user_ci_up_crude = c(1.2, 1.5))
  s <- .smry(d, "or")
  expect_equal(s$se_crude, rep(1.4 / (2 * qnorm(.975)), 2), tolerance = 1e-10)
})

# ---- item 5 -------------------------------------------------------------------
test_that("or_to_rr = 'metaumbrella_cases': every three-margin entry solves the same table", {
  skip_if_not_installed("metafor")
  a <- 30; b <- 120; cc <- 15; d <- 35
  mf <- metafor::escalc(measure = "RR", ai = a, bi = b, ci = cc, di = d)
  or <- (a * d) / (b * cc); woolf <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
  forms <- list(
    list(n_cases = a + cc, n_controls = b + d, n_exp = a + b),
    list(n_cases = a + cc, n_controls = b + d, n_nexp = cc + d),
    list(n_cases = a + cc, n_exp = a + b, n_nexp = cc + d),
    list(n_controls = b + d, n_exp = a + b, n_nexp = cc + d)
  )
  for (k in c(1, 1.3, 2)) for (f in forms) {
    got <- .quiet(do.call(es_from_or_se, c(list(or = or, logor_se = k * woolf,
                                                or_to_rr = "metaumbrella_cases"), f)))
    expect_equal(got$logrr, as.numeric(mf$yi), tolerance = 1e-8,
                 info = paste(names(f), collapse = "+"))
    expect_equal(got$logrr_se, k * sqrt(as.numeric(mf$vi)), tolerance = 1e-8,
                 info = paste(names(f), collapse = "+"))
  }
  # tied case margin, closed by n_nexp: solved, silent, exact
  a <- 40; b <- 80; cc <- 60; d <- 20
  mf2 <- metafor::escalc(measure = "RR", ai = a, bi = b, ci = cc, di = d)
  or2 <- (a * d) / (b * cc); woolf2 <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
  expect_no_warning(t2 <- suppressMessages(
    es_from_or_se(or = or2, logor_se = woolf2, n_cases = a + cc, n_controls = b + d,
                  n_nexp = cc + d, or_to_rr = "metaumbrella_cases")))
  expect_equal(t2$logrr, as.numeric(mf2$yi), tolerance = 1e-8)
  # and through convert_df(measure = 'rr') both entry orders give one answer
  dd <- data.frame(study_id = c("gives_n_exp", "gives_n_nexp"), or = or2, logor_se = woolf2,
                   n_cases = a + cc, n_controls = b + d, n_exp = c(a + b, NA), n_nexp = c(NA, cc + d))
  s <- .smry(dd, "rr")
  expect_equal(s$es_crude[1], s$es_crude[2], tolerance = 1e-10)
  expect_equal(s$se_crude[1], s$se_crude[2], tolerance = 1e-10)
  expect_false(anyNA(s$es_crude))
})

# ---- item 6 -------------------------------------------------------------------
test_that("measure = 'nnt' carries an SE whenever some route can supply one", {
  or <- 2.43; lo <- 1.21; up <- 4.87
  base <- data.frame(study_id = c("or_ci", "or_pval", "rr_se"),
                     or = c(or, or, NA), or_ci_lo = c(lo, NA, NA), or_ci_up = c(up, NA, NA),
                     or_pval = c(NA, 2 * pnorm(-abs(log(or) / ((log(up) - log(lo)) / (2 * qnorm(.975))))), NA),
                     rr = c(NA, NA, 1.8), logrr_se = c(NA, NA, 0.25),
                     baseline_risk = 0.15, n_exp = 100, n_nexp = 100, n_cases = 60, n_controls = 140)
  s <- .smry(base, "nnt")
  expect_false(anyNA(s$es_crude))
  expect_false(anyNA(s$se_crude))
  expect_true(all(as.character(s$info_used_crude) %in% c("or_ci", "or_pval", "rr_se")))
  # the SE is the one the exact route computes
  ref <- .quiet(es_from_or_ci(or = or, or_ci_lo = lo, or_ci_up = up, baseline_risk = 0.15,
                              n_exp = 100, n_nexp = 100, n_cases = 60, n_controls = 140))
  expect_equal(s$es_crude[1], ref$nnt, tolerance = 1e-8)
  expect_equal(s$se_crude[1], ref$nnt_se, tolerance = 1e-8)
  # an SE-less NNT is still kept when nothing better exists (the documented exemption)
  bare <- data.frame(study_id = "bare", or = 2, baseline_risk = 0.2)
  sb <- .smry(bare, "nnt")
  expect_false(is.na(sb$es_crude)); expect_true(is.na(sb$se_crude))
})

# ---- item 7 -------------------------------------------------------------------
test_that("an unrecognised icc_type is flagged in convert_df(), and the common software labels are mapped", {
  d <- data.frame(study_id = c("s1", "s2", "s3", "s4", "s5"), icc = 0.9, n_sample = 50,
                  n_measurements = 3,
                  icc_type = c("Average_random_raters", "ICC(2,k)", "ICC(C,1)",
                               "Single_fixed_raters", "banana"))
  s <- .smry(d, "icc")
  stepped <- log(1 - 0.9 / (3 - 2 * 0.9))
  # psych's average-random label IS the ICC(2,k) entered on row 2
  expect_equal(s$es_crude[1], stepped, tolerance = 1e-10)
  expect_equal(s$es_crude[2], stepped, tolerance = 1e-10)
  # McGraw-Wong consistency and psych's fixed-raters label are consistency ICCs:
  # no agreement-only V31 note, and V43 sees the mix
  expect_false(grepl("agreement-type SE", s$flags_crude[3]))
  expect_false(grepl("agreement-type SE", s$flags_crude[4]))
  expect_true(any(grepl("mixes agreement and consistency|agreement.*consistency", s$flags_crude)))
  # the genuinely unknown label is named, not silently relabelled
  expect_true(grepl("[UNUSUAL] Unrecognised 'icc_type' value 'banana'", s$flags_crude[5], fixed = TRUE))
  expect_false(any(grepl("Unrecognised 'icc_type'", s$flags_crude[1:4])))
  # direct-route parity for the new labels
  expect_equal(.normalise_icc_type(c("Single_raters_absolute", "ICC(1)", "ICC(A,1)", "ICC(A,k)",
                                     "Average_fixed_raters", "ICC1k"), warn = FALSE),
               c("agreement", "agreement", "agreement", "agreement_average",
                 "consistency_average", "agreement_average"))
})
