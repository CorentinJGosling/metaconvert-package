# Fixes of the audit of the diff 079b3b0..0e78fae (audit/2026-11-07b-diff-audit), corrector F1:
# the user routes, Q6 (a value entered without a usable standard error) and the cohen_d /
# hedges_g / cohen_d_adj columns. Every block fails on tree_0e78fae and passes on the corrected
# tree. Expected values are computed here by hand from the published formulas (written beside
# each one), or read off a native column with the same inputs, never from the function fixed.
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
conv <- function(d, m, ...) q(convert_df(d, measure = m, verbose = FALSE, ...))
summ <- function(d, m, ...) q(summary(conv(d, m, ...), flags = TRUE))
iv <- function(d, m, ...) attr(conv(d, m, ...), "input_validation")
# Hedges' J by the gamma form
J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))

test_that("kA-01: a ratio of 0 or less entered on its natural scale gives no estimate, as an OR or an RR of 0 does", {
  for (ty in c("hr", "irr", "or", "rr")) for (v in c(0, -1)) {
    tg <- paste0("log", ty)
    w <- character(0)
    u <- withCallingHandlers(suppressMessages(es_from_user_crude(
      ty, v, 0.3, user_es_target_measure_crude = tg, n_exp = 20, n_nexp = 20)),
      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
    expect_true(is.na(u[[tg]]) && is.na(u[[paste0(tg, "_se")]]), info = paste(ty, v))
    expect_false(any(grepl("NaN", w)), info = paste(ty, v))
    expect_true(any(grepl("is above 0", w)), info = paste(ty, v))
  }
  # the adjusted route too, and an interval alone does not rebuild the value
  u <- q(es_from_user_adj("irr", 0, user_ci_lo_adj = 0.5, user_ci_up_adj = 2,
                          user_es_target_measure_adj = "logirr"))
  expect_true(is.na(u$logirr))
  # a positive HR still gives its log
  u <- q(es_from_user_crude("hr", 2, 0.3, user_es_target_measure_crude = "loghr"))
  expect_equal(c(u$loghr, u$loghr_se), c(log(2), 0.3))
  # through convert_df(correct_inputs = FALSE), where the input checks keep the value: an HR of
  # 0 is not pooled at 0 any more, the HR of 1.5 beside it is
  d <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "hr",
                  user_es_crude = c(0, 1.5), user_se_crude = 0.3, n_exp = 20, n_nexp = 20)
  s <- summ(d, "hr", correct_inputs = FALSE)
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], 1.5)
})

test_that("kA-03: the d of an adjusted g, and the g of an adjusted d, do not depend on whether the SE is entered", {
  # Borenstein (2009, p. 229): the df of J are n1 + n2 - 2 - q; N = 20, q = 4 -> J(14)
  d <- data.frame(study_id = c("with_se", "no_se"), user_es_original_measure_adj = "g",
                  user_es_adj = 0.5, user_se_adj = c(0.30, NA), n_exp = 10, n_nexp = 10,
                  cov_outcome_r = 0.5, n_cov_ancova = 4)
  s <- summ(d, "d")
  expect_equal(s$es_adjusted, rep(0.5 / J(14), 2), tolerance = 1e-9)
  expect_equal(s$se_adjusted[1], 0.30 / J(14), tolerance = 1e-9)
  # the reverse: an adjusted d with its SE under g is d J(14), as cohen_d_adj gives it
  d$user_es_original_measure_adj <- "d"
  s <- summ(d, "g")
  expect_equal(s$es_adjusted, rep(0.5 * J(14), 2), tolerance = 1e-9)
  expect_equal(s$se_adjusted[1], 0.30 * J(14), tolerance = 1e-9)
  # a blank covariate count is 0: the crude J(18)
  u <- q(es_from_user_adj("g", 0.5, 0.3, n_exp = 10, n_nexp = 10, user_es_target_measure_adj = "d"))
  expect_equal(u$d, 0.5 / J(18), tolerance = 1e-12)
})

test_that("kA-04: a value passed through with its SE and one bound gets the Wald interval of its SE", {
  # 0.5 -/+ 1.959964 x 0.1 = [0.3040, 0.6960]
  wald <- 0.5 + c(-1, 1) * qnorm(.975) * 0.1
  d <- data.frame(study_id = "a", user_es_original_measure_crude = NA, user_es_crude = 0.5,
                  user_se_crude = 0.1, user_ci_lo_crude = 0.2, n_exp = 20, n_nexp = 20)
  s <- summ(d, "md")
  expect_equal(c(s$es_ci_lo_crude, s$es_ci_up_crude), wald, tolerance = 1e-9)
  expect_false(grepl("CI width inconsistent", s$flags_crude))
  # the upper bound alone, a proportion and an alpha on the raw scale, both scopes
  for (tg in c("md", "prop", "alpha")) {
    u <- q(es_from_user_crude(NA, 0.5, 0.1, user_ci_up_crude = 0.9, user_es_target_measure_crude = tg,
                              alpha_to_es = "raw"))
    expect_equal(c(u[[paste0(tg, "_ci_lo")]], u[[paste0(tg, "_ci_up")]]), wald, tolerance = 1e-12, info = tg)
    u <- q(es_from_user_adj(NA, 0.5, 0.1, user_ci_lo_adj = 0.2, user_es_target_measure_adj = tg,
                            alpha_to_es = "raw"))
    expect_equal(c(u[[paste0(tg, "_ci_lo")]], u[[paste0(tg, "_ci_up")]]), wald, tolerance = 1e-12, info = tg)
  }
  # both bounds entered are still handed back
  u <- q(es_from_user_crude(NA, 0.5, 0.1, 0.2, 0.9, user_es_target_measure_crude = "md"))
  expect_equal(c(u$md_ci_lo, u$md_ci_up), c(0.2, 0.9))
})

test_that("kA-05: the route warning names the true cause of a missing adjusted estimate", {
  w <- capture_warnings(suppressMessages(es_from_user_adj(
    "d", 0.5, n_exp = 20, n_nexp = 20, cov_outcome_r = 0.5, n_cov_ancova = 38,
    user_es_target_measure_adj = "d")))
  expect_false(any(grepl("needs 'cov_outcome_r'", w)))
  expect_true(any(grepl("leaves no residual degrees of freedom", w)))
  w <- capture_warnings(suppressMessages(es_from_user_adj(
    "d", 0.5, n_exp = 20, n_nexp = 20, cov_outcome_r = 0.5, n_cov_ancova = -2,
    user_es_target_measure_adj = "d")))
  expect_false(any(grepl("needs 'cov_outcome_r'", w)))
  expect_true(any(grepl("is negative", w)))
  # without cov_outcome_r the message stays the one of the covariate correlation
  w <- capture_warnings(suppressMessages(es_from_user_adj(
    "d", 0.5, n_exp = 20, n_nexp = 20, user_es_target_measure_adj = "d")))
  expect_true(any(grepl("needs 'cov_outcome_r'", w)))
  # through convert_df(), the cause is also in the adjusted flags
  d <- data.frame(study_id = "a", user_es_original_measure_adj = "d", user_es_adj = 0.5,
                  n_exp = 20, n_nexp = 20, cov_outcome_r = 0.5, n_cov_ancova = 38)
  s <- summ(d, "d")
  expect_true(is.na(s$es_adjusted))
  expect_match(s$flags_adjusted, "'n_cov_ancova' = 38 leaves no residual degrees of freedom", fixed = TRUE)
})

test_that("kA-06 (QB): an adjusted r or z without an SE, with n_cov_ancova, takes the variance of a partial correlation", {
  # van Aert & Goos (2023): var(z) = 1/(N - 3 - q); N = 20, q = 5 -> 1/sqrt(12)
  d <- data.frame(study_id = "a", user_es_original_measure_adj = "r", user_es_adj = 0.3,
                  n_sample = 20, n_cov_ancova = 5)
  s <- summ(d, "z")
  expect_equal(s$es_adjusted, atanh(0.3), tolerance = 1e-9)
  expect_equal(s$se_adjusted, 1 / sqrt(12), tolerance = 1e-9)
  s <- summ(d, "r")
  # the r with the SE of eq. 5 of van Aert & Goos, (1 - r^2)/sqrt(N - q - 2), as the native rp
  # column (maintainer's answer QJ1 = A of 2026-11-16, audit jA-07; it was the delta image of
  # the z, (1 - r^2)/sqrt(12)), its interval the back-transformed z interval
  expect_equal(s$se_adjusted, (1 - 0.09) / sqrt(13), tolerance = 1e-9)
  expect_equal(c(s$es_ci_lo_adjusted, s$es_ci_up_adjusted),
               tanh(atanh(0.3) + c(-1, 1) * qnorm(.975) / sqrt(12)), tolerance = 1e-9)
  # a z entered as such: the same variance
  dz <- d; dz$user_es_original_measure_adj <- "z"; dz$user_es_adj <- 0.31
  expect_equal(summ(dz, "z")$se_adjusted, 1 / sqrt(12), tolerance = 1e-9)
  # Mathur's d on the same variance of z: |c| / sqrt(1 - r^2) sqrt(var_z + r^2 / (2 (N - 1))),
  # c = unit_increase_iv / sd_iv = 0.5
  dm <- cbind(d, unit_increase_iv = 1, sd_iv = 2)
  s <- summ(dm, "d", cor_to_smd = "mathur")
  expect_equal(s$es_adjusted, 0.3 * 0.5 / sqrt(1 - 0.09), tolerance = 1e-9)
  expect_equal(s$se_adjusted, 0.5 / sqrt(1 - 0.09) * sqrt(1 / 12 + 0.09 / (2 * 19)), tolerance = 1e-9)
  # without n_cov_ancova (q = 0, convert_df() fills it): the pearson_r column, 1/sqrt(N - 3)
  d0 <- d[, c("study_id", "user_es_original_measure_adj", "user_es_adj", "n_sample")]
  expect_equal(summ(d0, "z")$se_adjusted, 1 / sqrt(17), tolerance = 1e-9)
  # no degrees of freedom left (N - 3 - q = 0): no estimate, said by the note
  d17 <- d; d17$n_cov_ancova <- 17
  s <- summ(d17, "z")
  expect_true(is.na(s$se_adjusted))
  expect_match(s$flags_adjusted, "leaves no degrees of freedom for the variance of a partial correlation",
               fixed = TRUE)
  # the note names the partial correlation
  expect_match(iv(d, "z"), "as for a partial correlation", fixed = TRUE)
})

test_that("kA-07: a value with an empty label under nnt, r and rp has its interval read as a typed value's", {
  # Altman (1998): NNT 10 [6, 30] is RD 0.1 [1/30, 1/6]; SE = (1/6 - 1/30) / 3.92 x 10^2
  d <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = NA,
                  user_es_crude = c(10, NA), user_ci_lo_crude = 6, user_ci_up_crude = 30)
  s <- summ(d, "nnt")
  expect_equal(s$se_crude[1], (1 / 6 - 1 / 30) / (2 * qnorm(.975)) * 100, tolerance = 1e-6)
  # the interval alone: 2 / (1/6 + 1/30) = 10
  expect_equal(s$es_crude[2], 2 / (1 / 6 + 1 / 30), tolerance = 1e-9)
  # r 0.9 [0.80, 0.95]: the SE read on Fisher's z, (atanh(.95) - atanh(.80)) / 3.92 x (1 - .81)
  se_r <- (atanh(0.95) - atanh(0.80)) / (2 * qnorm(.975)) * (1 - 0.81)
  for (m in c("r", "rp")) {
    d <- data.frame(study_id = "a", user_es_original_measure_crude = NA, user_es_crude = 0.9,
                    user_ci_lo_crude = 0.80, user_ci_up_crude = 0.95, n_sample = 50)
    expect_equal(summ(d, m)$se_crude, se_r, tolerance = 1e-6, info = m)
    u <- q(es_from_user_adj(NA, 0.9, user_ci_lo_adj = 0.8, user_ci_up_adj = 0.95,
                            user_es_target_measure_adj = m))
    expect_equal(u[[paste0(m, "_se")]], se_r, tolerance = 1e-12, info = m)
  }
})

test_that("kA-09: a g whose sizes leave n_exp + n_nexp - 2 at 1 or less gives no d, as the hedges_g column", {
  d <- data.frame(study_id = c("user", "native"), user_es_original_measure_crude = c("g", NA),
                  user_es_crude = c(0.5, NA), hedges_g = c(NA, 0.5), n_exp = 1, n_nexp = 1)
  for (m in c("d", "r", "or")) expect_true(all(is.na(summ(d, m)$es_crude)), info = m)
  # with an SE: no d either, and the route says so; the g itself is kept
  expect_warning(u <- suppressMessages(es_from_user_crude(
    "g", 0.5, 0.9, n_exp = 1, n_nexp = 2, user_es_target_measure_crude = "d")),
    "Hedges' correction is undefined")
  expect_true(is.na(u$d))
  expect_equal(c(u$g, u$g_se), c(0.5, 0.9))
  # the adjusted scope: N - 2 - q = 1
  u <- q(es_from_user_adj("g", 0.5, 0.3, n_exp = 10, n_nexp = 10, n_cov_ancova = 17,
                          user_es_target_measure_adj = "d"))
  expect_true(is.na(u$d))
  # no size at all: no correction is identified, so the g gives no d either (maintainer's answer
  # QJ3 = A of 2026-11-16, audit jD-12; the value went in as it stands, J = 1)
  u <- q(es_from_user_crude("g", 0.5, 0.3, user_es_target_measure_crude = "d"))
  expect_true(all(is.na(c(u$d, u$d_se))))
  expect_equal(c(u$g, u$g_se), c(0.5, 0.3))
})

test_that("kA-10: the help of the two user routes says when a value with an empty type is passed through unchanged", {
  # the roxygen source of the package loaded (system.file() is the source tree under
  # pkgload; an installed package has no R/ sources, and the block is skipped)
  path <- system.file("R", "es_from_USER.R", package = "metaConvert")
  skip_if(!nzchar(path), "no R sources in an installed package")
  src <- readLines(path)
  rox <- paste(sub("^#' ?", "", src[grepl("^#'", src)]), collapse = " ")
  rox <- gsub("\\s+", " ", rox)
  expect_false(grepl("A value with an empty type is passed through unchanged, as a value of the measure requested",
                     rox, fixed = TRUE))
  expect_false(grepl("and a value with an empty type, is passed through unchanged, value and variance", rox,
                     fixed = TRUE))
  # re-pinned 2026-11-14: the help pages were rewritten. The three cases are listed once, in
  # the Details of es_from_user_crude() ("Value with an empty type"), and es_from_user_adj()
  # says it reads the type as es_from_user_crude() does
  one <- function(p) lengths(regmatches(rox, gregexpr(p, rox, fixed = TRUE)))
  # re-pinned on 2026-12-03 (the help pages in the maintainer's style): "is taken as", "is taken on the scale"
  expect_equal(one(paste("A value with an empty type is taken as a value of the measure requested and",
                         "checked against the range of that measure")), 1L)
  expect_equal(one(paste("Under nnt, r and rp, its interval is taken on the scale of a risk difference (nnt)",
                         "or of Fisher's z (r, rp)")), 1L)
  expect_equal(one("Under the other measures, it is passed through unchanged"), 1L)
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06): "is handled as in"
  expect_equal(one("The type of the value is handled as in [es_from_user_crude()]"), 1L)
})

test_that("kB-06 (I-3): a user ICC below V41's floor gives no estimate under correct_inputs = FALSE, as the icc column", {
  # consistency, k = 3: floor -1/(k - 1) = -0.5
  d <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "icc", user_es_crude = c(-0.6, -0.4),
                  user_se_crude = 0.1, n_sample = 50, n_measurements = 3, icc_type = "consistency")
  s <- summ(d, "icc", icc_to_es = "raw", correct_inputs = FALSE)
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], -0.4)
  # agreement (blank type), k = 3, n = 50: floor -1/(3 - 1 - 3/50) = -0.515464
  d <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "icc", user_es_crude = c(-0.52, -0.51),
                  user_se_crude = 0.1, n_sample = 50, n_measurements = 3)
  s <- summ(d, "icc", icc_to_es = "raw", correct_inputs = FALSE)
  expect_true(is.na(s$es_crude[1]))
  expect_equal(s$es_crude[2], -0.51)
  # k = 2: the agreement floor -1/(1 - 2/n) lies below -1, so the bound is -1
  expect_equal(metaConvert:::.user_icc_floor(2, 50, NA), -1)
  expect_equal(metaConvert:::.user_icc_floor(3, 50, "consistency"), -0.5)
  expect_equal(metaConvert:::.user_icc_floor(3, NA, "agreement"), -1)
  # a direct call is refused with the warning on the range
  expect_warning(u <- suppressMessages(es_from_user_crude(
    "icc", -0.6, 0.1, user_es_target_measure_crude = "icc", icc_to_es = "raw", n_sample = 50,
    n_measurements = 3, icc_type = "consistency")), "ICC")
  expect_true(is.na(u$icc))
})

test_that("kD-01: under dw and gw a value with an empty type entered with its SE or interval gives its estimate", {
  for (m in c("dw", "gw")) {
    d <- data.frame(study_id = "a", user_es_crude = 0.4, user_se_crude = 0.15,
                    user_es_original_measure_crude = "", n_exp = 20)
    s <- summ(d, m)
    expect_equal(c(s$es_crude, s$se_crude), c(0.4, 0.15), info = m)
    # the interval alone: SE = width / (2 x 1.96)
    d <- data.frame(study_id = "a", user_ci_lo_crude = 0.106, user_ci_up_crude = 0.694,
                    user_es_crude = 0.4, user_es_original_measure_crude = NA, n_exp = 20)
    s <- summ(d, m)
    expect_equal(s$se_crude, 0.588 / (2 * qnorm(.975)), tolerance = 1e-6, info = m)
  }
})

test_that("kD-11: under dw a g, and under gw a d, give no estimate, as the help says; a d under dw and a g under gw do", {
  base <- data.frame(study_id = "a", user_es_crude = 0.4, user_se_crude = 0.15, n_exp = 20, n_nexp = 20)
  for (cs in list(c("g", "dw"), c("d", "gw"))) {
    d <- base; d$user_es_original_measure_crude <- cs[1]
    expect_true(is.na(summ(d, cs[2])$es_crude), info = paste(cs, collapse = " under "))
    d$n_nexp <- NULL
    expect_true(is.na(summ(d, cs[2])$es_crude), info = paste(cs, collapse = " under "))
  }
  for (cs in list(c("d", "dw"), c("g", "gw"))) {
    d <- base; d$user_es_original_measure_crude <- cs[1]
    expect_equal(unlist(summ(d, cs[2])[, c("es_crude", "se_crude")], use.names = FALSE), c(0.4, 0.15),
                 info = paste(cs, collapse = " under "))
  }
  # an r gives no within-group effect either
  d <- base; d$user_es_original_measure_crude <- "r"; d$user_es_crude <- 0.3; d$user_se_crude <- 0.1
  expect_true(is.na(summ(d, "dw")$es_crude))
})

test_that("kM-01 (QA, I-2): the cohen_d, hedges_g and cohen_d_adj columns read n_sample as the user value without an SE", {
  # sqrt(1/n1 + 1/n2 + d^2 / (2N)): 40 / 60, and 50 / 50 for n_sample = 100 alone
  se_4060 <- sqrt(1 / 40 + 1 / 60 + 0.45^2 / 200)
  se_5050 <- sqrt(1 / 50 + 1 / 50 + 0.45^2 / 200)
  expect_equal(es_from_cohen_d(0.45, n_exp = 40, n_sample = 100)$d_se, se_4060, tolerance = 1e-12)
  expect_equal(es_from_cohen_d(0.45, n_nexp = 60, n_sample = 100)$d_se, se_4060, tolerance = 1e-12)
  expect_equal(es_from_cohen_d(0.45, n_sample = 100)$d_se, se_5050, tolerance = 1e-12)
  # hedges_g: d = g / J(98), g_se = J(98) x sqrt(1/50 + 1/50 + d^2 / 200)
  expect_equal(es_from_hedges_g(0.45, n_sample = 100)$g_se,
               J(98) * sqrt(1 / 50 + 1 / 50 + (0.45 / J(98))^2 / 200), tolerance = 1e-12)
  # cohen_d_adj, R = 0.5, q = 2: sqrt((1/50 + 1/50)(1 - 0.25) + d^2 / 200)
  expect_equal(es_from_cohen_d_adj(0.45, n_cov_ancova = 2, cov_outcome_r = 0.5, n_sample = 100)$d_se,
               sqrt((2 / 50) * 0.75 + 0.45^2 / 200), tolerance = 1e-12)
  # an arm derived at 0 or less gives no SE
  expect_true(is.na(es_from_cohen_d(0.45, n_exp = 100, n_sample = 100)$d_se))
  # through convert_df(): the column and the user value give the same SE
  d <- data.frame(study_id = c("col", "user"), cohen_d = c(0.45, NA),
                  user_es_original_measure_crude = c(NA, "d"), user_es_crude = c(NA, 0.45),
                  n_exp = 40, n_sample = 100)
  s <- summ(d, "d")
  expect_equal(s$se_crude, rep(se_4060, 2), tolerance = 1e-6)
})

test_that("kB-01: the Q6 note is written only where the route computed an SE, after the input checks clear the sizes", {
  # n_exp 60 > n_sample 50: both set to missing, n_nexp 40 alone gives no SE
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.5,
                  n_exp = 60, n_nexp = 40, n_sample = 50)
  o <- conv(d, "d")
  expect_true(is.na(q(summary(o))$se_crude))
  expect_false(grepl("has neither a usable standard error", attr(o, "input_validation")))
  # an unreadable formula cell: no estimate, no note, the record says why
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.5,
                  n_exp = 40, n_nexp = 60, smd_to_cor = "foo")
  o <- conv(d, "r")
  expect_false(grepl("SE computed", attr(o, "input_validation")))
  expect_identical(attr(o, "user_no_se")$reason, "method_cell")
})

test_that("kB-02: the note follows the pair (type, measure): a d at 1 / 1 under d gets it, a d at 1 / 2 under g does not", {
  # sqrt(1/1 + 1/1 + 0.25 / 4) = 1.4361, as the cohen_d column gives it
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.5, n_exp = 1, n_nexp = 1)
  s <- summ(d, "d")
  expect_equal(s$se_crude, sqrt(2 + 0.25 / 4), tolerance = 1e-6)
  expect_match(s$flags_crude, "SE computed from the group sizes", fixed = TRUE)
  d$n_nexp <- 2
  s <- summ(d, "g")
  expect_true(is.na(s$se_crude))
  expect_false(grepl("SE computed", s$flags_crude, fixed = TRUE))
  expect_match(s$flags_crude, "Hedges' correction is undefined", fixed = TRUE)
})

test_that("kB-07: the note of a g names the hedges_g column, not the formula of a d", {
  d <- data.frame(study_id = "a", user_es_original_measure_crude = "g", user_es_crude = 0.5, n_exp = 10, n_nexp = 10)
  s <- summ(d, "g")
  # the SE of hedges_g: J(18) x sqrt(1/10 + 1/10 + d^2 / 40), d = g / J(18)
  expect_equal(s$se_crude, J(18) * sqrt(0.2 + (0.5 / J(18))^2 / 40), tolerance = 1e-6)
  expect_match(s$flags_crude, "as for 'hedges_g'", fixed = TRUE)
  expect_false(grepl("as for 'cohen_d'", s$flags_crude, fixed = TRUE))
  expect_false(grepl("d^2/(2N)", s$flags_crude, fixed = TRUE))
  # a d keeps its formula
  d$user_es_original_measure_crude <- "d"
  expect_match(summ(d, "d")$flags_crude, "(sqrt(1/n_exp + 1/n_nexp + d^2/(2N)), as for 'cohen_d')", fixed = TRUE)
})

test_that("kM-02: no 'SE computed' note on an r without the inputs Mathur's d needs, which gives no d", {
  d <- data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "r",
                  n_sample = 100, cor_to_smd = "mathur")
  for (m in c("d", "g", "or")) {
    o <- conv(d, m)
    expect_true(is.na(q(summary(o))$es_crude), info = m)
    expect_false(grepl("SE computed from n_sample", attr(o, "input_validation")), info = m)
    expect_match(attr(o, "input_validation"), "'unit_increase_iv' and 'sd_iv'", fixed = TRUE)
  }
  # unit_type = "sd": unit_increase_iv alone
  d$unit_type <- "sd"
  expect_match(iv(d, "d"), "needs 'unit_increase_iv', as for 'pearson_r'", fixed = TRUE)
  # under r the row has its estimate, and the note
  expect_match(iv(d, "r"), "SE computed from n_sample", fixed = TRUE)
})

test_that("kM-03: an adjusted d without an SE nor cov_outcome_r says, in the flags, that it gives no estimate and why", {
  d <- data.frame(study_id = "a", user_es_adj = 0.45, user_es_original_measure_adj = "d", n_exp = 40, n_nexp = 60)
  for (m in c("d", "or")) {
    s <- summ(d, m)
    expect_true(is.na(s$es_adjusted), info = m)
    expect_match(s$flags_adjusted, paste0("[INFO] 'user_es_adj' entered as 'd' has neither a usable standard error ",
                                          "nor a usable confidence interval, so it gives no effect size"), fixed = TRUE)
    expect_match(s$flags_adjusted, "needs 'cov_outcome_r'", fixed = TRUE)
  }
})

test_that("I-1: attr(convert_df(), 'user_no_se') records what the user route made of each value without a usable SE", {
  # (since the audit of 2026-11-15, interface I-1, every value is recorded, with its SE or not:
  # two columns more, has_var and df, a line for the row with its own SE and for the scope a
  # measure does not read; since the second correction round of the broad audit, interface I-A6,
  # ci_crit, the quantile of the interval the route built)
  cols <- c("row", "scope", "type", "blank", "estimate", "source", "reason", "needs", "has_var", "df",
            "ci_crit")
  d <- data.frame(study_id = letters[1:7],
                  user_es_original_measure_crude = c("d", "g", "r", NA, "d", "r", "r"),
                  user_es_crude = c(0.45, 0.45, 0.3, 0.45, 0.45, 0.3, 0.3),
                  user_se_crude = c(NA, NA, NA, NA, NA, NA, 0.1),
                  n_exp = c(40, 40, NA, 40, NA, NA, NA), n_nexp = c(60, 60, NA, 60, NA, NA, NA),
                  n_sample = c(NA, NA, 100, NA, NA, 3, 100))
  rec <- attr(conv(d, "d"), "user_no_se")
  expect_identical(names(rec), cols)
  expect_identical(vapply(rec, class, ""), c(row = "integer", scope = "character", type = "character",
                                             blank = "logical", estimate = "logical", source = "character",
                                             reason = "character", needs = "character",
                                             has_var = "logical", df = "numeric", ci_crit = "numeric"))
  # the row with its own SE is recorded too, as a value with a variance
  expect_identical(rec$row, 1:7)
  expect_identical(rec$estimate, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(rec$source, c("group_sizes", "group_sizes", "n_sample", "group_sizes", NA, NA,
                                 "entered_se"))
  expect_identical(rec$reason, c(NA, NA, NA, NA, "no_sizes", "small_n", NA))
  expect_identical(rec$needs, c(NA, NA, NA, NA, "n_exp + n_nexp", NA, NA))
  expect_identical(rec$blank, c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(rec$has_var, c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
  # within-group and unreachable measures; the adjusted scope, which dw does not read, is said so
  da <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.45,
                   user_es_original_measure_adj = "d", user_es_adj = 0.4, n_exp = 40, n_nexp = 60)
  rec <- attr(conv(da, "dw"), "user_no_se")
  expect_identical(rec$scope, c("crude", "adjusted"))
  expect_identical(rec$reason, c("within_measure", "scope_not_read"))
  rec <- attr(conv(da, "md"), "user_no_se")
  expect_identical(rec$reason, c("unreachable", "unreachable"))
  expect_identical(rec$scope, c("crude", "adjusted"))
  # adjusted d without cov_outcome_r, and a d under r with Mathur's inputs missing
  rec <- attr(conv(da, "d"), "user_no_se")
  expect_identical(rec$reason, c(NA, "no_cov_outcome_r"))
  expect_identical(rec$needs, c(NA, "cov_outcome_r"))
  expect_identical(rec$source, c("group_sizes", NA))
  # nothing to record: a frame of 0 rows with the same columns
  rec <- attr(conv(data.frame(study_id = "a", cohen_d = 0.4, n_exp = 20, n_nexp = 20), "d"), "user_no_se")
  expect_identical(names(rec), cols)
  expect_identical(nrow(rec), 0L)
  # the route's own record
  r <- q(es_from_user_crude("r", 0.3, user_es_target_measure_crude = "d", n_sample = 100,
                            cor_to_smd = "mathur", unit_type = "sd"))
  expect_identical(attr(r, "user_no_se")$needs, "unit_increase_iv")
})
