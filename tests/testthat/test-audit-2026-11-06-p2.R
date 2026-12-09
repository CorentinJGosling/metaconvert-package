# Fixes of the audit of d2d8d14..8b318e1 (2026-11-06), corrector P2: user values and the
# routes beside them. Every block fails on 8b318e1 (audit/2026-11-06-diff-audit/tree_8b318e1)
# and passes on the corrected tree. Expected values are computed here by hand from the
# published formulas, not by the function under test.

q <- function(e) suppressWarnings(suppressMessages(e))

test_that("nB-01: a user NNT with |NNT| < 1 (a risk difference beyond +-1) gives no estimate", {
  for (fn in c("crude", "adj")) {
    call_user <- function(...) {
      a <- list(...)
      names(a) <- sub("SUF", fn, names(a))
      q(do.call(if (fn == "crude") es_from_user_crude else es_from_user_adj, a))
    }
    # 1/15 is the image of rd = 15 (a percentage typed for 0.15), its SE that of rd_se = 5
    r <- call_user(user_es_original_measure_SUF = "nnt", user_es_SUF = 1 / 15,
                   user_se_SUF = 5 / 225, user_es_target_measure_SUF = "nnt")
    expect_true(is.na(r$nnt))
    expect_true(is.na(r$nnt_se))
    # an interval entered with it is not handed back either, nor a negative NNT of -0.4
    r <- call_user(user_es_original_measure_SUF = "nnt",
                   user_es_SUF = c(0.5, -0.4, 1, 1.5),
                   user_se_SUF = c(NA, NA, 0.2, NA),
                   user_ci_lo_SUF = c(0.3, -0.6, NA, 1.2),
                   user_ci_up_SUF = c(0.8, -0.3, NA, 2),
                   user_es_target_measure_SUF = "nnt")
    expect_true(all(is.na(r$nnt[1:2])))
    expect_true(all(is.na(r$nnt_se[1:2])))
    expect_true(all(is.na(r$nnt_ci_lo[1:2])))
    expect_true(all(is.na(r$nnt_ci_up[1:2])))
    # |NNT| = 1 (rd = 1) and an ordinary NNT are kept, with the RD-scale SE of the interval:
    # rd bounds 1/2 and 1/1.2, rd_se = (1/1.2 - 1/2)/(2 qnorm(.975)), nnt_se = rd_se * 1.5^2
    expect_equal(r$nnt[3:4], c(1, 1.5))
    expect_equal(r$nnt_se[3], 0.2)
    expect_equal(r$nnt_se[4], (1 / 1.2 - 1 / 2) / (2 * qnorm(.975)) * 1.5^2, tolerance = 1e-10)
    expect_equal(c(r$nnt_ci_lo[4], r$nnt_ci_up[4]), c(1.2, 2))
  }
  # through convert_df(): the impossible NNT no longer carries 99.99% of the weight
  dat <- data.frame(study_id = paste0("s", 1:4), user_es_original_measure_crude = "nnt",
                    user_es_crude = c(8, 12, 10, 1 / 15), user_se_crude = c(4, 6, 5, 5 / 225))
  s <- q(summary(convert_df(dat, measure = "nnt", verbose = FALSE)))
  expect_equal(s$es_crude[1:3], c(8, 12, 10))
  expect_true(is.na(s$es_crude[4]))
  expect_true(is.na(s$se_crude[4]))
})

test_that("nB-06: a user r or z under cor_to_smd = 'mathur' gives no d at n_sample <= 3", {
  r0 <- 0.3; sd_x <- 2; inc <- 1
  d_hand <- r0 * inc / (sd_x * sqrt(1 - r0^2))
  # Mathur & VanderWeele (2020) eq. 1.2, raw-unit contrast: the s_x term is kept
  mathur_se <- function(n) inc / sd_x / sqrt(1 - r0^2) * sqrt(1 / (n - 3) + r0^2 / (2 * (n - 1)))
  for (n in c(2, 3)) {
    expect_warning(
      rc <- es_from_user_crude(user_es_original_measure_crude = "r", user_es_crude = r0,
                               user_se_crude = 0.2, n_sample = n, sd_iv = sd_x,
                               unit_increase_iv = inc, cor_to_smd = "mathur",
                               user_es_target_measure_crude = "d"),
      "3 or fewer")
    expect_true(is.na(rc$d)); expect_true(is.na(rc$d_se))
    expect_true(is.na(rc$g)); expect_true(is.na(rc$g_se))
    # the correlation itself is untouched
    expect_equal(rc$r, r0); expect_equal(rc$r_se, 0.2)
    za <- q(es_from_user_adj(user_es_original_measure_adj = "z", user_es_adj = atanh(r0),
                             user_se_adj = 0.2, n_sample = n, sd_iv = sd_x,
                             unit_increase_iv = inc, cor_to_smd = "Mathur",
                             user_es_target_measure_adj = "d"))
    expect_true(is.na(za$d)); expect_true(is.na(za$d_se))
  }
  # n_sample = 4: Mathur's own SE, as the native route gives it
  r4 <- q(es_from_user_crude(user_es_original_measure_crude = "r", user_es_crude = r0,
                             user_se_crude = 0.2, n_sample = 4, sd_iv = sd_x,
                             unit_increase_iv = inc, cor_to_smd = "mathur",
                             user_es_target_measure_crude = "d"))
  expect_equal(r4$d, d_hand, tolerance = 1e-10)
  expect_equal(r4$d_se, mathur_se(4), tolerance = 1e-10)
  # through convert_df(): the n = 2 row is not pooled with the SE of a 1/1 two-group design
  dat <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "r",
                    user_es_crude = r0, user_se_crude = 0.2, n_sample = c(2, 80),
                    sd_iv = sd_x, unit_increase_iv = inc)
  s <- q(summary(convert_df(dat, measure = "d", cor_to_smd = "mathur", verbose = FALSE)))
  expect_true(is.na(s$es_crude[1]))
  expect_true(is.na(s$se_crude[1]))
  expect_equal(s$es_crude[2], d_hand, tolerance = 1e-10)
  expect_equal(s$se_crude[2], mathur_se(80), tolerance = 1e-10)
})

test_that("nB-05: mathur on a partial r with one residual df gives no standard error", {
  # N = 13, q = 10: df = 1, var(z_p) = 1/(N - q - 3) = 1/0 is undefined (zp_se NA)
  r1 <- q(es_from_linreg_t(linreg_t = 2, n_sample = 13, n_covariates = 10,
                           unit_increase_iv = 1, unit_type = "sd", cor_to_smd = "mathur"))
  rp1 <- 2 / sqrt(2^2 + 1)
  expect_equal(r1$rp, rp1, tolerance = 1e-12)
  expect_true(is.na(r1$zp_se))
  expect_equal(r1$d, rp1 / sqrt(1 - rp1^2), tolerance = 1e-12)
  expect_true(is.na(r1$d_se))
  expect_true(is.na(r1$g_se))
  expect_true(is.na(r1$logor_se))
  # q = 9: df = 2, var(z_p) = 1/(N - q - 3) = 1, no s_x term under unit_type = "sd"
  r2 <- q(es_from_linreg_t(linreg_t = 2, n_sample = 13, n_covariates = 9,
                           unit_increase_iv = 1, unit_type = "sd", cor_to_smd = "mathur"))
  rp2 <- 2 / sqrt(2^2 + 2)
  expect_equal(r2$d_se, 1 / sqrt(1 - rp2^2) * sqrt(1 / (13 - 9 - 3)), tolerance = 1e-12)
})

test_that("nA-05: no total sample size is derived from an arm of 0 or fewer in the routes", {
  # the correlation routes: no n, so no standard error and no d
  pr <- q(es_from_pearson_r(pearson_r = 0.3, n_exp = c(-10, 0, 20), n_nexp = 50))
  expect_true(all(is.na(pr$r_se[1:2])))
  expect_true(all(is.na(pr$z_se[1:2])))
  expect_true(all(is.na(pr$d[1:2])))
  expect_equal(pr$r_se[3], (1 - 0.3^2) / sqrt(70 - 1), tolerance = 1e-12)
  expect_equal(pr$z_se[3], 1 / sqrt(70 - 3), tolerance = 1e-12)
  sp <- q(es_from_spearman_rho(spearman_r = 0.3, n_exp = c(-10, 0), n_nexp = 50))
  expect_true(all(is.na(sp$r_se)))
  expect_true(all(is.na(sp$z_se)))
  lt <- q(es_from_linreg_t(linreg_t = 2, n_exp = c(-10, 0, 20), n_nexp = 50, n_covariates = 1))
  expect_true(all(is.na(lt$rp[1:2])))
  expect_true(all(is.na(lt$d_se[1:2])))
  expect_equal(lt$rp[3], 2 / sqrt(4 + 70 - 1 - 2), tolerance = 1e-12)
  lbp <- q(es_from_linreg_b_pval(linreg_b = 1, linreg_b_pval = 0.04, n_exp = c(0, 20),
                                 n_nexp = 50, n_covariates = 1))
  expect_true(is.na(lbp$rp[1]))
  expect_equal(lbp$rp[2], {
    t2 <- qt(0.02, 67, lower.tail = FALSE); t2 / sqrt(t2^2 + 67)
  }, tolerance = 1e-12)
  lbc <- q(es_from_linreg_b_ci(linreg_b = 1, linreg_b_ci_lo = 0.2, linreg_b_ci_up = 1.8,
                               n_exp = c(-10, 20), n_nexp = 50, n_covariates = 1))
  expect_true(is.na(lbc$rp[1]))
  # a user r with n_exp = 0 and no n_sample: no d under viechtbauer either
  ur <- q(es_from_user_crude(user_es_original_measure_crude = "r", user_es_crude = 0.3,
                             user_se_crude = 0.12, n_exp = 0, n_nexp = 50,
                             user_es_target_measure_crude = "d"))
  expect_true(is.na(ur$d))
  # the shared rule: the arms derived from an n_sample the user entered are kept (an arm of
  # 0 from n_exp = n_sample is a valid user row), only the sum of two arms is guarded
  expect_true(is.na(.fill_arms(-10, 50, NA)$n_sample))
  expect_true(is.na(.fill_arms(0, 50, NA)$n_sample))
  fa <- .fill_arms(50, NA, 50)
  expect_equal(c(fa$n_exp, fa$n_nexp, fa$n_sample), c(50, 0, 50))
  expect_equal(.fill_arms(20, 50, NA)$n_sample, 70)
  pr50 <- q(es_from_pearson_r(pearson_r = 0.3, n_exp = 50, n_sample = 50))
  expect_equal(pr50$r_se, (1 - 0.3^2) / sqrt(49), tolerance = 1e-12)
  # convert_df(correct_inputs = FALSE) now matches the default: no estimate
  dat <- data.frame(study_id = c("a", "b"), pearson_r = 0.3, n_exp = c(-10, 0), n_nexp = 50)
  s <- q(summary(convert_df(dat, measure = "r", correct_inputs = FALSE, verbose = FALSE)))
  expect_true(all(is.na(s$se_crude)))
})

test_that("nA-05 (same cause): es_from_cohen_d() and its siblings read an arm of 0 or fewer as missing", {
  cd <- q(es_from_cohen_d(cohen_d = 0.5, n_exp = c(-10, 0, 20), n_nexp = 50))
  expect_true(all(is.na(cd$d_se[1:2])))
  expect_true(all(is.na(cd$g[1:2])))
  expect_false(any(is.nan(cd$d_se) | is.infinite(cd$d_se)))
  # Borenstein (2009) 12.13 at 20 / 50
  expect_equal(cd$d_se[3], sqrt(70 / (20 * 50) + 0.5^2 / (2 * 70)), tolerance = 1e-12)
  hg <- q(es_from_hedges_g(hedges_g = 0.5, n_exp = c(-10, 0), n_nexp = 50))
  expect_false(any(is.nan(hg$g_se) | is.infinite(hg$g_se)))
  expect_true(all(is.na(hg$g_se)))
  ca <- q(es_from_cohen_d_adj(cohen_d_adj = 0.5, n_cov_ancova = 1, cov_outcome_r = 0.5,
                              n_exp = c(-10, 0), n_nexp = 50))
  expect_false(any(is.nan(ca$d_se) | is.infinite(ca$d_se)))
  expect_true(all(is.na(ca$d_se)))
})

test_that("nB-08: the measure attribute of the user routes is the canonical type", {
  labs <- c("or", "OR", "odds ratio", "logor", "log OR", "lnOR", NA, "", "smd")
  canon <- c("or", "or", "or", "logor", "logor", "logor", NA, NA, NA)
  rc <- q(es_from_user_crude(user_es_original_measure_crude = labs, user_es_crude = 0.9,
                             user_se_crude = 0.3, user_es_target_measure_crude = "logor"))
  expect_identical(as.character(attr(rc, "measure")), canon)
  ra <- q(es_from_user_adj(user_es_original_measure_adj = labs, user_es_adj = 0.9,
                           user_se_adj = 0.3, user_es_target_measure_adj = "logor"))
  expect_identical(as.character(attr(ra, "measure")), canon)
  # summary()'s measure column: one label, 'or', beside six natural-scale ORs
  vals <- c(2.46, 2.46, 2.46, log(2.46), log(2.46), log(2.46))
  dat <- data.frame(study_id = paste0("s", 1:6), user_es_original_measure_crude = labs[1:6],
                    user_es_crude = vals, user_se_crude = 0.3, n_exp = 50, n_nexp = 50)
  s <- q(summary(convert_df(dat, measure = "or", verbose = FALSE)))
  expect_equal(s$es_crude, rep(2.46, 6), tolerance = 1e-12)
  expect_identical(as.character(s$measure_crude), rep("or", 6))
})

test_that("nB-02: the user routes fold prop_to_es as the native proportion route does", {
  for (pv in c("Raw", " raw ", "RAW")) {
    rc <- q(es_from_user_crude(user_es_original_measure_crude = "prop", user_es_crude = 0.3,
                               user_se_crude = 0.0648, user_es_target_measure_crude = "prop",
                               prop_to_es = pv))
    expect_equal(rc$prop, 0.3)
    expect_equal(rc$prop_se, 0.0648)
    ra <- q(es_from_user_adj(user_es_original_measure_adj = "prop", user_es_adj = 0.3,
                             user_se_adj = 0.0648, user_es_target_measure_adj = "prop",
                             prop_to_es = pv))
    expect_equal(ra$prop, 0.3)
  }
  # a transform that is not the identity is still refused
  expect_warning(
    rl <- es_from_user_crude(user_es_original_measure_crude = "prop", user_es_crude = 0.3,
                             user_se_crude = 0.0648, user_es_target_measure_crude = "prop",
                             prop_to_es = "Logit"),
    "analysed on")
  expect_true(is.na(rl$prop))
})

test_that("nB-07: es_from_ancova_md_ci() and _pval() blank md on a negative covariate count", {
  ci <- q(es_from_ancova_md_ci(ancova_md = 2, ancova_md_ci_lo = -0.5, ancova_md_ci_up = 4.5,
                               cov_outcome_r = 0.5, n_cov_ancova = c(-1, 0),
                               n_exp = 10, n_nexp = 10))
  pv <- q(es_from_ancova_md_pval(ancova_md = 2, ancova_md_pval = 0.1, cov_outcome_r = 0.5,
                                 n_cov_ancova = c(-1, 0), n_exp = 10, n_nexp = 10))
  for (es in list(ci, pv)) {
    expect_true(is.na(es$md[1])); expect_true(is.na(es$md_se[1]))
    expect_true(is.na(es$md_ci_lo[1])); expect_true(is.na(es$md_ci_up[1]))
    expect_true(is.na(es$d[1]))
    expect_equal(es$md[2], 2)
  }
  # q = 0: the interval read on the ANCOVA error df, 10 + 10 - 2
  expect_equal(ci$md_se[2], 5 / (2 * qt(0.975, 18)), tolerance = 1e-12)
  expect_equal(pv$md_se[2], 2 / qt(0.05, 18, lower.tail = FALSE), tolerance = 1e-12)
})

test_that("nF-03: the help pages of the user routes refer to the Note for the empty type", {
  src <- system.file("R", "es_from_USER.R", package = "metaConvert")
  skip_if(!nzchar(src), "package sources not available")
  txt <- paste(sub("^#' ?", "", readLines(src, warn = FALSE)), collapse = " ")
  # re-pinned 2026-11-14: the help pages were rewritten and have no Note section any more.
  # The rule is stated in the Details of es_from_user_crude() ("Value with an empty type"),
  # and es_from_user_adj() says it reads the type as es_from_user_crude() does
  expect_equal(lengths(regmatches(txt, gregexpr(
    "Under or, rr, irr, hr, logvr and logcvr it is refused because it may be the ratio or\\s+its log", txt))), 1L)
  # re-pinned on 2026-12-09 (documentation audit of 2026-12-06): "is handled as in"
  expect_equal(lengths(regmatches(txt, gregexpr(
    "The type of the value is handled as in \\[es_from_user_crude\\(\\)\\]", txt))), 1L)
  expect_false(grepl("logcvr \\(see\\s+Details\\)", txt))
  expect_false(grepl("\\(see\\s+Note\\)", txt))
})
