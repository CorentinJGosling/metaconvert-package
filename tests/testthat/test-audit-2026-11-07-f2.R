# Fixes of the audit of the diff 8b318e1..079b3b0 (2026-11-07), corrector F2: the routes and
# the values entered by the user. Every block fails on 079b3b0
# (audit/2026-11-07-diff-audit/tree_079b3b0) and passes on the corrected tree. Expected
# values are computed here by hand from the published formulas, or by the native route the
# decision names (Q6: "as the cohen_d / pearson_r column"), not by the function under test.
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))

# the outputs of two calls agree: every numeric or logical column, NA where the other is NA
same_numbers <- function(a, b) {
  a <- as.data.frame(a); b <- as.data.frame(b)
  cols <- intersect(names(a)[vapply(a, function(v) is.numeric(v) || is.logical(v), TRUE)],
                    names(b)[vapply(b, function(v) is.numeric(v) || is.logical(v), TRUE)])
  all(vapply(cols, function(k) {
    x <- as.numeric(a[[k]]); y <- as.numeric(b[[k]])
    identical(is.na(x), is.na(y)) && isTRUE(all.equal(x[!is.na(x)], y[!is.na(y)]))
  }, TRUE))
}

user_call <- function(scope, ...) {
  a <- list(...)
  names(a) <- sub("SUF", scope, names(a))
  q(do.call(if (scope == "crude") es_from_user_crude else es_from_user_adj, a))
}

J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))

# the columns the native d / g / r routes return
native_cols <- as.vector(outer(c("d", "g", "r", "z", "logor"), c("", "_se", "_ci_lo", "_ci_up"), paste0))
expect_native <- function(u, native, info = "") {
  for (v in native_cols) expect_equal(u[[v]], native[[v]], tolerance = 1e-12, info = paste(info, v))
}

test_that("mB-01 (Q6 = C, rulings Q-F2-1 / Q-F2-4): a crude user d or g without a usable SE is read as the cohen_d / hedges_g column, under every between-group measure", {
  # by hand: sqrt(1/n1 + 1/n2 + d^2/(2N)), 40 / 60 -> 0.2071634
  se_d <- sqrt(1 / 40 + 1 / 60 + 0.5^2 / 200)
  nat_d <- es_from_cohen_d(cohen_d = 0.5, n_exp = 40, n_nexp = 60)
  nat_g <- es_from_hedges_g(hedges_g = 0.5, n_exp = 40, n_nexp = 60)
  expect_equal(nat_d$d_se, se_d, tolerance = 1e-12)
  expect_equal(nat_g$g_se, J(98) * sqrt(1 / 40 + 1 / 60 + (0.5 / J(98))^2 / 200), tolerance = 1e-12)
  for (tg in c("d", "g", "r", "z", "logor")) {
    u <- user_call("crude", user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60)
    expect_native(u, nat_d, paste("d", tg))
    # the paired mirrors carry no variance
    for (v in c("dw_se", "gw_se")) expect_true(is.null(u[[v]]) || is.na(u[[v]]), info = v)
    u <- user_call("crude", user_es_original_measure_SUF = "g", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60)
    expect_native(u, nat_g, paste("g", tg))
    # n_sample alone: two groups of 50, as es_from_cohen_d(50, 50)
    u <- user_call("crude", user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_sample = 100)
    expect_native(u, es_from_cohen_d(0.5, 50, 50), paste("n_sample", tg))
    # smd_var = "hedges_olkin": v_g = 1/n1 + 1/n2 + g^2/(2N), d_se = sqrt(v_g)/J (the user d
    # ignored smd_var)
    u <- user_call("crude", user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60, smd_var = "hedges_olkin")
    expect_equal(u$d_se, sqrt(1 / 40 + 1 / 60 + (0.5 * J(98))^2 / 200) / J(98), tolerance = 1e-12)
    expect_native(u, es_from_cohen_d(0.5, 40, 60, smd_var = "hedges_olkin"), paste("HO", tg))
    # an SE of 0 or a zero-width interval is no usable SE: the same as no SE
    for (extra in list(list(user_se_SUF = 0), list(user_ci_lo_SUF = 0.5, user_ci_up_SUF = 0.5))) {
      u <- do.call(user_call, c(list("crude", user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                                     user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60), extra))
      expect_native(u, nat_d, paste("zero", tg))
    }
  }
  # an empty label under d or g: the measure requested, so the same as a typed value
  for (tg in c("d", "g")) {
    u <- user_call("crude", user_es_original_measure_SUF = NA, user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60)
    expect_native(u, if (tg == "d") nat_d else nat_g, paste("blank", tg))
  }
  # an empty label with an SE is still passed through unchanged
  u <- user_call("crude", user_es_original_measure_SUF = NA, user_es_SUF = 0.5, user_se_SUF = 0.3,
                 user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60)
  expect_equal(c(u$d, u$d_se), c(0.5, 0.3))
  # an entered SE is kept, untouched by the sizes
  u <- user_call("crude", user_es_original_measure_SUF = "d", user_es_SUF = 0.5, user_se_SUF = 0.3,
                 user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60)
  expect_equal(u$d_se, 0.3)
  # an SE of 0 beside a usable interval: the interval is read, (0.9 - 0.1)/(2 x 1.96), as
  # convert_df() reads it once its input checks set the SE to missing
  for (sc in c("crude", "adj")) {
    u <- user_call(sc, user_es_original_measure_SUF = "d", user_es_SUF = 0.5, user_se_SUF = 0,
                   user_ci_lo_SUF = 0.1, user_ci_up_SUF = 0.9,
                   user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60)
    expect_equal(u$d_se, 0.8 / (2 * qnorm(.975)), tolerance = 1e-12)
  }
  # through convert_df(), typed or with an empty label, also where the Tier-1 validation set an
  # SE of 0 or a zero-width interval to missing: the SE of the native column under each measure
  base <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = c("d", NA),
                     user_es_crude = 0.5, n_exp = 40, n_nexp = 60)
  for (extra in list(list(), list(user_se_crude = 0),
                     list(user_ci_lo_crude = 0.5, user_ci_up_crude = 0.5))) {
    dat <- base
    for (k in names(extra)) dat[[k]] <- extra[[k]]
    s <- q(summary(convert_df(dat, measure = "d", verbose = FALSE)))
    expect_equal(s$se_crude, rep(nat_d$d_se, 2), tolerance = 1e-6)
    # under g the typed d is a d (g_se of cohen_d), the blank one a g (g_se of hedges_g)
    s <- q(summary(convert_df(dat, measure = "g", verbose = FALSE)))
    expect_equal(s$se_crude, c(nat_d$g_se, nat_g$g_se), tolerance = 1e-6)
    # an empty label under r is an r (below); the typed d gives the r of the cohen_d column
    for (m in c("r", "z", "or")) {
      s <- q(summary(convert_df(dat[1, ], measure = m, verbose = FALSE)))
      expect_equal(s$se_crude, nat_d[[paste0(if (m == "or") "logor" else m, "_se")]], tolerance = 1e-6)
    }
  }
})

test_that("mB-01 (Q6 = C, ruling Q-F2-3): an adjusted user d or g without a usable SE is read as the cohen_d_adj column", {
  # by hand: d_se = sqrt((1/n1 + 1/n2)(1 - R^2) + d^2/(2N)), R = 0.5 -> sqrt(0.0325)
  nat <- es_from_cohen_d_adj(cohen_d_adj = 0.5, n_cov_ancova = 1, cov_outcome_r = 0.5,
                             n_exp = 40, n_nexp = 60)
  expect_equal(nat$d_se, sqrt((1 / 40 + 1 / 60) * 0.75 + 0.25 / 200), tolerance = 1e-12)
  for (tg in c("d", "g", "r", "z", "logor")) {
    u <- user_call("adj", user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60,
                   cov_outcome_r = 0.5, n_cov_ancova = 1)
    expect_native(u, nat, paste("adj d", tg))
    # a g: J of the model's residual df, N - 2 - q, as .es_from_d() applies it to an adjusted d
    u <- user_call("adj", user_es_original_measure_SUF = "g", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60,
                   cov_outcome_r = 0.5, n_cov_ancova = 1)
    expect_native(u, es_from_cohen_d_adj(0.5 / J(97), 1, 0.5, 40, 60), paste("adj g", tg))
    expect_equal(u$g, 0.5, tolerance = 1e-12)
    # a blank covariate count is 0, as convert_df() fills it
    u <- user_call("adj", user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60, cov_outcome_r = 0.5)
    expect_native(u, es_from_cohen_d_adj(0.5, 0, 0.5, 40, 60), paste("q = 0", tg))
  }
  # without cov_outcome_r the cohen_d_adj column has no SE: no estimate, and the route says so
  expect_warning(u <- suppressMessages(es_from_user_adj(
    "d", 0.5, user_es_target_measure_adj = "d", n_exp = 40, n_nexp = 60)), "needs 'cov_outcome_r'")
  expect_true(is.na(u$d_se))
  # with an SE the adjusted value keeps it
  u <- user_call("adj", user_es_original_measure_SUF = "d", user_es_SUF = 0.5, user_se_SUF = 0.15,
                 user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60)
  expect_equal(u$d_se, 0.15)
})

test_that("mB-01 (Q6 = C, rulings Q-F2-2 / Q-F2-4): a user r or z without an SE is read as the pearson_r / fisher_z column, under every between-group measure", {
  # by hand: r_se = (1 - r^2)/sqrt(n - 1), z_se = 1/sqrt(n - 3), r interval tanh(z +/- 1.96 z_se)
  nat <- es_from_pearson_r(pearson_r = 0.3, n_sample = 100)
  expect_equal(nat$r_se, (1 - 0.09) / sqrt(99), tolerance = 1e-12)
  expect_equal(nat$z_se, 1 / sqrt(97), tolerance = 1e-12)
  expect_equal(c(nat$r_ci_lo, nat$r_ci_up), tanh(atanh(0.3) + c(-1, 1) * qnorm(.975) / sqrt(97)),
               tolerance = 1e-12)
  for (sc in c("crude", "adj")) {
    for (tg in c("r", "z", "d", "g", "logor")) {
      u <- user_call(sc, user_es_original_measure_SUF = "r", user_es_SUF = 0.3,
                     user_es_target_measure_SUF = tg, n_sample = 100)
      expect_native(u, nat, paste(sc, "r", tg))
      # an empty label is the measure requested: an r under r, a z under z
      if (tg %in% c("r", "z")) {
        u <- user_call(sc, user_es_original_measure_SUF = NA, user_es_SUF = if (tg == "r") 0.3 else 0.31,
                       user_es_target_measure_SUF = tg, n_sample = 100)
        expect_native(u, if (tg == "r") nat else es_from_fisher_z(0.31, n_sample = 100), paste("blank", tg))
      }
      # the two groups, as es_from_pearson_r() reads them (the d inverted at its own split)
      u <- user_call(sc, user_es_original_measure_SUF = "r", user_es_SUF = 0.3,
                     user_es_target_measure_SUF = tg, n_exp = 40, n_nexp = 60)
      expect_native(u, es_from_pearson_r(0.3, n_exp = 40, n_nexp = 60), paste(sc, "arms", tg))
      # cor_to_smd = "cooper"
      u <- user_call(sc, user_es_original_measure_SUF = "r", user_es_SUF = 0.3,
                     user_es_target_measure_SUF = tg, n_sample = 100, cor_to_smd = "cooper")
      expect_native(u, es_from_pearson_r(0.3, n_sample = 100, cor_to_smd = "cooper"), paste("cooper", tg))
      # a z, as es_from_fisher_z()
      u <- user_call(sc, user_es_original_measure_SUF = "z", user_es_SUF = 0.31,
                     user_es_target_measure_SUF = tg, n_sample = 50)
      expect_native(u, es_from_fisher_z(fisher_z = 0.31, n_sample = 50), paste(sc, "z", tg))
      # the guards of es_from_pearson_r(): n_sample <= 3 and r = +-1 give no SE
      u <- user_call(sc, user_es_original_measure_SUF = "r", user_es_SUF = c(0.3, 1),
                     user_es_target_measure_SUF = tg, n_sample = c(3, 100))
      expect_true(all(is.na(u$r_se)))
    }
  }
  s <- q(summary(convert_df(data.frame(study_id = c("a", "b", "c"),
                                       user_es_original_measure_crude = c("r", "r", NA),
                                       user_es_crude = c(0.3, 0.4, 0.3), user_se_crude = c(NA, 0, NA),
                                       n_sample = 100),
                            measure = "r", verbose = FALSE)))
  expect_equal(s$se_crude, (1 - c(0.09, 0.16, 0.09)) / sqrt(99), tolerance = 1e-6)
  s <- q(summary(convert_df(data.frame(study_id = "a", user_es_original_measure_crude = "r",
                                       user_es_crude = 0.3, n_sample = 100),
                            measure = "d", verbose = FALSE)))
  expect_equal(s$se_crude, nat$d_se, tolerance = 1e-6)
})

test_that("mB-01 (Q6 = C, F4's handoff): a zero-width user interval, which gives no variance, is not handed back", {
  # under correct_inputs = FALSE the input checks keep the interval [0.5, 0.5]; the route
  # reads no variance from it, so it returns the interval of the SE it uses, as when no
  # interval is entered: for a d without an SE the cohen_d column's, for a d with an SE of
  # 0.3 the Wald interval 0.5 +/- 1.96 x 0.3
  nat <- es_from_cohen_d(0.5, 40, 60)
  for (sc in c("crude", "adj")) {
    ancova <- if (sc == "adj") list(cov_outcome_r = 0.5) else list()
    no_ci <- do.call(user_call, c(list(sc, user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                                       user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60),
                                  ancova))
    zw <- do.call(user_call, c(list(sc, user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                                    user_ci_lo_SUF = 0.5, user_ci_up_SUF = 0.5,
                                    user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60),
                               ancova))
    expect_equal(c(zw$d_ci_lo, zw$d_ci_up), c(no_ci$d_ci_lo, no_ci$d_ci_up), tolerance = 1e-12)
    expect_true(zw$d_ci_up - zw$d_ci_lo > 0)
    if (sc == "crude") {
      expect_equal(c(no_ci$d_ci_lo, no_ci$d_ci_up), c(nat$d_ci_lo, nat$d_ci_up), tolerance = 1e-12)
    }
    zw <- user_call(sc, user_es_original_measure_SUF = "d", user_es_SUF = 0.5, user_se_SUF = 0.3,
                    user_ci_lo_SUF = 0.5, user_ci_up_SUF = 0.5,
                    user_es_target_measure_SUF = "d", n_exp = 40, n_nexp = 60)
    expect_equal(c(zw$d_ci_lo, zw$d_ci_up), 0.5 + c(-1, 1) * qnorm(.975) * 0.3, tolerance = 1e-12)
    # an empty label passed through with its SE: the same Wald interval
    zw <- user_call(sc, user_es_original_measure_SUF = NA, user_es_SUF = 2, user_se_SUF = 0.3,
                    user_ci_lo_SUF = 2, user_ci_up_SUF = 2, user_es_target_measure_SUF = "md")
    expect_equal(c(zw$md_ci_lo, zw$md_ci_up), 2 + c(-1, 1) * qnorm(.975) * 0.3, tolerance = 1e-12)
  }
  # through convert_df(correct_inputs = FALSE): the interval goes with the SE, no width flag
  dat <- data.frame(study_id = c("a", "b"), user_es_original_measure_crude = "d",
                    user_es_crude = 0.5, user_se_crude = c(NA, 0.3),
                    user_ci_lo_crude = 0.5, user_ci_up_crude = 0.5, n_exp = 40, n_nexp = 60)
  s <- q(summary(convert_df(dat, measure = "d", correct_inputs = FALSE, verbose = FALSE), flags = TRUE))
  expect_equal(s$se_crude, c(nat$d_se, 0.3), tolerance = 1e-6)
  expect_equal(c(s$es_ci_lo_crude[1], s$es_ci_up_crude[1]), c(nat$d_ci_lo, nat$d_ci_up), tolerance = 1e-6)
  expect_equal(c(s$es_ci_lo_crude[2], s$es_ci_up_crude[2]), 0.5 + c(-1, 1) * qnorm(.975) * 0.3,
               tolerance = 1e-6)
  expect_false(any(grepl("CI width inconsistent", s$flags_crude)))
})

test_that("mB-01 (Q6 = C): under dw / gw / mdw a user value without an SE gives no estimate", {
  for (sc in c("crude", "adj")) {
    # typed 'd' or 'g' on a paired row: no two-group SE (it was sqrt(2/30 + 0.25/120))
    r <- user_call(sc, user_es_original_measure_SUF = "d", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = "dw", n_exp = 30, n_nexp = 30)
    expect_true(is.na(r$dw_se))
    expect_true(is.na(r$d_se))
    r <- user_call(sc, user_es_original_measure_SUF = "g", user_es_SUF = 0.5,
                   user_es_target_measure_SUF = "gw", n_exp = 30, n_nexp = 30)
    expect_true(is.na(r$gw_se))
    expect_true(is.na(r$g_se))
    r <- user_call(sc, user_es_original_measure_SUF = "md", user_es_SUF = 2,
                   user_es_target_measure_SUF = "mdw", n_exp = 30, n_nexp = 30)
    expect_true(is.na(r$mdw_se))
    # an empty label under dw is passed through without an SE, as before: no estimate
    r <- user_call(sc, user_es_original_measure_SUF = NA, user_es_SUF = 0.5,
                   user_es_target_measure_SUF = "dw", n_exp = 30, n_nexp = 30)
    expect_true(is.na(r$dw_se))
    # the rows that leave the pool are named by the route
    fn <- if (sc == "crude") es_from_user_crude else es_from_user_adj
    a <- list("d", 0.5, user_es_target = "dw", n_exp = 30, n_nexp = 30)
    names(a)[3] <- paste0("user_es_target_measure_", sc)
    expect_warning(do.call(fn, a), "give no estimate under measure = 'dw'.*paired_d_exp")
    # with an SE the paired value is kept as entered
    r <- user_call(sc, user_es_original_measure_SUF = "d", user_es_SUF = 0.5, user_se_SUF = 0.19,
                   user_es_target_measure_SUF = "dw", n_exp = 30, n_nexp = 30)
    expect_equal(r$dw_se, 0.19)
  }
  # through convert_df(): the row takes its pre/post means route, not the user value
  dat <- data.frame(study_id = "a", user_es_original_measure_crude = "d", user_es_crude = 0.5,
                    n_exp = 30, n_nexp = 30)
  s <- q(summary(convert_df(dat, measure = "dw", verbose = FALSE)))
  expect_true(is.na(s$se_crude))
  dat <- cbind(dat, mean_pre_exp = 10, mean_exp = 12, mean_pre_sd_exp = 4, mean_sd_exp = 4)
  s <- q(summary(convert_df(dat, measure = "dw", verbose = FALSE)))
  expect_identical(s$info_used_crude, "means_sd_pre_post_single_group")
})

test_that("mB-03: a risk difference the route refuses gets no interval back", {
  for (sc in c("crude", "adj")) {
    for (tg in c("rd", "nnt")) {
      r <- user_call(sc, user_es_original_measure_SUF = "rd", user_es_SUF = 1.5,
                     user_ci_lo_SUF = 1.2, user_ci_up_SUF = 1.8,
                     user_es_target_measure_SUF = tg, n_exp = 50, n_nexp = 50)
      expect_true(is.na(r$rd))
      expect_true(is.na(r$rd_ci_lo))
      expect_true(is.na(r$rd_ci_up))
    }
    # an ordinary risk difference keeps its own interval
    r <- user_call(sc, user_es_original_measure_SUF = "rd", user_es_SUF = 0.15,
                   user_ci_lo_SUF = 0.05, user_ci_up_SUF = 0.25, user_es_target_measure_SUF = "rd")
    expect_equal(c(r$rd_ci_lo, r$rd_ci_up), c(0.05, 0.25))
  }
})

test_that("mB-04 (route side): es_from_or_se() and its siblings build no total from two margins of 0", {
  # .check_data()'s rule (S12): a total from the margins only when they are not both 0
  routes <- list(
    function(...) es_from_or_se(or = 2, logor_se = 0.3, ...),
    function(...) es_from_or_ci(or = 2, or_ci_lo = 1.11, or_ci_up = 3.6, ...),
    function(...) es_from_or_pval(or = 2, or_pval = 0.02, ...),
    function(...) es_from_logreg_t(or = 2, logreg_t = 2.3, ...),
    function(...) es_from_user_crude(user_es_original_measure_crude = "or", user_es_crude = 2,
                                     user_se_crude = 0.3, user_es_target_measure_crude = "g", ...))
  for (f in routes) {
    for (oc in c("bonett", "lipsey_cooper")) {
      a <- q(f(n_cases = 0, n_controls = 0, or_to_cor = oc))
      b <- q(f(n_cases = NA, n_controls = NA, or_to_cor = oc))
      expect_true(same_numbers(a, b))
    }
  }
  # with the margins of a real table the total is still rebuilt
  r <- q(es_from_or_se(or = 2, logor_se = 0.3, n_cases = 30, n_controls = 70))
  expect_equal(r$g, log(2) * sqrt(3) / pi * J(98), tolerance = 1e-10)
})

# exported routes, and the values their formals take in the sweeps below
sweep_vals <- list(
  n_exp = 40, n_nexp = 60, n_sample = 100,
  mean_exp = 10, mean_nexp = 8, mean_sd_exp = 3, mean_sd_nexp = 3.2, mean_se_exp = .47, mean_se_nexp = .41,
  mean_ci_lo_exp = 9, mean_ci_up_exp = 11, mean_ci_lo_nexp = 7.2, mean_ci_up_nexp = 8.8, mean_sd_pooled = 3.1,
  md = 2, md_sd = 3.1, md_se = .63, md_ci_lo = .77, md_ci_up = 3.23, md_pval = .002,
  student_t = 2.5, student_t_pval = .014, anova_f = 6.25, anova_f_pval = .014, etasq = .06, etasq_adj = .07,
  student_t_change = 2.5, student_t_change_pval = .014, anova_f_change = 6.25, anova_f_change_pval = .014, etasq_change = .06, slope_md = .5, slope_md_se = .2,
  slope_md_ci_lo = .108, slope_md_ci_up = .892, slope_md_t = 2.5, slope_md_pval = .012, slope_duration = 3, ancova_mean_pre_exp = 8, ancova_mean_pre_nexp = 8,
  ancova_mean_pre_se_exp = .47, ancova_mean_pre_se_nexp = .39, ancova_mean_pre_ci_lo_exp = 7,
  ancova_mean_pre_ci_up_exp = 9, ancova_mean_pre_ci_lo_nexp = 7.2, ancova_mean_pre_ci_up_nexp = 8.8,
  # the statistics of a Mann-Whitney test of two groups of 40 and 60 (U = 1200 + 2.4 x 142.1)
  mann_whitney_z = 2.4, mann_whitney_u = 1541, mann_whitney_pval = .0164, mann_whitney_z_change = 2.4,
  mann_whitney_u_change = 1541, mann_whitney_pval_change = .0164,
  # the difference of the mean changes of the same two groups (2 - 0.5) and the d of their changes
  md_change = 1.5, md_change_se = .6, md_change_ci_lo = .31, md_change_ci_up = 2.69, md_change_pval = .014,
  cohen_d_change = .51, hedges_g_change = .5, cohen_d_change_type = "change_score",
  pt_bis_r = .25, pt_bis_r_pval = .012, cohen_d = .5, cohen_d_adj = .5, hedges_g = .5,
  cov_outcome_r = .3, n_cov_ancova = 1, n_covariates = 1,
  ancova_md = 2, ancova_md_sd = 3, ancova_md_se = .6, ancova_md_ci_lo = .8, ancova_md_ci_up = 3.2,
  ancova_md_pval = .002, ancova_t = 2.5, ancova_t_pval = .014, ancova_f = 6.25, ancova_f_pval = .014,
  ancova_mean_exp = 10, ancova_mean_nexp = 8, ancova_mean_sd_exp = 3, ancova_mean_sd_nexp = 3.2,
  ancova_mean_se_exp = .47, ancova_mean_se_nexp = .41, ancova_mean_ci_lo_exp = 9, ancova_mean_ci_up_exp = 11,
  ancova_mean_ci_lo_nexp = 7.2, ancova_mean_ci_up_nexp = 8.8, ancova_mean_sd_pooled = 3.1,
  linreg_b = 2, linreg_b_se = .6, linreg_b_ci_lo = .8, linreg_b_ci_up = 3.2, linreg_b_pval = .002, linreg_t = 3,
  logreg_t = 2.5, beta_std = .25, beta_unstd = 2, sd_dv = 4, sd_iv = 1.5, unit_increase_iv = 1,
  or = 2, logor_se = .3, or_ci_lo = 1.11, or_ci_up = 3.6, or_pval = .02,
  rr = 1.5, logrr_se = .2, rr_ci_lo = 1.01, rr_ci_up = 2.22, rr_pval = .04,
  rd = .15, rd_se = .05, rd_ci_lo = .05, rd_ci_up = .25, rd_pval = .003, baseline_risk = .3,
  n_cases_exp = 16, n_cases_nexp = 15, n_controls_exp = 24, n_controls_nexp = 45, n_cases = 31, n_controls = 69,
  prop_cases_exp = .4, prop_cases_nexp = .25, chisq = 3.2, chisq_pval = .07, phi = .18,
  pearson_r = .3, fisher_z = .31, spearman_r = .3,
  mean_pre_exp = 8, mean_pre_nexp = 8, mean_pre_sd_exp = 3, mean_pre_sd_nexp = 3, mean_pre_se_exp = .47,
  mean_pre_se_nexp = .39, mean_pre_ci_lo_exp = 7, mean_pre_ci_up_exp = 9, mean_pre_ci_lo_nexp = 7.2,
  mean_pre_ci_up_nexp = 8.8, r_pre_post_exp = .6, r_pre_post_nexp = .6,
  mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3, mean_change_sd_nexp = 3,
  mean_change_se_exp = .47, mean_change_se_nexp = .39, mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95,
  mean_change_ci_lo_nexp = -.27, mean_change_ci_up_nexp = 1.27, mean_change_pval_exp = .001,
  mean_change_pval_nexp = .3, paired_t_exp = 4.2, paired_t_nexp = 1.1, paired_t_pval_exp = .0002,
  paired_t_pval_nexp = .28, paired_f_exp = 17.6, paired_f_nexp = 1.2, paired_f_pval_exp = .0002,
  paired_f_pval_nexp = .28, paired_d_exp = .67, paired_d_nexp = .15, paired_g_exp = .66, paired_g_nexp = .15,
  paired_d_type = "change_score",
  med_exp = 10, q1_exp = 8, q3_exp = 12, min_exp = 4, max_exp = 16,
  med_nexp = 8, q1_nexp = 6, q3_nexp = 10, min_nexp = 2, max_nexp = 14,
  plot_mean_exp = 10, plot_mean_sd_lo_exp = 7, plot_mean_sd_up_exp = 13, plot_mean_nexp = 8,
  plot_mean_sd_lo_nexp = 4.8, plot_mean_sd_up_nexp = 11.2,
  plot_ancova_mean_exp = 10, plot_ancova_mean_sd_lo_exp = 7, plot_ancova_mean_sd_up_exp = 13,
  plot_ancova_mean_nexp = 8, plot_ancova_mean_sd_lo_nexp = 4.8, plot_ancova_mean_sd_up_nexp = 11.2,
  user_es_crude = .5, user_se_crude = .2, user_es_original_measure_crude = "d",
  user_es_adj = .5, user_se_adj = .2, user_es_original_measure_adj = "d",
  prop = .3, time_exp = 100, time_nexp = 120, baseline_rate = .1,
  cronbach_alpha = .85, n_items = 10, icc = .8, n_measurements = 2, omega = .85, omega_se = .02,
  sem = 3, sem_se = .3, sdc = 8, sdc_level = 95, sd_diff = 4, scale_sd = 10, reliability = .8)

sweep_call <- function(fn, a) {
  tryCatch(q(as.data.frame(do.call(fn, a))), error = function(e) structure(conditionMessage(e), class = "err"))
}

test_that("mM-01 / mM-02: every option of every exported route folds case and spaces, and an unknown value is an error", {
  ns <- asNamespace("metaConvert")
  allowed <- c(.method_option_values(), list(
    table_2x2_to_cor = "tetrachoric",
    alpha_to_es = c("bonett", "raw", "hakstian_whalen"), omega_to_es = c("bonett", "raw", "hakstian_whalen"),
    icc_to_es = c("bonett", "raw", "fisher_tf"), alpha_se_source = c("closed_form", "reported"),
    omega_se_source = c("reported", "closed_form"), agreement_se = c("compute", "drop"),
    prop_to_es = c("raw", "logit", "freeman_tukey"), sem_to_es = c("log", "raw"), sem_df = c("n", "nk"),
    med_to_mean = c("luo", "wan"), reliability_type = c("icc", "alpha", "omega")))
  # formals with a character default that are labels of the data, not options
  labels <- c("icc_type", "omega_type", "omega_estimator", "omega_matrix", "alpha_type", "paired_d_type",
              "user_es_target_measure_crude", "user_es_target_measure_adj", ".caller", ".info")
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
  # input sets of the user routes on which each option is read
  user_sets <- list(
    list(user_es_original_measure_SUF = "or", user_es_SUF = 2.5, user_ci_lo_SUF = 1.2, user_ci_up_SUF = 5.2,
         n_exp = 50, n_nexp = 50, n_sample = 100, n_cases = 30, user_es_target_measure_SUF = "r"),
    list(user_es_original_measure_SUF = "or", user_es_SUF = 2.5, user_ci_lo_SUF = 1.2, user_ci_up_SUF = 5.2,
         n_exp = 50, n_nexp = 50, n_cases = 30, baseline_risk = .2, user_es_target_measure_SUF = "logrr"),
    list(user_es_original_measure_SUF = "rr", user_es_SUF = 1.5, user_se_SUF = .2, n_exp = 50, n_nexp = 50,
         n_cases = 30, baseline_risk = .2, user_es_target_measure_SUF = "logor"),
    list(user_es_original_measure_SUF = "r", user_es_SUF = .4, user_se_SUF = .08, n_sample = 120, sd_iv = 1.5,
         unit_increase_iv = 1, user_es_target_measure_SUF = "g"),
    list(user_es_original_measure_SUF = "d", user_es_SUF = .5, user_se_SUF = .2, n_exp = 40, n_nexp = 60,
         user_es_target_measure_SUF = "r"),
    list(user_es_original_measure_SUF = "md", user_es_SUF = 2, user_se_SUF = .6, n_exp = 40, n_nexp = 60,
         user_es_target_measure_SUF = "g"),
    list(user_es_SUF = .8, user_se_SUF = .02, user_es_target_measure_SUF = "alpha"),
    list(user_es_SUF = .3, user_se_SUF = .04, user_es_target_measure_SUF = "prop"))
  bad <- character(0); n_checks <- 0L
  for (fn in routes) {
    fm <- formals(get(fn, envir = ns))
    # the scanner: an option formal the table does not know would escape the sweep
    chr <- names(fm)[vapply(fm, function(x) is.character(x) && length(x) == 1, TRUE)]
    unknown_formal <- setdiff(chr, c(names(allowed), labels))
    if (length(unknown_formal)) bad <- c(bad, paste(fn, "has option formal(s) not in the sweep:",
                                                    paste(unknown_formal, collapse = ", ")))
    opts <- intersect(names(fm), names(allowed))
    if (!length(opts)) next
    sets <- if (fn %in% c("es_from_user_crude", "es_from_user_adj")) {
      sc <- sub("es_from_user_", "", fn)
      c(list(sweep_vals[intersect(names(sweep_vals), names(fm))]),
        lapply(user_sets, function(s) { names(s) <- sub("SUF", sc, names(s)); s }))
    } else list(sweep_vals[intersect(names(sweep_vals), names(fm))])
    for (a in sets) {
      for (o in opts) {
        for (v in allowed[[o]]) {
          a1 <- a; a1[[o]] <- v
          ref <- sweep_call(fn, a1)
          if (inherits(ref, "err")) next      # not a value these inputs can take
          for (vv in c(toupper(v), paste0("  ", v, " "))) {
            a2 <- a; a2[[o]] <- vv
            got <- sweep_call(fn, a2); n_checks <- n_checks + 1L
            ok <- !inherits(got, "err") && isTRUE(all.equal(ref, got, check.attributes = FALSE))
            if (!ok) bad <- c(bad, sprintf("%s(%s = '%s') differs from '%s'", fn, o, vv, v))
          }
        }
        a3 <- a; a3[[o]] <- "xyz_unknown"
        n_checks <- n_checks + 1L
        if (!inherits(sweep_call(fn, a3), "err")) bad <- c(bad, sprintf("%s(%s = 'xyz_unknown') is no error", fn, o))
      }
    }
  }
  expect_gt(n_checks, 1500)
  expect_identical(unique(bad), character(0))
})

test_that("mM-03: a negative margin or cell is read as missing by every route that takes one, and a margin of 0 is data", {
  ns <- asNamespace("metaConvert")
  counts <- c("n_cases", "n_controls", "n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp")
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
  user_sets <- list(
    list(user_es_original_measure_SUF = "or", user_es_SUF = 2, user_se_SUF = .3, user_es_target_measure_SUF = "r"),
    list(user_es_original_measure_SUF = "or", user_es_SUF = 2, user_se_SUF = .3, user_es_target_measure_SUF = "g"),
    list(user_es_original_measure_SUF = "or", user_es_SUF = 2, user_se_SUF = .3, user_es_target_measure_SUF = "logrr"),
    list(user_es_original_measure_SUF = "rr", user_es_SUF = 1.5, user_se_SUF = .2, user_es_target_measure_SUF = "logor"),
    list(user_es_original_measure_SUF = "rd", user_es_SUF = .15, user_se_SUF = .05, user_es_target_measure_SUF = "rd"))
  bad <- character(0); n_checks <- 0L
  for (fn in routes) {
    fm <- names(formals(get(fn, envir = ns)))
    cc <- intersect(counts, fm)
    if (!length(cc)) next
    base <- sweep_vals[intersect(names(sweep_vals), fm)]
    sets <- if (fn %in% c("es_from_user_crude", "es_from_user_adj")) {
      sc <- sub("es_from_user_", "", fn)
      lapply(user_sets, function(s) {
        names(s) <- sub("SUF", sc, names(s))
        c(s, sweep_vals[c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls", "baseline_risk")])
      })
    } else list(base)
    for (a in sets) {
      for (k in intersect(cc, names(a))) {
        for (neg in c(-3, -40, -Inf)) {
          a_na <- a; a_na[[k]] <- NA_real_
          a_b <- a; a_b[[k]] <- neg
          n_checks <- n_checks + 1L
          if (!same_numbers(sweep_call(fn, a_b), sweep_call(fn, a_na)))
            bad <- c(bad, sprintf("%s(%s = %s) differs from NA", fn, k, format(neg)))
        }
      }
    }
  }
  expect_gt(n_checks, 100)
  expect_identical(unique(bad), character(0))
  # the reported case: n_cases = -32 beside n_controls = 69 gave the Bonett r 0.219 (NA: 0.251)
  a <- q(es_from_or_se(or = 2, logor_se = .3, n_exp = 40, n_nexp = 60, n_cases = -32, n_controls = 69,
                       n_sample = 100))
  b <- q(es_from_or_se(or = 2, logor_se = .3, n_exp = 40, n_nexp = 60, n_controls = 69, n_sample = 100))
  expect_equal(a$r, b$r)
  # a margin of 0 is zero events, not missing
  expect_identical(.count_or_na(c(-1, 0, 5, NA, -Inf)), c(NA, 0, 5, NA, NA))
})

test_that("mM-04: es_from_pearson_r() and es_from_spearman_rho() give no correlation beyond +-1", {
  for (v in c(1.2, -1.5)) {
    r <- q(es_from_pearson_r(pearson_r = v, n_sample = 100))
    expect_true(is.na(r$r))
    expect_true(is.na(r$z))
    expect_true(is.na(r$d))
    r <- q(es_from_spearman_rho(spearman_r = v, n_sample = 100))
    expect_true(is.na(r$r))
    expect_true(is.na(r$z))
    expect_true(is.na(r$d))
  }
  # a correlation of exactly +-1 is kept, without a standard error (C-05)
  r <- q(es_from_pearson_r(pearson_r = 1, n_sample = 100))
  expect_equal(r$r, 1)
  expect_true(is.na(r$r_se))
  r <- q(es_from_spearman_rho(spearman_r = -1, n_sample = 100))
  expect_equal(r$r, -1)
  expect_true(is.na(r$r_se))
})

test_that("mM-05: a negative or infinite pre/post SD gives what a missing SD gives, under every standardizer", {
  two <- list(mean_pre_exp = 8, mean_exp = 10, mean_pre_sd_exp = 3, mean_sd_exp = 4, mean_pre_nexp = 8,
              mean_nexp = 8, mean_pre_sd_nexp = 3, mean_sd_nexp = 3.2, n_exp = 40, n_nexp = 60,
              r_pre_post_exp = .6, r_pre_post_nexp = .6)
  one <- list(mean_pre_exp = 8, mean_exp = 10, mean_pre_sd_exp = 3, mean_sd_exp = 4, n_exp = 40,
              r_pre_post_exp = .6)
  for (m in c("bonett", "morris_drm", "morris_dz", "morris_dav")) {
    for (slot in c("mean_pre_sd_exp", "mean_sd_exp", "mean_pre_sd_nexp", "mean_sd_nexp")) {
      for (badv in c(-4, Inf)) {
        a <- two; a[[slot]] <- badv; a$pre_post_to_smd <- m
        b <- two; b[[slot]] <- NA_real_; b$pre_post_to_smd <- m
        expect_true(same_numbers(q(do.call(es_from_means_sd_pre_post, a)),
                                 q(do.call(es_from_means_sd_pre_post, b))), info = paste(m, slot, badv))
        if (slot %in% names(one)) {
          a <- one; a[[slot]] <- badv; a$pre_post_to_smd <- m
          b <- one; b[[slot]] <- NA_real_; b$pre_post_to_smd <- m
          expect_true(same_numbers(q(do.call(es_from_means_sd_pre_post_single_group, a)),
                                   q(do.call(es_from_means_sd_pre_post_single_group, b))),
                      info = paste("single group", m, slot, badv))
        }
      }
    }
  }
  # the reported case: d = 0.667 under bonett for mean_sd_exp = -4
  a <- two; a$mean_sd_exp <- -4
  expect_true(is.na(q(do.call(es_from_means_sd_pre_post, a))$d))
  # an SD of 0 in one slot is kept (the mean-change routes set the baseline SDs to 0)
  r <- q(es_from_mean_change_sd(mean_change_exp = 2, mean_change_nexp = .5, mean_change_sd_exp = 3,
                                mean_change_sd_nexp = 3, n_exp = 40, n_nexp = 60, r_pre_post_exp = .6,
                                r_pre_post_nexp = .6))
  expect_false(is.na(r$d))
})

test_that("mD-01 / mD-02 (route side): a user value outside the range of its measure gives no estimate, typed or with an empty label", {
  cases <- list(
    list(m = "rd", v = 15), list(m = "rd", v = -1.2), list(m = "r", v = 1.5), list(m = "rp", v = 1.3),
    list(m = "nnt", v = 0.5), list(m = "prop", v = 1.2), list(m = "prop", v = -0.1),
    list(m = "alpha", v = 1.05), list(m = "omega", v = 1.2), list(m = "omega", v = -0.2),
    list(m = "icc", v = 1.1), list(m = "icc", v = -1.5))
  for (sc in c("crude", "adj")) {
    for (cs in cases) {
      for (lab in list(cs$m, NA_character_)) {
        a <- list(user_es_original_measure_SUF = lab, user_es_SUF = cs$v, user_se_SUF = 0.05,
                  user_es_target_measure_SUF = cs$m, alpha_to_es = "raw", omega_to_es = "raw",
                  icc_to_es = "raw")
        names(a) <- sub("SUF", sc, names(a))
        fn <- if (sc == "crude") es_from_user_crude else es_from_user_adj
        expect_warning(r <- suppressMessages(do.call(fn, a)), "outside the range of the measure",
                       info = paste(sc, cs$m, cs$v, lab))
        expect_true(is.na(r[[cs$m]]), info = paste(sc, cs$m, cs$v, lab))
        expect_true(is.na(r[[paste0(cs$m, "_se")]]), info = paste(sc, cs$m, cs$v, lab))
      }
    }
    # a value inside the range is kept, typed or not
    r <- user_call(sc, user_es_original_measure_SUF = NA, user_es_SUF = 0.15, user_se_SUF = 0.05,
                   user_es_target_measure_SUF = "rd")
    expect_equal(c(r$rd, r$rd_se), c(0.15, 0.05))
    r <- user_call(sc, user_es_original_measure_SUF = "omega", user_es_SUF = 0.8, user_se_SUF = 0.05,
                   user_es_target_measure_SUF = "omega", omega_to_es = "raw")
    expect_equal(c(r$omega, r$omega_se), c(0.8, 0.05))
    # a correlation of exactly 1 with an empty label is kept without a standard error, as a typed one
    for (lab in list("r", NA_character_)) {
      a <- list(user_es_original_measure_SUF = lab, user_es_SUF = 1, user_se_SUF = 0.05,
                user_es_target_measure_SUF = "r")
      names(a) <- sub("SUF", sc, names(a))
      expect_warning(r <- suppressMessages(do.call(if (sc == "crude") es_from_user_crude else es_from_user_adj, a)),
                     "correlation of 1 or -1")
      expect_equal(r$r, 1)
      expect_true(is.na(r$r_se))
    }
  }
})
