# Seventh correction round of the broad audit of 59f8bb0 (findings b of the verification of 2026-11-27),
# corrector R2: the guidance and the records. Every block fails on verif6/tree_fix6
# (audit/2026-11-16-audit-large/fix7/R2/proof_pre.txt).
skip_on_cran()

.r2_q <- function(e) suppressWarnings(suppressMessages(e))
.r2_run <- function(d, m, ...) {
  res <- .r2_q(convert_df(d, measure = m, verbose = FALSE, ...))
  s <- .r2_q(summary(res, flags = TRUE, guidance = TRUE))
  list(res = res, s = s, rec = attr(res, "user_no_se"))
}
.r2_line <- function(r, sc) {
  x <- r$rec[r$rec$scope == sc, , drop = FALSE]
  x[order(x$row), , drop = FALSE]
}
# Hedges' correction, exact (gamma) form
.r2_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))

test_that("bB-01: the probe of the study's standard error runs on finite values only, one level at most", {
  # every call of .user_se_lifts(), the route's own and the probe's, counted
  orig <- get(".user_se_lifts", envir = asNamespace("metaConvert"))
  n <- 0L
  local_mocked_bindings(.user_se_lifts = function(...) {
    n <<- n + 1L
    orig(...)
  }, .package = "metaConvert")
  call_g <- function(es, target = "g", type = "g") {
    n <<- 0L
    out <- .r2_q(es_from_user_crude(user_es_original_measure_crude = type, user_es_crude = es,
                                    user_es_target_measure_crude = target, n_exp = 2, n_nexp = 1))
    list(out = out, calls = n)
  }
  # the fiche: an infinite g at 2 + 1 under g (Hedges' correction on 1 df): the route, and no probe
  a <- call_g(Inf)
  expect_lte(a$calls, 2L)
  rec <- attr(a$out, "user_no_se")
  expect_identical(c(rec$reason, rec$needs), c("df_le_1", NA))
  expect_lte(call_g(-Inf, target = "d")$calls, 2L)
  expect_lte(call_g(Inf, type = NA)$calls, 2L)
  # ten rows, one infinite: one probe over the nine finite values, which are lifted by their SE
  n <- 0L
  ten <- .r2_q(es_from_user_crude(user_es_original_measure_crude = rep("g", 10),
                                  user_es_crude = c(seq(0.1, 0.9, 0.1), Inf), user_es_target_measure_crude = "g",
                                  n_exp = 2, n_nexp = 1))
  expect_identical(n, 2L)
  r10 <- attr(ten, "user_no_se")
  r10 <- r10[order(r10$row), ]
  expect_identical(r10$needs, c(rep("user_se_crude", 9), NA))
  # the adjusted route too
  n <- 0L
  .r2_q(es_from_user_adj(user_es_original_measure_adj = "d", user_es_adj = Inf, user_es_target_measure_adj = "d",
                         n_exp = 3, n_nexp = 3, n_cov_ancova = 3, cov_outcome_r = 0.5))
  expect_lte(n, 2L)
  # the asymmetric case: a finite value is still probed, and its SE named (cB-01)
  b <- call_g(0.5)
  expect_identical(b$calls, 2L)
  expect_identical(attr(b$out, "user_no_se")$needs, "user_se_crude")
})

test_that("bB-02: under z a biserial correlation above 1 is said before a missing cov_outcome_r", {
  d <- data.frame(study_id = "a", user_es_adj = 2.2, user_es_original_measure_adj = "g", n_exp = 5, n_nexp = 5,
                  n_cov_ancova = 2)
  # the biserial correlation of the d behind the g, at its groups (Jacobs & Viechtbauer 2017), whatever R:
  # d = g / J(N - 2 - q), r_pb = d / sqrt(d^2 + (N^2 - 2N) / (n1 n2)), r_bis = r_pb sqrt(pq) / phi(qnorm(p))
  dd <- 2.2 / .r2_J(10 - 2 - 2)
  r_pb <- dd / sqrt(dd^2 + (100 - 20) / 25)
  expect_gt(r_pb * 0.5 / stats::dnorm(0), 1)
  r <- .r2_run(d, "z")
  l <- .r2_line(r, "adjusted")
  expect_identical(c(l$reason, l$needs), c("cor_out_of_range", NA))
  g <- r$s$es_guidance_adjusted
  expect_match(g, "converted to a correlation outside -1 to 1", fixed = TRUE)
  expect_false(grepl("cov_outcome_r", g, fixed = TRUE))
  # what the record no longer asks gives nothing: with cov_outcome_r the value is still out of range
  for (R in c(0, 0.5, 0.9)) {
    rR <- .r2_run(transform(d, cov_outcome_r = R), "z")
    expect_true(is.na(rR$s$es_adjusted), info = R)
    expect_identical(.r2_line(rR, "adjusted")$reason, "cor_out_of_range", info = R)
  }
  # the same value in the crude scope says the same
  rc <- .r2_run(data.frame(study_id = "a", user_es_crude = 2.2, user_es_original_measure_crude = "g", n_exp = 5,
                           n_nexp = 5), "z")
  expect_identical(.r2_line(rc, "crude")$reason, "cor_out_of_range")
  # a direct call gives the same record
  dc <- .r2_q(es_from_user_adj(user_es_original_measure_adj = "g", user_es_adj = 2.2, user_es_target_measure_adj = "z",
                               n_exp = 5, n_nexp = 5, n_cov_ancova = 2))
  expect_identical(c(attr(dc, "user_no_se")$reason, attr(dc, "user_no_se")$needs), c("cor_out_of_range", NA))
  # a d of 1.8 at 2 + 1 with no covariate (the second case of the fiche)
  r2 <- .r2_run(data.frame(study_id = "b", user_es_adj = 1.8, user_es_original_measure_adj = "d", n_exp = 2,
                           n_nexp = 1, n_cov_ancova = 0), "z")
  expect_identical(.r2_line(r2, "adjusted")$reason, "cor_out_of_range")
  # the asymmetric case: a g whose biserial correlation is inside -1 to 1 still needs cov_outcome_r, and,
  # added, gives its z
  d5 <- transform(d, user_es_adj = 0.5)
  l5 <- .r2_line(.r2_run(d5, "z"), "adjusted")
  expect_identical(c(l5$reason, l5$needs), c("no_cov_outcome_r", "cov_outcome_r"))
  expect_false(is.na(.r2_run(transform(d5, cov_outcome_r = 0.5), "z")$s$es_adjusted))
  # under d nothing changes: no correlation is read
  ld <- .r2_line(.r2_run(d, "d"), "adjusted")
  expect_identical(c(ld$reason, ld$needs), c("no_cov_outcome_r", "cov_outcome_r"))
})

test_that("bB-03: an estimate built beside a single bound stays inside its range on both sides", {
  rv <- function(add, row) unlist(metaConvert:::.guidance_replay_values(add, row))
  # the fiche: an upper bound of 0.40 beside a baseline risk of 0.15, whose risk differences lie in -0.85 to
  # 0.15: the estimate is read from the end of the range, 0.15 minus the stand-in half-width
  h <- (metaConvert:::.guidance_stand_in()$rd_ci_up - metaConvert:::.guidance_stand_in()$rd_ci_lo) / 2
  v <- rv(c("rd", "rd_ci_lo"), list(baseline_risk = 0.15, rd_ci_up = 0.40))
  expect_true(v[["rd"]] > -0.85 && v[["rd"]] < 0.15)
  expect_equal(unname(v[["rd"]]), 0.15 - h)
  # a lower bound of -0.40 beside 0.9 (risk differences in -0.1 to 0.9)
  v <- rv(c("rd", "rd_ci_up"), list(baseline_risk = 0.9, rd_ci_lo = -0.40))
  expect_true(v[["rd"]] > -0.1 && v[["rd"]] < 0.9)
  # a bound below -1 without a baseline risk
  v <- rv(c("rd", "rd_ci_up"), list(rd_ci_lo = -1.15))
  expect_true(v[["rd"]] > -1 && v[["rd"]] < 1)
  # a risk ratio beside a lower bound and a baseline risk: its exposed risk, the ratio times the baseline
  # risk, below 1 (with 0.4, the ratio below 2.5)
  v <- rv(c("rr", "rr_ci_up"), list(baseline_risk = 0.4, rr_ci_lo = 1.5))
  expect_lt(v[["rr"]] * 0.4, 1)
  expect_gt(v[["rr"]], 1.5)
  # the advice kept through convert_df() + summary(), and followed it gives the odds ratio
  d <- data.frame(study_id = "r", n_exp = 100, n_nexp = 100, rr = 10, logrr_se = 0.3, baseline_risk = 0.15,
                  rd_ci_up = 0.40, rr_to_or = "grant")
  expect_match(.r2_run(d, "or")$s$es_guidance_crude, "Risk difference + confidence interval: add 'rd' + 'rd_ci_lo'",
               fixed = TRUE)
  expect_equal(.r2_run(transform(d, rd = 0.05, rd_ci_lo = -0.30), "or")$s$es_crude, (0.1 / 0.9) / (0.15 / 0.85),
               tolerance = 1e-6)
  d2 <- transform(d, baseline_risk = 0.9, rd_ci_up = NA, rd_ci_lo = -0.40)
  expect_match(.r2_run(d2, "or")$s$es_guidance_crude, "Risk difference + confidence interval: add 'rd' + 'rd_ci_up'",
               fixed = TRUE)
  expect_equal(.r2_run(transform(d2, rd = -0.05, rd_ci_up = 0.30), "or")$s$es_crude, (0.95 / 0.05) / (0.9 / 0.1),
               tolerance = 1e-6)
  # the asymmetric cases: a bound far from the ends keeps the stand-in half-width, and so does a risk ratio
  # whose half-width stays below 1 / baseline_risk
  expect_equal(unname(rv(c("rd", "rd_ci_lo"), list(rd_ci_up = 0.1, baseline_risk = 0.15))[["rd"]]), 0.1 - h)
  f <- sqrt(metaConvert:::.guidance_stand_in()$rr_ci_up / metaConvert:::.guidance_stand_in()$rr_ci_lo)
  expect_equal(unname(rv(c("rr", "rr_ci_up"), list(baseline_risk = 0.2, rr_ci_lo = 1.2))[["rr"]]), 1.2 * f)
})

test_that("bB-04: the route warnings of a user value name the measure as convert_df() received it", {
  grab <- function(expr) {
    w <- character(0)
    withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    w
  }
  w <- grab(convert_df(data.frame(study_id = "a", user_es_adj = 0.6, user_es_original_measure_adj = "g", n_exp = 3,
                                  n_nexp = 3, n_cov_ancova = 3, cov_outcome_r = 0.5), measure = "or", verbose = FALSE))
  expect_false(any(grepl("measure = 'logor'", w, fixed = TRUE)))
  expect_true(any(grepl("give no estimate under measure = 'or': Hedges' correction", w, fixed = TRUE)))
  # the Mathur sister
  w2 <- grab(convert_df(data.frame(study_id = "a", user_es_crude = 0.3, user_es_original_measure_crude = "r",
                                   n_sample = 50, cor_to_smd = "mathur"), measure = "or", verbose = FALSE))
  expect_false(any(grepl("measure = 'logor'", w2, fixed = TRUE)))
  expect_true(any(grepl("under measure = 'or' with cor_to_smd = 'mathur'", w2, fixed = TRUE)))
  # the asymmetric case: under g the measure is g
  w3 <- grab(convert_df(data.frame(study_id = "a", user_es_adj = 0.6, user_es_original_measure_adj = "g", n_exp = 3,
                                   n_nexp = 3, n_cov_ancova = 3, cov_outcome_r = 0.5), measure = "g", verbose = FALSE))
  expect_true(any(grepl("give no estimate under measure = 'g': Hedges' correction", w3, fixed = TRUE)))
})

test_that("bF-01 (bG-01): a mixed row has the group sizes its SD route received, and is asked the others", {
  # the fiche: an SE in one group, an SD in the other without its size, under md and d: the row entered with
  # two SEs or two SDs is told to add n_nexp, and so is this one
  d <- data.frame(study_id = "B", n_exp = 30, mean_exp = 50, mean_se_exp = 10 / sqrt(30), mean_nexp = 40,
                  mean_sd_nexp = 9)
  for (m in c("md", "d")) {
    g <- .r2_run(d, m)$s$es_guidance_crude
    expect_match(g, "Means + SEs of two groups [complete input]: only add 'n_nexp'", fixed = TRUE, info = m)
    expect_false(grepl("do not name", g, fixed = TRUE), info = m)
    g_sd <- .r2_run(transform(d, mean_se_exp = NA, mean_sd_exp = 10), m)$s$es_guidance_crude
    expect_match(g_sd, "Means + SDs of two groups [complete input]: only add 'n_nexp'", fixed = TRUE, info = m)
    # followed, the advice gives the estimate (an md of 10)
    s_ok <- .r2_run(transform(d, n_nexp = 30), m)$s
    expect_false(is.na(s_ok$es_crude), info = m)
  }
  # bG-01: an SD in one group, an interval in the other, the group of the SD without its size beside n_sample
  # (an interval route completes no group): the same row with two intervals is told to add n_exp
  h <- stats::qt(.975, 29) * 10 / sqrt(30)
  dg <- data.frame(n_nexp = 30, n_sample = 60, mean_exp = 50, mean_sd_exp = 10, mean_nexp = 40,
                   mean_ci_lo_nexp = 40 - h, mean_ci_up_nexp = 40 + h)
  g <- .r2_run(dg, "d")$s$es_guidance_crude
  expect_match(g, "Means + CIs of two groups [complete input]: only add 'n_exp'", fixed = TRUE)
  expect_false(grepl("do not name", g, fixed = TRUE))
  g_ci <- .r2_run(transform(dg, mean_sd_exp = NA, mean_ci_lo_exp = 50 - h, mean_ci_up_exp = 50 + h), "d")$s$es_guidance_crude
  expect_match(g_ci, "Means + CIs of two groups [complete input]: only add 'n_exp'", fixed = TRUE)
  expect_equal(.r2_run(transform(dg, n_exp = 30), "d")$s$es_crude, 1, tolerance = 1e-3)
  # the sister under an SE route: nothing to complete the group from (no n_sample, or one that leaves 1)
  for (ns in c(NA, 31)) {
    gz <- .r2_run(data.frame(n_nexp = 30, n_sample = ns, mean_exp = 50, mean_sd_exp = 10, mean_nexp = 40,
                             mean_se_nexp = 10 / sqrt(30)), "d")$s$es_guidance_crude
    expect_match(gz, "Means + SEs of two groups [complete input]: only add 'n_exp'", fixed = TRUE, info = format(ns))
    expect_false(grepl("do not name", gz, fixed = TRUE), info = format(ns))
  }
  # mean changes and pre/post means of two groups
  dc <- data.frame(n_exp = 30, mean_change_exp = -6, mean_change_se_exp = 8 / sqrt(30), mean_change_nexp = -2,
                   mean_change_sd_nexp = 7)
  expect_match(.r2_run(dc, "d")$s$es_guidance_crude, "Mean change + SEs of two groups [complete input]: only add 'n_nexp'",
               fixed = TRUE)
  dp <- data.frame(n_exp = 30, mean_pre_exp = 56, mean_exp = 50, mean_pre_sd_exp = 11, mean_se_exp = 10 / sqrt(30),
                   mean_pre_nexp = 46, mean_nexp = 44, mean_pre_sd_nexp = 10, mean_sd_nexp = 9)
  expect_match(.r2_run(dp, "d")$s$es_guidance_crude,
               "Pre/post means + SEs of two groups [complete input]: only add 'n_nexp'", fixed = TRUE)
  # two families of one row read different sizes: the endpoint means (an SE beside an SD) by the SE route, which
  # completes the exposed group of 2 from n_sample, the changes (an SD beside an interval) by the CI route, which
  # does not. The record keeps one size per row (the completed one): the CI route is still told to add it
  hc <- stats::qt(.975, 29) * 7 / sqrt(30)
  d2f <- data.frame(study_id = "two", n_nexp = 30, n_sample = 32, mean_exp = 110, mean_se_exp = 10 / sqrt(2),
                    mean_nexp = 50, mean_sd_nexp = 10, mean_change_exp = -6, mean_change_sd_exp = 8,
                    mean_change_nexp = -2, mean_change_ci_lo_nexp = -2 - hc, mean_change_ci_up_nexp = -2 + hc)
  r2f <- .r2_run(d2f, "z")
  expect_true(attr(r2f$res, "mixed_dispersion")$rows$mean_change_ci[1])
  expect_match(r2f$s$es_guidance_crude, "Mean change + CIs of two groups [complete input]: only add 'n_exp'", fixed = TRUE)
  # the asymmetric case: a mixed row with its sizes keeps its cause (cF-03), and a size completed from n_sample
  # on an SE route gives the estimate
  dm <- data.frame(study_id = "mixed", n_exp = 2, n_nexp = 12, mean_change_exp = 10, mean_change_nexp = 2,
                   mean_change_sd_exp = 5, mean_change_se_nexp = 6 / sqrt(12))
  expect_match(.r2_run(dm, "g")$s$es_guidance_crude, "Mean change + SEs of two groups [complete input] gives no effect size.",
               fixed = TRUE)
  expect_false(is.na(.r2_run(data.frame(n_nexp = 30, n_sample = 60, mean_exp = 50, mean_sd_exp = 10, mean_nexp = 40,
                                        mean_se_nexp = 10 / sqrt(30)), "d")$s$es_crude))
  # an object of an earlier version, without the sizes of the record: the route is read complete, as before
  res <- .r2_q(convert_df(d, measure = "d", verbose = FALSE))
  mx <- attr(res, "mixed_dispersion"); mx$n <- NULL; attr(res, "mixed_dispersion") <- mx
  g_old <- .r2_q(summary(res, guidance = TRUE))$es_guidance_crude
  expect_match(g_old, "Means + SEs of two groups [complete input] gives no effect size", fixed = TRUE)
})

test_that("bF-05: a route that completes a group from n_sample reads the sizes it reads, in the guidance", {
  # the fiche: changes with their SEs under g, n_exp 2 and n_sample 32: the route completes the other group of
  # 30 and corrects the group of 2 by J(1), which does not exist: the cause is said, not "only add 'n_nexp'"
  d <- data.frame(n_exp = 2, n_sample = 32, mean_change_exp = 10, mean_change_nexp = 2,
                  mean_change_se_exp = 5 / sqrt(2), mean_change_se_nexp = 6 / sqrt(30))
  r <- .r2_run(d, "g")
  g <- r$s$es_guidance_crude
  expect_false(grepl("only add 'n_nexp'", g, fixed = TRUE))
  expect_match(g, "Mean change + SEs of two groups [complete input] gives no effect size.", fixed = TRUE)
  expect_match(g, "J(n - 1)", fixed = TRUE)
  # what the advice asked, followed, gave nothing
  expect_true(is.na(.r2_run(transform(d, n_nexp = 30), "g")$s$es_crude))
  # the group of 2 completed from n_sample: the record names it by the columns it was read from
  r2 <- .r2_run(transform(d, n_exp = NA, n_nexp = 30), "g")
  ne <- attr(r2$res, "no_estimate")
  expect_identical(ne$cause[ne$method == "mean_change_se"], "j_one_df")
  expect_match(r2$s$es_guidance_crude, "with 'n_sample' = 32 and 'n_nexp' = 30 (an exposed group of 2) under measure = 'g'",
               fixed = TRUE)
  # endpoint means and changes under z at a d whose biserial correlation exceeds 1: no advice that gives nothing
  for (dz in list(data.frame(n_exp = 30, n_sample = 60, mean_exp = 110, mean_nexp = 50, mean_se_exp = 10 / sqrt(30),
                             mean_se_nexp = 10 / sqrt(30)),
                  data.frame(n_exp = 30, n_sample = 60, mean_change_exp = 40, mean_change_nexp = 0,
                             mean_change_se_exp = 5 / sqrt(30), mean_change_se_nexp = 5 / sqrt(30)))) {
    gz <- .r2_run(dz, "z")$s$es_guidance_crude
    expect_false(grepl("only add 'n_nexp'", gz, fixed = TRUE))
    expect_true(is.na(.r2_run(transform(dz, n_nexp = 30), "z")$s$es_crude))
  }
  # n_sample alone beside two SEs: one group completes the other, so one size is asked
  da <- data.frame(n_sample = 60, mean_exp = 110, mean_nexp = 50, mean_se_exp = 10 / sqrt(30), mean_se_nexp = 10 / sqrt(30))
  expect_match(.r2_run(da, "d")$s$es_guidance_crude, "Means + SEs of two groups [complete input]: only add 'n_exp'",
               fixed = TRUE)
  expect_false(is.na(.r2_run(transform(da, n_exp = 30), "d")$s$es_crude))
  # the asymmetric cases: an n_sample that leaves one participant completes nothing, and the size is asked;
  # under md the standard errors need no size
  ds <- transform(da, n_sample = 31, n_exp = 30)
  expect_match(.r2_run(ds, "d")$s$es_guidance_crude, "Means + SEs of two groups [complete input]: only add 'n_nexp'",
               fixed = TRUE)
  expect_false(is.na(.r2_run(data.frame(mean_exp = 110, mean_nexp = 50, mean_se_exp = 10 / sqrt(30),
                                        mean_se_nexp = 10 / sqrt(30)), "md")$s$es_crude))
  gm <- .r2_run(data.frame(mean_exp = 110, mean_nexp = 50, mean_se_exp = 10 / sqrt(30), md_sd = 3), "md")$s$es_guidance_crude
  expect_match(gm, "Means + SEs of two groups: add 'mean_se_nexp';", fixed = TRUE)
  # the table of the guidance reads the routes of .n_sample_fill_routes() (interface I-J1): their sizes are a
  # set of alternatives with n_sample, never two fixed columns
  ns <- asNamespace("metaConvert")
  expect_true(exists(".n_sample_fill_routes", envir = ns, inherits = FALSE))
  if (exists(".n_sample_fill_routes", envir = ns, inherits = FALSE)) {
    mc <- metaConvert:::.method_required_columns()
    fill <- intersect(get(".n_sample_fill_routes", envir = ns)(), names(mc))
    expect_true(length(fill) >= 6L)
    for (m in fill) {
      expect_false(any(c("n_exp", "n_nexp") %in% mc[[m]]$shared), info = m)
      expect_true(any(vapply(mc[[m]]$shared_any, function(s) setequal(s, c("n_exp", "n_sample")), logical(1))), info = m)
    }
  }
})
