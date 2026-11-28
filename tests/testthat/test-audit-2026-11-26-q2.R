# Sixth correction round of the broad audit of 59f8bb0 (findings c of the verification of 2026-11-26),
# corrector Q2: the guidance and the records. Every block fails on verif5/tree_fix5 but cH-07, a guard
# pin that passes there and fails on the mutant of its fiche (audit/2026-11-16-audit-large/fix6/Q2).
skip_on_cran()

.q2_q <- function(e) suppressWarnings(suppressMessages(e))
.q2_run <- function(d, m, ...) {
  res <- .q2_q(convert_df(d, measure = m, verbose = FALSE, ...))
  s <- .q2_q(summary(res, flags = TRUE, guidance = TRUE))
  list(res = res, s = s, rec = attr(res, "user_no_se"))
}
.q2_line <- function(r, sc) {
  x <- r$rec[r$rec$scope == sc, , drop = FALSE]
  x[order(x$row), , drop = FALSE]
}
# Hedges' correction, exact (gamma) form
.q2_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))

test_that("cG-01: a cause that holds whatever is added is said before a missing cov_outcome_r", {
  # the fiche: an adjusted md without its SE, 3 + 3 with 3 covariates (1 residual df) under g, and its
  # sisters of the fiche's grid (2 + 1 without covariate, 20 + 20 with 37 covariates)
  d <- data.frame(study_id = c("A", "C", "D"), n_exp = c(3, 2, 20), n_nexp = c(3, 1, 20),
                  n_cov_ancova = c(3, 0, 37), user_es_adj = 2.1, user_es_original_measure_adj = "md")
  r <- .q2_run(d, "g")
  ra <- .q2_line(r, "adjusted")
  expect_identical(ra$reason, rep("df_le_1", 3))
  expect_true(all(is.na(ra$needs)))
  expect_equal(ra$df, c(1, 1, 1))
  for (i in 1:3) {
    g <- r$s$es_guidance_adjusted[i]
    expect_match(g, "Hedges' correction needs more than 1 degree of freedom (n_exp + n_nexp - 2 - n_cov_ancova = 1)",
                 fixed = TRUE)
    expect_false(grepl("cov_outcome_r", g, fixed = TRUE))
    expect_false(grepl("user_se_adj", g, fixed = TRUE))
  }
  # what the record asked for, added: no g (Hedges' correction on 1 df), whatever the correlation
  r2 <- .q2_run(transform(d, user_se_adj = 0.9, cov_outcome_r = 0.5), "g")
  expect_true(all(is.na(r2$s$es_adjusted)))
  expect_identical(.q2_line(r2, "adjusted")$reason, rep("df_le_1", 3))
  # an md given with n_sample alone: the df any two groups give, n_sample - 2 - q, is said before the
  # groups it lacks (1 df under g, none under d)
  dn <- data.frame(study_id = c("a", "b"), n_sample = c(5, 4), n_cov_ancova = 2, user_es_adj = 2.1,
                   user_es_original_measure_adj = "md")
  rn <- .q2_line(.q2_run(dn[1, ], "g"), "adjusted")
  expect_identical(c(rn$reason, rn$needs), c("df_le_1", NA))
  rd <- .q2_line(.q2_run(dn[2, ], "d"), "adjusted")
  expect_identical(c(rd$reason, rd$needs), c("no_residual_df", NA))
  # the d and g of Q6 (no SE): Hedges' correction before a missing cov_outcome_r
  dq <- data.frame(study_id = c("d", "g"), n_exp = 3, n_nexp = 3, n_cov_ancova = 3, user_es_adj = 0.5,
                   user_es_original_measure_adj = c("d", "g"))
  rq <- .q2_line(.q2_run(dq, "g"), "adjusted")
  expect_identical(rq$reason, c("df_le_1", "df_le_1"))
  expect_true(is.na(rq$needs[1]))
  # the direct call gives the same record
  dc <- .q2_q(es_from_user_adj(user_es_original_measure_adj = "md", user_es_adj = 2.1, n_exp = 3, n_nexp = 3,
                               n_cov_ancova = 3, user_es_target_measure_adj = "g"))
  expect_identical(attr(dc, "user_no_se")$reason, "df_le_1")
  expect_true(is.na(attr(dc, "user_no_se")$needs))
  # the asymmetric case: 2 residual df (2 covariates) under g, no SE nor cov_outcome_r: asked for both,
  # and both added give the g of an adjusted md (Borenstein 2009, eq. 12.24 and 12.26): the SD of the
  # residuals 0.9 / sqrt(1/3 + 1/3), the d 2.1 sqrt(1 - 0.5^2) / that SD, times J(2)
  d2 <- data.frame(study_id = "c", n_exp = 3, n_nexp = 3, n_cov_ancova = 2, user_es_adj = 2.1,
                   user_es_original_measure_adj = "md")
  l2 <- .q2_line(.q2_run(d2, "g"), "adjusted")
  expect_identical(c(l2$reason, l2$needs), c("no_se", "user_se_adj + cov_outcome_r"))
  g2 <- .q2_run(transform(d2, user_se_adj = 0.9, cov_outcome_r = 0.5), "g")$s$es_adjusted
  expect_equal(g2, .q2_J(2) * 2.1 * sqrt(1 - 0.5^2) / (0.9 / sqrt(1 / 3 + 1 / 3)), tolerance = 1e-6)
})

test_that("cB-04: the note of an adjusted value on 1 df names its native column", {
  base <- data.frame(study_id = "a", user_es_adj = 3, user_es_original_measure_adj = "md", n_exp = 3,
                     n_nexp = 3, n_cov_ancova = 3, cov_outcome_r = 0.5)
  f <- .q2_run(base, "g")$s$flags_adjusted
  expect_match(f, "Hedges' correction is undefined when n_exp + n_nexp - 2 - n_cov_ancova is 1 or less (here 1), as for 'ancova_md'",
               fixed = TRUE)
  expect_false(grepl("'cohen_d' and 'hedges_g'", f, fixed = TRUE))
  for (tp in c("d", "g")) {
    f <- .q2_run(transform(base, user_es_adj = 0.5, user_es_original_measure_adj = tp), "g")$s$flags_adjusted
    expect_match(f, "(here 1), as for 'cohen_d_adj'", fixed = TRUE, info = tp)
    expect_false(grepl("'cohen_d' and 'hedges_g'", f, fixed = TRUE), info = tp)
  }
  # the warning of the route says the same, in a direct call
  expect_warning(es_from_user_adj(user_es_original_measure_adj = "d", user_es_adj = 0.5, n_exp = 3, n_nexp = 3,
                                  n_cov_ancova = 3, cov_outcome_r = 0.5, user_es_target_measure_adj = "g"),
                 "are 1 or less, as for 'cohen_d_adj'", fixed = TRUE)
  # the crude scope keeps the columns it reads
  fc <- .q2_run(data.frame(study_id = "a", user_es_crude = 0.5, user_es_original_measure_crude = "g",
                           n_exp = 2, n_nexp = 1), "g")$s$flags_crude
  expect_match(fc, "(here 1), as on the 'cohen_d' and 'hedges_g' columns", fixed = TRUE)
})

test_that("cB-02: under nnt the null effect sets no condition on the baseline risk", {
  rows <- list(data.frame(study_id = "s", n_exp = 100, n_nexp = 100, rr = 1, rr_ci_lo = 0.8, rr_ci_up = 1.25),
               data.frame(study_id = "a", rr = 1, logrr_se = 0.2, n_exp = 100, n_nexp = 100),
               data.frame(study_id = "o", or = 1, logor_se = 0.2, n_exp = 100, n_nexp = 100),
               # (beside a baseline risk, a risk ratio of 1 without its precision: a partial input)
               data.frame(study_id = "b", rr = 1, n_exp = 100, n_nexp = 100, baseline_risk = 0.3))
  for (d in rows) {
    g <- .q2_run(d, "nnt")$s$es_guidance_crude
    expect_false(grepl("of 1 with 'baseline_risk'", g, fixed = TRUE), info = d$study_id)
    expect_match(g, paste0("a risk difference of 0, or an odds ratio or a risk ratio of 1, whatever the baseline risk, ",
                           "has no finite number needed to treat"), fixed = TRUE, info = d$study_id)
  }
  # the note of a user value with its SE: the same text
  f <- .q2_run(data.frame(study_id = "u", user_es_crude = 1, user_se_crude = 0.2, user_es_original_measure_crude = "rr",
                          n_exp = 100, n_nexp = 100), "nnt")$s$flags_crude
  expect_false(grepl("of 1 with 'baseline_risk'", f, fixed = TRUE))
  expect_match(f, "or a risk ratio of 1, whatever the baseline risk, has no finite number needed to treat", fixed = TRUE)
})

test_that("cH-07: a ratio of 1 without a baseline risk names none before 'under measure'", {
  g <- .q2_run(data.frame(study_id = "a", rr = 1, logrr_se = 0.2, n_exp = 100, n_nexp = 100), "nnt")$s$es_guidance_crude
  lead <- sub(" under measure = 'nnt'.*$", "", g)
  expect_identical(lead, "'rr' = 1")
  expect_false(grepl("baseline_risk", lead, fixed = TRUE))
  # the odds ratio, and the two together
  g2 <- .q2_run(data.frame(study_id = "a", rr = 1, logrr_se = 0.2, or = 1, logor_se = 0.2, n_exp = 100, n_nexp = 100),
                "nnt")$s$es_guidance_crude
  expect_identical(sub(" under measure = 'nnt'.*$", "", g2), "'rr' = 1 and 'or' = 1")
  # the asymmetric case: beside a baseline risk the routes read, it is named (a risk ratio without its
  # precision: with it the input is complete, and the note of its route says the null effect)
  g3 <- .q2_run(data.frame(study_id = "a", rr = 1, n_exp = 100, n_nexp = 100, baseline_risk = 0.3),
                "nnt")$s$es_guidance_crude
  expect_identical(sub(" under measure = 'nnt'.*$", "", g3), "'rr' = 1 with 'baseline_risk' = 0.3")
})

test_that("cB-03: a risk difference built beside a single bound lies within its range", {
  rv <- function(add, row) unlist(metaConvert:::.guidance_replay_values(add, row))
  # beside an upper bound of -0.82: half-way between the bound and -1 (the stand-in half-width, 0.187,
  # would cross -1)
  v <- rv(c("rd", "rd_ci_lo"), list(rd_ci_up = -0.82))
  expect_equal(unname(v[["rd"]]), (-0.82 - 1) / 2)
  expect_true(v[["rd"]] > -1 && v[["rd"]] < -0.82)
  expect_gte(unname(v[["rd_ci_lo"]]), -1)
  v <- rv(c("rd", "rd_ci_up"), list(rd_ci_lo = 0.85))
  expect_equal(unname(v[["rd"]]), (0.85 + 1) / 2)
  expect_lte(unname(v[["rd_ci_up"]]), 1)
  # beside a baseline risk, the risk of the exposed group baseline_risk - rd stays inside 0 to 1: with
  # 0.15, the rd lies in -0.85 to 0.15, so half-way between -0.82 and -0.85
  v <- rv(c("rd", "rd_ci_lo"), list(rd_ci_up = -0.82, baseline_risk = 0.15))
  expect_equal(unname(v[["rd"]]), (-0.82 - 0.85) / 2)
  # the asymmetric case: a bound far from the ends keeps the stand-in half-width
  h <- (metaConvert:::.guidance_stand_in()$rd_ci_up - metaConvert:::.guidance_stand_in()$rd_ci_lo) / 2
  expect_equal(unname(rv(c("rd", "rd_ci_lo"), list(rd_ci_up = 0.1))[["rd"]]), 0.1 - h)
  # the row of the fiche: the advice is kept, and followed with those values it gives the odds ratio of
  # an exposed risk of 0.15 + 0.835 = 0.985 beside 0.15, (0.985 / 0.015) / (0.15 / 0.85)
  d <- data.frame(study_id = "r", n_exp = 100, n_nexp = 100, rr = 10, logrr_se = 0.3, baseline_risk = 0.15,
                  rd_ci_up = -0.82, rr_to_or = "grant")
  g <- .q2_run(d, "or")$s$es_guidance_crude
  expect_match(g, "Risk difference + confidence interval: add 'rd' + 'rd_ci_lo'", fixed = TRUE)
  s <- .q2_run(transform(d, rd = -0.835, rd_ci_lo = -0.85), "or")$s
  expect_equal(s$es_crude, (0.985 / 0.015) / (0.15 / 0.85), tolerance = 1e-6)
})

test_that("cB-01: the study's standard error is named where it gives the estimate of a value without one", {
  # the fiche: a g at 2 + 1 under g, without SE: Hedges' correction on 1 df, and the study's SE gives the g
  d <- data.frame(study_id = "a", user_es_crude = 0.5, user_es_original_measure_crude = "g", n_exp = 2, n_nexp = 1)
  r <- .q2_run(d, "g")
  l <- .q2_line(r, "crude")
  expect_identical(c(l$reason, l$needs), c("df_le_1", "user_se_crude"))
  expect_match(r$s$es_guidance_crude, paste0("check the group sizes, or add the standard error ('user_se_crude') or the ",
                                             "interval ('user_ci_lo_crude' + 'user_ci_up_crude') the study reports"),
               fixed = TRUE)
  expect_equal(.q2_run(transform(d, user_se_crude = 0.15), "g")$s$es_crude, 0.5)
  # the direct call gives the same record
  dc <- .q2_q(es_from_user_crude(user_es_original_measure_crude = "g", user_es_crude = 0.5, n_exp = 2, n_nexp = 1,
                                 user_es_target_measure_crude = "g"))
  expect_identical(attr(dc, "user_no_se")$needs, "user_se_crude")
  # the asymmetric case: the same g under d needs Hedges' correction with its SE too, so no SE is named
  l <- .q2_line(.q2_run(d, "d"), "crude")
  expect_identical(c(l$reason, l$needs), c("df_le_1", NA))
  expect_true(is.na(.q2_run(transform(d, user_se_crude = 0.15), "d")$s$es_crude))
  # an r of n_sample 3 under r and z: its SE gives it (the r itself 0.3, the z atanh(0.3)); under d its
  # d needs n_sample above 3 with the SE too
  dr <- data.frame(study_id = "r", user_es_crude = 0.3, user_es_original_measure_crude = "r", n_sample = 3)
  for (m in c("r", "z")) {
    r <- .q2_run(dr, m)
    l <- .q2_line(r, "crude")
    expect_identical(c(l$reason, l$needs), c("small_n", "user_se_crude"), info = m)
    expect_match(r$s$es_guidance_crude, "gives no effect size: add the standard error ('user_se_crude')", fixed = TRUE, info = m)
  }
  expect_equal(.q2_run(transform(dr, user_se_crude = 0.2), "r")$s$es_crude, 0.3)
  expect_equal(.q2_run(transform(dr, user_se_crude = 0.2), "z")$s$es_crude, atanh(0.3))
  l <- .q2_line(.q2_run(dr, "d"), "crude")
  expect_identical(c(l$reason, l$needs), c("small_n", NA))
  # an adjusted r at n_sample 5 with 2 covariates: no variance of its Fisher's z (5 - 3 - 2 = 0), but with
  # its SE the model has 5 - 2 - 2 = 1 residual df, so the SE is named; at n_sample 4 the model has none,
  # and the SE is not named (the guidance offered it)
  da <- data.frame(study_id = "p", user_es_adj = 0.3, user_es_original_measure_adj = "r", n_sample = 5, n_cov_ancova = 2)
  for (m in c("r", "d")) {
    r <- .q2_run(da, m)
    l <- .q2_line(r, "adjusted")
    expect_identical(c(l$reason, l$needs), c("no_residual_df", "user_se_adj"), info = m)
    expect_match(r$s$es_guidance_adjusted, "or add the standard error ('user_se_adj')", fixed = TRUE, info = m)
    expect_false(is.na(.q2_run(transform(da, user_se_adj = 0.1), m)$s$es_adjusted), info = m)
  }
  r4 <- .q2_run(transform(da, n_sample = 4), "r")
  l4 <- .q2_line(r4, "adjusted")
  expect_identical(c(l4$reason, l4$needs), c("no_residual_df", NA))
  expect_false(grepl("user_se_adj", r4$s$es_guidance_adjusted, fixed = TRUE))
  expect_true(is.na(.q2_run(transform(da, n_sample = 4, user_se_adj = 0.1), "r")$s$es_adjusted))
  # a value with no type, passed through with its SE: the adjusted d at 2 + 1 with 1 covariate has no
  # residual df, and its SE gives it
  db <- data.frame(study_id = "b", user_es_adj = 0.5, n_exp = 2, n_nexp = 1, n_cov_ancova = 1)
  lb <- .q2_line(.q2_run(db, "d"), "adjusted")
  expect_identical(c(lb$reason, lb$needs), c("no_residual_df", "user_se_adj"))
  expect_equal(.q2_run(transform(db, user_se_adj = 0.2), "d")$s$es_adjusted, 0.5)
})

test_that("cF-03: a row of mixed dispersions is a complete input of the route it is reported under", {
  # the fiche: changes of two groups, the SD of the change in the exposed group of 2, the SE in the other,
  # under g. Reported under the SE route, computed by the SD route: no g (each group corrected by J(n - 1))
  d <- data.frame(study_id = "mixed", n_exp = 2, n_nexp = 12, mean_change_exp = 10, mean_change_nexp = 2,
                  mean_change_sd_exp = 5, mean_change_se_nexp = 6 / sqrt(12))
  r <- .q2_run(d, "g")
  expect_true(attr(r$res, "mixed_dispersion")$rows$mean_change_se[1])
  g <- r$s$es_guidance_crude
  expect_match(g, "Mean change + SEs of two groups [complete input] gives no effect size.", fixed = TRUE)
  for (w in c("add 'mean_change_sd_nexp'", "add 'mean_change_se_exp'", "add 'mean_change_pval_exp'")) {
    expect_false(grepl(w, g, fixed = TRUE), info = w)
  }
  # the note cites the column each cell was read from: the SD of the exposed group, the SE of the other
  cite <- "'mean_change_exp' = 10, 'mean_change_sd_exp' = 5, 'mean_change_nexp' = 2 and 'mean_change_se_nexp' = 1.732051 with 'n_exp' = 2 under measure = 'g'"
  expect_match(g, cite, fixed = TRUE)
  expect_match(r$s$flags_crude, cite, fixed = TRUE)
  ne <- attr(r$res, "no_estimate")
  expect_match(ne$cols[ne$method == "mean_change_se"], "mean_change_sd_exp", fixed = TRUE)
  # the cause is that of the same row entered with two SDs
  g_sd <- .q2_run(transform(d, mean_change_se_nexp = NA, mean_change_sd_nexp = 6), "g")$s$es_guidance_crude
  tail_of <- function(x) sub("^.*with 'n_exp' = 2 under measure = 'g': ", "", x)
  expect_identical(tail_of(g), tail_of(g_sd))
  # an interval in the other group: the CI route, both bounds cited
  dci <- transform(d, mean_change_se_nexp = NA, mean_change_ci_lo_nexp = 0, mean_change_ci_up_nexp = 4)
  r <- .q2_run(dci, "g")
  expect_match(r$s$es_guidance_crude, paste0("Mean change + CIs of two groups [complete input] gives no effect size. ",
                                             "'mean_change_exp' = 10, 'mean_change_sd_exp' = 5, 'mean_change_nexp' = 2, ",
                                             "'mean_change_ci_lo_nexp' = 0 and 'mean_change_ci_up_nexp' = 4"), fixed = TRUE)
  # pre/post means of one group of 2 under gw, the baseline an SD and an SE, the follow-up an interval:
  # the CI route, the baseline read from its SD
  dsg <- data.frame(study_id = "sg", n_exp = 2, mean_pre_exp = 10, mean_exp = 14, mean_pre_sd_exp = 3,
                    mean_pre_se_exp = 2, mean_ci_lo_exp = 9, mean_ci_up_exp = 19)
  r <- .q2_run(dsg, "gw")
  g <- r$s$es_guidance_crude
  expect_match(g, "Pre/post means + CIs (single group) [complete input] gives no effect size. 'mean_pre_exp' = 10, 'mean_exp' = 14, 'mean_pre_sd_exp' = 3, 'mean_ci_lo_exp' = 9 and 'mean_ci_up_exp' = 19",
               fixed = TRUE)
  for (w in c("add 'mean_sd_exp'", "add 'mean_pre_ci_lo_exp'", "add 'mean_se_exp'")) {
    expect_false(grepl(w, g, fixed = TRUE), info = w)
  }
  # a cell read from its SD although it reports the interval of the route too (pre/post means of two
  # groups: the exposed baseline an SD and an interval, the non-exposed baseline an SD, both follow-ups an
  # interval, so no kind is reported by every cell and the row goes to the CI route): its SD is cited, as
  # .time_point_sd() reads it, not the interval the route names
  x <- data.frame(mean_pre_exp = 10, mean_exp = 14, mean_pre_sd_exp = 3, mean_pre_ci_lo_exp = 5,
                  mean_pre_ci_up_exp = 15, mean_ci_lo_exp = 9, mean_ci_up_exp = 19, mean_pre_nexp = 10,
                  mean_nexp = 11, mean_pre_sd_nexp = 3, mean_ci_lo_nexp = 8, mean_ci_up_nexp = 14)
  expect_identical(metaConvert:::.no_est_inputs("means_ci_pre_post", x, 1, metaConvert:::.method_required_columns()),
                   c("mean_pre_exp", "mean_exp", "mean_pre_sd_exp", "mean_ci_lo_exp", "mean_ci_up_exp",
                     "mean_pre_nexp", "mean_nexp", "mean_pre_sd_nexp", "mean_ci_lo_nexp", "mean_ci_up_nexp"))
  # a row of one kind keeps the columns of its route
  x1 <- data.frame(mean_pre_exp = 10, mean_exp = 14, mean_pre_ci_lo_exp = 5, mean_pre_ci_up_exp = 15,
                   mean_ci_lo_exp = 9, mean_ci_up_exp = 19, mean_pre_sd_exp = 3)
  expect_identical(metaConvert:::.no_est_inputs("means_ci_pre_post_single_group", x1, 1, metaConvert:::.method_required_columns()),
                   c("mean_pre_exp", "mean_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp", "mean_ci_lo_exp", "mean_ci_up_exp"))
  # the asymmetric case: the same mixed row under d gives its estimate (no guidance), and the row with
  # both SDs keeps the SD route's text
  expect_false(is.na(.q2_run(d, "d")$s$es_crude))
  expect_match(g_sd, "Mean change + SDs of two groups [complete input] gives no effect size.", fixed = TRUE)
})
