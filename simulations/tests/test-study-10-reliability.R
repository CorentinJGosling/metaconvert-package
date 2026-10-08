## =============================================================================
## Roadmap item 3.1 -- the psychometric family had ZERO simulation coverage.
##
## Nine studies covered the conversion routes; grep -i "alpha|icc|omega" over
## studies/ and R/ returned nothing. That gap mattered more than a missing row in
## a coverage table, because the reliability audit produced several numbers that
## lived only in commit messages and code comments -- each a simulation run once
## and thrown away. A number recorded that way cannot be re-checked when the code
## moves underneath it, which is exactly what happened to the "coverage around
## 0.74-0.76" claim study 10a now replaces.
##
## These tests do NOT re-run the Monte Carlo (that is run_10's job and takes
## minutes). They assert the things that make the study trustworthy and that a
## later edit could quietly break:
##
##   * the study is registered and honours the runner contract;
##   * the DGP really produces the design it claims (a two-way model whose rater
##     variance is the requested share, and an ICC estimator that recovers the
##     requested value) -- otherwise the coverage table measures the wrong thing;
##   * rater_share = 0 is in the grid, because that control is what makes the
##     degradation attributable to rater variance rather than to a coding error;
##   * n spans the range over which coverage is claimed to WORSEN;
##   * the deterministic helpers return what the documentation cites them for.
## =============================================================================

.needs_pkg <- function() if (!METACONVERT_AVAILABLE) skip("metaConvert not loadable")


test_that("study 10 is registered and honours the runner contract", {
  expect_true(exists("run_10", envir = .GlobalEnv))
  fmls <- names(formals(get("run_10", envir = .GlobalEnv)))
  expect_true(all(c("nrep", "cores") %in% fmls))
  # run_everything() discovers by regex, so the NAME has to match too
  expect_true("run_10" %in% ls(envir = .GlobalEnv, pattern = "^run_[0-9]{2}$"))
})


test_that("the 10a grid keeps the control cell and the n range the claim needs", {
  g <- build_grid_10a()
  # rater_share = 0 is the one-way case the package formula is EXACT for. Without
  # it in the grid the study measures a degradation with nothing to compare it
  # against, and a reader cannot tell a real defect from a broken DGP.
  expect_true(0 %in% g$rater_share)
  expect_true(any(g$rater_share > 0))
  # the documented claim is that coverage WORSENS with n, so the grid has to span
  # enough n for that to be visible rather than asserted
  expect_true(all(c(20, 1000) %in% g$n))
  expect_gte(length(unique(g$n)), 4L)
  expect_true(all(g$icc > 0 & g$icc < 1))
})


test_that("gen_icc() produces the two-way design it claims", {
  .needs_pkg()
  set.seed(1)
  cond <- data.frame(n = 400, k = 4, icc = 0.6, rater_share = 0.5)
  d <- gen_icc(cond, nrep = 300)

  expect_equal(nrow(d), 300L)
  expect_true(all(c("icc", "n_sample", "n_measurements", "theta_pop") %in% names(d)))
  # no same-sample target: the "sample value" of an ICC is the estimate itself, and a
  # `sample` column would only print the population rows a second time
  expect_false("theta_sample" %in% names(d))
  expect_true(all(d$n_sample == 400)); expect_true(all(d$n_measurements == 4))

  # the target is on the analysis scale the package reports, not the raw ICC
  expect_equal(unique(d$theta_pop), log(1 - 0.6), tolerance = 1e-12)

  # THE LOAD-BEARING CHECK: the ICC estimator must recover the requested value.
  # If it did not, the coverage table would be measuring estimator bias rather
  # than the standard error's behaviour, and the whole study would be wrong in a
  # way no amount of replication would reveal.
  expect_equal(mean(d$icc), 0.6, tolerance = 0.03)

  # and the estimates are not degenerate
  expect_true(all(is.finite(d$icc)))
  expect_true(all(abs(d$icc) < 1))
})


test_that("rater_share really controls the rater variance", {
  .needs_pkg()
  # At rater_share = 0 the design is one-way and the package SE is exact, so the
  # ICC estimator should be no more variable than at share > 0. If this ordering
  # broke, the control cell would stop being a control.
  set.seed(2)
  lo <- gen_icc(data.frame(n = 60, k = 2, icc = 0.8, rater_share = 0.0), 400)
  hi <- gen_icc(data.frame(n = 60, k = 2, icc = 0.8, rater_share = 0.8), 400)
  expect_lt(stats::sd(lo$icc), stats::sd(hi$icc))
  # both still target the same ICC
  expect_equal(mean(lo$icc), 0.8, tolerance = 0.05)
  expect_equal(mean(hi$icc), 0.8, tolerance = 0.08)
})


test_that("estimate_icc() returns the long frame the runner expects", {
  .needs_pkg()
  set.seed(3)
  cond <- data.frame(n = 50, k = 2, icc = 0.8, rater_share = 0.5)
  d <- gen_icc(cond, nrep = 40)
  e <- estimate_icc(d, cond)

  expect_true(all(c("method", "est", "se", "ci_lo", "ci_up") %in% names(e)))
  # one method: a consistency arm would repeat every number (icc_type is inert, below)
  expect_equal(nrow(e), 40L)
  expect_setequal(unique(e$method), "agreement")
  expect_true(all(is.finite(e$est)))
  expect_true(all(is.finite(e$se)))
})


test_that("10a and the 10c calibration record the population target only", {
  # The runner's default also writes a `sample` target; with no same-sample statistic
  # it would hold an exact copy of every population row.
  b <- paste(deparse(body(run_10)), collapse = "\n")
  expect_equal(lengths(regmatches(b, gregexpr('targets = c(population = "theta_pop")',
                                              b, fixed = TRUE))), 2L)
})


test_that("icc_type is numerically inert -- the fact that killed remedy (a)", {
  .needs_pkg()
  # Flipping the default icc_type from "agreement" to "consistency" was one of the
  # two remedies roadmap 1.1 offered for the anti-conservative SE. It cannot be
  # one: both types share a single SE formula, so the change only relabels rows.
  # The difference is exactly 0, not merely small, and showing that beats
  # asserting it in a comment.
  z <- icc_type_is_inert()
  expect_gt(nrow(z), 10L)
  expect_equal(max(z$es_diff), 0)
  expect_equal(max(z$se_diff), 0)
})


test_that("icc_se_by_k() reproduces V42's premise", {
  .needs_pkg()
  # V42 exists because k moves the ICC SE far more than the 1.039x item-count
  # case V37 was written for -- but the figure is rho-dependent, which is why the
  # roadmap's single "1.435x" could not be reproduced as one number.
  z <- icc_se_by_k()
  expect_true(all(z$ratio_max_min > 1))
  # the SE falls as k rises, at every rho
  expect_true(all(z$se_at_k_max < z$se_at_k_min))
  # rho-dependence is the point: the ratio is not constant across rho
  expect_gt(diff(range(z$ratio_max_min)), 0.5)
  # and it comfortably exceeds the alpha item-count case V37 handles
  expect_true(all(z$ratio_max_min > 1.039))
})


test_that("v36_false_positive_rate() measures FALSE positives only", {
  .needs_pkg()
  # Every alpha is drawn independently, so there is no induction anywhere and
  # every flag is a false positive by construction. Small sweep: the published
  # table comes from run_10's own reps, not from here.
  z <- v36_false_positive_rate(k = c(10, 30), dp = c(2, 4),
                               n_round = TRUE, reps = 40L)
  expect_equal(nrow(z), 4L)
  expect_true(all(z$pool_fp >= 0 & z$pool_fp <= 1))
  expect_true(all(z$row_fp >= 0 & z$row_fp <= 1))
  # The sweep finds V36 by the text of its message. Reworded, it would match nothing and
  # report a false-positive rate of 0 everywhere -- and the ordering check below passes
  # on all zeros (0 >= 0). A 30-study pool flags far more often than that.
  expect_gt(max(z$pool_fp), 0.5)
  # the pool rate rises with pool size at fixed precision -- the birthday
  # argument that refutes tightening the decimal gate
  for (d in unique(z$dp)) {
    s <- z[z$dp == d, ]
    s <- s[order(s$k), ]
    expect_gte(s$pool_fp[nrow(s)], s$pool_fp[1])
  }
})


## ---- 10c (lot 3, 2026-09-28) ---------------------------------------------------------
## The test that stood here asserted the study documented WHY the Bonett-vs-Fisher-TF
## comparison was absent: icc_to_es = "fisher_tf" was not implemented, and simulating a
## private copy of the formula is the practice this programme exists to stop. The route
## shipped in lot 3, so 10c now exists, and what has to hold is the rule itself: it
## calls the real route, for the estimates AND for the targets.

test_that("10c calls the shipped route, for the estimates and the targets", {
  .needs_pkg()
  expect_true("fisher_tf" %in% metaConvert:::.formula_parameters()$icc_to_es)
  body_est <- paste(deparse(body(estimate_icc_scale)), collapse = "\n")
  expect_match(body_est, "es_from_icc", fixed = TRUE)
  expect_match(body_est, "icc_to_es = sc", fixed = TRUE)
  # the target transform is the route's, not a re-typed atanh / log
  body_tgt <- paste(deparse(body(.icc_scale_target)), collapse = "\n")
  expect_match(body_tgt, "es_from_icc", fixed = TRUE)
  expect_false(grepl("atanh|log\\(", body_tgt))
  expect_equal(.icc_scale_target(0.8, 2, "fisher_tf"), atanh(0.8), tolerance = 1e-14)
  expect_equal(.icc_scale_target(0.8, 2, "bonett"), log(0.2), tolerance = 1e-14)
})


test_that("the exact mean-square draw has 10a's raw-data distribution", {
  .needs_pkg()
  # Cochran's theorem makes the three mean squares independent scaled chi-squares; an
  # error in a df or a scale would show here. Means and SDs within 4 Monte Carlo SEs.
  R <- 20000
  for (cc in list(c(50, 2, 0.5, 0.5), c(20, 3, 0.2, 0.2))) {
    cond <- data.frame(n = cc[1], k = cc[2], icc = cc[3], rater_share = cc[4])
    set.seed(1010); raw <- gen_icc(cond, R)$icc
    set.seed(2020); ms <- .icc_ms_draw(rep(cond$n, R), cond$k, cond$icc, cond$rater_share)$icc_agreement
    se_mean <- sqrt(var(raw) / R + var(ms) / R)
    expect_lt(abs(mean(raw) - mean(ms)), 4 * se_mean)
    expect_lt(abs(sd(raw) - sd(ms)), 4 * sd(raw) / sqrt(R))
  }
  # and the consistency estimator's target is the consistency ICC of the design
  set.seed(3030)
  big <- .icc_ms_draw(rep(5000, 400), 2, 0.6, 0.5)$icc_consistency
  expect_equal(mean(big), .icc_consistency_target(0.6, 0.5), tolerance = 5e-3)
})


test_that("the 10c grids keep their controls and score each method on its own target", {
  .needs_pkg()
  g <- build_grid_10c()
  expect_true(0 %in% g$rater_share && any(g$rater_share > 0))
  expect_true(min(g$icc) <= 0.2)                    # the low-ICC question of roadmap 1.5
  gp <- build_grid_10c_pool()
  expect_true(0 %in% gp$tau && any(gp$tau > 0))
  expect_setequal(unique(gp$design), c("consistency", "agreement"))
  set.seed(4)
  cond <- g[g$n == 50 & g$k == 3 & g$icc == 0.5 & g$rater_share == 0.2, ]
  e <- estimate_icc_scale(gen_icc_scale(cond, 30), cond)
  expect_setequal(unique(e$method), c("bonett_agreement", "bonett_consistency",
                                      "fisher_tf_agreement", "fisher_tf_consistency"))
  expect_true(all(c("est", "se", "ci_lo", "ci_up", "theta_pop") %in% names(e)))
  expect_false("theta_sample" %in% names(e))
  tp <- tapply(e$theta_pop, e$method, unique)
  expect_equal(tp[["bonett_consistency"]], log(1 - .icc_consistency_target(0.5, 0.2)), tolerance = 1e-12)
  expect_equal(tp[["fisher_tf_agreement"]], 0.5 * log((1 + 2 * 0.5) / 0.5), tolerance = 1e-12)
})


test_that("10c pooling returns both scales and the paired differences", {
  .needs_pkg()
  skip_if_not_installed("metafor")
  gp <- build_grid_10c_pool()
  x <- run_meta_study("10c_icc_scale_pooling", gp[1, , drop = FALSE], .icc_pool_one,
                      nrep = 8, cores = 1, setup = .icc_pool_setup,
                      contrasts = list(c("fisher_tf", "bonett")),
                      metrics = .ICC_POOL_METRICS, save = FALSE, verbose = FALSE)
  own <- x[is.na(x$vs), ]
  for (m in c("bonett", "fisher_tf"))
    expect_setequal(own$metric[own$method == m], c("bias", "ci_cov", "pi_cov", "pi_width", "I2"))
  expect_true(all(is.finite(own$mcse) & own$n_valid == 8))
  # the Fisher - Bonett differences, paired over the same meta-analyses
  ct <- x[!is.na(x$vs), ]
  expect_true(all(ct$method == "fisher_tf" & ct$vs == "bonett"))
  expect_true(all(c("bias", "ci_cov", "pi_cov") %in% ct$metric))
  expect_equal(unique(x$target_median), .icc_true_median(gp$icc[1], gp$tau[1]))
  expect_equal(own$ideal[own$metric == "ci_cov"], c(0.95, 0.95))
  # the pooled part goes through the package's back-transform, with the k it needs
  body_one <- paste(deparse(body(.icc_pool_one)), collapse = "\n")
  expect_match(body_one, "reliability_backtransform", fixed = TRUE)
  expect_match(body_one, "n_measurements = k", fixed = TRUE)
})
