# Independent regressions for A1-A5: selected columns, missing moderators/IDs,
# impossible standard errors, and admissible covariance matrices.
.audit_agg <- function(dat, mode = "outcomes", ...) {
  aggregate_df(dat, dependence = mode, agg_fact = "study", ...)
}

test_that("explicit columns determine aggregated and singleton estimates in every mode", {
  dat <- data.frame(study = c("B", "B", "A"), es = c(10, 20, 90), se = 1,
                    adjusted = c(.2, .4, .7), adjusted_se = .1,
                    time_agg = c(0, 1, 0), row_index = 99)
  for (mode in c("outcomes", "subgroups", "times")) {
    ans <- .audit_agg(dat, mode, es = "adjusted", se = "adjusted_se", cor_unit = 0)
    expect_equal(ans$study, c("B", "A"))
    expect_equal(ans$es, c(.3, .7))
    expect_equal(ans$se, c(.1 / sqrt(2), .1))
    expect_equal(ans$row_index, c(1, 3))
    expect_false(anyDuplicated(names(ans)) > 0L)
    expect_warning(single <- .audit_agg(dat[3, ], mode, es = "adjusted",
                                        se = "adjusted_se"), "nothing to aggregate")
    expect_equal(single$es, .7)
    expect_equal(single$se, .1)
  }
})

test_that("each weighted moderator uses its own observed value-weight pairs", {
  dat <- data.frame(study = c("B", "B", "A", "A"), es = 1, se = .1,
                    time_agg = c(0, 1, 0, 1), w = c(1, 3, 2, 1),
                    age = c(50, NA, 20, 80), score = c(NA, 4, NA, NA))
  for (mode in c("outcomes", "subgroups", "times")) {
    ans <- .audit_agg(dat, mode, cor_unit = 0, col_weighted_mean = c("age", "score"),
                      weights = "w")
    expect_equal(ans$age, c(50, weighted.mean(c(20, 80), c(2, 1))))
    expect_equal(ans$score, c(4, NA_real_))
    all_rows <- .audit_agg(dat, mode, cor_unit = 0, col_weighted_mean = "age",
                           weights = "w", na.rm = FALSE)
    expect_true(is.na(all_rows$age[1]))
    expect_equal(all_rows$age[2], 40)
  }
})

test_that("aggregation refuses missing cluster identities with input row numbers", {
  dat <- data.frame(study = c("A", "A", NA, NA), es = .2, se = .1,
                    time_agg = c(0, 1, 0, 1))
  for (mode in c("outcomes", "subgroups", "times")) {
    expect_error(.audit_agg(dat, mode), "study.*missing.*3, 4")
  }
  arms <- data.frame(study = c("A", "A", NA, NA), side = "exp",
                     n_exp = 20, n_nexp = 30)
  for (method in c("pool", "split")) {
    expect_error(pool_arms(arms, "study", "side", method), "study.*missing.*3, 4")
    arms$side[3:4] <- NA_character_
    ans <- pool_arms(arms, "study", "side", method, verbose = FALSE)
    expect_equal(sum(is.na(ans$study)), 2L)
    arms$side[3:4] <- "exp"
  }
})

test_that("reserved output names cannot overwrite cluster identity", {
  for (key in c("es", "se", "row_index")) {
    dat <- data.frame(adjusted = c(.2, .4), adjusted_se = .1)
    dat[[key]] <- c("Study A", "Study A")
    expect_error(aggregate_df(dat, agg_fact = key, es = "adjusted", se = "adjusted_se"),
                 "reserved.*rename")
  }
})

test_that("moderator names cannot change join keys and silently remove clusters", {
  dat <- data.frame(study = c("A", "A", "B"), es = c(0, 1, 2), se = c(.1, 1, .2),
                    row_index = 1:3, agg = c(5, 6, 7), w = c(1, 3, 1),
                    es_crude = c(10, 20, 30), time_agg = c(0, 1, 0))
  for (mode in c("outcomes", "subgroups", "times")) {
    for (argument in c("col_mean", "col_weighted_mean", "col_sum", "col_min", "col_max", "col_fact")) {
      for (column in c("es", "se", "row_index", "agg", "study")) {
        args <- list(x = dat, dependence = mode, agg_fact = "study", weights = "w")
        args[[argument]] <- column
        expect_error(do.call(aggregate_df, args), "reserved.*rename|already returned.*remove")
        args$x <- dat[3, ]
        expect_error(do.call(aggregate_df, args), "reserved.*rename|already returned.*remove")
      }
    }
    # Ordinary moderators, including a different effect-source name, remain legal.
    ans <- .audit_agg(dat, mode, cor_unit = 0, col_mean = "es_crude")
    expect_equal(ans$study, c("A", "B"))
    expect_equal(ans$es_crude, c(15, 30))
  }
})

test_that("impossible outcome SEs cannot cancel covariance", {
  for (bad in c(-.1, 0, Inf)) {
    dat <- data.frame(study = "A", es = c(.2, 999), se = c(.1, bad))
    expect_warning(ans <- .audit_agg(dat, cor_unit = .99), "non-positive/non-finite SE")
    expect_equal(ans$es, .2)
    expect_equal(ans$se, .1)
  }
})

test_that("outcome correlations respect the cluster-size-dependent PSD bound", {
  dat <- data.frame(study = c("A", "A", "A", "B", "B"),
                    es = c(.1, .2, .3, .4, .6), se = .1)
  for (bad in list(2, -.9, NA_real_, Inf, c(.1, .2))) {
    expect_warning(ans <- .audit_agg(dat[1:3, ], cor_unit = bad), "correlation")
    expect_true(is.na(ans$es[1]) && is.na(ans$se[1]))
  }
  expect_warning(ans <- .audit_agg(dat, cor_unit = -.6), "correlation")
  expect_true(is.na(ans$se[1]))
  expect_equal(ans$se[2], .1 * sqrt((1 - .6) / 2))
  # Re-pinned on 2026-11-02 (FX5, the maintainer's decision Q8, audit H-11): the bound
  # itself, -1/(k - 1) = -0.5 for the three outcomes of A, is refused (its composite SE is
  # exactly 0 with equal SEs); B (k = 2, bound -1) is combined.
  expect_warning(boundary <- .audit_agg(dat, cor_unit = -.5), "greater than -0.5")
  expect_true(is.na(boundary$es[1]) && is.na(boundary$se[1]))
  expect_equal(boundary$se[2], .1 * sqrt((1 - .5) / 2))
})

test_that("time aggregation requires a finite positive-definite correlation matrix", {
  dat <- data.frame(study = "A", es = c(.2, .4), se = .1, time_agg = c(0, 1))
  for (bad in c(2, NA_real_, Inf)) {
    expect_warning(ans <- .audit_agg(dat, "times", cor_unit = bad), "correlation")
    expect_true(is.na(ans$es) && is.na(ans$se))
  }
  expect_warning(ans <- .audit_agg(dat, "times", cor_unit = 1), "singular|positive definite")
  expect_true(is.na(ans$se))
  dat$time_agg <- c(0, .5)
  expect_warning(ans <- .audit_agg(dat, "times", cor_unit = -.5), "correlation")
  expect_true(is.na(ans$se))
  dat$time_agg <- c(0, NA)
  expect_warning(ans <- .audit_agg(dat, "times", cor_unit = .5), "time_agg")
  expect_true(is.na(ans$se))
  dat$time_agg <- c(0, 2)
  valid <- .audit_agg(dat, "times", cor_unit = -.5)
  expect_equal(valid$se, .1 * sqrt((1 + .25) / 2))
})

test_that("exactly singular time clusters are refused even when Cholesky rounds positive", {
  dat <- data.frame(study = "A", es = c(.1, .2),
                    se = c(.41501513555878772, .49685825775843112), time_agg = c(0, 1))
  for (rho in c(-1, 1)) {
    expect_warning(ans <- .audit_agg(dat, "times", cor_unit = rho), "singular")
    expect_true(is.na(ans$es) && is.na(ans$se))
  }
  dat$time_agg <- c(0, 0)
  expect_warning(ans <- .audit_agg(dat, "times", cor_unit = .5), "singular")
  expect_true(is.na(ans$es) && is.na(ans$se))
})
