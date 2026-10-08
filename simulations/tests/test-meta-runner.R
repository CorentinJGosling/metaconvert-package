## =============================================================================
## run_meta_study() (R/10_meta_runner.R), the harness of the meta-analysis-level
## studies (10c pooling, 11c, 12a, 12b, 13c, 14). What a later edit could break with no
## study test noticing:
##
##   * the summary arithmetic: the mean, the binomial MCSE of a 0/1 indicator and the
##     sd / sqrt(n) MCSE of anything else, the valid count, quantiles and the RMSE;
##   * the PAIRING of a contrast: replicate r of one method against replicate r of the
##     other, which is what makes a paired difference precise;
##   * the long output: its columns, `ideal`, `vs`, the cell constants;
##   * reproducibility: setup() runs before the condition's seed, and a parallel run
##     gives the numbers a sequential one does;
##   * a malformed simulate() fails loudly rather than producing a shifted table.
## =============================================================================

.toy_grid <- data.frame(mu = c(0, 1))

## one "meta-analysis": two methods measured on the same draw, a third quantity that
## only method a carries
.toy_sim <- function(cond, ctx) {
  z <- stats::rnorm(1)
  data.frame(method = c("a", "b"),
             bias = c(cond$mu + z, cond$mu + z + ctx$shift),
             cov = as.numeric(c(abs(z) < 1.96, abs(z) < 1)),
             only_a = c(z^2, NA),
             stringsAsFactors = FALSE)
}


test_that("each quantity is summarised by its mean, its MCSE and its valid count", {
  x <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 400, cores = 1,
                      shared = list(shift = 0.5), save = FALSE, verbose = FALSE)
  expect_true(all(c("mu", "method", "vs", "metric", "metric_label", "ideal", "value",
                    "mcse", "n_valid", "study", "nrep") %in% names(x)))
  # the condition columns come first, as in run_study(), so the viewer finds them
  expect_equal(names(x)[1:2], c("mu", "method"))

  # the second condition, recomputed by hand from its own seed
  set.seed(condition_seed("toy", 2), kind = "L'Ecuyer-CMRG")
  z <- stats::rnorm(400)
  r <- x[x$mu == 1 & x$method == "a" & is.na(x$vs), ]
  expect_equal(r$value[r$metric == "bias"], mean(1 + z))
  expect_equal(r$mcse[r$metric == "bias"], stats::sd(1 + z) / sqrt(400))
  p <- mean(abs(z) < 1.96)
  expect_equal(r$value[r$metric == "cov"], p)
  expect_equal(r$mcse[r$metric == "cov"], sqrt(p * (1 - p) / 400))   # binomial for 0/1
  expect_true(all(r$n_valid == 400))
  # a quantity that is NA for a method is not one of that method's metrics
  expect_false("only_a" %in% x$metric[x$method == "b"])
  expect_true("only_a" %in% x$metric[x$method == "a"])
})


test_that("a contrast pairs replicate r of one method with replicate r of the other", {
  x <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 200, cores = 1,
                      shared = list(shift = 0.5), contrasts = list(c("b", "a")),
                      save = FALSE, verbose = FALSE)
  d <- x[!is.na(x$vs) & x$metric == "bias", ]
  # b - a is exactly the shift on every replicate: paired, the difference has no noise
  expect_equal(d$value, c(0.5, 0.5))
  expect_equal(d$mcse, c(0, 0), tolerance = 1e-12)
  expect_true(all(d$method == "b" & d$vs == "a" & d$ideal == 0))
  # whereas each method's own bias carries the full sampling noise
  own <- x[is.na(x$vs) & x$metric == "bias", ]
  expect_gt(min(own$mcse), 0.05)
})


test_that("quantiles, RMSE, labels, extra rows and cell constants land in the output", {
  setup <- function(cond, shared) list(report = c(true_mu = cond$mu))
  extra <- function(x, cond, ctx)
    data.frame(method = "a", metric = "n_reps", value = max(x$.rep), mcse = NA_real_,
               n_valid = NA_integer_)
  x <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 300, cores = 1,
                      setup = setup, shared = list(shift = 0),
                      metrics = list(bias = list(label = "Bias", ideal = 0),
                                     cov = list(label = "Coverage", ideal = 0.95)),
                      quantiles = list(bias = c(0.1, 0.9)), rmse = "bias", extra = extra,
                      save = FALSE, verbose = FALSE)
  a <- x[x$mu == 0 & x$method == "a", ]
  set.seed(condition_seed("toy", 1), kind = "L'Ecuyer-CMRG")
  z <- stats::rnorm(300)
  expect_equal(a$value[a$metric == "bias_p10"], unname(stats::quantile(z, 0.1)))
  expect_equal(a$value[a$metric == "bias_p90"], unname(stats::quantile(z, 0.9)))
  expect_equal(a$value[a$metric == "rmse"], sqrt(mean(z^2)))
  expect_equal(a$value[a$metric == "n_reps"], 300)
  expect_equal(a$metric_label[a$metric == "bias"], "Bias")
  expect_equal(a$ideal[a$metric == "cov"], 0.95)
  expect_true(is.na(a$ideal[a$metric == "only_a"]))
  expect_equal(a$metric_label[a$metric == "only_a"], "only_a")   # unlisted: its own name
  expect_equal(unique(x$true_mu[x$mu == 1]), 1)
  # an RMSE is only defined for an error quantity
  expect_error(run_meta_study("toy", .toy_grid, .toy_sim, nrep = 5, rmse = "cov",
                              shared = list(shift = 0), save = FALSE, verbose = FALSE),
               "bias")
})


test_that("setup() runs before the condition's seed, so its draws cannot shift the replicates", {
  noisy_setup <- function(cond, shared) { stats::runif(5); list() }
  x1 <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 50, cores = 1,
                       shared = list(shift = 0), save = FALSE, verbose = FALSE)
  x2 <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 50, cores = 1,
                       shared = list(shift = 0), setup = noisy_setup,
                       save = FALSE, verbose = FALSE)
  expect_equal(x1$value, x2$value)
  # and the seed is the study's: another name draws other meta-analyses
  x3 <- run_meta_study("toy2", .toy_grid, .toy_sim, nrep = 50, cores = 1,
                       shared = list(shift = 0), save = FALSE, verbose = FALSE)
  expect_false(isTRUE(all.equal(x1$value, x3$value)))
  # unless the seed tag is given
  x4 <- run_meta_study("toy2", .toy_grid, .toy_sim, nrep = 50, cores = 1,
                       shared = list(shift = 0), seed_tag = "toy",
                       save = FALSE, verbose = FALSE)
  expect_equal(x1$value, x4$value)
})


test_that("a malformed simulate() fails loudly", {
  bad1 <- function(cond, ctx) c(a = 1)
  expect_error(run_meta_study("toy", .toy_grid, bad1, nrep = 3, cores = 1,
                              save = FALSE, verbose = FALSE), "method")
  i <- 0
  bad2 <- function(cond, ctx) {
    i <<- i + 1
    if (i %% 2) data.frame(method = "a", x = 1) else data.frame(method = "a", y = 1)
  }
  expect_error(run_meta_study("toy", .toy_grid, bad2, nrep = 4, cores = 1,
                              save = FALSE, verbose = FALSE), "different columns")
  expect_error(run_meta_study("toy", .toy_grid, .toy_sim, nrep = 5, cores = 1,
                              shared = list(shift = 0), contrasts = list(c("a", "zz")),
                              save = FALSE, verbose = FALSE), "contrast")
})


test_that("a parallel run gives the numbers a sequential run gives", {
  skip_if_not(isTRUE(get0("METACONVERT_AVAILABLE", ifnotfound = FALSE)),
              "metaConvert not loadable (the workers load it)")
  old <- Sys.getenv("METACONVERT_ROOT")
  Sys.setenv(METACONVERT_ROOT = PKG_ROOT)
  on.exit(Sys.setenv(METACONVERT_ROOT = old), add = TRUE)
  x1 <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 30, cores = 1,
                       shared = list(shift = 0.1), contrasts = list(c("b", "a")),
                       save = FALSE, verbose = FALSE)
  x2 <- run_meta_study("toy", .toy_grid, .toy_sim, nrep = 30, cores = 2,
                       shared = list(shift = 0.1), contrasts = list(c("b", "a")),
                       save = FALSE, verbose = FALSE)
  expect_equal(x1, x2)
})
