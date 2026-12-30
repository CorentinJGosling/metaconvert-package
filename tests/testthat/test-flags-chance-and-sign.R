## M: a row of the minority sign that agrees much better with the others once reversed is an alert
## even where the conclusion of the pool does not change. V65: an effect and an interval shared by two
## studies of a pool, against the number of such pairs expected by chance. Invented numbers.

.mc_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

test_that("a clear minority sign is an alert, a doubtful one a note", {
  d <- data.frame(study_id = letters[1:9], n_exp = 60, n_nexp = 60, user_es_original_measure_crude = "g",
                  user_es_crude = c(.2, .4, .3, .5, .35, .25, .3, .4, -.4), user_se_crude = .25)
  f <- .mc_fl(d)
  expect_equal(which(grepl("Sign opposite to most of the pool", f)), 9L)
  expect_match(f[9], "[UNUSUAL] Sign opposite to most of the pool", fixed = TRUE)
  expect_match(f[9], "Reversing it does not change the conclusion of the pool", fixed = TRUE)
  d$user_se_crude <- .3
  expect_match(.mc_fl(d)[9], "[INFO] Sign opposite to most of the pool", fixed = TRUE)
})

test_that("the number of pairs expected by chance follows the pool and the decimals", {
  set.seed(1)
  es <- round(rnorm(12, .3, .4), 2); w <- round(runif(12, .4, .9), 2)
  small <- .chance_matches(es[1:5], (es - w)[1:5], (es + w)[1:5], .33, 2)
  large <- .chance_matches(rep(es, 5) + rep(1:5, each = 12) / 100, rep(es - w, 5), rep(es + w, 5), .33, 2)
  expect_lt(small, .01); expect_gt(large, small)
  expect_gt(.chance_matches(es[1:5], (es - w)[1:5], (es + w)[1:5], .3, 1), 10 * small)
  expect_true(is.na(.chance_matches(.3, .1, .5, .3, 2)))
  # against a simulation of pools of 30 rows, one decimal
  sim <- replicate(400, {n <- 30; e <- rnorm(n, 0, .5); h <- runif(n, .5, 1); r <- function(v) round(v, 1)
    c(sum(duplicated(cbind(r(e), r(e - h), r(e + h)))), .chance_matches(r(e), r(e - h), r(e + h), .3, 1))})
  expect_gt(mean(sim[2, ]), mean(sim[1, ]) / 3); expect_lt(mean(sim[2, ]), mean(sim[1, ]) * 3)
})

test_that("a shared effect and interval is an alert where chance does not give it", {
  mk <- function(k) {
    set.seed(k)
    es <- c(.33, .33, round(rnorm(k - 2, .3, .5), 2)); se <- c(.26, .26, runif(k - 2, .15, .4))
    data.frame(study_id = paste0("S", seq_len(k)), n_exp = 30, n_nexp = 30, user_es_original_measure_crude = "g", user_es_crude = es,
               user_ci_lo_crude = round(es - 1.96 * se, 2), user_ci_up_crude = round(es + 1.96 * se, 2))
  }
  expect_match(.mc_fl(mk(6))[1:2], "[UNUSUAL] Identical effect size and CI", fixed = TRUE)
  f <- .mc_fl(mk(60))
  expect_match(f[1:2], "[INFO] Identical effect size and CI", fixed = TRUE)
  expect_false(any(grepl("[UNUSUAL] Identical effect size", f, fixed = TRUE)))
  # an effect of exactly 0 has the interval of its sample size
  z <- mk(6); z[1:2, 5:7] <- rep(c(0, -.506, .506), each = 2)
  expect_false(any(grepl("[UNUSUAL] Identical effect size", .mc_fl(z), fixed = TRUE)))
})
