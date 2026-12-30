# A study significant in the direction opposite to the rest of its pool: an alert at the 1% level, a note between 5%
# and 1%, whatever the share of the pool it makes up. Invented numbers.
dc_flags <- function(es, se, measure = "d", ...) {
  d <- data.frame(study_id = paste0("S", seq_along(es)), n_exp = 40, n_nexp = 40, user_es_crude = es, user_ci_lo_crude = es - 1.96 * se,
                  user_ci_up_crude = es + 1.96 * se, user_es_original_measure_crude = measure)
  # (without the check of the minority sign, whose message replaces this one)
  s <- suppressWarnings(summary(convert_df(d, measure = measure, verbose = FALSE), flag_options = list(minority_sign = FALSE, ...)))
  lapply(strsplit(s$flags_crude, "; "), function(x) x[grepl("Direction (conflict|outlier)", x)])
}
# one study of twelve against eleven positive ones
dc_es <- c(0.61, 0.72, 0.58, 0.66, 0.70, 0.55, 0.63, 0.68, 0.74, 0.59, 0.65)

test_that("one study of twelve, 3 standard errors the other way, is an alert", {
  f <- dc_flags(c(dc_es, -0.66), 0.22)
  expect_match(f[[12]], "^\\[UNUSUAL\\] Direction outlier: this row is significantly negative")
  expect_match(f[[12]], "opposite to the pool majority (11 significant row(s)", fixed = TRUE)
  for (i in 1:11) expect_match(f[[i]], "^\\[INFO\\] Direction conflict in pool")
})

test_that("at 2.2 standard errors it is a note, and the other rows get none", {
  f <- dc_flags(c(dc_es, -0.484), 0.22)
  expect_match(f[[12]], "^\\[INFO\\] Direction conflict in pool: .*at 2.2 standard errors from the null chance can give it$")
  expect_length(unlist(f[1:11]), 0)
  expect_length(unlist(dc_flags(c(dc_es, -0.484), 0.22, direction_conflict_info = FALSE)), 0)
  expect_match(dc_flags(c(dc_es, -0.484), 0.22, direction_conflict_z = 1.96)[[12]], "^\\[UNUSUAL\\]")
})

test_that("two even sides are both read, each row at its own distance", {
  f <- dc_flags(c(0.9, -0.5, 0.05), 0.22)
  expect_match(f[[1]], "^\\[UNUSUAL\\] Direction conflict: .*evenly split")
  expect_match(f[[2]], "^\\[INFO\\] Direction conflict in pool")
  expect_length(f[[3]], 0)
})

test_that("the shares of the pool can still be asked for, and a ratio is read on its log", {
  expect_length(dc_flags(c(dc_es, -0.66), 0.22, direction_conflict_lone_pct = 20)[[12]], 0)
  expect_length(dc_flags(c(dc_es, -0.66), 0.22, direction_conflict_lone_pct = Inf)[[12]], 0)
  # an odds ratio of 0.38 [0.21, 0.69]: 3.2 standard errors on the log scale, among four above 1
  or <- c(2.6, 2.9, 2.4, 3.1, 0.38); se <- 0.303
  d <- data.frame(study_id = letters[1:5], user_es_crude = or, user_ci_lo_crude = or * exp(-1.96 * se), user_ci_up_crude = or * exp(1.96 * se),
                  user_es_original_measure_crude = "or", n_exp = 90, n_nexp = 90)
  s <- suppressWarnings(summary(convert_df(d, measure = "or", verbose = FALSE), flag_options = list(minority_sign = FALSE)))
  expect_match(s$flags_crude[5], "[UNUSUAL] Direction outlier", fixed = TRUE)
})
