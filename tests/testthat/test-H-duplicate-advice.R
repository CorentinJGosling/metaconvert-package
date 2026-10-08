## Category H's advice depends on how each row sharing a study_id relates to the others
## (audit 2026-09-27, D-2: 51 of the 250 alpha rows H named on the COLIVE RCADS sheet
## were distinct samples of one paper, for which "aggregate or drop" is the wrong
## remedy). The sample sizes tell the cases apart, row by row and conditionally, since a
## study_id is not a sample id and some sizes add up by chance; without them the generic
## advice stays.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.h <- function(sid, n = NULL) .flag_cross_row_duplicates(sid, list(enable_cross_row = TRUE), n_sample = n)

test_that("rows whose n add up read as a sample beside its subgroups", {
  f <- .h(c("G", "G", "G"), c(1562, 818, 744))
  expect_true(all(vapply(f, function(x) grepl("[INFO] Duplicate study_id 'G'", x, fixed = TRUE), logical(1))))
  expect_true(all(vapply(f, function(x) grepl("part of a sum within this study (1562 = 818 + 744)", x, fixed = TRUE), logical(1))))
  expect_match(f[[2]], "keep the whole sample or its subgroups, not both", fixed = TRUE)
  # within V58's tolerance, max(2, 2% of n): 186 + 164 = 350 beside 345
  f <- .h(c("D", "D", "D"), c(345, 186, 164))
  expect_match(f[[1]], "(345 = 186 + 164)", fixed = TRUE)
})

test_that("the advice is per row: a chance sum does not relabel the other samples of the paper", {
  f <- .h(rep("Stev", 5), c(548, 289, 263, 400, 350))
  for (i in 1:3) expect_match(f[[i]], "(548 = 289 + 263)", fixed = TRUE)
  expect_match(f[[1]], "If they are distinct samples whose sizes add up by chance", fixed = TRUE)
  expect_match(f[[4]], "its sample size (400) is neither shared with nor the sum of the other rows' (548, 289, 263, 350)",
               fixed = TRUE)
  expect_match(f[[5]], "model a study level", fixed = TRUE)
})

test_that("a shared n reads as possibly the same participants, a distinct n as a distinct sample", {
  f <- .h(c("K", "K"), c(55, 55))
  expect_match(f[[1]], "its sample size (55) is that of another row of this study", fixed = TRUE)
  expect_match(f[[1]], "pool_arms()", fixed = TRUE)
  f <- .h(c("S", "S", "S"), c(548, 289, 200))
  expect_match(f[[1]], "its sample size (548) is neither shared with nor the sum of the other rows' (289, 200)",
               fixed = TRUE)
  expect_match(f[[1]], "model a study level", fixed = TRUE)
})

test_that("without sample sizes the generic advice is kept, with the study-level alternative", {
  f <- .h(c("E", "X", "E"))
  expect_match(f[[1]], "Duplicate study_id 'E': row shares study_id with E (row 3)", fixed = TRUE)
  expect_match(f[[1]], "Use aggregate_df() if rows should be pooled", fixed = TRUE)
  expect_match(f[[1]], "Distinct samples of one paper instead keep their rows", fixed = TRUE)
  expect_equal(length(f[[2]]), 0L)
  # a missing n in the group also falls back to the generic advice
  f <- .h(c("E", "E"), c(100, NA))
  expect_match(f[[1]], "Use aggregate_df() if rows should be pooled", fixed = TRUE)
})

test_that("summary() hands H the rows' sample sizes", {
  d <- data.frame(study_id = c("G", "G", "G", "S", "S"), cronbach_alpha = c(0.87, 0.86, 0.88, 0.80, 0.82),
                  n_sample = c(1562, 818, 744, 548, 289), n_items = 10)
  f <- .q(summary(.q(convert_df(d, measure = "alpha", verbose = FALSE, split_adjusted = FALSE)),
                  flags = TRUE))$flags
  expect_true(all(grepl("part of a sum within this study (1562 = 818 + 744)", f[1:3], fixed = TRUE)))
  expect_match(f[4], "its sample size (548) is neither shared with nor the sum of the other rows' (289)", fixed = TRUE)
  pieces <- unlist(strsplit(f, "; "))
  expect_true(all(grepl("^\\[(INFO|UNUSUAL|INVALID)\\]", pieces[nzchar(pieces)])))
})
