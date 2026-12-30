## compare_sources(): the values that several meta-analyses give for one trial. Invented numbers.

.cs <- function(g, se = .2, review = paste("Review", seq_along(g)), ...) {
  data.frame(trial = "T1", outcome = "anxiety", review = review, es_crude = g, se_crude = se, stringsAsFactors = FALSE, ...)
}
.cs_run <- function(d, ...) compare_sources(d, trial = "trial", outcome = "outcome", source = "review", ...)

test_that("three sources, one with the opposite sign: one mirror, named", {
  r <- .cs_run(.cs(c(.42, -.42, .45)))
  expect_equal(nrow(r), 1L)
  expect_match(r$finding, "mirror"); expect_equal(r$to_check, "Review 2"); expect_equal(r$rows, "2")
  expect_equal(r$n_sources, 3L); expect_equal(r$largest_gap, .87)
  expect_equal(r$values, "Review 1: 0.42 (SE 0.20) | Review 2: -0.42 (SE 0.20) | Review 3: 0.45 (SE 0.20)")
  expect_named(r, c("trial", "outcome", "n_sources", "n_values", "finding", "to_check", "largest_gap", "values", "rows"))
})

test_that("two instruments are not compared when the column is given", {
  d <- .cs(c(.42, -.42), instrument = c("Scale A", "Scale B"))
  expect_equal(.cs_run(d)$to_check, "Review 1, Review 2")
  expect_equal(nrow(.cs_run(d, instrument = "instrument")), 0L)
  # an instrument left blank is compared with all
  d$instrument[2] <- NA
  expect_equal(nrow(.cs_run(d, instrument = "instrument")), 1L)
})

test_that("a gap needs its size and its standard errors", {
  expect_equal(.cs_run(.cs(c(.3, 1.1)))$finding, "gap")
  expect_equal(nrow(.cs_run(.cs(c(.3, .75)))), 0L)
  expect_equal(nrow(.cs_run(.cs(c(.3, 1.1), se = .6))), 0L)
  expect_equal(nrow(.cs_run(.cs(c(.3, .75)), min_gap = .4)), 1L)
  # the value that no other source gives is the one to check
  expect_equal(.cs_run(.cs(c(.3, 1.4, .35)))$to_check, "Review 2")
})

test_that("small opposite values and opposite values of another precision are no mirrors", {
  expect_equal(nrow(.cs_run(.cs(c(.1, -.1)))), 0L)
  expect_equal(nrow(.cs_run(.cs(c(.24, -.24), se = c(.2, .4)))), 0L)
  expect_match(.cs_run(.cs(c(.24, -.24)))$finding, "mirror")
})

test_that("values of one source, of two trials, outcomes or interventions are not compared", {
  expect_equal(nrow(.cs_run(.cs(c(.3, 1.4), review = "Review 1"))), 0L)
  d <- .cs(c(.3, 1.4)); d$outcome[2] <- "sleep"; expect_equal(nrow(.cs_run(d)), 0L)
  d <- .cs(c(.3, 1.4)); d$trial[2] <- "T2"; expect_equal(nrow(.cs_run(d)), 0L)
  d <- .cs(c(.3, 1.4), drug = c("a", "b"))
  expect_equal(nrow(.cs_run(d, intervention = "drug")), 0L); expect_equal(nrow(.cs_run(d)), 1L)
  # case and spaces do not separate two labels, and a missing value is left out
  d <- .cs(c(.3, 1.4, NA)); d$outcome[2] <- " Anxiety "
  expect_equal(.cs_run(d)$n_values, 2L)
})

test_that("all = TRUE lists the agreements after the findings", {
  d <- rbind(.cs(c(.3, .31)), transform(.cs(c(.3, 1.4)), trial = "T2"))
  r <- .cs_run(d, all = TRUE)
  expect_equal(r$trial, c("T2", "T1")); expect_equal(r$finding, c("gap", "")); expect_equal(nrow(.cs_run(d)), 1L)
  expect_named(.cs_run(d[1:2, ]), names(r))
})

test_that("a summary() is read directly, and the arguments are checked", {
  x <- data.frame(study_id = c("a", "b"), trial = "T1", outcome = "o", review = c("R1", "R2"), n_exp = 40, n_nexp = 40,
                  mean_exp = c(10, 14.2), mean_sd_exp = 4, mean_nexp = c(14, 10.1), mean_sd_nexp = 4)
  s <- suppressWarnings(suppressMessages(summary(convert_df(x, measure = "g", verbose = FALSE))))
  expect_match(.cs_run(s)$finding, "mirror")
  expect_error(compare_sources(1, "a", "b", "c"), "data frame")
  expect_error(compare_sources(x, "zz", "outcome", "review"), "no column 'zz'")
  expect_error(.cs_run(.cs(c(1, 2)), min_gap = -1), "min_gap")
  expect_error(.cs_run(.cs(c(1, 2)), all = NA), "'all'")
})
