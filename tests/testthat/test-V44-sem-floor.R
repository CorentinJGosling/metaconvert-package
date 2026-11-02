## V44 under measure = "sem" (audit 2026-09-27, C-6). The floor effect that governs the
## closed-form reliability variance also governs the df-based SE of an SEM computed as
## SD x sqrt(1 - alpha or omega). Under sem_df = "nk" that SE is anti-conservative on
## Likert items (1.4 to 2.4 times on the BMJ's PHQ-9 samples), under the default
## df = n - 1 it is conservative except at a severe floor (below 0.10). The flag reads
## the SEM routes, so a row whose SEM is reported is left alone.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.sem_flags <- function(d, ...) {
  .q(summary(.q(convert_df(d, measure = "sem", verbose = FALSE, split_adjusted = FALSE, ...)),
             flags = TRUE))$flags
}
# item means on a 0-3 scale: 0.2 -> distance 0.067, 0.45 -> 0.15, 0.7 -> 0.233, 1.2 -> 0.40
.floor_df <- function() {
  data.frame(study_id = c("very_severe", "severe", "mild", "none"), scale_sd = c(4, 5, 5, 6),
             cronbach_alpha = c(0.80, 0.81, 0.82, 0.85), n_sample = 200, n_items = 10,
             scale_mean = c(2, 4.5, 7, 12), scale_min = 0, n_response_categories = 4)
}

test_that("under sem_df = 'nk' the floor is [UNUSUAL] below 0.20 and [INFO] below 0.28", {
  f <- .sem_flags(.floor_df(), sem_df = "nk")
  expect_match(f[1], "[UNUSUAL] Floor effect in the response distribution ('scale_mean'", fixed = TRUE)
  expect_match(f[1], "with sem_df = 'nk'", fixed = TRUE)
  expect_match(f[2], "[UNUSUAL] Floor effect", fixed = TRUE)
  expect_match(f[3], "[INFO] Floor effect in the response distribution", fixed = TRUE)
  expect_false(grepl("Floor effect", f[4]))
})

test_that("under the default df = n - 1 only a floor below 0.10 is noted, as [INFO]", {
  f <- .sem_flags(.floor_df())
  expect_match(f[1], "[INFO] Floor effect in the response distribution", fixed = TRUE)
  expect_match(f[1], "of 0.07, below 0.10", fixed = TRUE)
  expect_match(f[1], "with df = n - 1 is conservative at most floors", fixed = TRUE)
  expect_false(any(grepl("Floor effect", f[2:4])))
  # no "; " inside the message
  pieces <- unlist(strsplit(f, "; "))
  expect_true(all(grepl("^\\[(INFO|UNUSUAL|INVALID)\\]", pieces[nzchar(pieces)])))
})

test_that("a row whose SEM is reported, or an omega row, is read through the route that is selected", {
  d <- .floor_df()
  d$sem <- c(1.5, NA, NA, NA)                    # row 1: the reported SEM is the route
  f <- .sem_flags(d, sem_df = "nk")
  expect_false(grepl("Floor effect", f[1]))
  expect_match(f[2], "[UNUSUAL] Floor effect", fixed = TRUE)
  # SD x sqrt(1 - omega) is the internal-consistency route too
  o <- .floor_df()
  o$omega <- o$cronbach_alpha
  o$cronbach_alpha <- NULL
  o$omega_type <- "total"
  f <- .sem_flags(o, sem_df = "nk")
  expect_match(f[1], "[UNUSUAL] Floor effect", fixed = TRUE)
})

test_that("measure = 'alpha' keeps its own V44 message, unchanged", {
  f <- .q(summary(.q(convert_df(.floor_df(), measure = "alpha", verbose = FALSE,
                                split_adjusted = FALSE)), flags = TRUE))$flags
  # re-pinned in lot 3 (2026-09-28, B3): the message names the coefficient, no longer
  # "reliability"; re-pinned on 2026-11-02, when the maintainer ruled that user-visible
  # text quotes no simulation figures: "anti-conservative" with the c range became "too
  # small" with its consequence for I-squared
  expect_match(f[1], "The closed-form (n, k) alpha standard error is too small here",
               fixed = TRUE)
  expect_false(grepl("SEM's standard error", f[1]))
})
