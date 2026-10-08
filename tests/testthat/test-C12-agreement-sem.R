## C12 (audit 2026-09-27, C-2): the SEM counterpart of V31. An SEM computed as
## SD x sqrt(1 - ICC) from an absolute-agreement ICC has a df-based SE that leaves out
## the sampling of the occasion variance, so it is noted on the rows whose SELECTED
## route is sd_icc with an agreement ICC (a blank type is the package default,
## agreement). Consistency ICCs, internal-consistency SEMs and reported SEMs are not.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.sem_flags <- function(d, ...) {
  .q(summary(.q(convert_df(d, measure = "sem", verbose = FALSE, split_adjusted = FALSE, ...)),
             flags = TRUE))
}

test_that("an SEM from an agreement ICC is noted, one from a consistency ICC is not", {
  d <- data.frame(study_id = c("a", "b", "c", "d"), scale_sd = c(4, 5, 6, 5),
                  icc = c(0.80, 0.85, 0.82, 0.75), n_sample = 100, n_measurements = 2,
                  icc_type = c(NA, "consistency", "agreement", "ICC(A,k)"))
  s <- .sem_flags(d)
  expect_true(all(s$info_used == "sd_icc"))
  expect_match(s$flags[1], "[INFO] SEM from an absolute-agreement ICC", fixed = TRUE)
  expect_match(s$flags[1], "(from sd_icc)", fixed = TRUE)
  expect_false(grepl("absolute-agreement ICC", s$flags[2]))
  expect_match(s$flags[3], "[INFO] SEM from an absolute-agreement ICC", fixed = TRUE)
  expect_match(s$flags[4], "[INFO] SEM from an absolute-agreement ICC", fixed = TRUE)
})

test_that("C12 follows the selected route: a reported SEM or an alpha-based SEM is not noted", {
  d <- data.frame(study_id = c("a", "b"), scale_sd = c(4, 5), icc = c(0.80, NA),
                  cronbach_alpha = c(NA, 0.85), n_items = 10, sem = c(1.9, NA),
                  n_sample = 100, n_measurements = 2)
  s <- .sem_flags(d)
  expect_equal(s$info_used, c("sem", "sd_alpha"))
  expect_false(any(grepl("absolute-agreement ICC", s$flags)))
  # and only under measure = "sem"
  i <- .q(summary(.q(convert_df(d, measure = "icc", verbose = FALSE, split_adjusted = FALSE)),
                  flags = TRUE))
  expect_false(any(grepl("SEM from an absolute-agreement ICC", i$flags)))
})
