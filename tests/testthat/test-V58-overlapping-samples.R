## V58: overlapping samples within a pool, keyed on the optional cohort_id column
## (COLIVE audit 2026-09-27, P0-5). Category H sees a repeated study_id; V58 sees the
## same participants counted twice: a sample beside its subgroups, or one cohort
## reported by two papers. Without cohort_id it is silent.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.v58_flags <- function(d, ...) {
  .q(summary(.q(convert_df(d, measure = "alpha", verbose = FALSE, split_adjusted = FALSE, ...)),
             flags = TRUE))$flags
}

test_that("V58 flags a sample beside its subgroups, and one cohort in two papers", {
  d <- data.frame(study_id = c("G23", "G23", "G23", "G25"),
                  cohort_id = "DE1562",
                  cronbach_alpha = c(.87, .86, .88, .89),
                  n_sample = c(1562, 818, 744, 1562), n_items = 10)
  f <- .v58_flags(d)
  expect_match(f[1], "Overlapping samples: 'n_sample' = 1562 equals the sum of G23 (row 2), G23 (row 3) (818 + 744)",
               fixed = TRUE)
  expect_match(f[1], "Same sample in two papers", fixed = TRUE)
  expect_match(f[2], "Same sample in two papers", fixed = TRUE)
  expect_match(f[4], "Same sample in two papers: the participants behind 'n_sample' = 1562 belong to cohort 'DE1562', which this pool also holds from G23",
               fixed = TRUE)
  expect_false(grepl("Overlapping", f[2]))
  # [UNUSUAL], and no "; " inside a V58 message (the flag merge splits on it)
  v58 <- grep("Overlapping|Same sample", unlist(strsplit(f, "; ")), value = TRUE)
  expect_true(length(v58) > 0 && all(startsWith(v58, "[UNUSUAL] ")))
})

test_that("V58 leaves two rows of one paper with the same n to Category H", {
  # Kim 2024: T1 and T2 of the same 55 children under one study_id. H already names the
  # repeated study, so V58 adds nothing. A "same cohort, same n" criterion was tried and
  # dropped: it duplicated H here and false-alarmed on Ebesutani 2015, whose two
  # disjoint grade groups both have n = 149 on the panic subscale.
  kim <- data.frame(study_id = "Kim", cohort_id = "K55", cronbach_alpha = c(.79, .81),
                    n_sample = 55, n_items = 10)
  f <- .v58_flags(kim)
  expect_false(any(grepl("Overlapping|Same sample", f)))
  expect_true(all(grepl("Duplicate study_id 'Kim'", f, fixed = TRUE)))     # Category H, both rows
  eb <- data.frame(study_id = "E15", cohort_id = "E307", cronbach_alpha = c(.90, .85, .87),
                   n_sample = c(149, 149, 100), n_items = 10)
  expect_false(any(grepl("Overlapping|Same sample", .v58_flags(eb))))
})

test_that("V58 stays silent on distinct samples of one paper, and without cohort_id", {
  # Stevanovic 2017: country samples of one paper; 289 + 263 = 552 is within 2% of 548,
  # which is why the check is keyed on the cohort and not on the paper
  s <- data.frame(study_id = "Stev", cohort_id = c("rs", "mk", "ba"),
                  cronbach_alpha = c(.80, .82, .81), n_sample = c(548, 289, 263), n_items = 10)
  expect_false(any(grepl("Overlapping|Same sample", .v58_flags(s))))
  d <- data.frame(study_id = "G23", cronbach_alpha = c(.87, .86, .88),
                  n_sample = c(1562, 818, 744), n_items = 10)
  expect_false(any(grepl("Overlapping|Same sample", .v58_flags(d))))
})

test_that("V58 is scoped by flag_group and switched off with enable_cross_row = FALSE", {
  d <- data.frame(study_id = "G23", cohort_id = "DE1562", cronbach_alpha = c(.87, .86, .88),
                  n_sample = c(1562, 818, 744), n_items = 10, outcome = c("total", "total", "other"))
  expect_false(any(grepl("Overlapping", .v58_flags(d, flag_options = list(flag_group = "outcome")))))
  expect_true(grepl("Overlapping", .v58_flags(d)[1]))
  expect_false(any(grepl("Overlapping|Same sample",
                         .v58_flags(d, flag_options = list(enable_cross_row = FALSE)))))
})

test_that("V58's tolerance is overlap_tol, with a floor of two participants", {
  # Donnelly 2019: 186 + 164 = 350 subgroup rows beside an analysed total of 345
  d <- data.frame(study_id = "D19", cohort_id = "D345", cronbach_alpha = c(.87, .86, .88),
                  n_sample = c(345, 186, 164), n_items = 10)
  expect_true(grepl("Overlapping", .v58_flags(d)[1]))                                  # 5 <= 0.02 x 345
  expect_false(grepl("Overlapping", .v58_flags(d, flag_options = list(overlap_tol = 0.01))[1]))
  d$n_sample <- c(95, 50, 47)                                                          # 2 off, floor 2
  expect_true(grepl("Overlapping", .v58_flags(d, flag_options = list(overlap_tol = 0))[1]))
})

test_that("V58 reads a blank or NA cohort_id as unknown", {
  d <- data.frame(study_id = c("A", "B", "C"), cohort_id = c("", NA, " "),
                  cronbach_alpha = c(.87, .86, .88), n_sample = c(100, 60, 40), n_items = 10)
  expect_false(any(grepl("Overlapping|Same sample", .v58_flags(d))))
})
