# es_from_ordinal_counts(): one effect from a table of ordered categories (2026-12-29)

test_that("the improved categories are grouped against all the others", {
  # seven ratings from "very much improved" to "very much worse": the first two by default
  s1 <- es_from_ordinal_counts(counts_exp = c(3, 4, 2, 1, 1, 0, 0), counts_nexp = c(0, 0, 5, 4, 1, 1, 0))
  # better / the same / worse
  s2 <- es_from_ordinal_counts(c(9, 4, 2), c(6, 5, 2), n_improved = 1)
  s3 <- es_from_ordinal_counts(c(8, 13, 7, 3), c(3, 7, 12, 7), n_improved = 2)
  # good / fair / poor
  s4 <- es_from_ordinal_counts(c(32, 3, 1), c(20, 10, 6), n_improved = 1)
  s <- rbind(s1, s2, s3, s4)
  expect_equal(s$logor, c(3.646, 0.560, 1.384, 1.856), tolerance = 1e-3)
  expect_equal(s$g, c(1.934, 0.300, 0.753, 1.012), tolerance = 2e-3)
  expect_equal(s$g_se, c(0.829, 0.410, 0.298, 0.342), tolerance = 2e-3)
  expect_identical(unique(s$info_used), "ordinal_counts")
  # the 2x2 table of the grouped counts, and one row whatever the number of categories
  ref <- es_from_2x2_sum(n_cases_exp = c(7, 9, 21, 32), n_exp = c(11, 15, 31, 36),
                         n_cases_nexp = c(0, 6, 10, 20), n_nexp = c(11, 13, 29, 36))
  k <- setdiff(names(ref), "info_used")
  expect_equal(s[k], ref[k], ignore_attr = TRUE)
  expect_equal(es_from_ordinal_counts(c(9, 4, 2), c(6, 5, 2), 1, reverse_ordinal = TRUE)$logor, -s2$logor)
})

test_that("several tables are entered with one row each", {
  e <- rbind(c(9, 4, 2), c(32, 3, 1)); n <- rbind(c(6, 5, 2), c(20, 10, 6))
  both <- es_from_ordinal_counts(e, n, n_improved = 1)
  expect_equal(both$logor, c(0.560, 1.856), tolerance = 1e-3)
  expect_equal(es_from_ordinal_counts(as.data.frame(e), as.data.frame(n), n_improved = 1), both)
  # where "improved" stops can differ between the tables
  two <- es_from_ordinal_counts(e, n, n_improved = c(1, 2))
  expect_equal(two$logor, c(both$logor[1], es_from_ordinal_counts(e[2, ], n[2, ], 2)$logor))
  expect_error(es_from_ordinal_counts(e, n[1, ], 1), "as many tables")
  expect_error(es_from_ordinal_counts(e, n, c(1, 1, 1)), "'n_improved'")
})

test_that("a category without a number is an error unless the caller says it is zero", {
  gap <- c(3, 4, 2, 1, NA, NA, NA)
  expect_error(es_from_ordinal_counts(gap, c(0, 0, 5, 4, 1, 1, 0)), "categories 5, 6, 7 of 'counts_exp' have no number")
  z <- es_from_ordinal_counts(gap, c(0, 0, 5, 4, 1, 1, 0), missing_as_zero = TRUE)
  expect_equal(z, es_from_ordinal_counts(c(3, 4, 2, 1, 0, 0, 0), c(0, 0, 5, 4, 1, 1, 0)))
  # the row is named when there are several, and a group without any number is never read as empty
  expect_error(es_from_ordinal_counts(rbind(c(9, 4, 2), c(32, 3, 1)), rbind(c(6, 5, 2), c(20, NA, 6)), 1),
               "category 2 of 'counts_nexp' \\(row 2\\) has no number")
  expect_error(es_from_ordinal_counts(c(NA, NA, NA), c(6, 5, 2), 1, missing_as_zero = TRUE), "no participant")
  expect_error(es_from_ordinal_counts(c(0, 0, 0), c(6, 5, 2), 1), "no participant")
})

test_that("the call stops on what is not a table of counts", {
  # where "improved" stops is asked, except for seven categories
  expect_error(es_from_ordinal_counts(c(9, 4, 2), c(6, 5, 2)), "'n_improved'")
  for (bad in list(0, 3, 1.5, NA)) expect_error(es_from_ordinal_counts(c(9, 4, 2), c(6, 5, 2), bad), "'n_improved'")
  expect_error(es_from_ordinal_counts(c(9, 4, 2), c(6, 7), 1), "same categories")
  expect_error(es_from_ordinal_counts(9, 6, 1), "at least two categories")
  expect_error(es_from_ordinal_counts(c(60.5, 26.7, 12.8), c(6, 5, 2), 1), "whole numbers")
  expect_error(es_from_ordinal_counts(c(9, -4, 2), c(6, 5, 2), 1), "whole numbers")
  expect_error(es_from_ordinal_counts(c("9", "4", "2"), c(6, 5, 2), 1), "'counts_exp' argument must be numeric")
  expect_error(es_from_ordinal_counts(c(9, 4, 2), data.frame(a = "6", b = 5, c = 2), 1), "'counts_nexp' argument must be numeric")
  expect_error(es_from_ordinal_counts(c(9, 4, 2), c(6, 5, 2), 1, reverse_ordinal = c(TRUE, FALSE)), "'reverse_ordinal'")
  expect_warning(es_from_ordinal_counts(c(9, 4, 2), c(6, 5, 2), 1, reverse_ordinal = "maybe"), "'reverse_ordinal'")
  expect_identical(nrow(es_from_ordinal_counts(numeric(0), numeric(0), 1)), 0L)
})
