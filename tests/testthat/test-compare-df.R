## compare_df() on the two example datasets of the package (the example of ?compare_df): the rows
## that differ in each output form, two identical datasets, and an Excel file that exists, which is
## replaced only with overwrite = TRUE (tA-01 of the submission audit of 2.0.2). A short file that
## runs under CRAN (the list of tests/testthat.R): no other file that runs there calls compare_df().

.cmp_pair <- function() {
  list(d1 = df.compare1[order(df.compare1$author), ], d2 = df.compare2[order(df.compare2$year), ])
}

test_that("compare_df() returns the rows that differ, in the wide and long forms", {
  p <- .cmp_pair()
  w <- suppressMessages(compare_df(p$d1, p$d2, ordering_columns = c("author", "year"), output = "wide"))
  expect_s3_class(w, "data.frame")
  expect_equal(nrow(w), 8)
  expect_true(all(c("year_old", "year_new") %in% names(w)))
  l <- suppressMessages(compare_df(p$d1, p$d2, ordering_columns = c("author", "year"), output = "long"))
  expect_equal(nrow(l), 2 * nrow(w))
  expect_equal(sort(unique(l$chng_type)), c("df_extractor_1", "df_extractor_2"))
  h <- suppressMessages(compare_df(p$d1, p$d2, ordering_columns = c("author", "year")))
  expect_s3_class(h, "htmlTable")
})

test_that("two identical datasets give an empty data frame and say so", {
  p <- .cmp_pair()
  expect_message(e <- compare_df(p$d1, p$d1, ordering_columns = c("author", "year"), output = "wide"),
                 "identical")
  expect_equal(nrow(e), 0)
})

test_that("an existing Excel file is replaced only with overwrite = TRUE", {
  p <- .cmp_pair()
  f <- tempfile(fileext = ".xlsx")
  on.exit(unlink(f), add = TRUE)
  suppressMessages(compare_df(p$d1, p$d2, ordering_columns = c("author", "year"), output = "xlsx", file_name = f))
  expect_true(file.exists(f))
  size <- file.size(f)
  expect_error(compare_df(p$d1, p$d2, ordering_columns = c("author", "year"), output = "xlsx", file_name = f),
               "already exists. Use overwrite = TRUE to replace it", fixed = TRUE)
  expect_equal(file.size(f), size)
  expect_no_error(suppressMessages(compare_df(p$d1, p$d2, ordering_columns = c("author", "year"),
                                              output = "xlsx", file_name = f, overwrite = TRUE)))
  expect_true(file.exists(f))
})
