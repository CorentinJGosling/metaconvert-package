## The short list of test files that runs under CRAN (tests/testthat.R, preparation of 2.0.3). Under
## NOT_CRAN = "true" every file runs; under CRAN only the files named in `cran_files`. A name that
## matches no file would take a test out of the CRAN run without a word (a renamed file, say), so
## every name must be a file, the list must not be empty, the filter must select exactly these files,
## and no file of the list may skip itself under CRAN at its top (it would then run nothing there).

skip_on_cran()

.cran_list <- function() {
  f <- file.path(testthat::test_path(), "..", "testthat.R")
  if (!file.exists(f)) skip("tests/testthat.R is not beside the tests")
  ex <- parse(f, keep.source = FALSE)
  is_list <- vapply(ex, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
                      identical(e[[2]], as.name("cran_files")), logical(1))
  list(names = if (any(is_list)) eval(ex[[which(is_list)[1]]][[3]], baseenv()) else character(0),
       text = readLines(f, warn = FALSE))
}

test_that("the CRAN list of tests/testthat.R is not empty and names existing test files", {
  cl <- .cran_list()
  expect_true(is.character(cl$names) && length(cl$names) > 0, label = "cran_files is a non-empty character vector")
  expect_false(anyDuplicated(cl$names) > 0, label = "no name twice in cran_files")
  files <- list.files(testthat::test_path(), pattern = "^test.*\\.[rR]$")
  missing <- setdiff(paste0("test-", cl$names, ".R"), files)
  expect_identical(missing, character(0), label = "every name of cran_files is a test file")
})

test_that("the filter of tests/testthat.R selects exactly the files of the list", {
  cl <- .cran_list()
  # the filter is built from cran_files, as written in tests/testthat.R
  expect_true(any(grepl('filter = paste0("^(", paste(cran_files, collapse = "|"), ")$")', cl$text, fixed = TRUE)))
  flt <- paste0("^(", paste(cl$names, collapse = "|"), ")$")
  files <- list.files(testthat::test_path(), pattern = "^test.*\\.[rR]$")
  # testthat compares the filter with the name of the file without "test-" and ".R"
  stem <- sub("^test[-_]?", "", sub("\\.[rR]$", "", files))
  expect_setequal(files[grepl(flt, stem)], paste0("test-", cl$names, ".R"))
})

test_that("no file of the list skips itself under CRAN at its top", {
  cl <- .cran_list()
  for (n in cl$names) {
    f <- file.path(testthat::test_path(), paste0("test-", n, ".R"))
    if (!file.exists(f)) next
    top <- grepl("^skip_on_cran\\(\\)", readLines(f, warn = FALSE))
    expect_false(any(top), label = paste0("test-", n, ".R has no skip_on_cran() at its top"))
  }
})
