## data_extraction_sheet() and see_input_data() write the file names their usage shows
## (2026-09-29). Since 2.0.0 both replaced a missing `name` with "data_extract_metaConvert",
## so the documented defaults were never used and the second call overwrote the first file.

test_that("the two sheets are written under their documented default names", {
  skip_if_not_installed("rio")
  dir <- tempfile("mcv_names_")
  dir.create(dir)
  old <- setwd(dir)
  on.exit({ setwd(old); unlink(dir, recursive = TRUE) }, add = TRUE)
  suppressMessages(data_extraction_sheet(measure = "g", extension = ".csv"))
  suppressMessages(see_input_data(measure = "g", extension = ".csv"))
  expect_true(file.exists("mcv_data_extraction.csv"))
  expect_true(file.exists("mcv_input_data.csv"))
  expect_false(file.exists("data_extract_metaConvert.csv"))
})
