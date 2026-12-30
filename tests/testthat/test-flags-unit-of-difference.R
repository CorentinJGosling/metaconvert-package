# After 2.0.3: a difference that the means of its row do not give, and the direction of a chi-square near 0.
# All the numbers are invented.
.ud <- function(...) {
  d <- data.frame(study_id = "A", ..., stringsAsFactors = FALSE)
  s <- summary(suppressWarnings(suppressMessages(convert_df(d, measure = "g", verbose = FALSE))), flags = TRUE)
  paste(s$flags_crude, s$flags_adjusted, sep = "; ")
}
.ud_means <- function(...) .ud(n_exp = 40, n_nexp = 40, mean_exp = 32, mean_sd_exp = 9, mean_nexp = 25, mean_sd_nexp = 9,
                               mean_pre_exp = 20, mean_pre_nexp = 19, mean_pre_sd_exp = 8, mean_pre_sd_nexp = 8, ...)
.ud_an <- "is not an adjusted difference of the means of its row"

test_that("an adjusted difference in another unit than the means is an alert", {
  f <- .ud_means(ancova_md = 0.07, ancova_md_se = 0.02, n_cov_ancova = 1)
  expect_match(f, paste0("[UNUSUAL] 'ancova_md' = 0.07 ", .ud_an, ", which give 7 at the end point and 6 for the changes"), fixed = TRUE)
  expect_match(f, "possibly a slope of the model", fixed = TRUE)
  expect_match(f, "or a proportion beside means in percent", fixed = TRUE)
  # the standard error can come from the interval or from the p-value
  expect_match(.ud_means(ancova_md = 0.5, ancova_md_ci_lo = 0.1, ancova_md_ci_up = 0.9, n_cov_ancova = 1), .ud_an, fixed = TRUE)
  expect_match(.ud_means(ancova_md = 0.5, ancova_md_pval = 0.013, n_cov_ancova = 1), .ud_an, fixed = TRUE)
})

test_that("an adjusted difference that the means allow is silent", {
  expect_no_match(.ud_means(ancova_md = 6.4, ancova_md_se = 1.6, n_cov_ancova = 1), .ud_an, fixed = TRUE)
  # beyond both differences, within its own uncertainty
  expect_no_match(.ud_means(ancova_md = 3.5, ancova_md_se = 1.6, n_cov_ancova = 1), .ud_an, fixed = TRUE)
  # a sign alone is the affair of the check of the directions
  expect_no_match(.ud_means(ancova_md = -6.4, ancova_md_se = 1.6, n_cov_ancova = 1), .ud_an, fixed = TRUE)
  # the direction columns are read
  expect_no_match(.ud_means(ancova_md = -6.4, ancova_md_se = 1.6, n_cov_ancova = 1, reverse_ancova_md = TRUE), .ud_an, fixed = TRUE)
  # without baseline means, a small adjusted difference stays within the error of the crude one
  expect_no_match(.ud(n_exp = 15, n_nexp = 15, mean_exp = 30, mean_sd_exp = 9, mean_nexp = 23, mean_sd_nexp = 9,
                      ancova_md = 0.4, ancova_md_se = 0.5, n_cov_ancova = 1), .ud_an, fixed = TRUE)
})

test_that("a difference of the changes much smaller than that of the means can be a slope", {
  g <- function(md, se) .ud_means(md_change = md, md_change_se = se)
  f <- g(0.6, 0.15)
  expect_match(f, "'md_change' = 0.6 differs from", fixed = TRUE)
  expect_match(f, "possibly a slope of the model, the difference per week, month or visit", fixed = TRUE)
  expect_no_match(f, "a proportion beside means", fixed = TRUE)
  # larger than the means give: not a slope
  f <- g(14, 1.5)
  expect_match(f, "'md_change' = 14 differs from", fixed = TRUE)
  expect_no_match(f, "slope", fixed = TRUE)
  expect_no_match(g(5.8, 1.5), "differs from", fixed = TRUE)
})

test_that("a chi-square near 0 has no direction to oppose to its table", {
  dd <- "Direction disagreement"
  expect_no_match(.ud(n_exp = 30, n_nexp = 30, n_cases_exp = 7, n_cases_nexp = 6, chisq = 0), dd, fixed = TRUE)
  expect_no_match(.ud(n_exp = 30, n_nexp = 30, n_cases_exp = 7, n_cases_nexp = 6, chisq_pval = 1), dd, fixed = TRUE)
  expect_match(.ud(n_exp = 30, n_nexp = 30, n_cases_exp = 6, n_cases_nexp = 17, chisq = 8.53), dd, fixed = TRUE)
})
