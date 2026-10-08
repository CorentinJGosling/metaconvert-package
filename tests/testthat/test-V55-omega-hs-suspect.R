# omega_HS vs omega_S, and V55.
#
# On a bifactor model a subscale has two omegas (Rodriguez, Reise & Haviland 2016):
# omega_S, the reliability of the subscale score (general + specific variance, ~.80),
# and omega_HS, the specific factor's share alone (typically .05-.30; "omega group" in
# psych::omega()). They share the word "subscale" in most papers. The COLIVE RCADS sheet
# holds ten omega_HS values (McKenzie 2019, .04-.25) coded 'subscale': with one label for
# both, V38 cannot see the mix and they would be pooled beside omega_S values at face
# value. Hence a distinct level, and V55, which reads the value.

pool <- function(vals, types) {
  data.frame(study_id = paste0("S", seq_along(vals)), omega = vals,
             omega_ci_lo = vals - 0.03, omega_ci_up = vals + 0.03,
             n_sample = 300, n_items = 7, omega_type = types, stringsAsFactors = FALSE)
}
flags_of <- function(d, ...) {
  s <- as.data.frame(suppressMessages(suppressWarnings(
    summary(convert_df(d, measure = "omega", verbose = FALSE, ...), flags = TRUE))))
  if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
}

test_that("hierarchical_subscale is its own level, with the labels papers use", {
  f <- metaConvert:::.normalise_omega_type
  expect_equal(f(c("hierarchical_subscale", "omega_hs", "omegaHS", "omega group",
                   "Hierarchical subscale", "subscale hierarchical")),
               rep("hierarchical_subscale", 6))
  expect_equal(f(c("subscale", "omega subscale")), rep("subscale", 2))
  expect_equal(f(f("omega_hs")), "hierarchical_subscale")   # idempotent
  expect_true(is.na(f(NA)))                                   # blank stays blank (V38 rule)
})

test_that("V55 flags an omega_HS-sized value recorded as 'subscale' or 'total'", {
  f <- flags_of(pool(c(0.12, 0.83, 0.19, 0.80), c("subscale", "subscale", "subscale", NA)))
  expect_match(f[1], "[UNUSUAL] Low omega for its label", fixed = TRUE)
  expect_match(f[3], "[UNUSUAL] Low omega for its label", fixed = TRUE)
  expect_false(grepl("Low omega for its label", f[2], fixed = TRUE))
  expect_false(grepl("Low omega for its label", f[4], fixed = TRUE))
  # a blank omega_type is the documented default 'total', and is checked as such
  g <- flags_of(pool(c(0.30, 0.85), c(NA, NA)))
  expect_match(g[1], "omega_type = 'total'", fixed = TRUE)
  expect_equal(lengths(regmatches(g[1], gregexpr("Low omega for its label", g[1], fixed = TRUE))), 1L)
})

test_that("V55 routes to the crude scope only (its first quoted token is a crude column)", {
  s <- as.data.frame(suppressMessages(suppressWarnings(
    summary(convert_df(pool(c(0.30, 0.85), c(NA, NA)), measure = "omega", verbose = FALSE),
            flags = TRUE))))
  expect_true(grepl("Low omega for its label", s$flags_crude[1], fixed = TRUE))
  if ("flags_adjusted" %in% names(s))
    expect_false(any(grepl("Low omega for its label", s$flags_adjusted, fixed = TRUE)))
})

test_that("V55 leaves correctly labelled omega_HS and omega_h alone", {
  f <- flags_of(pool(c(0.12, 0.19, 0.35), c("hierarchical_subscale", "omega_hs", "hierarchical")))
  expect_false(any(grepl("Low omega for its label", f, fixed = TRUE)))
})

test_that("V55's threshold is a flag option; 0 disables it", {
  d <- pool(c(0.45, 0.85), c("subscale", "subscale"))
  expect_false(any(grepl("Low omega", flags_of(d), fixed = TRUE)))
  expect_true(any(grepl("Low omega", flags_of(d, flag_options = list(omega_hs_suspect_max = 0.5)),
                        fixed = TRUE)))
  d2 <- pool(c(0.12, 0.85), c("subscale", "subscale"))
  expect_false(any(grepl("Low omega", flags_of(d2, flag_options = list(omega_hs_suspect_max = 0)),
                         fixed = TRUE)))
})

test_that("passing the V55 threshold to summary() warns that it arrives too late", {
  res <- suppressMessages(suppressWarnings(
    convert_df(pool(c(0.12, 0.85), c("subscale", "subscale")), measure = "omega", verbose = FALSE)))
  expect_warning(summary(res, flags = TRUE, flag_options = list(omega_hs_suspect_max = 0.5)),
                 "cannot reach the input-data checks")
})

test_that("V38 names omega_HS when it is in the pool", {
  f <- flags_of(pool(c(0.12, 0.83, 0.80), c("hierarchical_subscale", "subscale", "subscale")))
  expect_true(all(grepl("[INFO] Pool mixes omega estimands", f, fixed = TRUE)))
  expect_match(f[2], "dimensionality index rather than the reliability of any score", fixed = TRUE)
  # the total-vs-hierarchical sentence is only given where that pair is in the pool
  expect_false(any(grepl("omega_h is systematically smaller", f, fixed = TRUE)))
  h <- flags_of(pool(c(0.90, 0.80), c("total", "hierarchical")))
  expect_true(all(grepl("omega_h is systematically smaller", h, fixed = TRUE)))
})
