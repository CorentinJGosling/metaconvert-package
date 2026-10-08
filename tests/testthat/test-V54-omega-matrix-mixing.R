# V54 -- a pool mixing omegas computed on different correlation matrices / metrics.
#
# An omega read off the standardised loadings of a polychoric (WLSMV) CFA is "ordinal
# omega": the reliability of hypothetical latent responses, not of the observed sum
# score, and larger than a Pearson-based omega on the same data (the ordinal-alpha
# argument of Chalmers 2018). Green & Yang's (2009) categorical omega uses the same
# polychoric model but returns to the observed-score metric. omega_matrix records which,
# as omega_estimator records the estimator: provenance, no arithmetic, a flag on a mix.
# The COLIVE RCADS sheet carries 34 Pearson and 37 polychoric matrices, so this is the
# ordinary case of a real omega reliability generalisation.

pool <- function(mats, types = rep("total", length(mats))) {
  data.frame(study_id = paste0("S", seq_along(mats)),
             omega = c(0.84, 0.88, 0.91, 0.86)[seq_along(mats)],
             # widths consistent with each n, so V47 (SE above its raw-scale ceiling)
             # stays out of these pools
             omega_ci_lo = c(0.81, 0.86, 0.90, 0.83)[seq_along(mats)],
             omega_ci_up = c(0.87, 0.90, 0.92, 0.89)[seq_along(mats)],
             n_sample = c(250, 400, 900, 300)[seq_along(mats)], n_items = 8,
             omega_type = types, omega_matrix = mats, stringsAsFactors = FALSE)
}
flags_of <- function(d) {
  s <- as.data.frame(suppressMessages(suppressWarnings(
    summary(convert_df(d, measure = "omega", verbose = FALSE), flags = TRUE))))
  if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
}

test_that("V54 fires when a polychoric omega meets a Pearson one, and says why", {
  f <- flags_of(pool(c("pearson", "polychoric", "pearson", "pearson")))
  expect_true(all(grepl("[INFO] Pool mixes omega metrics", f, fixed = TRUE)))
  expect_match(f[2], "computed on the polychoric basis", fixed = TRUE)
  expect_match(f[1], "latent responses, not of the observed sum score", fixed = TRUE)
  # flags are merged with "; ", so a message must not contain that separator itself:
  # every V54 token must survive the split whole
  msgs <- unlist(strsplit(f, "; ", fixed = TRUE))
  v54 <- grep("Pool mixes omega metrics", msgs, value = TRUE, fixed = TRUE)
  expect_length(v54, 4)
  expect_true(all(grepl("report the contrast$", v54)))
})

test_that("Pearson vs categorical (Green & Yang) is a mix of estimators of ONE target", {
  f <- flags_of(pool(c("pearson", "categorical", "pearson", "categorical")))
  expect_true(all(grepl("Pool mixes omega metrics", f, fixed = TRUE)))
  expect_match(f[1], "both target the observed sum score", fixed = TRUE)
  expect_false(any(grepl("latent responses", f, fixed = TRUE)))
})

test_that("homogeneous, unspecified-only and absent columns are silent", {
  for (m in c("pearson", "polychoric", "categorical")) {
    expect_false(any(grepl("Pool mixes omega metrics", flags_of(pool(rep(m, 4))))), info = m)
  }
  # "unspecified" is not a level (V39's rule): most papers never say which matrix
  expect_false(any(grepl("Pool mixes omega metrics",
                         flags_of(pool(c(NA, "unspecified", "not reported", "polychoric"))))))
  d <- pool(rep("pearson", 4)); d$omega_matrix <- NULL
  expect_false(any(grepl("Pool mixes omega metrics", flags_of(d))))
})

test_that("the normaliser maps extractor wording, refuses to guess from 'WLSMV', and is idempotent", {
  f <- metaConvert:::.normalise_omega_matrix
  expect_equal(f(c("Pearson", "covariance", "linear", "continuous")), rep("pearson", 4))
  expect_equal(f(c("polychoric", "Ordinal", "ordinal omega", "tetrachoric", "polychorique")),
               rep("polychoric", 5))
  expect_equal(f(c("categorical", "Green & Yang", "green_yang", "categorical omega")),
               rep("categorical", 4))
  # WLSMV produces both ordinal and categorical omega, so it identifies neither
  expect_warning(out <- f("WLSMV"), "Unrecognised omega_matrix")
  expect_equal(out, "unspecified")
  expect_equal(f(NA), "unspecified")
  expect_equal(f(f(c("Pearson", "ordinal", "Green & Yang"))), c("pearson", "polychoric", "categorical"))
})

test_that("es_from_omega() carries omega_matrix and it changes no number", {
  a <- es_from_omega(0.86, omega_se = 0.02, omega_matrix = "polychoric")
  b <- es_from_omega(0.86, omega_se = 0.02)
  expect_equal(a$omega_matrix, "polychoric")
  expect_equal(b$omega_matrix, "unspecified")
  expect_equal(a$omega, b$omega, tolerance = 1e-15)
  expect_equal(a$omega_se, b$omega_se, tolerance = 1e-15)
  # recycled like the other provenance arguments
  v <- es_from_omega(c(0.8, 0.9), omega_se = 0.02, omega_matrix = "pearson")
  expect_equal(v$omega_matrix, c("pearson", "pearson"))
})

test_that("convert_df() stores the normalised level, so it can be used as a moderator", {
  res <- suppressMessages(suppressWarnings(
    convert_df(pool(c("Pearson", "Polychorique", "Green & Yang", NA)), measure = "omega",
               verbose = FALSE)))
  s <- as.data.frame(suppressMessages(suppressWarnings(summary(res))))
  expect_equal(s$omega_matrix, c("pearson", "polychoric", "categorical", "unspecified"))
})

test_that("V54 is scoped by flag_group like the rest of the family", {
  d <- pool(c("pearson", "pearson", "polychoric", "polychoric"))
  d$outcome <- c("A", "A", "B", "B")
  expect_true(all(grepl("Pool mixes omega metrics", flags_of(d), fixed = TRUE)))
  s <- as.data.frame(suppressMessages(suppressWarnings(summary(
    convert_df(d, measure = "omega", verbose = FALSE,
               flag_options = list(flag_group = "outcome")), flags = TRUE))))
  f <- if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
  # each outcome is internally homogeneous, so no pool mixes anything
  expect_false(any(grepl("Pool mixes omega metrics", f, fixed = TRUE)))
})

test_that("the extraction sheet offers omega_matrix as a character column", {
  sh <- data_extraction_sheet(measure = "omega")
  expect_true("omega_matrix" %in% names(sh))
  expect_match(as.character(sh[1, "omega_matrix"]), "- character$")
})
