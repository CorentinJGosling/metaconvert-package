## Lot 3 (2026-09-28), items A2 and A8: the type and provenance labels.
##
## convert_df() normalises alpha_type, omega_type, omega_matrix, omega_estimator,
## sem_basis and scale_metric with warn = FALSE, so an unreadable cell (a typo, a level
## the package does not know) became "unspecified" in silence and left the check that
## reads the column (V38, V39, V45, V54, V59, E9, V44). V61, the twin of V49, names it.
## A cell SAYING the value was not reported is a blank, for every column, accents folded
## (COLIVE writes 'non precisee' with its accents, which made .normalise_omega_matrix()
## warn on a direct call of es_from_omega()). alpha_type is now stored normalised, as the
## omega columns are. And alpha_type gains "observed": an observed-score alpha, raw or
## standardised not stated, which conflicts with "polychoric" only.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.sum_flags <- function(d, measure, ...) {
  as.data.frame(.q(summary(.q(convert_df(d, measure = measure, verbose = FALSE,
                                          split_adjusted = FALSE, ...)), flags = TRUE)))
}
.acc <- function() paste0("Non pr", intToUtf8(0xe9), "cis", intToUtf8(0xe9), "e")

test_that("V61 names an unreadable alpha_type, and alpha_type is stored normalised", {
  d <- data.frame(study_id = c("a", "b", "c"), cronbach_alpha = c(.80, .84, .82),
                  n_sample = 200, n_items = 10, alpha_type = c("ordinl", "Raw", NA))
  s <- .sum_flags(d, "alpha")
  expect_match(s$flags[1], "[UNUSUAL] Unrecognised 'alpha_type' value 'ordinl'", fixed = TRUE)
  # the check is named by what it detects, not by its internal code (audit 2026-10-07)
  expect_match(s$flags[1], "mixing alpha types", fixed = TRUE)
  expect_false(grepl("V45", s$flags[1], fixed = TRUE))
  expect_false(grepl("Unrecognised", s$flags[2], fixed = TRUE))
  expect_false(grepl("Unrecognised", s$flags[3], fixed = TRUE))
  # the output carries the levels the flags see, not the strings typed on the sheet
  expect_equal(s$alpha_type, c("unspecified", "covariance", "unspecified"))
  # no estimate moves
  s0 <- .sum_flags(d[, setdiff(names(d), "alpha_type")], "alpha")
  expect_equal(s$es, s0$es, tolerance = 1e-14)
  expect_equal(s$se, s0$se, tolerance = 1e-14)
})

test_that("V61 names unreadable omega_type, omega_matrix and omega_estimator cells", {
  o <- data.frame(study_id = c("a", "b"), omega = c(.85, .80), omega_se = .02,
                  omega_type = c("hierarchcal", "total"), omega_matrix = c("polychorc", "pearson"),
                  omega_estimator = c("bifactr", "cfa_bifactor"))
  s <- .sum_flags(o, "omega")
  for (col in c("omega_type", "omega_matrix", "omega_estimator")) {
    expect_match(s$flags[1], paste0("[UNUSUAL] Unrecognised '", col, "'"), fixed = TRUE,
                 label = col)
  }
  expect_false(grepl("Unrecognised", s$flags[2], fixed = TRUE))
  # a direct call still warns: only convert_df() hands the matter to the flag
  expect_warning(es_from_omega(0.8, omega_se = 0.02, omega_matrix = "polychorc"),
                 "Unrecognised omega_matrix")
})

test_that("V61 is scoped to the measures whose checks read the column", {
  d <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(.80, .84), omega = c(.85, .86),
                  omega_se = .02, n_sample = 200, n_items = 10,
                  alpha_type = c("ordinl", "raw"), omega_estimator = c("bifactr", "cfa_1factor"))
  sa <- .sum_flags(d, "alpha")
  expect_match(sa$flags[1], "'alpha_type'", fixed = TRUE)
  expect_false(grepl("'omega_estimator'", sa$flags[1], fixed = TRUE))
  so <- .sum_flags(d, "omega")
  expect_match(so$flags[1], "'omega_estimator'", fixed = TRUE)
  expect_false(grepl("'alpha_type'", so$flags[1], fixed = TRUE))
})

test_that("a cell saying the value was not reported is a blank for every label column", {
  cells <- c("non precise", .acc(), "not reported", "NR", "unspecified")
  f <- list(alpha_type = metaConvert:::.normalise_alpha_type,
            omega_type = metaConvert:::.normalise_omega_type,
            omega_matrix = metaConvert:::.normalise_omega_matrix,
            omega_estimator = metaConvert:::.normalise_omega_estimator,
            sem_basis = metaConvert:::.normalise_sem_basis)
  for (nm in names(f)) {
    expect_silent(out <- f[[nm]](cells))
    expect_equal(out, rep("unspecified", length(cells)), label = nm)
  }
  # scale_metric: a blank is the documented default, a not-reported cell is unknown
  expect_equal(metaConvert:::.normalise_scale_metric(c(NA, "", "non precise")),
               c("sum", "sum", "unspecified"))
  # the ICC keeps its own rule (a blank takes the package default), on the same list
  expect_true(all(metaConvert:::.icc_type_is_blank(cells)))
  # COLIVE's cell no longer warns on a direct call
  expect_silent(es_from_omega(0.8, omega_se = 0.02, omega_matrix = .acc()))
  # and raises no V61 in the pipeline
  o <- data.frame(study_id = "a", omega = .85, omega_se = .02, omega_matrix = .acc(),
                  omega_type = "non precise")
  expect_false(grepl("Unrecognised", .sum_flags(o, "omega")$flags[1], fixed = TRUE))
})

test_that("COLIVE's own type labels are read as they are: no V61, and the audit's levels", {
  # the labels of the COLIVE RCADS sheet (audit 2026-09-27, script 58)
  expect_equal(metaConvert:::.normalise_alpha_type(c("Cronbach alpha", "Ordinal alpha")),
               c("covariance", "polychoric"))
  expect_equal(metaConvert:::.normalise_omega_matrix(c(NA, .acc(), "Pearson", "polychorique")),
               c("unspecified", "unspecified", "pearson", "polychoric"))
  expect_equal(metaConvert:::.normalise_omega_type(c("hierarchical", "subscale", "total",
                                                     "unspecified")),
               c("hierarchical", "subscale", "total", "unspecified"))
  expect_equal(metaConvert:::.normalise_omega_estimator(c("cfa_1factor", "cfa_bifactor",
                                                          "efa_schmid_leiman", "unspecified")),
               c("cfa_1factor", "cfa_bifactor", "efa_schmid_leiman", "unspecified"))
  d <- data.frame(study_id = paste0("s", 1:4), omega = c(.85, .8, .9, .7), omega_se = .02,
                  omega_type = c("hierarchical", "subscale", "total", "unspecified"),
                  omega_matrix = c(NA, .acc(), "Pearson", "polychorique"),
                  omega_estimator = c("cfa_1factor", "cfa_bifactor", "efa_schmid_leiman",
                                      "unspecified"))
  expect_false(any(grepl("Unrecognised", .sum_flags(d, "omega")$flags, fixed = TRUE)))
  a <- data.frame(study_id = c("a", "b"), cronbach_alpha = c(.8, .85), n_sample = 200,
                  n_items = 10, alpha_type = c("Cronbach alpha", "Ordinal alpha"))
  expect_false(any(grepl("Unrecognised", .sum_flags(a, "alpha")$flags, fixed = TRUE)))
})

test_that("sem_basis keeps its warning under measure = 'sem', and gets V61 and the blank list", {
  d <- data.frame(study_id = c("a", "b"), sem = c(2, 2.2), n_sample = 100,
                  sem_basis = c("from the manual", "non precise"))
  w <- character(0)
  res <- withCallingHandlers(convert_df(d, measure = "sem", verbose = FALSE, split_adjusted = FALSE),
                             warning = function(cnd) {
                               w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning")
                             })
  expect_equal(sum(grepl("Unrecognised sem_basis", w)), 1L)
  expect_false(any(grepl("non precise", w, fixed = TRUE)))
  f <- as.data.frame(.q(summary(res, flags = TRUE)))$flags
  expect_match(f[1], "[UNUSUAL] Unrecognised 'sem_basis' value 'from the manual'", fixed = TRUE)
  expect_false(grepl("Unrecognised", f[2], fixed = TRUE))
})

test_that("alpha_type 'observed' conflicts with polychoric only, and has its synonyms", {
  f <- metaConvert:::.normalise_alpha_type
  expect_equal(f(c("observed", "Observed score", "observed_score_alpha", "pearson")),
               rep("observed", 4))
  # no synonym collides with an existing level
  expect_equal(f(c("raw", "std.alpha", "ordinal", "cronbach")),
               c("covariance", "correlation", "polychoric", "covariance"))
  expect_equal(f(f(c("observed", "pearson"))), c("observed", "observed"))
  pool <- function(types) {
    data.frame(study_id = paste0("S", seq_along(types)), cronbach_alpha = .8 + seq_along(types) / 100,
               n_sample = 200, n_items = 10, alpha_type = types)
  }
  mix <- function(types) grepl("Pool mixes alpha types", .sum_flags(pool(types), "alpha")$flags)
  expect_false(any(mix(c("observed", "covariance", "observed"))))
  expect_false(any(mix(c("observed", "correlation", "observed"))))
  hit <- mix(c("observed", "polychoric", "observed"))
  expect_true(all(hit))
  f3 <- .sum_flags(pool(c("observed", "polychoric", "covariance")), "alpha")$flags
  expect_match(f3[1], "observed-score (raw or standardised) alpha while", fixed = TRUE)
  # raw beside standardised still conflicts, and observed stays out of that pair
  f4 <- .sum_flags(pool(c("covariance", "correlation", "observed")), "alpha")$flags
  expect_true(all(grepl("Pool mixes alpha types", f4[1:2])))
  expect_false(grepl("Pool mixes alpha types", f4[3]))
})

test_that("an observed-score alpha gives an SEM (V59 refuses only the latent-response one)", {
  d <- data.frame(study_id = c("a", "b"), scale_sd = 5, cronbach_alpha = .85, n_sample = 200,
                  n_items = 10, alpha_type = c("observed", "polychoric"))
  s <- .sum_flags(d, "sem")
  expect_false(is.na(s$es[1]))
  expect_true(is.na(s$es[2]))
  expect_match(s$flags[2], "ordinal (polychoric) alpha", fixed = TRUE)
})
