## Lot 3 (2026-09-28), documentation and messages (items B1, B2, B4, B5, B7).
##   B1  "diverges at k = 3" is gone from ?es_from_omega (false: study 11d, 0.12309 at k = 3,
##       n = 200, the largest value of the k sweep).
##   B2  V46 no longer calls the omega closed form "an approximation (it assumes
##       tau-equivalence)": study 11b refutes that reason; 11a supports "no worse calibrated
##       than for alpha at k >= 8".
##   B4  one code per Tier-2 check: the proportion check that was a second "C9" is C13.
##   B5  V31 quotes the SHIPPED aggregate 10a (and the rater share 0.2 cell), not a run that
##       is not in the aggregates.
##   B6  ?compute_sem names the agreement ICC its coverage figures were measured at (0.85,
##       audit script 63).
##   B7  V37 and V42 count rows, and say so.
##   B8  the @noRd roxygen of Category H describes the per-row, conditional advice.

.q <- function(expr) suppressMessages(suppressWarnings(expr))
.src_root <- function() {
  for (p in c("../..", "..", ".")) {
    if (file.exists(file.path(p, "DESCRIPTION")) && dir.exists(file.path(p, "R"))) {
      return(normalizePath(p, winslash = "/"))
    }
  }
  NA_character_
}

test_that("B1: the closed form of omega does not 'diverge at k = 3'", {
  # the arithmetic itself: finite, and the largest value of the k sweep at n = 200
  se <- function(k) sqrt(2 * k / ((k - 1) * (200 - 2)))
  expect_equal(se(3), 0.12309149, tolerance = 1e-8)
  expect_true(all(diff(se(3:20)) < 0))
  root <- .src_root()
  skip_if(is.na(root), "package sources not available")
  for (f in c(file.path(root, "R", "es_from_OMEGA.R"), file.path(root, "man", "es_from_omega.Rd"))) {
    skip_if_not(file.exists(f))
    expect_false(any(grepl("diverges at", readLines(f, warn = FALSE), fixed = TRUE)), label = f)
  }
})

test_that("B2: V46 names the published practice, not tau-equivalence", {
  d <- data.frame(study_id = "a", omega = 0.85, n_sample = 200, n_items = 10)
  f <- as.data.frame(.q(summary(.q(convert_df(d, measure = "omega", verbose = FALSE,
                                              split_adjusted = FALSE)), flags = TRUE)))$flags
  # Re-pinned on 2026-11-02: the maintainer ruled that user-visible text quotes no
  # simulation figures (a separate paper will), so the message keeps its reason in
  # words and the figures are recorded in CLAUDE.md only.
  expect_match(f, "as the published omega reliability generalisations do", fixed = TRUE)
  expect_false(grepl("from 8 items on", f, fixed = TRUE))
  expect_false(grepl("tau-equivalence", f, fixed = TRUE))
})

test_that("B4: every Tier-2 C code is used once", {
  root <- .src_root()
  skip_if(is.na(root), "package sources not available")
  src <- readLines(file.path(root, "R", "internal_flags.R"), warn = FALSE)
  codes <- regmatches(src, regexpr("^\\s*# C[0-9]+:", src))
  codes <- gsub("[# :]", "", codes)
  expect_false(any(duplicated(codes)), label = paste(codes[duplicated(codes)], collapse = ", "))
  expect_true(any(grepl("# C13: Extreme transformed proportion", src, fixed = TRUE)))
})

test_that("B5: V31 keeps its opening and quotes no simulation figures", {
  f <- as.data.frame(.q(summary(.q(convert_df(data.frame(icc = 0.8, n_sample = 50, n_measurements = 2),
                                              measure = "icc", verbose = FALSE)),
                                flags = TRUE)))$flags_crude
  expect_match(f, "[INFO] ICC agreement-type SE", fixed = TRUE)          # pinned opening
  # Re-pinned on 2026-11-02: the maintainer ruled that user-visible text quotes no
  # simulation figures (a separate paper will), so the message keeps its reason in
  # words and the figures are recorded in CLAUDE.md only.
  expect_match(f, "increasingly so at larger n", fixed = TRUE)
  expect_false(grepl("0.825", f, fixed = TRUE))
  expect_false(grepl("coverage", f, fixed = TRUE))
  expect_false(grepl("0.32 at n = 200", f, fixed = TRUE))
})

test_that("B6: ?compute_sem gives no simulation figures and names no audit script", {
  root <- .src_root()
  skip_if(is.na(root), "package sources not available")
  # the help text only (the #' lines): re-pinned on 2026-09-29, when the maintainer ruled
  # that public text names no audit script, and again on 2026-11-02, when he ruled that
  # the help pages give no figures from simulations (a separate paper will): the
  # coverage figures measured at an agreement ICC of 0.85 left ?compute_sem, whose
  # caveat on agreement ICCs is now qualitative
  lines <- readLines(file.path(root, "R", "psychometric_utils.R"), warn = FALSE)
  src <- paste(lines[grepl("^\\s*#'", lines)], collapse = " ")
  src <- gsub("#'", " ", src, fixed = TRUE)
  src <- gsub("[[:space:]]+", " ", src)
  expect_false(grepl("an agreement ICC of 0.85", src, fixed = TRUE))
  expect_match(src, "best read as a lower bound on the uncertainty", fixed = TRUE)
  expect_false(grepl("script 63", src, fixed = TRUE))
  # the old unsourced figures are gone
  expect_false(grepl("0.61 times the empirical sampling SD", src, fixed = TRUE))
})

test_that("B8: the roxygen of Category H describes the per-row, conditional advice", {
  root <- .src_root()
  skip_if(is.na(root), "package sources not available")
  src <- readLines(file.path(root, "R", "internal_flags.R"), warn = FALSE)
  at <- grep("^\\.flag_cross_row_duplicates <- function", src)
  expect_length(at, 1L)
  doc <- paste(src[max(1, at - 40):(at - 1)], collapse = " ")
  expect_match(doc, "per ROW and in the conditional", fixed = TRUE)
  expect_match(doc, "cohort identifier", fixed = TRUE)
})

test_that("B7: V37 and V42 count rows", {
  a <- data.frame(study_id = paste0("s", 1:4), cronbach_alpha = c(.85, .86, .84, .83),
                  n_sample = 200, n_items = c(10, 10, 10, 3))
  fa <- as.data.frame(.q(summary(.q(convert_df(a, measure = "alpha", verbose = FALSE,
                                               split_adjusted = FALSE)), flags = TRUE)))$flags
  expect_match(fa[4], "where 3 of 4 rows report 10", fixed = TRUE)
  expect_false(any(grepl("studies report", fa, fixed = TRUE)))
})
