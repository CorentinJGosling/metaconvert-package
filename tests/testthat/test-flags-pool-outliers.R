## The outliers of a pool (D1, D2, D2b). The SE of a row computed from its 2x2 table follows from
## its counts, so a rare event is not an outlier; a wide SE of a mean difference can be another
## unit; a tight one stays an alert. Invented numbers.

.po_fl <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...))))
  s$flags_crude
}

.po_tab <- data.frame(study_id = letters[1:9], n_cases_exp = c(100, 110, 95, 105, 102, 98, 104, 99, 1), n_exp = c(rep(200, 8), 6),
                      n_cases_nexp = c(101, 108, 97, 103, 104, 97, 102, 101, 3), n_nexp = c(rep(200, 8), 7))

test_that("a small table is neither an SE outlier nor an ES outlier", {
  f <- .po_fl(.po_tab, "or")
  expect_false(any(grepl("outlier", f)))
  # the same effect and SE, entered as an odds ratio, are read as before
  s <- suppressWarnings(suppressMessages(summary(convert_df(.po_tab, measure = "logor", verbose = FALSE))))
  u <- data.frame(study_id = .po_tab$study_id, n_exp = .po_tab$n_exp, n_nexp = .po_tab$n_nexp,
                  user_es_original_measure_crude = "logor", user_es_crude = s$es_crude, user_se_crude = s$se_crude)
  expect_match(.po_fl(u, "logor")[9], "ES outlier", fixed = TRUE)
})

test_that("a table beyond three of its own SEs is still an ES outlier", {
  d <- .po_tab; d[9, -1] <- c(1, 60, 40, 60)
  expect_match(.po_fl(d, "or")[9], "[UNUSUAL] ES outlier", fixed = TRUE)
})

test_that("a wide SE is a note for a mean difference, a tight one an alert", {
  mk <- function(se9, m) data.frame(study_id = letters[1:9], n_exp = 60, n_nexp = 60, user_es_original_measure_crude = m,
                                    user_es_crude = c(.6, .62, .55, .7, .65, .58, .61, .57, .6),
                                    user_se_crude = c(.18, .19, .17, .185, .18, .175, .182, .186, se9))
  expect_match(.po_fl(mk(.9, "md"), "md")[9], "[INFO] SE outlier, IQR method: SE = 0.9", fixed = TRUE)
  expect_match(.po_fl(mk(.03, "md"), "md")[9], "[UNUSUAL] SE outlier, IQR method: SE = 0.03", fixed = TRUE)
  expect_match(.po_fl(mk(.9, "g"), "g")[9], "[UNUSUAL] SE outlier, IQR method: SE = 0.9", fixed = TRUE)
})
