# Integration of the sixth correction round of the broad audit of 59f8bb0 (the c findings of the verification of
# 2026-11-26, audit/2026-11-16-audit-large/fix6): what the main session wrote between the correctors' files. Every block
# fails on verif5/tree_fix5 (fix6/run_test_tree.R pre) and passes on the corrected tree.
skip_on_cran()

.i6_root <- function() getNamespaceInfo(asNamespace("metaConvert"), "path")
.i6_src <- function(...) {
  p <- file.path(.i6_root(), ...)
  if (!file.exists(p)) skip(paste("source file not available:", paste(..., sep = "/")))
  readLines(p, warn = FALSE, encoding = "UTF-8")
}

test_that("cA-07, cH-01: the NEWS sentence on the medians names the checks of direction and of precision", {
  news <- paste(.i6_src("NEWS.md"), collapse = " ")
  # the sentence of the fifth round was false for E5 (a 2x2 table against endpoint means, two median routes) and for E10
  # under md (their standard errors compared at the usual ratio)
  expect_false(grepl("compare two means rebuilt from medians only when their intervals do not overlap at all",
                     news, fixed = TRUE))
  expect_false(grepl("the checks between methods that estimate the same thing do not compare a binary method",
                     news, fixed = TRUE))
  # (seventh round, bH-02: "dispersion" left the sentence, because the dispersion of a row of one plan whose two ends
  # are continuous still reads a 2x2 table between them)
  expect_true(grepl("the checks of range and overlap between methods that estimate the same thing",
                    news, fixed = TRUE))
  expect_true(grepl("Two means rebuilt from the medians of one row are never said to differ in direction",
                    news, fixed = TRUE))
  expect_true(grepl("under a mean difference their standard errors are compared only when they differ more than threefold",
                    news, fixed = TRUE))
  # cD-02 (the maintainer's answer of 2026-11-27): the change that is not the difference of the means is named
  expect_true(grepl("a mean change that is not the difference of its pre/post means is flagged", news, fixed = TRUE))
})
