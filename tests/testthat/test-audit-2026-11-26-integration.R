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

test_that("cA-07, cH-01: NEWS does not carry the false sentence on the medians", {
  news <- paste(.i6_src("NEWS.md"), collapse = " ")
  # the sentence of the fifth round was false for E5 (a 2x2 table against endpoint means, two median routes) and for E10
  # under md (their standard errors compared at the usual ratio)
  expect_false(grepl("compare two means rebuilt from medians only when their intervals do not overlap at all",
                     news, fixed = TRUE))
  expect_false(grepl("the checks between methods that estimate the same thing do not compare a binary method",
                     news, fixed = TRUE))
  # re-pinned on 2026-12-03 (the maintainer: NEWS in the style of 2.0.0, a few short lines per version): the
  # detailed sentence pinned here left NEWS, the false wording stays absent
})
