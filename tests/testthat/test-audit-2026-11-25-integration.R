# Integration of the fifth correction round of the broad audit of 59f8bb0 (the d findings of the verification of
# 2026-11-25, audit/2026-11-16-audit-large/fix5): what the main session wrote between the correctors' files. Every block
# fails on verif4/tree_fix4 (fix5/run_test_tree.R pre) and passes on the corrected tree.
skip_on_cran()

.i5_root <- function() getNamespaceInfo(asNamespace("metaConvert"), "path")
.i5_src <- function(...) {
  p <- file.path(.i5_root(), ...)
  if (!file.exists(p)) skip(paste("source file not available:", paste(..., sep = "/")))
  readLines(p, warn = FALSE, encoding = "UTF-8")
}

test_that("I-H1 (dF-02, dF-04): convert_df() records the rows the SD route computed on mixed dispersions, and their SDs", {
  d <- data.frame(study = c("endpoint mixed", "change mixed", "pre/post mixed", "all SD"), n_exp = 30, n_nexp = 30)
  d$mean_exp <- c(10, NA, 12, 10); d$mean_nexp <- c(8, NA, 9, 8)
  d$mean_sd_exp <- c(4, NA, 4, 4); d$mean_se_nexp <- c(4.2 / sqrt(30), NA, NA, NA)
  d$mean_sd_nexp <- c(NA, NA, 4.1, 4.2)
  d$mean_change_exp <- c(NA, -3, NA, NA); d$mean_change_nexp <- c(NA, -1, NA, NA)
  d$mean_change_sd_exp <- c(NA, 3, NA, NA)
  # a 95% CI of the mean change of the control group, read back as an SD of 3.1 on t(29)
  hw <- qt(.975, 29) * 3.1 / sqrt(30)
  d$mean_change_ci_lo_nexp <- c(NA, -1 - hw, NA, NA); d$mean_change_ci_up_nexp <- c(NA, -1 + hw, NA, NA)
  d$mean_pre_exp <- c(NA, NA, 15, NA); d$mean_pre_nexp <- c(NA, NA, 14, NA)
  d$mean_pre_se_exp <- c(NA, NA, 4.3 / sqrt(30), NA); d$mean_pre_sd_nexp <- c(NA, NA, 4.4, NA)
  d$r_pre_post_exp <- c(NA, NA, 0.6, NA); d$r_pre_post_nexp <- c(NA, NA, 0.6, NA)
  res <- suppressWarnings(convert_df(d, measure = "md", verbose = FALSE))
  md <- attr(res, "mixed_dispersion")
  expect_type(md, "list")
  # the sixth correction round added the group sizes passed to the SD route (`n`, interface I-I1, cF-02)
  expect_identical(names(md), c("rows", "sd", "computed_by", "n"))
  expect_identical(nrow(md$rows), 4L)
  expect_identical(nrow(md$n), 4L)
  # the endpoint row is in the frame of the SE route, the change row in that of the CI route, the pre/post row in the
  # SE routes of the two-group and of the single-group pre/post means; the complete row in none
  expect_identical(md$rows$means_se, c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(md$rows$means_ci, c(FALSE, FALSE, FALSE, FALSE))
  expect_identical(md$rows$mean_change_ci, c(FALSE, TRUE, FALSE, FALSE))
  expect_identical(md$rows$mean_change_se, c(FALSE, FALSE, FALSE, FALSE))
  expect_identical(md$rows$means_se_pre_post, c(FALSE, FALSE, TRUE, FALSE))
  expect_identical(md$rows$means_se_pre_post_single_group, c(FALSE, FALSE, TRUE, FALSE))
  # the SDs passed to the SD route: the SE times sqrt(n), the CI width over 2 qt(.975, n - 1) times sqrt(n)
  expect_equal(md$sd$mean_sd_exp, c(4, NA, 4, NA))
  expect_equal(md$sd$mean_sd_nexp, c(4.2, NA, 4.1, NA))
  expect_equal(md$sd$mean_pre_sd_exp, c(NA, NA, 4.3, NA))
  expect_equal(md$sd$mean_pre_sd_nexp, c(NA, NA, 4.4, NA))
  expect_equal(md$sd$mean_change_sd_exp, c(NA, 3, NA, NA))
  expect_equal(md$sd$mean_change_sd_nexp, c(NA, 3.1, NA, NA))
  expect_identical(unname(md$computed_by[c("means_se", "mean_change_ci", "means_se_pre_post",
                                           "means_se_pre_post_single_group")]),
                   c("means_sd", "mean_change_sd", "means_sd_pre_post", "means_sd_pre_post_single_group"))
  # what the record says is what the routes did: the endpoint row's md SE is the SD route's on those SDs
  s <- suppressWarnings(summary(res))
  expect_identical(as.character(s$info_used_crude[1]), "means_se")
  expect_equal(s$se_crude[1], sqrt(4^2 / 30 + 4.2^2 / 30), tolerance = 1e-8)
  # after discard the record has the rows of the data that are kept
  d2 <- d; d2$discard <- c(TRUE, FALSE, FALSE, FALSE)
  res2 <- suppressWarnings(convert_df(d2, measure = "md", verbose = FALSE))
  md2 <- attr(res2, "mixed_dispersion")
  expect_identical(nrow(md2$rows), 3L)
  expect_identical(md2$rows$mean_change_ci, c(TRUE, FALSE, FALSE))
})

test_that("dH-01: NEWS states no scope the code does not hold, in a few short lines per version", {
  news <- paste(.i5_src("NEWS.md"), collapse = " ")
  expect_false(grepl("Within one row, a binary method is not compared with a continuous one", news, fixed = TRUE))
  # re-pinned on 2026-12-03 (the maintainer: NEWS in the style of 2.0.0, at most seven lines of 10 to 15 words per
  # version): the sentences on the scope of the checks and on pool_arms() left NEWS
  L <- .i5_src("NEWS.md")
  heads <- grep("^# metaConvert", L)
  for (k in 1:2) {
    b <- L[seq(heads[k] + 1, heads[k + 1] - 1)]
    b <- b[grepl("^- ", b)]
    expect_lte(length(b), 7)
    n <- lengths(strsplit(sub("^- ", "", b), "[[:space:]]+"))
    expect_true(all(n >= 10 & n <= 15), info = paste(b[n < 10 | n > 15], collapse = " | "))
  }
})

test_that("dG-01: ?es_from_cohen_d says its column takes an endpoint d of two groups, and where a d of changes goes", {
  src <- paste(.i5_src("R", "es_from_stand_SMD.R"), collapse = "\n")
  # re-pinned by the batch of the d and the md of the changes (2026-12-01): a d of the changes has
  # its own column since then, cohen_d_change, with its type
  expect_true(grepl("#' The Cohen's d entered here compares the two groups at the end of the study. A Cohen's d\n#' of the changes from baseline goes in the column `cohen_d_change` of [convert_df()],\n#' with the type of its standard deviation (see [es_from_cohen_d_change()]).",
                    src, fixed = TRUE))
})

test_that("dH-04 on ?summary.metaConvert: the overlap row says that two means rebuilt from medians are not compared for an SMD or r", {
  src <- .i5_src("R", "functions_summary.R")
  row <- src[grepl("^#' \\| `overlap_min` \\|", src)]
  expect_length(row, 1L)
  # re-pinned in the sixth round (cA-01: the odds ratio too), then on 2026-12-02 (the help
  # pages in the maintainer's style): the rule left the overlap row for the subsection
  # "Estimates rebuilt from medians", read on the roxygen lines joined
  flat <- gsub("\\s+", " ", paste(sub("^#'\\s?", "", src), collapse = " "))
  med <- regmatches(flat, regexpr("#### Estimates rebuilt from medians.*?#### Direction", flat))
  expect_length(med, 1L)
  expect_true(grepl("Their intervals are not compared for a standardized mean difference, a correlation or an odds ratio, because these divide by two SDs rebuilt from different summaries",
                    med, fixed = TRUE))
  expect_true(grepl("For a mean difference they are compared only when the intervals do not overlap at all",
                    med, fixed = TRUE))
  # the condition pinned by the audit of 2026-11-15 (C4) is kept, in its subsection
  expect_true(grepl("Two intervals that do not overlap at all are reported without these two conditions", flat, fixed = TRUE))
})
