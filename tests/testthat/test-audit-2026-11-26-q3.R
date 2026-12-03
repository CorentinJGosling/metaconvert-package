# Sixth correction round of the broad audit of 59f8bb0 (the c findings of the verification of 2026-11-26,
# audit/2026-11-16-audit-large/verif5/RAPPORT.md), corrector Q3: rows whose means report different kinds of
# dispersion (cF-02) and the group sizes they are read with (interface I-I1). Every block fails on
# verif5/tree_fix5 (fix6/run_test_tree.R pre) and passes on the corrected tree. The expected values are
# computed by hand or read on the same row entered with the one kind of dispersion of its method.
skip_on_cran()

.q3_run <- function(d, measure, ...) {
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)))
  s <- suppressWarnings(suppressMessages(summary(res)))
  list(res = res, s = s)
}
.q3_frame <- function(res, label) {
  w <- which(vapply(res, function(f) as.character(f$info_used[1]), "") == label)
  res[[w[1]]]
}

test_that("cF-02: endpoint means with an SD in one group and an SE in the other, the second group given by n_sample", {
  d <- data.frame(study_id = c("SD+SE", "SE+SE", "SD+SE n_nexp"), n_exp = 30, n_nexp = c(NA, NA, 30),
                  n_sample = c(60, 60, NA), mean_exp = 50, mean_nexp = 40,
                  mean_sd_exp = c(10, NA, 10), mean_se_exp = c(NA, 10 / sqrt(30), NA), mean_se_nexp = 1.8)
  # by hand: n_nexp = 60 - 30 = 30, md 10, Welch SE sqrt(10^2/30 + 1.8^2)
  se_hand <- sqrt(10^2 / 30 + 1.8^2)
  o <- .q3_run(d, "md")
  expect_equal(o$s$es_crude, c(10, 10, 10))
  expect_equal(o$s$se_crude, rep(se_hand, 3), tolerance = 1e-8)
  expect_identical(as.character(o$s$info_used_crude), rep("means_se", 3))
  # under d: the SD of the second group is 1.8 sqrt(30), the pooled SD on 58 df, Cohen's d and its SE
  sp <- sqrt((29 * 10^2 + 29 * (1.8^2 * 30)) / 58)
  d_hand <- 10 / sp
  o_d <- .q3_run(d, "d")
  expect_equal(o_d$s$es_crude, rep(d_hand, 3), tolerance = 1e-8)
  expect_equal(o_d$s$se_crude, rep(sqrt(1 / 30 + 1 / 30 + d_hand^2 / 120), 3), tolerance = 1e-8)
  # the reading of the row (a direct call): the completed size, and the SD it gives
  m <- metaConvert:::.mixed_dispersion(d, stems = c(end = "mean"), arms = c("exp", "nexp"))
  expect_identical(m$kind, c(2L, NA, 2L))
  expect_identical(names(m$n), c("exp", "nexp"))
  expect_equal(m$n$exp, c(30, NA, 30))
  expect_equal(m$n$nexp, c(30, NA, 30))
  expect_equal(m$sd$end_nexp, c(1.8 * sqrt(30), NA, 1.8 * sqrt(30)))
})

test_that("cF-02: mean changes and two-group pre/post means, the second group given by n_sample", {
  # mean changes: md 8, SE sqrt(6^2/30 + 1.2^2) by hand; the d of the row entered with two SEs
  ch <- data.frame(study_id = c("SD+SE", "SE+SE", "SD+SE n_nexp"), n_exp = 30, n_nexp = c(NA, NA, 30),
                   n_sample = c(60, 60, NA), mean_change_exp = 10, mean_change_nexp = 2,
                   mean_change_sd_exp = c(6, NA, 6), mean_change_se_exp = c(NA, 6 / sqrt(30), NA),
                   mean_change_se_nexp = 1.2)
  o <- .q3_run(ch, "md")
  expect_equal(o$s$es_crude, c(8, 8, 8))
  expect_equal(o$s$se_crude, rep(sqrt(6^2 / 30 + 1.2^2), 3), tolerance = 1e-8)
  expect_identical(as.character(o$s$info_used_crude), rep("mean_change_se", 3))
  o_d <- .q3_run(ch, "d")
  expect_true(is.finite(o_d$s$es_crude[2]))
  expect_equal(o_d$s$es_crude[c(1, 3)], rep(o_d$s$es_crude[2], 2), tolerance = 1e-10)
  expect_equal(o_d$s$se_crude[c(1, 3)], rep(o_d$s$se_crude[2], 2), tolerance = 1e-10)
  # pre/post means: an SD at both time points of the exposed group, SEs in the other group
  pp <- data.frame(study_id = c("SD+SE", "SE+SE"), n_exp = 30, n_sample = 60, mean_pre_exp = 50, mean_exp = 44,
                   mean_pre_nexp = 50, mean_nexp = 49, mean_pre_sd_exp = c(10, NA),
                   mean_pre_se_exp = c(NA, 10 / sqrt(30)), mean_sd_exp = c(11, NA), mean_se_exp = c(NA, 11 / sqrt(30)),
                   mean_pre_se_nexp = 10 / sqrt(30), mean_se_nexp = 10.5 / sqrt(30))
  o <- .q3_run(pp, "md")
  # the endpoint means come first under md: md -5, SE sqrt(11^2/30 + 10.5^2/30) by hand
  expect_equal(o$s$es_crude, c(-5, -5))
  expect_equal(o$s$se_crude, rep(sqrt(11^2 / 30 + 10.5^2 / 30), 2), tolerance = 1e-8)
  expect_identical(as.character(o$s$info_used_crude), c("means_se", "means_se"))
  # the pre/post method of the row gives what the row entered with two SEs gives
  fa <- .q3_frame(o$res, "means_se_pre_post")
  expect_true(all(is.finite(unlist(fa[2, c("md", "md_se", "d", "d_se")]))))
  for (cc in c("md", "md_se", "md_ci_lo", "md_ci_up", "d", "d_se", "g", "g_se")) {
    expect_equal(fa[[cc]][1], fa[[cc]][2], tolerance = 1e-10, info = cc)
  }
  o_d <- .q3_run(pp, "d")
  expect_equal(o_d$s$es_crude, rep(-5 / sqrt((11^2 + 10.5^2) / 2), 2), tolerance = 1e-8)
})

test_that("cF-02: the exposed group given by n_sample, whichever group carries the SE", {
  d <- data.frame(study_id = c("SE exp", "SD exp", "SE+SE"), n_nexp = 30, n_sample = 60, mean_exp = 50,
                  mean_nexp = 40, mean_se_exp = c(1.8, NA, 10 / sqrt(30)), mean_sd_exp = c(NA, 10, NA),
                  mean_sd_nexp = c(10, NA, NA), mean_se_nexp = c(NA, 1.8, 1.8))
  o <- .q3_run(d, "md")
  expect_equal(o$s$es_crude, c(10, 10, 10))
  expect_equal(o$s$se_crude, rep(sqrt(1.8^2 + 10^2 / 30), 3), tolerance = 1e-8)
  expect_identical(as.character(o$s$info_used_crude), rep("means_se", 3))
  rec <- attr(o$res, "mixed_dispersion")
  expect_equal(rec$n$n_exp, c(30, 30, NA))
  expect_equal(rec$n$n_nexp, c(30, 30, NA))
})

test_that("cF-02: a row read under the CI route keeps its sizes as entered, as the row entered with two CIs", {
  q <- qt(.975, 29)
  # an SD in the exposed group, a CI in the other, n_nexp blank: the CI cell has no size, the row is not read
  # an SD in the other group, a CI in the exposed group, n_nexp blank: the row is read under the CI route, which
  # takes no n_sample, so the SD route gets no second size, as the CI route on two CIs gets none
  d <- data.frame(study_id = c("SD+CI", "CI+CI", "CI+SD", "CI+SD sizes", "CI+CI sizes"), n_exp = 30,
                  n_nexp = c(NA, NA, NA, 30, 30), n_sample = c(60, 60, 60, NA, NA), mean_exp = 50, mean_nexp = 40)
  d$mean_sd_exp <- c(10, NA, NA, NA, NA)
  d$mean_ci_lo_exp <- c(NA, 50 - q * 10 / sqrt(30), 50 - q * 1.8, 50 - q * 1.8, 50 - q * 1.8)
  d$mean_ci_up_exp <- c(NA, 50 + q * 10 / sqrt(30), 50 + q * 1.8, 50 + q * 1.8, 50 + q * 1.8)
  d$mean_ci_lo_nexp <- c(40 - q * 1.8, 40 - q * 1.8, NA, NA, 40 - q * 10 / sqrt(30))
  d$mean_ci_up_nexp <- c(40 + q * 1.8, 40 + q * 1.8, NA, NA, 40 + q * 10 / sqrt(30))
  d$mean_sd_nexp <- c(NA, NA, 10, 10, NA)
  o <- .q3_run(d, "md")
  expect_true(all(is.na(o$s$es_crude[1:3])))
  # with both sizes the mixed row gives the row entered with two CIs: SDs 1.8 sqrt(30) and 10
  se_hand <- sqrt(1.8^2 + 10^2 / 30)
  expect_equal(o$s$se_crude[4:5], rep(se_hand, 2), tolerance = 1e-8)
  expect_identical(as.character(o$s$info_used_crude[4:5]), c("means_ci", "means_ci"))
  rec <- attr(o$res, "mixed_dispersion")
  expect_identical(rec$rows$means_ci, c(FALSE, FALSE, TRUE, TRUE, FALSE))
  expect_equal(rec$n$n_exp, c(NA, NA, 30, 30, NA))
  expect_equal(rec$n$n_nexp, c(NA, NA, NA, 30, NA))
  m <- metaConvert:::.mixed_dispersion(d, stems = c(end = "mean"), arms = c("exp", "nexp"))
  expect_identical(m$kind, c(NA, NA, 3L, 3L, NA))
  expect_equal(m$n$nexp, c(NA, NA, NA, 30, NA))
})

test_that("cF-02: n_sample that leaves fewer than two participants completes no group (fC-01)", {
  d <- data.frame(study_id = c("SD+SE", "SE+SE"), n_exp = 30, n_sample = 31, mean_exp = 50, mean_nexp = 40,
                  mean_sd_exp = c(10, NA), mean_se_exp = c(NA, 10 / sqrt(30)), mean_se_nexp = 1.8)
  m <- metaConvert:::.mixed_dispersion(d, stems = c(end = "mean"), arms = c("exp", "nexp"), all_rows = TRUE)
  expect_identical(m$n$nexp, c(NA_real_, NA_real_))
  expect_identical(m$mixed, c(FALSE, FALSE))
  # one more participant completes the group, as on the SE route
  d2 <- d; d2$n_sample <- 32
  m2 <- metaConvert:::.mixed_dispersion(d2, stems = c(end = "mean"), arms = c("exp", "nexp"))
  expect_equal(m2$n$nexp, c(2, NA))
  # under d neither entry gives an estimate (no second size, no SD of the second group)
  o_d <- .q3_run(d, "d")
  expect_true(all(is.na(o_d$s$es_crude)))
  expect_identical(attr(o_d$res, "mixed_dispersion")$n$n_nexp, c(NA_real_, NA_real_))
})

test_that("cF-02: a group size of 0 is read as missing, as the SE route reads it, then completed from n_sample", {
  d <- data.frame(study_id = c("SD+SE", "SE+SE"), n_exp = 30, n_nexp = 0, n_sample = 60, mean_exp = 50,
                  mean_nexp = 40, mean_sd_exp = c(10, NA), mean_se_exp = c(NA, 10 / sqrt(30)), mean_se_nexp = 1.8)
  se_hand <- sqrt(10^2 / 30 + 1.8^2)
  for (ci in c(FALSE, TRUE)) {
    o <- .q3_run(d, "md", correct_inputs = ci)
    expect_equal(o$s$es_crude, c(10, 10), info = paste("correct_inputs", ci))
    expect_equal(o$s$se_crude, rep(se_hand, 2), tolerance = 1e-8, info = paste("correct_inputs", ci))
  }
  m <- metaConvert:::.mixed_dispersion(d, stems = c(end = "mean"), arms = c("exp", "nexp"))
  expect_equal(m$n$nexp, c(30, NA))
})

test_that("I-I1 (cF-02): the record of convert_df() carries the sizes passed to the SD route, and the reading names them", {
  d <- data.frame(study_id = c("ep", "chg", "sg", "none", "two"), n_exp = c(30, 30, 25, 30, 30),
                  n_sample = c(60, 60, NA, 60, 60), mean_exp = c(50, NA, 44, 50, 50),
                  mean_nexp = c(40, NA, NA, 40, 40))
  d$mean_sd_exp <- c(10, NA, 11, 10, 10); d$mean_se_nexp <- c(1.8, NA, NA, NA, 1.8)
  d$mean_sd_nexp <- c(NA, NA, NA, 10, NA)
  d$mean_change_exp <- c(NA, 10, NA, NA, 10); d$mean_change_nexp <- c(NA, 2, NA, NA, 2)
  d$mean_change_sd_exp <- c(NA, 6, NA, NA, 6); d$mean_change_se_nexp <- c(NA, 1.2, NA, NA, 1.2)
  d$mean_pre_exp <- c(NA, NA, 50, NA, NA); d$mean_pre_se_exp <- c(NA, NA, 2, NA, NA)
  o <- .q3_run(d, "md")
  rec <- attr(o$res, "mixed_dispersion")
  expect_identical(names(rec), c("rows", "sd", "computed_by", "n"))
  expect_true(is.data.frame(rec$n))
  expect_identical(names(rec$n), c("n_exp", "n_nexp"))
  expect_identical(nrow(rec$n), 5L)
  # spliced rows: the completed second group; the single-group row its own size; the complete row none;
  # the last row is spliced by the endpoint means and by the mean changes, which pass the same sizes
  expect_equal(rec$n$n_exp, c(30, 30, 25, NA, 30))
  expect_equal(rec$n$n_nexp, c(30, 30, NA, NA, 30))
  expect_identical(rec$rows$means_se, c(TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(rec$rows$mean_change_se, c(FALSE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(rec$rows$means_se_pre_post_single_group, c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(o$s$se_crude[c(1, 2, 5)], c(sqrt(10^2 / 30 + 1.8^2), sqrt(6^2 / 30 + 1.2^2), sqrt(10^2 / 30 + 1.8^2)),
               tolerance = 1e-8)
  # the reading: the sizes named by group, passed on by the pre/post reading; the single group is never completed
  pp <- metaConvert:::.pre_post_mixed_dispersion(d, arms = "exp")
  expect_identical(names(pp$n), "exp")
  expect_equal(pp$n$exp, c(NA, NA, 25, NA, NA))
  # every row whose cells all have a dispersion (all_rows): a row of SEs only is read with the sizes of the SE route
  x <- data.frame(n_exp = 30, n_sample = 60, mean_exp = 50, mean_nexp = 40, mean_se_exp = 10 / sqrt(30),
                  mean_se_nexp = 1.8)
  a <- metaConvert:::.mixed_dispersion(x, stems = c(end = "mean"), arms = c("exp", "nexp"), all_rows = TRUE)
  expect_equal(a$n$nexp, 30)
  expect_equal(a$sd$end_nexp, 1.8 * sqrt(30))
  # the completing kind is the SE one, because the two-group SE methods take n_sample and the CI, SD and
  # single-group methods do not: a method that gains n_sample must be read here too
  expect_identical(formals(metaConvert:::.mixed_dispersion)$fill_kinds, 2L)
  takes_n <- function(f) "n_sample" %in% names(formals(getExportedValue("metaConvert", f)))
  expect_true(all(vapply(c("es_from_means_se", "es_from_means_se_pre_post", "es_from_mean_change_se"),
                         takes_n, logical(1))))
  expect_false(any(vapply(c("es_from_means_ci", "es_from_means_ci_pre_post", "es_from_mean_change_ci",
                            "es_from_means_sd", "es_from_means_sd_pre_post", "es_from_mean_change_sd",
                            "es_from_means_se_pre_post_single_group", "es_from_means_ci_pre_post_single_group"),
                          takes_n, logical(1))))
})

test_that("cF-02: the page of convert_df() says which sizes a row of mixed dispersions is read with", {
  f <- file.path(getNamespaceInfo(asNamespace("metaConvert"), "path"), "R", "main_convert_df.R")
  skip_if_not(file.exists(f), "no R sources in an installed package")
  src <- paste(readLines(f, warn = FALSE), collapse = "\n")
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style)
  expect_true(grepl(paste0("#' The group sizes are those this method uses. For two groups, a method from SEs takes a\n",
                           "#' missing group size from `n_sample` minus the other group (when at least two\n",
                           "#' participants are left), and a method from CIs needs both sizes."), src, fixed = TRUE))
})
