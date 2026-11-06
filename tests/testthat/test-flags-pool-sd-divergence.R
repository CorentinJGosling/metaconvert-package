## The two standardizations of a two-group pre/post SMD (metaDETECT bench, 2026-11-03, point
## 4). Under pool_sd = FALSE each arm is standardized by its own SD and the two are
## subtracted; under pool_sd = TRUE the difference in change is divided by one SD pooled
## across arms. An [INFO] gives both values when they differ in sign or by more than
## pool_sd_diff_max (0.2). King 2009 (Siafis 2022) and Song 2021 / Boyd 2014 (Li Dan 2025).

.pd_flags <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
  if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
}
.pd_rows <- data.frame(study_id = c("King2009", "Song2021", "Boyd2014", "Equal"),
                       n_exp = c(73, 23, 52, 40), n_nexp = c(76, 23, 54, 40),
                       mean_change_exp = c(3.2, -3.13, -0.378, -2),
                       mean_change_sd_exp = c(6.5, 2.03, 0.133, 3),
                       mean_change_nexp = c(2.9, -1, -0.262, -1),
                       mean_change_sd_nexp = c(5, 0.67, 0.117, 3))
.pd_fmt <- function(v) formatC(v, digits = 3, format = "fg", flag = "#")

test_that("the two values are the routes' own, and opposite signs are named", {
  fl <- .pd_flags(.pd_rows)
  a <- es_from_mean_change_sd(.pd_rows$mean_change_exp, .pd_rows$mean_change_sd_exp,
                              .pd_rows$mean_change_nexp, .pd_rows$mean_change_sd_nexp,
                              0.8, 0.8, .pd_rows$n_exp, .pd_rows$n_nexp, pool_sd = FALSE)
  b <- es_from_mean_change_sd(.pd_rows$mean_change_exp, .pd_rows$mean_change_sd_exp,
                              .pd_rows$mean_change_nexp, .pd_rows$mean_change_sd_nexp,
                              0.8, 0.8, .pd_rows$n_exp, .pd_rows$n_nexp, pool_sd = TRUE)
  msg <- grep("Standardizations", strsplit(fl[1], "; ", fixed = TRUE)[[1]], value = TRUE)
  expect_identical(msg, sprintf(paste0(
    "[INFO] Standardizations disagree in sign: g = %s with each arm standardized by its own SD ",
    "(pool_sd = FALSE, from mean_change_sd), %s with one SD pooled across arms (pool_sd = TRUE), ",
    "for a difference in mean change of 0.300 - the two coincide only when the arms' SDs are equal"),
    .pd_fmt(a$g[1]), .pd_fmt(b$g[1])))
  expect_equal(round(c(a$g[1], b$g[1]), 3), c(-0.055, 0.033))
  # Song: same sign, -0.03 against -0.88; Boyd: 0.21 apart; equal SDs: nothing
  expect_match(fl[2], "[INFO] Standardizations disagree: g = -0.0301 with each arm", fixed = TRUE)
  expect_match(fl[2], "-0.876 with one SD pooled across arms", fixed = TRUE)
  expect_match(fl[3], "[INFO] Standardizations disagree: g = -0.375", fixed = TRUE)
  expect_false(grepl("Standardizations", fl[4]))
  # an [INFO]: the summary's estimate is the per-arm one, unchanged
  s <- suppressWarnings(suppressMessages(summary(convert_df(.pd_rows, measure = "g", verbose = FALSE))))
  expect_equal(s$es_crude, a$g)
})

test_that("pre/post means are read with the row's own correlation and standardizer", {
  p <- data.frame(study_id = "pp", n_exp = 30, n_nexp = 30, mean_pre_exp = 10, mean_pre_sd_exp = 2,
                  mean_exp = 12, mean_sd_exp = 2.2, mean_pre_nexp = 10, mean_pre_sd_nexp = 8,
                  mean_nexp = 13, mean_sd_nexp = 8.5, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6)
  for (m in c("bonett", "morris_dav")) {
    fl <- .pd_flags(p, measure = "d", pre_post_to_smd = m)
    a <- es_from_means_sd_pre_post(10, 12, 2, 2.2, 10, 13, 8, 8.5, 30, 30, 0.6, 0.6,
                                   pre_post_to_smd = m, pool_sd = FALSE)
    b <- es_from_means_sd_pre_post(10, 12, 2, 2.2, 10, 13, 8, 8.5, 30, 30, 0.6, 0.6,
                                   pre_post_to_smd = m, pool_sd = TRUE)
    expect_match(fl, sprintf("d = %s with each arm standardized by its own SD (pool_sd = FALSE, from means_sd_pre_post), %s with one SD pooled",
                             .pd_fmt(a$d), .pd_fmt(b$d)), fixed = TRUE, info = m)
    expect_match(fl, "for a difference in change of -1.00", fixed = TRUE, info = m)
  }
  # the correlation of convert_df() where the row has none
  q <- p; q$r_pre_post_exp <- NA; q$r_pre_post_nexp <- NA
  fl <- .pd_flags(q, measure = "d", pre_post_to_smd = "morris_drm", r_pre_post = 0.3)
  a <- es_from_means_sd_pre_post(10, 12, 2, 2.2, 10, 13, 8, 8.5, 30, 30, 0.3, 0.3,
                                 pre_post_to_smd = "morris_drm", pool_sd = FALSE)
  expect_match(fl, sprintf("d = %s with each arm", .pd_fmt(a$d)), fixed = TRUE)
})

test_that("not under pool_sd = TRUE, nor for md, nor when switched off", {
  expect_false(any(grepl("Standardizations", .pd_flags(.pd_rows, pool_sd = TRUE))))
  expect_false(any(grepl("Standardizations", .pd_flags(.pd_rows, measure = "md"))))
  expect_false(any(grepl("Standardizations",
                         .pd_flags(.pd_rows, flag_options = list(pool_sd_diff_max = Inf)))))
  # at 0.5 only the sign reversal and Song's 0.85 are left
  fl <- .pd_flags(.pd_rows, flag_options = list(pool_sd_diff_max = 0.5))
  expect_equal(grepl("Standardizations", fl), c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(.default_flag_options()$pool_sd_diff_max, 0.2)
  expect_warning(suppressMessages(summary(convert_df(.pd_rows, measure = "g", verbose = FALSE),
                                          flags = TRUE, flag_options = list(pool_sd_diff_max = -1))),
                 "pool_sd_diff_max")
})
