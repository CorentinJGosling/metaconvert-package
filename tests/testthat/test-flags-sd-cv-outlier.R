## An SD far below the others in a d or g pool (metaDETECT bench, 2026-11-03, point 3). The
## pool mixes instruments, so the raw SD alone says little; the SD and its ratio to the mean
## (the endpoint means) must both be sd_cv_outlier_ratio (3) times below the pool medians,
## four rows at least. Rows whose `instrument` names the same instrument, three at least,
## compare their raw SDs instead, as an md pool does (sd_outlier_ratio, 5). The rows are
## shaped on the bench's cases (Limbu 2022 Wasserman 2006, SD 0.2437 in both arms).

.sc_flags <- function(d, measure = "g", ...) {
  s <- suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE), flags = TRUE, ...)))
  if ("flags_crude" %in% names(s)) s$flags_crude else s$flags
}
.sc_pool <- data.frame(study_id = paste0("s", 1:6), n_exp = 40, n_nexp = 40,
                       mean_exp = c(59.96, 20, 3.1, 45, 12, 30),
                       mean_sd_exp = c(0.2437, 8, 1.2, 15, 4, 10),
                       mean_nexp = c(58.94, 24, 3.6, 50, 14, 33),
                       mean_sd_nexp = c(0.2437, 9, 1.1, 16, 4.5, 11))

test_that("an SD far below the pool both as it is and relative to its mean is unusual", {
  fl <- .sc_flags(.sc_pool)
  psd <- sqrt((.sc_pool$mean_sd_exp^2 + .sc_pool$mean_sd_nexp^2) / 2)
  cv <- psd / ((abs(.sc_pool$mean_exp) + abs(.sc_pool$mean_nexp)) / 2)
  msg <- grep("SD outlier", strsplit(fl[1], "; ", fixed = TRUE)[[1]], value = TRUE)
  expect_identical(msg, paste0(
    "[UNUSUAL] SD outlier: spread = ", round(psd[1], 3), " is ", round(median(psd) / psd[1], 1),
    "x below the pool median (", round(median(psd), 3), "), and its ratio to the mean (",
    signif(cv[1], 2), ") ", round(median(cv) / cv[1], 1), "x below the pool's (",
    signif(median(cv), 2), ") - an SD this small for its own mean can mean a standard error ",
    "was entered as a standard deviation (from means_sd)"))
  expect_false(any(grepl("SD outlier", fl[-1])))
  # the same for d; the option and the ratio govern it
  expect_match(.sc_flags(.sc_pool, "d")[1], "[UNUSUAL] SD outlier: spread", fixed = TRUE)
  expect_false(grepl("SD outlier", .sc_flags(.sc_pool, flag_options = list(sd_cv_outlier = FALSE))[1]))
  expect_false(grepl("SD outlier", .sc_flags(.sc_pool, flag_options = list(sd_cv_outlier_ratio = 100))[1]))
})

test_that("a small raw SD of another instrument, or a small CV far from 0, is not enough", {
  # s3: an instrument on a 1-5 range, raw SD 1.15 far below the pool, CV ordinary
  fl <- .sc_flags(.sc_pool[-1, ])
  expect_false(any(grepl("SD outlier", fl)))
  # a score sitting far from 0 (Olsson 2017, 78.7 (4.25)): CV small, raw SD ordinary
  hi <- .sc_pool[-1, ]
  hi$mean_exp[3] <- 520; hi$mean_nexp[3] <- 524   # s4: raw SD 15.5, CV 0.03
  expect_false(any(grepl("SD outlier", .sc_flags(hi))))
  # fewer than four rows with endpoint means: not read
  expect_false(any(grepl("SD outlier", .sc_flags(.sc_pool[1:3, ]))))
  # nor under a measure other than d and g, nor in the adjusted scope
  expect_false(any(grepl("SD outlier: spread = 0.244 is", .sc_flags(.sc_pool, "r"), fixed = TRUE)))
})

test_that("rows naming one instrument compare their raw SDs with each other", {
  d <- .sc_pool
  d$instrument <- c("ABC irritability", "abc  Irritability", "Y", "ABC irritability", "Y", "Y")
  fl <- .sc_flags(d)
  psd <- sqrt((d$mean_sd_exp^2 + d$mean_sd_nexp^2) / 2)
  # the median of the other rows of the instrument
  med <- median(psd[c(2, 4)])
  expect_match(fl[1], paste0(
    "[UNUSUAL] SD outlier among the rows of instrument 'ABC irritability': spread = ",
    round(psd[1], 3), " is ", round(med / psd[1], 1), "x below their median (", round(med, 3),
    ") - an SD this small for the scale can mean a standard error was entered as a standard ",
    "deviation (from means_sd)"), fixed = TRUE)
  # read by the instrument rule only, not by the pool rule as well
  expect_equal(lengths(regmatches(fl[1], gregexpr("SD outlier", fl[1]))), 1)
  # within one instrument a raw SD 4 times below is enough, whatever its CV
  e <- data.frame(study_id = paste0("t", 1:3), n_exp = 40, n_nexp = 40, instrument = "CGI-I",
                  mean_exp = c(2.5, 3.1, 2.8), mean_sd_exp = c(0.2, 1.2, 1.1),
                  mean_nexp = c(3.3, 3.6, 3.4), mean_sd_nexp = c(0.2, 1.3, 1.0))
  expect_match(.sc_flags(e)[1], "among the rows of instrument 'CGI-I'", fixed = TRUE)
  # two rows of an instrument are too few: the pool rule applies to them
  d2 <- .sc_pool; d2$instrument <- c("A", "A", NA, NA, NA, NA)
  expect_match(.sc_flags(d2)[1], "[UNUSUAL] SD outlier: spread", fixed = TRUE)
})

test_that("the defaults and the opt-in raw rule do not repeat a message", {
  expect_true(.default_flag_options()$sd_cv_outlier)
  expect_equal(.default_flag_options()$sd_cv_outlier_ratio, 3)
  fl <- .sc_flags(.sc_pool, flag_options = list(sd_outlier_smd = TRUE))
  expect_equal(lengths(regmatches(fl[1], gregexpr("SD outlier", fl[1]))), 1)
  expect_warning(suppressMessages(summary(convert_df(.sc_pool, measure = "g", verbose = FALSE),
                                          flags = TRUE, flag_options = list(sd_cv_outlier_ratio = 0))),
                 "sd_cv_outlier_ratio")
})
