# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## Lot 2 of 2.0.3: false alarms on correct rows of one group (the code audit of 2026-12-06, uE-01, uE-06, uE-03), the
## rules chosen by the maintainer on 2026-12-08 after their measure (E = b, F = c, G = b, then H = e).
##   E11 (uE-01): a within-group effect entered by the user is read against the band a sample of its size gives around
##       r_row_range (E12's band), not against r_implied_range alone: a review that takes the study's own d_z reads the
##       correlation of the sample, which leaves [0, 0.95] when the true correlation is near 0 or 0.95. The d_z and the
##       interval of a mean change are read in the band, d_rm still in r_implied_range (H = e).
##   V26 (uE-06): a within-subject interval that matches the SE of two independent groups is read on the pool: an
##       [UNUSUAL] where three rows at least and three quarters of the rows V26 reads match, or every row of a pool of
##       fewer than three, an [INFO] elsewhere. A correct paired interval at a low sample correlation is the same
##       number, which the message now says.
##   V30 (uE-03): a tie of one arm's SD whose mean does not repeat is a note where chance explains it, more than 0.5% of
##       correct rows of that arm at a pre-post correlation of 0.95.

.l2_flags <- function(d, measure, ...) {
  s <- suppressWarnings(suppressMessages(summary(convert_df(d, measure = measure, verbose = FALSE, ...),
                                                 flags = TRUE)))
  lapply(strsplit(s$flags_crude, "; ", fixed = TRUE), function(f) f[!grepl("Default r_pre_post", f)])
}
.l2_iv <- function(d, measure, ...) {
  res <- suppressWarnings(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)))
  lapply(attr(res, "input_validation"), function(m) strsplit(m, "; ", fixed = TRUE)[[1]])
}
.l2_dw <- function(n, u, se, sd_post = 2) {
  data.frame(study_id = "A", n_exp = n, mean_pre_exp = 10, mean_pre_sd_exp = 2, mean_exp = 11, mean_sd_exp = sd_post,
             user_es_crude = u, user_se_crude = se, user_es_original_measure_crude = "dw", stringsAsFactors = FALSE)
}

test_that("E11 (uE-01): a d_z at a sample correlation outside [0, 0.95] but inside E12's band is reproduced", {
  # n = 20, SDs 2 and 2: the study's own d_z at a sample correlation of -0.22 (0.32). Read against [0, 0.95] it was
  # not attainable; a sample of 20 gives -0.64 to 0.998 around a true correlation of 0 to 0.99
  f <- .l2_flags(.l2_dw(20, 0.32, 0.23), "dw")[[1]]
  expect_identical(f, paste0("[INFO] Within-group SMD reproduced from the pre/post means and SDs with a pre-post ",
                             "correlation of -0.22 (change-score standardizer, d_z)"))
  # n = 30, SDs 2 and 2.2: a d_z at a sample correlation of 0.985
  f <- .l2_flags(.l2_dw(30, 2.41, 0.35, sd_post = 2.2), "dw")[[1]]
  expect_false(any(grepl("^\\[DISCORDANT\\]", f)))
  expect_true(any(grepl("^\\[INFO\\] Within-group SMD reproduced from the pre/post means and SDs with a pre-post correlation of 0.98", f)))
})

test_that("E11: a value no correlation of the band gives is named, with the band the row was read against", {
  f <- .l2_flags(.l2_dw(50, 0.15, 0.14), "dw")[[1]]
  expect_identical(f, paste0(
    "[DISCORDANT] Within-group SMD not attainable from the pre/post means and SDs: |dw| = 0.15, attainable range ",
    "0.296 to 5.54 for any pre-post correlation from -0.423 to 0.996 (what a sample of 50 gives around a true ",
    "correlation of 0 to 0.99) and the usual standardizers (implied correlation -4.56) - check the outcome, the time ",
    "point, and whether an SE was entered as an SD"))
})

test_that("E11 (H = e): d_rm stays read in r_implied_range, so the top of the band admits no value through it", {
  # Park 2017 of the published review of test-flags-within-implied-r.R (another outcome), entered as a dw. With pre
  # and post SDs that differ, d_rm falls to 0 as the correlation reaches 1: read up to 0.996 it gave this row back
  # at 0.995 (d_rm). The maintainer kept d_rm in [0, 0.95] (2026-12-08)
  d <- data.frame(study_id = "Park 2017", n_exp = 48, mean_pre_exp = 7.6, mean_pre_sd_exp = 0.8, mean_exp = 2.5,
                  mean_sd_exp = 1.1, user_es_crude = -1.57, user_se_crude = round(sqrt(1 / 48 + 1.57^2 / 96), 3),
                  user_es_original_measure_crude = "dw", stringsAsFactors = FALSE)
  expect_identical(.l2_flags(d, "dw")[[1]], paste0(
    "[DISCORDANT] Within-group SMD not attainable from the pre/post means and SDs: |dw| = 1.57, attainable range ",
    "3.16 to 16.4 for d_z at any pre-post correlation from -0.431 to 0.996 (what a sample of 48 gives around a true ",
    "correlation of 0 to 0.99), d_rm at any correlation in [0, 0.95] and the usual standardizers (implied ",
    "correlation -4.94) - check the outcome, the time point, and whether an SE was entered as an SD"))
})

.l2_mdw <- function(id, ci_hw, pool = NA, m = 52) {
  data.frame(study_id = id, n_exp = 20, n_nexp = 20, mean_exp = m, mean_sd_exp = 10, mean_nexp = 50, mean_sd_nexp = 10,
             user_es_crude = m - 50, user_ci_lo_crude = m - 50 - ci_hw, user_ci_up_crude = m - 50 + ci_hw,
             user_es_original_measure_crude = "mdw", pool = pool, stringsAsFactors = FALSE)
}
.l2_ind <- round(stats::qnorm(0.975) * sqrt(100 / 20 + 100 / 20), 2)                # two independent groups: 6.20
.l2_par <- round(stats::qt(0.975, 19) * sqrt(200 - 2 * 0.8 * 100) / sqrt(20), 2)     # paired at r = 0.8: 2.96
.l2_v26 <- "Within-subject design \\(mdw\\) but the reported CI in 'user_ci_lo_crude' matches an independent-groups SE"
.l2_has <- function(f, tag) any(grepl(paste0("^\\[", tag, "\\] ", .l2_v26), f))

test_that("V26 (uE-06): a row of its pool whose interval alone matches two independent groups is a note", {
  d <- rbind(.l2_mdw("a", .l2_ind, m = 52), .l2_mdw("b", .l2_par, m = 53), .l2_mdw("c", .l2_par, m = 54),
             .l2_mdw("d", .l2_par, m = 55))
  iv <- .l2_iv(d, "mdw")
  expect_true(.l2_has(iv[[1]], "INFO"))
  expect_false(.l2_has(iv[[1]], "UNUSUAL"))
  for (i in 2:4) expect_false(.l2_has(iv[[i]], "INFO") || .l2_has(iv[[i]], "UNUSUAL"))
  # three rows of five match: below three quarters, notes
  d5 <- rbind(.l2_mdw("a", .l2_ind, m = 52), .l2_mdw("b", .l2_ind, m = 53), .l2_mdw("c", .l2_ind, m = 54),
              .l2_mdw("d", .l2_par, m = 55), .l2_mdw("e", .l2_par, m = 56))
  iv <- .l2_iv(d5, "mdw")
  for (i in 1:3) expect_true(.l2_has(iv[[i]], "INFO"), info = paste(i))
  for (i in 1:5) expect_false(.l2_has(iv[[i]], "UNUSUAL"), info = paste(i))
})

test_that("V26: a pool where three quarters match, a lone row, and enable_cross_row = FALSE keep the [UNUSUAL]", {
  msg1 <- paste0("[UNUSUAL] Within-subject design (mdw) but the reported CI in 'user_ci_lo_crude' matches an ",
                 "independent-groups SE (n_exp = n_nexp = 20, implied critical value 1.96). Paired pre/post data ",
                 "analysed as two independent groups overestimates the variance - verify the SE formula (a ",
                 "paired/within-subject SE should be used). A pre-post correlation near 0 gives the same interval, ",
                 "with no error")
  # three of four rows: three quarters
  d <- rbind(.l2_mdw("a", .l2_ind, m = 52), .l2_mdw("b", .l2_ind, m = 53), .l2_mdw("c", .l2_ind, m = 54),
             .l2_mdw("d", .l2_par, m = 55))
  iv <- .l2_iv(d, "mdw")
  expect_identical(iv[[1]][1], msg1)
  for (i in 2:3) expect_true(.l2_has(iv[[i]], "UNUSUAL"), info = paste(i))
  expect_false(.l2_has(iv[[4]], "UNUSUAL") || .l2_has(iv[[4]], "INFO"))
  # a row alone in its data
  expect_identical(.l2_iv(.l2_mdw("a", .l2_ind), "mdw")[[1]], msg1)
  # without the comparison between rows, each row is its own pool
  d1 <- rbind(.l2_mdw("a", .l2_ind, m = 52), .l2_mdw("b", .l2_par, m = 53), .l2_mdw("c", .l2_par, m = 54),
              .l2_mdw("d", .l2_par, m = 55))
  iv <- .l2_iv(d1, "mdw", flag_options = list(enable_cross_row = FALSE))
  expect_identical(iv[[1]][1], msg1)
})

test_that("V26: the pools are those of flag_group", {
  # two rows of pool p match, the two of pool q do not: in the whole data two of four (below three quarters), within
  # flag_group every row of a pool of fewer than three
  d <- rbind(.l2_mdw("a", .l2_ind, "p", m = 52), .l2_mdw("b", .l2_ind, "p", m = 53),
             .l2_mdw("c", .l2_par, "q", m = 54), .l2_mdw("d", .l2_par, "q", m = 55))
  iv <- .l2_iv(d, "mdw")
  for (i in 1:2) expect_true(.l2_has(iv[[i]], "INFO"), info = paste(i))
  iv <- .l2_iv(d, "mdw", flag_options = list(flag_group = "pool"))
  for (i in 1:2) expect_true(.l2_has(iv[[i]], "UNUSUAL"), info = paste(i))
  for (i in 3:4) expect_false(.l2_has(iv[[i]], "UNUSUAL") || .l2_has(iv[[i]], "INFO"), info = paste(i))
})

.l2_v30 <- function(n, sd_pre, sd_post, m_post = 45.27) {
  data.frame(study_id = "V", n_exp = n, n_nexp = n, mean_pre_exp = 50.13, mean_pre_sd_exp = sd_pre, mean_exp = m_post,
             mean_sd_exp = sd_post, mean_pre_nexp = 50.41, mean_pre_sd_nexp = 10.07, mean_nexp = 49.88,
             mean_sd_nexp = 9.93, stringsAsFactors = FALSE)
}
.l2_v30_msg <- function(iv) iv[grepl("Baseline SD (repeated|copied)", iv)]

test_that("V30 (uE-03): a lone-arm SD tie that chance explains in a large trial at a high correlation is a note", {
  expect_identical(.l2_v30_msg(.l2_iv(.l2_v30(500, 10.12, 10.12), "g")[[1]]), paste0(
    "[INFO] Baseline SD repeated in the endpoint slot ('mean_sd_exp' = 'mean_pre_sd_exp' = 10.12). In a group of ",
    "500, an SD printed to 2 decimals can repeat by chance between two highly correlated timepoints, but verify the ",
    "endpoint (post-treatment) SD was not overwritten with the baseline SD"))
  # at 10 per group the same tie is rare by chance (0.4% at a correlation of 0.95): the [UNUSUAL] stays
  m10 <- .l2_v30_msg(.l2_iv(.l2_v30(10, 10.12, 10.12), "g")[[1]])
  expect_length(m10, 1)
  expect_match(m10, "^\\[UNUSUAL\\] Baseline SD copied into endpoint slot")
  # the mean repeated too: a copied block, [UNUSUAL] at any size
  mb <- .l2_v30_msg(.l2_iv(.l2_v30(500, 10.12, 10.12, m_post = 50.13), "g")[[1]])
  expect_length(mb, 1)
  expect_match(mb, "^\\[UNUSUAL\\] Baseline SD copied into endpoint slot")
  # an SD of three significant digits keeps the note of QH3
  m3 <- .l2_v30_msg(.l2_iv(.l2_v30(500, 1.23, 1.23), "g")[[1]])
  expect_match(m3, "fewer than 4 significant digits", fixed = TRUE)
})
