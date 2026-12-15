# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## A within-group effect entered by the user against the pre/post means and SDs of its row.
## An entered dw / gw and the pre/post route are the same quantity only for one standardizer
## and one pre-post correlation r, which a meta-analysis seldom states; comparing the entered
## effect with the route at the default r (0.8) flagged correct rows. The check asks instead
## whether a usual standardizer and a plausible r give the entered effect back, and reads the
## convention the rows of a pool share: a row is reported when no usual convention gives it
## back, when it does not follow the convention of its pool, or when its pool treated the
## two time points as independent groups.
## The eight studies are those of a published pre/post review (pain before and after disc
## decompression): means and SDs as read in the primary studies, effects as published.

.ir_summary <- function(d, measure, ...) {
  suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
}
.ir_flags <- function(s) {
  # the note on the default correlation is on every pre/post row and is not what is tested
  lapply(strsplit(s$flags_crude, "; ", fixed = TRUE), function(f) f[!grepl("Default r_pre_post", f)])
}
.ir_studies <- data.frame(
  study_id = c("Luo 2014", "Iwatsuki 2011", "Son 2020", "Moon 2019", "Park 2017",
               "Ulgen 2020", "Brouwer 2017", "Brouwer 2015"),
  n_exp = c(40, 11, 82, 40, 48, 163, 55, 57),
  mean_pre_exp = c(6.64, 7.64, 5.43, 5.90, 7.6, 8.03, 56.9, 56.9),
  mean_pre_sd_exp = c(1.12, 1.21, 1.73, 2.02, 0.8, 1.25, 20.4, 20.4),
  mean_exp = c(1.31, 2.10, 2.80, 1.68, 2.5, 3.27, 11.1, 18.1),
  mean_sd_exp = c(0.85, 0.88, 1.43, 1.79, 1.1, 1.34, NA, NA),
  # the two Brouwer reports give an SD at baseline and an SE at follow-up
  mean_se_exp = c(NA, NA, NA, NA, NA, NA, 3.5, 3.1),
  stringsAsFactors = FALSE)
# the published within-group Hedges' g of two figures of the review; the interval is the
# one of the change-score form, which is what the review used
.ir_gw <- function(g, rows = seq_len(nrow(.ir_studies))) {
  d <- .ir_studies[rows, ]
  g <- g[rows]
  se <- sqrt(1 / d$n_exp + g^2 / (2 * d$n_exp))
  d$user_es_original_measure_crude <- "gw"
  d$user_es_crude <- -g
  d$user_ci_lo_crude <- round(-g - 1.96 * se, 2)
  d$user_ci_up_crude <- round(-g + 1.96 * se, 2)
  d
}
.ir_fig4c <- c(5.16, 4.80, 1.63, 2.14, 1.24, 1.87, 8.64, 1.26)
.ir_fig5 <- c(6.51, 5.91, 2.08, 2.75, 1.57, 1.98, 10.09, 1.29)
.ir_discordant <- function(f) any(grepl("^\\[DISCORDANT\\]", f))
.ir_alarm <- function(f) any(grepl("^\\[(DISCORDANT|UNUSUAL)\\]", f))
.ir_row_note <- "reproduced from the pre/post"
.ir_indep <- "^\\[UNUSUAL\\] Reported (interval matches|effect and interval match) pre and post treated as two independent groups"

test_that("gw: the four correct studies follow the convention of their pool, 0.50 in one figure and 0.70 in the other", {
  notes <- list(
    paste0("[INFO] Pre-post correlation implied by this pool: 4 of 8 rows with pre/post means and ",
           "SDs agree on about 0.50 under the change-score standardizer, and as well with the ",
           "pooled baseline and follow-up SD (d_av) and no pre-post correlation (and 1 other ",
           "standardizer) - r_pre_post = 0.50 with pre_post_to_smd = 'morris_dz' reproduces the ",
           "entered effects"),
    paste0("[INFO] Pre-post correlation implied by this pool: 4 of 8 rows with pre/post means and ",
           "SDs agree on about 0.70 under the change-score standardizer - r_pre_post = 0.70 with ",
           "pre_post_to_smd = 'morris_dz' reproduces the entered effects"))
  figs <- list(.ir_fig4c, .ir_fig5)
  for (k in 1:2) {
    s <- .ir_summary(.ir_gw(figs[[k]]), "gw")
    f <- .ir_flags(s)
    # one note for the pool, on the first row of the convention, and nothing on the rows
    # that follow it: the note says it once
    expect_identical(f[[1]], notes[[k]])
    for (i in 2:4) expect_identical(f[[i]], character(0), info = s$study_id[i])
    expect_identical(sum(vapply(f, function(x) sum(grepl("implied by this pool", x)), numeric(1))), 1)
    # the entered effect stays the selected estimate
    expect_equal(s$es_crude, -figs[[k]])
  }
})

test_that("gw: the three wrong studies are not attainable, with the range and the implied r", {
  f4 <- .ir_flags(.ir_summary(.ir_gw(.ir_fig4c), "gw"))
  f5 <- .ir_flags(.ir_summary(.ir_gw(.ir_fig5), "gw"))
  # Since lot 2 of 2.0.3 (uE-01) d_z is read in the band a sample of the row's size gives
  # around a true correlation of 0 to 0.99 (r_row_range), and d_rm still in r_implied_range:
  # the three rows stay not attainable, with a wider range (3.69 to 11.9, 2.59 to 11.3 and
  # 1.37 to 4.93 in [0, 0.95] before)
  msg <- function(u, lo, hi, band, n, r) paste0(
    "[DISCORDANT] Within-group SMD not attainable from the pre/post means and SDs: |gw| = ", u,
    ", attainable range ", lo, " to ", hi, " for d_z at any pre-post correlation from ", band,
    " (what a sample of ", n, " gives around a true correlation of 0 to 0.99), d_rm at any ",
    "correlation in [0, 0.95] and the usual standardizers (implied correlation ", r, ") - check ",
    "the outcome, the time point, and whether an SE was entered as an SD")
  # Park 2017: the review took another outcome
  expect_identical(f4[[5]], msg("1.24", "3.11", "16.1", "-0.431 to 0.996", "48", "-8.25"))
  expect_identical(f5[[5]], msg("1.57", "3.11", "16.1", "-0.431 to 0.996", "48", "-4.75"))
  # Ulgen 2020: the means quoted by the review are not those of the primary study
  expect_identical(f4[[6]], msg("1.87", "2.32", "28", "-0.24 to 0.994", "163", "-0.91"))
  expect_identical(f5[[6]], msg("1.98", "2.32", "28", "-0.24 to 0.994", "163", "-0.71"))
  # Brouwer 2017: the follow-up SE taken for an SD. The row has an SD at baseline and an
  # SE at follow-up, which the pre/post route now reads (SE x sqrt(n))
  expect_identical(f4[[7]], msg("8.64", "1.16", "7.59", "-0.404 to 0.996", "55", "1.00"))
  expect_identical(f5[[7]], msg("10.09", "1.16", "7.59", "-0.404 to 0.996", "55", "1.01"))
  # one message each: the cross-method checks have handed the pair over
  for (i in 5:7) {
    expect_false(any(grepl("High dispersion|CI overlap|Large min-max", c(f4[[i]], f5[[i]]))))
  }
})

test_that("gw: a row attainable on its own but far from the pool's correlation is unusual", {
  f4 <- .ir_flags(.ir_summary(.ir_gw(.ir_fig4c), "gw"))
  f5 <- .ir_flags(.ir_summary(.ir_gw(.ir_fig5), "gw"))
  expect_identical(f4[[8]], paste0(
    "[UNUSUAL] Implied pre-post correlation 0.04, against 0.50 for the 4 other rows of this ",
    "pool - this row was probably not computed from these means and SDs, unless the review ",
    "used a change SD the study reports"))
  expect_identical(f5[[8]], paste0(
    "[UNUSUAL] Implied pre-post correlation 0.09, against 0.70 for the 4 other rows of this ",
    "pool - this row was probably not computed from these means and SDs, unless the review ",
    "used a change SD the study reports"))
  # alone, the row is explained: without its pool it gets the note and nothing else
  alone <- .ir_flags(.ir_summary(.ir_gw(.ir_fig4c, rows = 8), "gw"))[[1]]
  expect_identical(alone, paste0(
    "[INFO] Within-group SMD reproduced from the pre/post means and SDs with a pre-post ",
    "correlation of 0.04 (change-score standardizer, d_z)"))
  # the tolerance is an option, read by summary(): within it, the row keeps its own note
  wide <- .ir_flags(.ir_summary(.ir_gw(.ir_fig4c), "gw",
                                flag_options = list(r_implied_tolerance = 0.5)))
  expect_identical(wide[[8]], alone)
  # and the pool check is a cross-row check: without it every row is read on its own
  off <- .ir_flags(.ir_summary(.ir_gw(.ir_fig4c), "gw",
                               flag_options = list(enable_cross_row = FALSE)))
  expect_false(any(grepl("of this pool|implied by this pool", unlist(off))))
  expect_true(.ir_discordant(off[[5]]))
  r4 <- c("0.50", "0.52", "0.50", "0.49")
  for (i in 1:4) {
    expect_true(startsWith(off[[i]], paste0(
      "[INFO] Within-group SMD reproduced from the pre/post means and SDs with a pre-post ",
      "correlation of ", r4[i], " (change-score standardizer, d_z)")))
  }
})

test_that("the convention needs three rows and three quarters of the rows a convention reproduces", {
  d <- rbind(cbind(.ir_gw(.ir_fig4c), outcome = "figure 4C"),
             cbind(.ir_gw(.ir_fig5), outcome = "figure 5"))
  # one pool of 16: ten rows some convention gives back, four at 0.50 and four at 0.70.
  # No convention, so every row is read on its own and keeps its note
  f <- .ir_flags(.ir_summary(d, "gw"))
  expect_false(any(grepl("of this pool|implied by this pool", unlist(f))))
  expect_false(any(grepl("^\\[UNUSUAL\\]", unlist(f))))
  for (i in c(1:4, 8, 9:12, 16)) expect_true(any(grepl(.ir_row_note, f[[i]])), info = i)
  # by figure, each has its own correlation
  g <- .ir_flags(.ir_summary(d, "gw", flag_options = list(flag_group = "outcome")))
  expect_true(any(grepl("agree on about 0.50 .* \\(within group 'figure 4C'\\)$", g[[1]])))
  expect_true(any(grepl("agree on about 0.70 .* \\(within group 'figure 5'\\)$", g[[9]])))
  expect_true(any(grepl("correlation 0.04, against 0.50 for the 4 other rows", g[[8]], fixed = TRUE)))
  expect_true(any(grepl("correlation 0.09, against 0.70 for the 4 other rows", g[[16]], fixed = TRUE)))
  # the rows no convention reproduces do not count against the pool: four of the five
  # readable rows of a figure is enough, three of five is not
  three <- .ir_gw(.ir_fig5, rows = c(1:3, 5:8))
  three$user_es_crude[7] <- -1.29
  three <- rbind(three, transform(.ir_gw(.ir_fig5, rows = 8), study_id = "another", user_es_crude = -1.6,
                                  user_ci_lo_crude = -1.95, user_ci_up_crude = -1.25))
  f3 <- .ir_flags(.ir_summary(three, "gw"))
  expect_false(any(grepl("implied by this pool", unlist(f3))))
})

test_that("dw: the same reading without Hedges' correction", {
  d <- .ir_studies[1:6, ]
  # d_z at r = 0.5, printed to two decimals
  dz <- with(d, (mean_exp - mean_pre_exp) /
               sqrt(mean_pre_sd_exp^2 + mean_sd_exp^2 - mean_pre_sd_exp * mean_sd_exp))
  d$user_es_original_measure_crude <- "dw"
  d$user_es_crude <- round(dz, 2)
  d$user_es_crude[5] <- -1.26
  se <- sqrt(1 / d$n_exp + d$user_es_crude^2 / (2 * d$n_exp))
  d$user_ci_lo_crude <- round(d$user_es_crude - 1.96 * se, 2)
  d$user_ci_up_crude <- round(d$user_es_crude + 1.96 * se, 2)
  f <- .ir_flags(.ir_summary(d, "dw"))
  expect_true(startsWith(f[[1]], paste0(
    "[INFO] Pre-post correlation implied by this pool: 5 of 6 rows with pre/post means and SDs ",
    "agree on about 0.50 under the change-score standardizer")))
  for (i in c(2:4, 6)) expect_identical(f[[i]], character(0), info = d$study_id[i])
  # 3.75 to 12.1 before lot 2 of 2.0.3, when d_z was read in [0, 0.95] (see above)
  expect_match(f[[5]], "|dw| = 1.26, attainable range 3.16 to 16.4 for d_z", fixed = TRUE)
})

test_that("an effect made with any usual standardizer, at r from 0.1 to 0.95, is never reported", {
  # one row at a time (no pool), and pools of rows sharing one convention, for gw and dw,
  # the effect printed to two decimals as a review prints it
  design <- expand.grid(n = c(8, 25, 120), s0 = c(1, 4.2), ratio = c(0.6, 0.9, 1, 1.3, 2.1),
                        delta = c(0.4, 2.5, 9))
  make <- function(std, r, measure) {
    d <- with(design, data.frame(
      study_id = paste0("s", seq_len(nrow(design))), n_exp = n, mean_pre_exp = 20,
      mean_pre_sd_exp = s0, mean_exp = 20 - delta * s0, mean_sd_exp = round(s0 * ratio, 2)))
    s0 <- d$mean_pre_sd_exp; s1 <- d$mean_sd_exp
    chg <- d$mean_exp - d$mean_pre_exp
    sd_chg <- sqrt(s0^2 + s1^2 - 2 * r * s0 * s1)
    es <- switch(std,
      baseline = chg / s0, followup = chg / s1, mean_sd = 2 * chg / (s0 + s1),
      d_av = chg / sqrt((s0^2 + s1^2) / 2), d_z = chg / sd_chg,
      d_rm = chg / sd_chg * sqrt(2 * (1 - r)))
    if (measure == "gw") es <- es * metaConvert:::.d_j(d$n_exp - 1)
    d$user_es_original_measure_crude <- measure
    d$user_es_crude <- round(es, 2)
    se <- sqrt(1 / d$n_exp + es^2 / (2 * d$n_exp))
    d$user_ci_lo_crude <- round(es - 1.96 * se, 2)
    d$user_ci_up_crude <- round(es + 1.96 * se, 2)
    d
  }
  alarm <- "^\\[(DISCORDANT|UNUSUAL)\\] (Within-group SMD|Implied pre-post|Reported (interval|effect))"
  for (measure in c("gw", "dw")) {
    for (std in c("baseline", "followup", "mean_sd", "d_av", "d_z", "d_rm")) {
      for (r in if (std %in% c("d_z", "d_rm")) c(0.1, 0.3, 0.5, 0.7, 0.85, 0.95) else 0.5) {
        d <- make(std, r, measure)
        lab <- paste(measure, std, r)
        # as one pool: no alarm, and one note for the pool where it has a convention
        f <- .ir_flags(.ir_summary(d, measure))
        expect_false(any(grepl(alarm, unlist(f))), info = lab)
        expect_false(any(grepl("High dispersion|CI overlap|Large min-max", unlist(f))), info = lab)
        expect_lte(sum(grepl("implied by this pool", unlist(f))), 1)
        # each row on its own: explained, with its note, and never read as two independent
        # groups on the strength of one row whose two standard errors are one number
        d$grp <- d$study_id
        f1 <- .ir_flags(.ir_summary(d, measure, flag_options = list(flag_group = "grp")))
        expect_false(any(grepl(alarm, unlist(f1))), info = lab)
        expect_true(all(vapply(f1, function(x) any(grepl(.ir_row_note, x)),
                               logical(1))), info = lab)
      }
    }
  }
})

test_that("a pool standardized without a correlation has that standardizer for convention", {
  # s1 / s0 near 1 in three studies gathers r_dz = s1 / (2 s0) around 0.5; the fourth has
  # a larger follow-up SD, an r_dz of 0.95, and follows the pool as the others do
  d <- data.frame(study_id = paste0("s", 1:4), n_exp = c(30, 45, 60, 38), mean_pre_exp = 50,
                  mean_pre_sd_exp = c(10, 9, 11, 8), mean_exp = c(42, 44, 40, 41),
                  mean_sd_exp = c(10.2, 8.9, 11.3, 15.2))
  entered <- function(d, es = round((d$mean_exp - d$mean_pre_exp) / d$mean_pre_sd_exp, 2)) {
    d$user_es_original_measure_crude <- "dw"
    d$user_es_crude <- es
    d$user_ci_lo_crude <- es - 0.4
    d$user_ci_up_crude <- es + 0.4
    d
  }
  f <- .ir_flags(.ir_summary(entered(d), "dw"))
  expect_false(.ir_alarm(unlist(f)))
  expect_identical(f[[1]], paste0(
    "[INFO] Standardizer implied by this pool: 4 of 4 rows with pre/post means and SDs are ",
    "reproduced with the baseline SD and no pre-post correlation - pre_post_to_smd = ",
    "'bonett' reproduces the entered effects"))
  for (i in 2:4) expect_identical(f[[i]], character(0))
  expect_false(any(grepl("morris_dz", unlist(f))))

  # six studies whose follow-up SDs are 0.6 to 1.9 times the baseline ones: the baseline SD
  # is the one standardizer that gives the six effects back
  d <- data.frame(study_id = paste0("s", 1:6), n_exp = c(30, 45, 60, 38, 52, 41), mean_pre_exp = 50,
                  mean_pre_sd_exp = c(10, 9, 11, 8, 12, 10), mean_exp = c(42, 44, 40, 41, 43, 42),
                  mean_sd_exp = c(14, 6, 16, 15.2, 7.1, 13))
  base <- round((d$mean_exp - d$mean_pre_exp) / d$mean_pre_sd_exp, 2)
  f <- .ir_flags(.ir_summary(entered(d), "dw"))
  expect_false(.ir_alarm(unlist(f)))
  expect_true(any(startsWith(f[[1]], paste0(
    "[INFO] Standardizer implied by this pool: 6 of 6 rows with pre/post means and SDs are ",
    "reproduced with the baseline SD and no pre-post correlation"))))
  expect_false(any(grepl(.ir_row_note, unlist(f))))
  # a row 60% away from what the baseline SD gives is reported against that convention,
  # although a change-score standardizer at a correlation of 0.87 gives it back
  es <- base; es[6] <- -1.28
  f <- .ir_flags(.ir_summary(entered(d, es), "dw"))
  expect_true(paste0(
    "[UNUSUAL] Within-group SMD of 1.28 where the convention of this pool gives 0.8 (the ",
    "baseline SD and no pre-post correlation, 5 other rows) - this row was probably not ",
    "computed from these means and SDs, unless the review used a change SD the study reports") %in% f[[6]])
  expect_false(.ir_alarm(unlist(f[1:5])))
  expect_true(any(grepl("5 of 6 rows", f[[1]], fixed = TRUE)))
  # 8% away: beyond what counts as following the pool (5%), short of what is reported
  # (10%). The row is reproduced otherwise than the pool is, and says how
  es[6] <- -0.865
  f <- .ir_flags(.ir_summary(entered(d, es), "dw"))
  expect_false(.ir_alarm(unlist(f)))
  expect_true(any(grepl(.ir_row_note, f[[6]])))
  expect_false(any(grepl(.ir_row_note, unlist(f[1:5]))))
})

test_that("gw: the two time points entered as two groups of n is a standardizer of its own", {
  # n = 4, 4.7 (1.7) to 2.5 (2.6), published -0.87: the pooled SD with Hedges' correction on
  # 2n - 2 gives 0.871, on n - 1 it gives 0.728, and the row read as r = 0.71
  shon <- data.frame(study_id = "Shon 2019", n_exp = 4, mean_pre_exp = 4.7, mean_pre_sd_exp = 1.7,
                     mean_exp = 2.5, mean_sd_exp = 2.6, user_es_original_measure_crude = "gw",
                     user_es_crude = -0.87, user_ci_lo_crude = -2.02, user_ci_up_crude = 0.28)
  f <- .ir_flags(.ir_summary(shon, "gw"))[[1]]
  expect_identical(f, paste0(
    "[INFO] Within-group SMD reproduced from the pre/post means and SDs with a pre-post ",
    "correlation of 0.71 (change-score standardizer, d_z), or within 1% with the pooled ",
    "baseline and follow-up SD of two groups of n (Hedges' correction on 2n - 2) as ",
    "standardizer and no correlation"))
  # dw has no correction: its pooled SD is one standardizer, not two
  shon$user_es_original_measure_crude <- "dw"
  shon$user_es_crude <- -1.00
  shon$user_ci_lo_crude <- -2.23; shon$user_ci_up_crude <- 0.23
  expect_true(any(grepl("with the pooled baseline and follow-up SD (d_av) as standardizer",
                        .ir_flags(.ir_summary(shon, "dw"))[[1]], fixed = TRUE)))
})

test_that("mdw: the mean change is compared with the means, the interval with the SDs", {
  d <- .ir_studies[1:6, ]
  d$user_es_original_measure_crude <- "mdw"
  d$user_es_crude <- c(-5.33, -5.54, -2.63, -4.22, -23.8, -5.1)
  d$user_ci_lo_crude <- c(-5.58, -6.05, -2.90, -4.77, -26.0, -5.4)
  d$user_ci_up_crude <- c(-5.08, -5.03, -2.36, -3.67, -21.6, -4.8)
  s <- .ir_summary(d, "mdw")
  f <- .ir_flags(s)
  # SE = width / 3.92, SD of the change = SE sqrt(n), then the same implied correlation:
  # 0.70 on three rows, which is the convention of the pool and is said once
  expect_identical(f[[1]], paste0(
    "[INFO] Pre-post correlation implied by this pool: 3 of 4 rows with an entered interval ",
    "and pre/post SDs agree on about 0.70 - r_pre_post = 0.70 reproduces the entered ",
    "intervals"))
  for (i in 2:3) expect_identical(f[[i]], character(0), info = d$study_id[i])
  # Moon 2019 sits 0.13 from the pool's 0.70 (n = 40 entered, 28 analysed): within the
  # tolerance, and reproduced otherwise than the pool is, so the row says how
  expect_identical(f[[4]], paste0("[INFO] Interval of the within-group mean change reproduced ",
                                  "from the pre/post SDs with a pre-post correlation of 0.57"))
  with28 <- d
  with28$n_exp[4] <- 28
  f28 <- .ir_flags(.ir_summary(with28, "mdw"))
  expect_identical(f28[[4]], character(0))
  expect_true(any(grepl("4 of 4 rows with an entered interval and pre/post SDs agree on about 0.70",
                        f28[[1]], fixed = TRUE)))
  # Park 2017 and Ulgen 2020: another outcome, other means
  expect_true("[DISCORDANT] Mean change differs from the pre/post means: -23.8 against -5.1" %in% f[[5]])
  expect_identical(f[[6]], "[DISCORDANT] Mean change differs from the pre/post means: -5.1 against -4.76")
  # the interval is no longer compared with the one of the imputed correlation
  expect_false(any(grepl("CI overlap", unlist(f))))
  expect_equal(s$es_crude, d$user_es_crude)
})

test_that("mdw: an interval no correlation gives, an interval far from the pool's, and rounding", {
  d <- .ir_studies[1:4, ]
  d$user_es_original_measure_crude <- "mdw"
  d$user_es_crude <- d$mean_exp - d$mean_pre_exp
  sd_chg <- function(r) with(d, sqrt(mean_pre_sd_exp^2 + mean_sd_exp^2 -
                                       2 * r * mean_pre_sd_exp * mean_sd_exp))
  ci <- function(sdc) {
    se <- sdc / sqrt(d$n_exp)
    list(lo = round(d$user_es_crude - 1.96 * se, 2), up = round(d$user_es_crude + 1.96 * se, 2))
  }
  # the follow-up SE of Luo's row taken for the SD of the change: an interval a sixth as wide
  x <- ci(sd_chg(0.7))
  x$lo[1] <- round(d$user_es_crude[1] - 1.96 * 0.85 / 40, 2)
  x$up[1] <- round(d$user_es_crude[1] + 1.96 * 0.85 / 40, 2)
  d$user_ci_lo_crude <- x$lo; d$user_ci_up_crude <- x$up
  f <- .ir_flags(.ir_summary(d, "mdw"))
  # the interval is read in the band of the row since lot 2 of 2.0.3 (0.0648 to 0.222 in
  # [0, 0.95] before)
  expect_true(paste0(
    "[DISCORDANT] Interval of the within-group mean change not attainable from the ",
    "pre/post SDs: SE = 0.0204, attainable range 0.0447 to 0.268 for any pre-post ",
    "correlation from -0.468 to 0.996 (what a sample of 40 gives around a true correlation ",
    "of 0 to 0.99) (implied correlation 1.03) - check the sample size, and ",
    "whether an SE was entered as an SD or the interval belongs to another estimate") %in% f[[1]])
  # the cross-row SD check sees the same row from the other side
  expect_true(any(grepl("SD outlier", f[[1]], fixed = TRUE)))
  # an interval built with independent groups (r = 0) in a pool at 0.7: one row at r = 0
  # is not the pool's reading, it is a row far from its pool
  x <- ci(sd_chg(0.7)); x0 <- ci(sd_chg(0))
  x$lo[4] <- x0$lo[4]; x$up[4] <- x0$up[4]
  d$user_ci_lo_crude <- x$lo; d$user_ci_up_crude <- x$up
  f <- .ir_flags(.ir_summary(d, "mdw"))
  expect_match(f[[4]], paste0(
    "^\\[UNUSUAL\\] Implied pre-post correlation -?0\\.0[0-9], against 0\\.70 for the 3 other ",
    "rows of this pool - the interval of this row was probably not computed from these SDs ",
    "and this sample size, unless the review used a change SD the study reports$"))
  expect_false(any(grepl(.ir_indep, unlist(f))))
  # a change of 0.2 between means printed to one decimal, entered as -0.24: within rounding
  r1 <- data.frame(study_id = "coarse", n_exp = 30, mean_pre_exp = 3.2, mean_pre_sd_exp = 1.1,
                   mean_exp = 3.0, mean_sd_exp = 1.2, user_es_original_measure_crude = "mdw",
                   user_es_crude = -0.24, user_ci_lo_crude = -0.52, user_ci_up_crude = 0.04)
  expect_false(any(grepl("Mean change differs", .ir_flags(.ir_summary(r1, "mdw"))[[1]])))
  r1$user_es_crude <- -0.44; r1$user_ci_lo_crude <- -0.72; r1$user_ci_up_crude <- -0.16
  expect_true(any(grepl("Mean change differs from the pre/post means: -0.44 against -0.2",
                        .ir_flags(.ir_summary(r1, "mdw"))[[1]], fixed = TRUE)))
})

test_that("pre and post treated as two independent groups are reported row by row, with their pool", {
  d <- .ir_studies[1:4, ]
  d$user_es_original_measure_crude <- "mdw"
  d$user_es_crude <- d$mean_exp - d$mean_pre_exp
  se0 <- with(d, sqrt(mean_pre_sd_exp^2 + mean_sd_exp^2) / sqrt(n_exp))
  d$user_ci_lo_crude <- round(d$user_es_crude - 1.96 * se0, 2)
  d$user_ci_up_crude <- round(d$user_es_crude + 1.96 * se0, 2)
  f <- .ir_flags(.ir_summary(d, "mdw"))
  # every interval built as for two independent groups: r = 0 for all, half of them a hair
  # below 0 once printed. Never "not attainable", and the pool note, an [INFO], sums up
  r0 <- c("0.00", "0.01", "0.00", "0.00")
  for (i in 1:4) {
    expect_true(paste0(
      "[UNUSUAL] Reported interval matches pre and post treated as two independent groups ",
      "(implied pre-post correlation ", r0[i], "): the pairing was ignored, so the interval is ",
      "wider than a paired analysis gives") %in% f[[i]], info = i)
    expect_false(.ir_discordant(f[[i]]))
    expect_false(any(grepl(.ir_row_note, f[[i]])))
  }
  expect_true(paste0(
    "[INFO] Pre-post correlation implied by this pool: 4 of 4 rows with an entered interval ",
    "and pre/post SDs agree on about 0.00, the standard error of two independent groups") %in% f[[1]])
  expect_false(any(grepl("r_pre_post = 0", unlist(f))))
  # a pool of fewer than three rows reads that way when all its rows do
  expect_match(.ir_flags(.ir_summary(d[1, ], "mdw"))[[1]], .ir_indep)
  expect_true(all(vapply(.ir_flags(.ir_summary(d[1:2, ], "mdw")),
                         function(z) any(grepl(.ir_indep, z)), logical(1))))
  # one of two rows at r = 0, the other at 0.7: not the reading of the pool
  two <- d[1:2, ]
  se7 <- with(two[2, ], sqrt(mean_pre_sd_exp^2 + mean_sd_exp^2 - 1.4 * mean_pre_sd_exp * mean_sd_exp) /
                sqrt(n_exp))
  two$user_ci_lo_crude[2] <- round(two$user_es_crude[2] - 1.96 * se7, 2)
  two$user_ci_up_crude[2] <- round(two$user_es_crude[2] + 1.96 * se7, 2)
  f2 <- .ir_flags(.ir_summary(two, "mdw"))
  expect_false(any(grepl(.ir_indep, unlist(f2))))
  # the correlation a hair below 0 is printed as it is since lot 2 of 2.0.3, inside the band
  # of the row (0.00 before, clamped to [0, 0.95])
  expect_true(any(grepl("pre-post correlation of -0.02$", f2[[1]])))
  # it is a reading of the pool: without the cross-row checks each row keeps its note
  off <- .ir_flags(.ir_summary(d, "mdw", flag_options = list(enable_cross_row = FALSE)))
  expect_false(.ir_alarm(unlist(off)))
  expect_true(all(vapply(off, function(z) any(grepl("pre-post correlation of -?0.0[0-2]$", z)), logical(1))))
  # the input check on this case has already named the row: the two time points entered
  # as two arms as well. One flag for one cause
  both <- d
  both$n_nexp <- both$n_exp
  both$mean_nexp <- both$mean_pre_exp
  both$mean_sd_nexp <- both$mean_pre_sd_exp
  fb <- .ir_flags(.ir_summary(both, "mdw"))
  for (i in 1:4) {
    expect_identical(sum(grepl("matches an independent-groups SE", fb[[i]], fixed = TRUE)), 1L, info = i)
    expect_false(any(grepl(.ir_indep, fb[[i]])), info = i)
    expect_false(any(grepl(.ir_row_note, fb[[i]])), info = i)
  }
  expect_true(any(grepl("4 of 4 rows .* agree on about 0.00, the standard error of two independent groups",
                        fb[[1]])))
})

test_that("the rows of nine before-after meta-analyses drawn at random carry no [DISCORDANT]", {
  # as published: n, baseline and follow-up mean and SD, effect and interval. A published
  # effect given as pre minus post is entered with reverse_means_pre_post = TRUE
  rows <- read.table(header = TRUE, sep = "|", strip.white = TRUE, stringsAsFactors = FALSE, text = "
study             | measure | pool      | n   | m0    | s0    | m1    | s1    | es    | lo    | up
Aranow 2021       | mdw     | md_indep1 | 12  | 6.70  | 1.00  | 1.70  | 3.00  | 5.00  | 3.21  | 6.79
Elsehrawy 2025    | mdw     | md_indep1 | 34  | 8.32  | 1.45  | 4.12  | 1.68  | 4.20  | 3.45  | 4.95
Meng 2025         | mdw     | md_indep2 | 35  | 2.11  | 0.55  | 1.70  | 0.45  | -0.41 | -0.65 | -0.17
Li 2021           | mdw     | md_indep2 | 8   | 0.67  | 0.16  | 0.46  | 0.21  | -0.21 | -0.39 | -0.03
Kimberlin 2024    | mdw     | md_indep2 | 26  | 5.06  | 0.55  | 1.41  | 0.51  | -3.65 | -3.94 | -3.36
Cetinarslan 2020  | mdw     | md_r50a   | 174 | 6.37  | 6.28  | 3.96  | 5.14  | 2.41  | 1.55  | 3.27
Rogala 2022       | mdw     | md_r50b   | 50  | 6.68  | 2.14  | 0.56  | 1.03  | -6.12 | -6.63 | -5.61
Qureshi 2023      | mdw     | md_r50b   | 22  | 5.91  | 1.01  | 2.75  | 0.53  | -3.16 | -3.53 | -2.79
Kim 2019          | mdw     | md_r50b   | 15  | 5.87  | 0.45  | 3.07  | 0.33  | -2.80 | -3.00 | -2.60
van der Vlis 2021 | mdw     | md_r70    | 8   | 33.12 | 3.34  | 22.63 | 7.91  | 10.49 | 6.30  | 14.69
Blackford 1996 a  | gw      | g_r25     | 44  | 5.3   | 4.1   | 1.3   | 2.1   | 0.96  | NA    | NA
Blackford 1996 b  | gw      | g_r50     | 44  | 5.3   | 4.1   | 1.3   | 2.1   | 1.11  | NA    | NA
Blackford 1996 c  | gw      | g_r75     | 44  | 5.3   | 4.1   | 1.3   | 2.1   | 1.36  | NA    | NA
Cantello 2007     | gw      | g_two     | 43  | 9.1   | 2.2   | 7.9   | 1.3   | -0.66 | -1.09 | -0.22
Carrette 2022     | gw      | g_two     | 7   | 6.3   | 5.2   | 2.3   | 2.0   | -0.95 | -2.08 | 0.18
Joo 2007          | gw      | g_two     | 35  | 11.3  | 13.5  | 7.1   | 5.6   | -0.40 | -0.88 | 0.07
Shon 2019         | gw      | g_two     | 4   | 4.7   | 1.7   | 2.5   | 2.6   | -0.87 | -2.37 | 0.63
Brighina 2006     | gw      | g_two     | 6   | 36.3  | 41.1  | 36.9  | 41.6  | 0.01  | -1.12 | 1.14
")
  dat <- data.frame(
    study_id = rows$study, pool = rows$pool, measure = rows$measure, n_exp = rows$n,
    mean_pre_exp = rows$m0, mean_pre_sd_exp = rows$s0, mean_exp = rows$m1, mean_sd_exp = rows$s1,
    user_es_original_measure_crude = rows$measure, user_es_crude = rows$es,
    user_ci_lo_crude = rows$lo, user_ci_up_crude = rows$up, stringsAsFactors = FALSE)
  dat$reverse_means_pre_post <- sign(dat$user_es_crude) != sign(dat$mean_exp - dat$mean_pre_exp)
  run <- function(m) {
    d <- dat[dat$measure == m, ]
    f <- .ir_flags(.ir_summary(d, m, flag_options = list(flag_group = "pool")))
    names(f) <- d$study_id
    f
  }
  md <- run("mdw"); g <- run("gw")
  expect_false(.ir_discordant(unlist(c(md, g))))
  # intervals of two independent groups, the implied correlation within the rounding of 0
  # (Meng 2025: -0.040, the printed interval leaving -0.085 to 0.004)
  for (st in c("Aranow 2021", "Elsehrawy 2025", "Meng 2025", "Li 2021", "Kimberlin 2024")) {
    expect_true(any(grepl(.ir_indep, md[[st]])), info = st)
    expect_false(any(grepl("not attainable", md[[st]])), info = st)
  }
  expect_true(any(grepl("(implied pre-post correlation 0.03)", md[["Li 2021"]], fixed = TRUE)))
  # paired intervals: no flag. A row alone has no pool to speak for it and says its
  # correlation, a row of a pool with a convention says nothing
  expect_identical(md[["Cetinarslan 2020"]], paste0(
    "[INFO] Interval of the within-group mean change reproduced from the pre/post SDs with a ",
    "pre-post correlation of 0.50"))
  expect_identical(md[["van der Vlis 2021"]], paste0(
    "[INFO] Interval of the within-group mean change reproduced from the pre/post SDs with a ",
    "pre-post correlation of 0.70"))
  expect_identical(md[["Rogala 2022"]], paste0(
    "[INFO] Pre-post correlation implied by this pool: 3 of 3 rows with an entered interval and ",
    "pre/post SDs agree on about 0.51 - r_pre_post = 0.51 reproduces the entered intervals ",
    "(within group 'md_r50b')"))
  expect_identical(md[["Qureshi 2023"]], character(0))
  expect_identical(md[["Kim 2019"]], character(0))
  # an effect entered without interval or standard error is not an estimate, and the row
  # says so, but it is still the value the review published: it is read against the means
  # of its row (0.96, 1.11 and 1.36 are the g of one study at 0.25, 0.50 and 0.75)
  bl <- grep("Blackford", names(g), value = TRUE)
  expect_length(bl, 3)
  for (st in bl) {
    expect_length(g[[st]], 2)
    expect_match(g[[st]][1], "^\\[INFO\\] Within-group SMD reproduced from the pre/post means and SDs with a pre-post correlation of 0\\.(26|50|75) \\(change-score standardizer, d_z\\)")
    # re-pinned on 2026-11-07 (Q6 of the audit of that day, mB-01): under gw the note names
    # the columns of a within-group d or g reported by the study
    expect_identical(g[[st]][2], paste0(
      "[INFO] Entered effect not used: 'user_es_crude' has neither a standard error nor a ",
      "confidence interval, so it gives no estimate (it is still read against the pre/post ",
      "means of its row) - enter a within-group d or g reported by the study in 'paired_d_exp' ",
      "or 'paired_g_exp' with 'paired_d_type'"))
  }
  # the Hedges' g of two groups of n with its standard error, in the five rows of one review
  for (st in c("Cantello 2007", "Carrette 2022", "Joo 2007", "Shon 2019", "Brighina 2006")) {
    expect_true(any(grepl(.ir_indep, g[[st]])), info = st)
    expect_false(any(grepl("CI overlap", g[[st]])), info = st)
  }
  expect_true(paste0(
    "[INFO] Standardizer implied by this pool: 5 of 5 rows with pre/post means and SDs are ",
    "reproduced with the pooled baseline and follow-up SD of two groups of n (Hedges' correction ",
    "on 2n - 2) and no pre-post correlation, the entered intervals being those of two ",
    "independent groups (5 of 5 rows) (within group 'g_two')") %in% g[["Cantello 2007"]])
})

test_that("nothing changes when the pre-post correlation is supplied in the sheet", {
  d <- .ir_gw(.ir_fig5)
  d$r_pre_post_exp <- 0.8
  f <- unlist(.ir_flags(.ir_summary(d, "gw")))
  expect_false(any(grepl("reproduced from the pre/post|not attainable|Implied pre-post|implied by this pool", f)))
  # the comparison at the supplied correlation is the cross-method one
  expect_true(any(grepl("Large min-max difference", f)))
  expect_true(any(grepl("Low CI overlap|Zero CI overlap", f)))
  # one row with its correlation, the others without
  d$r_pre_post_exp <- c(0.8, rep(NA, 7))
  f <- .ir_flags(.ir_summary(d, "gw"))
  expect_false(any(grepl("implied by this pool|reproduced from the pre/post", f[[1]])))
  expect_true(any(grepl("High dispersion|Large min-max", f[[1]])))
  expect_true(any(grepl("3 of 7 rows with pre/post means and SDs agree on about 0.70", f[[2]], fixed = TRUE)))
})

test_that("the check stands down when the correlation and the standardizer are both passed to convert_df()", {
  d <- .ir_gw(.ir_fig5, rows = c(1:4, 8))
  mine <- "reproduced from the pre/post|not attainable|Implied pre-post|implied by this pool|two independent groups"
  # both stated: the routes are computed under that convention and the cross-method checks
  # compare the entered effect with them
  both <- .ir_flags(.ir_summary(d, "gw", r_pre_post = 0.7, pre_post_to_smd = "morris_dz"))
  expect_false(any(grepl(mine, unlist(both))))
  for (i in 1:4) expect_identical(both[[i]], character(0))
  expect_true(any(grepl("Zero CI overlap", both[[5]])))
  # the default values, stated, are a convention like another
  dflt <- .ir_flags(.ir_summary(d, "gw", r_pre_post = 0.8, pre_post_to_smd = "bonett"))
  expect_false(any(grepl(mine, unlist(dflt))))
  expect_true(any(grepl("Large min-max difference|CI overlap", unlist(dflt))))
  # the correlation alone: the check stays, and its note no longer advises passing it
  r_only <- .ir_flags(.ir_summary(d, "gw", r_pre_post = 0.7))
  expect_identical(r_only[[1]], paste0(
    "[INFO] Pre-post correlation implied by this pool: 4 of 5 rows with pre/post means and SDs ",
    "agree on about 0.70 under the change-score standardizer - pre_post_to_smd = 'morris_dz' ",
    "reproduces the entered effects at that correlation"))
  expect_true(any(grepl("Implied pre-post correlation 0.09, against 0.70", r_only[[5]], fixed = TRUE)))
  # the standardizer alone: unchanged
  s_only <- .ir_flags(.ir_summary(d, "gw", pre_post_to_smd = "morris_dz"))
  expect_true(any(grepl("r_pre_post = 0.70 with pre_post_to_smd = 'morris_dz' reproduces the entered effects",
                        s_only[[1]], fixed = TRUE)))
  # mdw: the same rule for the note on the intervals
  m <- .ir_studies[1:4, ]
  m$user_es_original_measure_crude <- "mdw"
  m$user_es_crude <- c(-5.33, -5.54, -2.63, -4.22)
  m$user_ci_lo_crude <- c(-5.58, -6.05, -2.90, -4.77)
  m$user_ci_up_crude <- c(-5.08, -5.03, -2.36, -3.67)
  expect_identical(.ir_flags(.ir_summary(m, "mdw", r_pre_post = 0.7))[[1]], paste0(
    "[INFO] Pre-post correlation implied by this pool: 3 of 4 rows with an entered interval ",
    "and pre/post SDs agree on about 0.70"))
})

test_that("the cross-method checks keep what is theirs: a third route, the direction, the options", {
  # A mean change and its SD beside the pre/post means: three routes. The SD of the change
  # (0.80) is the one a correlation of 0.70 gives from the two SDs, so the row states its
  # own correlation, the entered effect is the change-score d of that SD, and nothing is
  # left between the three routes (the deviation from their median used to be reported:
  # it measured the default correlation, 0.8, against the row's 0.70).
  d <- .ir_gw(.ir_fig5, rows = 1)
  d$mean_change_exp <- -5.33
  d$mean_change_sd_exp <- 0.80
  s <- .ir_summary(d, "gw")
  expect_identical(s$n_estimations_crude, 3)
  f <- .ir_flags(s)[[1]]
  expect_false(.ir_alarm(f))
  expect_true(any(grepl("reproduced from the row's own change statistic (the SD of the change, change-score standardizer, d_z), pre-post correlation of the row 0.70",
                        f, fixed = TRUE)))
  expect_true(any(grepl("Pre-post correlation of this row from its own data: 0.70", f, fixed = TRUE)))
  # A third route that the row's own data do not account for stays theirs: an SD of the
  # change that no correlation gives from these SDs is reported for that, and the entered
  # effect, which is not the d of that SD, against the means as before.
  d$mean_change_sd_exp <- 3.9
  f <- .ir_flags(.ir_summary(d, "gw"))[[1]]
  expect_true(any(grepl("^\\[DISCORDANT\\] Change statistic not compatible with the pre/post SDs of this row", f)))
  expect_true(any(grepl("pre-post correlation of 0.70", f, fixed = TRUE)))
  # an entered effect of the opposite sign is still a direction disagreement
  d <- .ir_gw(.ir_fig5, rows = 1:4)
  d$user_es_crude <- -d$user_es_crude
  ci <- d$user_ci_lo_crude; d$user_ci_lo_crude <- -d$user_ci_up_crude; d$user_ci_up_crude <- -ci
  f <- .ir_flags(.ir_summary(d, "gw"))
  expect_true(all(vapply(f, function(x) any(grepl("Direction disagreement", x)), logical(1))))
  expect_true(any(grepl("4 of 4 rows with pre/post means and SDs agree on about 0.70", f[[1]], fixed = TRUE)))
  # a narrower admitted range makes 0.70 implausible. Since lot 2 of 2.0.3 a row's d_z is
  # read in the band of r_row_range, and r_implied_range bounds d_rm and the pool's
  # convention: narrowing r_implied_range alone leaves this d_z at 0.70 reproduced
  d <- .ir_gw(.ir_fig5, rows = 1)
  f <- .ir_flags(.ir_summary(d, "gw", flag_options = list(r_implied_range = c(0, 0.3))))[[1]]
  expect_match(f, "reproduced .* correlation of 0\\.70 \\(change-score standardizer, d_z\\)")
  f <- .ir_flags(.ir_summary(d, "gw", flag_options = list(r_implied_range = c(0, 0.3),
                                                          r_row_range = c(0, 0.3))))[[1]]
  expect_match(f, paste0("not attainable .* d_z at any pre-post correlation from -0\\.468 to 0\\.674 .* ",
                         "d_rm at any correlation in \\[0, 0\\.3\\] .* \\(implied correlation 0\\.70\\)"))
  # the range is a pair of correlations: anything else is refused with a warning
  expect_warning(
    suppressMessages(summary(convert_df(d, measure = "gw", verbose = FALSE),
                             flag_options = list(r_implied_range = 0.9))),
    "'r_implied_range' takes two increasing correlations between -1 and 1")
  # the route view repeats the verdict on the routes of a comparison, and counts comparisons
  rv <- suppressWarnings(suppressMessages(summary(convert_df(
    .ir_gw(.ir_fig4c), measure = "gw", verbose = FALSE, main_es = FALSE))))
  expect_identical(nrow(rv), 16L)
  expect_identical(sum(grepl("4 of 8 rows", rv$flags)), 2L)
  expect_identical(sum(grepl("for the 4 other rows of this pool", rv$flags)), 2L)
})

test_that("rows the check cannot read are left to the cross-method checks", {
  # no SD at follow-up at all: no pre/post route, nothing to compare
  d <- .ir_gw(.ir_fig4c, rows = 1)
  d$mean_sd_exp <- NA
  expect_identical(.ir_flags(.ir_summary(d, "gw"))[[1]], character(0))
  # an entered effect without interval or SE is not an estimate (the row says so); it is
  # read against the means all the same
  d <- .ir_gw(.ir_fig4c, rows = 1)
  d$user_ci_lo_crude <- d$user_ci_up_crude <- NA
  s <- .ir_summary(d, "gw")
  expect_identical(s$info_used_crude, "means_sd_pre_post_single_group")
  f <- .ir_flags(s)[[1]]
  expect_true(any(grepl("reproduced from the pre/post means and SDs with a pre-post correlation of 0.50", f, fixed = TRUE)))
  expect_true(any(grepl("^\\[INFO\\] Entered effect not used: 'user_es_crude' has neither", f)))
  expect_false(.ir_alarm(f))
  # a between-group SMD is not concerned
  b <- data.frame(study_id = "two groups", n_exp = 40, n_nexp = 40, mean_pre_exp = 20, mean_exp = 14,
                  mean_pre_sd_exp = 5, mean_sd_exp = 6, mean_pre_nexp = 21, mean_nexp = 19,
                  mean_pre_sd_nexp = 5.5, mean_sd_nexp = 6.2, user_es_original_measure_crude = "g",
                  user_es_crude = -0.9, user_ci_lo_crude = -1.4, user_ci_up_crude = -0.4)
  expect_false(any(grepl("reproduced from the pre/post|not attainable",
                         .ir_summary(b, "g")$flags_crude)))
})

test_that("an object built before these options existed gives the same verdicts", {
  obj <- suppressMessages(convert_df(.ir_gw(.ir_fig4c), measure = "gw", verbose = FALSE))
  ref <- suppressWarnings(suppressMessages(summary(obj)))$flags_crude
  fo <- attr(obj, "flag_options")
  attr(obj, "flag_options") <- fo[setdiff(names(fo), c("smd_within_max", "r_implied_range",
                                                        "r_implied_tolerance", "se_route_ratio_max",
                                                        "overlap_min_diff_smd"))]
  # without the per-arm record of which correlations were assumed, the row-level one is
  # read, and without the record of what the call stated, nothing is taken as stated
  attr(obj, "r_defaulted_exp") <- NULL
  attr(obj, "pre_post_explicit") <- NULL
  expect_identical(suppressWarnings(suppressMessages(summary(obj)))$flags_crude, ref)
})
