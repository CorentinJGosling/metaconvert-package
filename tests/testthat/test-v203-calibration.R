# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN.
skip_on_cran()

## The calibration lot of 2.0.3 (the calibration of metaDETECT on the EBIACT umbrella review, decided by the maintainer
## on 2026-12-12; audit/2026-12-08-v203-cran/lot_cal, R/internal_flags_pools.R). Three checks between the rows of a pool:
##   A  the sign convention of a pool (d, g): an entered value a means route of its row gives back with the opposite
##      sign, or with its own sign under the SD of the changes only, as most values of its pool that a method gives
##      back, keeps no [DISCORDANT] message and gets a note;
##   D  the 2x2 tables without events: no SE outlier for a log ratio entered without counts whose SE no table with an
##      event and a non-event in each group reaches (D2), no "Implausibly large SE" for the effect and SE of a table
##      without any event at the row's sizes (F2);
##   M  the minority sign of a pool at two levels.
## Synthetic cards only. The detection blocks fail on 746789e (lot_cal/copy_pre, lot_cal/proof_pre.txt); the blocks
## named "guard" are specificity pins that pass on both trees and fail on the mutant of their rule (lot_cal/mutations.txt).

.cal_run <- function(d, measure, ..., fo = NULL) {
  w <- character(0)
  res <- withCallingHandlers(suppressMessages(convert_df(d, measure = measure, verbose = FALSE, ...)),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  s <- withCallingHandlers(suppressMessages(summary(res, flags = TRUE, flag_options = fo)),
                           warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  col <- if ("flags_crude" %in% names(s)) "flags_crude" else "flags"
  list(s = s, warn = w, fl = .cal_split(s[[col]]),
       fl_adj = if ("flags_adjusted" %in% names(s)) .cal_split(s$flags_adjusted) else NULL)
}
.cal_split <- function(x) lapply(strsplit(ifelse(is.na(x), "", x), "; ", fixed = TRUE), function(f) f[nzchar(f)])
.cal_has <- function(msgs, pattern) any(grepl(pattern, msgs))
.cal_disc <- function(msgs) any(startsWith(msgs, "[DISCORDANT]"))

# Rows of two groups with pre/post means, endpoint means and mean changes. The entered g is the g of the changes under
# the SD of the changes (pooled over the groups, or of each group with own = TRUE), times `sg`: -1 is a review that
# prints an improvement on a "higher is worse" score as positive
.cal_a <- function(k, sg = -1, own = FALSE, chg_sd = 4, seed = 1) {
  set.seed(seed)
  d <- data.frame(study_id = paste0("s", seed, "_", seq_len(k)), n_exp = 30 + 0:(k - 1) * 3,
                  n_nexp = 31 + 0:(k - 1) * 2,
                  mean_pre_exp = 20, mean_pre_sd_exp = 5, mean_pre_nexp = 20.5, mean_pre_sd_nexp = 5.2,
                  mean_exp = round(15 + rnorm(k, 0, 0.5), 1), mean_sd_exp = 5.1,
                  mean_nexp = round(19 + rnorm(k, 0, 0.5), 1), mean_sd_nexp = 5.3)
  d$mean_change_exp <- d$mean_exp - d$mean_pre_exp
  d$mean_change_nexp <- d$mean_nexp - d$mean_pre_nexp
  d$mean_change_sd_exp <- chg_sd
  d$mean_change_sd_nexp <- chg_sd * 1.4
  z <- es_from_mean_change_sd(mean_change_exp = d$mean_change_exp, mean_change_sd_exp = d$mean_change_sd_exp,
                              mean_change_nexp = d$mean_change_nexp, mean_change_sd_nexp = d$mean_change_sd_nexp,
                              n_exp = d$n_exp, n_nexp = d$n_nexp, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8,
                              pre_post_to_smd = "morris_dz", pool_sd = !own)
  d$user_es_crude <- round(sg * z$g, 2)
  d$user_ci_lo_crude <- round(sg * z$g - 1.96 * z$g_se, 2)
  d$user_ci_up_crude <- round(sg * z$g + 1.96 * z$g_se, 2)
  d$user_es_original_measure_crude <- "g"
  d
}
.cal_note_opp <- "^\\[INFO\\] Sign convention of the pool: the entered value is given back with the opposite sign by "
.cal_note_own <- "^\\[INFO\\] Sign convention of the pool: the entered value is given back with its own sign by "

# A pool of six d of two groups, one of the other sign
.cal_m <- function(neg = -0.7, k_pos = 5, n = 50) {
  data.frame(study_id = paste0("m", seq_len(k_pos + 1)),
             cohen_d = c(rep_len(c(0.5, 0.45, 0.6, 0.55, 0.4), k_pos), neg), n_exp = n, n_nexp = n)
}
.cal_m_pat <- "^\\[(UNUSUAL|INFO)\\] Sign opposite to most of the pool"

# A table without any event (0.5 in every cell): log OR and SE fixed by the group sizes
.cal_zero <- function(n1, n2) {
  list(lor = log((n2 + 0.5) / (n1 + 0.5)), se = sqrt(4 + 1 / (n1 + 0.5) + 1 / (n2 + 0.5)))
}

test_that("A: an entered value the SD of the changes gives back with the opposite sign, as most of its pool, loses its comparison of methods and gets a note", {
  for (m in c("g", "d")) {
    r <- .cal_run(.cal_a(4), m)
    for (i in 1:4) {
      expect_false(.cal_disc(r$fl[[i]]), info = paste(m, i))
      expect_true(.cal_has(r$fl[[i]], .cal_note_opp), info = paste(m, i))
      expect_true(.cal_has(r$fl[[i]], "The methods of this row are not compared$"), info = paste(m, i))
    }
  }
  # under the SD of the changes of each group: the reading is named
  r <- .cal_run(.cal_a(4, own = TRUE), "g")
  for (i in 1:4) {
    expect_false(.cal_disc(r$fl[[i]]), info = paste(i))
    expect_true(.cal_has(r$fl[[i]], paste0(.cal_note_opp, "mean_change_sd under the SD of the changes of each group ",
                                           "\\(pre_post_to_smd = 'morris_dz', pool_sd = FALSE\\)")), info = paste(i))
  }
  # the switch: the [DISCORDANT] messages come back, and the option is read without a warning
  r0 <- .cal_run(.cal_a(4), "g", fo = list(sign_convention = FALSE))
  expect_length(r0$warn, 0)
  for (i in 1:4) {
    expect_true(.cal_has(r0$fl[[i]], "^\\[DISCORDANT\\] Direction disagreement"), info = paste(i))
    expect_false(.cal_has(r0$fl[[i]], "Sign convention of the pool"), info = paste(i))
  }
})

test_that("A: an entered value given back with its own sign under the SD of the changes only is a convention too", {
  r <- .cal_run(.cal_a(4, sg = 1, chg_sd = 1.5), "g")
  for (i in 1:4) {
    expect_true(.cal_has(r$fl[[i]], paste0(.cal_note_own, "mean_change_sd under the SD of the changes pooled over ",
                                           "the two groups \\(pre_post_to_smd = 'morris_dz', pool_sd = TRUE\\) only")),
                info = paste(i))
  }
  r <- .cal_run(.cal_a(4, sg = 1, own = TRUE, chg_sd = 1.5), "g")
  for (i in 1:4) {
    expect_true(.cal_has(r$fl[[i]], paste0(.cal_note_own, "mean_change_sd under the SD of the changes of each group")),
                info = paste(i))
  }
  # alone in its pool (the other rows enter no value): a single row signed +1 gives the pool its sign
  d1 <- .cal_a(3, seed = 11)
  d1[1, ] <- .cal_a(1, sg = 1, chg_sd = 1.5, seed = 11)[1, ]
  d1$user_es_crude[2:3] <- NA; d1$user_ci_lo_crude[2:3] <- NA; d1$user_ci_up_crude[2:3] <- NA
  r <- .cal_run(d1, "g")
  expect_true(.cal_has(r$fl[[1]], .cal_note_own))
})

test_that("A: the sign of the pool decides, pool by pool", {
  # pool a: three rows given back with the opposite sign (accepted). Pool b: one such row, and two rows whose entered value
  # is the endpoint g (the route of the call gives it back with its sign: no sign as a row, but +1 in the sign of the
  # pool since qA-01), so the pool has two rows of +1 and one of -1, and its sign is +1: the row -1 keeps its [DISCORDANT]
  b <- .cal_a(3, seed = 2)
  e <- es_from_means_sd(mean_exp = b$mean_exp, mean_sd_exp = b$mean_sd_exp, mean_nexp = b$mean_nexp,
                        mean_sd_nexp = b$mean_sd_nexp, n_exp = b$n_exp, n_nexp = b$n_nexp)
  b$user_es_crude[2:3] <- round(e$g[2:3], 2)
  b$user_ci_lo_crude[2:3] <- round(e$g[2:3] - 1.96 * e$g_se[2:3], 2)
  b$user_ci_up_crude[2:3] <- round(e$g[2:3] + 1.96 * e$g_se[2:3], 2)
  ab <- rbind(transform(.cal_a(3), pool = "a"), transform(b, pool = "b"))
  r <- .cal_run(ab, "g", flag_options = list(flag_group = "pool"))
  for (i in 1:3) {
    expect_false(.cal_disc(r$fl[[i]]), info = paste(i))
    expect_true(.cal_has(r$fl[[i]], paste0(.cal_note_opp, ".*not compared \\(within group 'a'\\)$")), info = paste(i))
  }
  expect_true(.cal_disc(r$fl[[4]]))
  expect_false(.cal_has(r$fl[[4]], "Sign convention of the pool"))
  # a pool of sign +1: its rows signed +1 are accepted, a row signed -1 keeps its [DISCORDANT]
  p1 <- .cal_a(4, sg = 1, chg_sd = 2, seed = 3)
  m1 <- .cal_a(1, sg = -1, chg_sd = 2, seed = 4)
  r <- .cal_run(rbind(p1, m1), "g")
  for (i in 1:4) expect_true(.cal_has(r$fl[[i]], .cal_note_own), info = paste(i))
  expect_true(.cal_disc(r$fl[[5]]))
  expect_false(.cal_has(r$fl[[5]], "Sign convention of the pool"))
  # pool c: one row +1 and one row -1, a pool of sign 0: the row +1 is accepted, the row -1 is not. Pool d: three rows -1
  # and one row +1, a pool of sign -1: the row +1 is not accepted
  pc <- rbind(.cal_a(1, sg = 1, chg_sd = 1.5, seed = 5), .cal_a(1, sg = -1, seed = 6))
  pd <- rbind(.cal_a(3, seed = 7), .cal_a(1, sg = 1, chg_sd = 1.5, seed = 8))
  r <- .cal_run(rbind(transform(pc, pool = "c"), transform(pd, pool = "d")), "g",
                flag_options = list(flag_group = "pool"))
  expect_true(.cal_has(r$fl[[1]], .cal_note_own))
  expect_true(.cal_disc(r$fl[[2]]))
  expect_false(.cal_has(r$fl[[2]], "Sign convention of the pool"))
  for (i in 3:5) expect_true(.cal_has(r$fl[[i]], .cal_note_opp), info = paste(i))
  expect_false(.cal_has(r$fl[[6]], "Sign convention of the pool"))
})

test_that("A: a value within the tolerance of 0 takes no sign", {
  # row 4: an entered g of 0.01 beside a difference of the changes of -0.1, whose g is about -0.02. Its distance to minus
  # that g is below 0.02, but a value that small is given back with either sign
  d <- .cal_a(4, seed = 9)
  d$mean_change_exp[4] <- -2; d$mean_change_nexp[4] <- -1.9
  d$mean_exp[4] <- d$mean_pre_exp[4] - 2; d$mean_nexp[4] <- d$mean_pre_nexp[4] - 1.9
  d$user_es_crude[4] <- 0.01; d$user_ci_lo_crude[4] <- -0.45; d$user_ci_up_crude[4] <- 0.47
  r <- .cal_run(d, "g")
  for (i in 1:3) expect_true(.cal_has(r$fl[[i]], .cal_note_opp), info = paste(i))
  expect_false(.cal_has(r$fl[[4]], "Sign convention of the pool"))
})

test_that("A: every layout (long, unsplit, the route view), and only in the crude scope", {
  for (args in list(list(format_adjusted = "long"), list(split_adjusted = FALSE), list(main_es = FALSE))) {
    r <- do.call(.cal_run, c(list(.cal_a(4), "g"), args))
    expect_true(all(vapply(r$fl, function(f) .cal_has(f, .cal_note_opp) && !.cal_disc(f), logical(1))),
                info = paste(names(args)))
  }
  # the adjusted scope of the wide layout reads no entered crude value
  r <- .cal_run(.cal_a(4), "g")
  expect_false(any(vapply(r$fl_adj, function(f) .cal_has(f, "Sign convention"), logical(1))))
  # not under md: the entered md is minus the difference of the mean changes, and its rows keep their [DISCORDANT]
  dmd <- .cal_a(4, seed = 10)
  dmd$user_es_crude <- -(dmd$mean_change_exp - dmd$mean_change_nexp)
  dmd$user_ci_lo_crude <- dmd$user_es_crude - 2.5
  dmd$user_ci_up_crude <- dmd$user_es_crude + 2.5
  dmd$user_es_original_measure_crude <- "md"
  r <- .cal_run(dmd, "md")
  for (i in 1:4) {
    expect_true(.cal_disc(r$fl[[i]]), info = paste(i))
    expect_false(.cal_has(r$fl[[i]], "Sign convention"), info = paste(i))
  }
})

test_that("guard A: a value the route of the call gives back with its sign is no convention (an SE entered as an SD)", {
  # The review computed its g from SEs entered as SDs, which means_sd reads in the same way: the value is given back by the
  # route of the call, and only the comparison of the methods shows the error (Dionne-Odom 2020 of validation set no. 1).
  # The other rows of the pool have no entered value, so the pool would take the sign of this row alone.
  d <- .cal_a(4)
  d$user_es_crude[2:4] <- NA; d$user_ci_lo_crude[2:4] <- NA; d$user_ci_up_crude[2:4] <- NA
  se_e <- round(5.1 / sqrt(d$n_exp[1]), 2); se_n <- round(5.3 / sqrt(d$n_nexp[1]), 2)
  d$mean_sd_exp[1] <- se_e; d$mean_sd_nexp[1] <- se_n
  d$mean_se_exp <- c(se_e, NA, NA, NA); d$mean_se_nexp <- c(se_n, NA, NA, NA)
  g1 <- es_from_means_sd(mean_exp = d$mean_exp[1], mean_sd_exp = se_e, mean_nexp = d$mean_nexp[1],
                         mean_sd_nexp = se_n, n_exp = d$n_exp[1], n_nexp = d$n_nexp[1])
  d$user_es_crude[1] <- round(g1$g, 2)
  d$user_ci_lo_crude[1] <- round(g1$g - 1.96 * g1$g_se, 2)
  d$user_ci_up_crude[1] <- round(g1$g + 1.96 * g1$g_se, 2)
  r <- .cal_run(d, "g")
  expect_true(.cal_has(r$fl[[1]], "^\\[DISCORDANT\\] Zero CI overlap between two endpoint estimates - means_sd and means_se"))
  expect_false(.cal_has(r$fl[[1]], "Sign convention"))
})

test_that("A: an accepted row loses the [DISCORDANT] messages that compare methods, not the checks of its own values", {
  # the maintainer's answer of 2026-12-13: a sign convention explains why the entered value and a method differ, not a
  # mean change that is not the difference of its pre/post means. The entered g is the g of the changes under the SD of the
  # changes pooled over the groups (sign +1, alone in its pool), while the change of the exposed group is 16 for pre/post
  # means that give 8
  d <- data.frame(study_id = "s1", n_exp = 40, n_nexp = 40,
                  mean_pre_exp = 50, mean_pre_sd_exp = 10, mean_exp = 58, mean_sd_exp = 10,
                  mean_pre_nexp = 50, mean_pre_sd_nexp = 10, mean_nexp = 50, mean_sd_nexp = 10,
                  mean_change_exp = 16, mean_change_sd_exp = 8, mean_change_nexp = 0, mean_change_sd_nexp = 8)
  z <- es_from_mean_change_sd(mean_change_exp = 16, mean_change_sd_exp = 8, mean_change_nexp = 0, mean_change_sd_nexp = 8,
                              n_exp = 40, n_nexp = 40, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8,
                              pre_post_to_smd = "morris_dz", pool_sd = TRUE)
  d$user_es_crude <- round(z$g, 2)
  d$user_ci_lo_crude <- round(z$g - 1.96 * z$g_se, 2)
  d$user_ci_up_crude <- round(z$g + 1.96 * z$g_se, 2)
  d$user_es_original_measure_crude <- "g"
  r <- .cal_run(d, "g")
  expect_true(.cal_has(r$fl[[1]], .cal_note_own))
  expect_true(.cal_has(r$fl[[1]], "^\\[DISCORDANT\\] Mean change differs from the pre/post means: 16 against 8 \\(exposed group\\)"))
  # the list of the messages an accepted row loses, by their opening
  lost <- c("[DISCORDANT] High dispersion across the estimates of this row",
            "[DISCORDANT] Zero CI overlap between two endpoint estimates - means_sd and means_se",
            "[DISCORDANT] Low CI overlap between the entered value and an endpoint estimate: 12%",
            "[DISCORDANT] Large min-max difference: 0.8",
            "[DISCORDANT] Large difference between two change estimates: 0.8",
            "[DISCORDANT] Direction disagreement: min ES = -0.48, max ES = 0.425",
            "[DISCORDANT] Precision disagreement between estimates: SE = 0.3 (means_sd) vs 0.1 (means_se)",
            "[DISCORDANT] Endpoint and change estimates differ beyond chance: g = 0.2 and 0.9",
            "[DISCORDANT] Estimates from the means and from the medians differ beyond chance: g = 0.2 and 0.9",
            "[DISCORDANT] An endpoint estimate from medians and a change estimate differ beyond chance: g = 0.2 and 0.9")
  kept <- c("[DISCORDANT] CI width inconsistent with SE: expected 0.784, actual 0.400",
            "[DISCORDANT] Change statistic not compatible with the pre/post SDs of the two groups: 0.3",
            "[DISCORDANT] Mean change differs from the pre/post means: 16 against 8 (exposed group)",
            "[UNUSUAL] Endpoint and change estimates differ beyond chance: g = 0.2 and 0.9",
            "[INFO] Default r_pre_post = 0.8 used")
  for (m in lost) expect_true(.sign_convention_dropped(m), info = m)
  for (m in kept) expect_false(.sign_convention_dropped(m), info = m)
})

test_that("A: the sign of the pool counts every value a method gives back, so two or three sign errors are no convention", {
  # qA-01 of the verification of 2026-12-13 (audit/2026-12-13-verif-cal/cards/qA01_pool_sign.R): 8 rows of endpoint means
  # whose entered g is the g the review computed from those means, which the route of the call gives back with its own
  # sign, and the last one, two or three rows entered with the wrong sign. The correct rows count +1 in the sign of the
  # pool, as in the prototype (42_convention.R, signe_pool()), so the errors are not accepted and keep their messages. On
  # 4ed9e64 the sign of the pool was read on the signed rows alone, that is on the sign errors, and two or three of them
  # were accepted as a convention
  mk <- function(k_err, k = 8) {
    set.seed(1)
    m_n <- round(rnorm(k, 20, 1), 2); sd_e <- round(runif(k, 9, 11), 2); sd_n <- round(runif(k, 9, 11), 2)
    m_e <- round(m_n + 5 + rnorm(k, 0, 1), 2)
    x <- data.frame(study_id = paste0("s", seq_len(k)), n_exp = 40, n_nexp = 40, mean_exp = m_e, mean_sd_exp = sd_e,
                    mean_nexp = m_n, mean_sd_nexp = sd_n)
    e <- es_from_means_sd(mean_exp = m_e, mean_sd_exp = sd_e, mean_nexp = m_n, mean_sd_nexp = sd_n,
                          n_exp = x$n_exp, n_nexp = x$n_nexp)
    x$user_es_crude <- round(e$g, 2)
    x$user_se_crude <- round(e$g_se, 2)
    x$user_es_original_measure_crude <- "g"
    err <- seq_len(k_err) + (k - k_err)
    x$user_es_crude[err] <- -x$user_es_crude[err]
    x
  }
  expect_equal(mk(2)$user_es_crude, c(0.49, 0.57, 0.61, 0.54, 0.54, 0.60, -0.50, -0.31))
  for (k_err in 1:3) {
    r <- .cal_run(mk(k_err), "g")
    err <- seq_len(k_err) + (8 - k_err)
    for (i in seq_len(8)) expect_false(.cal_has(r$fl[[i]], "Sign convention of the pool"), info = paste(k_err, i))
    for (i in err) {
      expect_true(.cal_has(r$fl[[i]], "^\\[DISCORDANT\\] Direction disagreement: min ES = -0\\.[0-9]+, max ES = 0\\.[0-9]+ - check group labeling - min: user_input_crude, max: means_sd$"),
                  info = paste(k_err, i))
      # the check of an entered SMD against its means says it in place of the overlap of the two intervals
      expect_true(.cal_has(r$fl[[i]], "^\\[DISCORDANT\\] Entered SMD that the means do not give: .* The sign is the opposite one$"),
                  info = paste(k_err, i))
    }
    for (i in setdiff(seq_len(8), err)) expect_false(.cal_disc(r$fl[[i]]), info = paste(k_err, i))
  }
})

test_that("D: no SE outlier for a log ratio entered without counts whose SE no full table reaches", {
  # the largest SE of a table with an event and a non-event in each group: sqrt(2 + 1/29 + 1/31) = 1.437 for the log OR at
  # 30 and 32, sqrt(2 - 1/30 - 1/32) = 1.391 for the log RR. Row 1 is above it
  d <- data.frame(study_id = paste0("s", 1:6), or = c(0.2, 1.5, 1.6, 1.4, 1.7, 1.55),
                  or_ci_lo = c(0.008, 1.1, 1.15, 1.0, 1.2, 1.1), or_ci_up = c(5.1, 2.05, 2.2, 1.95, 2.4, 2.2),
                  n_exp = c(30, 80, 90, 70, 85, 75), n_nexp = c(32, 80, 90, 70, 85, 75))
  r <- .cal_run(d, "or")
  expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] ES outlier"))
  expect_false(.cal_has(r$fl[[1]], "SE outlier"))
  names(d) <- sub("^or", "rr", names(d))
  d$rr_ci_lo[1] <- 0.01; d$rr_ci_up[1] <- 4
  r <- .cal_run(d, "rr")
  expect_false(.cal_has(r$fl[[1]], "SE outlier"))
  # without the group sizes the largest SE is sqrt(2)
  d$n_exp <- NULL; d$n_nexp <- NULL; d$n_sample <- c(62, 160, 180, 140, 170, 150)
  r <- .cal_run(d, "rr")
  expect_false(.cal_has(r$fl[[1]], "SE outlier"))
  # a log RR of SE 1.40 at 40 and 40: above sqrt(2 - 1/40 - 1/40) = 1.396, below sqrt(2) = 1.414
  dr <- data.frame(study_id = paste0("s", 1:6), rr = c(0.2, 1.5, 1.6, 1.4, 1.7, 1.55),
                   rr_ci_lo = c(0.2 * exp(-qnorm(0.975) * 1.40), 1.1, 1.15, 1.0, 1.2, 1.1),
                   rr_ci_up = c(0.2 * exp(qnorm(0.975) * 1.40), 2.05, 2.2, 1.95, 2.4, 2.2),
                   n_exp = c(40, 80, 90, 70, 85, 75), n_nexp = c(40, 80, 90, 70, 85, 75))
  r <- .cal_run(dr, "rr")
  expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] ES outlier"))
  expect_false(.cal_has(r$fl[[1]], "SE outlier"))
  # the ratio method: five identical rows (an interquartile range of 0) and one SE of 1.647 at 300 and 300
  dq <- data.frame(study_id = paste0("s", 1:6), or = c(0.2, 1.5, 1.5, 1.5, 1.5, 1.5),
                   or_ci_lo = c(0.008, 1.1, 1.1, 1.1, 1.1, 1.1), or_ci_up = c(5.1, 2.05, 2.05, 2.05, 2.05, 2.05),
                   n_exp = c(300, 80, 80, 80, 80, 80), n_nexp = c(300, 80, 80, 80, 80, 80))
  r <- .cal_run(dq, "or")
  expect_false(.cal_has(r$fl[[1]], "SE outlier"))
})

test_that("guard D: an SE below the largest of a full table, or a row that gives its counts, keeps its SE outlier", {
  # a log OR of SE 1.45 at 10 and 12: below sqrt(2 + 1/9 + 1/11) = 1.484, above sqrt(2) = 1.414
  d <- data.frame(study_id = paste0("s", 1:6), or = c(0.2, 1.5, 1.6, 1.4, 1.7, 1.55),
                  or_ci_lo = c(0.01167, 1.1, 1.15, 1.0, 1.2, 1.1), or_ci_up = c(3.4295, 2.05, 2.2, 1.95, 2.4, 2.2),
                  n_exp = c(10, 80, 90, 70, 85, 75), n_nexp = c(12, 80, 90, 70, 85, 75))
  r <- .cal_run(d, "or")
  expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] SE outlier"))
  d2 <- d
  d2$n_exp[1] <- 30; d2$n_nexp[1] <- 32
  d2$or_ci_lo[1] <- 0.008; d2$or_ci_up[1] <- 5.1
  d2$n_cases_exp <- c(1, NA, NA, NA, NA, NA)
  r <- .cal_run(d2, "or")
  expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] SE outlier"))
})

test_that("D: the effect and SE of a table without any event get no \"Implausibly large SE\" (log OR, g, d)", {
  n1 <- 200; n2 <- 30
  z <- .cal_zero(n1, n2)
  d <- data.frame(study_id = paste0("s", 1:6), user_es_crude = c(exp(z$lor), 5, 4.8, 5.2, 4.9, 5.1),
                  user_se_crude = c(z$se, 0.2, 0.21, 0.19, 0.2, 0.22), user_es_original_measure_crude = "or",
                  n_exp = c(n1, 100, 110, 90, 100, 95), n_nexp = c(n2, 100, 110, 90, 100, 95))
  r <- .cal_run(d, "or")
  expect_false(.cal_has(r$fl[[1]], "Implausibly large SE"))
  k <- sqrt(3) / pi
  J <- 1 - 3 / (4 * (n1 + n2) - 9)
  for (v in list(list(m = "g", es = z$lor * k * J, se = z$se * k * J), list(m = "g", es = z$lor * k * J, se = z$se * k),
                 list(m = "d", es = z$lor * k, se = z$se * k))) {
    dg <- data.frame(study_id = paste0("s", 1:6), user_es_crude = c(v$es, 0.9, 0.85, 0.95, 0.88, 0.92),
                     user_se_crude = c(v$se, 0.2, 0.21, 0.19, 0.2, 0.22), user_es_original_measure_crude = v$m,
                     n_exp = c(n1, 100, 110, 90, 100, 95), n_nexp = c(n2, 100, 110, 90, 100, 95))
    r <- .cal_run(dg, v$m)
    expect_false(.cal_has(r$fl[[1]], "Implausibly large SE"), info = v$m)
    expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] ES outlier"), info = v$m)
  }
  # the OR printed to 2 decimals and its interval to 3 significant digits
  dp <- data.frame(study_id = paste0("s", 1:6), user_es_crude = c(0.15, 5, 4.8, 5.2, 4.9, 5.1),
                   user_ci_lo_crude = c(signif(exp(z$lor - 1.96 * z$se), 3), 3.4, 3.2, 3.6, 3.3, 3.4),
                   user_ci_up_crude = c(signif(exp(z$lor + 1.96 * z$se), 3), 7.4, 7.1, 7.5, 7.3, 7.6),
                   user_es_original_measure_crude = "or",
                   n_exp = c(n1, 100, 110, 90, 100, 95), n_nexp = c(n2, 100, 110, 90, 100, 95))
  r <- .cal_run(dp, "or")
  expect_false(.cal_has(r$fl[[1]], "Implausibly large SE"))
  # a g of a trial of 13 and 11, with Hedges' J (0.966): the J of the SE matters at that size
  k3 <- sqrt(3) / pi; J3 <- 1 - 3 / (4 * 24 - 9); z3 <- .cal_zero(13, 11)
  ds <- data.frame(study_id = paste0("s", 1:6), user_es_crude = c(z3$lor * k3 * J3, 0.9, 0.85, 0.95, 0.88, 0.92),
                   user_se_crude = c(z3$se * k3 * J3, 0.2, 0.21, 0.19, 0.2, 0.22), user_es_original_measure_crude = "g",
                   n_exp = c(13, 100, 110, 90, 100, 95), n_nexp = c(11, 100, 110, 90, 100, 95))
  r <- .cal_run(ds, "g")
  expect_false(.cal_has(r$fl[[1]], "Implausibly large SE"))
  # an interval built on t (n1 + n2 - 2 degrees of freedom) is read as the table's: at 25 and 15 its SE is 1.031 times
  # the table's
  z2 <- .cal_zero(25, 15)
  dt <- d
  dt$user_es_crude[1] <- exp(z2$lor); dt$n_exp[1] <- 25; dt$n_nexp[1] <- 15
  dt$user_se_crude[1] <- z2$se * qt(0.975, 38) / qnorm(0.975)
  r <- .cal_run(dt, "or")
  expect_false(.cal_has(r$fl[[1]], "Implausibly large SE"))
})

test_that("guard D: a table with one empty cell keeps the \"Implausibly large SE\" of F2", {
  # 0 of 40 against 6 of 40, 0.5 in every cell, as a g by the Cox transform
  lor1 <- log(0.5 * 34.5 / (40.5 * 6.5)); se1 <- sqrt(1 / 0.5 + 1 / 40.5 + 1 / 6.5 + 1 / 34.5)
  k <- sqrt(3) / pi
  d <- data.frame(study_id = paste0("s", 1:5), user_es_crude = c(lor1 * k, 0.9, 0.85, 0.95, 0.88),
                  user_se_crude = c(se1 * k, 0.2, 0.21, 0.19, 0.2), user_es_original_measure_crude = "g",
                  n_exp = c(40, 100, 110, 90, 100), n_nexp = c(40, 100, 110, 90, 100))
  r <- .cal_run(d, "g")
  expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] Implausibly large SE"))
  # and an effect of a table without any event beside an SE that is not the table's keeps it too
  z <- .cal_zero(200, 30)
  d2 <- d
  d2$user_es_crude[1] <- z$lor * k; d2$user_se_crude[1] <- z$se * k * 1.3
  d2$n_exp[1] <- 200; d2$n_nexp[1] <- 30
  r <- .cal_run(d2, "g")
  expect_true(.cal_has(r$fl[[1]], "^\\[UNUSUAL\\] Implausibly large SE"))
})

test_that("M: a row of the minority sign that agrees better with the pool reversed is flagged where reversing it changes the conclusion", {
  r <- .cal_run(.cal_m(), "g")
  expect_true(.cal_has(r$fl[[6]], paste0("^\\[UNUSUAL\\] Sign opposite to most of the pool: g = -0.695, while 5 of the 6 rows ",
                                         "with an estimate are positive\\. Reversed, the row would agree better with the other ",
                                         "rows: it is 5\\.33 standard deviations from their prediction, 0\\.89 once reversed\\. ",
                                         "Reversing it changes the pooled estimate of these rows from 0\\.298 \\[-0\\.091, ",
                                         "0\\.688\\] \\(p = 0\\.13\\) to 0\\.528 \\[0\\.366, 0\\.690\\] \\(p < 0\\.001\\)")))
  for (i in 1:5) expect_false(.cal_has(r$fl[[i]], .cal_m_pat), info = paste(i))
  # a mean difference, and an odds ratio read on its log
  dmd <- data.frame(study_id = paste0("s", 1:6), md = c(5, 4.5, 6, 5.5, 4, -7), md_se = 1.5)
  expect_true(.cal_has(.cal_run(dmd, "md")$fl[[6]], "^\\[UNUSUAL\\] Sign opposite to most of the pool: md = -7\\.000"))
  dor <- data.frame(study_id = paste0("s", 1:6), or = c(2, 1.8, 2.2, 1.9, 2.1, 0.3),
                    or_ci_lo = c(1.2, 1.1, 1.3, 1.1, 1.2, 0.15), or_ci_up = c(3.3, 2.9, 3.7, 3.3, 3.7, 0.6),
                    n_exp = 100, n_nexp = 100)
  expect_true(.cal_has(.cal_run(dor, "or")$fl[[6]],
                       "^\\[UNUSUAL\\] Sign opposite to most of the pool: or = 0\\.300, while 5 of the 6 rows with an estimate are above 1"))
  names(dor) <- sub("^or", "rr", names(dor))
  expect_true(.cal_has(.cal_run(dor, "rr")$fl[[6]], "^\\[UNUSUAL\\] Sign opposite to most of the pool: rr = 0\\.300"))
  # a significant pooled estimate that changes sign once the row is reversed (its significance does not change)
  dm <- data.frame(study_id = paste0("s", 1:5), user_es_crude = c(0.1, 0.12, 0.08, 0.11, -0.13),
                   user_se_crude = c(0.3, 0.3, 0.3, 0.3, 0.01), user_es_original_measure_crude = "g")
  expect_true(.cal_has(.cal_run(dm, "g")$fl[[5]],
                       paste0("^\\[UNUSUAL\\] Sign opposite to most of the pool: g = -0\\.130.*from -0\\.129 ",
                              "\\[-0\\.149, -0\\.109\\] \\(p < 0\\.001\\) to 0\\.130 \\[0\\.110, 0\\.149\\] \\(p < 0\\.001\\)")))
})

test_that("M: a note where reversing the row leaves the conclusion of the pool as it is, an alert beyond 'minority_sign_flip_clear'", {
  d <- data.frame(study_id = paste0("s", 1:13), cohen_d = c(rep(c(0.5, 0.45, 0.55, 0.6), 3), -0.6),
                  n_exp = 200, n_nexp = 200)
  # reversed, the row agrees far better (10.57 against 0.71): an alert since 2026-12-30, a note with a higher limit
  expect_true(.cal_has(.cal_run(d, "g")$fl[[13]], "^\\[UNUSUAL\\] Sign opposite to most of the pool: g = -0\\.599"))
  # (without the direction conflict, which is an alert on this row)
  r <- .cal_run(d, "g", flag_options = list(minority_sign_flip_clear = Inf, direction_conflict_lone_pct = Inf))
  expect_true(.cal_has(r$fl[[13]], paste0("^\\[INFO\\] Sign opposite to most of the pool: g = -0\\.599, while 12 of the 13 ",
                                          "rows with an estimate are positive.*Reversing it does not change the conclusion ",
                                          "of the pool, 0\\.438 \\[0\\.266, 0\\.609\\] \\(p < 0\\.001\\): an opposite effect is ",
                                          "possible, but check the direction of this row \\(from cohen_d\\)$")))
})

test_that("M: pool by pool (flag_group), in the long layout and in the adjusted scope", {
  d <- rbind(transform(.cal_m(), grp = "a"), transform(.cal_m(), grp = "b"))
  d$study_id <- paste0("x", seq_len(nrow(d)))
  d$cohen_d[7:12] <- -d$cohen_d[7:12]
  r <- .cal_run(d, "g", flag_options = list(flag_group = "grp"))
  expect_true(.cal_has(r$fl[[6]], paste0(.cal_m_pat, ".*\\(within group 'a'\\)$")))
  expect_true(.cal_has(r$fl[[12]], paste0(.cal_m_pat, ".*\\(within group 'b'\\)$")))
  expect_equal(sum(vapply(r$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))), 2)
  # one pool for the whole sheet: no minority of a quarter
  r1 <- .cal_run(d, "g")
  expect_false(any(vapply(r1$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))))
  # the long layout: the crude and the adjusted rows are two pools
  da <- .cal_m()
  da$user_es_adj <- c(0.3, 0.35, 0.28, 0.33, 0.31, -0.5)
  da$user_se_adj <- 0.1
  da$user_es_original_measure_adj <- "g"
  ra <- .cal_run(da, "g")
  expect_true(.cal_has(ra$fl[[6]], .cal_m_pat))
  expect_true(.cal_has(ra$fl_adj[[6]], "^\\[UNUSUAL\\] Sign opposite to most of the pool: g = -0\\.500"))
  rl <- .cal_run(da, "g", format_adjusted = "long")
  adj <- rl$s$adjusted_input %in% TRUE
  expect_equal(sum(vapply(rl$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))), 2)
  expect_true(.cal_has(rl$fl[[which(adj & rl$s$row_id == 6)]], "g = -0\\.500, while 5 of the 6 rows"))
})

test_that("M: its options, and their validation", {
  expect_false(.cal_has(.cal_run(.cal_m(), "g", fo = list(minority_sign = FALSE))$fl[[6]], .cal_m_pat))
  expect_false(.cal_has(.cal_run(.cal_m(), "g", fo = list(minority_sign_min_rows = 7))$fl[[6]], .cal_m_pat))
  expect_false(.cal_has(.cal_run(.cal_m(), "g", fo = list(minority_sign_max_share = 0.15))$fl[[6]], .cal_m_pat))
  expect_false(.cal_has(.cal_run(.cal_m(), "g", fo = list(minority_sign_size_ratio = 1.5))$fl[[6]], .cal_m_pat))
  expect_false(.cal_has(.cal_run(.cal_m(), "g", fo = list(minority_sign_flip_min = 30))$fl[[6]], .cal_m_pat))
  r <- .cal_run(.cal_m(), "g", fo = list(minority_sign_flip_min = 25, minority_sign_max_share = 0.2))
  expect_length(r$warn, 0)
  expect_true(.cal_has(r$fl[[6]], "^\\[UNUSUAL\\] Sign opposite"))
  # a pool split evenly between the two signs has no minority, whatever the share allowed
  dt <- data.frame(study_id = paste0("s", 1:6), cohen_d = c(0.9, 0.85, 0.95, -0.8, -0.75, -0.85),
                   n_exp = c(10, 10, 10, 500, 500, 500), n_nexp = c(10, 10, 10, 500, 500, 500))
  r <- .cal_run(dt, "g", fo = list(minority_sign_max_share = 0.6))
  expect_false(any(vapply(r$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))))
  # the enable_cross_row switch reaches M
  expect_false(.cal_has(.cal_run(.cal_m(), "g", fo = list(enable_cross_row = FALSE))$fl[[6]], .cal_m_pat))
  for (bad in list(list(minority_sign_min_rows = 1), list(minority_sign_max_share = 1.2),
                   list(minority_sign_max_share = 0), list(minority_sign = "yes"), list(sign_convention = NA),
                   list(minority_sign_flip_min = -1), list(minority_sign_size_ratio = "1"))) {
    r <- .cal_run(.cal_m(), "g", fo = bad)
    expect_true(any(grepl(names(bad), r$warn, fixed = TRUE)), info = names(bad))
    expect_true(.cal_has(r$fl[[6]], "^\\[UNUSUAL\\] Sign opposite"), info = names(bad))
  }
})

test_that("guard M: no minority, a minority below the size of the majority, D at 2 or below", {
  r <- .cal_run(.cal_m(neg = 0.52), "g")
  expect_false(any(vapply(r$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))))
  # 0.45 is below the median absolute effect of the majority (0.5)
  r <- .cal_run(.cal_m(neg = -0.45), "g")
  expect_false(any(vapply(r$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))))
  # a minority row with a wide SE: reversing it does not bring it clearly closer to the other rows
  d <- data.frame(study_id = paste0("s", 1:6), user_es_crude = c(0.5, 0.45, 0.6, 0.55, 0.4, -0.7),
                  user_se_crude = c(0.2, 0.2, 0.2, 0.2, 0.2, 3), user_es_original_measure_crude = "g")
  r <- .cal_run(d, "g")
  expect_false(.cal_has(r$fl[[6]], .cal_m_pat))
  # a quarter of the pool is a minority, a third is not
  d2 <- data.frame(study_id = paste0("s", 1:6), cohen_d = c(0.5, 0.45, 0.6, 0.55, -0.7, -0.65), n_exp = 50, n_nexp = 50)
  r <- .cal_run(d2, "g")
  expect_false(any(vapply(r$fl, function(f) .cal_has(f, .cal_m_pat), logical(1))))
})

test_that("guard M: one message on a row G reads too, and no reading of a table without any event", {
  d <- data.frame(study_id = paste0("s", 1:4), cohen_d = c(0.6, 0.7, 0.65, -0.7), n_exp = 100, n_nexp = 100)
  r <- .cal_run(d, "g")
  # (the message of M, which gives the pooled estimate with the row reversed; that of G up to 2.0.3)
  expect_true(.cal_has(r$fl[[4]], "^\\[UNUSUAL\\] Sign opposite to most of the pool"))
  expect_false(.cal_has(r$fl[[4]], "Direction (conflict|outlier)"))
  # a third of the pool is no minority: that of G
  r <- .cal_run(d[-1, ], "g")
  expect_true(.cal_has(r$fl[[3]], "^\\[UNUSUAL\\] Direction outlier"))
  expect_false(.cal_has(r$fl[[3]], .cal_m_pat))
  # the table without any event of 200 and 30, as a g: of the minority sign, as large as the majority, and its reversed
  # sign would agree with the other rows, but it is neither read nor designated
  z <- .cal_zero(200, 30)
  k <- sqrt(3) / pi
  J <- 1 - 3 / (4 * 230 - 9)
  dz <- data.frame(study_id = paste0("s", 1:6), user_es_crude = c(z$lor * k * J, 0.9, 0.85, 0.95, 0.88, 0.92),
                   user_se_crude = c(z$se * k * J, 0.2, 0.21, 0.19, 0.2, 0.22), user_es_original_measure_crude = "g",
                   n_exp = c(200, 100, 110, 90, 100, 95), n_nexp = c(30, 100, 110, 90, 100, 95))
  r <- .cal_run(dz, "g")
  expect_false(.cal_has(r$fl[[1]], .cal_m_pat))
})

test_that("guard: the new checks change no estimate and no SE", {
  for (cs in list(list(d = .cal_a(4), m = "g"), list(d = .cal_m(), m = "g"))) {
    s0 <- suppressWarnings(suppressMessages(summary(convert_df(cs$d, measure = cs$m, verbose = FALSE), flags = FALSE)))
    s1 <- .cal_run(cs$d, cs$m)$s
    for (cl in grep("^(es|se|es_ci_lo|es_ci_up)_crude$", names(s0), value = TRUE)) expect_equal(s1[[cl]], s0[[cl]], info = cl)
  }
})
