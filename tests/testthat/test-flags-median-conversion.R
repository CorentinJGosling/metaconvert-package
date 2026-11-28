## A disagreement between two estimates, one of which is converted from a median with its
## quartiles or its range. The conversion assumes a symmetric distribution: the difference
## is then as much the conversion's as an error's, and the more so as the quartiles are
## skewed. The message is kept (a median-based estimate is also where an IQR taken for a
## range, or a difference of medians entered as a mean difference, shows) and says so, with
## the ratio of the two halves of the interquartile range when it is outside 1/1.5 to 1.5.
## The two rows are those of published meta-analyses.

.mc_flags <- function(d, measure, ...) {
  s <- suppressWarnings(suppressMessages(summary(
    convert_df(d, measure = measure, verbose = FALSE, ...), flags = TRUE)))
  strsplit(s$flags_crude, "; ", fixed = TRUE)
}
.mc_note <- "(conversion-sensitive: one estimate is converted from a median with quartiles or range"

test_that("a difference of medians entered as a mean difference, quartiles strongly skewed", {
  # Jakob 2012, length of stay in days: 8.79 [4.79, 34.63] against 10.13 [5.83, 26.25].
  # The review took the difference of the medians (-1.3), the conversion gives +2.2 (the
  # means of Luo et al. 2018, the package default since the audit of 2026-11-02; +2.0 with
  # the former (q1 + m + q3) / 3)
  jakob <- data.frame(study_id = "Jakob 2012", n_exp = 249, n_nexp = 251,
                      med_exp = 8.79, q1_exp = 4.79, q3_exp = 34.63,
                      med_nexp = 10.13, q1_nexp = 5.83, q3_nexp = 26.25,
                      user_es_original_measure_crude = "md", user_es_crude = -1.3,
                      user_ci_lo_crude = -5.8, user_ci_up_crude = 3.2)
  f <- .mc_flags(jakob, "md")[[1]]
  tail <- paste0(" ", .mc_note, " - skewed quartiles (ratios 6.5 and 3.7): the converted mean ",
                 "is unreliable)")
  # the flags are kept, each with the annotation. The direction check is gone since QH13 of the broad
  # audit of 59f8bb0 (2026-11-22, re-pinned): its near-null guard is read in SDs under md, and the
  # entered -1.3 days is 1.3 / (2.296 / sqrt(1/249 + 1/251)) = 0.05 SD of zero, its SE from the
  # interval (3.2 + 5.8) / 3.92
  expect_lt(1.3 / (((3.2 + 5.8) / (2 * stats::qnorm(0.975))) / sqrt(1 / 249 + 1 / 251)), 0.1)
  expect_identical(f, c(
    paste0("[DISCORDANT] Low CI overlap between min/max estimates: 38.65% (threshold: 85%) - ",
           "min: user_input_crude, max: med_quarts", tail)))
})

test_that("an interquartile range treated as a range, one group moderately skewed", {
  # Qu 2015: medians 109 [80, 132] and 117 [103, 146]; the review entered means with SDs
  # of 10.49 and 8.57 and a g of -0.96. A real error, still reported
  qu <- data.frame(study_id = "Qu 2015", n_exp = 94, n_nexp = 103,
                   med_exp = 109, q1_exp = 80, q3_exp = 132, med_nexp = 117, q1_nexp = 103, q3_nexp = 146,
                   mean_exp = 108.65, mean_sd_exp = 10.49, mean_nexp = 117.83, mean_sd_nexp = 8.57,
                   user_es_original_measure_crude = "g", user_es_crude = -0.96,
                   user_ci_lo_crude = -1.25, user_ci_up_crude = -0.66)
  f <- .mc_flags(qu, "g")[[1]]
  disc <- f[startsWith(f, "[DISCORDANT]")]
  # The printed g (-0.96) is the one the means give back (-0.9592, within half a unit of its
  # second decimal), so it is read as an estimate from the means, and the row as the row without
  # it: one message on the means against the medians, beyond chance (fD-06 and fD-01 of the
  # verification of 2026-11-22, re-pinned: it was High dispersion and Low CI overlap). The chance
  # SD of the gap: the pair is read on its md (Q-M1-4 of the third round, decided by the maintainer
  # on 2026-11-23), -9.18 from the means against the md of the Luo means of the quartiles, with the
  # chance SD of the Luo mean of the quartiles (0.394 per sigma / sqrt(n) at 94 and 103) times the
  # SE of the means route; the printed g has no md and the pair is the means route's
  q_md <- suppressWarnings(es_from_med_quarts(q1_exp = 80, med_exp = 109, q3_exp = 132, q1_nexp = 103,
                                              med_nexp = 117, q3_nexp = 146, n_exp = 94, n_nexp = 103))
  # each group read at 100 participants at most in that chance gap (eD-06 of the verification of
  # 2026-11-23, decided by the maintainer on 2026-11-24; re-pinned from 0.394 x the SE at 94 / 103:
  # 11.5 times, 11.4 now)
  ch <- sqrt((10.49^2 / 94 + 8.57^2 / 103) * (0.394^2 / 94 + 0.394^2 / 100) / (1 / 94 + 1 / 103))
  gap <- abs(q_md$md - (108.65 - 117.83))
  expect_length(disc, 1)
  expect_match(disc, sprintf("Estimates from the means and from the medians differ beyond chance: g = -0.9592 (means_sd) and %s (med_quarts), md = -9.18 and %s, a difference of %s, %s times",
                             signif(q_md$g, 4), signif(q_md$md, 4), signif(gap, 3), round(gap / ch, 1)),
               fixed = TRUE)
  # only the second group is outside the band: (146 - 117) / (117 - 103) = 2.1
  expect_true(all(endsWith(disc, paste0(.mc_note, " - skewed quartiles (ratio 2.1): the converted ",
                                        "mean is unreliable)"))))
})

test_that("the annotation follows the kind of summary and the number of median-based estimates", {
  base <- data.frame(study_id = "s", n_exp = 60, n_nexp = 60, mean_exp = 12.4, mean_sd_exp = 2.1,
                     mean_nexp = 15.2, mean_sd_nexp = 2.4)
  # The rows with medians take an exposed mean of 15.4, so that their mean difference (0.2) is
  # beyond chance from the medians' (-3 for 12 against 15): a means / medians pair is read on its md
  # since Q-M1-4 of the third round of the broad audit (2026-11-23, re-pinned), and the md of 12.4
  # (-2.8) was the medians' within chance, the two g differing by their SDs alone (2.1 against 14.8)
  base_m <- transform(base, mean_exp = 15.4)
  # symmetric quartiles: the conversion is named, nothing is said of the skewness
  sym <- cbind(base_m, med_exp = 12, q1_exp = 2, q3_exp = 22, med_nexp = 15, q1_nexp = 3, q3_nexp = 27)
  f <- .mc_flags(sym, "g")[[1]]
  disc <- f[startsWith(f, "[DISCORDANT]")]
  expect_gte(length(disc), 1)
  expect_true(all(endsWith(disc, paste0(.mc_note, ")"))))
  expect_false(any(grepl("skewed", disc)))
  # a ratio just inside the band (1.5) and just outside (0.66)
  edge <- cbind(base_m, med_exp = 12, q1_exp = 2, q3_exp = 27, med_nexp = 15, q1_nexp = 3, q3_nexp = 27)
  expect_false(any(grepl("skewed", .mc_flags(edge, "g")[[1]])))
  edge$q3_exp <- 18.6
  expect_true(any(grepl("skewed quartiles (ratio 0.66)", .mc_flags(edge, "g")[[1]], fixed = TRUE)))
  # a median with its range: the same reading on the two halves of the range
  rng <- cbind(base_m, med_exp = 12, min_exp = 10, max_exp = 40, med_nexp = 15, min_nexp = 9, max_nexp = 22)
  f <- .mc_flags(rng, "g")[[1]]
  disc <- f[startsWith(f, "[DISCORDANT]")]
  expect_gte(length(disc), 1)
  expect_true(all(endsWith(disc, paste0(.mc_note, " - skewed range (ratio 14): the converted mean ",
                                        "is unreliable)"))))
  # the median at a quartile: no finite ratio to print
  floor0 <- cbind(base_m, med_exp = 2, q1_exp = 2, q3_exp = 22, med_nexp = 15, q1_nexp = 3, q3_nexp = 27)
  expect_true(any(grepl("skewed quartiles (ratio above 100)", .mc_flags(floor0, "g")[[1]], fixed = TRUE)))
  # two median-based estimates disagreeing: two conversions, nothing to annotate (max_exp was
  # 60; under the Luo means the range of 2 to 60 no longer pulls the estimate across zero)
  two <- data.frame(study_id = "s", n_exp = 60, n_nexp = 60,
                    med_exp = 12, q1_exp = 10, q3_exp = 20, min_exp = 2, max_exp = 150,
                    med_nexp = 15, q1_nexp = 11, q3_nexp = 21, min_nexp = 3, max_nexp = 44)
  f <- .mc_flags(two, "md")[[1]]
  expect_true(any(startsWith(f, "[DISCORDANT]")))
  expect_false(any(grepl("conversion-sensitive", f)))
  # no median-based estimate: nothing either
  none <- cbind(base, .mc_user <- data.frame(user_es_original_measure_crude = "g", user_es_crude = -0.2,
                                             user_ci_lo_crude = -0.5, user_ci_up_crude = 0.1))
  f <- .mc_flags(none, "g")[[1]]
  expect_true(any(startsWith(f, "[DISCORDANT]")))
  expect_false(any(grepl("conversion-sensitive", f)))
})

test_that("the precision check carries the annotation too, and no flag is added by it", {
  # a published interval four times narrower than the quartiles give
  d <- data.frame(study_id = "s", n_exp = 116, n_nexp = 190,
                  med_exp = -12.3, q1_exp = -20.9, q3_exp = -0.3,
                  med_nexp = -9.8, q1_nexp = -19, q3_nexp = 0,
                  mean_exp = -11, mean_sd_exp = 4, mean_nexp = -9.7, mean_sd_nexp = 3.5)
  f <- .mc_flags(d, "md")[[1]]
  pr <- f[grepl("Precision disagreement between estimates", f)]
  expect_length(pr, 1)
  expect_true(endsWith(pr, paste0(.mc_note, ")")))
  # a row without any disagreement carries no annotation
  ok <- data.frame(study_id = "s", n_exp = 60, n_nexp = 60, mean_exp = 12, mean_sd_exp = 7.4,
                   mean_nexp = 15, mean_sd_nexp = 7.4,
                   med_exp = 12, q1_exp = 7, q3_exp = 17, med_nexp = 15, q1_nexp = 10, q3_nexp = 20)
  expect_false(any(grepl("conversion-sensitive", .mc_flags(ok, "md")[[1]])))
})
