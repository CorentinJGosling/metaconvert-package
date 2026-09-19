# Synthetic, committed fixture: no patient data or private Excel dependency.
# Covers long arm summaries -> comparisons -> pool/split -> convert -> summary.
test_that("a reproducible multi-arm pipeline agrees with independent pooling and SMD oracles", {
  long <- read.csv(testthat::test_path("fixtures", "synthetic-processing-speed.csv"))
  long$id <- paste(long$study, long$outcome, sep = " | ")
  wide <- do.call(rbind, lapply(split(long, long$id), function(rows) {
    control <- rows[rows$arm == "control", ]
    active <- rows[rows$arm != "control", ]
    data.frame(study_id = active$id, pool_side = if (nrow(active) > 1L) "exp" else NA_character_,
               n_exp = active$n, mean_exp = active$mean, mean_sd_exp = active$sd,
               n_nexp = control$n, mean_nexp = control$mean, mean_sd_nexp = control$sd)
  }))
  pooled <- pool_arms(wide, "study_id", "pool_side", verbose = FALSE)
  split <- pool_arms(wide, "study_id", "pool_side", method = "split", verbose = FALSE)
  expect_equal(nrow(pooled), length(unique(long$id)))
  expect_equal(nrow(split), nrow(wide))
  expect_false("pool_side" %in% names(pooled))
  for (id in unique(long$id)) {
    arms <- long[long$id == id & long$arm != "control", ]
    control <- long[long$id == id & long$arm == "control", ]
    p <- pooled[pooled$study_id == id, ]
    expected_mean <- weighted.mean(arms$mean, arms$n)
    # Total sum of squares = within-arm SS + between-arm SS.
    expected_sd <- sqrt(sum((arms$n - 1) * arms$sd^2 +
                             arms$n * (arms$mean - expected_mean)^2) / (sum(arms$n) - 1))
    expect_equal(p$n_exp, sum(arms$n))
    expect_equal(p$mean_exp, expected_mean)
    expect_equal(p$mean_sd_exp, expected_sd)
    expect_equal(p$n_nexp, control$n)
    expect_equal(sum(split$n_nexp[split$study_id == id]), control$n)
  }
  ans <- suppressMessages(summary(convert_df(pooled, measure = "g", verbose = FALSE)))
  oracle <- metafor::escalc(measure = "SMD", n1i = pooled$n_exp, n2i = pooled$n_nexp,
                             m1i = pooled$mean_exp, m2i = pooled$mean_nexp,
                             sd1i = pooled$mean_sd_exp, sd2i = pooled$mean_sd_nexp)
  expect_equal(ans$es_crude, as.numeric(oracle$yi), tolerance = 1e-3)
  expect_true(all(abs(ans$se_crude / sqrt(oracle$vi) - 1) < .05))
  expect_true(all(is.finite(ans$es_ci_lo_crude) & is.finite(ans$es_ci_up_crude)))
})
