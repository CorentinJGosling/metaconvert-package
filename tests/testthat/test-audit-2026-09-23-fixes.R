# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

# Regression tests for the 2026-09-23 pre-CRAN review (audit/2026-09-23/REPORT.md) and
# for the further defects found while appraising it (marked "appraisal"). Every expected
# value is an independent reference -- hand algebra, a closed form, metafor, or an
# equivalence the documentation promises between two representations of one study --
# never the package's own output on the same input. Each block fails on fd543d5.

.split <- function(dat) {
  suppressWarnings(pool_arms(dat, study_id = "study_id", pool_side = "pool_side",
                             method = "split"))
}
.summ <- function(dat, measure, ...) {
  suppressMessages(summary(convert_df(dat, measure = measure, verbose = FALSE, ...)))
}
.half <- function(sd, n, df = n - 1) qt(.975, df) * sd / sqrt(n)   # t-interval half-width

# ---- #1: pool_arms(method = "pool") and a partially missing arm n ------------------------

test_that("#1: an arm with an unknown sample size is not pooled as n = 0", {
  dat <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, NA), n_nexp = 40,
                    n_cases_exp = c(5, 5), n_cases_nexp = 10, n_sample = c(60, NA))
  expect_warning(p <- pool_arms(dat, study_id = "study_id", pool_side = "pool_side"),
                 "n_exp")
  expect_true(is.na(p$n_exp))
  expect_true(is.na(p$n_sample))
  expect_equal(p$n_cases_exp, 10)            # both arms' events are known, and still summed
  # The fd543d5 tree returned n_exp = 20 beside 10 events: RR = 2, although the second
  # arm has >= 5 participants, so the composite risk is <= 10/25 and RR <= 1.6.
  rr <- .summ(p, "rr")
  expect_true(is.na(rr$es_crude))
  # the control side
  ctl <- data.frame(study_id = "S", pool_side = "nexp", n_exp = 40, n_nexp = c(NA, 20),
                    n_cases_exp = 10, n_cases_nexp = c(5, 5))
  expect_warning(p2 <- pool_arms(ctl, study_id = "study_id", pool_side = "pool_side"),
                 "n_nexp")
  expect_true(is.na(p2$n_nexp))
})

test_that("#1: a missing arm n is recovered from that arm's own complete 2x2 cells", {
  dat <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, NA), n_nexp = 40,
                    n_cases_exp = c(5, 5), n_controls_exp = c(15, 15),
                    n_cases_nexp = 10, n_controls_nexp = 30)
  expect_no_warning(p <- pool_arms(dat, study_id = "study_id", pool_side = "pool_side"))
  expect_equal(p$n_exp, 40)                  # 20 + (5 + 15), the 2x2 identity
  expect_equal(.summ(p, "rr")$es_crude, (10 / 40) / (10 / 40), tolerance = 1e-12)
})

# ---- #2: pool_arms(method = "split") keeps the SD a confidence interval implies -------------

test_that("#2: a split shared-arm mean CI keeps its SD (even and uneven allocation)", {
  m_exp <- c(12, 14)
  for (cfg in list(list(n_exp = c(10, 10), n_ctl = 10, n_new = c(5, 5)),
                   list(n_exp = c(10, 20), n_ctl = 11, n_new = c(6, 5)))) {
    base <- data.frame(study_id = "S", pool_side = "exp", n_exp = cfg$n_exp,
                       n_nexp = cfg$n_ctl, mean_exp = m_exp, mean_nexp = 10)
    ci_in <- base
    ci_in$mean_ci_lo_exp <- m_exp - .half(2, cfg$n_exp)
    ci_in$mean_ci_up_exp <- m_exp + .half(2, cfg$n_exp)
    ci_in$mean_ci_lo_nexp <- 10 - .half(2, cfg$n_ctl)
    ci_in$mean_ci_up_nexp <- 10 + .half(2, cfg$n_ctl)
    s <- .split(ci_in)
    expect_equal(s$n_nexp, cfg$n_new)
    # the interval now implies SD = 2 at the divided n, on the df the route reads it with
    expect_equal((s$mean_ci_up_nexp - 10) * sqrt(cfg$n_new) / qt(.975, cfg$n_new - 1),
                 rep(2, 2), tolerance = 1e-12)
    direct <- es_from_means_ci(
      mean_exp = s$mean_exp, mean_ci_lo_exp = s$mean_ci_lo_exp, mean_ci_up_exp = s$mean_ci_up_exp,
      mean_nexp = s$mean_nexp, mean_ci_lo_nexp = s$mean_ci_lo_nexp,
      mean_ci_up_nexp = s$mean_ci_up_nexp, n_exp = s$n_exp, n_nexp = s$n_nexp)
    expect_equal(direct$d, c(1, 2), tolerance = 1e-12)
    expect_equal(direct$md_se, sqrt(4 / cfg$n_exp + 4 / cfg$n_new), tolerance = 1e-12)
    # through the pipeline too
    expect_equal(.summ(s, "d")$es_crude, c(1, 2), tolerance = 1e-10)
    expect_equal(.summ(s, "md")$se_crude, sqrt(4 / cfg$n_exp + 4 / cfg$n_new),
                 tolerance = 1e-10)
  }
})

test_that("#2: every arm-df interval family is rescaled on its own df (change, pre/post, plot)", {
  n_exp <- c(10, 20); n_ctl <- 11; m_exp <- c(12, 14)        # the shared n splits 6 / 5
  base <- data.frame(study_id = "S", pool_side = "exp", n_exp = n_exp, n_nexp = n_ctl)
  # mean change: SDs vs intervals. With pool_sd = FALSE each arm is standardized by its
  # own change SD, d = mc_exp / sd_exp - mc_ctl / sd_ctl, so a misread control SD moves d
  # by far more than the SD error itself (0.146 instead of 1 on this row at fd543d5).
  chg_sd <- cbind(base, mean_change_exp = m_exp, mean_change_sd_exp = 2,
                  mean_change_nexp = 10, mean_change_sd_nexp = 2)
  chg_ci <- cbind(base, mean_change_exp = m_exp, mean_change_nexp = 10,
                  mean_change_ci_lo_exp = m_exp - .half(2, n_exp),
                  mean_change_ci_up_exp = m_exp + .half(2, n_exp),
                  mean_change_ci_lo_nexp = 10 - .half(2, n_ctl),
                  mean_change_ci_up_nexp = 10 + .half(2, n_ctl))
  a <- .summ(.split(chg_sd), "d", pre_post_to_smd = "morris_dz")
  b <- .summ(.split(chg_ci), "d", pre_post_to_smd = "morris_dz")
  expect_equal(a$es_crude, m_exp / 2 - 10 / 2, tolerance = 1e-10)
  expect_equal(b$es_crude, a$es_crude, tolerance = 1e-10)
  expect_equal(b$se_crude, a$se_crude, tolerance = 1e-10)
  # figure bars: SD whiskers vs CI whiskers
  plot_sd <- cbind(base, plot_mean_exp = m_exp, plot_mean_nexp = 10,
                   plot_mean_sd_lo_exp = m_exp - 2, plot_mean_sd_up_exp = m_exp + 2,
                   plot_mean_sd_lo_nexp = 8, plot_mean_sd_up_nexp = 12)
  plot_ci <- cbind(base, plot_mean_exp = m_exp, plot_mean_nexp = 10,
                   plot_mean_ci_lo_exp = m_exp - .half(2, n_exp),
                   plot_mean_ci_up_exp = m_exp + .half(2, n_exp),
                   plot_mean_ci_lo_nexp = 10 - .half(2, n_ctl),
                   plot_mean_ci_up_nexp = 10 + .half(2, n_ctl))
  a <- .summ(.split(plot_sd), "d"); b <- .summ(.split(plot_ci), "d")
  expect_equal(a$es_crude, c(1, 2), tolerance = 1e-10)
  expect_equal(b$es_crude, a$es_crude, tolerance = 1e-10)
  expect_equal(b$se_crude, a$se_crude, tolerance = 1e-10)
  # pre/post: baseline and endpoint intervals vs SDs. Called on the routes directly --
  # with endpoint means present the pipeline ranks the endpoint-only means routes first.
  pp <- cbind(base, mean_pre_exp = 10, mean_exp = m_exp, mean_pre_nexp = 10, mean_nexp = 10)
  pp_ci <- cbind(pp,
                 mean_pre_ci_lo_exp = 10 - .half(2, n_exp), mean_pre_ci_up_exp = 10 + .half(2, n_exp),
                 mean_ci_lo_exp = m_exp - .half(2, n_exp), mean_ci_up_exp = m_exp + .half(2, n_exp),
                 mean_pre_ci_lo_nexp = 10 - .half(2, n_ctl), mean_pre_ci_up_nexp = 10 + .half(2, n_ctl),
                 mean_ci_lo_nexp = 10 - .half(2, n_ctl), mean_ci_up_nexp = 10 + .half(2, n_ctl))
  s <- .split(pp_ci)
  ci_route <- es_from_means_ci_pre_post(
    mean_pre_exp = s$mean_pre_exp, mean_exp = s$mean_exp,
    mean_pre_ci_lo_exp = s$mean_pre_ci_lo_exp, mean_pre_ci_up_exp = s$mean_pre_ci_up_exp,
    mean_ci_lo_exp = s$mean_ci_lo_exp, mean_ci_up_exp = s$mean_ci_up_exp,
    mean_pre_nexp = s$mean_pre_nexp, mean_nexp = s$mean_nexp,
    mean_pre_ci_lo_nexp = s$mean_pre_ci_lo_nexp, mean_pre_ci_up_nexp = s$mean_pre_ci_up_nexp,
    mean_ci_lo_nexp = s$mean_ci_lo_nexp, mean_ci_up_nexp = s$mean_ci_up_nexp,
    n_exp = s$n_exp, n_nexp = s$n_nexp, r_pre_post_exp = .5, r_pre_post_nexp = .5)
  sd_route <- es_from_means_sd_pre_post(
    mean_pre_exp = 10, mean_exp = m_exp, mean_pre_sd_exp = 2, mean_sd_exp = 2,
    mean_pre_nexp = 10, mean_nexp = 10, mean_pre_sd_nexp = 2, mean_sd_nexp = 2,
    n_exp = n_exp, n_nexp = s$n_nexp, r_pre_post_exp = .5, r_pre_post_nexp = .5)
  expect_equal(ci_route$d, sd_route$d, tolerance = 1e-10)
  expect_equal(ci_route$d_se, sd_route$d_se, tolerance = 1e-10)
  expect_equal(ci_route$md_se, sd_route$md_se, tolerance = 1e-10)
})

test_that("#2: an ANCOVA adjusted-mean CI is read on the model df, so BOTH arms are rescaled", {
  n_exp <- c(20, 20); n_ctl <- 20; q <- 2
  df_old <- n_exp + n_ctl - 2 - q
  se_e <- 2 / sqrt(n_exp); se_c <- 2 / sqrt(n_ctl)          # residual SD 2 in every arm
  base <- data.frame(study_id = "S", pool_side = "exp", n_exp = n_exp, n_nexp = n_ctl,
                     ancova_mean_exp = c(12, 14), ancova_mean_nexp = 10,
                     cov_outcome_r = .5, n_cov_ancova = q)
  se_in <- cbind(base, ancova_mean_se_exp = se_e, ancova_mean_se_nexp = se_c)
  ci_in <- cbind(base,
                 ancova_mean_ci_lo_exp = c(12, 14) - qt(.975, df_old) * se_e,
                 ancova_mean_ci_up_exp = c(12, 14) + qt(.975, df_old) * se_e,
                 ancova_mean_ci_lo_nexp = 10 - qt(.975, df_old) * se_c,
                 ancova_mean_ci_up_nexp = 10 + qt(.975, df_old) * se_c)
  a <- .summ(.split(se_in), "d", split_adjusted = TRUE)
  b <- .summ(.split(ci_in), "d", split_adjusted = TRUE)
  # residual d = 2/2 and 4/2, back to the marginal scale by sqrt(1 - R^2) (Cooper 12.24)
  expect_equal(a$es_adjusted, c(1, 2) * sqrt(1 - .5^2), tolerance = 1e-10)
  expect_equal(b$es_adjusted, a$es_adjusted, tolerance = 1e-10)
  expect_equal(b$se_adjusted, a$se_adjusted, tolerance = 1e-10)
  # the non-shared arm's interval moves only by the quantile ratio of the model df
  s <- .split(ci_in)
  df_new <- n_exp + s$n_nexp - 2 - q
  expect_equal(s$ancova_mean_ci_up_exp - c(12, 14), qt(.975, df_new) * se_e, tolerance = 1e-12)
  # figure bars read on the same model df
  pb <- data.frame(study_id = "S", pool_side = "exp", n_exp = n_exp, n_nexp = n_ctl,
                   plot_ancova_mean_exp = c(12, 14), plot_ancova_mean_nexp = 10,
                   cov_outcome_r = .5, n_cov_ancova = q)
  pb_se <- cbind(pb, plot_ancova_mean_se_lo_exp = c(12, 14) - se_e,
                 plot_ancova_mean_se_up_exp = c(12, 14) + se_e,
                 plot_ancova_mean_se_lo_nexp = 10 - se_c, plot_ancova_mean_se_up_nexp = 10 + se_c)
  pb_ci <- cbind(pb, plot_ancova_mean_ci_lo_exp = c(12, 14) - qt(.975, df_old) * se_e,
                 plot_ancova_mean_ci_up_exp = c(12, 14) + qt(.975, df_old) * se_e,
                 plot_ancova_mean_ci_lo_nexp = 10 - qt(.975, df_old) * se_c,
                 plot_ancova_mean_ci_up_nexp = 10 + qt(.975, df_old) * se_c)
  a <- .summ(.split(pb_se), "d", split_adjusted = TRUE)
  b <- .summ(.split(pb_ci), "d", split_adjusted = TRUE)
  expect_equal(a$es_adjusted, c(1, 2) * sqrt(1 - .5^2), tolerance = 1e-10)
  expect_equal(b$es_adjusted, a$es_adjusted, tolerance = 1e-10)
  expect_equal(b$se_adjusted, a$se_adjusted, tolerance = 1e-10)
})

# ---- appraisal: split and the shared arm's own test statistics / quantiles -----------------

test_that("split: the shared arm's paired t, F and p-values keep its standardized change", {
  # change means 4 / 6 (experimental arms) and 1 (shared control), change SD 4, n = 20
  # each; the shared control splits to 10 / 10.
  base <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(20, 20), n_nexp = 20)
  mc <- c(4, 6)
  t_e <- mc / (4 / sqrt(20)); t_c <- 1 / (4 / sqrt(20))
  p_e <- 2 * pt(t_e, 19, lower.tail = FALSE); p_c <- 2 * pt(t_c, 19, lower.tail = FALSE)
  # independent reference: the same study with a control arm of 10
  ref <- es_from_paired_t(paired_t_exp = t_e, paired_t_nexp = 1 / (4 / sqrt(10)),
                          n_exp = 20, n_nexp = 10, pre_post_to_smd = "morris_dz")
  expect_equal(ref$d, (mc - 1) / 4, tolerance = 1e-12)
  reps <- list(
    t = cbind(base, paired_t_exp = t_e, paired_t_nexp = t_c),
    f = cbind(base, paired_f_exp = t_e^2, paired_f_nexp = t_c^2),
    t_pval = cbind(base, paired_t_pval_exp = p_e, paired_t_pval_nexp = p_c),
    f_pval = cbind(base, paired_f_pval_exp = p_e, paired_f_pval_nexp = p_c))
  for (nm in names(reps)) {
    s <- .summ(.split(reps[[nm]]), "d", pre_post_to_smd = "morris_dz")
    expect_equal(s$es_crude, ref$d, tolerance = 1e-9, label = nm)
    expect_equal(s$se_crude, ref$d_se, tolerance = 1e-9, label = nm)
  }
  # the change p-value keeps the arm's change SD (compare the SD representation)
  mc_sd <- cbind(base, mean_change_exp = mc, mean_change_sd_exp = 4,
                 mean_change_nexp = 1, mean_change_sd_nexp = 4)
  mc_p <- cbind(base, mean_change_exp = mc, mean_change_nexp = 1,
                mean_change_pval_exp = p_e, mean_change_pval_nexp = p_c)
  a <- .summ(.split(mc_sd), "d", pre_post_to_smd = "morris_dz")
  b <- .summ(.split(mc_p), "d", pre_post_to_smd = "morris_dz")
  expect_equal(b$es_crude, a$es_crude, tolerance = 1e-9)
  expect_equal(b$se_crude, a$se_crude, tolerance = 1e-9)
})

test_that("split: a shared arm summarised by quantiles is converted at its original n, not re-read at the divided n", {
  # The median routes estimate an arm's SD as range / xi(n) and IQR / eta(n): read at the
  # divided n, the same control range implies an SD 3.078 / 2.326 = 1.32 times larger
  # (n = 10 -> 5). Re-pinned on purpose (2026-09-29, maintainer's decision): the 2026-09-23
  # fix refused the quantiles (NA, no effect size); the arm is now converted to a mean
  # and SD at n = 10 BEFORE the split (the Cochrane order), both sides, so the rows are
  # computed with the means + SD method and the shared arm's SD is the one of n = 10.
  dat <- data.frame(study_id = "S", pool_side = "exp", n_exp = c(10, 10), n_nexp = 10,
                    med_exp = c(12, 14), min_exp = c(4, 6), max_exp = c(20, 22),
                    med_nexp = 10, min_nexp = 2, max_nexp = 18)
  expect_warning(s <- pool_arms(dat, study_id = "study_id", pool_side = "pool_side",
                                method = "split"), "converted to a mean and SD")
  expect_true(all(is.na(s$med_nexp)) && all(is.na(s$min_nexp)) && all(is.na(s$max_nexp)))
  expect_equal(s$med_exp, c(12, 14))          # the comparisons' own quantiles are kept
  expect_equal(s$max_exp, c(20, 22))
  sd10 <- 16 / 3.078                          # Wan's expected range at n = 10 (not n = 5)
  expect_equal(s$n_nexp, c(5, 5))
  expect_equal(s$mean_nexp, c(10, 10), tolerance = 1e-12)
  expect_equal(s$mean_sd_nexp, c(sd10, sd10), tolerance = 1e-12)
  expect_equal(s$mean_exp, c(12, 14), tolerance = 1e-12)
  expect_equal(s$mean_sd_exp, c(sd10, sd10), tolerance = 1e-12)
  md <- .summ(s, "md")
  ref <- es_from_means_sd(mean_exp = c(12, 14), mean_sd_exp = sd10, n_exp = 10,
                          mean_nexp = 10, mean_sd_nexp = sd10, n_nexp = 5)
  expect_equal(md$es_crude, c(2, 4), tolerance = 1e-12)
  expect_equal(md$se_crude, ref$md_se, tolerance = 1e-12)
  expect_equal(md$info_used_crude, c("means_sd", "means_sd"))
})

# ---- #3: RR -> OR completes a missing arm when three margins identify the table ------------

test_that("#3: RR -> OR is the identified table's OR from any three margins and any SE", {
  # a / 200 = 4 c / 400 and a + c = 60  ->  (a, b, c, d) = (40, 160, 20, 380)
  a <- 40; b <- 160; cc <- 20; d <- 380
  or_true <- a * d / (b * cc)                                       # 4.75
  woolf <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
  katz <- sqrt(1 / a - 1 / (a + b) + 1 / cc - 1 / (cc + d))
  margins <- list(no_nexp = list(n_exp = 200, n_cases = 60, n_controls = 540),
                  no_exp = list(n_nexp = 400, n_cases = 60, n_controls = 540),
                  no_cases = list(n_exp = 200, n_nexp = 400, n_controls = 540),
                  no_controls = list(n_exp = 200, n_nexp = 400, n_cases = 60))
  for (se in c(.05, .1, .5, 1)) for (nm in names(margins)) {
    x <- do.call(es_from_rr_se, c(list(rr = 4, logrr_se = se), margins[[nm]]))
    lab <- paste(nm, se)
    expect_equal(exp(x$logor), or_true, tolerance = 1e-10, label = lab)
    expect_equal(x$logor_se, se * woolf / katz, tolerance = 1e-10, label = lab)
  }
  lo <- exp(log(4) - qnorm(.975) * .1); up <- exp(log(4) + qnorm(.975) * .1)
  ci <- es_from_rr_ci(rr = 4, rr_ci_lo = lo, rr_ci_up = up,
                      n_exp = 200, n_cases = 60, n_controls = 540)
  expect_equal(exp(ci$logor), or_true, tolerance = 1e-10)
  pv <- es_from_rr_pval(rr = 4, rr_pval = 2 * pnorm(-log(4) / .1),
                        n_nexp = 400, n_cases = 60, n_controls = 540)
  expect_equal(exp(pv$logor), or_true, tolerance = 1e-10)
  u <- es_from_user_crude(user_es_original_measure_crude = "rr", user_es_crude = 4,
                          user_se_crude = .1, n_cases = 60, n_controls = 540, n_exp = 200)
  expect_equal(exp(u$logor), or_true, tolerance = 1e-10)
  ua <- es_from_user_adj(user_es_original_measure_adj = "rr", user_es_adj = 4,
                         user_se_adj = .1, n_cases = 60, n_controls = 540, n_nexp = 400)
  expect_equal(exp(ua$logor), or_true, tolerance = 1e-10)
  dat <- data.frame(study_id = 1:2, rr = 4, logrr_se = .1, n_cases = 60, n_controls = 540,
                    n_exp = c(200, NA), n_nexp = c(NA, 400))
  s <- .summ(dat, "or")
  expect_equal(s$es_crude, rep(or_true, 2), tolerance = 1e-10)
  expect_equal(s$se_crude, rep(.1 * woolf / katz, 2), tolerance = 1e-10)
})

# ---- #4 (+ appraisal): aggregate_df() and categorical moderators ---------------------------

test_that("#4: aggregate_df keeps a factor moderator's labels in every dependence mode", {
  x <- data.frame(id = c("A", "A", "B", "B", "C"), es = c(.3, .35, .4, .45, .5), se = .1,
                  time_agg = c(1, 2, 1, 2, 1))
  # an unused and a non-alphabetic level: the integer codes are 2 / 3, not 1 / 2
  x$mod <- factor(c("low", "low", "high", "high", "low"), levels = c("mid", "low", "high"))
  for (dep in c("outcomes", "subgroups", "times")) {
    expect_no_warning(r <- aggregate_df(x, dependence = dep, agg_fact = "id",
                                        es = "es", se = "se", col_fact = "mod"))
    expect_s3_class(r$mod, "factor")
    expect_equal(as.character(r$mod), c("low", "high", "low"), label = dep)
    expect_equal(levels(r$mod), c("mid", "low", "high"), label = dep)
    # without a singleton cluster the labels used to come back as the integer codes
    r2 <- aggregate_df(x[x$id != "C", ], dependence = dep, agg_fact = "id",
                       es = "es", se = "se", col_fact = "mod")
    expect_s3_class(r2$mod, "factor")
    expect_equal(as.character(r2$mod), c("low", "high"), label = dep)
  }
  # a cluster holding two categories keeps the documented "a / b" label, in level order
  x$mod[2] <- "high"
  r3 <- aggregate_df(x, agg_fact = "id", es = "es", se = "se", col_fact = "mod")
  expect_equal(as.character(r3$mod), c("low / high", "high", "low"))
})

test_that("aggregate_df: a category missing on every row of a cluster stays NA (appraisal)", {
  y <- data.frame(id = c("A", "A", "B", "C"), es = c(.3, .35, .4, .5), se = .1,
                  m = c(NA, NA, NA, "x"))
  r <- aggregate_df(y, agg_fact = "id", es = "es", se = "se", col_fact = "m")
  # the aggregated cluster came back as the string "N/A" -- a category a meta-regression
  # would fit -- while the singleton with the same missing value stayed NA
  expect_true(is.na(r$m[r$id == "A"]))
  expect_true(is.na(r$m[r$id == "B"]))
  expect_equal(r$m[r$id == "C"], "x")
  y$f <- factor(y$m)
  r2 <- aggregate_df(y, agg_fact = "id", es = "es", se = "se", col_fact = "f")
  expect_true(is.na(r2$f[r2$id == "A"]))
  expect_false("N/A" %in% levels(r2$f))
})

# ---- #5: small regression p-values -----------------------------------------------------------

test_that("#5: a small but representable regression p-value keeps its study", {
  df <- 1000 - 2 - 2
  for (p in c(1e-15, 1e-16, 1e-20, 1e-50)) {
    t_ref <- qt(p / 2, df, lower.tail = FALSE)
    rp_ref <- t_ref / sqrt(t_ref^2 + df)
    x <- es_from_linreg_b_pval(linreg_b = 1, linreg_b_pval = p, n_sample = 1000,
                               n_covariates = 2)
    expect_equal(x$rp, rp_ref, tolerance = 1e-12, label = format(p))
    expect_equal(x$rp_se, (1 - rp_ref^2) / sqrt(df), tolerance = 1e-12)
    y <- es_from_linreg_b_pval(linreg_b = -1, linreg_b_pval = p, n_sample = 1000,
                               n_covariates = 2)
    expect_equal(y$rp, -rp_ref, tolerance = 1e-12)
  }
  x <- es_from_linreg_b_pval(linreg_b = 1, linreg_b_pval = 1e-20, n_sample = 1000,
                             n_covariates = 2)
  expect_equal(x$rp, .2895373683, tolerance = 1e-9)        # the review's reference values
  expect_equal(x$rp_se, .0290298975, tolerance = 1e-9)
  dat <- data.frame(study_id = 1, linreg_b = 1, linreg_b_pval = 1e-20, n_sample = 1000,
                    n_covariates = 2)
  expect_equal(.summ(dat, "rp")$es_crude, .2895373683, tolerance = 1e-9)
})

# ---- appraisal: variability ratios read means + SD / SE / CI and nothing else ---------------

test_that("logvr/logcvr: guidance and the extraction sheet offer only what a VR route reads", {
  for (m in c("logvr", "logcvr")) {
    meth <- metaConvert:::.get_applicable_methods(m, "_crude")
    expect_true(all(grepl("^variability_means_|^user_input", meth)), label = m)
    for (tm in c("natural", "natural+converted")) {
      sheet <- data_extraction_sheet(measure = m, type_of_measure = tm, verbose = FALSE)
      expect_false(any(grepl("^plot_|^(med|q1|q3|min|max)_|^mean_sd_pooled$", names(sheet))),
                   label = paste(m, tm))
      expect_true(all(c("mean_sd_exp", "mean_se_nexp", "mean_ci_lo_exp",
                        "reverse_means_variability") %in% names(sheet)), label = paste(m, tm))
    }
  }
  # a figure-only study used to be told to "add 'plot_mean_sd_up_nexp'", which could
  # never yield a variability ratio
  dat <- data.frame(study_id = 1, n_exp = 20, n_nexp = 20, plot_mean_exp = 12,
                    plot_mean_nexp = 10, plot_mean_sd_up_exp = 14)
  s <- suppressMessages(summary(convert_df(dat, measure = "logvr", verbose = FALSE),
                                guidance = TRUE))
  expect_false(any(grepl("plot", s$es_guidance_crude)))
})

# ---- BR2: the direction of a chi-square is applied before the table is rebuilt --------------

# The two tables a chi-square admits: N a = n1 m1 +/- sqrt(chisq n1 n2 m1 m2 / N), with N / 2
# added inside the bracket for a Yates-corrected statistic. Independent of metafor.
.chisq_table <- function(chisq, N, n1, m1, sign, yates = FALSE) {
  n2 <- N - n1; m2 <- N - m1
  dev <- sqrt(chisq * n1 * n2 * m1 * m2 / N) + if (yates) N / 2 else 0
  a <- (n1 * m1 + sign * dev) / N
  c(a = a, b = n1 - a, c = m1 - a, d = n2 - m1 + a)
}

test_that("chi-square: reverse_chisq rebuilds the NEGATIVE-association table", {
  # the table (1, 49, 79, 71): n_exp = 50, n_cases = 80, N = 200, chisq = 40.1
  tab <- .chisq_table(361 / 9, 200, 50, 80, sign = -1)
  expect_equal(unname(tab), c(1, 49, 79, 71), tolerance = 1e-9)
  or_neg <- 1 * 71 / (49 * 79)
  se_neg <- sqrt(1 + 1 / 49 + 1 / 79 + 1 / 71)
  x <- es_from_chisq(chisq = 361 / 9, n_sample = 200, n_exp = 50, n_cases = 80,
                     reverse_chisq = TRUE)
  # fd543d5 returned the positive table (39, 11, 41, 109) flipped: OR 0.106, SE 0.387
  expect_equal(exp(x$logor), or_neg, tolerance = 1e-8)
  expect_equal(x$logor_se, se_neg, tolerance = 1e-8)
  expect_equal(exp(x$logrr), (1 / 50) / (79 / 150), tolerance = 1e-8)
  # the p-value route and the pipeline inherit it
  p <- pchisq(361 / 9, df = 1, lower.tail = FALSE)
  y <- es_from_chisq_pval(chisq_pval = p, n_sample = 200, n_exp = 50, n_cases = 80,
                          reverse_chisq_pval = TRUE)
  expect_equal(exp(y$logor), or_neg, tolerance = 1e-6)
  dat <- data.frame(study_id = 1, chisq = 361 / 9, n_sample = 200, n_exp = 50,
                    n_cases = 80, reverse_chisq = TRUE)
  expect_equal(.summ(dat, "or")$es_crude, or_neg, tolerance = 1e-8)
  # a Yates-corrected statistic, same table
  chi_y <- 200 * (abs(1 * 71 - 49 * 79) - 100)^2 / (50 * 150 * 80 * 120)
  expect_equal(unname(.chisq_table(chi_y, 200, 50, 80, -1, yates = TRUE)), c(1, 49, 79, 71),
               tolerance = 1e-9)
  z <- es_from_chisq(chisq = chi_y, n_sample = 200, n_exp = 50, n_cases = 80,
                     yates_chisq = TRUE, reverse_chisq = TRUE)
  expect_equal(exp(z$logor), or_neg, tolerance = 1e-8)
  # without reverse the positive table is unchanged
  pos <- .chisq_table(361 / 9, 200, 50, 80, sign = 1)
  w <- es_from_chisq(chisq = 361 / 9, n_sample = 200, n_exp = 50, n_cases = 80)
  expect_equal(exp(w$logor), pos[["a"]] * pos[["d"]] / (pos[["b"]] * pos[["c"]]), tolerance = 1e-8)
  # with balanced margins the two tables mirror each other, so reversing is the plain flip
  bal <- es_from_chisq(chisq = 4, n_sample = 100, n_exp = 50, n_cases = 50)
  bal_r <- es_from_chisq(chisq = 4, n_sample = 100, n_exp = 50, n_cases = 50,
                         reverse_chisq = TRUE)
  expect_equal(bal_r$logor, -bal$logor, tolerance = 1e-10)
  expect_equal(bal_r$logor_se, bal$logor_se, tolerance = 1e-10)
})

test_that("chi-square: a negative association can also be entered as a signed phi", {
  # the table (1, 49, 79, 71): n_exp = 50, n_cases = 80, N = 200
  a <- 1; b <- 49; cc <- 79; d <- 71
  phi <- (a * d - b * cc) / sqrt((a + b) * (cc + d) * (a + cc) * (b + d))
  x <- es_from_phi(phi = phi, n_sample = 200, n_exp = 50, n_cases = 80)
  expect_equal(exp(x$logor), a * d / (b * cc), tolerance = 1e-8)
  expect_equal(x$logor_se, sqrt(1 / a + 1 / b + 1 / cc + 1 / d), tolerance = 1e-8)
  dat <- data.frame(study_id = 1, phi = phi, n_sample = 200, n_exp = 50, n_cases = 80)
  expect_equal(.summ(dat, "or")$es_crude, a * d / (b * cc), tolerance = 1e-8)
})

# ---- #6 (+ appraisal): Glass robust and the experimental SD ---------------------------------

test_that("#6: glass_robust accepts a zero experimental SD (it is not the denominator)", {
  J <- exp(lgamma(19 / 2) - .5 * log(19 / 2) - lgamma(18 / 2))
  g <- J * .5
  vg <- (0^2 / 2^2) / 19 + 1 / 19 + g^2 / (2 * 19)           # SMD1H
  x <- es_from_means_sd(mean_exp = 1, mean_sd_exp = 0, mean_nexp = 0, mean_sd_nexp = 2,
                        n_exp = 20, n_nexp = 20, smd_denom = "glass_robust")
  expect_equal(x$d, .5)
  expect_equal(x$g, g, tolerance = 1e-12)
  expect_equal(x$g_se, sqrt(vg), tolerance = 1e-12)
  # the variance of d is Bonett's formula at d (metafor SMD1H, correct = FALSE), decided A
  # by the maintainer on 2026-11-17 (gF-03); it was sqrt(vg) / J
  vd <- (0^2 / 2^2) / 19 + 1 / 19 + .5^2 / (2 * 19)
  expect_equal(x$d_se, sqrt(vd), tolerance = 1e-12)
  expect_equal(x$d_se^2, as.numeric(metafor::escalc("SMD1H", m1i = 1, sd1i = 0, n1i = 20, m2i = 0,
                                                    sd2i = 2, n2i = 20, correct = FALSE)$vi),
               tolerance = 1e-12)
  mf <- metafor::escalc("SMD1H", m1i = 1, sd1i = 0, n1i = 20, m2i = 0, sd2i = 2, n2i = 20)
  expect_equal(x$g, as.numeric(mf$yi), tolerance = 1e-12)
  expect_equal(x$g_se^2, as.numeric(mf$vi), tolerance = 1e-12)
  # continuous in the SD: the positive limit is the same number
  y <- es_from_means_sd(mean_exp = 1, mean_sd_exp = 1e-10, mean_nexp = 0, mean_sd_nexp = 2,
                        n_exp = 20, n_nexp = 20, smd_denom = "glass_robust")
  expect_equal(x$d_se, y$d_se, tolerance = 1e-9)
  # a zero CONTROL SD is still refused: it is the denominator
  z <- es_from_means_sd(mean_exp = 1, mean_sd_exp = 1, mean_nexp = 0, mean_sd_nexp = 0,
                        n_exp = 20, n_nexp = 20, smd_denom = "glass_robust")
  expect_true(is.na(z$d))
})

test_that("#6: glass_robust without an experimental SD has no SE, not the pooled model's", {
  x <- es_from_means_sd(mean_exp = 1, mean_sd_exp = NA, mean_nexp = 0, mean_sd_nexp = 2,
                        n_exp = 20, n_nexp = 20, smd_denom = "glass_robust")
  expect_equal(x$d, .5)                      # identified by the control SD alone
  for (v in c("d_se", "d_ci_lo", "g_se", "g_ci_lo", "r_se", "r_ci_lo", "z_se", "z_ci_lo",
              "logor_se", "logor_ci_lo")) {
    expect_true(is.na(x[[v]]), label = v)
  }
  # ordinary Glass needs no experimental SD and is unaffected
  y <- es_from_means_sd(mean_exp = 1, mean_sd_exp = NA, mean_nexp = 0, mean_sd_nexp = 2,
                        n_exp = 20, n_nexp = 20, smd_denom = "glass")
  expect_false(is.na(y$d_se))
  dat <- data.frame(study_id = 1, n_exp = 20, n_nexp = 20, mean_exp = 1, mean_nexp = 0,
                    mean_sd_nexp = 2)
  expect_true(is.na(.summ(dat, "d", smd_denom = "glass_robust")$es_crude))
})
