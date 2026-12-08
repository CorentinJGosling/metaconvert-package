# Second correction round of the broad audit of 59f8bb0 (constats g, corrector L4: checks after the
# computation, the guidance, the continuous routes). One block per finding; the expected values are
# computed without the corrected function (by hand, metafor, or the native column with the same inputs).
skip_on_cran()

.l4_q <- function(e) suppressWarnings(suppressMessages(e))
.l4_s <- function(d, m, ...) .l4_q(summary(.l4_q(convert_df(d, measure = m, verbose = FALSE, ...)),
                                           flags = TRUE, guidance = TRUE))
.l4_col <- function(s, k, sfx = "crude") {
  v <- s[[paste0(k, "_", sfx)]]
  if (is.null(v)) s[[k]] else v
}

test_that("gF-01: an md from its reported SE carries the quantile of its own interval, read by the CI-width check", {
  # n_sample alone: the md keeps the SE the study reports and an interval on 1.96, no flag
  s <- .l4_s(data.frame(study_id = "s", md = 2, md_se = 0.5, n_sample = 12), "md")
  expect_equal(s$es_ci_up_crude - s$es_ci_lo_crude, 2 * qnorm(.975) * 0.5, tolerance = 1e-10)
  expect_false(grepl("CI width inconsistent", s$flags_crude))
  # direct call: one group and the total give the other group, the interval is on t(4) as for the
  # same study written with its two sizes, and the route records that quantile
  a <- .l4_q(es_from_md_se(md = 2, md_se = 0.5, n_exp = 3, n_nexp = NA, n_sample = 6))
  b <- .l4_q(es_from_md_se(md = 2, md_se = 0.5, n_exp = 3, n_nexp = 3))
  expect_equal(c(a$md_ci_lo, a$md_ci_up), c(2 - qt(.975, 4) * 0.5, 2 + qt(.975, 4) * 0.5), tolerance = 1e-10)
  expect_equal(a$d, b$d, tolerance = 1e-12)
  expect_equal(attr(a, "ci_crit")$md, qt(.975, 4), tolerance = 1e-12)
  # the nine routes of the fiche, n_sample 6 to 20 and no group size: no flag
  for (ns in c(6, 12, 20)) {
    d <- data.frame(study_id = paste0("r", 1:5), n_sample = ns,
                    md = c(2, NA, NA, NA, NA), md_se = c(.5, NA, NA, NA, NA),
                    mean_exp = c(NA, 10, NA, NA, NA), mean_nexp = c(NA, 8, NA, NA, NA),
                    mean_se_exp = c(NA, .4, NA, NA, NA), mean_se_nexp = c(NA, .3, NA, NA, NA),
                    mean_change_exp = c(NA, NA, 2, NA, NA), mean_change_nexp = c(NA, NA, .5, NA, NA),
                    mean_change_se_exp = c(NA, NA, .4, NA, NA), mean_change_se_nexp = c(NA, NA, .3, NA, NA),
                    ancova_md = c(NA, NA, NA, 2, NA), ancova_md_se = c(NA, NA, NA, .5, NA),
                    ancova_mean_exp = c(NA, NA, NA, NA, 10), ancova_mean_nexp = c(NA, NA, NA, NA, 8),
                    ancova_mean_se_exp = c(NA, NA, NA, NA, .4), ancova_mean_se_nexp = c(NA, NA, NA, NA, .3))
    s <- .l4_s(d, "md")
    for (sfx in c("crude", "adjusted")) {
      f <- .l4_col(s, "flags", sfx)
      expect_false(any(grepl("CI width inconsistent", f)), info = paste(ns, sfx))
      expect_true(any(is.finite(.l4_col(s, "es", sfx))), info = paste(ns, sfx))
    }
  }
})

test_that("gF-01 (convert_df passes n_sample to the routes of an md from SEs): one group and the total give t(4)", {
  # needs convert_df() to pass n_sample to these routes (fix2/L4/handoff.md, point 1)
  s <- .l4_s(data.frame(study_id = "s", md = 2, md_se = 0.5, n_exp = 3, n_sample = 6), "md")
  expect_equal(c(s$es_ci_lo_crude, s$es_ci_up_crude), c(2 - qt(.975, 4) * 0.5, 2 + qt(.975, 4) * 0.5),
               tolerance = 1e-8)
  expect_false(grepl("CI width inconsistent", s$flags_crude))
})

test_that("gF-02: Glass's delta with a control group of two is not flagged on its own interval", {
  d <- data.frame(study_id = "a", n_exp = c(20, 5), n_nexp = 2, mean_exp = 10, mean_nexp = 8, mean_sd_exp = 2,
                  mean_sd_nexp = 2.5)
  s <- .l4_s(d, "d", smd_denom = "glass")
  # d = 0.8, SE sqrt(1/20 + 1/2 + 0.8^2/4) (metafor SMD1, correct = FALSE, vtype = LS2), interval on t(1)
  expect_equal(s$es_crude[1], 0.8, tolerance = 1e-12)
  expect_equal(s$se_crude[1], sqrt(1 / 20 + 1 / 2 + 0.8^2 / 4), tolerance = 1e-10)
  expect_equal(s$es_ci_up_crude[1] - s$es_ci_lo_crude[1], 2 * qt(.975, 1) * s$se_crude[1], tolerance = 1e-8)
  expect_false(any(grepl("CI width inconsistent", s$flags_crude)))
  # a control group of three is still read on its df
  s3 <- .l4_s(transform(d[1, ], n_nexp = 3), "d", smd_denom = "glass")
  expect_false(grepl("CI width inconsistent", s3$flags_crude))
})

test_that("gF-03: under glass_robust the SE of d is Bonett's at d (metafor SMD1H, correct = FALSE); g unchanged", {
  ctrl <- c(2, 3, 10, 50)
  x <- .l4_q(es_from_means_sd(mean_exp = 12, mean_sd_exp = 3, mean_nexp = 10, mean_sd_nexp = 2.2,
                              n_exp = 10, n_nexp = ctrl, smd_denom = "glass_robust"))
  m0 <- metafor::escalc("SMD1H", m1i = rep(12, 4), sd1i = rep(3, 4), n1i = rep(10, 4), m2i = rep(10, 4),
                        sd2i = rep(2.2, 4), n2i = ctrl, correct = FALSE)
  m1 <- metafor::escalc("SMD1H", m1i = rep(12, 4), sd1i = rep(3, 4), n1i = rep(10, 4), m2i = rep(10, 4),
                        sd2i = rep(2.2, 4), n2i = ctrl)
  expect_equal(x$d, as.numeric(m0$yi), tolerance = 1e-10)
  expect_equal(x$d_se^2, as.numeric(m0$vi), tolerance = 1e-10)
  # by hand at a control group of 10: 9/4.84/9 + 1/9 + (2/2.2)^2/18
  expect_equal(x$d_se[3], sqrt(9 / 4.84 / 9 + 1 / 9 + (2 / 2.2)^2 / 18), tolerance = 1e-10)
  expect_equal(x$g[-1], as.numeric(m1$yi)[-1], tolerance = 1e-8)
  expect_equal(x$g_se[-1]^2, as.numeric(m1$vi)[-1], tolerance = 1e-8)
  expect_true(is.na(x$g[1]))
  # convert_df(): the control group of two keeps d with its SE, 1.2727
  s <- .l4_s(data.frame(study_id = c("c10", "c2"), mean_exp = 12, mean_nexp = 10, mean_sd_exp = 3,
                        mean_sd_nexp = 2.2, n_exp = 10, n_nexp = c(10, 2)), "d", smd_denom = "glass_robust")
  expect_equal(s$se_crude, sqrt(as.numeric(m0$vi)[c(3, 1)]), tolerance = 1e-10)
  expect_false(any(grepl("CI width inconsistent", s$flags_crude)))
})

test_that("gB-02, gB-03: an interval the user route builds is read on its quantile; a printed one is not", {
  d <- data.frame(study_id = "a", user_es_adj = 1.5, user_se_adj = 1.0119, user_es_original_measure_adj = "md",
                  n_exp = 5, n_nexp = 5, n_cov_ancova = 3, cov_outcome_r = 0.6)
  s <- .l4_s(d, "d")
  # md 1.5, SE 1.0119, R 0.6: residual SD 1.6, SD 2, d 0.75, SE sqrt(0.64 x 0.4 + 0.5625/20), t(5)
  expect_equal(s$es_adjusted, 0.75, tolerance = 1e-4)
  expect_equal(s$se_adjusted, sqrt(.4 * .64 + .75^2 / 20), tolerance = 1e-4)
  expect_equal(s$es_ci_up_adjusted - s$es_ci_lo_adjusted, 2 * qt(.975, 5) * s$se_adjusted, tolerance = 1e-8)
  expect_false(grepl("CI width inconsistent", s$flags_adjusted))
  d3 <- data.frame(study_id = "a", user_es_adj = 0.6, user_se_adj = 0.5458, user_es_original_measure_adj = "d",
                   n_exp = 5, n_nexp = 5, n_cov_ancova = 3, cov_outcome_r = 0.6)
  s3 <- .l4_s(d3, "g")
  J5 <- exp(lgamma(5 / 2) - 0.5 * log(5 / 2) - lgamma(4 / 2))
  expect_equal(s3$es_adjusted, 0.6 * J5, tolerance = 1e-8)
  expect_false(grepl("CI width inconsistent", s3$flags_adjusted))
  # guard: a user d with its printed interval and an SE that does not fit it is still flagged
  du <- data.frame(study_id = "u", user_es_crude = 0.5, user_se_crude = 0.05, user_ci_lo_crude = 0.1,
                   user_ci_up_crude = 0.9, user_es_original_measure_crude = "d", n_exp = 30, n_nexp = 30)
  expect_match(.l4_s(du, "d")$flags_crude, "CI width inconsistent with SE", fixed = TRUE)
})

test_that("gD-09: B5 allows the gap of the 0.5 correction of a table with an empty cell", {
  d <- data.frame(study_id = "a", n_cases_exp = 0, n_controls_exp = 121, n_cases_nexp = 7, n_controls_nexp = 45,
                  baseline_risk = .13)
  expect_false(grepl("Minimum possible NNT", .l4_s(d, "nnt")$flags_crude))
  # an error beyond the gap is still named: the exposed risk entered as the baseline risk
  w <- data.frame(study_id = "w", n_cases_exp = 3, n_controls_exp = 97, n_cases_nexp = 20, n_controls_nexp = 80,
                  baseline_risk = .03)
  expect_match(.l4_s(w, "nnt")$flags_crude, "[INVALID] Minimum possible NNT", fixed = TRUE)
  # correct tables with an empty exposed cell beside the control risk printed to 2 decimals
  set.seed(41)
  n1 <- sample(8:150, 60, TRUE); n2 <- sample(8:150, 60, TRUE)
  c2 <- pmax(1, rbinom(60, n2, runif(60, .01, .3)))
  g <- data.frame(study_id = paste0("t", 1:60), n_cases_exp = 0, n_controls_exp = n1, n_cases_nexp = c2,
                  n_controls_nexp = n2 - c2, baseline_risk = round(c2 / n2, 2))
  expect_false(any(grepl("Minimum possible NNT", .l4_s(g, "nnt")$flags_crude)))
})

test_that("gD-10: B6c allows the gap of the 0.5 correction with the group sizes, and says [UNUSUAL] without", {
  # 0/33 against 1/12: metafor's RD on +0.5 counts is 0.1007, printed 0.10, beside 1/12 printed 0.08
  rd_cc <- -as.numeric(metafor::escalc("RD", ai = 0, bi = 33, ci = 1, di = 11)$yi)
  expect_equal(round(rd_cc, 2), 0.10)
  d <- data.frame(study_id = "a", rd = 0.10, rd_se = 0.05, baseline_risk = 0.08, n_exp = 33, n_nexp = 12)
  expect_false(grepl("baseline risk allows", .l4_s(d, "rd")$flags_crude))
  expect_false(grepl("Minimum possible NNT", .l4_s(d, "nnt")$flags_crude))
  d0 <- d[, c("study_id", "rd", "rd_se", "baseline_risk")]
  expect_match(.l4_s(d0, "rd")$flags_crude, "[UNUSUAL] Risk difference beyond what the baseline risk allows",
               fixed = TRUE)
  expect_match(.l4_s(d0, "nnt")$flags_crude, "[UNUSUAL] Minimum possible NNT", fixed = TRUE)
  # without the sizes, a gap no correction can open (at most 0.5 / 2) stays [INVALID]
  expect_match(.l4_s(transform(d0, rd = 0.6), "rd")$flags_crude,
               "[INVALID] Risk difference beyond what the baseline risk allows", fixed = TRUE)
  # beyond the gap, with the sizes: [INVALID] on either side
  expect_match(.l4_s(transform(d, rd = 0.2), "rd")$flags_crude,
               "[INVALID] Risk difference beyond what the baseline risk allows", fixed = TRUE)
  expect_match(.l4_s(transform(d, rd = -0.98), "rd")$flags_crude,
               "[INVALID] Risk difference beyond what the baseline risk allows", fixed = TRUE)
  # escalc-corrected rare tables with their sizes: no flag
  set.seed(20261117)
  m1 <- sample(10:200, 80, TRUE); m2 <- sample(10:200, 80, TRUE)
  c2 <- pmax(1, rbinom(80, m2, runif(80, 0.01, 0.15)))
  es <- metafor::escalc("RD", ai = rep(0, 80), bi = m1, ci = c2, di = m2 - c2)
  g <- data.frame(study_id = paste0("b", 1:80), rd = round(-as.numeric(es$yi), 2),
                  rd_se = round(sqrt(as.numeric(es$vi)), 3), baseline_risk = round(c2 / m2, 2), n_exp = m1, n_nexp = m2)
  expect_false(any(grepl("baseline risk allows", .l4_s(g, "rd")$flags_crude)))
})

test_that("gD-01: B6c reads an NNT entered as a user value, as B5 does", {
  d <- data.frame(study_id = "c1", user_es_crude = 2.5, user_ci_lo_crude = 2, user_ci_up_crude = 3.4,
                  user_es_original_measure_crude = "nnt", baseline_risk = 0.3, n_exp = 50, n_nexp = 50)
  f <- .l4_s(d, "rd")$flags_crude
  expect_match(f, "[INVALID] Risk difference beyond what the baseline risk allows: rd = 0.4", fixed = TRUE)
  expect_match(.l4_s(d, "nnt")$flags_crude, "[INVALID] Minimum possible NNT = 3.3", fixed = TRUE)
  # an NNT of 4 printed as an integer is read to 0.5: 1/4.5 = 0.222 beside a risk of 0.2 (pad 0.005)
  d4 <- transform(d, user_es_crude = 4, user_ci_lo_crude = 3, user_ci_up_crude = 5.9, baseline_risk = .2)
  expect_match(.l4_s(d4, "rd")$flags_crude, "baseline risk allows", fixed = TRUE)
  d5 <- transform(d4, user_es_crude = 5)
  expect_false(grepl("baseline risk allows", .l4_s(d5, "rd")$flags_crude))
})

test_that("gD-04: E1 and E3 say they are r-sensitive when an estimate comes from the pre/post means at an assumed r", {
  row <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, mean_pre_exp = 10, mean_exp = 17, mean_pre_sd_exp = 4,
                    mean_sd_exp = 4, mean_pre_nexp = 10, mean_nexp = 10, mean_pre_sd_nexp = 4, mean_sd_nexp = 4)
  # (an endpoint and a pre/post route are two estimands: E14 replaces E1 / E3 on such a pair since QH14 of
  # the broad audit of 59f8bb0, 2026-11-22. Under morris_dz at the default r the pair is no longer
  # compared at all since fG-03 of the verification of 2026-11-22: re-pinned on d_rm, which reads r
  # when the pre and post SDs differ. Baselines 15 and 10, follow-ups 17 and 10, SDs 4 then 6: the
  # endpoint d 7 / 6 = 1.17 against a d_rm near 0.35 at r = 0.8, about 3.7 SEs of a baseline difference)
  row_rm <- data.frame(study_id = "a", n_exp = 40, n_nexp = 40, mean_pre_exp = 15, mean_exp = 17, mean_pre_sd_exp = 4,
                       mean_sd_exp = 6, mean_pre_nexp = 10, mean_nexp = 10, mean_pre_sd_nexp = 4, mean_sd_nexp = 6)
  s <- .l4_s(row_rm, "d", pre_post_to_smd = "morris_drm")
  f <- strsplit(s$flags_crude, "; ", fixed = TRUE)[[1]]
  e <- grep("High dispersion|Large min-max|differ beyond chance", f, value = TRUE)
  expect_true(length(e) >= 1)
  # (re-pinned in the seventh round, bD-06 = A: the r note of an E14 pair is read on its verdict. Here d_rm is 0.343
  # at r 0.8, 0.378 at 0.5 and 0.134 at 0.99: (1.1667 - d_rm) / sqrt(2 / 40) = 3.68, 3.53, 4.62, the verdict does not
  # move and the pair has no note. With the follow-up SDs 20 for baselines 10 and changes 4 and -2 at 100 / 100 the
  # verdict moves between r 0.8 (3.66) and 0.5 (3.21): the note stays)
  drm_l4 <- function(D, s0, s1, r) D * sqrt(2 * (1 - r)) / sqrt(s0^2 + s1^2 - 2 * r * s0 * s1)
  for (r in c(0.5, 0.8, 0.99)) expect_gt((7 / 6 - drm_l4(2, 4, 6, r)) / sqrt(2 / 40), 3.29)
  expect_false(any(grepl("r-sensitive", e)))
  row_mv <- data.frame(study_id = "b", n_exp = 100, n_nexp = 100, mean_pre_exp = 60, mean_pre_sd_exp = 10, mean_exp = 64,
                       mean_sd_exp = 20, mean_pre_nexp = 50, mean_pre_sd_nexp = 10, mean_nexp = 48, mean_sd_nexp = 20)
  expect_lt((0.8 - (drm_l4(4, 10, 20, 0.5) - drm_l4(-2, 10, 20, 0.5))) / sqrt(2 / 100), 3.29)
  fm <- strsplit(.l4_s(row_mv, "d", pre_post_to_smd = "morris_drm")$flags_crude, "; ", fixed = TRUE)[[1]]
  em <- grep("differ beyond chance", fm, value = TRUE)
  expect_length(em, 1L)
  # (re-pinned by eB3 of 2.0.3: E14 reads that pair on its mean difference, 6 against 16, a gap of 10 = the baseline
  # difference, which reads no correlation: no note. The rule of the note is read on a Cohen's d beside mean changes,
  # bD-06 of test-audit-2026-11-27-r1.R)
  expect_match(em, "md = 6 and 16, a difference of 10 (9 beyond the rounding of the printed values)", fixed = TRUE)
  expect_false(any(grepl("r-sensitive", em)))
  # the estimate does move with r: d_z = 7 / (4 sqrt(2 (1 - r)))
  a <- .l4_q(es_from_means_sd_pre_post(10, 17, 4, 4, 10, 10, 4, 4, 40, 40, .8, .8, pre_post_to_smd = "morris_dz"))
  expect_equal(a$d, 7 / (4 * sqrt(2 * .2)), tolerance = 1e-10)
  # under bonett the estimate does not read r and no note is added
  sb <- .l4_s(row, "d")
  fb <- strsplit(sb$flags_crude, "; ", fixed = TRUE)[[1]]
  expect_false(any(grepl("r-sensitive", grep("High dispersion|Large min-max|differ beyond chance", fb, value = TRUE))))
})

test_that("gD-02: a native risk ratio whose exposed risk is outside 0 to 1 is said, and no guidance sends to absent warnings", {
  d <- data.frame(study_id = "a", rr = 4, logrr_se = .2, baseline_risk = .3, n_exp = 50, n_nexp = 50)
  for (m in c("rd", "nnt")) {
    g <- .l4_s(d, m)$es_guidance_crude
    expect_match(g, "exposed group", fixed = TRUE, info = m)
    expect_false(grepl("warnings of convert_df", g, fixed = TRUE), info = m)
  }
  # the text of a complete input whose cause nothing names says so without a pointer to warnings
  expect_false(grepl("warnings", .guidance_unnamed_cause("x"), fixed = TRUE))
  d0 <- data.frame(study_id = "z", rr = 2, logrr_se = .2, baseline_risk = 0, n_exp = 50, n_nexp = 50)
  g0 <- .l4_s(d0, "rd")$es_guidance_crude
  expect_false(grepl("warnings of convert_df", g0, fixed = TRUE))
  # the same for a user value read without a named cause (a risk ratio beside a baseline risk of 0)
  du <- data.frame(study_id = "u", user_es_crude = 2, user_se_crude = .3, user_es_original_measure_crude = "rr",
                   baseline_risk = 0)
  gu <- .l4_s(du, "rd")$es_guidance_crude
  expect_match(gu, "gives no 'rd'", fixed = TRUE)
  expect_false(grepl("warnings of convert_df", gu, fixed = TRUE))
})

test_that("gD-03: a partial risk difference beyond its baseline risk is said under or and rr, without asking an SE", {
  d <- data.frame(study_id = "a", rd = .4, baseline_risk = .3)
  for (m in c("or", "rr")) {
    g <- .l4_s(d, m)$es_guidance_crude
    expect_match(g, "(baseline_risk - rd) of -0.1", fixed = TRUE, info = m)
    expect_false(grepl("rd_se|rd_pval|rd_ci", g), info = m)
  }
})

test_that("gD-05: an ANCOVA without residual df is said in the layouts without a suffix", {
  d <- data.frame(study_id = "a", ancova_t = 2.5, n_exp = 50, n_nexp = 50, cov_outcome_r = .3, n_cov_ancova = 98)
  for (lay in list(list(split_adjusted = FALSE), list(format_adjusted = "long"))) {
    s <- do.call(.l4_s, c(list(d, "d"), lay))
    expect_false(any(startsWith(s$es_guidance, "No partial input data found")))
    expect_true(any(grepl("leaves no residual degrees of freedom", s$es_guidance, fixed = TRUE)))
  }
})

test_that("gD-06: the guidance of a 2x2 table with an empty cell under r names the cell", {
  d <- data.frame(study_id = "t", n_cases_exp = 0, n_controls_exp = 107, n_cases_nexp = 84, n_controls_nexp = 101)
  s <- .l4_s(d, "r")
  expect_true(is.na(s$es_crude))
  expect_match(s$es_guidance_crude, "2x2 table with an empty cell", fixed = TRUE)
  expect_false(grepl("do not name", s$es_guidance_crude, fixed = TRUE))
})

test_that("gD-07: the guidance of a complete input withdraws only the sisters of a named cause", {
  d <- data.frame(study_id = "A", n_exp = 2, n_nexp = 60, mean_change_exp = 2, mean_change_nexp = .5,
                  mean_change_ci_lo_exp = 1.05, mean_change_ci_up_exp = 2.95, mean_change_ci_lo_nexp = -.27,
                  mean_change_ci_up_nexp = 1.27, r_pre_post_exp = .6, r_pre_post_nexp = .6)
  g <- .l4_s(d, "z")$es_guidance_crude
  expect_match(g, "mean_change_sd_exp", fixed = TRUE)
  # following it gives the estimate (z 0.1983, SE 0.3144 on the audit's row)
  s2 <- .l4_s(transform(d, mean_change_sd_exp = 3, mean_change_sd_nexp = 3), "z")
  expect_equal(s2$es_crude, 0.1983, tolerance = 1e-3)
  # a group of one, means and the md interval: the advices that read no column of the cause are
  # offered under z (lot 3 of 2.0.2: the cause is the note of the record on the value, a biserial
  # correlation beyond 1, which withdraws no sister, Q-R2-1; and the group of one gives only its
  # mean, so V16 is the note on its size, answer A. The three advices offered each give a z once
  # followed, mean_sd_nexp = 2.5 gives 0.331, and md_sd comes fourth, past the limit of three)
  B <- data.frame(study_id = "B", n_exp = 1, n_nexp = 60, mean_exp = 10, mean_nexp = 8, md_ci_lo = .77,
                  md_ci_up = 3.23, md = 2)
  gB <- .l4_s(B, "z")$es_guidance_crude
  expect_match(gB, "Means + SDs of two groups: add 'mean_sd_nexp'", fixed = TRUE)
  expect_match(gB, "Means + pooled SD: add 'mean_sd_pooled'", fixed = TRUE)
  expect_equal(.l4_s(transform(B, mean_sd_nexp = 2.5), "z")$es_crude, 0.3308, tolerance = 1e-3)
  # a named cause still withdraws its sisters: a group of one participant under md, whose SE or
  # interval no route reads
  d1 <- data.frame(study_id = "o", n_exp = 1, n_nexp = 20, mean_exp = 10, mean_nexp = 8, mean_sd_nexp = 2.5)
  g1 <- .l4_s(d1, "md")$es_guidance_crude
  expect_match(g1, "n_exp = 1", fixed = TRUE)
  expect_false(grepl("mean_se_exp|mean_ci_lo_exp", g1))
})

test_that("gD-11: under md the ANCOVA routes are not asked for cov_outcome_r", {
  d <- data.frame(study_id = "a", n_exp = 40, n_nexp = 60, ancova_md = 2)
  g <- .l4_s(d, "md")$es_guidance_adjusted
  expect_match(g, "add 'ancova_md_sd'", fixed = TRUE)
  expect_false(grepl("cov_outcome_r", g, fixed = TRUE))
  s <- .l4_s(transform(d, ancova_md_sd = 3), "md")
  expect_equal(s$es_adjusted, 2)
  expect_equal(s$se_adjusted, 3 * sqrt(1 / 40 + 1 / 60), tolerance = 1e-10)
  # the route whose md needs it (the crude pooled SD of adjusted means) still asks it
  expect_false("ancova_means_sd_pooled" %in% .guidance_md_without_r())
  expect_true(all(c("ancova_md_sd", "ancova_md_se", "ancova_means_sd") %in% .guidance_md_without_r()))
})

test_that("gG-07: under or_to_cor = 'lipsey_cooper' the odds-ratio routes ask for the total", {
  d <- data.frame(study_id = "a", or = 2.83, or_ci_lo = 1.36, or_ci_up = 6.17)
  g <- .l4_s(d, "r", or_to_cor = "lipsey_cooper")$es_guidance_crude
  expect_match(g, "Odds ratio + confidence interval [complete input]: only add 'n_sample'", fixed = TRUE)
  expect_false(grepl("do not name", g, fixed = TRUE))
  s <- .l4_s(transform(d, n_sample = 300), "r", or_to_cor = "lipsey_cooper")
  expect_equal(s$es_crude, 0.2756568, tolerance = 1e-6)
})

test_that("gB-01 (guidance): a Grant conversion refused for the bound of the interval does not say the value is out of 0 to 1", {
  d <- data.frame(study_id = "a", user_es_crude = 3, user_se_crude = 0.3, user_es_original_measure_crude = "rr",
                  baseline_risk = 0.2)
  g <- .l4_s(d, "or", rr_to_or = "grant")$es_guidance_crude
  expect_false(grepl("outside 0 to 1", g, fixed = TRUE))
  expect_match(g, "upper bound of its interval", fixed = TRUE)
})
