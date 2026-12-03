# Checks of the computed effect sizes (Tier 2), summary() and the missing-data guidance, from
# the audit of the diff 8b318e1..079b3b0 (audit/2026-11-07-diff-audit, corrector F5). Every
# block fails on tree_079b3b0. Expected values are computed by hand beside each one; for the
# guidance, the advice is followed (the columns it names are added) and an estimate must
# come out.
skip_on_cran()

.f5_q <- function(expr) suppressWarnings(suppressMessages(expr))
.f5_conv <- function(d, m, ...) .f5_q(convert_df(d, measure = m, verbose = FALSE, ...))
.f5_sum <- function(d, m, ..., sargs = list(flags = TRUE, guidance = TRUE)) {
  .f5_q(do.call(summary, c(list(.f5_conv(d, m, ...)), sargs)))
}
.f5_prec <- "Precision disagreement between estimates"
# a correct crude / ANCOVA pair: endpoint SD 1, residual SD sqrt(1 - R^2) (the residual SD
# of an outcome whose correlation with the covariate is R), d = md
.f5_anc <- function(n, md, R, sdr = sqrt(1 - R^2)) {
  data.frame(study_id = "A", n_exp = n, n_nexp = n, mean_exp = md, mean_sd_exp = 1,
             mean_nexp = 0, mean_sd_nexp = 1, ancova_mean_exp = md, ancova_mean_sd_exp = sdr,
             ancova_mean_nexp = 0, ancova_mean_sd_nexp = sdr, cov_outcome_r = R)
}

test_that("mE-01: E10 brings an adjusted SE back on its leading term under r and z too", {
  # Independent arithmetic (Borenstein 2009, eq. 12.26): var(d_adj) = (1 - R^2) L + d^2 / (2N),
  # var(d_crude) = L + d^2 / (2N), L = 1/n1 + 1/n2. The conversion to r and to z multiplies
  # the variance by var(d) / var_crude(d) at one d, so the adjusted r SE brought back on the
  # leading term equals the crude one: ratio 1. Divided as a whole by sqrt(1 - R^2) it
  # stays above 2 here:
  L <- 2 / 100; d <- 2; N <- 200; R <- 0.95
  whole <- sqrt(((1 - R^2) * L + d^2 / (2 * N)) / (L + d^2 / (2 * N))) / sqrt(1 - R^2)
  expect_gt(whole, 2)
  for (m in c("d", "g", "or", "r", "z")) {
    s <- .f5_sum(.f5_anc(100, 2, 0.95), m, split_adjusted = FALSE)
    expect_false(grepl(.f5_prec, s$flags, fixed = TRUE), info = m)
  }
  s <- .f5_sum(.f5_anc(100, 2, 0.95), "r", split_adjusted = FALSE, smd_to_cor = "lipsey_cooper")
  expect_false(grepl(.f5_prec, s$flags, fixed = TRUE))
  # an adjusted d of 0.5 entered with an SE two or three times too small is still reported
  # under r and z (its correct SE is sqrt((1 - R^2) L + d^2 / (2N)))
  se_ok <- sqrt((1 - 0.95^2) * L + 0.25 / 400)
  base <- data.frame(study_id = "A", n_exp = 100, n_nexp = 100, mean_exp = 0.5, mean_sd_exp = 1,
                     mean_nexp = 0, mean_sd_nexp = 1, cov_outcome_r = 0.95, user_es_adj = 0.5,
                     user_se_adj = se_ok / 3, user_es_original_measure_adj = "d")
  for (div in c(2, 3)) {
    base$user_se_adj <- se_ok / div
    for (m in c("d", "r", "z")) {
      expect_true(grepl(.f5_prec, .f5_sum(base, m, split_adjusted = FALSE)$flags, fixed = TRUE),
                  info = paste(m, div))
    }
  }
  # and with its correct SE it is not
  ok <- base; ok$user_se_adj <- se_ok
  for (m in c("d", "r", "z")) {
    expect_false(grepl(.f5_prec, .f5_sum(ok, m, split_adjusted = FALSE)$flags, fixed = TRUE), info = m)
  }
})

test_that("mE-02: E10 prints the ratio it compares with the threshold", {
  # an ANCOVA reported with the SE of the unadjusted analysis: d 0.5, n 100 / 100, R 0.9.
  # Brought back: sqrt((se^2 - d^2/(2N)) / (1 - R^2) + d^2/(2N)) / se = 2.27
  se <- sqrt(2 / 100 + 0.25 / 400)
  eff <- sqrt((se^2 - 0.25 / 400) / (1 - 0.81) + 0.25 / 400) / se
  expect_equal(round(eff, 1), 2.3)
  f <- metaConvert:::.flag_internal_consistency(2, 0, 1, 0, metaConvert:::.default_flag_options(), "d",
        "ancova_means_sd", "means_sd", min_es = 0.5, max_es = 0.5, min_se = se, max_se = se,
        cov_r = 0.9, n_two = 200)[[1]]
  m <- f[grepl(.f5_prec, f, fixed = TRUE)]
  expect_length(m, 1)
  expect_match(m, "ratio 2.3 once the adjusted SE is brought back to the scale of the crude one with cov_outcome_r (threshold: 2)",
               fixed = TRUE)
  # md, n 10 / 100, SD 3 / 1, an interval of width 2 x 1.96 x 0.1, read on t(108) by the
  # md_ci route (SE 0.0989): the Welch SE of the means (0.954) is divided by its ratio to
  # the pooled-SD SE of the same arms, sp sqrt(1/10 + 1/100), so the ratio compared is
  # 0.428 / 0.0989 = 4.3 (9.6 before the division)
  sp <- sqrt((9 * 9 + 99 * 1) / 108)
  se_ci <- 2 * 1.96 * 0.1 / (2 * qt(0.975, 108))
  eff_md <- sp * sqrt(1 / 10 + 1 / 100) / se_ci
  expect_equal(round(eff_md, 1), 4.3)
  d <- data.frame(study_id = "A", n_exp = 10, n_nexp = 100, mean_exp = 11, mean_nexp = 10,
                  mean_sd_exp = 3, mean_sd_nexp = 1, md = 1, md_ci_lo = 1 - 1.96 * 0.1,
                  md_ci_up = 1 + 1.96 * 0.1)
  fl <- .f5_sum(d, "md")$flags_crude
  expect_match(fl, paste0("SE = 0.954 (means_sd) vs 0.099 (md_ci), ratio 4.3 once the difference ",
                          "between a Welch and a pooled-SD standard error is set aside (threshold: 2)"),
               fixed = TRUE)
  # nothing is added when the ratio compared is the ratio of the two SEs shown
  e <- data.frame(study_id = "B", n_exp = 60, n_nexp = 60, mean_exp = 52, mean_nexp = 50,
                  mean_sd_exp = 10, mean_sd_nexp = 10, md = 2, md_se = 0.4)
  expect_match(.f5_sum(e, "md")$flags_crude, "ratio 4.6 (threshold: 2)", fixed = TRUE)
})

test_that("mE-03: the guidance names a group size of 0 or fewer kept under correct_inputs = FALSE", {
  b <- data.frame(study_id = "a", n_exp = 0, n_nexp = 20, mean_exp = 5, mean_sd_exp = 2,
                  mean_nexp = 4, mean_sd_nexp = 2)
  for (v in c(0, -10)) {
    b$n_exp <- v
    g <- .f5_sum(b, "d", correct_inputs = FALSE)$es_guidance_crude
    expect_match(g, sprintf("'n_exp' = %g is read as missing (a group needs at least one participant)", v),
                 fixed = TRUE)
    # it asks for the size, not for columns that leave the row without an estimate
    expect_match(g, "Means + SDs of two groups [complete input]: only add 'n_exp'", fixed = TRUE)
  }
  b$n_exp <- 20
  expect_equal(.f5_sum(b, "d", correct_inputs = FALSE)$es_crude, 0.5)   # (5 - 4) / 2
  p <- data.frame(study_id = "a", pearson_r = 0.3, n_sample = 0)
  g <- .f5_sum(p, "r", correct_inputs = FALSE)$es_guidance_crude
  expect_match(g, "only add 'n_sample'", fixed = TRUE)
  expect_match(g, "'n_sample' = 0 is read as missing", fixed = TRUE)
  # a negative count of a 2x2 table is read as missing too (a count of 0 is data)
  t2 <- data.frame(study_id = "a", n_exp = 50, n_nexp = 50, n_cases_exp = -10, n_cases_nexp = 20)
  g <- .f5_sum(t2, "or", correct_inputs = FALSE)$es_guidance_crude
  expect_match(g, "'n_cases_exp' = -10 is read as missing (a count cannot be negative)", fixed = TRUE)
})

test_that("mE-04: a correlation at n_sample <= 3 is told that its sample size is too small", {
  msg <- "'n_sample' = 3 is too small (a correlation needs n_sample above 3 for its standard error)"
  u <- data.frame(study_id = "a", user_es_crude = 0.3, user_ci_lo_crude = 0.1, user_ci_up_crude = 0.48,
                  user_es_original_measure_crude = "r", n_sample = 3)
  g <- .f5_sum(u, "d")$es_guidance_crude
  expect_match(g, msg, fixed = TRUE)
  expect_false(grepl("cannot be converted", g, fixed = TRUE))
  for (m in c("d", "r")) {
    g <- .f5_sum(data.frame(study_id = "a", pearson_r = 0.3, n_sample = 3), m)$es_guidance_crude
    expect_match(g, paste0(msg, ", so 'pearson_r' gives no effect size"), fixed = TRUE)
  }
  # what the message asks for: a sample size above 3, (1 - r^2) / sqrt(n - 1) at n = 4
  s <- .f5_sum(data.frame(study_id = "a", pearson_r = 0.3, n_sample = 4), "r")
  expect_equal(s$se_crude, (1 - 0.09) / sqrt(3), tolerance = 1e-10)
})

test_that("mE-05: the guidance of an adjusted user value is the same in the three layouts", {
  d <- data.frame(study_id = "a", user_es_adj = 1.5, user_ci_lo_adj = 0.2, user_ci_up_adj = 0.6,
                  user_es_original_measure_adj = "r", n_sample = 50)
  for (ci in c(TRUE, FALSE)) {
    w <- .f5_sum(d, "r", correct_inputs = ci)$es_guidance_adjusted
    l <- .f5_sum(d, "r", correct_inputs = ci, format_adjusted = "long")$es_guidance
    u <- .f5_sum(d, "r", correct_inputs = ci, split_adjusted = FALSE)$es_guidance
    expect_match(w, "'user_es_adj'", fixed = TRUE)
    expect_identical(l, w, info = paste("correct_inputs", ci))
    expect_identical(u, w, info = paste("correct_inputs", ci))
  }
})

test_that("mE-06: an interval entered alone and set to missing is not called an entered value", {
  for (ci in list(c(0.8, 0.2), c(0.5, 0.5))) {
    a <- data.frame(study_id = "a", user_ci_lo_crude = ci[1], user_ci_up_crude = ci[2],
                    user_es_original_measure_crude = "d", n_exp = 30, n_nexp = 30)
    g <- .f5_sum(a, "d")$es_guidance_crude
    expect_false(grepl("The value entered", g, fixed = TRUE))
    expect_match(g, "The confidence interval entered in 'user_ci_lo_crude' and 'user_ci_up_crude' was set to missing",
                 fixed = TRUE)
  }
  # following the advice (a valid interval) gives the midpoint 0.5
  a$user_ci_lo_crude <- 0.2; a$user_ci_up_crude <- 0.8
  expect_equal(.f5_sum(a, "d")$es_crude, 0.5)
})

test_that("mD-03 / mE-07: a user value outside the range of its type is never told it 'cannot be converted' (sweep over the types)", {
  # The types a user value can be entered as, classified as bounded (out-of-range values,
  # the measure the row is analysed under) or not: a type added later without a decision
  # here fails the block. Under correct_inputs = FALSE the value reaches the route, which
  # refuses it, and the guidance must name its range.
  types <- union(metaConvert:::.known_es_types(), metaConvert:::.user_other_measures())
  unbounded <- c("d", "g", "md", "logor", "logrr", "z", "logirr", "dw", "gw", "mdw", "loghr",
                 "zp", "logvr", "logcvr", "sem")
  dom <- list(
    r = list(m = "r", vals = c(-1.5, 1.5), lab = "a correlation"),
    rp = list(m = "rp", vals = c(1.3), lab = "a partial correlation"),
    rd = list(m = "rd", vals = c(-15, 15), lab = "a risk difference"),
    prop = list(m = "prop", vals = c(-0.1, 1.2), lab = "a proportion"),
    alpha = list(m = "alpha", vals = c(1.05), lab = "an alpha coefficient"),
    omega = list(m = "omega", vals = c(-0.2, 1.1), lab = "an omega coefficient"),
    icc = list(m = "icc", vals = c(-1.5, 1.1), lab = "an ICC"),
    or = list(m = "or", vals = c(-2, 0), lab = "an odds ratio"),
    rr = list(m = "rr", vals = c(-2, 0), lab = "a risk ratio"),
    irr = list(m = "irr", vals = c(-2), lab = "an incidence rate ratio"),
    hr = list(m = "hr", vals = c(-2), lab = "a hazard ratio"),
    nnt = list(m = "nnt", vals = c(-0.5, 0.5), lab = "a number needed to treat"))
  expect_setequal(c(names(dom), unbounded), types)
  for (t in names(dom)) {
    v <- dom[[t]]$vals
    d <- data.frame(study_id = paste0("s", seq_along(v)), n_exp = 50, n_nexp = 50, n_sample = 100,
                    user_es_crude = v, user_ci_lo_crude = v - 0.01, user_ci_up_crude = v + 0.01,
                    user_es_original_measure_crude = t)
    g <- .f5_sum(d, dom[[t]]$m, correct_inputs = FALSE, alpha_to_es = "raw", omega_to_es = "raw",
                 icc_to_es = "raw")$es_guidance_crude
    for (k in seq_along(v)) {
      expect_false(grepl("cannot be converted", g[k], fixed = TRUE), info = paste(t, v[k]))
      expect_match(g[k], paste0("lies outside the range of ", dom[[t]]$lab), fixed = TRUE,
                   info = paste(t, v[k]))
    }
    # with an empty label the value is read as the measure requested (the route's
    # passthrough), under the measures whose name is a bounded type
    if (t %in% c("r", "rp", "rd", "nnt", "prop", "alpha", "omega", "icc")) {
      d$user_es_original_measure_crude <- NA_character_
      g <- .f5_sum(d, dom[[t]]$m, correct_inputs = FALSE, alpha_to_es = "raw", omega_to_es = "raw",
                   icc_to_es = "raw")$es_guidance_crude
      for (k in seq_along(v)) {
        expect_match(g[k], paste0("with no type entered, read as '", t, "', the measure requested) lies ",
                                  "outside the range of ", dom[[t]]$lab), fixed = TRUE, info = paste("blank", t, v[k]))
      }
    }
  }
})

test_that("mE-08: under sem, a reliability set to missing by the input checks is named, not asked for again", {
  cases <- list(
    data.frame(study_id = "a", scale_sd = 10, icc = 1.2, n_sample = 50, n_measurements = 2),
    data.frame(study_id = "a", scale_sd = 10, icc = -1.5, n_sample = 50, n_measurements = 2),
    data.frame(study_id = "a", scale_sd = 10, cronbach_alpha = 1.1, n_sample = 50, n_items = 10),
    data.frame(study_id = "a", scale_sd = 10, omega = 1.2, n_sample = 50, n_items = 10),
    data.frame(study_id = "a", scale_sd = 10, omega = -0.1, n_sample = 50, n_items = 10))
  for (k in seq_along(cases)) {
    for (ci in c(TRUE, FALSE)) {
      g <- .f5_sum(cases[[k]], "sem", correct_inputs = ci)$es_guidance_crude
      expect_false(grepl("add 'cronbach_alpha'|add 'omega'|add 'icc'", g), info = paste(k, ci))
      expect_match(g, "is outside [0, 1), and SD x sqrt(1 - ", fixed = TRUE, info = paste(k, ci))
    }
  }
  # a value inside [0, 1) gives the SEM, SD sqrt(1 - ICC) = 10 x 0.4 on the raw scale
  ok <- cases[[1]]; ok$icc <- 0.84
  expect_equal(.f5_sum(ok, "sem", sem_to_es = "raw")$es_crude, 4, tolerance = 1e-10)
})

test_that("Q6 (mB-01): under dw / gw an entered value without SE points to paired_d_exp, and the guidance does not ask for an SE the sizes give", {
  q <- data.frame(study_id = "a", user_es_crude = 0.5, user_es_original_measure_crude = "d",
                  n_exp = 30, n_nexp = 30)
  ptr_d <- "enter a within-group d reported by the study in 'paired_d_exp' with 'paired_d_type'"
  ptr_g <- "enter a within-group d or g reported by the study in 'paired_d_exp' or 'paired_g_exp' with 'paired_d_type'"
  s <- .f5_sum(q, "dw")
  expect_match(s$flags_crude, paste0("[INFO] Entered effect not used: 'user_es_crude' has neither a ",
                                     "standard error nor a confidence interval, so it gives no estimate - ", ptr_d),
               fixed = TRUE)
  expect_match(s$es_guidance_crude, ptr_d, fixed = TRUE)
  s <- .f5_sum(q, "gw")
  # re-pinned by the audit of 2026-11-07b (kD-11, and kD-10 as revised by its verifier): a d
  # does not reach gw, with or without an SE (the route no longer fills the g column summary()
  # reads under gw with the between-group g), so it gets no "Entered effect not used" note; a g
  # does, and gets the pointer
  expect_false(grepl("Entered effect not used", s$flags_crude, fixed = TRUE))
  expect_match(s$es_guidance_crude, ptr_g, fixed = TRUE)
  qg <- q; qg$user_es_original_measure_crude <- "g"
  expect_match(.f5_sum(qg, "gw")$flags_crude, ptr_g, fixed = TRUE)
  # under mdw nothing more is said
  expect_false(grepl("paired_d_exp", .f5_sum(q, "mdw")$flags_crude, fixed = TRUE))
  # following the advice: a change-score d of 0.5 at n = 30 read on the change-score metric
  # is the paired t route's d = t / sqrt(n), returned as it is under morris_dz
  p <- data.frame(study_id = "a", n_exp = 30, paired_d_exp = 0.5, paired_d_type = "change_score")
  expect_equal(.f5_sum(p, "dw", pre_post_to_smd = "morris_dz")$es_crude, 0.5, tolerance = 1e-10)
  # Under d and g a value typed 'd' or 'g' without SE takes the SE of its group sizes, and
  # under r and z an r or z the SE of its sample size: the sizes are then a source of its
  # variance, and the guidance does not ask such a row for an SE. Under dw it still does.
  near <- function(row, measure, type) {
    mc <- metaConvert:::.method_required_columns()
    metaConvert:::.diagnose_missing_data(
      row, "user_input_crude", metaConvert:::.row_required_columns(mc, row, measure, type))
  }
  b <- list(user_es_crude = 0.5, user_es_original_measure_crude = "d", n_exp = 40, n_nexp = 60)
  # re-pinned by the broad audit of 59f8bb0 (hX-06): a complete input is no longer "No partial
  # input data found" but said complete; the point pinned here, no SE asked, is unchanged
  expect_match(near(b, "d", "d"), "[complete input] gives no effect size", fixed = TRUE)
  expect_false(grepl("add '", near(b, "d", "d"), fixed = TRUE))
  expect_match(near(b[c("user_es_crude", "n_exp", "n_nexp")], "d", NA_character_),
               "only add 'user_es_original_measure_crude'$")
  expect_match(near(b, "dw", "d"), "only add 'user_se_crude'", fixed = TRUE)
  r <- list(user_es_crude = 0.3, user_es_original_measure_crude = "r", n_sample = 50)
  expect_match(near(r, "r", "r"), "[complete input] gives no effect size", fixed = TRUE)
  expect_false(grepl("add '", near(r, "r", "r"), fixed = TRUE))
  # what the sizes give: sqrt(1/40 + 1/60 + 0.25/200) = 0.2072, (1 - 0.09) / sqrt(49) = 0.13
  expect_equal(.f5_sum(as.data.frame(b), "d")$se_crude, sqrt(1 / 40 + 1 / 60 + 0.25 / 200), tolerance = 1e-10)
  expect_equal(.f5_sum(as.data.frame(r), "r")$se_crude, (1 - 0.09) / sqrt(49), tolerance = 1e-10)
})

test_that("mE-10: ?summary.metaConvert says how E10 brings an adjusted SE back", {
  root <- getNamespaceInfo("metaConvert", "path")
  f <- file.path(root, "R", "functions_summary.R")
  skip_if_not(file.exists(f), "package sources not available")
  src <- readLines(f, warn = FALSE)
  src <- gsub("\\s+", " ", paste(sub("^#'\\s?", "", src[startsWith(src, "#'")]), collapse = " "))
  expect_false(grepl("its standard error being first divided by", src, fixed = TRUE))
  # re-pinned on 2026-12-02 (the help pages in the maintainer's style): the formula of the
  # leading term and the sentence on the ratio reported were cut (the message prints the
  # ratio compared), the page says that the SE is brought back to the crude scale
  expect_match(src, paste0("With `split_adjusted = FALSE`, an adjusted estimate is compared with a ",
                           "crude one only when `cov_outcome_r` is known. Its standard error is first ",
                           "brought back to the scale of the crude one"), fixed = TRUE)
  expect_false(grepl("that does not depend on the effect is divided by", src, fixed = TRUE))
  # the floor-effect check under scale_metric = 'item_mean' (Q3 = B of the audit of
  # 2026-11-07, coded at the input checks; the F1 and F4 handoffs)
  expect_match(src, paste0("Under 'item_mean', when the range of one item is not given, the possible ",
                           "range of the score is taken as the range of one item if `scale_mean` lies ",
                           "inside it, and the check is not run if it does not"), fixed = TRUE)
})
