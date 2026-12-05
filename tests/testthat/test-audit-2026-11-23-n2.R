# Fourth correction round of the broad audit (verification of 2026-11-23, findings e), corrector N2:
# the guidance of summary() and the records it reads. One block per finding; the expected values are
# computed by hand (or by the native route with the same inputs), never by the corrected function.
skip_on_cran()

.n2_q <- function(e) suppressWarnings(suppressMessages(e))
.n2_g <- function(d, m, ...) {
  res <- .n2_q(convert_df(d, measure = m, verbose = FALSE, ...))
  s <- .n2_q(summary(res, flags = FALSE, guidance = TRUE))
  list(res = res, s = s, g = as.character(s$es_guidance_crude[1]), es = s$es_crude[1], se = s$se_crude[1],
       rec = attr(res, "user_no_se"))
}

test_that("eB-01: the replay of an advice changes no state of the session, and a note shown once still shows", {
  ns <- asNamespace("metaConvert")
  envs <- lapply(c(".mcv_notices", ".icc_notices", ".or_rr_fit_env", ".linreg_stat_env"), get, envir = ns)
  snap <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  on.exit(for (k in seq_along(envs)) {
    e <- envs[[k]]
    rm(list = ls(e, all.names = TRUE), envir = e)
    for (nm in names(snap[[k]])) assign(nm, snap[[k]][[nm]], envir = e)
  }, add = TRUE)
  key <- "viechtbauer_biserial_out_of_range"
  e1 <- envs[[1]]
  if (exists(key, envir = e1, inherits = FALSE)) rm(list = key, envir = e1)
  # changes complete at a group of 2 under g (no g, J(1)): the cause cites n_exp and the near misses
  # that read it are replayed; the endpoint mean of 25 beside the values a replay builds gives a d
  # above the biserial bound, whose note a route marks once per session
  row_g <- data.frame(study_id = "a", mean_change_exp = 2, mean_change_nexp = 0.5, mean_change_sd_exp = 3,
                      mean_change_sd_nexp = 3, n_exp = 2, n_nexp = 40, mean_exp = 25)
  res <- .n2_q(convert_df(row_g, measure = "g", verbose = FALSE))
  before <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  s <- .n2_q(summary(res, guidance = TRUE))
  after <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  # (the replay ran: the advice of the endpoint means is offered beside the cause of the group of 2)
  expect_match(as.character(s$es_guidance_crude), "Hedges' J(n - 1)", fixed = TRUE)
  srt <- function(l) if (length(l)) l[order(names(l))] else l
  for (k in seq_along(envs)) expect_identical(srt(after[[k]]), srt(before[[k]]))
  expect_false(isTRUE(get0(key, envir = e1, ifnotfound = FALSE)))
  # under z, where the note concerns the measure: a mean difference with a group of one, whose
  # near misses are replayed (the cause cites n_exp) and give a d above the biserial bound
  res_z <- .n2_q(convert_df(data.frame(study_id = "z", md = 2, md_se = 0.63, n_exp = 1, n_nexp = 60, n_sample = 100),
                            measure = "z", verbose = FALSE))
  before <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  s <- .n2_q(summary(res_z, guidance = TRUE))
  after <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  for (k in seq_along(envs)) expect_identical(srt(after[[k]]), srt(before[[k]]))
  expect_false(isTRUE(get0(key, envir = e1, ifnotfound = FALSE)))
  # the helper itself: a route that prints that note under z, called through it, prints nothing,
  # marks no key and leaves the four environments as they were
  before <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  msgs <- character(0)
  r <- withCallingHandlers(metaConvert:::.guidance_quietly(es_from_cohen_d(cohen_d = 3, n_exp = 20, n_nexp = 20), "z"),
                           message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_true(is.data.frame(r))
  expect_identical(msgs, character(0))
  after <- lapply(envs, function(e) as.list(e, all.names = TRUE))
  for (k in seq_along(envs)) expect_identical(srt(after[[k]]), srt(before[[k]]))
  # the next convert_df() of the session prints the note, as in a fresh session
  row_r <- data.frame(study_id = "b", cohen_d = 3, n_exp = 20, n_nexp = 20)
  msgs <- character(0)
  withCallingHandlers(suppressWarnings(convert_df(row_r, measure = "r", verbose = TRUE)),
                      message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_true(any(grepl("biserial correlation that falls outside", msgs, fixed = TRUE)))
})

test_that("eB-03: the replay builds its values around the row (quartiles around the median), so a working advice is offered", {
  base <- data.frame(study_id = "a", mean_change_exp = 6, mean_change_nexp = 2, mean_change_sd_exp = 5,
                     mean_change_sd_nexp = 5, n_exp = 2, n_nexp = 40, med_exp = 25, med_nexp = 20)
  g <- .n2_g(base, "g")$g
  expect_match(g, "Medians + quartiles: add 'q1_exp'", fixed = TRUE)
  expect_match(g, "Medians + min/max: add 'min_exp'", fixed = TRUE)
  # followed with quartiles ordered around the medians: the g of the median route, by hand (Luo's
  # mean is the median for quartiles symmetric about it, Wan's SD (q3 - q1)/eta with eta(Q = 1) =
  # 0.990 at n = 2 and eta(Q = 10) = 1.303 at n = 40, the pooled SD, Hedges' J(40))
  f <- cbind(base, q1_exp = 21, q3_exp = 29, q1_nexp = 16, q3_nexp = 24)
  sd1 <- 8 / 0.990; sd2 <- 8 / 1.303
  sp <- sqrt(((2 - 1) * sd1^2 + (40 - 1) * sd2^2) / 40)
  J <- exp(lgamma(40 / 2) - 0.5 * log(40 / 2) - lgamma((40 - 1) / 2))
  r <- .n2_g(f, "g")
  expect_equal(r$es, (25 - 20) / sp * J, tolerance = 1e-4)
  expect_identical(as.character(r$s$info_used_crude[1]), "med_quarts")
  # the values themselves: ordered around the row, cells within their group, an interval around
  # its estimate (a ratio on the log scale), the sign of a statistic kept
  v <- metaConvert:::.guidance_replay_values(c("q1_exp", "q3_exp", "min_exp", "max_exp"),
                                            list(med_exp = 25, n_exp = 2))
  expect_true(v$min_exp < v$q1_exp && v$q1_exp < 25 && 25 < v$q3_exp && v$q3_exp < v$max_exp)
  v <- metaConvert:::.guidance_replay_values(c("n_cases_exp", "n_controls_exp"), list(n_exp = 2))
  expect_identical(c(v$n_cases_exp, v$n_controls_exp), c(1, 1))
  v <- metaConvert:::.guidance_replay_values(c("or_ci_lo", "or_ci_up"), list(or = 9))
  expect_equal(sqrt(v$or_ci_lo * v$or_ci_up), 9)
  v <- metaConvert:::.guidance_replay_values("or", list(logreg_t = -2.1))
  expect_lt(v$or, 1)
  # quantiles the row gives out of order: no coherent value, the advice is kept (NA)
  expect_null(metaConvert:::.guidance_replay_values("q1_exp", list(med_exp = 10, q3_exp = 5)))
  # a 2x2 table refused on a built standard error says nothing of the study's: the advice is kept
  # (an odds ratio and two margins under rr: the stand-in SE gives back no table of these margins)
  rg <- metaConvert:::.guidance_replay_gives
  expect_true(is.na(rg("or_se", list(or = 2.5, n_cases = 30, n_controls = 70), "logor_se", "logrr")))
  expect_true(is.na(rg("or_ci", list(or = 2.5, n_cases = 30, n_controls = 70), c("or_ci_lo", "or_ci_up"), "logrr")))
  # a cause of the row stays: a risk ratio without its margins gives no odds ratio, whatever its SE
  expect_false(rg("rr_se", list(rr = 1.8, n_exp = 40, n_nexp = 60), "logrr_se", "logor"))
})

test_that("eG-01 and eB-05: the advice of a logistic statistic is not replayed under or, rr, rd and nnt", {
  # eG-01: the table 3/20 against 1/20 given by its margins and its logistic t under rr
  a <- 3; b <- 17; c <- 1; d <- 19
  t <- round(log((a / b) / (c / d)) / sqrt(1 / a + 1 / b + 1 / c + 1 / d), 2)
  row <- data.frame(study_id = "s", n_cases = a + c, n_controls = b + d, logreg_t = t)
  g <- .n2_g(row, "rr")$g
  expect_match(g, "Logistic regression t-value", fixed = TRUE)
  # followed with the study's odds ratio: the risk ratio of the table, (3/20) / (1/20) = 3
  r <- .n2_g(cbind(row, or = round((a / b) / (c / d), 2)), "rr")
  expect_equal(r$es, (3 / 20) / (1 / 20), tolerance = 1e-4)
  expect_identical(as.character(r$s$info_used_crude[1]), "logreg_t")
  # eB-03's second case, under or: a risk ratio of 1.56 on 1500 / 30, whose logistic advice works
  row2 <- data.frame(study_id = "s16", rr = 1.56, n_exp = 1500, n_nexp = 30)
  expect_match(.n2_g(row2, "or")$g, "Logistic regression t-value", fixed = TRUE)
  f2 <- cbind(row2, logreg_t = 1.845, n_cases = 868)
  expect_equal(.n2_g(f2, "or")$es, (857 / 643) / (11 / 19), tolerance = 1e-6)
  # under d, g, r and z the replay stays (fC-04): a statistic read on a risk ratio gives no d, so
  # its advice is not offered beside a risk ratio
  for (m in c("d", "r")) {
    expect_false(grepl("Logistic regression t-value", .n2_g(row2, m)$g, fixed = TRUE), info = m)
  }
  # the decision itself: under or, rr, rd and nnt the advice is not replayed at all (no call of the
  # replay on that row, where a row of a risk ratio has no named cause), under d it is
  ns <- asNamespace("metaConvert")
  orig <- get(".guidance_replay_gives", envir = ns)
  n_calls <- 0L
  was_locked <- bindingIsLocked(".guidance_replay_gives", ns)
  if (was_locked) unlockBinding(".guidance_replay_gives", ns)
  assign(".guidance_replay_gives", function(...) { n_calls <<- n_calls + 1L; orig(...) }, envir = ns)
  on.exit({
    assign(".guidance_replay_gives", orig, envir = ns)
    if (was_locked) lockBinding(".guidance_replay_gives", ns)
  }, add = TRUE)
  for (m in c("or", "rr", "rd", "nnt")) {
    n_calls <- 0L
    invisible(.n2_g(row2, m))
    expect_identical(n_calls, 0L, info = m)
  }
  n_calls <- 0L
  invisible(.n2_g(row2, "d"))
  expect_gt(n_calls, 0L)
})

test_that("eB-05: the routes of a ratio are probed once for every row, and only in a scope that reads them", {
  # the cause of a crude risk ratio (an exposed risk of 5 x 0.3 = 1.5) is said in the crude column
  # only: the adjusted scope reads no crude ratio
  d <- data.frame(study_id = "a", rr = 5, baseline_risk = 0.3, n_exp = 100, n_nexp = 100)
  s <- .n2_q(summary(.n2_q(convert_df(d, measure = "rd", verbose = FALSE)), guidance = TRUE))
  expect_match(s$es_guidance_crude, "gives a risk of the event in the exposed group", fixed = TRUE)
  expect_false(grepl("rr x baseline_risk", s$es_guidance_adjusted, fixed = TRUE))
  # the probes computed with every row give, row by row, what each row's own calls give
  x <- data.frame(rr = c(1, 5, 0.5, NA, NA, NA, 2, NA), logrr = c(NA, NA, NA, NA, NA, NA, NA, log(1.5)),
                  or = c(NA, NA, NA, 1, 2, NA, 3, NA), rd = c(NA, NA, NA, NA, NA, 0.4, NA, 0),
                  baseline_risk = c(0.3, 0.3, 1.5, 0.3, 1.2, 0.3, 0.3, NA),
                  rr_to_or = c(NA, "grant", NA, NA, NA, NA, NA, NA), or_to_rr = c(NA, NA, NA, NA, "Grant", NA, NA, NA),
                  reverse_rr = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
                  n_exp = 100, n_nexp = 100, stringsAsFactors = FALSE)
  for (m in c("rd", "nnt", "logor", "logrr")) {
    P <- metaConvert:::.guidance_ratio_probes(x, m)
    expect_false(is.null(P), info = m)
    for (i in seq_len(nrow(x))) {
      row <- as.list(x[i, ])
      expect_identical(metaConvert:::.guidance_ratio_lost(row, m, probe = metaConvert:::.guidance_probe_row(P, i)),
                       metaConvert:::.guidance_ratio_lost(row, m), info = paste(m, i))
    }
  }
})

test_that("eB-02: a value without SE whose conversion needs another column is asked for both at once", {
  u <- data.frame(study_id = "u", user_es_crude = 2, user_es_original_measure_crude = "rr", n_exp = 100, n_nexp = 100)
  x <- .n2_g(u, "rd")
  expect_identical(x$rec$reason, "no_se")
  expect_identical(x$rec$needs, "user_se_crude + baseline_risk")
  expect_match(x$g, "add the standard error ('user_se_crude')", fixed = TRUE)
  expect_match(x$g, "and 'baseline_risk'", fixed = TRUE)
  # both added: rd = baseline_risk x (1 - RR) = 0.2 x (1 - 2) = -0.2
  y <- .n2_g(cbind(u, user_se_crude = 0.2, baseline_risk = 0.2), "rd")
  expect_equal(y$es, 0.2 * (1 - 2), tolerance = 1e-10)
  # the direct call records the same
  dc <- .n2_q(es_from_user_crude(user_es_original_measure_crude = "rr", user_es_crude = 2,
                                 user_se_crude = NA, user_ci_lo_crude = NA, user_ci_up_crude = NA,
                                 user_es_target_measure_crude = "rd", n_exp = 100, n_nexp = 100))
  expect_identical(attr(dc, "user_no_se")$needs, "user_se_crude + baseline_risk")
  # the sisters: a ratio or a risk difference whose conversion reads the baseline risk, the margins
  # of its table or a sample size
  sis <- list(list("or", 2, "rd", list(), "baseline_risk"), list("rd", -0.1, "or", list(), "baseline_risk"),
              list("rr", 2, "or", list(), "n_cases + n_controls"), list("or", 2, "rr", list(), "n_cases + n_controls"),
              list("or", 2, "g", list(), "n_sample"), list("or", 2, "r", list(or_to_cor = "lipsey_cooper"), "n_sample"))
  for (z in sis) {
    d <- data.frame(study_id = "s", user_es_crude = z[[2]], user_es_original_measure_crude = z[[1]])
    rec <- do.call(.n2_g, c(list(d, z[[3]]), z[[4]]))$rec
    expect_identical(rec$needs, paste0("user_se_crude + ", z[[5]]), info = paste(z[[1]], z[[3]]))
  }
  # margins that leave a group empty are lifted by no column: that cause is said, not the SE
  # the sisters the record sweep found: a mean difference without its SE nor its groups, an
  # adjusted one without its groups nor cov_outcome_r, a value without SE nor label under or
  md0 <- data.frame(study_id = "s", user_es_crude = 2, user_es_original_measure_crude = "md", n_sample = 85)
  # beside n_sample one group gives the other (lot 1 of 2.0.2, aG-03; re-pinned from "... + n_exp + n_nexp")
  expect_identical(.n2_g(md0, "d")$rec$needs, "user_se_crude + n_exp")
  ma <- data.frame(study_id = "s", user_es_adj = 2, user_se_adj = 0.6, user_es_original_measure_adj = "md",
                   n_cov_ancova = 1)
  xa <- .n2_g(ma, "d")
  expect_identical(xa$rec$needs, "n_exp + n_nexp + cov_outcome_r")
  expect_match(as.character(xa$s$es_guidance_adjusted), "and the correlation between the covariate and the outcome",
               fixed = TRUE)
  # followed: the d of the native ancova_md + ancova_md_se columns with the same inputs
  fa <- .n2_g(cbind(ma, n_exp = 40, n_nexp = 45, cov_outcome_r = 0.4), "d")
  nat <- .n2_g(data.frame(study_id = "s", ancova_md = 2, ancova_md_se = 0.6, n_exp = 40, n_nexp = 45,
                          cov_outcome_r = 0.4, n_cov_ancova = 1), "d")
  expect_equal(fa$s$es_adjusted, nat$s$es_adjusted, tolerance = 1e-10)
  expect_true(is.finite(fa$s$es_adjusted))
  bl <- data.frame(study_id = "s", user_es_crude = 2, n_exp = 40, n_nexp = 45)
  xb <- .n2_g(bl, "or")
  expect_identical(xb$rec$reason, "label_blank_refused")
  expect_identical(xb$rec$needs, "user_es_original_measure_crude + user_se_crude")
  # (5 cases and 5 controls beside an exposed group of 10 leave the non-exposed group empty)
  e <- data.frame(study_id = "s", user_es_crude = 2, user_es_original_measure_crude = "rr", n_exp = 10,
                  n_cases = 5, n_controls = 5)
  x <- .n2_g(e, "or")
  expect_identical(x$rec$reason, "no_margins")
  expect_false(grepl("user_se_crude", x$g, fixed = TRUE))
})

test_that("eB-04: under nnt a partial native row of a null effect is told the cause, not asked for a dispersion", {
  cases <- list(rr = data.frame(study_id = "a", rr = 1, baseline_risk = 0.3, n_exp = 100, n_nexp = 100),
                or = data.frame(study_id = "a", or = 1, baseline_risk = 0.3, n_exp = 100, n_nexp = 100),
                rd = data.frame(study_id = "a", rd = 0, n_exp = 100, n_nexp = 100))
  fill <- list(rr = list(logrr_se = 0.2), or = list(logor_se = 0.25), rd = list(rd_se = 0.06))
  for (nm in names(cases)) {
    g <- .n2_g(cases[[nm]], "nnt")$g
    expect_match(g, "has no finite number needed to treat", fixed = TRUE, info = nm)
    expect_false(grepl(names(fill[[nm]]), g, fixed = TRUE), info = nm)
    # followed, the dispersion gives no NNT: rd = 0.3 x (1 - 1) = 0, 1 / rd is infinite
    expect_true(is.na(.n2_g(cbind(cases[[nm]], as.data.frame(fill[[nm]])), "nnt")$es), info = nm)
  }
  # the controls: under rd the same risk ratio of 1 is asked for its standard error, which gives the
  # risk difference 0.3 x (1 - 1) = 0; under nnt a risk ratio of 2 at 0.3 has its NNT
  # 1 / (0.3 x (1 - 2)) without one, and no text
  expect_match(.n2_g(cases$rr, "rd")$g, "add 'logrr_se'", fixed = TRUE)
  expect_equal(.n2_g(cbind(cases$rr, logrr_se = 0.2), "rd")$es, 0, tolerance = 1e-12)
  ctl <- .n2_g(data.frame(study_id = "a", rr = 2, baseline_risk = 0.3, n_exp = 100, n_nexp = 100), "nnt")
  expect_equal(ctl$es, 1 / (0.3 * (1 - 2)), tolerance = 1e-8)
  expect_identical(ctl$g, "")
})

test_that("eB-06: the guidance of a user value names the measure requested, never its log", {
  d <- data.frame(study_id = paste0("u", 1:6),
                  user_es_crude = c(-0.1, 0.4, 0.5, 4, 2, 3), user_se_crude = c(0.05, 0.05, 0.2, 0.2, 0.2, NA),
                  user_es_original_measure_crude = c("rd", "rd", "rr", "rr", "rr", "or"),
                  baseline_risk = c(NA, 0.3, 1, 0.3, NA, NA), n_exp = 100, n_nexp = 100)
  n_txt <- 0L
  for (m in c("or", "rr")) for (o in list(list(), list(rr_to_or = "grant"))) {
    g <- .n2_q(summary(.n2_q(do.call(convert_df, c(list(d, measure = m, verbose = FALSE), o))),
                       flags = FALSE, guidance = TRUE))$es_guidance_crude
    g <- g[nzchar(g)]
    n_txt <- n_txt + length(g)
    expect_false(any(grepl("'logor'|'logrr'", g)), info = paste(m, unlist(o)))
  }
  expect_gt(n_txt, 10L)
  x <- .n2_g(d[1, ], "or")$g
  expect_match(x, "is converted to 'or'", fixed = TRUE)
})
