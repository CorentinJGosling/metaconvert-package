# Fifth correction round of the broad audit (verification of 2026-11-25, findings d), corrector P2:
# the guidance of summary() and the records it reads. One block per finding; the expected values are
# computed by hand (or by the native route with the same inputs), never by the corrected function.
skip_on_cran()

.p2_q <- function(e) suppressWarnings(suppressMessages(e))
.p2_g <- function(d, m, ...) {
  res <- .p2_q(convert_df(d, measure = m, verbose = FALSE, ...))
  s <- .p2_q(summary(res, flags = TRUE, guidance = TRUE))
  list(res = res, s = s, g = as.character(s$es_guidance_crude[1]), ga = as.character(s$es_guidance_adjusted[1]),
       es = s$es_crude[1], es_a = s$es_adjusted[1], rec = attr(res, "user_no_se"),
       fl = as.character(s$flags_crude[1]), fla = as.character(s$flags_adjusted[1]))
}
# Hedges' J, exact (gamma) form
.p2_J <- function(df) exp(lgamma(df / 2) - log(sqrt(df / 2)) - lgamma((df - 1) / 2))

test_that("dB-04: beside a single bound of an interval, the replay builds the estimate inside that bound", {
  # The fiche: one group of 2 under gw (J(n - 1) at one df gives no gw from any within-group route),
  # its mean change complete, and the lower bounds of its pre and post intervals. Followed with any
  # coherent values, the pre/post means route gives no gw: its advice is withdrawn.
  row <- data.frame(study_id = "s", n_exp = 2, mean_change_exp = 3, mean_change_sd_exp = 1.2,
                    mean_pre_ci_lo_exp = 25.1, mean_ci_lo_exp = 28.3)
  a <- .p2_g(row, "gw")
  expect_match(a$g, "Hedges' correction J(n - 1) does not exist at one degree of freedom", fixed = TRUE)
  expect_false(grepl("mean_pre_ci_up_exp", a$g, fixed = TRUE))
  expect_false(grepl("Pre/post means + CIs (single group)", a$g, fixed = TRUE))
  for (k in 1:3) {
    pre <- 25.1 + c(4.9, 10, 2)[k]; post <- 28.3 + c(4.7, 8, 3)[k]
    r2 <- row; r2$mean_pre_exp <- pre; r2$mean_exp <- post
    r2$mean_pre_ci_up_exp <- 2 * pre - 25.1; r2$mean_ci_up_exp <- 2 * post - 28.3
    expect_true(is.na(.p2_g(r2, "gw")$es), info = paste("study", k))
  }
  add <- c("mean_pre_exp", "mean_exp", "mean_pre_ci_up_exp", "mean_ci_up_exp")
  rw <- as.list(attr(a$res, "raw_data")[1, ])
  expect_identical(metaConvert:::.guidance_replay_gives("means_ci_pre_post_single_group", rw, add,
                                                       attr(a$res, "measure"), attr(a$res, "conversion_args")), FALSE)
  # the same row with a group of 30: the advice is offered nowhere (the row has its gw), and the
  # replay, given the row, says the advice gives the measure (the values built are coherent)
  rw30 <- rw; rw30$n_exp <- 30
  expect_identical(metaConvert:::.guidance_replay_gives("means_ci_pre_post_single_group", rw30, add, "gw",
                                                       attr(a$res, "conversion_args")), TRUE)
  # Every interval the replay builds (one list in the code): beside one bound far from the stand-in
  # study (1000 or -1000; 50 or 0.02 for a ratio), the estimate asked lies inside that bound and the
  # other bound beyond the estimate; with the estimate neither given nor asked, the other bound is
  # beyond the bound given; with the estimate alone asked (a one-end bar), it lies inside the bound
  trip <- metaConvert:::.guidance_interval_triplets()
  expect_gt(length(trip), 20L)
  bad <- character(0)
  for (iv in trip) {
    mult <- iv[1] %in% c("or", "rr")
    for (side in c("lo", "up")) {
      given <- if (side == "lo") iv[2] else iv[3]
      other <- if (side == "lo") iv[3] else iv[2]
      gv <- if (mult) (if (side == "lo") 50 else 0.02) else (if (side == "lo") 1000 else -1000)
      inside <- function(e) if (side == "lo") e > gv else e < gv
      r <- setNames(list("s", gv), c("study_id", given))
      v1 <- metaConvert:::.guidance_replay_values(c(iv[1], other), r)
      if (is.null(v1) || !inside(v1[[iv[1]]]) || !(if (side == "lo") v1[[other]] > v1[[iv[1]]] else v1[[other]] < v1[[iv[1]]])) {
        bad <- c(bad, paste(iv[1], side, "estimate and bound:", if (is.null(v1)) "NULL" else paste(unlist(v1), collapse = " ")))
      }
      v2 <- metaConvert:::.guidance_replay_values(other, r)
      if (is.null(v2) || !inside(v2[[other]])) {
        bad <- c(bad, paste(iv[1], side, "bound alone:", if (is.null(v2)) "NULL" else unlist(v2)))
      }
      v3 <- metaConvert:::.guidance_replay_values(iv[1], r)
      if (is.null(v3) || !inside(v3[[iv[1]]])) {
        bad <- c(bad, paste(iv[1], side, "estimate alone:", if (is.null(v3)) "NULL" else unlist(v3)))
      }
    }
  }
  expect_identical(bad, character(0))
  # the row itself can still rule a value out: an estimate given above the upper bound given
  expect_null(metaConvert:::.guidance_replay_values("mean_ci_lo_exp", list(mean_exp = 10, mean_ci_up_exp = 5)))
})

test_that("dB-03: the replay calls the change and paired routes with the standardizer convert_df() gives them", {
  base <- data.frame(study_id = "s", mean_change_exp = 6, mean_change_nexp = 2, mean_change_sd_exp = 5,
                     mean_change_sd_nexp = 5, n_exp = 2, n_nexp = 30)
  VAR <- list(paired_t_exp = list(extra = list(paired_t_nexp = 2.19), val = 1.70),
              paired_t_pval_exp = list(extra = list(paired_t_pval_nexp = 0.036), val = 0.33),
              paired_f_exp = list(extra = list(paired_f_nexp = 4.8), val = 2.88),
              paired_d_exp = list(extra = list(paired_d_nexp = 0.4, paired_d_type = "change_score"), val = 1.2))
  for (arg in list(list(), list(pre_post_to_smd = "morris_dav"), list(pre_post_to_smd = "morris_dz"))) {
    for (nm in names(VAR)) {
      d <- cbind(base, as.data.frame(VAR[[nm]]$extra, stringsAsFactors = FALSE))
      a <- do.call(.p2_g, c(list(d, "g"), arg))
      expect_match(a$g, "each group is corrected by Hedges' J(n - 1)", fixed = TRUE)
      expect_false(grepl(paste0("'", nm, "'"), a$g, fixed = TRUE), info = paste(nm, unlist(arg)))
      # followed, the advice gives no g (a group of 2: J(1) does not exist)
      d[[nm]] <- VAR[[nm]]$val
      expect_true(is.na(do.call(.p2_g, c(list(d, "g"), arg))$es), info = paste(nm, unlist(arg)))
    }
  }
  # The rule and the routes are those of convert_df(): every exported route that takes
  # pre_post_to_smd and refuses a baseline standardizer is one convert_df() calls with the
  # standardizer of the change, and the standardizer it receives gives what convert_df() gives
  pp <- metaConvert:::.guidance_pre_post_restricted()
  ns <- asNamespace("metaConvert")
  V <- metaConvert:::.guidance_stand_in()
  routes <- grep("^es_from_", getNamespaceExports(ns), value = TRUE)
  refusing <- character(0)
  for (fn in routes) {
    fm <- names(formals(get(fn, envir = ns)))
    if (!"pre_post_to_smd" %in% fm) next
    a <- c(V[intersect(names(V), fm)], list(pre_post_to_smd = "bonett"))
    err <- tryCatch({ .p2_q(do.call(get(fn, envir = ns), a)); FALSE }, error = function(e) TRUE)
    if (err) refusing <- c(refusing, fn)
  }
  expect_gt(length(refusing), 10L)
  expect_true(all(refusing %in% pp$routes), info = paste(setdiff(refusing, pp$routes), collapse = ", "))
  expect_identical(pp$rule(c("bonett", "morris_dav", "morris_dz", "cooper", "morris_drm")),
                   c("cooper", "cooper", "morris_dz", "cooper", "morris_drm"))
  # (convert_df() under bonett gives a mean-change row what es_from_mean_change_sd() gives under cooper)
  mc <- data.frame(study_id = "m", mean_change_exp = 6, mean_change_nexp = 2, mean_change_sd_exp = 5,
                   mean_change_sd_nexp = 5, n_exp = 30, n_nexp = 30)
  g_cdf <- .p2_g(mc, "g")$es
  g_rt <- .p2_q(es_from_mean_change_sd(n_exp = 30, n_nexp = 30, mean_change_exp = 6, mean_change_sd_exp = 5,
                                       mean_change_nexp = 2, mean_change_sd_nexp = 5,
                                       pre_post_to_smd = "cooper"))$g
  expect_equal(g_cdf, g_rt, tolerance = 1e-12)
  # The replay of each method of these routes, on the stand-in study with groups of 40 and 60 and the
  # default standardizer of convert_df(), gives the measure (it was NA: the route stopped on 'bonett')
  ro <- metaConvert:::.guidance_route_of()
  meths <- names(ro)[ro %in% pp$routes]
  expect_gt(length(meths), 10L)
  for (m in meths) {
    fm <- names(formals(get(ro[[m]], envir = ns)))
    ask <- setdiff(intersect(names(V), fm), c("n_exp", "n_nexp", "n_sample", "r_pre_post_exp", "r_pre_post_nexp",
                                              "paired_d_type"))[1]
    rw <- V[setdiff(intersect(names(V), fm), ask)]
    meas <- if (grepl("single_group$", ro[[m]])) "gw" else "g"
    expect_identical(metaConvert:::.guidance_replay_gives(m, rw, ask, meas, list(pre_post_to_smd = "bonett")), TRUE,
                     info = m)
  }
})

test_that("dB-01: under nnt every null ratio or risk difference of the row withdraws its routes, with or without baseline_risk", {
  null_txt <- "has no finite number needed to treat"
  cases <- list(
    "rr 1, no baseline risk" = data.frame(study_id = "a", rr = 1, n_exp = 100, n_nexp = 100),
    "or 1, no baseline risk" = data.frame(study_id = "a", or = 1, n_exp = 100, n_nexp = 100),
    "rr 1 with its interval, no baseline risk" = data.frame(study_id = "a", rr = 1, rr_ci_lo = 0.8, rr_ci_up = 1.25,
                                                             n_exp = 100, n_nexp = 100),
    "rr 1 and or 1 at 0.3" = data.frame(study_id = "a", rr = 1, or = 1, baseline_risk = 0.3, n_exp = 100, n_nexp = 100),
    "rd 0 and rr 1 at 0.3" = data.frame(study_id = "a", rd = 0, rr = 1, baseline_risk = 0.3, n_exp = 100, n_nexp = 100),
    "logrr 0, no baseline risk" = data.frame(study_id = "a", logrr = 0, n_exp = 100, n_nexp = 100))
  # the columns an advice of a ratio or risk difference would ask (its dispersion, the baseline risk)
  disp <- c("logrr_se", "rr_ci_lo", "rr_pval", "logor_se", "or_ci_lo", "or_pval", "rd_se", "rd_ci_lo", "rd_pval",
            "logreg_t", "baseline_risk", "n_cases")
  for (nm in names(cases)) {
    a <- .p2_g(cases[[nm]], "nnt")
    expect_match(a$g, null_txt, fixed = TRUE, info = nm)
    asked <- gsub("'", "", unlist(regmatches(a$g, gregexpr("'[a-z_]+'", sub("^.*instead", "", a$g)))))
    expect_false(any(disp %in% asked), info = paste(nm, "|", a$g))
    expect_false(grepl("add '", a$g, fixed = TRUE), info = paste(nm, "|", a$g))
  }
  # every null value is named
  expect_match(.p2_g(cases[["rr 1 and or 1 at 0.3"]], "nnt")$g, "'rr' = 1 and 'or' = 1 with 'baseline_risk' = 0.3", fixed = TRUE)
  expect_match(.p2_g(cases[["rd 0 and rr 1 at 0.3"]], "nnt")$g, "'rd' = 0 and 'rr' = 1", fixed = TRUE)
  # followed with any baseline risk and a dispersion, the routes of a null value give no NNT:
  # rd = br (1 - 1) = 0, and the exposed risk of an odds ratio of 1 is br, so rd = 0
  for (br in c(0.1, 0.3, 0.6)) {
    expect_true(is.na(.p2_g(cbind(cases[[1]], logrr_se = 0.2, baseline_risk = br), "nnt")$es))
    expect_true(is.na(.p2_g(cbind(cases[[2]], logor_se = 0.25, baseline_risk = br), "nnt")$es))
    expect_true(is.na(.p2_g(cbind(cases[[4]], logor_se = 0.25), "nnt")$es))
  }
  # the user value of a ratio of 1, with its SE or without, and without baseline_risk: the cause is
  # the null effect, said first, and no column is asked (it asked for baseline_risk)
  for (se in c(0.2, NA)) {
    lab <- paste("SE", se)
    u <- data.frame(study_id = "a", user_es_crude = 1, user_se_crude = se, user_es_original_measure_crude = "rr",
                    n_exp = 100, n_nexp = 100)
    a <- .p2_g(u, "nnt")
    expect_identical(a$rec$reason, "null_effect_nnt", info = lab)
    expect_true(is.na(a$rec$needs), info = lab)
    expect_false(grepl("baseline_risk", a$g, fixed = TRUE), info = lab)
    expect_match(a$g, "is a null effect", fixed = TRUE, info = lab)
    # direct call: the record of the route says the same
    rd <- .p2_q(es_from_user_crude(user_es_crude = 1, user_se_crude = se, user_es_original_measure_crude = "rr",
                                   user_es_target_measure_crude = "nnt", n_exp = 100, n_nexp = 100))
    expect_identical(attr(rd, "user_no_se")$reason, "null_effect_nnt", info = lab)
    # followed with a baseline risk: still no NNT
    u$baseline_risk <- 0.3; u$user_se_crude <- 0.2
    expect_true(is.na(.p2_g(u, "nnt")$es))
  }
  # Controls: a ratio of 2 without baseline_risk is asked for it, and added it gives
  # 1 / (0.3 (1 - 2)); a ratio of 1 under rd is asked for it, and added it gives rd = 0.3 (1 - 1) = 0
  ctl <- .p2_g(data.frame(study_id = "a", rr = 2, logrr_se = 0.2, n_exp = 100, n_nexp = 100), "nnt")
  expect_match(ctl$g, "'baseline_risk'", fixed = TRUE)
  expect_equal(.p2_g(data.frame(study_id = "a", rr = 2, logrr_se = 0.2, baseline_risk = 0.3, n_exp = 100,
                                n_nexp = 100), "nnt")$es, 1 / (0.3 * (1 - 2)), tolerance = 1e-8)
  rd1 <- .p2_g(data.frame(study_id = "a", rr = 1, logrr_se = 0.2, n_exp = 100, n_nexp = 100), "rd")
  expect_match(rd1$g, "'baseline_risk'", fixed = TRUE)
  expect_false(grepl(null_txt, rd1$g, fixed = TRUE))
  expect_equal(.p2_g(data.frame(study_id = "a", rr = 1, logrr_se = 0.2, baseline_risk = 0.3, n_exp = 100,
                                n_nexp = 100), "rd")$es, 0, tolerance = 1e-12)
  # a risk ratio of 2 beside a risk difference of 0 (no baseline risk: with one the risk ratio alone
  # gives an NNT without standard error): the risk ratio keeps its advices, and followed it gives
  # 1 / (0.3 (1 - 2))
  mix <- .p2_g(data.frame(study_id = "a", rd = 0, rr = 2, n_exp = 100, n_nexp = 100), "nnt")
  expect_true(is.na(mix$es))
  expect_match(mix$g, "'rd' = 0 under measure = 'nnt'", fixed = TRUE)
  expect_match(mix$g, "'logrr_se' + 'baseline_risk'", fixed = TRUE)
  expect_false(grepl("'rd_se'", mix$g, fixed = TRUE))
  expect_equal(.p2_g(data.frame(study_id = "a", rd = 0, rr = 2, logrr_se = 0.2, baseline_risk = 0.3, n_exp = 100,
                                n_nexp = 100), "nnt")$es, 1 / (0.3 * (1 - 2)), tolerance = 1e-8)
})

test_that("dB-02: an md without SE whose model leaves no residual df, or one df under g, is told that cause first", {
  # the fiche: an adjusted md at 3 + 3 with 3 covariates under g (one residual df: J(1) undefined)
  d1 <- data.frame(study_id = "s", user_es_adj = 3, user_es_original_measure_adj = "md", n_exp = 3, n_nexp = 3,
                   n_cov_ancova = 3, cov_outcome_r = 0.5)
  a <- .p2_g(d1, "g")
  r <- a$rec[a$rec$scope == "adjusted", ]
  expect_identical(r$reason, "df_le_1")
  expect_true(is.na(r$needs))
  expect_equal(r$df, 3 + 3 - 2 - 3)
  expect_false(grepl("user_se_adj", a$ga, fixed = TRUE))
  expect_match(a$ga, "Hedges' correction needs more than 1 degree of freedom (n_exp + n_nexp - 2 - n_cov_ancova = 1)",
               fixed = TRUE)
  expect_match(a$fla, "'user_es_adj' entered as 'md' has neither a usable standard error", fixed = TRUE)
  # with the SE the guidance asked for, the row still gives nothing, for the same cause
  a2 <- .p2_g(cbind(d1, user_se_adj = 0.8), "g")
  expect_true(is.na(a2$es_a))
  expect_identical(a2$rec$reason[a2$rec$scope == "adjusted"], "df_le_1")
  # 4 covariates under d: no residual df (3 + 3 - 2 - 4 = 0), the model of 'ancova_md' named
  d2 <- d1; d2$n_cov_ancova <- 4
  b <- .p2_g(d2, "d")
  rb <- b$rec[b$rec$scope == "adjusted", ]
  expect_identical(rb$reason, "no_residual_df")
  expect_true(is.na(rb$needs))
  expect_false(grepl("user_se_adj", b$ga, fixed = TRUE))
  expect_match(b$ga, "'n_cov_ancova' = 4 leaves no residual degrees of freedom (n_exp + n_nexp - 2 - n_cov_ancova = 0)",
               fixed = TRUE)
  expect_match(b$fla, "(n_exp + n_nexp - 2 - n_cov_ancova = 0), as for 'ancova_md'", fixed = TRUE)
  expect_false(grepl("partial correlation", b$fla, fixed = TRUE))
  expect_true(is.na(.p2_g(cbind(d2, user_se_adj = 0.8), "d")$es_a))
  # the crude md at groups of 2 and 1 under g (1 df)
  d3 <- data.frame(study_id = "s", user_es_crude = 3, user_es_original_measure_crude = "md", n_exp = 2, n_nexp = 1)
  c3 <- .p2_g(d3, "g")
  expect_identical(c3$rec$reason[c3$rec$scope == "crude"], "df_le_1")
  expect_false(grepl("user_se_crude", c3$g, fixed = TRUE))
  # Sisters: a within-group d without SE under gw at a group of 2 (Hedges' correction on n - 1 = 1),
  # and an odds ratio without SE under g at groups of 2 and 1
  s1 <- .p2_g(data.frame(study_id = "s", user_es_crude = 0.5, user_es_original_measure_crude = "dw", n_exp = 2), "gw")
  expect_identical(s1$rec$reason[s1$rec$scope == "crude"], "within_df_le_1")
  expect_false(grepl("user_se_crude", s1$g, fixed = TRUE))
  s2 <- .p2_g(data.frame(study_id = "s", user_es_crude = 2, user_es_original_measure_crude = "or", n_exp = 2,
                         n_nexp = 1), "g")
  expect_identical(s2$rec$reason[s2$rec$scope == "crude"], "df_le_1")
  expect_false(grepl("user_se_crude", s2$g, fixed = TRUE))
  # Control: 1 covariate (3 residual df) under g: the SE is asked, and added it gives the g of the
  # native ancova_md + ancova_md_se columns: d = md sqrt(1 - R^2) / (SE / sqrt(1/n1 + 1/n2)), g = J(3) d
  d4 <- d1; d4$n_cov_ancova <- 1
  c4 <- .p2_g(d4, "g")
  expect_identical(c4$rec$reason[c4$rec$scope == "adjusted"], "no_se")
  expect_identical(c4$rec$needs[c4$rec$scope == "adjusted"], "user_se_adj")
  g_hand <- .p2_J(3) * 3 * sqrt(1 - 0.5^2) / (0.8 / sqrt(1 / 3 + 1 / 3))
  expect_equal(.p2_g(cbind(d4, user_se_adj = 0.8), "g")$es_a, g_hand, tolerance = 1e-6)
  nat <- .p2_g(data.frame(study_id = "s", ancova_md = 3, ancova_md_se = 0.8, n_exp = 3, n_nexp = 3, n_cov_ancova = 1,
                          cov_outcome_r = 0.5), "g")
  expect_equal(nat$es_a, g_hand, tolerance = 1e-6)
})
