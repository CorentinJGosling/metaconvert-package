# The level of the confidence intervals entered: ci_level (2026-12-31), 95 when it is blank.
# An interval of another level gives what the 95% interval with the same standard error gives.

.cl_q <- function(expr) suppressWarnings(suppressMessages(expr))
.cl_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
.cl_run <- function(d, m, ..., digits = 3) {
  .cl_q(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE, guidance = TRUE, digits = digits))
}
.cl_p <- function(level) 1 - (1 - level / 100) / 2
# est +/- q(level) * se, the quantile on z (df = Inf) or on t; `f` back-transforms the bounds
.cl_ci <- function(est, se, level, df = Inf, f = identity) {
  f(est + c(-1, 1) * qt(.cl_p(level), df) * se)
}

# every function that reads an interval, as a list of the interval at `level` and the other inputs
.cl_calls <- function(level) {
  z <- function(est, se, f = identity) .cl_ci(est, se, level, Inf, f)
  t <- function(est, se, df) .cl_ci(est, se, level, df)
  o <- z(log(1.8), .3, exp); r <- z(log(1.4), .2, exp); d <- z(.12, .05)
  e <- t(12, 1.1, 29); n <- t(9, 1.3, 34); pe <- t(8, 1, 29); pn <- t(8.4, 1.2, 34)
  ae <- t(12, 1.1, 62); an <- t(9, 1.3, 62)
  m63 <- t(3, 1.2, 63); m62 <- t(3, 1.2, 62)
  bon <- function(a, se) rev(1 - exp(z(log(1 - a), se)))
  al <- bon(.85, .12); ic <- bon(.7, .15)
  sm <- z(log(3), .08, exp); sd <- z(log(8), .08, exp)
  b <- t(.4, .15, 57)
  list(
    es_from_or_ci = list(or = 1.8, or_ci_lo = o[1], or_ci_up = o[2], n_exp = 30, n_nexp = 35, n_cases = 25,
                         n_controls = 40, baseline_risk = .3),
    es_from_or_ci = list(logor = log(1.8), logor_ci_lo = log(o[1]), logor_ci_up = log(o[2])),
    es_from_or_ci = list(or = 1.8, or_ci_lo = 0, or_ci_up = o[2]),
    es_from_rr_ci = list(rr = 1.4, rr_ci_lo = r[1], rr_ci_up = r[2], n_exp = 30, n_nexp = 35, n_cases = 25,
                         n_controls = 40, baseline_risk = .3),
    es_from_rr_ci = list(rr = 1.4, rr_ci_lo = 0, rr_ci_up = r[2]),
    es_from_rd_ci = list(rd = .12, rd_ci_lo = d[1], rd_ci_up = d[2], baseline_risk = .3),
    es_from_md_ci = list(md = 3, md_ci_lo = m63[1], md_ci_up = m63[2], n_exp = 30, n_nexp = 35),
    es_from_md_change_ci = list(md_change = 3, md_change_ci_lo = m63[1], md_change_ci_up = m63[2],
                                n_exp = 30, n_nexp = 35),
    es_from_ancova_md_ci = list(ancova_md = 3, ancova_md_ci_lo = m62[1], ancova_md_ci_up = m62[2],
                                cov_outcome_r = .5, n_cov_ancova = 1, n_exp = 30, n_nexp = 35),
    es_from_means_ci = list(mean_exp = 12, mean_ci_lo_exp = e[1], mean_ci_up_exp = e[2],
                            mean_nexp = 9, mean_ci_lo_nexp = n[1], mean_ci_up_nexp = n[2],
                            n_exp = 30, n_nexp = 35),
    es_variab_from_means_ci = list(mean_exp = 12, mean_ci_lo_exp = e[1], mean_ci_up_exp = e[2],
                                   mean_nexp = 9, mean_ci_lo_nexp = n[1], mean_ci_up_nexp = n[2],
                                   n_exp = 30, n_nexp = 35),
    es_from_means_ci_pre_post = list(
      mean_pre_exp = 8, mean_pre_ci_lo_exp = pe[1], mean_pre_ci_up_exp = pe[2],
      mean_pre_nexp = 8.4, mean_pre_ci_lo_nexp = pn[1], mean_pre_ci_up_nexp = pn[2],
      mean_exp = 12, mean_ci_lo_exp = e[1], mean_ci_up_exp = e[2],
      mean_nexp = 9, mean_ci_lo_nexp = n[1], mean_ci_up_nexp = n[2], n_exp = 30, n_nexp = 35),
    es_from_means_ci_pre_post_single_group = list(
      mean_pre_exp = 8, mean_pre_ci_lo_exp = pe[1], mean_pre_ci_up_exp = pe[2],
      mean_exp = 12, mean_ci_lo_exp = e[1], mean_ci_up_exp = e[2], n_exp = 30),
    es_from_mean_change_ci = list(
      mean_change_exp = 12, mean_change_ci_lo_exp = e[1], mean_change_ci_up_exp = e[2],
      mean_change_nexp = 9, mean_change_ci_lo_nexp = n[1], mean_change_ci_up_nexp = n[2],
      n_exp = 30, n_nexp = 35),
    es_from_mean_change_ci_single_group = list(
      mean_change_exp = 12, mean_change_ci_lo_exp = e[1], mean_change_ci_up_exp = e[2], n_exp = 30),
    es_from_plot_means = list(
      plot_mean_exp = 12, plot_mean_ci_lo_exp = e[1], plot_mean_ci_up_exp = e[2],
      plot_mean_nexp = 9, plot_mean_ci_lo_nexp = n[1], plot_mean_ci_up_nexp = n[2],
      n_exp = 30, n_nexp = 35),
    es_from_ancova_means_ci = list(
      ancova_mean_exp = 12, ancova_mean_ci_lo_exp = ae[1], ancova_mean_ci_up_exp = ae[2],
      ancova_mean_nexp = 9, ancova_mean_ci_lo_nexp = an[1], ancova_mean_ci_up_nexp = an[2],
      cov_outcome_r = .5, n_cov_ancova = 1, n_exp = 30, n_nexp = 35),
    es_from_plot_ancova_means = list(
      plot_ancova_mean_exp = 12, plot_ancova_mean_ci_lo_exp = ae[1], plot_ancova_mean_ci_up_exp = ae[2],
      plot_ancova_mean_nexp = 9, plot_ancova_mean_ci_lo_nexp = an[1], plot_ancova_mean_ci_up_nexp = an[2],
      cov_outcome_r = .5, n_cov_ancova = 1, n_exp = 30, n_nexp = 35),
    es_from_ancova_means_ci_pre_post = list(
      ancova_mean_pre_exp = 12, ancova_mean_exp = 12, ancova_mean_pre_ci_lo_exp = ae[1], ancova_mean_pre_ci_up_exp = ae[2],
      ancova_mean_ci_lo_exp = ae[1], ancova_mean_ci_up_exp = ae[2], ancova_mean_pre_nexp = 9, ancova_mean_nexp = 9,
      ancova_mean_pre_ci_lo_nexp = an[1], ancova_mean_pre_ci_up_nexp = an[2], ancova_mean_ci_lo_nexp = an[1],
      ancova_mean_ci_up_nexp = an[2], n_exp = 30, n_nexp = 35, cov_outcome_r = .4, n_cov_ancova = 1,
      r_pre_post_exp = .7, r_pre_post_nexp = .7),
    es_from_slope_md_ci = list(slope_md = .4, slope_md_ci_lo = z(.4, .1)[1], slope_md_ci_up = z(.4, .1)[2],
                               slope_duration = 6, mean_pre_sd_exp = 5, mean_pre_sd_nexp = 6, n_exp = 30, n_nexp = 35),
    es_from_linreg_b_ci = list(linreg_b = .4, linreg_b_ci_lo = b[1], linreg_b_ci_up = b[2], n_sample = 60,
                               n_covariates = 1, sd_iv = 1.5, unit_increase_iv = 1),
    es_from_cronbach_alpha = list(cronbach_alpha = .85, cronbach_alpha_ci_lo = al[1],
                                  cronbach_alpha_ci_up = al[2], n_sample = 140, n_items = 10),
    es_from_omega = list(omega = .85, omega_ci_lo = al[1], omega_ci_up = al[2], n_sample = 140, n_items = 10),
    es_from_icc = list(icc = .7, icc_ci_lo = ic[1], icc_ci_up = ic[2], n_sample = 90, n_measurements = 2),
    es_from_sem = list(sem = 3, sem_ci_lo = sm[1], sem_ci_up = sm[2], n_sample = 80),
    es_from_sdc = list(sdc = 8, sdc_level = 90, sdc_ci_lo = sd[1], sdc_ci_up = sd[2], n_sample = 80)
  )
}

test_that("every function reads an interval of any level as the 95% one with the same standard error", {
  ref <- .cl_calls(95)
  for (lv in c(80, 90, 99, 99.9)) {
    cl <- .cl_calls(lv)
    for (i in seq_along(ref)) {
      f <- get(names(ref)[i], envir = asNamespace("metaConvert"))
      a <- .cl_q(do.call(f, c(cl[[i]], list(ci_level = lv))))
      b <- .cl_q(do.call(f, ref[[i]]))
      lab <- paste(names(ref)[i], i, lv)
      expect_identical(names(a), names(b), info = lab)
      for (k in names(b)) {
        if (is.numeric(b[[k]])) expect_equal(a[[k]], b[[k]], tolerance = 1e-8, info = paste(lab, k))
        else expect_identical(a[[k]], b[[k]], info = paste(lab, k))
      }
      est <- intersect(c("logor_se", "logrr_se", "rd_se", "md_se", "d_se", "logvr_se", "z_se", "alpha_se",
                         "omega_se", "icc_se", "sem_se"), names(a))
      expect_true(any(is.finite(unlist(a[est]))), info = lab)
    }
  }
})

test_that("a blank level and 95 change nothing, to the bit", {
  ref <- .cl_calls(95)
  for (i in seq_along(ref)) {
    f <- get(names(ref)[i], envir = asNamespace("metaConvert"))
    b <- .cl_q(do.call(f, ref[[i]]))
    for (lv in list(95, NA, NA_character_, "", "95%", .95, "0.95")) {
      expect_identical(.cl_q(do.call(f, c(ref[[i]], list(ci_level = lv)))), b,
                       info = paste(names(ref)[i], deparse(lv)))
    }
  }
})

test_that("a level is read as a percentage or a proportion, and one that is no level gives no SE", {
  run <- function(lv) .cl_q(es_from_or_ci(or = .27, or_ci_lo = .14, or_ci_up = .51, ci_level = lv))$logor_se
  se99 <- log(.51 / .14) / (2 * qnorm(.995))
  for (lv in list(99, .99, "99", "99%", "99 %")) expect_equal(run(lv), se99, info = deparse(lv))
  for (lv in list(1.96, 2.576, 0, -95, 100, 150, .3)) expect_true(is.na(run(lv)), info = deparse(lv))
  expect_warning(es_from_or_ci(or = .27, or_ci_lo = .14, or_ci_up = .51, ci_level = "wide"), "ci_level")
  # one level per row, or one level for every row
  a <- .cl_q(es_from_or_ci(or = c(.27, .27), or_ci_lo = c(.14, .14), or_ci_up = c(.51, .51), ci_level = c(99, NA)))
  expect_equal(a$logor_se, c(se99, log(.51 / .14) / (2 * qnorm(.975))))
  b <- .cl_q(es_from_or_ci(or = c(.27, .27), or_ci_lo = c(.14, .14), or_ci_up = c(.51, .51), ci_level = 99))
  expect_equal(b$logor_se, c(se99, se99))
})

test_that("the intervals printed by the trials: an adjusted OR at 99%, an adjusted MD at 80%, an OR at 90%", {
  s <- .cl_run(data.frame(user_es_original_measure_adj = "or", user_es_adj = .27, user_ci_lo_adj = .14,
                          user_ci_up_adj = .51, ci_level = c(99, NA)), "logor", digits = 6)
  se <- log(.51 / .14) / (2 * qnorm(c(.995, .975)))
  expect_equal(.cl_num(s$se_adjusted), se, tolerance = 1e-3)
  expect_equal(.cl_num(s$es_adjusted), log(c(.27, .27)), tolerance = 1e-3)
  # the interval returned is the 95% one, narrower than the 99% one entered
  expect_equal(.cl_num(s$es_ci_lo_adjusted)[1], log(.27) - qnorm(.975) * se[1], tolerance = 1e-3)
  expect_equal(.cl_num(s$es_ci_up_adjusted)[1], log(.27) + qnorm(.975) * se[1], tolerance = 1e-3)

  a <- .cl_run(data.frame(ancova_md = -2.1, ancova_md_ci_lo = -3.4, ancova_md_ci_up = -.8, cov_outcome_r = .5,
                          n_cov_ancova = 1, n_exp = 40, n_nexp = 42, ci_level = 80), "md")
  expect_equal(.cl_num(a$se_adjusted), 2.6 / (2 * qt(.9, 79)), tolerance = 1e-2)

  o <- .cl_run(data.frame(or = 1.9, or_ci_lo = 1.2, or_ci_up = 3.0, ci_level = 90), "logor")
  expect_equal(.cl_num(o$se_crude), log(3 / 1.2) / (2 * qnorm(.95)), tolerance = 1e-2)
})

# one row per interval of the sheet, at `level`, in the columns of convert_df()
.cl_sheet <- function(level, printed = NA) {
  cl <- .cl_calls(level)
  rows <- lapply(seq_along(cl), function(i) {
    d <- cl[[i]]
    if (grepl("variab", names(cl)[i])) return(NULL)
    if (!is.na(printed)) for (k in grep("_ci_(lo|up)", names(d))) d[[k]] <- round(d[[k]], printed)
    as.data.frame(d)
  })
  z <- function(est, se, f = identity) .cl_ci(est, se, level, Inf, f)
  user <- list(
    list("d", .4, z(.4, .15)), list("g", .4, z(.4, .15)), list("md", 3, z(3, 1.1)), list("or", 1.8, z(log(1.8), .3, exp)),
    list("logor", log(1.8), z(log(1.8), .3)), list("rr", 1.4, z(log(1.4), .2, exp)),
    list("irr", 1.4, z(log(1.4), .2, exp)), list("hr", 1.4, z(log(1.4), .2, exp)), list("rd", .12, z(.12, .05)),
    list("r", .4, z(atanh(.4), .1, tanh)), list("z", .4, z(.4, .1)), list("or", 1.8, c(0, z(log(1.8), .3, exp)[2])),
    list("nnt", 8, 1 / rev(z(1 / 8, .04))), list("dw", .4, z(.4, .15)), list("mdw", 3, z(3, 1.1)))
  for (scope in c("crude", "adj")) for (u in user) {
    d <- data.frame(u[[1]], u[[2]], u[[3]][1], u[[3]][2])
    names(d) <- paste0(c("user_es_original_measure_", "user_es_", "user_ci_lo_", "user_ci_up_"), scope)
    d$n_exp <- 90; d$n_nexp <- 95; d$n_sample <- 185
    rows <- c(rows, list(d))
  }
  # an interval without its estimate
  d <- data.frame(user_es_original_measure_crude = "or", user_ci_lo_crude = z(log(1.8), .3, exp)[1],
                  user_ci_up_crude = z(log(1.8), .3, exp)[2])
  rows <- c(rows, list(d))
  rows <- Filter(Negate(is.null), rows)
  cols <- unique(unlist(lapply(rows, names)))
  out <- do.call(rbind, lapply(rows, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] }))
  out$ci_level <- if (level == 95) NA else level
  out$study_id <- paste0("s", seq_len(nrow(out)))
  out
}

test_that("convert_df() reads ci_level on every interval of the sheet, with the same flags", {
  # the class of the flags of each row, the values of a message being those of the interval entered
  cls <- function(f) vapply(strsplit(as.character(f), " | ", fixed = TRUE), function(v) {
    v <- v[!is.na(v) & nzchar(v)]
    paste(sort(gsub("[0-9.eE+-]+", "#", substr(v, 1, 60))), collapse = " | ")
  }, "")
  b <- .cl_sheet(95)
  for (m in c("d", "md", "or", "rd", "nnt", "z", "hr", "mdw", "logvr", "alpha", "omega", "icc", "sem", "zp")) {
    sb <- .cl_run(b, m)
    for (lv in c(99, if (m %in% c("d", "or")) 80)) {
      sa <- .cl_run(.cl_sheet(lv), m)
      for (scope in c("_crude", "_adjusted")) {
        for (k in c("es", "se", "es_ci_lo", "es_ci_up")) {
          expect_equal(.cl_num(sa[[paste0(k, scope)]]), .cl_num(sb[[paste0(k, scope)]]), tolerance = 2e-3,
                       info = paste(m, lv, k, scope))
        }
        for (k in c("info_used", "es_guidance")) {
          expect_identical(as.character(sa[[paste0(k, scope)]]), as.character(sb[[paste0(k, scope)]]),
                           info = paste(m, lv, k, scope))
        }
        expect_identical(cls(sa[[paste0("flags", scope)]]), cls(sb[[paste0("flags", scope)]]), info = paste(m, lv, scope))
      }
    }
  }
})

test_that("a level that is no confidence level is named, and the interval is not read as a 95% one", {
  d <- data.frame(study_id = c("a", "b", "c"), or = 1.8, or_ci_lo = 1.1, or_ci_up = 2.9, ci_level = c(1.96, 150, 99))
  s <- .cl_run(d, "logor")
  expect_true(all(is.na(.cl_num(s$se_crude)[1:2])))
  expect_match(s$flags_crude[1], "[INVALID] 'ci_level' = 1.96 is not a confidence level (below 50%", fixed = TRUE)
  expect_match(s$flags_crude[2], "[INVALID] 'ci_level' = 150 is not a confidence level", fixed = TRUE)
  expect_false(grepl("ci_level", s$flags_crude[3]))
  # nothing is said where the row has no interval
  s <- .cl_run(data.frame(or = 1.8, logor_se = .2, ci_level = 1.96), "logor")
  expect_false(grepl("ci_level", s$flags_crude))
  expect_equal(.cl_num(s$se_crude), .2)
  # a text that is no number stops the run, as in every numeric column
  expect_error(.cl_run(data.frame(or = 1.8, or_ci_lo = 1.1, or_ci_up = 2.9, ci_level = "wide"), "logor"), "ci_level")
})

test_that("a standard error entered beside the interval is still the one read", {
  s <- .cl_run(data.frame(user_es_original_measure_adj = "or", user_es_adj = .27, user_ci_lo_adj = .14,
                          user_ci_up_adj = .51, user_se_adj = .251, ci_level = 99), "logor")
  expect_equal(.cl_num(s$se_adjusted), .251)
  # and the interval returned is the 95% one of that standard error
  expect_equal(.cl_num(s$es_ci_lo_adjusted), log(.27) - qnorm(.975) * .251, tolerance = 1e-2)
})

test_that("the 2x2 table behind a ratio is read on the level of its interval", {
  # 30 cases of 80 against 18 of 85
  tb <- c(30, 50, 18, 67)
  or <- (tb[1] * tb[4]) / (tb[2] * tb[3]); se <- sqrt(sum(1 / tb)); rr <- (30 / 80) / (18 / 85)
  for (lv in c(80, 90, 99)) {
    ci <- round(exp(log(or) + c(-1, 1) * qnorm(.cl_p(lv)) * se), 3)
    a <- .cl_q(es_from_or_ci(or = round(or, 3), or_ci_lo = ci[1], or_ci_up = ci[2], n_exp = 80, n_nexp = 85,
                             or_to_rr = "metaumbrella_exp", ci_level = lv))
    expect_equal(a$logrr, log(rr), tolerance = 1e-6, info = lv)
    # an exact interval of that level (fisher.test())
    ft <- fisher.test(matrix(c(tb[1], tb[3], tb[2], tb[4]), 2), conf.level = lv / 100)
    b <- .cl_q(es_from_or_ci(or = round(unname(ft$estimate), 3), or_ci_lo = round(ft$conf.int[1], 3),
                             or_ci_up = round(ft$conf.int[2], 3), n_exp = 80, n_nexp = 85,
                             or_to_rr = "metaumbrella_exp", ci_level = lv))
    expect_true(is.na(b$logrr) || abs(b$logrr - log(rr)) < log(1.1), info = lv)
  }
  # the risk ratio
  k <- sqrt(1 / 30 - 1 / 80 + 1 / 18 - 1 / 85)
  ci <- round(exp(log(rr) + c(-1, 1) * qnorm(.995) * k), 3)
  a <- .cl_q(es_from_rr_ci(rr = round(rr, 3), rr_ci_lo = ci[1], rr_ci_up = ci[2], n_cases = 48, n_controls = 117,
                           rr_to_or = "metaumbrella", ci_level = 99))
  expect_equal(a$logor, log(or), tolerance = 1e-6)
  # the same through the user's own columns
  ci <- round(exp(log(or) + c(-1, 1) * qnorm(.995) * se), 3)
  s <- .cl_run(data.frame(user_es_original_measure_adj = "or", user_es_adj = round(or, 3), user_ci_lo_adj = ci[1],
                          user_ci_up_adj = ci[2], n_exp = 80, n_nexp = 85, ci_level = 99), "logrr",
               or_to_rr = "metaumbrella_exp")
  expect_equal(.cl_num(s$es_adjusted), log(rr), tolerance = 1e-2)
})

test_that("pool_arms() reads the intervals of the arms on their level", {
  # an SD in the first arm and an interval in the second, an interval in the shared arm (rows 1 and 2)
  mk <- function(level, shared = level) {
    level <- rep_len(level, 2); shared <- rep_len(shared, 2)
    ci <- function(m, s, n, lv) .cl_ci(m, s / sqrt(n), lv, n - 1)
    e2 <- ci(13, 6, 28, level[2])
    n1 <- vapply(shared, function(lv) ci(9, 5.5, 32, lv), numeric(2))
    data.frame(study_id = "a", side = "exp", mean_exp = c(12, 13), mean_sd_exp = c(5, NA),
               mean_ci_lo_exp = c(NA, e2[1]), mean_ci_up_exp = c(NA, e2[2]), mean_nexp = 9,
               mean_ci_lo_nexp = n1[1, ], mean_ci_up_nexp = n1[2, ], n_exp = c(30, 28), n_nexp = 32, ci_level = level)
  }
  pool <- function(d, method = "pool") {
    .cl_q(pool_arms(d, study_id = "study_id", pool_side = "side", method = method))
  }
  for (h in c("pool", "split")) {
    b <- .cl_run(pool(mk(95), h), "md")
    expect_false(anyNA(.cl_num(b$se_crude)[if (h == "pool") 1 else 2]))
    # one level, then two levels in one study
    for (d in list(mk(99), mk(c(99, 90)), mk(c(NA, 99), c(95, 99)))) {
      a <- .cl_run(pool(d, h), "md")
      expect_equal(.cl_num(a$es_crude), .cl_num(b$es_crude), info = h)
      expect_equal(.cl_num(a$se_crude), .cl_num(b$se_crude), info = h)
    }
  }
  # an interval whose level is no level is not pooled, and is named
  d <- mk(c(NA, 150), c(95, 95))
  expect_warning(suppressMessages(pool_arms(d, study_id = "study_id", pool_side = "side")), "'ci_level' is not a confidence level")
})

test_that("ci_level is in the sheet, in see_input_data() and in the help pages of the functions that read it", {
  sh <- .cl_q(data_extraction_sheet(verbose = FALSE, extension = "data.frame"))
  expect_true("ci_level" %in% sh[[1]] || "ci_level" %in% names(sh))
  expect_true(any(grepl("ci_level", unlist(.cl_q(see_input_data(measure = "all", verbose = FALSE, extension = "data.frame"))))))
  ns <- asNamespace("metaConvert")
  reads <- vapply(getNamespaceExports("metaConvert"), function(f) {
    is.function(ns[[f]]) && any(grepl("ci_(lo|up)", names(formals(ns[[f]])))) && grepl("^es_", f)
  }, logical(1))
  for (f in names(reads)[reads]) expect_true("ci_level" %in% names(formals(ns[[f]])), info = f)
})
