# The p-value of an adjusted ratio or risk difference entered by the user: user_pval_adj
# (2026-12-31). It is read as or_pval, rr_pval and rd_pval are.

.up_q <- function(expr) suppressWarnings(suppressMessages(expr))
.up_run <- function(d, m, ...) {
  .up_q(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE, guidance = TRUE))
}
.up_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
.up_se <- function(est, p) abs(est / qnorm(p / 2, lower.tail = FALSE))
.up_adj <- function(type, es, p, ..., measure = "logor") {
  .up_q(es_from_user_adj(user_es_original_measure_adj = type, user_es_adj = es, user_pval_adj = p,
                         user_es_target_measure_adj = measure, ...))
}

test_that("an adjusted odds ratio printed with its p alone gives the effect of or_pval", {
  # 3.377, p = .001, as printed by a trial
  a <- .up_adj("or", 3.377, .001)
  b <- .up_q(es_from_or_pval(or = 3.377, or_pval = .001))
  expect_equal(a$logor, log(3.377))
  expect_equal(a$logor_se, .up_se(log(3.377), .001))
  for (k in c("logor", "logor_se", "logor_ci_lo", "logor_ci_up")) expect_equal(a[[k]], b[[k]], info = k)
  expect_identical(a$info_used, "user_input_adj")
  # in convert_df(), under each measure an odds ratio gives, with the columns those conversions read
  more <- list(n_exp = 60, n_nexp = 64, n_cases = 50, n_controls = 74, baseline_risk = .3)
  d1 <- data.frame(user_es_original_measure_adj = "or", user_es_adj = 3.377, user_pval_adj = .001, more)
  d2 <- data.frame(or = 3.377, or_pval = .001, more)
  for (m in c("or", "logor", "d", "g", "r", "z", "rr", "logrr", "rd", "nnt")) {
    s1 <- .up_run(d1, m); s2 <- .up_run(d2, m, hierarchy = "or_pval")
    for (k in c("es", "se", "es_ci_lo", "es_ci_up")) {
      expect_equal(.up_num(s1[[paste0(k, "_adjusted")]]), .up_num(s2[[paste0(k, "_crude")]]), info = paste(m, k))
    }
    expect_false(is.na(.up_num(s1$es_adjusted)), info = m)
    expect_identical(as.character(s1$info_used_adjusted), "user_input_adj", info = m)
    expect_true(is.na(.up_num(s1$es_crude)), info = m)
  }
})

test_that("the RR, IRR, HR and RD are read in the same way, on both scales of a ratio", {
  for (ty in c("or", "rr", "irr", "hr")) {
    tg <- paste0("log", ty)
    a <- .up_adj(ty, .62, .03, measure = tg)
    b <- .up_adj(tg, log(.62), .03, measure = tg)
    expect_equal(a[[tg]], log(.62), info = ty)
    expect_equal(a[[paste0(tg, "_se")]], .up_se(log(.62), .03), info = ty)
    expect_equal(a[[paste0(tg, "_ci_up")]], log(.62) + qnorm(.975) * .up_se(log(.62), .03), info = ty)
    for (k in paste0(tg, c("", "_se", "_ci_lo", "_ci_up"))) expect_equal(b[[k]], a[[k]], info = paste(ty, k))
  }
  a <- .up_adj("rr", .62, .03, measure = "logrr")
  b <- .up_q(es_from_rr_pval(rr = .62, rr_pval = .03))
  for (k in paste0("logrr", c("", "_se", "_ci_lo", "_ci_up"))) expect_equal(a[[k]], b[[k]], info = k)
  a <- .up_adj("rd", .12, .04, measure = "rd")
  b <- .up_q(es_from_rd_pval(rd = .12, rd_pval = .04))
  for (k in paste0("rd", c("", "_se", "_ci_lo", "_ci_up"))) expect_equal(a[[k]], b[[k]], info = k)
  # no type entered under rd: the value is a risk difference, as with its standard error
  s <- .up_run(data.frame(user_es_adj = .12, user_pval_adj = .04), "rd")
  expect_equal(.up_num(s$se_adjusted), round(.up_se(.12, .04), 3), tolerance = .01)
  # the names of the measures are read as elsewhere
  expect_equal(.up_adj("Odds Ratio", 3.377, .001)$logor_se, .up_se(log(3.377), .001))
})

test_that("a printed standard error or interval stays first", {
  for (ty in c("or", "rr", "irr", "hr")) {
    tg <- paste0("log", ty)
    se_p <- .up_adj(ty, 2, .2, user_se_adj = .3, measure = tg)
    se_0 <- .up_q(es_from_user_adj(ty, 2, user_se_adj = .3, user_es_target_measure_adj = tg))
    ci_p <- .up_adj(ty, 2, .2, user_ci_lo_adj = 1.1, user_ci_up_adj = 3.64, measure = tg)
    ci_0 <- .up_q(es_from_user_adj(ty, 2, user_ci_lo_adj = 1.1, user_ci_up_adj = 3.64, user_es_target_measure_adj = tg))
    for (k in paste0(tg, c("", "_se", "_ci_lo", "_ci_up"))) {
      expect_equal(se_p[[k]], se_0[[k]], info = k)
      expect_equal(ci_p[[k]], ci_0[[k]], info = k)
    }
  }
  # one bound alone is not an interval: the p gives the standard error
  one <- .up_adj("or", 2, .02, user_ci_up_adj = 3.64)
  expect_equal(one$logor_se, .up_se(log(2), .02))
  # several rows, each with what it has
  mix <- .up_q(es_from_user_adj(user_es_original_measure_adj = c("or", "or", "or", "g"),
                                user_es_adj = c(2, 2, 2, .4), user_se_adj = c(.3, NA, NA, .2),
                                user_ci_lo_adj = c(NA, 1.1, NA, NA), user_ci_up_adj = c(NA, 3.64, NA, NA),
                                user_pval_adj = c(.001, .001, .04, .04), user_es_target_measure_adj = "logor",
                                n_exp = 30, n_nexp = 30))
  expect_equal(mix$logor_se[1:3], c(.3, (log(3.64) - log(1.1)) / (2 * qnorm(.975)), .up_se(log(2), .04)))
  expect_false(is.na(mix$logor[4]))
})

test_that("a p read as a bound is said, and one of 0 or 1 gives no effect size", {
  d <- data.frame(user_es_original_measure_adj = "or", user_es_adj = 3.377, user_pval_adj = .001)
  s <- .up_run(d, "or")
  fl <- as.character(s$flags_adjusted)
  expect_match(fl, "[INFO] 'user_pval_adj' = 0.001 sets the standard error", fixed = TRUE)
  expect_match(fl, "if the study printed p < 0.001, the value is a bound", fixed = TRUE)
  # not on a p that is not a threshold, nor where the p is not what gives the standard error
  s <- .up_run(transform(d, user_pval_adj = .013), "or")
  expect_false(grepl("is a bound", s$flags_adjusted, fixed = TRUE))
  s <- .up_run(transform(d, user_se_adj = .35), "or")
  expect_false(grepl("is a bound", s$flags_adjusted, fixed = TRUE))
  # 0, 1 and a value outside 0 to 1
  for (p in c(0, 1, 1.4)) {
    s <- .up_run(transform(d, user_pval_adj = p), "or")
    expect_true(is.na(.up_num(s$es_adjusted)) || is.na(.up_num(s$se_adjusted)), info = p)
    expect_match(paste(s$flags_adjusted), "[INVALID]", fixed = TRUE, info = p)
    expect_match(paste(s$flags_adjusted), "user_pval_adj", fixed = TRUE, info = p)
    expect_true(is.na(.up_adj("or", 3.377, p)$logor_se), info = p)
  }
  # an odds ratio of 1 has no standard error in its p, as under or_pval
  expect_true(is.na(.up_adj("or", 1, .9)$logor_se))
})

test_that("a type whose p is not read keeps its result, and the row says so", {
  d <- data.frame(user_es_original_measure_adj = c("d", "g", "md", "r", "nnt"), user_es_adj = c(.4, .4, 3, .3, 8),
                  n_exp = 40, n_nexp = 42, n_sample = 82)
  d$user_es_original_measure_adj <- as.character(d$user_es_original_measure_adj)
  for (m in c("g", "r", "md", "nnt")) {
    s0 <- .up_run(d, m); s1 <- .up_run(transform(d, user_pval_adj = .03), m)
    for (k in c("es_adjusted", "se_adjusted", "info_used_adjusted")) expect_identical(s1[[k]], s0[[k]], info = paste(m, k))
  }
  s <- .up_run(transform(d[3, ], user_pval_adj = .03), "md")
  txt <- paste(s$flags_adjusted, s$es_guidance_adjusted)
  expect_match(txt, "'user_pval_adj' is not read", fixed = TRUE)
  expect_match(txt, "ancova_md_pval", fixed = TRUE)
})

test_that("the direction of the value is reversed with reverse_user_es_adj", {
  a <- .up_adj("or", 3.377, .001, reverse_user_es_adj = TRUE)
  b <- .up_adj("or", 1 / 3.377, .001)
  for (k in c("logor", "logor_se", "logor_ci_lo", "logor_ci_up")) expect_equal(a[[k]], b[[k]], info = k)
  a <- .up_adj("rd", .12, .04, measure = "rd", reverse_user_es_adj = TRUE)
  expect_equal(c(a$rd, a$rd_se), c(-.12, .up_se(.12, .04)))
})

test_that("the guidance offers the p of an adjusted ratio and never that of an adjusted d", {
  s <- .up_run(data.frame(user_es_original_measure_adj = c("or", "hr"), user_es_adj = c(2, 1.4)), "or")
  expect_match(s$es_guidance_adjusted[1], "user_pval_adj", fixed = TRUE)
  s <- .up_run(data.frame(user_es_original_measure_adj = "md", user_es_adj = 2), "md")
  expect_false(grepl("user_pval_adj", s$es_guidance_adjusted, fixed = TRUE))
  # the crude value has no such column
  s <- .up_run(data.frame(user_es_original_measure_crude = "or", user_es_crude = 2), "or")
  expect_false(grepl("user_pval", s$es_guidance_crude, fixed = TRUE))
})

test_that("the column is in the sheet and pool_arms() treats it as the other p-values", {
  for (m in c("or", "rr", "irr", "hr", "rd")) {
    sh <- .up_q(data_extraction_sheet(measure = m, verbose = FALSE, extension = "data.frame"))
    expect_true("user_pval_adj" %in% names(sh), info = m)
  }
  d <- data.frame(study_id = "s1", side = "exp", user_es_original_measure_adj = "or", user_es_adj = c(2, 3),
                  user_pval_adj = c(.02, .03), n_cases_exp = c(10, 12), n_controls_exp = c(20, 18),
                  n_cases_nexp = 6, n_controls_nexp = 24, n_exp = 30, n_nexp = 30)
  for (h in c("pool", "split")) {
    w <- character(0)
    p <- withCallingHandlers(
      suppressMessages(pool_arms(d, study_id = "study_id", pool_side = "side", method = h, verbose = FALSE)),
      warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    expect_true(all(is.na(p$user_pval_adj)), info = h)
    expect_true(any(grepl("user_pval_adj", w, fixed = TRUE)), info = h)
  }
})

test_that("a crude value entered with its interval, or with its standard error, is read as before", {
  d <- data.frame(user_es_original_measure_crude = "or", user_es_crude = 2, user_se_crude = c(.3, NA, NA),
                  user_ci_lo_crude = c(NA, 1.1, NA), user_ci_up_crude = c(NA, 3.6, NA))
  s <- .up_run(d, "logor")
  expect_equal(.up_num(s$se_crude), c(.3, round(log(3.6 / 1.1) / (2 * qnorm(.975)), 3), NA), tolerance = 1e-2)
})
