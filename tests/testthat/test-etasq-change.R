# The partial eta squared of the group by time interaction of a mixed ANOVA (two groups, two time
# points): etasq_change (2026-12-31). It gives the effect of the F it comes from.

.ec_q <- function(expr) suppressWarnings(suppressMessages(expr))
.ec_run <- function(d, m = "g", ..., digits = 6) {
  .ec_q(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE, guidance = TRUE, digits = digits))
}
.ec_eta <- function(f, n) f / (f + n - 2)

test_that("the eta squared of an interaction gives the effect of the F it comes from", {
  d <- expand.grid(f = c(.4, 2.1, 6.29, 25), pp = c("cooper", "morris_dz"), sv = c("borenstein", "hedges_olkin"),
                   stringsAsFactors = FALSE)
  args <- list(n_exp = 60, n_nexp = 68, r_pre_post_exp = .6, r_pre_post_nexp = .7, pre_post_to_smd = d$pp,
               smd_var = d$sv)
  for (extra in list(list(), list(mean_change_exp = -4, mean_change_nexp = -1.5))) {
    a <- do.call(es_from_etasq_change, c(list(etasq_change = .ec_eta(d$f, 128)), args, extra))
    b <- do.call(es_from_anova_f_change, c(list(anova_f_change = d$f), args, extra))
    expect_identical(names(a), names(b))
    expect_true(all(a$info_used == "etasq_change"))
    for (k in setdiff(names(b), "info_used")) expect_equal(a[[k]], b[[k]], tolerance = 1e-10, info = k)
  }
  # the direction: the mean changes, then the reverse flag
  expect_true(all(a$d < 0))
  r <- es_from_etasq_change(.047, 60, 68, reverse_etasq_change = TRUE)
  expect_equal(r$d, -es_from_etasq_change(.047, 60, 68)$d)
  expect_true(is.na(r$md))
})

test_that("F(1, 125.28) = 6.29 and its partial eta squared of .047 agree to the rounding", {
  # 127 participants: 125.28 is close to n_exp + n_nexp - 2 = 125
  a <- es_from_etasq_change(etasq_change = .047, n_exp = 63, n_nexp = 64)
  b <- es_from_anova_f_change(anova_f_change = 6.29, n_exp = 63, n_nexp = 64)
  expect_equal(a$g, b$g, tolerance = .02)
  expect_equal(a$g_se, b$g_se, tolerance = .001)
  # .047 as an eta squared of one time point is another effect
  expect_gt(abs(es_from_etasq(etasq = .047, n_exp = 63, n_nexp = 64)$g), 1.5 * abs(a$g))
})

test_that("the group by time t of raw data, its F and its eta squared are one effect", {
  set.seed(31)
  g <- rep(0:1, c(22, 27)); pre <- rnorm(49, 20, 5); post <- .7 * pre + rnorm(49, 6 - 3 * g, 3)
  long <- data.frame(id = factor(rep(1:49, 2)), g = factor(rep(g, 2)), time = factor(rep(0:1, each = 49)), y = c(pre, post))
  tab <- summary(stats::aov(y ~ g * time + Error(id / time), data = long))[["Error: id:time"]][[1]]
  ss <- tab[["Sum Sq"]]; nm <- trimws(rownames(tab))
  eta <- ss[nm == "g:time"] / (ss[nm == "g:time"] + ss[nm == "Residuals"])
  tt <- stats::t.test((post - pre)[g == 1], (post - pre)[g == 0], var.equal = TRUE)$statistic
  a <- es_from_etasq_change(eta, 27, 22, mean_change_exp = mean((post - pre)[g == 1]),
                            mean_change_nexp = mean((post - pre)[g == 0]))
  b <- es_from_student_t_change(unname(tt), 27, 22, mean_change_exp = mean((post - pre)[g == 1]),
                                mean_change_nexp = mean((post - pre)[g == 0]))
  for (k in c("d", "d_se", "g", "g_se", "md", "md_se", "logor", "r", "z")) {
    expect_equal(a[[k]], b[[k]], tolerance = 1e-8, info = k)
  }
})

test_that("a value outside 0 to 1 gives no effect size and is named", {
  x <- .ec_q(es_from_etasq_change(c(-.1, 0, 1, 1.2, NA), 30, 30))
  expect_identical(is.na(x$d), c(TRUE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(x$d[2], 0)
  expect_error(es_from_etasq_change("a", 30, 30), "'etasq_change' argument must be numeric")
  s <- .ec_run(data.frame(etasq_change = c(1.2, -.1, .05), n_exp = 30, n_nexp = 30))
  expect_match(s$flags_crude[1], "[INVALID] Out-of-range eta-squared: 'etasq_change' = 1.2", fixed = TRUE)
  expect_match(s$flags_crude[2], "etasq_change", fixed = TRUE)
  expect_identical(is.na(suppressWarnings(as.numeric(s$es_crude))), c(TRUE, TRUE, FALSE))
})

test_that("convert_df() reads it after the other statistics of the changes, under the same measures", {
  f <- 6.29; n1 <- 60; n2 <- 68; eta <- .ec_eta(f, n1 + n2)
  d <- data.frame(study_id = c("eta", "f"), etasq_change = c(eta, NA), anova_f_change = c(NA, f), n_exp = n1,
                  n_nexp = n2, mean_change_exp = 5, mean_change_nexp = 3, r_pre_post_exp = .7, r_pre_post_nexp = .7)
  for (m in c("d", "g", "md", "or", "logor", "r", "z")) {
    s <- .ec_run(d, m)
    expect_identical(as.character(s$info_used_crude), c("etasq_change", "anova_f_change"), info = m)
    for (k in c("es_crude", "se_crude", "es_ci_lo_crude", "es_ci_up_crude")) {
      expect_equal(s[[k]][1], s[[k]][2], info = paste(m, k))
    }
    # the notes of the F (default correlation, pooled SD...) are those of its eta squared
    cls <- gsub("anova_f_change|etasq_change|F of the changes|eta squared of the changes", "#", s$flags_crude)
    expect_identical(cls[1], cls[2], info = m)
  }
  for (m in c("rr", "mdw", "logvr", "rd")) {
    s <- .ec_run(d, m)
    expect_true(all(is.na(s$es_crude) | !nzchar(s$es_crude)), info = m)
  }
  # beside the F, its p-value or the t, the row keeps the effect it had
  b <- data.frame(etasq_change = .2, anova_f_change = c(6.29, NA, NA), anova_f_change_pval = c(NA, .013, NA),
                  student_t_change = c(NA, NA, 2.5), n_exp = 60, n_nexp = 68)
  expect_identical(as.character(.ec_run(b, "d")$info_used_crude),
                   c("anova_f_change", "anova_f_change_pval", "student_t_change"))
  # one value of the interaction beside an eta squared of the end point: two columns, two effects
  e <- .ec_run(data.frame(etasq = .047, etasq_change = .047, n_exp = 60, n_nexp = 68), "d")
  expect_identical(as.character(e$info_used_crude), "etasq")
})

test_that("the reversed direction, the hierarchy, the guidance and the default correlation", {
  d <- data.frame(etasq_change = .047, n_exp = 60, n_nexp = 68, reverse_etasq_change = c(TRUE, FALSE))
  s <- .ec_run(d, "d")
  expect_equal(s$es_crude[1], -s$es_crude[2])
  expect_match(s$flags_crude[1], "r_pre_post|pre-post correlation")
  h <- .ec_run(data.frame(etasq_change = .047, anova_f_change = 6.29, n_exp = 60, n_nexp = 68), "d",
               es_selected = "hierarchy", hierarchy = "etasq_change > anova_f_change")
  expect_identical(as.character(h$info_used_crude), "etasq_change")
  g <- .ec_run(data.frame(etasq_change = .047, n_exp = 60), "g")
  expect_match(g$es_guidance_crude, "n_nexp", fixed = TRUE)
  g <- .ec_run(data.frame(etasq_change = .047, n_exp = 60, n_nexp = 68), "md")
  expect_match(g$es_guidance_crude, "mean_change_exp", fixed = TRUE)
})

test_that("the correlation the row's own SDs and its eta squared imply is that of the F", {
  mk <- function(eta, f) data.frame(etasq_change = eta, anova_f_change = f, n_exp = 60, n_nexp = 68,
                                    mean_pre_exp = 20, mean_exp = 25, mean_pre_nexp = 20, mean_nexp = 23,
                                    mean_pre_sd_exp = 6, mean_sd_exp = 6, mean_pre_sd_nexp = 6, mean_sd_nexp = 6)
  a <- .ec_run(mk(.ec_eta(6.29, 128), NA), "d"); b <- .ec_run(mk(NA, 6.29), "d")
  ra <- regmatches(a$flags_crude, regexpr("correlation of about [0-9.]+|r_pre_post_exp = [0-9.]+", a$flags_crude))
  rb <- regmatches(b$flags_crude, regexpr("correlation of about [0-9.]+|r_pre_post_exp = [0-9.]+", b$flags_crude))
  expect_identical(ra, rb)
  expect_identical(a$es_crude, b$es_crude)
})

test_that("etasq_change is on the sheets and in see_input_data(), and pool_arms() sets it to missing", {
  for (m in c("d", "g", "md")) {
    sh <- .ec_q(data_extraction_sheet(measure = m, verbose = FALSE))
    expect_true(all(c("etasq_change", "reverse_etasq_change") %in% names(sh)), info = m)
  }
  expect_match(sh$etasq_change, "group by time interaction")
  expect_false("etasq_change" %in% names(.ec_q(data_extraction_sheet(measure = "gw", verbose = FALSE))))
  tab <- .ec_q(see_input_data(measure = "all", verbose = FALSE))
  row <- tab[tab$hierarch_name == "etasq_change", ]
  expect_identical(nrow(row), 1L)
  expect_identical(as.character(row$corresponding_R_function), "es_from_etasq_change()")
  expect_identical(as.character(row$natural_effect_size_measure), "D+G+MD")
  d <- data.frame(study_id = "s", side = "exp", etasq_change = c(.05, .08), n_exp = c(20, 22), n_nexp = 24)
  for (h in c("pool", "split")) {
    w <- character(0)
    p <- withCallingHandlers(suppressMessages(pool_arms(d, "study_id", "side", method = h, verbose = FALSE)),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    expect_true(all(is.na(p$etasq_change)), info = h)
    expect_true(any(grepl("etasq_change", w, fixed = TRUE)), info = h)
  }
})
