# The adjusted means of two groups at baseline and at the end (2026-12-31): ancova_mean_pre_* beside
# ancova_mean_*, for the difference between the groups in change.

.ap_q <- function(expr) suppressWarnings(suppressMessages(expr))
.ap_num <- function(v) suppressWarnings(as.numeric(as.character(v)))
.ap_run <- function(d, m = "g", ...) {
  .ap_q(summary(convert_df(d, measure = m, verbose = FALSE, ...), flags = TRUE, guidance = TRUE, digits = 8))
}
# a trial of 40 and 38 whose raw SDs are 10 (baseline) and 11 (end), read at a correlation R with the
# covariate, as adjusted means with the SE or the interval of the model
.ap_row <- function(R = .5, ci = NULL, ...) {
  k <- sqrt(1 - R^2); n <- c(40, 38)
  se <- c(10, 11, 10, 11) * k / sqrt(n[c(1, 1, 2, 2)])
  m <- c(48.2, 39.1, 47.5, 43.9)
  a <- data.frame(study_id = "a", ancova_mean_pre_exp = m[1], ancova_mean_exp = m[2], ancova_mean_pre_nexp = m[3],
                  ancova_mean_nexp = m[4], n_exp = n[1], n_nexp = n[2], cov_outcome_r = R, n_cov_ancova = 1,
                  r_pre_post_exp = .7, r_pre_post_nexp = .7)
  if (is.null(ci)) {
    a$ancova_mean_pre_se_exp <- se[1]; a$ancova_mean_se_exp <- se[2]
    a$ancova_mean_pre_se_nexp <- se[3]; a$ancova_mean_se_nexp <- se[4]
  } else {
    h <- qt(1 - (1 - ci / 100) / 2, sum(n) - 3) * se
    a$ancova_mean_pre_ci_lo_exp <- m[1] - h[1]; a$ancova_mean_pre_ci_up_exp <- m[1] + h[1]
    a$ancova_mean_ci_lo_exp <- m[2] - h[2]; a$ancova_mean_ci_up_exp <- m[2] + h[2]
    a$ancova_mean_pre_ci_lo_nexp <- m[3] - h[3]; a$ancova_mean_pre_ci_up_nexp <- m[3] + h[3]
    a$ancova_mean_ci_lo_nexp <- m[4] - h[4]; a$ancova_mean_ci_up_nexp <- m[4] + h[4]
    if (ci != 95) a$ci_level <- ci
  }
  z <- list(...); for (k in names(z)) a[[k]] <- z[[k]]
  a
}
.ap_f <- function(d, f = es_from_ancova_means_se_pre_post, ...) {
  a <- as.list(d); a <- a[intersect(names(a), names(formals(f)))]
  z <- list(...); a[names(z)] <- z
  .ap_q(do.call(f, a))
}
.ap_ref <- function(...) .ap_q(es_from_means_sd_pre_post(48.2, 39.1, 10, 11, 47.5, 43.9, 10, 11, 40, 38, .7, .7, pool_sd = TRUE, ...))
.ap_cols <- c(t(outer(c("d", "g", "md", "r", "z", "logor"), c("", "_se", "_ci_lo", "_ci_up"), paste0)))

test_that("the effect is that of the unadjusted SDs of the scores, whatever the covariate explains", {
  ref <- .ap_ref()
  expect_equal(ref$md, -5.5)
  for (R in c(0, .3, .5, .8)) {
    a <- .ap_f(.ap_row(R))
    expect_equal(a[.ap_cols], ref[.ap_cols], tolerance = 1e-8, info = R, ignore_attr = TRUE)
    for (lv in c(95, 90)) {
      b <- .ap_f(.ap_row(R, ci = lv), es_from_ancova_means_ci_pre_post)
      expect_equal(b[.ap_cols], ref[.ap_cols], tolerance = 1e-8, info = paste(R, lv), ignore_attr = TRUE)
    }
    # the raw baseline SDs give the correlation with the covariate
    u <- .ap_f(.ap_row(R, cov_outcome_r = NA_real_, mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10))
    expect_equal(u[.ap_cols], ref[.ap_cols], tolerance = 1e-8, info = R, ignore_attr = TRUE)
  }
  for (pp in c("morris_drm", "morris_dz", "morris_dav")) for (sv in c("borenstein", "hedges_olkin")) {
    expect_equal(.ap_f(.ap_row(), pre_post_to_smd = pp, smd_var = sv)[.ap_cols],
                 .ap_ref(pre_post_to_smd = pp, smd_var = sv)[.ap_cols], tolerance = 1e-8, info = paste(pp, sv), ignore_attr = TRUE)
  }
  # the direction, and the default correlation of 0.8
  expect_equal(.ap_f(.ap_row(), reverse_ancova_means = TRUE)$d, -ref$d, tolerance = 1e-8)
  expect_equal(.ap_f(.ap_row(r_pre_post_exp = NA_real_, r_pre_post_nexp = NA_real_))$md_se,
               .ap_f(.ap_row(r_pre_post_exp = .8, r_pre_post_nexp = .8))$md_se)
  # the unadjusted SDs of the baseline standardize the difference when they are given
  v <- .ap_f(.ap_row(mean_pre_sd_exp = 9, mean_pre_sd_nexp = 12))
  expect_equal(v$d, -5.5 / sqrt((39 * 81 + 37 * 144) / 76), tolerance = 1e-10)
  # an SE larger than the one of the raw scores: the covariate explains nothing
  w <- .ap_f(.ap_row(0, cov_outcome_r = NA_real_, mean_pre_sd_exp = 9.8, mean_pre_sd_nexp = 9.8))
  expect_equal(w$md_se, .ap_f(.ap_row(0, mean_pre_sd_exp = 9.8, mean_pre_sd_nexp = 9.8))$md_se)
})

test_that("a missing cell gives no effect", {
  for (k in c("ancova_mean_pre_exp", "ancova_mean_exp", "ancova_mean_pre_se_exp", "ancova_mean_se_nexp", "cov_outcome_r")) {
    d <- .ap_row(); d[[k]] <- NA_real_
    x <- .ap_f(d)
    expect_true(all(is.na(x[.ap_cols])), info = k)
  }
  # one unadjusted SD alone is not read
  expect_true(is.na(.ap_f(.ap_row(cov_outcome_r = NA_real_, mean_pre_sd_exp = 10))$d))
  for (R in c(1, -1, 1.2)) expect_true(is.na(.ap_f(.ap_row(cov_outcome_r = R))$md), info = R)
  # without a group size, the mean difference only
  y <- .ap_f(.ap_row(n_exp = NA_real_))
  expect_true(is.na(y$d)); expect_equal(c(y$md, y$md_se), c(-5.5, .ap_ref()$md_se), tolerance = 1e-8)
  expect_error(es_from_ancova_means_se_pre_post("a", 1, 1, 1, 1, 1, 1, 1, 20, 20, .5), "'ancova_mean_pre_exp' argument must be numeric")
  expect_identical(nrow(.ap_f(lapply(.ap_row()[-1], function(v) v[0]))), 0L)
})

test_that("the difference and its standard error are those of a mixed model with the covariate", {
  skip_if_not_installed("nlme")
  set.seed(21); n <- c(160, 150); N <- sum(n); g <- rep(1:0, n); rx <- .6; r <- .75
  x <- rnorm(N) + .2 * g; a <- rnorm(N) * sqrt(r - rx^2)
  y0 <- 50 + 10 * (rx * x + a + rnorm(N) * sqrt(1 - r)); y1 <- 47 - 5 * g + 11 * (rx * x + a + rnorm(N) * sqrt(1 - r))
  L <- data.frame(id = factor(rep(seq_len(N), 2)), g = rep(g, 2), x = rep(x, 2), time = rep(0:1, each = N), y = c(y0, y1))
  m <- nlme::gls(y ~ g * time + x, L, correlation = nlme::corSymm(form = ~ 1 | id), weights = nlme::varIdent(form = ~ 1 | time))
  X <- rbind(c(1, 1, 0, mean(x), 0), c(1, 1, 1, mean(x), 1), c(1, 0, 0, mean(x), 0), c(1, 0, 1, mean(x), 0))
  est <- drop(X %*% coef(m)); se <- sqrt(diag(X %*% vcov(m) %*% t(X)))
  rr <- vapply(1:0, function(k) cor(y0[g == k], y1[g == k]), 1)
  for (raw in c(FALSE, TRUE)) {
    e <- es_from_ancova_means_se_pre_post(est[1], est[2], se[1], se[2], est[3], est[4], se[3], se[4], n[1], n[2],
      cov_outcome_r = if (raw) NA_real_ else rx, r_pre_post_exp = rr[1], r_pre_post_nexp = rr[2],
      mean_pre_sd_exp = if (raw) sd(y0[g == 1]) else NA_real_, mean_pre_sd_nexp = if (raw) sd(y0[g == 0]) else NA_real_)
    expect_equal(e$md, coef(m)[["g:time"]], tolerance = 1e-8)
    expect_equal(e$md_se, sqrt(vcov(m)["g:time", "g:time"]), tolerance = .08, info = raw)
    expect_equal(e$d, e$md / 10, tolerance = .1, info = raw)
  }
})

test_that("convert_df() keeps the end first, gives the change on request and with 'paired'", {
  r <- list(.ap_row(), .ap_row(ci = 95), .ap_row(ci = 90))
  cols <- unique(unlist(lapply(r, names)))
  d <- do.call(rbind, lapply(1:3, function(k) { b <- r[[k]]; b[setdiff(cols, names(b))] <- NA; b$study_id <- paste0("s", k); b[cols] }))
  rt <- c("ancova_means_se", "ancova_means_ci", "ancova_means_ci")
  for (m in c("d", "g", "md", "logor", "r", "z")) {
    s <- .ap_run(d, m)
    expect_identical(as.character(s$info_used_adjusted), rt, info = m)
    expect_true(all(is.na(.ap_num(s$es_crude))), info = m)
    h <- .ap_run(d, m, es_selected = "hierarchy", hierarchy = "ancova_means_se_pre_post > ancova_means_ci_pre_post")
    expect_identical(as.character(h$info_used_adjusted), paste0(rt, "_pre_post"), info = m)
    ref <- .ap_ref()
    expect_equal(.ap_num(h$es_adjusted), rep(ref[[m]], 3), tolerance = 1e-5, info = m)
    expect_equal(.ap_num(h$se_adjusted), rep(ref[[paste0(m, "_se")]], 3), tolerance = 1e-5, info = m)
  }
  expect_identical(as.character(.ap_run(d, "g", selection_auto = "paired")$info_used_adjusted), paste0(rt, "_pre_post"))
  # a correct row has no alert on either reading, and the end and the change are not compared
  bad <- "INVALID|DISCORDANT|UNUSUAL|IMPOSSIBLE|WARNING"
  for (m in c("g", "md")) {
    expect_false(grepl(bad, .ap_run(.ap_row(), m)$flags_adjusted), info = m)
    expect_false(grepl(bad, .ap_run(.ap_row(), m, selection_auto = "paired")$flags_adjusted), info = m)
  }
  # the raw baseline SD may come from the SE of the raw mean
  k <- .ap_row(cov_outcome_r = NA_real_, mean_pre_se_exp = 10 / sqrt(40), mean_pre_sd_nexp = 10)
  expect_equal(.ap_num(.ap_run(k, "g")$es_adjusted), .ap_ref()$g, tolerance = 1e-5)
  # an adjusted baseline changes nothing for a row that has another adjusted statistic
  b <- .ap_row(ancova_md = -4, ancova_md_sd = 9)
  b0 <- b[!grepl("ancova_mean_pre", names(b))]
  expect_equal(.ap_num(.ap_run(b, "g")$es_adjusted), .ap_num(.ap_run(b0, "g")$es_adjusted))
})

test_that("the flags and the guidance name the missing cell, and the checks read the new columns", {
  s <- .ap_run(.ap_row(cov_outcome_r = NA_real_), "g")
  expect_true(is.na(.ap_num(s$es_adjusted)))
  expect_match(paste(s$flags_adjusted, s$flags_crude), "cov_outcome_r")
  expect_match(paste(s$flags_adjusted, s$flags_crude), "mean_pre_sd_exp")
  expect_match(s$es_guidance_adjusted, "ANCOVA adjusted means + SEs at baseline and at the end [complete input]: only add 'cov_outcome_r'", fixed = TRUE)
  # with the unadjusted SDs the correlation is not needed, and only the mean is asked
  s <- .ap_run(.ap_row(cov_outcome_r = NA_real_, mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10, ancova_mean_pre_nexp = NA_real_), "g")
  expect_match(s$es_guidance_adjusted, "at baseline and at the end: add 'ancova_mean_pre_nexp'", fixed = TRUE)
  s <- .ap_run(.ap_row(ancova_mean_pre_se_exp = -1), "g")
  expect_match(s$flags_adjusted, "[INVALID] Negative input: 'ancova_mean_pre_se_exp' set to missing", fixed = TRUE)
  s <- .ap_run(.ap_row(ci = 95, ancova_mean_pre_ci_lo_exp = 60), "g")
  expect_match(s$flags_adjusted, "[INVALID] Inverted CI for 'ancova_mean_pre_exp'", fixed = TRUE)
  # an SD entered as the SE of an adjusted baseline mean, seen beside the unadjusted SDs
  s <- .ap_run(.ap_row(mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10, ancova_mean_pre_se_exp = 8.7, ancova_mean_pre_se_nexp = 8.7), "g")
  expect_match(s$flags_adjusted, "check whether an SD was entered as a standard error", fixed = TRUE)
  s <- .ap_run(.ap_row(mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10), "g")
  expect_false(grepl("entered as a standard error", s$flags_adjusted))
  # the default pre-post correlation is said beside the adjusted estimate
  s <- .ap_run(.ap_row(r_pre_post_exp = NA_real_, r_pre_post_nexp = NA_real_), "g", selection_auto = "paired")
  expect_match(s$flags_adjusted, "Default r_pre_post = 0.8 used for 'ancova_mean_pre_exp'", fixed = TRUE)
  expect_false(grepl("r_pre_post", s$flags_crude))
})

test_that("the sheets, see_input_data() and pool_arms() know the adjusted baseline means", {
  cols <- c(outer(c("ancova_mean_pre_", "ancova_mean_pre_se_", "ancova_mean_pre_ci_lo_", "ancova_mean_pre_ci_up_"), c("exp", "nexp"), paste0))
  for (m in c("d", "g", "all")) expect_true(all(cols %in% names(.ap_q(data_extraction_sheet(measure = m, verbose = FALSE)))), info = m)
  for (m in c("gw", "rr", "logvr")) expect_false(any(cols %in% names(.ap_q(data_extraction_sheet(measure = m, verbose = FALSE)))), info = m)
  tab <- .ap_q(see_input_data(measure = "all", verbose = FALSE))
  row <- tab[tab$hierarch_name %in% c("ancova_means_se_pre_post", "ancova_means_ci_pre_post"), ]
  expect_identical(as.character(row$corresponding_R_function), paste0("es_from_", row$hierarch_name, "()"))
  expect_identical(nrow(row), 2L)
  # two exposed arms pooled: each mean and SE as its own end, one SE per arm
  d <- rbind(.ap_row(), .ap_row(ancova_mean_pre_exp = 50.2, ancova_mean_exp = 41.1)); d$side <- "exp"
  p <- .ap_q(pool_arms(d, "study_id", "side", verbose = FALSE))
  expect_identical(nrow(p), 1L)
  expect_equal(p$ancova_mean_pre_exp, 49.2); expect_equal(p$ancova_mean_exp, 40.1)
  # the same rule for both times: the pooled baseline SE is what the end gives with the baseline's numbers
  e <- d; e$ancova_mean_exp <- d$ancova_mean_pre_exp; e$ancova_mean_se_exp <- d$ancova_mean_pre_se_exp
  expect_equal(p$ancova_mean_pre_se_exp, .ap_q(pool_arms(e, "study_id", "side", verbose = FALSE))$ancova_mean_se_exp)
  i <- rbind(.ap_row(ci = 95), .ap_row(ci = 95)); i$side <- "exp"
  p <- .ap_q(pool_arms(i, "study_id", "side", verbose = FALSE))
  e <- i; for (k in c("_", "_ci_lo_", "_ci_up_")) e[[paste0("ancova_mean", k, "exp")]] <- i[[paste0("ancova_mean_pre", k, "exp")]]
  pe <- .ap_q(pool_arms(e, "study_id", "side", verbose = FALSE))
  expect_equal(c(p$ancova_mean_pre_ci_lo_exp, p$ancova_mean_pre_ci_up_exp), c(pe$ancova_mean_ci_lo_exp, pe$ancova_mean_ci_up_exp))
  # the split keeps the two times of the shared group on one rule too
  s <- .ap_q(pool_arms(d, "study_id", "side", method = "split", verbose = FALSE))
  r <- s$ancova_mean_se_nexp / d$ancova_mean_se_nexp
  expect_equal(s$ancova_mean_pre_se_nexp / d$ancova_mean_pre_se_nexp, r)
})

test_that("a column named 'x' is not read in place of the data", {
  d <- .ap_row(cov_outcome_r = NA_real_, mean_pre_sd_exp = 10, mean_pre_sd_nexp = 10)
  d <- cbind(d, slope_md = -1, slope_md_se = .3, slope_duration = 3)
  h <- function(d) .ap_run(d, "g", es_selected = "hierarchy", split_adjusted = TRUE,
                           hierarchy = "ancova_means_se_pre_post > slope_md_se")[c("es_crude", "es_adjusted", "se_crude", "se_adjusted")]
  ref <- h(d)
  expect_false(anyNA(.ap_num(unlist(ref))))
  expect_identical(h(cbind(d, x = 3)), ref)
})
