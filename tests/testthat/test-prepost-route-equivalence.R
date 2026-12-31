# The routes of a pre/post design of two groups, from one set of means and SDs (question 8 of the
# music-therapy audit of 2026-12-03, answered yes by the maintainer: "un jeu avant-apres construit a la
# main d'ou partent toutes les routes equivalentes, teste aux reglages du moteur (bonett, SD poole, par
# convert_df()), a r = 0,5 et 0,8, avec le Mann-Whitney compare au t sur les memes changements"; the
# specification and the expected values are those of audit/2026-12-03-musique-changements/RAPPORT.md,
# section 8, probes 13 to 15). A guard pin: nothing in the package changes with it.
#
# The design: 30 and 34 participants, means 50 to 44 and 51 to 49, SDs 10 and 12 (the same before and
# after in each group), one pre-post correlation r in both groups. Each route is given exactly what these
# values imply. Two differences are wanted and written as such: the pre/post means under bonett keep the
# variance of the change of each group, so their SE equals the SE of the routes of the changes only when
# the two groups have the same SD; and the paired t of each group meets the pre/post means only under
# pool_sd = FALSE (a difference of two within-group effects, never exactly the t of the changes).
skip_on_cran()

q <- function(e) suppressWarnings(suppressMessages(e))
J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))

# the values of the design at correlation r, with SDs s_e and s_n
design <- function(r, s_e = 10, s_n = 12, ne = 30, nn = 34) {
  N <- ne + nn; m <- 1 / ne + 1 / nn
  pre_e <- 50; post_e <- 44; pre_n <- 51; post_n <- 49
  sdc_e <- sqrt(2 * s_e^2 * (1 - r)); sdc_n <- sqrt(2 * s_n^2 * (1 - r))
  D_e <- post_e - pre_e; D_n <- post_n - pre_n; md <- D_e - D_n
  Sc <- sqrt(((ne - 1) * sdc_e^2 + (nn - 1) * sdc_n^2) / (N - 2))   # the pooled SD of the change
  S0 <- sqrt(((ne - 1) * s_e^2 + (nn - 1) * s_n^2) / (N - 2))       # the pooled SD of the scores
  se_md <- Sc * sqrt(m); t <- md / se_md; p <- 2 * pt(abs(t), N - 2, lower.tail = FALSE)
  qt_ <- qt(.975, N - 2)
  se_e <- sdc_e / sqrt(ne); se_n <- sdc_n / sqrt(nn)
  ci_e <- D_e + c(-1, 1) * qt(.975, ne - 1) * se_e; ci_n <- D_n + c(-1, 1) * qt(.975, nn - 1) * se_n
  p_e <- 2 * pt(abs(D_e / se_e), ne - 1, lower.tail = FALSE)
  p_n <- 2 * pt(abs(D_n / se_n), nn - 1, lower.tail = FALSE)
  mc <- list(mean_change_exp = D_e, mean_change_nexp = D_n)
  list(
    base = list(n_exp = ne, n_nexp = nn, r_pre_post_exp = r, r_pre_post_nexp = r),
    J = J(N - 2), D_e = D_e, D_n = D_n, se_e = se_e, se_n = se_n,
    rows = list(
      means_sd_pre_post = list(mean_pre_exp = pre_e, mean_exp = post_e, mean_pre_sd_exp = s_e, mean_sd_exp = s_e,
                               mean_pre_nexp = pre_n, mean_nexp = post_n, mean_pre_sd_nexp = s_n, mean_sd_nexp = s_n),
      means_se_pre_post = list(mean_pre_exp = pre_e, mean_exp = post_e, mean_pre_se_exp = s_e / sqrt(ne),
                               mean_se_exp = s_e / sqrt(ne), mean_pre_nexp = pre_n, mean_nexp = post_n,
                               mean_pre_se_nexp = s_n / sqrt(nn), mean_se_nexp = s_n / sqrt(nn)),
      means_ci_pre_post = list(
        mean_pre_exp = pre_e, mean_exp = post_e, mean_pre_nexp = pre_n, mean_nexp = post_n,
        mean_pre_ci_lo_exp = pre_e - qt(.975, ne - 1) * s_e / sqrt(ne), mean_pre_ci_up_exp = pre_e + qt(.975, ne - 1) * s_e / sqrt(ne),
        mean_ci_lo_exp = post_e - qt(.975, ne - 1) * s_e / sqrt(ne), mean_ci_up_exp = post_e + qt(.975, ne - 1) * s_e / sqrt(ne),
        mean_pre_ci_lo_nexp = pre_n - qt(.975, nn - 1) * s_n / sqrt(nn), mean_pre_ci_up_nexp = pre_n + qt(.975, nn - 1) * s_n / sqrt(nn),
        mean_ci_lo_nexp = post_n - qt(.975, nn - 1) * s_n / sqrt(nn), mean_ci_up_nexp = post_n + qt(.975, nn - 1) * s_n / sqrt(nn)),
      mean_change_sd = c(mc, list(mean_change_sd_exp = sdc_e, mean_change_sd_nexp = sdc_n)),
      mean_change_se = c(mc, list(mean_change_se_exp = se_e, mean_change_se_nexp = se_n)),
      mean_change_ci = c(mc, list(mean_change_ci_lo_exp = ci_e[1], mean_change_ci_up_exp = ci_e[2],
                                  mean_change_ci_lo_nexp = ci_n[1], mean_change_ci_up_nexp = ci_n[2])),
      mean_change_pval = c(mc, list(mean_change_pval_exp = p_e, mean_change_pval_nexp = p_n)),
      student_t_change = c(mc, list(student_t_change = t)),
      student_t_change_pval = c(mc, list(student_t_change_pval = p)),
      anova_f_change = c(mc, list(anova_f_change = t^2)),
      anova_f_change_pval = c(mc, list(anova_f_change_pval = p)),
      etasq_change = c(mc, list(etasq_change = t^2 / (t^2 + ne + nn - 2))),
      md_change_se = list(md_change = md, md_change_se = se_md),
      md_change_ci = list(md_change = md, md_change_ci_lo = md - qt_ * se_md, md_change_ci_up = md + qt_ * se_md),
      md_change_pval = list(md_change = md, md_change_pval = p),
      cohen_d_change = list(cohen_d_change = md / Sc, cohen_d_change_type = "change_score"),
      cohen_d_change_raw = list(cohen_d_change = md / S0, cohen_d_change_type = "raw_score"),
      hedges_g_change = list(hedges_g_change = J(N - 2) * md / Sc, cohen_d_change_type = "change_score")))
}
fn_of <- c(means_sd_pre_post = "es_from_means_sd_pre_post", means_se_pre_post = "es_from_means_se_pre_post",
           means_ci_pre_post = "es_from_means_ci_pre_post", mean_change_sd = "es_from_mean_change_sd",
           mean_change_se = "es_from_mean_change_se", mean_change_ci = "es_from_mean_change_ci",
           mean_change_pval = "es_from_mean_change_pval", student_t_change = "es_from_student_t_change",
           student_t_change_pval = "es_from_student_t_change_pval", anova_f_change = "es_from_anova_f_change",
           anova_f_change_pval = "es_from_anova_f_change_pval", etasq_change = "es_from_etasq_change",
           md_change_se = "es_from_md_change_se",
           md_change_ci = "es_from_md_change_ci", md_change_pval = "es_from_md_change_pval",
           cohen_d_change = "es_from_cohen_d_change", cohen_d_change_raw = "es_from_cohen_d_change",
           hedges_g_change = "es_from_hedges_g_change")
direct <- function(ds, route, std, pool_sd = TRUE) {
  f <- get(fn_of[[route]], envir = asNamespace("metaConvert"))
  a <- c(ds$base, ds$rows[[route]], list(pre_post_to_smd = std))
  if ("pool_sd" %in% names(formals(f))) a$pool_sd <- pool_sd
  q(do.call(f, a[intersect(names(a), names(formals(f)))]))
}

test_that("seventeen routes of the design give one g and one SE under cooper and morris_dz (pool_sd = TRUE)", {
  for (r in c(0.5, 0.8)) for (std in c("cooper", "morris_dz")) {
    ds <- design(r)
    ref <- direct(ds, "student_t_change", std)
    expect_true(is.finite(ref$g) && is.finite(ref$g_se))
    for (rt in names(fn_of)) {
      x <- direct(ds, rt, std)
      lab <- paste(rt, std, r)
      expect_equal(x$g, ref$g, tolerance = 1e-10, info = lab)
      expect_equal(x$g_se, ref$g_se, tolerance = 1e-10, info = lab)
    }
    # the mean difference of the changes, where a route gives one
    for (rt in setdiff(names(fn_of), c("cohen_d_change", "cohen_d_change_raw", "hedges_g_change"))) {
      x <- direct(ds, rt, std)
      expect_equal(x$md, ds$D_e - ds$D_n, tolerance = 1e-10, info = paste(rt, "md"))
    }
  }
  # under cooper g is the change-score g brought to the SD of the scores (the same at r = 0.5)
  expect_equal(direct(design(0.5), "student_t_change", "cooper")$g,
               direct(design(0.5), "student_t_change", "morris_dz")$g, tolerance = 1e-12)
})

test_that("through convert_df() at the engine's settings (bonett, pool_sd = TRUE), one g; bonett's SE as the changes' only at equal SDs", {
  # one row per route, each with its own columns, one call: the hierarchy lists every route, and
  # each row gives the measure through its own route only
  conv <- function(ds) {
    rts <- names(fn_of)
    cols <- unique(unlist(lapply(ds$rows, names)))
    d <- do.call(rbind, lapply(rts, function(rt) {
      v <- c(ds$base, ds$rows[[rt]])
      as.data.frame(lapply(setNames(c(names(ds$base), cols), c(names(ds$base), cols)), function(k)
        if (is.null(v[[k]])) NA else v[[k]]), stringsAsFactors = FALSE)
    }))
    s <- q(summary(convert_df(d, measure = "g", verbose = FALSE, pre_post_to_smd = "bonett", pool_sd = TRUE,
                              es_selected = "hierarchy",
                              hierarchy = paste(setdiff(rts, "cohen_d_change_raw"), collapse = " > "))))
    data.frame(route = rts, g = s$es_crude, se = s$se_crude, info = s$info_used_crude, stringsAsFactors = FALSE)
  }
  pp <- c("means_sd_pre_post", "means_se_pre_post", "means_ci_pre_post")
  # the values of probes 13 and 14 (SDs 10 and 12)
  want_se <- c(`0.5` = 0.2494344, `0.8` = 0.1596246); want_se_pp <- c(`0.5` = 0.2466398, `0.8` = 0.1578781)
  for (r in c(0.5, 0.8)) {
    v <- conv(design(r))
    lab <- paste(v$route, r)
    expect_identical(v$info, sub("_raw$", "", v$route), info = paste(lab, collapse = " "))
    expect_equal(v$g, rep(-0.3556785, nrow(v)), tolerance = 5e-8, info = paste(r))
    expect_equal(v$se, ifelse(v$route %in% pp, want_se_pp[[as.character(r)]], want_se[[as.character(r)]]),
                 tolerance = 5e-7, info = paste(r))
    # the same SD in both groups (probe 15): every route at one g and one SE, bonett included
    v <- conv(design(r, s_e = 10, s_n = 10))
    expect_equal(v$g, rep(-0.3951384, nrow(v)), tolerance = 5e-8, info = paste(r, "equal SDs"))
    expect_equal(v$se, rep(c(`0.5` = 0.2498979, `0.8` = 0.1603479)[[as.character(r)]], nrow(v)),
                 tolerance = 5e-7, info = paste(r, "equal SDs"))
    expect_equal(max(v$g) - min(v$g), 0, tolerance = 1e-10)
    expect_equal(max(v$se) - min(v$se), 0, tolerance = 1e-10)
  }
})

test_that("the paired t of each group meets the pre/post means under pool_sd = FALSE, the t of the changes does not move", {
  for (r in c(0.5, 0.8)) {
    ds <- design(r)
    pt_ <- q(es_from_paired_t(paired_t_exp = ds$D_e / ds$se_e, paired_t_nexp = ds$D_n / ds$se_n,
                              n_exp = 30, n_nexp = 34, r_pre_post_exp = r, r_pre_post_nexp = r,
                              pre_post_to_smd = "cooper"))
    pp <- direct(ds, "means_sd_pre_post", "cooper", pool_sd = FALSE)
    mc <- direct(ds, "mean_change_sd", "cooper", pool_sd = FALSE)
    expect_equal(pt_$g, pp$g, tolerance = 1e-10)
    expect_equal(mc$g, pp$g, tolerance = 1e-10)
    expect_equal(pp$g, -0.4214800, tolerance = 5e-8)
    # the statistics of the two groups together give the pooled g whatever pool_sd says (option a)
    expect_equal(direct(ds, "student_t_change", "cooper", pool_sd = FALSE)$g, -0.3556785, tolerance = 5e-8)
  }
})

test_that("a Mann-Whitney test of the changes meets the t of the same changes at 1000 per group", {
  set.seed(20261203)
  n <- 1000
  for (rho in c(0.5, 0.8)) for (delta in c(0.3, 0.6)) {
    draw <- function(dlt) { pre <- rnorm(n); post <- dlt + rho * pre + rnorm(n, 0, sqrt(1 - rho^2)); post - pre }
    ce <- draw(delta); cn <- draw(0)
    U <- sum(rank(c(ce, cn))[seq_len(n)]) - n * (n + 1) / 2
    z <- (U - n * n / 2) / sqrt(n * n * (2 * n + 1) / 12)       # the normal approximation, no correction
    tt <- unname(stats::t.test(ce, cn, var.equal = TRUE)$statistic)
    a <- q(es_from_mann_whitney_z_change(mann_whitney_z_change = abs(z), n_exp = n, n_nexp = n,
                                         pre_post_to_smd = "morris_dz"))
    b <- q(es_from_student_t_change(student_t_change = abs(tt), n_exp = n, n_nexp = n, pre_post_to_smd = "morris_dz"))
    lab <- paste(rho, delta)
    expect_lte(abs(a$g - b$g), 0.05, label = lab)
    expect_gte(a$g_se / b$g_se, 0.98); expect_lte(a$g_se / b$g_se, 1.02)
    # through convert_df() at the engine's settings
    d <- data.frame(n_exp = n, n_nexp = n, r_pre_post_exp = rho, r_pre_post_nexp = rho,
                    mann_whitney_z_change = abs(z), student_t_change = abs(tt))
    s_mw <- q(summary(convert_df(d, measure = "g", verbose = FALSE, pre_post_to_smd = "bonett", pool_sd = TRUE,
                                 es_selected = "hierarchy", hierarchy = "mann_whitney_z_change")))
    s_t <- q(summary(convert_df(d, measure = "g", verbose = FALSE, pre_post_to_smd = "bonett", pool_sd = TRUE,
                                es_selected = "hierarchy", hierarchy = "student_t_change")))
    expect_identical(s_mw$info_used_crude, "mann_whitney_z_change")
    expect_lte(abs(s_mw$es_crude - s_t$es_crude), 0.05, label = paste(lab, "convert_df"))
    expect_gte(s_mw$se_crude / s_t$se_crude, 0.98); expect_lte(s_mw$se_crude / s_t$se_crude, 1.02)
  }
})
