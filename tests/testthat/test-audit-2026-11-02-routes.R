# Review of 2026-11-02 (AUDIT-2026-11-02-findings.md, repo root): the route fixes.
# Every block fails on the tree before them (git 5f36c9a) and passes after.

test_that("es_from_paired_t() recycles the pre-post correlations (vector r, scalar t)", {
  r <- c(0.2, 0.5, 0.9)
  v <- es_from_paired_t(paired_t_exp = 2, paired_t_nexp = 1, n_exp = 10, n_nexp = 10,
                        r_pre_post_exp = r, r_pre_post_nexp = r)
  s <- do.call(rbind, lapply(r, function(ri)
    es_from_paired_t(paired_t_exp = 2, paired_t_nexp = 1, n_exp = 10, n_nexp = 10,
                     r_pre_post_exp = ri, r_pre_post_nexp = ri)))
  expect_equal(v$g, s$g, tolerance = 1e-12)
  expect_equal(v$g_ci_lo, s$g_ci_lo, tolerance = 1e-12)
  expect_equal(v$d, s$d, tolerance = 1e-12)
  # independent value, row 3: d_rm = t sqrt(2 (1 - r) / n) per arm, g = J(n - 1) d
  J9 <- exp(lgamma(9 / 2) - log(sqrt(9 / 2)) - lgamma(8 / 2))
  expect_equal(v$g[3], J9 * (2 - 1) * sqrt(2 * (1 - 0.9) / 10), tolerance = 1e-10)
  # the siblings delegate to es_from_paired_t()
  vf <- es_from_paired_f(paired_f_exp = 4, paired_f_nexp = 1, n_exp = 10, n_nexp = 10,
                         r_pre_post_exp = r, r_pre_post_nexp = r)
  expect_equal(vf$g, s$g, tolerance = 1e-12)
  p <- 2 * pt(2, 9, lower.tail = FALSE); p1 <- 2 * pt(1, 9, lower.tail = FALSE)
  vp <- es_from_paired_t_pval(paired_t_pval_exp = p, paired_t_pval_nexp = p1,
                              n_exp = 10, n_nexp = 10,
                              r_pre_post_exp = r, r_pre_post_nexp = r)
  expect_equal(vp$g, s$g, tolerance = 1e-10)
  # a correlation of length 2 beside 3 rows is an error, as on the single-group route
  expect_error(es_from_paired_t(paired_t_exp = c(2, 2, 2), paired_t_nexp = 1,
                                n_exp = 10, n_nexp = 10, r_pre_post_exp = c(0.2, 0.5)),
               "r_pre_post_exp")
})

test_that("the ANCOVA means routes recycle a scalar adjusted mean", {
  nexp <- c(7, 6, 8.5)
  args <- list(n_exp = 30, n_nexp = 30, ancova_mean_exp = 10, ancova_mean_nexp = nexp,
               cov_outcome_r = 0.5, n_cov_ancova = 1)
  v <- do.call(es_from_ancova_means_sd, c(args, list(ancova_mean_sd_exp = 4, ancova_mean_sd_nexp = 4)))
  expect_equal(v$md, 10 - nexp)
  expect_equal(v$md_ci_lo, (10 - nexp) - qt(.975, 57) * sqrt(16 / 30 + 16 / 30), tolerance = 1e-12)
  vse <- do.call(es_from_ancova_means_se, c(args, list(ancova_mean_se_exp = 0.7, ancova_mean_se_nexp = 0.7)))
  expect_equal(vse$md, 10 - nexp)
  vci <- do.call(es_from_ancova_means_ci,
                 c(args[c("n_exp", "n_nexp", "cov_outcome_r", "n_cov_ancova")],
                   list(ancova_mean_exp = 10, ancova_mean_ci_lo_exp = 8.5, ancova_mean_ci_up_exp = 11.5,
                        ancova_mean_nexp = nexp, ancova_mean_ci_lo_nexp = nexp - 1.5,
                        ancova_mean_ci_up_nexp = nexp + 1.5)))
  expect_equal(vci$md, 10 - nexp)
})

test_that("the correlation routes recycle a scalar r beside vector arm sizes", {
  ne <- c(5, 20, 100); nn <- c(40, 20, 100)
  for (fn in list(
    function(i) es_from_pearson_r(0.3, n_exp = ne[i], n_nexp = nn[i]),
    function(i) es_from_fisher_z(atanh(0.3), n_exp = ne[i], n_nexp = nn[i]),
    function(i) es_from_spearman_rho(0.3, n_exp = ne[i], n_nexp = nn[i]))) {
    v <- fn(1:3)
    s <- do.call(rbind, lapply(1:3, fn))
    expect_equal(v$r_se, s$r_se, tolerance = 1e-12)
    expect_equal(v$d_se, s$d_se, tolerance = 1e-12)
  }
  # independent value: the Pearson r SE at n = 200 is (1 - r^2) / sqrt(n - 1)
  expect_equal(es_from_pearson_r(0.3, n_exp = ne, n_nexp = nn)$r_se[3],
               (1 - 0.09) / sqrt(199), tolerance = 1e-12)
})

test_that("Mathur's SE omits the s_x term for a contrast in SDs of X", {
  r <- c(0, 0.3, 0.6, 0.9); N <- 120
  sd_unit <- es_from_pearson_r(r, sd_iv = 2.5, n_sample = N, unit_increase_iv = 1,
                               unit_type = "sd", cor_to_smd = "mathur")
  # d = r / sqrt(1 - r^2) does not contain s_x: var(d) = var(z) / (1 - r^2)
  expect_equal(sd_unit$d, r / sqrt(1 - r^2), tolerance = 1e-12)
  expect_equal(sd_unit$d_se, 1 / sqrt(1 - r^2) / sqrt(N - 3), tolerance = 1e-12)
  # a raw contrast keeps the published formula, s_x term included
  raw <- es_from_pearson_r(r, sd_iv = 2.5, n_sample = N, unit_increase_iv = 1,
                           unit_type = "raw_scale", cor_to_smd = "mathur")
  expect_equal(raw$d_se, (1 / 2.5) / sqrt(1 - r^2) * sqrt(1 / (N - 3) + r^2 / (2 * (N - 1))),
               tolerance = 1e-12)
})

test_that("a Spearman rho under Mathur carries the Spearman z variance", {
  rs <- c(0, 0.3, 0.7); N <- 45
  o <- es_from_spearman_rho(rs, n_sample = N, sd_iv = 1, unit_increase_iv = 1,
                            unit_type = "raw_scale", cor_to_smd = "mathur")
  rp <- 2 * sin(pi / 6 * rs)
  # Bonett & Wright z variance of r_s, delta-mapped to the z of the converted r
  var_zs <- ((pi / 3) * cos(pi / 6 * rs))^2 * (1 + rs^2 / 2) * (1 - rs^2)^2 / (N - 1) /
    (1 - rp^2)^2 * (N - 1) / (N - 3)
  expect_equal(o$d_se, 1 / sqrt(1 - rp^2) * sqrt(var_zs + rp^2 / (2 * (N - 1))), tolerance = 1e-10)
  expect_true(all(o$d_se > es_from_pearson_r(rp, n_sample = N, sd_iv = 1, unit_increase_iv = 1,
                                             unit_type = "raw_scale", cor_to_smd = "mathur")$d_se))
})

test_that("es_from_icc() refuses an ICC below its k-dependent lower bound", {
  for (sc in c("bonett", "raw")) {
    o <- es_from_icc(icc = c(-0.8, 0.8, -0.3), n_sample = 50, n_measurements = 3,
                     icc_type = "consistency", icc_to_es = sc)
    expect_true(is.na(o$icc[1]) && is.na(o$icc_se[1]))
    expect_false(is.na(o$icc[2]))
    expect_false(is.na(o$icc[3]))           # -0.3 lies above -1/(k - 1) = -0.5
  }
  # absolute agreement: floor -1/(k - 1 - k/n) = -0.5155 at k = 3, n = 50 (V41's bound)
  ag <- es_from_icc(icc = c(-0.51, -0.52), n_sample = 50, n_measurements = 3,
                    icc_type = "agreement", icc_to_es = "raw")
  expect_false(is.na(ag$icc[1]))
  expect_true(is.na(ag$icc[2]))
  # an average-measures value is stepped down first and stays above the bound
  av <- es_from_icc(icc = -2, n_sample = 50, n_measurements = 3,
                    icc_type = "consistency_average", icc_to_es = "raw")
  expect_equal(av$icc, -2 / (3 - 2 * -2), tolerance = 1e-12)
})

test_that("es_from_prop_single_group() refuses a sample size of zero or below", {
  for (sc in c("raw", "logit", "freeman_tukey")) {
    o <- suppressWarnings(es_from_prop_single_group(prop = c(0, 0.2, 0.3), n_sample = c(0, -5, 40),
                                                    prop_to_es = sc))
    expect_true(all(is.na(o$prop[1:2])))
    expect_true(all(is.na(o$prop_se[1:2])))
    expect_false(is.na(o$prop[3]))
  }
  expect_no_warning(es_from_prop_single_group(prop = 0.2, n_sample = -5))
})

test_that("a user value typed as another measure is not pooled under the requested one", {
  d <- data.frame(study_id = c("p", "a", "blank", "r"), n_sample = 100,
                  user_es_original_measure_crude = c("prop", "alpha", NA, "r"),
                  user_es_crude = c(0.88, 0.85, 0.30, 0.30),
                  user_ci_lo_crude = c(0.80, 0.80, 0.11, 0.11),
                  user_ci_up_crude = c(0.93, 0.89, 0.47, 0.47))
  for (m in c("r", "z", "d", "md")) {
    s <- suppressWarnings(summary(suppressMessages(convert_df(d, measure = m, verbose = FALSE))))
    s <- as.data.frame(s)
    expect_true(all(is.na(s$es_crude[1:2])), info = m)
    expect_false(is.na(s$es_crude[3]), info = m)   # a blank type keeps its passthrough
  }
  # the same measure still passes through (alpha under measure = "alpha", raw scale)
  da <- data.frame(study_id = "a", n_sample = 100, user_es_original_measure_crude = "alpha",
                   user_es_crude = 0.85, user_ci_lo_crude = 0.80, user_ci_up_crude = 0.89)
  sa <- as.data.frame(suppressWarnings(summary(suppressMessages(
    convert_df(da, measure = "alpha", alpha_to_es = "raw", verbose = FALSE)))))
  expect_equal(sa$es_crude, 0.85)
  # alpha under measure = "omega" is a different coefficient
  so <- as.data.frame(suppressWarnings(summary(suppressMessages(
    convert_df(da, measure = "omega", omega_to_es = "raw", verbose = FALSE)))))
  expect_true(is.na(so$es_crude))
  # direct call: refused with a warning naming the type
  w <- character(0)
  o <- withCallingHandlers(
    es_from_user_crude(user_es_original_measure_crude = "prop",
                       user_es_target_measure_crude = "r",
                       user_es_crude = 0.88, user_se_crude = 0.03),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("typed as 'prop'", w, fixed = TRUE)))
  expect_true(is.na(o$r))
})
