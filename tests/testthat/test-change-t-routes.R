## The t and F that compare the changes of two groups, direct calls (2026-11-28).
## es_from_student_t_change(), es_from_anova_f_change() and their two p-value routes read a
## Student's t of the changes of two independent groups, the F of the group by time interaction of
## a mixed ANOVA with two groups and two time points (its square, Huck & McLean 1975), or a
## two-sided p-value. The expected values come from raw data simulated here (t.test() on the change
## scores, aov() on the long data) and from formulas written in this file, not from the package.
## Every block errors on the tree before the batch (the four functions do not exist there).
## It runs under CRAN: it is in the short list of tests/testthat.R (preparation of 2.0.3).

# ---- raw data: two groups, two time points, different SDs and pre-post correlations ----------
.ct_data <- local({
  set.seed(20261128)
  ne <- 30; nn <- 34
  pre_e <- rnorm(ne, 50, 10); post_e <- 0.7 * pre_e + rnorm(ne, 8, 6)
  pre_n <- rnorm(nn, 50, 9);  post_n <- 0.8 * pre_n + rnorm(nn, 13, 8)
  ce <- post_e - pre_e; cn <- post_n - pre_n
  tt <- stats::t.test(ce, cn, var.equal = TRUE)
  long <- data.frame(
    id = factor(c(seq_len(ne), ne + seq_len(nn), seq_len(ne), ne + seq_len(nn))),
    grp = factor(rep(c(rep("e", ne), rep("n", nn)), 2)),
    time = factor(rep(c("pre", "post"), each = ne + nn)),
    y = c(pre_e, pre_n, post_e, post_n))
  a <- summary(stats::aov(y ~ grp * time + Error(id / time), data = long))[["Error: id:time"]][[1]]
  list(ne = ne, nn = nn, ce = ce, cn = cn, t = unname(tt$statistic), p = tt$p.value,
       ci = as.numeric(tt$conf.int), f = a["grp:time", "F value"], pf = a["grp:time", "Pr(>F)"],
       r_e = stats::cor(pre_e, post_e), r_n = stats::cor(pre_n, post_n))
})
# Hedges' J, the exact form
.ct_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))

test_that("the F of the interaction is the square of the t of the changes, and the two p-values are one", {
  D <- .ct_data
  expect_equal(D$f, D$t^2, tolerance = 1e-10)
  expect_equal(D$pf, D$p, tolerance = 1e-10)
  # the route reads both as the same statistic
  a <- es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = "morris_dz")
  b <- es_from_anova_f_change(D$f, D$ne, D$nn, pre_post_to_smd = "morris_dz")
  expect_equal(abs(a$d), b$d, tolerance = 1e-10)
})

test_that("morris_dz: d = t sqrt(1/ne + 1/nn), with the SE, g and intervals of a pooled change SD", {
  D <- .ct_data
  N <- D$ne + D$nn; m <- N - 2
  r <- es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = "morris_dz")
  d <- D$t * sqrt(1 / D$ne + 1 / D$nn)
  d_se <- sqrt(1 / D$ne + 1 / D$nn + d^2 / (2 * N))
  J <- .ct_j(m)
  expect_equal(r$d, d, tolerance = 1e-10)
  expect_equal(r$d_se, d_se, tolerance = 1e-10)
  expect_equal(r$g, J * d, tolerance = 1e-10)
  expect_equal(r$g_se, J * d_se, tolerance = 1e-10)
  q <- stats::qt(.975, m)
  expect_equal(c(r$d_ci_lo, r$d_ci_up), d + c(-1, 1) * q * d_se, tolerance = 1e-10)
  expect_equal(c(r$g_ci_lo, r$g_ci_up), J * d + c(-1, 1) * q * J * d_se, tolerance = 1e-10)
  # the same numbers as the Student's t of two groups, and as the change scores themselves
  # standardized by one SD pooled across the groups
  st <- es_from_student_t(D$t, D$ne, D$nn)
  mc <- es_from_mean_change_sd(mean(D$ce), stats::sd(D$ce), mean(D$cn), stats::sd(D$cn),
                               n_exp = D$ne, n_nexp = D$nn, pre_post_to_smd = "morris_dz", pool_sd = TRUE)
  for (cl in c("d", "d_se", "g", "g_se")) {
    expect_equal(r[[cl]], st[[cl]], tolerance = 1e-10, info = cl)
    expect_equal(r[[cl]], mc[[cl]], tolerance = 1e-10, info = cl)
  }
  expect_identical(as.character(r$info_used), "student_t_change")
})

test_that("cooper: d = d_z sqrt(2 (1 - r)), r the mean of the two correlations weighted by the df", {
  D <- .ct_data
  N <- D$ne + D$nn
  d_z <- D$t * sqrt(1 / D$ne + 1 / D$nn)
  for (rr in list(c(0.6, 0.6), c(0.55, 0.85), c(D$r_e, D$r_n))) {
    r_bar <- ((D$ne - 1) * rr[1] + (D$nn - 1) * rr[2]) / (N - 2)
    d <- d_z * sqrt(2 * (1 - r_bar))
    d_se <- sqrt(2 * (1 - r_bar) * (1 / D$ne + 1 / D$nn) + d^2 / (2 * N))
    r <- es_from_student_t_change(D$t, D$ne, D$nn, r_pre_post_exp = rr[1], r_pre_post_nexp = rr[2])
    expect_equal(r$d, d, tolerance = 1e-10)
    expect_equal(r$d_se, d_se, tolerance = 1e-10)
    # the mean changes and their SDs, pooled, give the same d and SE
    mc <- es_from_mean_change_sd(mean(D$ce), stats::sd(D$ce), mean(D$cn), stats::sd(D$cn),
                                 n_exp = D$ne, n_nexp = D$nn, r_pre_post_exp = rr[1],
                                 r_pre_post_nexp = rr[2], pool_sd = TRUE)
    for (cl in c("d", "d_se", "g", "g_se")) expect_equal(r[[cl]], mc[[cl]], tolerance = 1e-10, info = cl)
  }
  # a missing correlation is 0.8, in one group or in both, and "cooper" is "morris_drm"
  r08 <- es_from_student_t_change(D$t, D$ne, D$nn, r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8)
  expect_equal(es_from_student_t_change(D$t, D$ne, D$nn)$d, r08$d, tolerance = 1e-12)
  expect_equal(es_from_student_t_change(D$t, D$ne, D$nn, r_pre_post_exp = NA, r_pre_post_nexp = 0.8)$d,
               r08$d, tolerance = 1e-12)
  expect_equal(r08$d, d_z * sqrt(0.4), tolerance = 1e-10)
  expect_equal(es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = "morris_drm")$d, r08$d,
               tolerance = 1e-12)
  expect_equal(es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = " Cooper ")$d, r08$d,
               tolerance = 1e-12)
})

test_that("the F, the p-value of the t and the p-value of the F give the |d| and the SE of the t", {
  D <- .ct_data
  q <- stats::qt(.975, D$ne + D$nn - 2)
  for (pp in c("morris_dz", "cooper")) {
    ref <- es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = pp, r_pre_post_exp = 0.6,
                                    r_pre_post_nexp = 0.7)
    alt <- list(
      anova_f_change = es_from_anova_f_change(D$f, D$ne, D$nn, pre_post_to_smd = pp,
                                              r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7),
      student_t_change_pval = es_from_student_t_change_pval(D$p, D$ne, D$nn, pre_post_to_smd = pp,
                                                            r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7),
      anova_f_change_pval = es_from_anova_f_change_pval(D$pf, D$ne, D$nn, pre_post_to_smd = pp,
                                                        r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7),
      etasq_change = es_from_etasq_change(D$f / (D$f + D$ne + D$nn - 2), D$ne, D$nn, pre_post_to_smd = pp,
                                          r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7))
    for (nm in names(alt)) {
      a <- alt[[nm]]
      expect_identical(as.character(a$info_used), nm)
      for (cl in c("d", "g")) expect_equal(a[[cl]], abs(ref[[cl]]), tolerance = 1e-8, info = paste(pp, nm, cl))
      for (cl in c("d_se", "g_se", "r_se", "z_se", "logor_se")) {
        expect_equal(a[[cl]], ref[[cl]], tolerance = 1e-8, info = paste(pp, nm, cl))
      }
      # intervals on t with n_exp + n_nexp - 2 degrees of freedom
      expect_equal(a$d_ci_up - a$d_ci_lo, 2 * q * a$d_se, tolerance = 1e-8, info = paste(pp, nm))
      expect_equal(a$g_ci_up - a$g_ci_lo, 2 * q * a$g_se, tolerance = 1e-8, info = paste(pp, nm))
      expect_equal(attr(a, "ci_crit")$d, q, tolerance = 1e-10)
      expect_equal(attr(a, "ci_crit")$g, q, tolerance = 1e-10)
    }
  }
})

test_that("the mean difference needs the two mean changes: their difference, SE |md / t|, Student interval", {
  D <- .ct_data
  q <- stats::qt(.975, D$ne + D$nn - 2)
  md <- mean(D$ce) - mean(D$cn)
  for (pp in c("cooper", "morris_dz")) {
    r <- es_from_student_t_change(D$t, D$ne, D$nn, mean_change_exp = mean(D$ce),
                                  mean_change_nexp = mean(D$cn), pre_post_to_smd = pp)
    expect_equal(r$md, md, tolerance = 1e-10)
    expect_equal(r$md_se, abs(md / D$t), tolerance = 1e-10)
    expect_equal(c(r$md_ci_lo, r$md_ci_up), md + c(-1, 1) * q * abs(md / D$t), tolerance = 1e-10)
    # the interval of the t test itself
    expect_equal(c(r$md_ci_lo, r$md_ci_up), D$ci, tolerance = 1e-8)
    expect_equal(attr(r, "ci_crit")$md, q, tolerance = 1e-10)
  }
  # the three other routes give the same mean difference and SE
  f <- es_from_anova_f_change(D$f, D$ne, D$nn, mean_change_exp = mean(D$ce), mean_change_nexp = mean(D$cn))
  p <- es_from_student_t_change_pval(D$p, D$ne, D$nn, mean_change_exp = mean(D$ce), mean_change_nexp = mean(D$cn))
  pf <- es_from_anova_f_change_pval(D$pf, D$ne, D$nn, mean_change_exp = mean(D$ce), mean_change_nexp = mean(D$cn))
  for (a in list(f, p, pf)) {
    expect_equal(a$md, md, tolerance = 1e-10)
    expect_equal(a$md_se, abs(md / D$t), tolerance = 1e-8)
  }
  # Without the two mean changes no mean difference is returned: the d_z the calculation is fed
  # with is in SD units and never leaves the route.
  for (a in list(es_from_student_t_change(D$t, D$ne, D$nn),
                 es_from_student_t_change(D$t, D$ne, D$nn, mean_change_exp = mean(D$ce)),
                 es_from_student_t_change(D$t, D$ne, D$nn, mean_change_nexp = mean(D$cn)),
                 es_from_anova_f_change(D$f, D$ne, D$nn),
                 es_from_student_t_change_pval(D$p, D$ne, D$nn),
                 es_from_anova_f_change_pval(D$pf, D$ne, D$nn))) {
    expect_true(all(is.na(c(a$md, a$md_se, a$md_ci_lo, a$md_ci_up))))
    expect_true(is.na(attr(a, "ci_crit")$md))
    expect_true(is.finite(a$d))
  }
  # a t of exactly 0, or a difference of exactly 0, gives the mean difference no standard error
  z0 <- es_from_student_t_change(0, 30, 30, mean_change_exp = 4, mean_change_nexp = 1)
  expect_identical(z0$md, 3); expect_true(is.na(z0$md_se)); expect_true(is.na(z0$md_ci_lo))
  d0 <- es_from_student_t_change(2, 30, 30, mean_change_exp = 4, mean_change_nexp = 4)
  expect_identical(d0$md, 0); expect_true(is.na(d0$md_se))
  # a group of fewer than 2 gives no standard error, the difference is kept
  one <- es_from_student_t_change(2, 1, 30, mean_change_exp = 4, mean_change_nexp = 1)
  expect_identical(one$md, 3); expect_true(is.na(one$md_se)); expect_true(is.na(one$d))
})

test_that("r, z and the log odds ratio are those of the d, and smd_var does not move r and z", {
  D <- .ct_data
  N <- D$ne + D$nn
  for (pp in c("cooper", "morris_dz")) {
    b <- es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = pp, r_pre_post_exp = 0.6,
                                  r_pre_post_nexp = 0.7)
    h <- es_from_student_t_change(D$t, D$ne, D$nn, pre_post_to_smd = pp, r_pre_post_exp = 0.6,
                                  r_pre_post_nexp = 0.7, smd_var = "hedges_olkin")
    # the odds ratio follows d and its SE under each convention
    for (a in list(b, h)) {
      expect_equal(a$logor, a$d * pi / sqrt(3), tolerance = 1e-10)
      expect_equal(a$logor_se, a$d_se * pi / sqrt(3), tolerance = 1e-10)
      expect_equal(a$z, atanh(a$r), tolerance = 1e-10)
    }
    # "hedges_olkin": var(g) = L + g^2 / (2N), var(d) = var(g) / J^2, the same estimates
    J <- .ct_j(N - 2)
    L <- (if (pp == "cooper") 2 * (1 - ((D$ne - 1) * 0.6 + (D$nn - 1) * 0.7) / (N - 2)) else 1) *
      (1 / D$ne + 1 / D$nn)
    expect_equal(h$d, b$d, tolerance = 1e-12)
    expect_equal(h$g_se, sqrt(L + h$g^2 / (2 * N)), tolerance = 1e-10)
    expect_equal(h$d_se, h$g_se / J, tolerance = 1e-10)
    expect_false(isTRUE(all.equal(h$d_se, b$d_se)))
    # the correlations read the "borenstein" variance of d under both
    for (cl in c("r", "r_se", "r_ci_lo", "r_ci_up", "z", "z_se", "z_ci_lo", "z_ci_up")) {
      expect_equal(h[[cl]], b[[cl]], tolerance = 1e-10, info = paste(pp, cl))
    }
    # and are those the shared conversion gives from this d and its "borenstein" variance
    ref <- .es_from_d(d = b$d, d_se = b$d_se, n_exp = D$ne, n_nexp = D$nn)
    for (cl in c("r", "r_se", "z", "z_se", "logor", "logor_se")) {
      expect_equal(b[[cl]], ref[[cl]], tolerance = 1e-10, info = paste(pp, cl))
    }
  }
  # the point-biserial conversion is passed on
  lc <- es_from_student_t_change(D$t, D$ne, D$nn, smd_to_cor = "lipsey_cooper")
  vb <- es_from_student_t_change(D$t, D$ne, D$nn)
  expect_equal(lc$d, vb$d, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(lc$r, vb$r)))
  expect_equal(lc$r, .es_from_d(d = vb$d, d_se = vb$d_se, n_exp = D$ne, n_nexp = D$nn,
                                smd_to_cor = "lipsey_cooper")$r, tolerance = 1e-10)
})

# the five routes: their function, the name of their statistic and of their reverse flag, and a
# value of the statistic that describes one comparison (t = -2.6 at 30 and 34)
.ct_routes <- list(
  student_t_change = list(stat = "student_t_change", value = -2.6),
  anova_f_change = list(stat = "anova_f_change", value = 6.76),
  student_t_change_pval = list(stat = "student_t_change_pval",
                               value = 2 * stats::pt(2.6, 62, lower.tail = FALSE)),
  anova_f_change_pval = list(stat = "anova_f_change_pval",
                             value = 2 * stats::pt(2.6, 62, lower.tail = FALSE)),
  etasq_change = list(stat = "etasq_change", value = 6.76 / (6.76 + 62)))
# (called by its name, as a user calls it: the error of a size given as text names the route)
.ct_call <- function(rt, ..., reverse = NULL, value = rt$value) {
  a <- c(stats::setNames(list(value), rt$stat), list(...))
  if (!is.null(reverse)) a[[paste0("reverse_", rt$stat)]] <- reverse
  do.call(paste0("es_from_", rt$stat), a)
}

test_that("reverse_*: every signed output of every route is reversed, the bounds exchanged, the SEs kept", {
  signed <- c("d", "g", "md", "r", "z", "logor")
  for (nm in names(.ct_routes)) {
    rt <- .ct_routes[[nm]]
    for (pp in c("cooper", "morris_dz")) {
      a <- .ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = -6.1, mean_change_nexp = -2.4,
                    pre_post_to_smd = pp, reverse = FALSE)
      b <- .ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = -6.1, mean_change_nexp = -2.4,
                    pre_post_to_smd = pp, reverse = TRUE)
      for (cl in signed) {
        expect_true(is.finite(a[[cl]]) && a[[cl]] != 0, info = paste(nm, pp, cl))
        expect_equal(b[[cl]], -a[[cl]], tolerance = 1e-12, info = paste(nm, pp, cl))
        expect_equal(b[[paste0(cl, "_se")]], a[[paste0(cl, "_se")]], tolerance = 1e-12, info = paste(nm, pp, cl))
        expect_equal(b[[paste0(cl, "_ci_lo")]], -a[[paste0(cl, "_ci_up")]], tolerance = 1e-12, info = paste(nm, pp, cl))
        expect_equal(b[[paste0(cl, "_ci_up")]], -a[[paste0(cl, "_ci_lo")]], tolerance = 1e-12, info = paste(nm, pp, cl))
        expect_lt(b[[paste0(cl, "_ci_lo")]], b[[paste0(cl, "_ci_up")]])
      }
      # the same without the mean changes (no mean difference then)
      a0 <- .ct_call(rt, n_exp = 30, n_nexp = 34, pre_post_to_smd = pp)
      b0 <- .ct_call(rt, n_exp = 30, n_nexp = 34, pre_post_to_smd = pp, reverse = TRUE)
      for (cl in setdiff(signed, "md")) expect_equal(b0[[cl]], -a0[[cl]], tolerance = 1e-12, info = paste(nm, pp, cl))
    }
  }
})

test_that("reverse_*: NA is FALSE, a vector applies row by row, a wrong length is the package error", {
  for (nm in names(.ct_routes)) {
    rt <- .ct_routes[[nm]]
    ref <- .ct_call(rt, n_exp = 30, n_nexp = 34)
    na <- .ct_call(rt, n_exp = 30, n_nexp = 34, reverse = NA)
    expect_equal(na$d, ref$d, tolerance = 1e-12, info = nm)
    v <- .ct_call(rt, n_exp = 30, n_nexp = 34, reverse = c(TRUE, FALSE, NA), value = rep(rt$value, 3))
    expect_equal(v$d, c(-1, 1, 1) * ref$d, tolerance = 1e-12, info = nm)
    expect_equal(v$g, c(-1, 1, 1) * ref$g, tolerance = 1e-12, info = nm)
    # a scalar statistic beside a vector flag is recycled too
    v1 <- .ct_call(rt, n_exp = 30, n_nexp = 34, reverse = c(TRUE, FALSE, NA))
    expect_equal(v1$d, v$d, tolerance = 1e-12, info = nm)
    expect_error(.ct_call(rt, n_exp = 30, n_nexp = 34, reverse = c(TRUE, FALSE), value = rep(rt$value, 3)),
                 paste0("the length of the 'reverse_", rt$stat, "' argument \\(2\\) is neither 1 nor the number of rows \\(3\\)"))
  }
})

test_that("direction: the mean changes first, then the sign of the t, positive for an F or a p-value", {
  unsigned <- setdiff(names(.ct_routes), "student_t_change")
  for (nm in unsigned) {
    rt <- .ct_routes[[nm]]
    # without the mean changes: positive, negative under reverse
    expect_gt(.ct_call(rt, n_exp = 30, n_nexp = 34)$d, 0)
    expect_lt(.ct_call(rt, n_exp = 30, n_nexp = 34, reverse = TRUE)$d, 0)
    # change_exp - change_nexp below 0: negative, positive under reverse
    neg <- .ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = -6.1, mean_change_nexp = -2.4)
    expect_lt(neg$d, 0); expect_lt(neg$md, 0)
    pos <- .ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = -6.1, mean_change_nexp = -2.4, reverse = TRUE)
    expect_gt(pos$d, 0); expect_gt(pos$md, 0)
    # above 0: positive
    expect_gt(.ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = 6.1, mean_change_nexp = 2.4)$d, 0)
    # a difference of 0, or one mean change alone, says nothing: positive
    expect_gt(.ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = 3, mean_change_nexp = 3)$d, 0)
    expect_gt(.ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = -3)$d, 0)
    # the magnitude does not depend on the mean changes
    expect_equal(abs(neg$d), .ct_call(rt, n_exp = 30, n_nexp = 34)$d, tolerance = 1e-12)
  }
  # the t: its own sign without the mean changes
  expect_lt(es_from_student_t_change(-2.6, 30, 34)$d, 0)
  expect_gt(es_from_student_t_change(2.6, 30, 34)$d, 0)
  expect_gt(es_from_student_t_change(-2.6, 30, 34, reverse_student_t_change = TRUE)$d, 0)
  # mean changes of the same sign as the t: the sign of the t
  expect_lt(es_from_student_t_change(-2.6, 30, 34, mean_change_exp = -6.1, mean_change_nexp = -2.4)$d, 0)
  expect_gt(es_from_student_t_change(2.6, 30, 34, mean_change_exp = 6.1, mean_change_nexp = 2.4)$d, 0)
  # a difference of 0 between the mean changes: the sign of the statistic
  expect_lt(es_from_student_t_change(-2.6, 30, 34, mean_change_exp = 3, mean_change_nexp = 3)$d, 0)
  expect_gt(es_from_student_t_change(2.6, 30, 34, mean_change_exp = 3, mean_change_nexp = 3)$d, 0)
  # one mean change alone says nothing of the difference
  expect_lt(es_from_student_t_change(-2.6, 30, 34, mean_change_exp = 6.1)$d, 0)
})

test_that("a t whose sign contradicts the two mean changes gives nothing, with a row warning", {
  w <- tryCatch(es_from_student_t_change(c(-2.3, 2.3, -2.3), 30, 30, mean_change_exp = c(4.1, 4.1, -4.1),
                                         mean_change_nexp = 0),
                warning = function(w) w)
  expect_s3_class(w, "mcv_row_warning")
  expect_identical(w$rows, 1L)
  expect_match(conditionMessage(w), "On row\\(s\\) 1, the sign of 'student_t_change' disagrees")
  expect_identical(as.character(w$record$kind), "change_sign_conflict")
  r <- suppressWarnings(es_from_student_t_change(c(-2.3, 2.3, -2.3), 30, 30,
                                                 mean_change_exp = c(4.1, 4.1, -4.1), mean_change_nexp = 0))
  est <- setdiff(names(r), "info_used")
  expect_true(all(is.na(unlist(r[1, est]))))
  expect_true(all(is.finite(c(r$d[2:3], r$g[2:3], r$md[2:3], r$md_se[2:3]))))
  expect_identical(attr(r, "sign_conflict"), c(TRUE, FALSE, FALSE))
  # the reverse flag does not lift a contradiction of the two inputs
  r2 <- suppressWarnings(es_from_student_t_change(-2.3, 30, 30, mean_change_exp = 4.1, mean_change_nexp = 0,
                                                  reverse_student_t_change = TRUE))
  expect_true(is.na(r2$d)); expect_true(attr(r2, "sign_conflict"))
  # no contradiction: a t of 0, a difference of 0, one mean change alone
  expect_silent(q <- es_from_student_t_change(c(0, -2.3, -2.3), 30, 30, mean_change_exp = c(4.1, 2, 4.1),
                                              mean_change_nexp = c(0, 2, NA)))
  expect_identical(attr(q, "sign_conflict"), c(FALSE, FALSE, FALSE))
  # an F and a p-value have no sign to contradict
  for (nm in setdiff(names(.ct_routes), "student_t_change")) {
    expect_silent(u <- .ct_call(.ct_routes[[nm]], n_exp = 30, n_nexp = 30, mean_change_exp = 4.1, mean_change_nexp = 0))
    expect_identical(attr(u, "sign_conflict"), FALSE)
  }
  # the predicate itself
  expect_identical(.change_t_sign_conflict(c(-2, 2, 0, -2, NA, -2, Inf), c(3, 3, 3, 1, 3, NA, 1), c(1, 1, 1, 1, 1, 1, 3)),
                   c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE))
})

test_that("limit inputs: t = 0, p = 1, p = 0, p above 1, a negative F, infinite values", {
  se0 <- sqrt(1 / 30 + 1 / 34)
  z <- es_from_student_t_change(0, 30, 34, pre_post_to_smd = "morris_dz")
  expect_identical(z$d, 0); expect_equal(z$d_se, se0, tolerance = 1e-12); expect_identical(z$g, 0)
  for (f in list(es_from_student_t_change_pval, es_from_anova_f_change_pval)) {
    # p = 1 is the ordinary t = 0: an effect of 0 with its standard error
    p1 <- f(1, 30, 34, pre_post_to_smd = "morris_dz")
    expect_equal(p1$d, 0, tolerance = 1e-12); expect_equal(p1$d_se, se0, tolerance = 1e-12)
    # p = 0 inverts to an infinite t, p above 1 or below 0 is no p-value
    for (p in c(0, 1.5, -0.2, Inf, -Inf, NA)) {
      r <- f(p, 30, 34)
      expect_true(all(is.na(unlist(r[setdiff(names(r), "info_used")]))), info = paste(p))
    }
  }
  f0 <- es_from_anova_f_change(0, 30, 34, pre_post_to_smd = "morris_dz")
  expect_identical(f0$d, 0); expect_equal(f0$d_se, se0, tolerance = 1e-12)
  for (v in c(-4, Inf, -Inf, NA)) {
    r <- es_from_anova_f_change(v, 30, 34)
    expect_true(all(is.na(unlist(r[setdiff(names(r), "info_used")]))), info = paste(v))
  }
  for (v in c(Inf, -Inf, NA)) {
    r <- es_from_student_t_change(v, 30, 34, mean_change_exp = 3, mean_change_nexp = 1)
    expect_true(all(is.na(unlist(r[setdiff(names(r), "info_used")]))), info = paste(v))
  }
  # an infinite mean change is no mean change: no direction, no mean difference
  i1 <- es_from_student_t_change(-2.6, 30, 34, mean_change_exp = Inf, mean_change_nexp = 1)
  expect_lt(i1$d, 0); expect_true(is.na(i1$md))
  # an impossible pre-post correlation leaves d_z, which reads none, and blanks d_rm
  expect_true(is.finite(es_from_student_t_change(2, 30, 34, r_pre_post_exp = 1.2, pre_post_to_smd = "morris_dz")$d))
  expect_true(is.na(es_from_student_t_change(2, 30, 34, r_pre_post_exp = 1.2)$d))
})

test_that("group sizes: a size of 0 or fewer is missing, a group of 1 gives nothing, text stops, sizes recycle", {
  for (nm in names(.ct_routes)) {
    rt <- .ct_routes[[nm]]
    ref <- .ct_call(rt, n_exp = NA, n_nexp = 34)
    expect_true(is.na(ref$d), info = nm)
    for (bad in c(0, -10, -60, Inf)) {
      for (side in c("n_exp", "n_nexp")) {
        a <- stats::setNames(list(bad, 34), c(side, setdiff(c("n_exp", "n_nexp"), side)))
        r <- do.call(.ct_call, c(list(rt), a))
        expect_true(all(is.na(unlist(r[setdiff(names(r), "info_used")]))), info = paste(nm, side, bad))
      }
    }
    # a group of one participant has no SD to pool
    one <- .ct_call(rt, n_exp = 1, n_nexp = 34)
    expect_true(all(is.na(c(one$d, one$g, one$r, one$z, one$logor))), info = nm)
    # a group of 2 keeps d and g: one SD pooled on n_exp + n_nexp - 2 degrees of freedom
    two <- .ct_call(rt, n_exp = 2, n_nexp = 34)
    expect_true(is.finite(two$d) && is.finite(two$g), info = nm)
    expect_equal(two$g, two$d * .ct_j(34), tolerance = 1e-10, info = nm)
    both2 <- .ct_call(rt, n_exp = 2, n_nexp = 2)
    expect_equal(both2$g, both2$d * .ct_j(2), tolerance = 1e-10, info = nm)
    # an omitted size is a missing size
    expect_true(is.na(do.call(paste0("es_from_", nm), stats::setNames(list(rt$value, 30), c(rt$stat, "n_exp")))$d), info = nm)
    # a size given as text or as a factor stops, naming the route and the argument
    expect_error(.ct_call(rt, n_exp = "30", n_nexp = 34),
                 paste0("es_from_", nm, "\\(\\): the 'n_exp' argument must be numeric"))
    expect_error(.ct_call(rt, n_exp = 30, n_nexp = factor("34")),
                 paste0("es_from_", nm, "\\(\\): the 'n_nexp' argument must be numeric"))
    # a scalar statistic beside vector sizes: each row its own size
    v <- .ct_call(rt, n_exp = c(30, 60, 90), n_nexp = c(34, 64, 94), pre_post_to_smd = "morris_dz")
    expect_identical(nrow(v), 3L)
    for (k in 1:3) {
      one_k <- .ct_call(rt, n_exp = c(30, 60, 90)[k], n_nexp = c(34, 64, 94)[k], pre_post_to_smd = "morris_dz")
      # (a p-value is read on the degrees of freedom of its own row)
      expect_equal(unlist(v[k, c("d", "d_se", "g", "g_se")]), unlist(one_k[1, c("d", "d_se", "g", "g_se")]),
                   tolerance = 1e-12, info = paste(nm, k))
    }
    # a length that is neither 1 nor the number of rows is the package error
    expect_error(.ct_call(rt, n_exp = c(30, 60), n_nexp = c(34, 64, 94)),
                 "is neither 1 nor the number of rows")
    expect_error(.ct_call(rt, n_exp = c(30, 60, 90), n_nexp = 34, pre_post_to_smd = c("cooper", "morris_dz")),
                 "is neither 1 nor the number of rows")
  }
})

test_that("the routes take no pool_sd and no n_sample, refuse a baseline standardizer, and name what they give", {
  for (nm in names(.ct_routes)) {
    rt <- .ct_routes[[nm]]
    fm <- names(formals(get(paste0("es_from_", nm), mode = "function")))
    expect_identical(fm, c(rt$stat, "n_exp", "n_nexp", "mean_change_exp", "mean_change_nexp",
                           "r_pre_post_exp", "r_pre_post_nexp", "smd_to_cor", "smd_var",
                           "pre_post_to_smd", paste0("reverse_", rt$stat)), info = nm)
    for (bad in c("bonett", "morris_dav", "banana")) {
      expect_error(.ct_call(rt, n_exp = 30, n_nexp = 34, pre_post_to_smd = bad),
                   paste0("Invalid 'pre_post_to_smd' argument in es_from_", nm, "\\(\\)"))
    }
    expect_error(.ct_call(rt, n_exp = 30, n_nexp = 34, smd_var = "banana"), "smd_var")
    expect_error(.ct_call(rt, n_exp = 30, n_nexp = 34, smd_to_cor = "banana"), "smd_to_cor")
    # a method option per row
    v <- .ct_call(rt, n_exp = 30, n_nexp = 34, pre_post_to_smd = c("cooper", "morris_dz"),
                  value = rep(rt$value, 2))
    expect_equal(v$d[1], v$d[2] * sqrt(0.4), tolerance = 1e-10, info = nm)
  }
  # the lists the checks and convert_df() read are those of the routes themselves
  out <- lapply(.ct_routes, function(rt) .ct_call(rt, n_exp = 30, n_nexp = 34, mean_change_exp = -3,
                                                  mean_change_nexp = -1))
  expect_setequal(.change_t_routes(), vapply(out, function(o) as.character(o$info_used), ""))
  for (o in out) {
    est <- names(o)[paste0(names(o), "_se") %in% names(o)]
    expect_setequal(.change_t_measures(), est)
  }
  # the five are exported
  expect_true(all(paste0("es_from_", names(.ct_routes)) %in% getNamespaceExports("metaConvert")))
})
