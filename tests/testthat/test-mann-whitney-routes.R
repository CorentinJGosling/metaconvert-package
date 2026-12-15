## The Mann-Whitney routes, direct calls (2026-11-29).
## es_from_mann_whitney_z(), es_from_mann_whitney_u() and es_from_mann_whitney_pval() read the z,
## the U and the two-sided p-value of a Mann-Whitney test of two independent groups, and
## es_from_mann_whitney_z_change() the z of such a test on the changes of the two groups. The
## expected values come from raw data simulated here (wilcox.test() gives the U) and from the
## formulas written in this file (r = |z| / sqrt(N), Fritz et al. 2012; the U by the normal
## approximation of Siegel 1956, eq. 6.8; the p-value by the normal quantile; d by the inverse of
## the point-biserial formula of McGrath & Meyer 2006, note 4), not from the package.
## Every block errors on the tree before the batch (the four functions do not exist there).
## It runs under CRAN: it is in the short list of tests/testthat.R (preparation of 2.0.3).

.mw_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
# the d, its SE, g and its SE of a |z| at n_e and n_n, written here (ways A, B, C of the plan)
.mw_expect <- function(abs_z, ne, nn) {
  N <- ne + nn; m <- N - 2
  r <- abs_z / sqrt(N)
  h <- m / ne + m / nn
  d <- r * sqrt(h) / sqrt(1 - r^2)
  d_se <- sqrt(1 / ne + 1 / nn + d^2 / (2 * N))
  J <- .mw_j(m)
  list(r = r, d = d, d_se = d_se, g = J * d, g_se = J * d_se, df = m)
}
.mw_u_to_z <- function(U, ne, nn) (U - ne * nn / 2) / sqrt(ne * nn * (ne + nn + 1) / 12)

# ---- raw data: two groups of unequal sizes, normal scores --------------------------------------
.mw_data <- local({
  set.seed(20261129)
  ne <- 23; nn <- 31
  x <- rnorm(ne, 0.6); y <- rnorm(nn)
  w <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = FALSE))
  list(ne = ne, nn = nn, x = x, y = y, U = unname(w$statistic), p = w$p.value)
})

test_that("the z, the U and the p-value of one test give the d of r = |z| / sqrt(N), its SE, g and intervals", {
  D <- .mw_data
  z <- .mw_u_to_z(D$U, D$ne, D$nn)
  # the U of R is the number of pairs in which the first group wins, and the normal p-value of
  # wilcox.test() without the continuity correction is 2 Phi(-|z|) (no ties in continuous data)
  expect_equal(D$U, sum(outer(D$x, D$y, ">")))
  expect_equal(D$p, 2 * stats::pnorm(-abs(z)), tolerance = 1e-10)
  E <- .mw_expect(abs(z), D$ne, D$nn)
  a <- es_from_mann_whitney_z(z, D$ne, D$nn)
  b <- es_from_mann_whitney_u(D$U, D$ne, D$nn)
  p <- es_from_mann_whitney_pval(D$p, D$ne, D$nn)
  for (x in list(a, b, p)) {
    expect_equal(x$d, E$d, tolerance = 1e-10)
    expect_equal(x$d_se, E$d_se, tolerance = 1e-10)
    expect_equal(x$g, E$g, tolerance = 1e-10)
    expect_equal(x$g_se, E$g_se, tolerance = 1e-10)
    q <- stats::qt(.975, E$df)
    expect_equal(c(x$d_ci_lo, x$d_ci_up), E$d + c(-1, 1) * q * E$d_se, tolerance = 1e-10)
    expect_equal(c(x$g_ci_lo, x$g_ci_up), E$g + c(-1, 1) * q * E$g_se, tolerance = 1e-10)
    # the quantile of the interval is recorded (interface I-A6)
    expect_equal(attr(x, "ci_crit")$d, q, tolerance = 1e-12)
    # no mean difference: a statistic of ranks has no unit of the score
    expect_false(any(grepl("^md", names(x))))
  }
  expect_identical(c(a$info_used, b$info_used, p$info_used),
                   c("mann_whitney_z", "mann_whitney_u", "mann_whitney_pval"))
  # the correlations and the log odds ratio are those of the point-biserial route on this r
  pb <- es_from_pt_bis_r(E$r, D$ne, D$nn)
  for (nm in c("r", "r_se", "z", "z_se", "logor", "logor_se")) expect_equal(a[[nm]], pb[[nm]], tolerance = 1e-12, info = nm)
  # the |z| each row was read with
  expect_equal(attr(a, "abs_z"), abs(z), tolerance = 1e-12)
  expect_equal(attr(b, "abs_z"), abs(z), tolerance = 1e-12)
  expect_equal(attr(p, "abs_z"), abs(z), tolerance = 1e-10)
})

test_that("Sandiford's z of -2.2 at 7 and 5: d 1.522 (SE 0.663), g 1.405 (SE 0.612)", {
  a <- es_from_mann_whitney_z(-2.2, 7, 5)
  E <- .mw_expect(2.2, 7, 5)
  expect_equal(a$d, E$d, tolerance = 1e-12)
  expect_equal(round(c(a$d, a$d_se, a$g, a$g_se), 4), c(1.5224, 0.6629, 1.4048, 0.6117))
  # the sign of the printed z is not read: the effect is positive until reverse_* says otherwise
  expect_gt(a$d, 0)
  expect_equal(es_from_mann_whitney_z(2.2, 7, 5)$d, a$d)
})

test_that("U and n_exp n_nexp - U give the same d; z = 0, U = n_exp n_nexp / 2 and p = 1 give d = 0 with its SE", {
  for (U in c(3, 9.5, 20)) {
    expect_equal(es_from_mann_whitney_u(U, 7, 5)$d, es_from_mann_whitney_u(35 - U, 7, 5)$d, tolerance = 1e-12)
  }
  se0 <- sqrt(1 / 7 + 1 / 5)
  for (x in list(es_from_mann_whitney_z(0, 7, 5), es_from_mann_whitney_u(17.5, 7, 5),
                 es_from_mann_whitney_pval(1, 7, 5))) {
    expect_identical(x$d, 0)
    expect_equal(x$d_se, se0, tolerance = 1e-12)
    expect_identical(x$g, 0)
  }
})

test_that("a large normal sample: the d of the route is that of the means to the limit of the ranks", {
  # 20000 and 20000 participants, true d of 0.5. The d of the ranks tends to
  # (A - 1/2) sqrt(12 p q) read through the point-biserial formula, A = Phi(d / sqrt(2)): 0.493 for
  # 0.5 at equal groups, 1.4% below (audit/2026-11-25-mann-whitney/temps1_checks.txt, section 4).
  # The tolerance of 3% on the ratio to the d of the means covers that limit and the sampling gap
  # of two estimators of one sample (ratio measured here at 0.979), and the route is within 0.03 of
  # its limit, three times the sampling SE of a d at this size (sqrt(2 / 20000) = 0.01)
  set.seed(1)
  ne <- 20000; nn <- 20000
  x <- rnorm(ne, 0.5); y <- rnorm(nn)
  U <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = FALSE))$statistic
  a <- es_from_mann_whitney_u(unname(U), ne, nn)
  dm <- es_from_means_sd(mean(x), stats::sd(x), mean(y), stats::sd(y), ne, nn)$d
  expect_lt(abs(a$d / dm - 1), 0.03)
  A_lim <- stats::pnorm(0.5 / sqrt(2))
  r_lim <- (A_lim - 0.5) * sqrt(12 * 0.25)
  d_lim <- r_lim * sqrt((ne + nn - 2) * (1 / ne + 1 / nn)) / sqrt(1 - r_lim^2)
  expect_lt(abs(a$d - d_lim), 0.03)
  # the other way, by the probability of superiority, d = sqrt(2) qnorm(U / (n_e n_n)) (control
  # only, not coded in the package): it follows the d of the means more closely, 0.7% here
  d_ps <- sqrt(2) * stats::qnorm(unname(U) / (ne * nn))
  expect_lt(abs(d_ps / dm - 1), 0.01)
})

test_that("skewed and heavy-tailed scores: the d of the ranks is larger than that of the scores (measured, not corrected)", {
  # The ranks are not moved by the extreme scores that widen the SD, so the d of the ranks of a
  # shifted lognormal (sdlog 0.8) is 1.6 to 1.8 times the d of the scores at d = 0.2 to 0.8, and
  # of a Student's t on 3 degrees of freedom 1.4 times (audit/2026-11-25-mann-whitney/
  # mesure_01_simulation.txt, the limit at large N). Measured here on one large sample each.
  set.seed(2)
  n <- 5000
  ln_sd <- sqrt((exp(0.8^2) - 1) * exp(0.8^2))
  x <- exp(0.8 * rnorm(n)) + 0.5 * ln_sd; y <- exp(0.8 * rnorm(n))
  U <- unname(suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = FALSE))$statistic)
  ratio_ln <- es_from_mann_whitney_u(U, n, n)$d / es_from_means_sd(mean(x), stats::sd(x), mean(y), stats::sd(y), n, n)$d
  expect_gt(ratio_ln, 1.5); expect_lt(ratio_ln, 1.95)
  x <- stats::rt(n, 3) + 0.5 * sqrt(3); y <- stats::rt(n, 3)
  U <- unname(suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = FALSE))$statistic)
  ratio_t3 <- es_from_mann_whitney_u(U, n, n)$d / es_from_means_sd(mean(x), stats::sd(x), mean(y), stats::sd(y), n, n)$d
  expect_gt(ratio_t3, 1.2); expect_lt(ratio_t3, 1.6)
})

test_that("many tied scores: the z corrected for ties gives a larger d than the U, which cannot be corrected", {
  # a 5-point scale, 20 and 20 participants: the tie correction multiplies |z| by
  # 1 / sqrt(1 - sum(t^3 - t) / (N^3 - N)), about 1.02 (audit/2026-11-25-mann-whitney/REFERENCES.md, B)
  x <- rep(1:5, c(2, 3, 5, 6, 4)); y <- rep(1:5, c(4, 6, 5, 3, 2))
  ne <- length(x); nn <- length(y); N <- ne + nn
  rk <- rank(c(x, y)); U <- sum(rk[seq_len(ne)]) - ne * (ne + 1) / 2
  tt <- table(rk)
  z_u <- .mw_u_to_z(U, ne, nn)
  z_t <- z_u / sqrt(1 - sum(tt^3 - tt) / (N^3 - N))
  w <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE, correct = FALSE))
  expect_equal(2 * stats::pnorm(-abs(z_t)), w$p.value, tolerance = 1e-10)
  f <- z_t / z_u
  expect_gt(f, 1.015); expect_lt(f, 1.03)
  d_u <- es_from_mann_whitney_u(U, ne, nn)$d
  d_z <- es_from_mann_whitney_z(z_t, ne, nn)$d
  expect_equal(d_u, .mw_expect(abs(z_u), ne, nn)$d, tolerance = 1e-12)
  expect_gt(d_z / d_u, 1.015)
  # a binary score, 20 values of each over the 40 participants: the correction is larger, 1.154
  x <- rep(0:1, c(6, 14)); y <- rep(0:1, c(14, 6))
  rk <- rank(c(x, y)); tt <- table(rk)
  expect_equal(1 / sqrt(1 - sum(tt^3 - tt) / (40^3 - 40)), 1.154, tolerance = 1e-3)
})

test_that("the bounds: U above n_exp n_nexp, |z| above sqrt(N - 1), an exact p-value beyond the normal approximation", {
  # U: a count of pairs, 0 to n_exp n_nexp
  expect_true(is.na(es_from_mann_whitney_u(40, 7, 5)$d))
  expect_true(is.na(es_from_mann_whitney_u(-1, 7, 5)$d))
  expect_equal(es_from_mann_whitney_u(35, 7, 5)$d, .mw_expect(sqrt(3 * 35 / 13), 7, 5)$d, tolerance = 1e-12)
  # z: none above sqrt(N - 1) = 3.317 for 7 and 5, but a z at the bound to its printed decimals is
  # read at the bound
  expect_true(is.na(es_from_mann_whitney_z(3.9, 7, 5)$d))
  expect_true(is.na(es_from_mann_whitney_z(-3.33, 7, 5)$d))
  expect_equal(es_from_mann_whitney_z(3.32, 7, 5)$d, .mw_expect(sqrt(11), 7, 5)$d, tolerance = 1e-12)
  b <- .mann_whitney_z_bounds(c(7, 6, 10), c(5, 6, 10))
  expect_equal(b$max, sqrt(c(11, 11, 19)))
  expect_equal(b$no_ties, sqrt(3 * c(35, 36, 100) / c(13, 13, 21)))
  # p: an exact p-value of complete separation at 10 and 10 (2 / choose(20, 10) = 1.1e-05) gives
  # |z| = 4.40, above sqrt(19) = 4.36: no estimate; at 6 and 6 (0.0022) |z| = 3.06, between the
  # largest z without ties (2.88) and sqrt(11) (3.32): the estimate is kept
  expect_true(is.na(es_from_mann_whitney_pval(1.1e-05, 10, 10)$d))
  expect_identical(.mann_whitney_z_zone(.mann_whitney_abs_z(1.1e-05, "p", 10, 10)$low, 10, 10), "above_max")
  k <- es_from_mann_whitney_pval(0.0022, 6, 6)
  expect_equal(k$d, .mw_expect(stats::qnorm(0.0011, lower.tail = FALSE), 6, 6)$d, tolerance = 1e-10)
  expect_identical(.mann_whitney_z_zone(.mann_whitney_abs_z(0.0022, "p", 6, 6)$low, 6, 6), "above_no_ties")
  # the zone of a U never goes beyond the z of complete separation without ties
  expect_true(is.na(.mann_whitney_z_zone(.mann_whitney_abs_z(0, "u", 6, 6)$low, 6, 6)))
})

test_that("limit inputs: p = 0 and p above 1 give nothing, infinite values are no statistic", {
  p <- es_from_mann_whitney_pval(c(0, 1.2, -0.1, NA), 7, 5)
  expect_true(all(is.na(p$d)))
  for (f in list(es_from_mann_whitney_z, es_from_mann_whitney_u, es_from_mann_whitney_pval)) {
    expect_true(is.na(f(Inf, 7, 5)$d))
    expect_true(is.na(f(-Inf, 7, 5)$d))
  }
  expect_true(is.na(es_from_mann_whitney_z_change(Inf, 7, 5)$d))
})

test_that("group sizes: 0 or fewer is missing, a group of 1 keeps the estimate, text stops, sizes recycle", {
  for (f in list(es_from_mann_whitney_z, es_from_mann_whitney_u, es_from_mann_whitney_pval)) {
    stat <- if (identical(f, es_from_mann_whitney_u)) 2 else if (identical(f, es_from_mann_whitney_pval)) 0.04 else 2
    for (bad in c(0, -10, Inf, NA)) {
      expect_true(is.na(f(stat, bad, 5)$d))
      expect_true(is.na(f(stat, 5, bad)$d))
    }
    expect_error(f(stat, "7", 5), "numeric")
    # one participant in a group: the test exists (U from 0 to n), and the point-biserial formula
    # reads the total N - 2 degrees of freedom
    expect_true(is.finite(f(stat, 1, 5)$d))
    # two groups of one: no degree of freedom, no estimate
    expect_true(is.na(f(0.5, 1, 1)$d))
  }
  # a scalar statistic beside vector sizes is recycled, row by row
  v <- es_from_mann_whitney_z(2.2, n_exp = c(7, 20, 40), n_nexp = c(5, 20, 40))
  expect_equal(v$d, vapply(list(c(7, 5), c(20, 20), c(40, 40)), function(s) .mw_expect(2.2, s[1], s[2])$d, 1),
               tolerance = 1e-12)
  expect_error(es_from_mann_whitney_z(c(2.2, 1, 3), n_exp = c(7, 8), n_nexp = 5),
               "neither 1 nor the number of rows")
})

test_that("reverse_*: every output of every route is reversed, the bounds exchanged, the SEs kept", {
  calls <- list(
    z = function(rv) es_from_mann_whitney_z(-2.2, 7, 5, reverse_mann_whitney_z = rv),
    u = function(rv) es_from_mann_whitney_u(6, 7, 5, reverse_mann_whitney_u = rv),
    p = function(rv) es_from_mann_whitney_pval(0.028, 7, 5, reverse_mann_whitney_pval = rv),
    zc = function(rv) es_from_mann_whitney_z_change(2.2, 7, 5, reverse_mann_whitney_z_change = rv))
  for (nm in names(calls)) {
    a <- calls[[nm]](FALSE); b <- calls[[nm]](TRUE)
    for (m in c("d", "g", "r", "z", "logor")) {
      expect_gt(a[[m]], 0)
      expect_equal(b[[m]], -a[[m]], tolerance = 1e-12, info = paste(nm, m))
      expect_equal(b[[paste0(m, "_se")]], a[[paste0(m, "_se")]], tolerance = 1e-12, info = paste(nm, m))
      expect_equal(b[[paste0(m, "_ci_lo")]], -a[[paste0(m, "_ci_up")]], tolerance = 1e-12, info = paste(nm, m))
      expect_equal(b[[paste0(m, "_ci_up")]], -a[[paste0(m, "_ci_lo")]], tolerance = 1e-12, info = paste(nm, m))
    }
    # NA is FALSE
    expect_equal(calls[[nm]](NA)$d, a$d, info = nm)
  }
  # a vector applies row by row
  v <- es_from_mann_whitney_z(c(2.2, 2.2, 2.2), 7, 5, reverse_mann_whitney_z = c(TRUE, FALSE, NA))
  expect_equal(sign(v$d), c(-1, 1, 1))
  vu <- es_from_mann_whitney_u(c(6, 6, 6), 7, 5, reverse_mann_whitney_u = c(FALSE, TRUE, NA))
  expect_equal(sign(vu$d), c(1, -1, 1))
  # a length of 2 over 3 rows is the package error
  expect_error(es_from_mann_whitney_pval(c(.02, .03, .04), 7, 5, reverse_mann_whitney_pval = c(TRUE, FALSE)),
               "neither 1 nor the number of rows")
})

test_that("the z of the changes is read as the t of the changes its correlation gives on N - 2 degrees of freedom", {
  ne <- 7; nn <- 5; N <- 12
  E <- .mw_expect(2.2, ne, nn)
  t <- E$r * sqrt(N - 2) / sqrt(1 - E$r^2)
  # under morris_dz the d of the ranks of the changes, the SE of a pooled change SD
  a <- es_from_mann_whitney_z_change(2.2, ne, nn, pre_post_to_smd = "morris_dz")
  st <- es_from_student_t_change(t, ne, nn, pre_post_to_smd = "morris_dz")
  for (m in c("d", "d_se", "g", "g_se", "d_ci_lo", "d_ci_up", "r", "z", "logor")) {
    expect_equal(a[[m]], st[[m]], tolerance = 1e-12, info = m)
  }
  expect_equal(a$d, E$d, tolerance = 1e-12)
  expect_equal(a$d_se, E$d_se, tolerance = 1e-12)
  # under cooper (the default) the raw-score metric with the pre-post correlation, 0.8 when missing
  b <- es_from_mann_whitney_z_change(2.2, ne, nn)
  expect_equal(b$d, E$d * sqrt(2 * (1 - 0.8)), tolerance = 1e-12)
  c6 <- es_from_mann_whitney_z_change(2.2, ne, nn, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6)
  expect_equal(c6$d, E$d * sqrt(0.8), tolerance = 1e-12)
  expect_equal(c6$d_se, es_from_student_t_change(t, ne, nn, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.6)$d_se,
               tolerance = 1e-12)
  # no mean difference, the info_used of the route, its |z|
  expect_true(all(is.na(c(a$md, a$md_se, b$md))))
  expect_identical(a$info_used, "mann_whitney_z_change")
  expect_equal(attr(a, "abs_z"), 2.2)
  expect_null(attr(a, "sign_conflict"))
  # a z above sqrt(N - 1) gives nothing, a baseline standardizer is refused
  expect_true(is.na(es_from_mann_whitney_z_change(3.9, ne, nn)$d))
  expect_error(es_from_mann_whitney_z_change(2.2, ne, nn, pre_post_to_smd = "bonett"), "Mann-Whitney z comparing the changes")
})

test_that("significance at 5% is |z| of 1.96 or more, read on the |z| of the route", {
  expect_identical(.mann_whitney_significant(c(1.95, 1.96, 2.5, NA, Inf)), c(FALSE, TRUE, TRUE, FALSE, FALSE))
  # a p-value of 0.05 is significant, 0.051 is not
  zp <- .mann_whitney_abs_z(c(0.05, 0.051), "p", 20, 20)$z
  expect_identical(.mann_whitney_significant(zp), c(TRUE, FALSE))
  # the record of a route is NA where it gives no estimate
  expect_true(is.na(attr(es_from_mann_whitney_u(40, 7, 5), "abs_z")))
})

test_that("the routes take no n_sample and no pool_sd, and name what they give", {
  for (fn in c("es_from_mann_whitney_z", "es_from_mann_whitney_u", "es_from_mann_whitney_pval",
               "es_from_mann_whitney_z_change")) {
    fm <- names(formals(get(fn)))
    expect_false(any(c("n_sample", "pool_sd", "mean_change_exp") %in% fm), info = fn)
    expect_identical(fm[1:3], c(sub("^es_from_", "", fn), "n_exp", "n_nexp"), info = fn)
    expect_identical(tail(fm, 1), paste0("reverse_", sub("^es_from_", "", fn)), info = fn)
  }
  # (and the U and the p-value of a test of the changes, 2026-12-01)
  expect_identical(.mann_whitney_routes(),
                   c("mann_whitney_z", "mann_whitney_u", "mann_whitney_pval", "mann_whitney_z_change",
                     "mann_whitney_u_change", "mann_whitney_pval_change"))
  out <- es_from_mann_whitney_z(2, 20, 20)
  expect_true(all(c("d", "g", "r", "z", "logor") %in% names(out)))
  expect_setequal(.mann_whitney_measures(), c("d", "g", "r", "z", "logor"))
})

test_that("an exact p-value (mann_whitney_pval_exact = TRUE) is read through the exact distribution of U (question 7)", {
  # The maintainer's answer of 2026-11-29 (option B). The exact two-sided p-value of U = u without
  # tied scores is min(1, 2 P(U <= u)), stats::pwilcox(); read through the normal quantile it
  # overstates the d near a complete separation (5.34 for 2.90 at 8 and 8, U = 0). Under TRUE the
  # route gives the d of the U it gives back, whose expected value is written here.
  pe <- function(u, m, n) pmin(1, 2 * stats::pwilcox(u, m, n))
  # printed to two significant digits, at U = 0 to 4, for several pairs of sizes
  for (s in list(c(5, 5), c(8, 8), c(10, 10), c(6, 15), c(12, 25), c(30, 30))) {
    m <- s[1]; n <- s[2]
    for (u in 0:4) {
      p <- signif(pe(u, m, n), 2)
      # the U the printing gives back: the value of the distribution nearest p on the log scale
      # among those within half a unit of its last digit
      # (half a unit of the last significant digit of the stored value: a printed 0.10 is stored 0.1)
      k <- 1; while (abs(signif(p, k) - p) > 1e-12 * p) k <- k + 1
      pad <- 0.5 * 10^(floor(log10(p)) - k + 1)
      grid <- 0:floor(m * n / 2); pg <- pe(grid, m, n)
      near <- grid[abs(pg - p) <= pad * (1 + 1e-9)]
      u_back <- near[which.min(abs(log(pe(near, m, n)) - log(p)))]
      got <- es_from_mann_whitney_pval(p, m, n, mann_whitney_pval_exact = TRUE)
      want <- .mw_expect(abs(.mw_u_to_z(u_back, m, n)), m, n)
      expect_equal(got$d, want$d, tolerance = 1e-10, info = paste(m, n, u))
      expect_equal(got$d_se, want$d_se, tolerance = 1e-10, info = paste(m, n, u))
      expect_equal(got$g, want$g, tolerance = 1e-10, info = paste(m, n, u))
      expect_equal(attr(got, "abs_z"), abs(.mw_u_to_z(u_back, m, n)), tolerance = 1e-10, info = paste(m, n, u))
    }
  }
  # the card: 8 and 8, U = 0, p printed 0.00016
  expect_equal(es_from_mann_whitney_pval(0.00016, 8, 8, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_u(0, 8, 8)$d, tolerance = 1e-12)
  expect_gt(es_from_mann_whitney_pval(0.00016, 8, 8)$d, 5)
  # a p-value printed in full gives its U at every U
  for (u in c(0, 3, 7, 15, 31)) {
    expect_equal(es_from_mann_whitney_pval(pe(u, 7, 9), 7, 9, mann_whitney_pval_exact = TRUE)$d,
                 es_from_mann_whitney_u(u, 7, 9)$d, tolerance = 1e-10, info = u)
  }
  # between two values of the distribution and beyond the rounding (tied scores): the U is
  # interpolated on the log scale, half-way at the geometric mean
  pg <- sqrt(pe(0, 8, 8) * pe(1, 8, 8))
  expect_equal(es_from_mann_whitney_pval(pg, 8, 8, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_u(0.5, 8, 8)$d, tolerance = 1e-10)
  # below the smallest exact p-value of the two groups, 2 / choose(16, 8): no estimate
  expect_true(is.na(es_from_mann_whitney_pval(1e-6, 8, 8, mann_whitney_pval_exact = TRUE)$d))
  # far below 1e-10 too, where a pad read on 10 decimals would be wider than the p-value: 1e-30 at
  # 40 and 60, whose smallest exact p-value is 2 / choose(100, 40) = 1.5e-28; and 1.4e-28 printed
  # to two digits is not 1.5e-28
  expect_true(is.na(es_from_mann_whitney_pval(1e-30, 40, 60, mann_whitney_pval_exact = TRUE)$d))
  expect_true(is.na(es_from_mann_whitney_pval(1.4e-28, 40, 60, mann_whitney_pval_exact = TRUE)$d))
  expect_equal(es_from_mann_whitney_pval(1.5e-28, 40, 60, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_u(0, 40, 60)$d, tolerance = 1e-12)
  expect_equal(.mann_whitney_p_pad(c(0.00016, 1e-30, 0.031, 0.1)), c(5e-6, 5e-31, 5e-4, 0.05))
  expect_true(is.na(attr(es_from_mann_whitney_pval(1e-6, 8, 8, mann_whitney_pval_exact = TRUE), "abs_z")))
  # at the smallest one within its rounding: U = 0
  expect_equal(es_from_mann_whitney_pval(signif(2 / choose(16, 8), 2), 8, 8, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_u(0, 8, 8)$d, tolerance = 1e-12)
  # above the bound of sqrt(N - 1), where the normal reading gives nothing, the exact reading gives
  # the d of the U: 10 and 10, U = 0
  p10 <- signif(pe(0, 10, 10), 2)
  expect_true(is.na(es_from_mann_whitney_pval(p10, 10, 10)$d))
  expect_equal(es_from_mann_whitney_pval(p10, 10, 10, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_u(0, 10, 10)$d, tolerance = 1e-12)
  # p = 1: U = n_exp n_nexp / 2, d = 0
  expect_equal(es_from_mann_whitney_pval(1, 8, 8, mann_whitney_pval_exact = TRUE)$d, 0)
  # FALSE, NA or missing: the normal reading, as before
  base <- es_from_mann_whitney_pval(c(0.00016, 0.031), 8, 8)
  for (v in list(FALSE, NA, c(FALSE, NA))) {
    expect_equal(es_from_mann_whitney_pval(c(0.00016, 0.031), 8, 8, mann_whitney_pval_exact = v)$d, base$d)
  }
  # above 100 participants in a group, or a group size that is not whole: the normal reading
  expect_equal(es_from_mann_whitney_pval(0.0004, 150, 150, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_pval(0.0004, 150, 150)$d, tolerance = 1e-12)
  expect_equal(es_from_mann_whitney_pval(0.01, 8.5, 8, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_pval(0.01, 8.5, 8)$d, tolerance = 1e-12)
  # per row, recycled, and read with the vocabulary of the logical columns
  two <- es_from_mann_whitney_pval(c(0.00016, 0.00016), 8, 8, mann_whitney_pval_exact = c(TRUE, FALSE))
  expect_equal(two$d, c(es_from_mann_whitney_u(0, 8, 8)$d, base$d[1]), tolerance = 1e-12)
  expect_equal(es_from_mann_whitney_pval(c(0.00016, 0.00031), 8, 8, mann_whitney_pval_exact = TRUE)$d,
               es_from_mann_whitney_u(c(0, 1), 8, 8)$d, tolerance = 1e-12)
  for (v in list("yes", "TRUE", 1, "t")) {
    expect_equal(es_from_mann_whitney_pval(0.00016, 8, 8, mann_whitney_pval_exact = v)$d,
                 es_from_mann_whitney_u(0, 8, 8)$d, tolerance = 1e-12, info = as.character(v))
  }
  expect_error(es_from_mann_whitney_pval(c(0.01, 0.02, 0.03), 8, 8, mann_whitney_pval_exact = c(TRUE, FALSE)))
  # the reverse flag reverses the exact reading too
  expect_equal(es_from_mann_whitney_pval(0.00016, 8, 8, mann_whitney_pval_exact = TRUE,
                                         reverse_mann_whitney_pval = TRUE)$d,
               -es_from_mann_whitney_u(0, 8, 8)$d, tolerance = 1e-12)
  # the helper: statuses
  ex <- .mann_whitney_exact_u(c(0.00016, 1e-6, 0.01, 0.01, NA), c(8, 8, 150, 8.5, 8), c(8, 8, 150, 8, 8))
  expect_identical(ex$status, c("ok", "below_min", "not_read", "not_read", NA))
  expect_identical(ex$u[1:2], c(0, NA))
})
