## The routes of a Cohen's d or Hedges' g that compares the changes of two groups, called directly
## (es_from_cohen_d_change(), es_from_hedges_g_change(), R/es_from_CHANGE_D.R, 2026-12-01).
## They did not exist before this batch: on the tree before it every block errors. The expected
## numbers are formulas written here, or those of es_from_student_t_change() on the t the value
## implies, the route the two hand their value to (no arithmetic of their own).

skip_on_cran()

.cd_q <- function(e) suppressWarnings(suppressMessages(e))
.cd_j <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
.cd_cols <- c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "g_ci_lo", "g_ci_up",
              "r", "r_se", "z", "z_se", "logor", "logor_se", "md", "md_se", "md_ci_lo", "md_ci_up")
# the r the pooled kernel reads: the mean of the two correlations weighted by the df of the groups
.cd_rbar <- function(ne, nn, re, rn) ((ne - 1) * re + (nn - 1) * rn) / (ne + nn - 2)

test_that("a d of the SD of the change gives back exactly the t of the changes and its route", {
  for (ne in c(5, 12, 30)) for (nn in c(6, 12, 34)) for (t in c(-2.6, 0.7, 3.1)) {
    dz <- t * sqrt(1 / ne + 1 / nn)
    for (pp in c("morris_dz", "cooper")) for (r in c(0.3, 0.8)) {
      a <- es_from_student_t_change(student_t_change = t, n_exp = ne, n_nexp = nn,
                                    r_pre_post_exp = r, r_pre_post_nexp = r + 0.1,
                                    mean_change_exp = 2 * sign(t), mean_change_nexp = 0,
                                    pre_post_to_smd = pp)
      b <- es_from_cohen_d_change(cohen_d_change = dz, n_exp = ne, n_nexp = nn,
                                  cohen_d_change_type = "change_score",
                                  r_pre_post_exp = r, r_pre_post_nexp = r + 0.1,
                                  mean_change_exp = 2 * sign(t), mean_change_nexp = 0,
                                  pre_post_to_smd = pp)
      expect_equal(unlist(b[.cd_cols]), unlist(a[.cd_cols]), tolerance = 1e-10,
                   info = paste(ne, nn, t, pp, r))
      expect_identical(attr(b, "ci_crit"), attr(a, "ci_crit"))
      expect_identical(b$info_used, "cohen_d_change")
    }
  }
  # under morris_dz the d is the one entered, and its variance that of a d of two groups
  e <- es_from_cohen_d_change(cohen_d_change = 0.39, n_exp = 12, n_nexp = 12,
                              cohen_d_change_type = "change_score", pre_post_to_smd = "morris_dz")
  expect_equal(e$d, 0.39, tolerance = 1e-12)
  expect_equal(e$d_se, sqrt(1 / 12 + 1 / 12 + 0.39^2 / 48), tolerance = 1e-12)
  # under cooper (the default), d_rm = d_z sqrt(2 (1 - r)), r = 0.8 when missing
  e <- es_from_cohen_d_change(cohen_d_change = 0.39, n_exp = 12, n_nexp = 12,
                              cohen_d_change_type = "change_score")
  expect_equal(e$d, 0.39 * sqrt(0.4), tolerance = 1e-12)
})

test_that("a g is brought to d by J(N - 2) and gives back the g entered", {
  for (pp in c("morris_dz", "cooper")) for (ty in c("change_score", "raw_score")) {
    g <- es_from_hedges_g_change(hedges_g_change = -0.6, n_exp = 30, n_nexp = 34,
                                 cohen_d_change_type = ty, r_pre_post_exp = 0.5,
                                 r_pre_post_nexp = 0.7, pre_post_to_smd = pp)
    d <- es_from_cohen_d_change(cohen_d_change = -0.6 / .cd_j(62), n_exp = 30, n_nexp = 34,
                                cohen_d_change_type = ty, r_pre_post_exp = 0.5,
                                r_pre_post_nexp = 0.7, pre_post_to_smd = pp)
    expect_equal(unlist(g[.cd_cols]), unlist(d[.cd_cols]), tolerance = 1e-10, info = paste(pp, ty))
    expect_identical(g$info_used, "hedges_g_change")
  }
  # the g entered comes back where the value is returned on its own metric
  g <- es_from_hedges_g_change(hedges_g_change = -0.6, n_exp = 30, n_nexp = 34,
                               cohen_d_change_type = "change_score", pre_post_to_smd = "morris_dz")
  expect_equal(g$g, -0.6, tolerance = 1e-12)
  g <- es_from_hedges_g_change(hedges_g_change = -0.6, n_exp = 30, n_nexp = 34,
                               cohen_d_change_type = "raw_score", r_pre_post_exp = 0.5,
                               r_pre_post_nexp = 0.7)
  expect_equal(g$g, -0.6, tolerance = 1e-12)
})

test_that("the four readings of the type and the standardizer are those of the table of the page", {
  ne <- 25; nn <- 23; m <- 1 / ne + 1 / nn; N <- ne + nn
  re <- 0.6; rn <- 0.9; rb <- .cd_rbar(ne, nn, re, rn); k <- sqrt(2 * (1 - rb))
  call <- function(ty, pp) es_from_cohen_d_change(cohen_d_change = 0.5, n_exp = ne, n_nexp = nn,
                                                  cohen_d_change_type = ty, r_pre_post_exp = re,
                                                  r_pre_post_nexp = rn, pre_post_to_smd = pp)
  a <- call("change_score", "morris_dz")
  expect_equal(c(a$d, a$d_se^2), c(0.5, m + 0.5^2 / (2 * N)), tolerance = 1e-12)
  b <- call("change_score", "cooper")
  expect_equal(c(b$d, b$d_se^2), c(0.5 * k, k^2 * m + (0.5 * k)^2 / (2 * N)), tolerance = 1e-12)
  c_ <- call("raw_score", "cooper")
  expect_equal(c(c_$d, c_$d_se^2), c(0.5, k^2 * m + 0.5^2 / (2 * N)), tolerance = 1e-12)
  d_ <- call("raw_score", "morris_dz")
  expect_equal(c(d_$d, d_$d_se^2), c(0.5 / k, m + (0.5 / k)^2 / (2 * N)), tolerance = 1e-12)
  # 'morris_drm' is 'cooper'; bonett and morris_dav are refused with the message of the change routes
  expect_equal(call("raw_score", "morris_drm")$d, 0.5, tolerance = 1e-12)
  expect_error(call("raw_score", "bonett"), "t or F comparing the changes")
  expect_error(call("raw_score", "morris_dav"), "require the separate pre and post SDs")
})

test_that("on simulated pre/post scores the route gives back the d_z of the changes and the d of the pooled baseline SD", {
  set.seed(20261201)
  ne <- 40; nn <- 44; rho <- 0.7
  draw <- function(n, delta) {
    pre <- rnorm(n, 50, 10)
    post <- 50 + delta + rho * (pre - 50) + rnorm(n, 0, 10 * sqrt(1 - rho^2))
    list(pre = pre, post = post)
  }
  e <- draw(ne, 6); c_ <- draw(nn, 0)
  ch_e <- e$post - e$pre; ch_c <- c_$post - c_$pre
  tt <- stats::t.test(ch_e, ch_c, var.equal = TRUE)$statistic[[1]]
  sd_ch <- sqrt(((ne - 1) * var(ch_e) + (nn - 1) * var(ch_c)) / (ne + nn - 2))
  dz <- (mean(ch_e) - mean(ch_c)) / sd_ch
  # the d of the SD of the change is the t of the changes
  a <- es_from_cohen_d_change(cohen_d_change = dz, n_exp = ne, n_nexp = nn,
                              cohen_d_change_type = "change_score", pre_post_to_smd = "morris_dz",
                              mean_change_exp = mean(ch_e), mean_change_nexp = mean(ch_c))
  b <- es_from_student_t_change(student_t_change = tt, n_exp = ne, n_nexp = nn,
                                pre_post_to_smd = "morris_dz",
                                mean_change_exp = mean(ch_e), mean_change_nexp = mean(ch_c))
  expect_equal(unlist(a[.cd_cols]), unlist(b[.cd_cols]), tolerance = 1e-10)
  expect_equal(a$md, mean(ch_e) - mean(ch_c), tolerance = 1e-12)
  # the d of the pooled baseline SD (d_ppc2 of Morris 2008), read as d_rm at the sample's r
  sd_b <- sqrt(((ne - 1) * var(e$pre) + (nn - 1) * var(c_$pre)) / (ne + nn - 2))
  dppc2 <- (mean(ch_e) - mean(ch_c)) / sd_b
  r_e <- stats::cor(e$pre, e$post); r_c <- stats::cor(c_$pre, c_$post)
  rw <- es_from_cohen_d_change(cohen_d_change = dppc2, n_exp = ne, n_nexp = nn,
                               cohen_d_change_type = "raw_score", r_pre_post_exp = r_e,
                               r_pre_post_nexp = r_c)
  expect_equal(rw$d, dppc2, tolerance = 1e-12)
  # its d_z under morris_dz is d / sqrt(2 (1 - r)) at the df-weighted r
  rz <- es_from_cohen_d_change(cohen_d_change = dppc2, n_exp = ne, n_nexp = nn,
                               cohen_d_change_type = "raw_score", r_pre_post_exp = r_e,
                               r_pre_post_nexp = r_c, pre_post_to_smd = "morris_dz")
  expect_equal(rz$d, dppc2 / sqrt(2 * (1 - .cd_rbar(ne, nn, r_e, r_c))), tolerance = 1e-12)
})

test_that("a value without its type gives nothing, with one warning; the labels of paired_d_type are read", {
  w <- character(0)
  out <- withCallingHandlers(
    es_from_cohen_d_change(cohen_d_change = c(0.4, 0.4), n_exp = 20, n_nexp = 20,
                           cohen_d_change_type = c(NA, "not reported")),
    warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_true(all(is.na(out$d)) && all(is.na(out$g)) && all(is.na(out$md)))
  expect_length(w, 1L)
  expect_match(w, "where 'cohen_d_change_type' is missing", fixed = TRUE)
  # the same text from the g route, so convert_df() shows it once
  w2 <- tryCatch(es_from_hedges_g_change(hedges_g_change = 0.4, n_exp = 20, n_nexp = 20),
                 warning = function(c) conditionMessage(c))
  expect_identical(w2, w)
  # an unreadable label is named, and read as a blank
  w3 <- tryCatch(es_from_cohen_d_change(cohen_d_change = 0.4, n_exp = 20, n_nexp = 20,
                                        cohen_d_change_type = "sd of nothing"),
                 warning = function(c) conditionMessage(c))
  expect_match(w3, "Unrecognised 'cohen_d_change_type' value(s) 'sd of nothing'", fixed = TRUE)
  # synonyms of the two types (the table of paired_d_type)
  same <- function(lab, ty) {
    a <- es_from_cohen_d_change(0.4, 20, 20, cohen_d_change_type = lab, r_pre_post_exp = 0.6,
                                r_pre_post_nexp = 0.6)
    b <- es_from_cohen_d_change(0.4, 20, 20, cohen_d_change_type = ty, r_pre_post_exp = 0.6,
                                r_pre_post_nexp = 0.6)
    expect_equal(a$d, b$d, tolerance = 1e-12, info = lab)
  }
  for (lab in c("d_z", "SD of change", "Change score", "paired t")) same(lab, "change_score")
  for (lab in c("baseline SD", "pooled SD", "d_rm", "Raw score", "d_av")) same(lab, "raw_score")
  # no warning when every row with a value has its type
  expect_silent(es_from_cohen_d_change(c(0.4, NA), 20, 20, cohen_d_change_type = c("raw_score", NA)))
})

test_that("each reverse flag reverses every effect size, NA is FALSE, a vector goes row by row", {
  base <- list(n_exp = 25, n_nexp = 23, cohen_d_change_type = "change_score",
               mean_change_exp = 3, mean_change_nexp = 1, r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7)
  for (rt in c("cohen_d_change", "hedges_g_change")) {
    fn <- get(paste0("es_from_", rt))
    a0 <- do.call(fn, c(setNames(list(0.4), rt), base))
    a1 <- do.call(fn, c(setNames(list(0.4), rt), base, setNames(list(TRUE), paste0("reverse_", rt))))
    aN <- do.call(fn, c(setNames(list(0.4), rt), base, setNames(list(NA), paste0("reverse_", rt))))
    for (cc in c("d", "g", "r", "z", "logor", "md")) {
      expect_equal(a1[[cc]], -a0[[cc]], tolerance = 1e-12, info = paste(rt, cc))
      expect_equal(a1[[paste0(cc, "_se")]], a0[[paste0(cc, "_se")]], tolerance = 1e-12, info = paste(rt, cc))
      expect_equal(c(a1[[paste0(cc, "_ci_lo")]], a1[[paste0(cc, "_ci_up")]]),
                   -c(a0[[paste0(cc, "_ci_up")]], a0[[paste0(cc, "_ci_lo")]]), tolerance = 1e-12,
                   info = paste(rt, cc))
      expect_equal(aN[[cc]], a0[[cc]], tolerance = 1e-12, info = paste(rt, cc))
    }
    v <- do.call(fn, c(setNames(list(c(0.4, 0.4)), rt), base,
                       setNames(list(c(TRUE, FALSE)), paste0("reverse_", rt))))
    expect_equal(v$d, c(a1$d, a0$d), tolerance = 1e-12)
    # a flag given as text is read as convert_df() reads its cell
    vt <- .cd_q(do.call(fn, c(setNames(list(0.4), rt), base, setNames(list("yes"), paste0("reverse_", rt)))))
    expect_equal(vt$d, a1$d, tolerance = 1e-12)
    # a flag of the wrong length is the package error
    expect_error(do.call(fn, c(setNames(list(c(0.4, 0.4, 0.4)), rt), base,
                               setNames(list(c(TRUE, FALSE)), paste0("reverse_", rt)))),
                 "is neither 1 nor the number of rows")
  }
})

test_that("a value whose sign contradicts the mean changes gives nothing, with a warning and its record", {
  for (rt in c("cohen_d_change", "hedges_g_change")) {
    fn <- get(paste0("es_from_", rt))
    w <- NULL
    out <- withCallingHandlers(
      do.call(fn, c(setNames(list(c(-0.4, 0.4, 0.4)), rt),
                    list(n_exp = 25, n_nexp = 23, cohen_d_change_type = "change_score",
                         mean_change_exp = c(3, 3, NA), mean_change_nexp = c(1, 1, NA)))),
      warning = function(c) { w <<- c; invokeRestart("muffleWarning") })
    expect_identical(attr(out, "sign_conflict"), c(TRUE, FALSE, FALSE))
    expect_true(is.na(out$d[1]) && is.na(out$md[1]) && is.na(out$g[1]))
    expect_false(is.na(out$d[2]))
    expect_match(conditionMessage(w), paste0("the sign of '", rt, "' disagrees"), fixed = TRUE)
    expect_identical(w$record$kind, "change_sign_conflict")
    expect_identical(w$record$route, rt)
    # without the mean changes the value sets the sign; with them, their difference
    expect_equal(out$d[3], out$d[2], tolerance = 1e-12)
    expect_equal(out$md[2], 2, tolerance = 1e-12)
  }
  # a d of 0, or a difference of 0, is no contradiction
  z <- es_from_cohen_d_change(c(0, -0.4), 25, 23, cohen_d_change_type = "change_score",
                              mean_change_exp = c(3, 1), mean_change_nexp = c(1, 1))
  expect_identical(attr(z, "sign_conflict"), c(FALSE, FALSE))
  expect_equal(z$d[1], 0)
})

test_that("limit inputs: 0, Inf, a group of 0, 1 or -10, text, recycling", {
  b <- function(...) .cd_q(es_from_cohen_d_change(..., cohen_d_change_type = "change_score",
                                                  pre_post_to_smd = "morris_dz"))
  expect_equal(b(cohen_d_change = 0, n_exp = 20, n_nexp = 20)$d, 0)
  expect_true(is.na(b(cohen_d_change = Inf, n_exp = 20, n_nexp = 20)$d))
  for (n in c(0, -10, 1)) {
    expect_true(is.na(b(cohen_d_change = 0.4, n_exp = n, n_nexp = 20)$d), info = n)
    expect_true(is.na(b(cohen_d_change = 0.4, n_exp = 20, n_nexp = n)$d), info = n)
  }
  # a group of 2 still gives a g: its J is read on n_exp + n_nexp - 2 = 20 degrees of freedom
  expect_false(is.na(b(cohen_d_change = 0.4, n_exp = 2, n_nexp = 20)$g))
  # a g of a group of 1 gives nothing, without the warning of an undefined J
  expect_silent(g1 <- es_from_hedges_g_change(0.4, 1, 20, cohen_d_change_type = "change_score",
                                              pre_post_to_smd = "morris_dz"))
  expect_true(is.na(g1$d))
  # a statistic given as text stops the call, naming it (lot 4 of 2.0.2, answer 1 = A of 2026-12-04; it gave NA)
  expect_error(b(cohen_d_change = "abc", n_exp = 20, n_nexp = 20),
               "the 'cohen_d_change' argument must be numeric, and it was given as text ('abc')", fixed = TRUE)
  expect_error(es_from_cohen_d_change(0.4, "20", 20, cohen_d_change_type = "change_score"),
               "n_exp")
  # a scalar recycled over vector sizes, row by row
  v <- b(cohen_d_change = 0.4, n_exp = c(10, 20, 40), n_nexp = c(10, 20, 40))
  expect_equal(v$d, rep(0.4, 3))
  expect_equal(v$d_se, sqrt(2 / c(10, 20, 40) + 0.16 / (4 * c(10, 20, 40))), tolerance = 1e-12)
  expect_error(b(cohen_d_change = c(0.4, 0.5), n_exp = c(10, 20, 40), n_nexp = 10),
               "is neither 1 nor the number of rows")
  # an r of 1 or more gives no raw-score reading
  expect_true(is.na(.cd_q(es_from_cohen_d_change(0.4, 20, 20, cohen_d_change_type = "raw_score",
                                                 r_pre_post_exp = 1, r_pre_post_nexp = 1))$d))
})

test_that("the routes take both group sizes and no n_sample nor pool_sd, and name what they give", {
  for (rt in c("cohen_d_change", "hedges_g_change")) {
    fm <- names(formals(get(paste0("es_from_", rt))))
    expect_identical(fm[1:4], c(rt, "n_exp", "n_nexp", "cohen_d_change_type"))
    expect_identical(tail(fm, 1), paste0("reverse_", rt))
    expect_false(any(c("n_sample", "pool_sd") %in% fm))
    expect_identical(formals(get(paste0("es_from_", rt)))$pre_post_to_smd, "cooper")
  }
  expect_identical(.change_d_routes(), c("cohen_d_change", "hedges_g_change"))
  out <- es_from_cohen_d_change(0.4, 20, 20, cohen_d_change_type = "raw_score")
  est <- names(out)[paste0(names(out), "_se") %in% names(out)]
  expect_setequal(.change_t_measures(), est)
  expect_true(all(paste0("es_from_", .change_d_routes()) %in% getNamespaceExports("metaConvert")))
  # the routes of the changes that pool one SD of the change, read by the checks
  expect_setequal(.change_pooled_routes(), c(.change_t_routes(), .md_change_routes(), .change_d_routes()))
})
