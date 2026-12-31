## The U and the p-value of a Mann-Whitney test of the changes of two groups
## (es_from_mann_whitney_u_change(), es_from_mann_whitney_pval_change(), R/es_from_MANN_WHITNEY.R,
## 2026-12-01), part B of the batch. The statistic is read as the routes of the endpoint comparison
## read it (.mann_whitney_read_z(), one function since this batch), then as the z of the changes:
## r = |z| / sqrt(N), the t of the changes on N - 2 df, es_from_student_t_change(). The columns did
## not exist before this batch: on the tree before it every block fails or errors.

skip_on_cran()

.mwc_q <- function(e) suppressWarnings(suppressMessages(e))
.mwc_run <- function(d, measure = "g", ..., flags = TRUE, guidance = TRUE) {
  r <- .mwc_q(convert_df(d, measure = measure, verbose = FALSE, ...))
  list(r = r, s = .mwc_q(summary(r, flags = flags, guidance = guidance)))
}
.mwc_flags <- function(s, i = 1) trimws(strsplit(ifelse(is.na(s$flags_crude[i]), "", s$flags_crude[i]), "; ", fixed = TRUE)[[1]])
.mwc_cols <- c("d", "d_se", "d_ci_lo", "d_ci_up", "g", "g_se", "r", "r_se", "z", "z_se", "logor", "logor_se")
# the z of a U by the normal approximation (Siegel 1956, eq. 6.8)
.mwc_zu <- function(u, ne, nn) abs(u - ne * nn / 2) / sqrt(ne * nn * (ne + nn + 1) / 12)

test_that("the U of the changes is read as the U route reads it, then as the z of the changes", {
  for (ne in c(5, 7, 20)) for (nn in c(5, 12, 30)) for (u in c(0, 3, ne * nn / 2 - 1, ne * nn)) {
    for (pp in c("cooper", "morris_dz")) {
      a <- es_from_mann_whitney_u_change(mann_whitney_u_change = u, n_exp = ne, n_nexp = nn,
                                         r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7, pre_post_to_smd = pp)
      b <- es_from_mann_whitney_z_change(mann_whitney_z_change = .mwc_zu(u, ne, nn), n_exp = ne, n_nexp = nn,
                                         r_pre_post_exp = 0.6, r_pre_post_nexp = 0.7, pre_post_to_smd = pp)
      expect_equal(unlist(a[.mwc_cols]), unlist(b[.mwc_cols]), tolerance = 1e-10, info = paste(ne, nn, u, pp))
      expect_identical(a$info_used, "mann_whitney_u_change")
      expect_equal(attr(a, "abs_z"), attr(b, "abs_z"), tolerance = 1e-12)
    }
  }
  # U and n_exp x n_nexp - U give the same effect size; a U above n_exp x n_nexp gives nothing
  expect_equal(es_from_mann_whitney_u_change(6, 7, 5)$d, es_from_mann_whitney_u_change(29, 7, 5)$d, tolerance = 1e-12)
  expect_true(is.na(es_from_mann_whitney_u_change(36, 7, 5)$d))
  # no mean difference: a statistic of ranks has no unit
  expect_true(is.na(es_from_mann_whitney_u_change(6, 7, 5)$md))
})

test_that("the p-value of the changes: by the normal quantile, or through the exact distribution of U", {
  for (p in c(0.5, 0.03, 0.001)) for (pp in c("cooper", "morris_dz")) {
    a <- es_from_mann_whitney_pval_change(mann_whitney_pval_change = p, n_exp = 20, n_nexp = 24, pre_post_to_smd = pp)
    b <- es_from_mann_whitney_z_change(mann_whitney_z_change = stats::qnorm(p / 2, lower.tail = FALSE),
                                       n_exp = 20, n_nexp = 24, pre_post_to_smd = pp)
    expect_equal(unlist(a[.mwc_cols]), unlist(b[.mwc_cols]), tolerance = 1e-10, info = paste(p, pp))
  }
  # an exact p-value of a complete separation of two groups of 8 (U = 0): the d of U = 0
  ex <- es_from_mann_whitney_pval_change(mann_whitney_pval_change = 0.00016, n_exp = 8, n_nexp = 8,
                                         mann_whitney_pval_change_exact = TRUE, pre_post_to_smd = "morris_dz")
  u0 <- es_from_mann_whitney_u_change(mann_whitney_u_change = 0, n_exp = 8, n_nexp = 8, pre_post_to_smd = "morris_dz")
  expect_equal(ex$d, u0$d, tolerance = 1e-10)
  # the same p-value read by the normal quantile overstates the effect (|z| 3.78 against 3.36 at U = 0)
  nq <- es_from_mann_whitney_pval_change(0.00016, 8, 8, pre_post_to_smd = "morris_dz")
  expect_gt(nq$d, ex$d)
  expect_equal(attr(nq, "abs_z"), stats::qnorm(0.00008, lower.tail = FALSE), tolerance = 1e-10)
  # beyond sqrt(N - 1) by the normal quantile: no estimate, also between sqrt(N - 1) and sqrt(N), where
  # the correlation |z| / sqrt(N) is still below 1 (|z| = 3.95 at 8 and 8: sqrt(15) = 3.87)
  expect_true(is.na(es_from_mann_whitney_pval_change(1e-5, 8, 8)$d))
  expect_true(is.na(es_from_mann_whitney_pval_change(2 * stats::pnorm(-3.95), 8, 8)$d))
  # within the rounding of its printing a |z| above the bound is read at the bound (3.873 for sqrt(15) = 3.87298)
  expect_equal(attr(es_from_mann_whitney_z_change(3.873, 8, 8), "abs_z"), sqrt(15), tolerance = 1e-12)
  # below the smallest exact p-value of the two groups: no estimate; the column is read as the
  # endpoint route reads its own, NA as FALSE and the vocabulary of the logical columns
  expect_true(is.na(es_from_mann_whitney_pval_change(1e-6, 8, 8, mann_whitney_pval_change_exact = TRUE)$d))
  nr <- es_from_mann_whitney_pval_change(0.03, 20, 24, mann_whitney_pval_change_exact = NA)
  expect_equal(nr$d, es_from_mann_whitney_pval_change(0.03, 20, 24)$d, tolerance = 1e-12)
  yes <- es_from_mann_whitney_pval_change(0.00016, 8, 8, mann_whitney_pval_change_exact = "yes")
  expect_equal(yes$d, es_from_mann_whitney_u_change(0, 8, 8)$d, tolerance = 1e-10)
  # the endpoint p-value and the p-value of the changes read one function
  expect_equal(attr(ex, "abs_z"),
               .mann_whitney_read_z(0.00016, "p", 8, 8, exact = TRUE), tolerance = 1e-12)
  expect_equal(attr(es_from_mann_whitney_pval(0.00016, 8, 8, mann_whitney_pval_exact = TRUE), "abs_z"),
               .mann_whitney_read_z(0.00016, "p", 8, 8, exact = TRUE), tolerance = 1e-12)
})

test_that("each reverse flag reverses every effect size; NA is FALSE; a wrong length is the package error", {
  for (rt in c("mann_whitney_u_change", "mann_whitney_pval_change")) {
    fn <- get(paste0("es_from_", rt))
    v <- if (rt == "mann_whitney_u_change") 6 else 0.03
    a0 <- fn(v, 7, 5)
    a1 <- do.call(fn, c(list(v, 7, 5), setNames(list(TRUE), paste0("reverse_", rt))))
    aN <- do.call(fn, c(list(v, 7, 5), setNames(list(NA), paste0("reverse_", rt))))
    for (cc in c("d", "g", "r", "z", "logor")) {
      expect_equal(a1[[cc]], -a0[[cc]], tolerance = 1e-12, info = paste(rt, cc))
      expect_equal(a1[[paste0(cc, "_se")]], a0[[paste0(cc, "_se")]], tolerance = 1e-12, info = paste(rt, cc))
      expect_equal(aN[[cc]], a0[[cc]], tolerance = 1e-12, info = paste(rt, cc))
    }
    # the sign of the effect size is positive whatever the statistic printed
    expect_true(a0$d > 0)
    expect_error(do.call(fn, c(list(c(v, v, v), 7, 5), setNames(list(c(TRUE, FALSE)), paste0("reverse_", rt)))),
                 "is neither 1 nor the number of rows")
    expect_error(fn(v, 7, 5, pre_post_to_smd = "bonett"), "comparing the changes of two groups")
  }
  # a group of 0 or fewer is missing
  expect_true(is.na(es_from_mann_whitney_u_change(6, 0, 5)$d))
  expect_true(is.na(es_from_mann_whitney_pval_change(0.03, -3, 5)$d))
})

test_that("convert_df(): the two statistics under d, g, or, r and z, at the very end, with their |z|", {
  d <- data.frame(study_id = c("u", "p"), n_exp = 7, n_nexp = 5,
                  mann_whitney_u_change = c(6, NA), mann_whitney_pval_change = c(NA, 0.03),
                  stringsAsFactors = FALSE)
  for (m in c("d", "g", "or", "r", "z")) {
    x <- .mwc_run(d, m, pre_post_to_smd = "morris_dz", flags = FALSE, guidance = FALSE)
    expect_identical(as.character(x$s$info_used_crude), c("mann_whitney_u_change", "mann_whitney_pval_change"))
    direct <- list(es_from_mann_whitney_u_change(6, 7, 5, pre_post_to_smd = "morris_dz"),
                   es_from_mann_whitney_pval_change(0.03, 7, 5, pre_post_to_smd = "morris_dz"))
    col <- switch(m, or = "logor", m)
    got <- if (m == "or") log(x$s$es_crude) else x$s$es_crude
    expect_equal(got, vapply(direct, function(e) e[[col]], 1), tolerance = 1e-10, info = m)
  }
  # nothing under md (no mean difference), dw, gw, mdw
  for (m in c("md", "dw", "gw", "mdw")) {
    expect_true(all(is.na(.mwc_run(d, m, flags = FALSE, guidance = FALSE)$s$es_crude)), info = m)
  }
  # right after the z of the changes, the last routes that give the measure
  r <- .mwc_q(convert_df(d, measure = "g", verbose = FALSE))
  ord <- vapply(r, function(fr) as.character(unique(fr$info_used)[1]), "")
  k <- match(c("mann_whitney_z_change", "mann_whitney_u_change", "mann_whitney_pval_change"), ord)
  expect_identical(k, k[1] + 0:2)
  ordr <- vapply(.mwc_q(convert_df(d, measure = "rr", verbose = FALSE)), function(fr) as.character(unique(fr$info_used)[1]), "")
  # (only the routes of a slope come behind them, 2026-12-31)
  expect_identical(unname(tail(ordr, 6)), c("mann_whitney_u_change", "mann_whitney_pval_change",
                                            metaConvert:::.slope_routes()))
  rec <- attr(r, "mann_whitney_z")
  expect_equal(rec$mann_whitney_u_change, c(.mwc_zu(6, 7, 5), NA), tolerance = 1e-12)
  expect_equal(rec$mann_whitney_pval_change, c(NA, stats::qnorm(0.015, lower.tail = FALSE)), tolerance = 1e-10)
  # the note of an effect size from a rank test (E16)
  x <- .mwc_run(d, "g")
  expect_true(any(grepl("[INFO] Effect size from a rank test (from mann_whitney_u_change)", .mwc_flags(x$s, 1), fixed = TRUE)))
  # the reminder of the sign of a rank test, and the note of the standardizer brought to cooper
  w <- character(0); msg <- character(0)
  withCallingHandlers(convert_df(d, measure = "g", pre_post_to_smd = "bonett"),
                      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
                      message = function(c) { msg <<- c(msg, conditionMessage(c)); invokeRestart("muffleMessage") })
  expect_true(any(grepl("The sign of a Mann-Whitney z, U or p-value is not read", w, fixed = TRUE)))
  expect_true(any(grepl("pre_post_to_smd = 'bonett' requires separate pre/post SDs", msg, fixed = TRUE)))
})

test_that("the input checks: a U above n_exp x n_nexp, the zones of the p-value, an exact p-value below the smallest", {
  d <- data.frame(study_id = c("a", "b", "c", "d"), n_exp = c(25, 6, 8, 8), n_nexp = c(23, 6, 8, 8),
                  mann_whitney_u_change = c(600, NA, NA, NA),
                  mann_whitney_pval_change = c(NA, 0.0036, 1e-6, 1e-5),
                  mann_whitney_pval_change_exact = c(NA, NA, TRUE, NA), stringsAsFactors = FALSE)
  x <- .mwc_run(d, "g")
  expect_true(any(grepl("[INVALID] 'mann_whitney_u_change' = 600 is above n_exp x n_nexp = 575", .mwc_flags(x$s, 1), fixed = TRUE)))
  expect_true(is.na(x$s$es_crude[1]))
  # an exact p-value read by the normal approximation (above the |z| of complete separation): named,
  # with the advice of the column of the changes
  f2 <- .mwc_flags(x$s, 2)
  expect_true(any(grepl("[UNUSUAL] 'mann_whitney_pval_change' = 0.0036 gives |z|", f2, fixed = TRUE)))
  expect_true(any(grepl("set 'mann_whitney_pval_change_exact' to TRUE if the p-value is exact", f2, fixed = TRUE)))
  f3 <- .mwc_flags(x$s, 3)
  expect_true(any(grepl("[INVALID] 'mann_whitney_pval_change' = 0.000001 is below", f3, fixed = TRUE)))
  expect_true(any(grepl("('mann_whitney_pval_change_exact' = TRUE)", f3, fixed = TRUE)))
  # beyond sqrt(N - 1) by the normal approximation: no estimate, named
  expect_true(any(grepl("[UNUSUAL] 'mann_whitney_pval_change' = 0.00001 gives |z|", .mwc_flags(x$s, 4), fixed = TRUE)))
  expect_true(is.na(x$s$es_crude[4]))
  # the endpoint columns keep their own names in the same messages
  e <- .mwc_run(data.frame(study_id = "a", n_exp = 6, n_nexp = 6, mann_whitney_pval = 0.0036), "g")
  expect_true(any(grepl("[UNUSUAL] 'mann_whitney_pval' = 0.0036 gives |z|", .mwc_flags(e$s), fixed = TRUE)))
  expect_true(any(grepl("set 'mann_whitney_pval_exact' to TRUE", .mwc_flags(e$s), fixed = TRUE)))
  # a p-value of 0 and of more than 1
  p0 <- .mwc_run(data.frame(study_id = "a", n_exp = 20, n_nexp = 20, mann_whitney_pval_change = 0), "g")
  expect_true(any(grepl("[INVALID] 'mann_whitney_pval_change' = 0", .mwc_flags(p0$s), fixed = TRUE)))
})

test_that("pool_arms(), the sheets, the table of input data and the guidance", {
  cols <- c("mann_whitney_u_change", "mann_whitney_pval_change")
  pa <- data.frame(study_id = "s", pool_side = c("exp", "exp"), n_exp = c(10, 12), n_nexp = 20,
                   mann_whitney_u_change = c(60, 70), mann_whitney_pval_change = c(.04, .02), stringsAsFactors = FALSE)
  w <- character(0)
  p <- withCallingHandlers(pool_arms(pa, "study_id", "pool_side", method = "pool"),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  w2 <- character(0)
  sp <- withCallingHandlers(pool_arms(pa, "study_id", "pool_side", method = "split"),
                            warning = function(c) { w2 <<- c(w2, conditionMessage(c)); invokeRestart("muffleWarning") })
  for (cl in cols) {
    expect_true(is.na(p[[cl]]) && all(is.na(sp[[cl]])), info = cl)
    expect_true(any(grepl(cl, w, fixed = TRUE)) && any(grepl(cl, w2, fixed = TRUE)), info = cl)
  }
  all6 <- c(cols, paste0("reverse_", cols), "mann_whitney_pval_change_exact")
  sheet <- function(m, ty) names(suppressMessages(data_extraction_sheet(measure = m, type_of_measure = ty,
                                                                        extension = "data.frame", verbose = FALSE)))
  for (m in c("d", "g")) expect_true(all(all6 %in% sheet(m, "natural")), info = m)
  for (m in c("or", "r", "z")) expect_true(all(all6 %in% sheet(m, "natural+converted")), info = m)
  for (m in c("md", "dw", "gw", "mdw", "rr")) expect_false(any(all6 %in% sheet(m, "natural+converted")), info = m)
  chk <- .check_data(data.frame(study_id = "a", mann_whitney_pval_change_exact = "TRUE", mann_whitney_u_change = 6))
  expect_true(is.logical(chk$mann_whitney_pval_change_exact) && is.numeric(chk$mann_whitney_u_change))
  tab <- suppressMessages(see_input_data(measure = "all", extension = "data.frame"))
  rows <- tab[match(cols, tab$hierarch_name), ]
  expect_identical(as.character(rows$list_input_data),
                   rep("Two groups: Mann-Whitney test. https://metaconvert.org/input.html", 2))
  expect_identical(as.character(rows$natural_effect_size_measure), rep("D+G", 2))
  # the guidance asks for the two group sizes
  gd <- .mwc_run(data.frame(study_id = "a", mann_whitney_u_change = 6), "g")$s$es_guidance_crude
  expect_match(gd, "Mann-Whitney U of the changes [complete input]: only add 'n_exp' + 'n_nexp'", fixed = TRUE)
})
