# =============================================================================
# A within-group Cohen's d or Hedges' g that a study reports as such.
#
# Between groups, a d or a g reported without its interval goes in `cohen_d` or
# `hedges_g`. Within a group there was no column for it: those two are not read
# under dw / gw / mdw, and `user_es_crude` needs a standard error or an interval.
# Four routes read it now, on the model of the paired t ones:
#   es_from_paired_d_single_group(), es_from_paired_g_single_group()   (Dw, Gw)
#   es_from_paired_d(), es_from_paired_g()                             (D, G of two groups)
#
# They hold no arithmetic of their own. The reported value is written as the paired
# t that would give it and handed to the paired t route:
#   g reported:      d = g / J(n - 1)
#   "change_score":  t = d sqrt(n)                    (d_z, the d of the paired t)
#   "raw_score":     t = d sqrt(n / (2 (1 - r)))      (an SD of the raw scores, d_rm)
# so what these tests pin is (i) that mapping, against the closed forms and against
# the paired t routes themselves, and (ii) the one thing the paired t has no
# counterpart for: the standardizer of the reported value, `paired_d_type`, which
# has NO default (a d_z of 1.0 is 0.63 on the raw-score metric at r = 0.8).
#
# The pipeline side (columns, hierarchy, flags, guidance) is in
# test-paired-d-pipeline.R.
# =============================================================================

.J <- function(df) exp(lgamma(df / 2) - 0.5 * log(df / 2) - lgamma((df - 1) / 2))
.num_cols <- function(e) names(e)[vapply(e, is.numeric, logical(1))]
.quietly <- function(expr) suppressWarnings(expr)

# The four cells of the table, as closed forms (default smd_var = "borenstein":
# var(d) = L + d^2 / (2n), var(g) = J^2 var(d))
.cell <- function(d, n, r, type, method) {
  if (type == "change_score" && method == "morris_dz") {
    out <- d; L <- 1 / n
  } else if (type == "change_score") {
    out <- d * sqrt(2 * (1 - r)); L <- 2 * (1 - r) / n
  } else if (method == "morris_dz") {
    out <- d / sqrt(2 * (1 - r)); L <- 1 / n
  } else {
    out <- d; L <- 2 * (1 - r) / n
  }
  list(d = out, var_d = L + out^2 / (2 * n))
}
.t_eq <- function(d, n, r, type) {
  if (type == "change_score") d * sqrt(n) else d * sqrt(n / (2 * (1 - r)))
}

test_that("one group: the four combinations give the closed forms and the paired t route", {
  for (d in c(-1.3, 0.12, 0.45)) for (n in c(8, 174)) for (r in c(0.25, 0.5, 0.8)) {
    for (type in c("change_score", "raw_score")) for (m in c("morris_dz", "morris_drm")) {
      info <- paste(d, n, r, type, m)
      got <- es_from_paired_d_single_group(d, n, type, r_pre_post_exp = r, pre_post_to_smd = m)
      want <- .cell(d, n, r, type, m)
      expect_equal(got$d, want$d, tolerance = 1e-13, info = info)
      expect_equal(got$d_se^2, want$var_d, tolerance = 1e-13, info = info)
      expect_equal(got$g, want$d * .J(n - 1), tolerance = 1e-13, info = info)
      expect_equal(got$g_se^2, .J(n - 1)^2 * want$var_d, tolerance = 1e-13, info = info)
      expect_identical(got$info_used, "paired_d_single_group")
      expect_true(is.na(got$mdw))          # no mean difference from a standardized value

      # every numeric column of the paired t route, on the equivalent t
      ref <- es_from_paired_t_single_group(.t_eq(d, n, r, type), n, r_pre_post_exp = r,
                                           pre_post_to_smd = m)
      nc <- .num_cols(ref)
      expect_setequal(names(got), names(ref))
      expect_equal(unlist(got[, nc]), unlist(ref[, nc]), tolerance = 1e-14, info = info)
    }
  }
})

test_that("two groups: the four combinations give the closed forms and the paired t route", {
  d1 <- 0.80; d2 <- 0.25
  for (n1 in c(12, 40)) for (n2 in c(15, 44)) for (r1 in c(0.3, 0.7)) for (r2 in 0.5) {
    for (type in c("change_score", "raw_score")) for (m in c("morris_dz", "morris_drm")) {
      info <- paste(n1, n2, r1, r2, type, m)
      got <- es_from_paired_d(d1, d2, n1, n2, type, r_pre_post_exp = r1, r_pre_post_nexp = r2,
                              pre_post_to_smd = m)
      a <- .cell(d1, n1, r1, type, m); b <- .cell(d2, n2, r2, type, m)
      # the difference of the two within-group values, variances added
      expect_equal(got$d, a$d - b$d, tolerance = 1e-13, info = info)
      expect_equal(got$d_se^2, a$var_d + b$var_d, tolerance = 1e-13, info = info)
      expect_equal(got$g, a$d * .J(n1 - 1) - b$d * .J(n2 - 1), tolerance = 1e-13, info = info)
      expect_equal(got$g_se^2, .J(n1 - 1)^2 * a$var_d + .J(n2 - 1)^2 * b$var_d,
                   tolerance = 1e-13, info = info)
      expect_identical(got$info_used, "paired_d")

      ref <- es_from_paired_t(.t_eq(d1, n1, r1, type), .t_eq(d2, n2, r2, type), n1, n2,
                              r_pre_post_exp = r1, r_pre_post_nexp = r2, pre_post_to_smd = m)
      nc <- .num_cols(ref)
      expect_setequal(names(got), names(ref))
      expect_equal(unlist(got[, nc]), unlist(ref[, nc]), tolerance = 1e-14, info = info)
    }
  }
})

test_that("a reported g is a d times J(n - 1), in one group and in two", {
  n <- c(6, 25, 121); g <- c(0.9, 0.62, 0.25)
  for (type in c("change_score", "raw_score")) for (m in c("morris_dz", "cooper")) {
    a <- es_from_paired_g_single_group(g, n, type, r_pre_post_exp = 0.6, pre_post_to_smd = m)
    b <- es_from_paired_d_single_group(g / .J(n - 1), n, type, r_pre_post_exp = 0.6,
                                       pre_post_to_smd = m)
    nc <- .num_cols(b)
    expect_equal(as.matrix(a[, nc]), as.matrix(b[, nc]), tolerance = 1e-14)
    expect_identical(unique(a$info_used), "paired_g_single_group")

    a2 <- es_from_paired_g(g, g / 2, n, n + 3, type, r_pre_post_exp = 0.6,
                           r_pre_post_nexp = 0.4, pre_post_to_smd = m)
    b2 <- es_from_paired_d(g / .J(n - 1), (g / 2) / .J(n + 2), n, n + 3, type,
                           r_pre_post_exp = 0.6, r_pre_post_nexp = 0.4, pre_post_to_smd = m)
    nc2 <- .num_cols(b2)
    expect_equal(as.matrix(a2[, nc2]), as.matrix(b2[, nc2]), tolerance = 1e-14)
    expect_identical(unique(a2$info_used), "paired_g")
  }
  # on the metric it was reported on, the g comes back as entered
  expect_equal(es_from_paired_g_single_group(g, n, "change_score",
                                             pre_post_to_smd = "morris_dz")$g, g, tolerance = 1e-14)
  expect_equal(es_from_paired_g_single_group(g, n, "raw_score",
                                             pre_post_to_smd = "morris_drm")$g, g, tolerance = 1e-14)
})

test_that("the correction of a reported g is read on n - 1 degrees of freedom, not 2n - 2", {
  # A review that entered baseline and follow-up as two groups of n corrected on 2n - 2.
  # Read here, such a g gives a d too large by J(2n - 2) / J(n - 1): 4.8% at n = 10 and
  # 1.4% at n = 30, the figures of the help pages.
  d <- 0.7
  for (n in c(10, 30)) {
    got <- es_from_paired_g_single_group(d * .J(2 * n - 2), n, "change_score",
                                         pre_post_to_smd = "morris_dz")$d
    expect_equal(got / d, .J(2 * n - 2) / .J(n - 1), tolerance = 1e-12)
  }
  expect_equal(.J(18) / .J(9), 1.048, tolerance = 5e-4)
  expect_equal(.J(58) / .J(29), 1.0135, tolerance = 5e-4)
})

test_that("the real case: five published within-group g and their standard errors", {
  # Meta-analysis 42652755 prints, without intervals, within-group g computed with the SD
  # of the change at a declared correlation (0.25, 0.50 and 0.75). These are its five
  # values at 0.50, with the standard error the maintainer obtained from the equivalent
  # paired t (to three decimals).
  tab <- data.frame(
    study = c("Cetinarslan 2020 BCC", "Skiveren 2012", "Blackford 1996",
              "Cetinarslan 2020 SCC", "Rhee 2004"),
    n = c(174, 25, 44, 81, 121), g = c(0.41, 0.62, 1.11, 0.32, 0.25),
    se = c(0.079, 0.213, 0.190, 0.113, 0.092))
  got <- es_from_paired_g_single_group(tab$g, tab$n, "change_score",
                                       pre_post_to_smd = "morris_dz")
  expect_equal(got$g, tab$g, tolerance = 1e-14)
  expect_equal(round(got$g_se, 3), tab$se)
  # the same numbers through the route he used
  ref <- es_from_paired_t_single_group(tab$g / .J(tab$n - 1) * sqrt(tab$n), tab$n,
                                       pre_post_to_smd = "morris_dz")
  expect_equal(got$g_se, ref$g_se, tolerance = 1e-14)
  # his figures are those of the default variance: the other convention gives 0.218 for
  # Skiveren 2012, not 0.213
  ho <- es_from_paired_g_single_group(0.62, 25, "change_score", pre_post_to_smd = "morris_dz",
                                      smd_var = "hedges_olkin")
  expect_equal(round(ho$g_se, 3), 0.218)
})

test_that("the direction flags flip the estimate and its interval", {
  a <- es_from_paired_d_single_group(c(0.5, -0.3), 30, "raw_score")
  b <- es_from_paired_d_single_group(c(0.5, -0.3), 30, "raw_score", reverse_paired_d = TRUE)
  expect_equal(b$d, -a$d); expect_equal(b$g, -a$g)
  expect_equal(b$d_ci_lo, -a$d_ci_up); expect_equal(b$d_ci_up, -a$d_ci_lo)
  expect_equal(b$g_ci_lo, -a$g_ci_up); expect_equal(b$g_ci_up, -a$g_ci_lo)
  expect_equal(b$d_se, a$d_se); expect_equal(b$g_se, a$g_se)
  # one flag per row, NA read as "not reversed"
  mixed <- es_from_paired_g_single_group(c(0.5, 0.5, 0.5), 30, "raw_score",
                                         reverse_paired_g = c(FALSE, TRUE, NA))
  expect_equal(sign(mixed$g), c(1, -1, 1))

  # two groups: the whole contrast is flipped
  a2 <- es_from_paired_d(0.8, 0.25, 20, 22, "raw_score")
  b2 <- es_from_paired_d(0.8, 0.25, 20, 22, "raw_score", reverse_paired_d = TRUE)
  expect_equal(b2$d, -a2$d); expect_equal(b2$g, -a2$g)
  expect_gt(a2$d, 0)
  expect_equal(es_from_paired_g(0.8, 0.25, 20, 22, "raw_score", reverse_paired_g = TRUE)$g,
               -es_from_paired_g(0.8, 0.25, 20, 22, "raw_score")$g)
})

test_that("missing values give missing rows, and the others are untouched", {
  got <- es_from_paired_d_single_group(c(0.5, NA, 0.5), c(30, 30, NA), "change_score",
                                       pre_post_to_smd = "morris_dz")
  expect_false(is.na(got$d[1]))
  expect_true(all(is.na(got$d[2:3])) && all(is.na(got$d_se[2:3])) && all(is.na(got$g[2:3])))
  expect_equal(got$d[1], 0.5)

  two <- es_from_paired_g(c(0.5, 0.5, NA), c(0.2, NA, 0.2), 30, 32, "raw_score")
  expect_false(is.na(two$g[1]))
  expect_true(all(is.na(two$g[2:3])) && all(is.na(two$d[2:3])))

  # a missing correlation is the assumed 0.8 of the paired t routes
  expect_identical(
    es_from_paired_d_single_group(0.5, 30, "raw_score", r_pre_post_exp = NA,
                                  pre_post_to_smd = "morris_dz"),
    es_from_paired_d_single_group(0.5, 30, "raw_score", r_pre_post_exp = 0.8,
                                  pre_post_to_smd = "morris_dz"))
  expect_identical(es_from_paired_d(0.5, 0.2, 30, 32, "change_score"),
                   es_from_paired_d(0.5, 0.2, 30, 32, "change_score",
                                    r_pre_post_exp = 0.8, r_pre_post_nexp = 0.8))
})

test_that("a correlation outside (-1, 1) is refused wherever it is used", {
  # used by every case but one: a change-score value returned on the change-score metric
  for (r in c(1, 1.2, -1)) {
    free <- es_from_paired_d_single_group(0.5, 30, "change_score", r_pre_post_exp = r,
                                          pre_post_to_smd = "morris_dz")
    expect_equal(free$d, 0.5); expect_false(is.na(free$d_se))
    for (case in list(c("change_score", "morris_drm"), c("raw_score", "morris_dz"),
                      c("raw_score", "morris_drm"))) {
      e <- es_from_paired_d_single_group(0.5, 30, case[1], r_pre_post_exp = r,
                                         pre_post_to_smd = case[2])
      expect_true(is.na(e$d) && is.na(e$d_se) && is.na(e$g), info = paste(r, case[1], case[2]))
    }
  }
})

test_that("length-1 arguments are recycled, any other mismatch is an error", {
  d <- c(0.5, 0.3, -0.2)
  one <- es_from_paired_d_single_group(d, 30, "dz", r_pre_post_exp = 0.6)
  for (i in seq_along(d)) {
    ref <- es_from_paired_d_single_group(d[i], 30, "dz", r_pre_post_exp = 0.6)
    expect_equal(one$d[i], ref$d); expect_equal(one$d_se[i], ref$d_se)
    expect_equal(one$g[i], ref$g); expect_equal(one$g_se[i], ref$g_se)
  }
  # a scalar value beside vector sizes (every row has its own SE)
  sc <- es_from_paired_g_single_group(0.5, c(10, 40, 160), "raw_score")
  expect_equal(sc$g, rep(0.5, 3)); expect_true(all(diff(sc$g_se) < 0))
  two <- es_from_paired_d(0.5, 0.2, c(20, 40), c(22, 44), "raw_score", r_pre_post_exp = 0.5,
                          r_pre_post_nexp = c(0.5, 0.7))
  expect_length(two$d, 2); expect_false(anyNA(two$d_se))
  # one type per row
  ty <- es_from_paired_d_single_group(c(0.5, 0.5), 30, c("change_score", "raw_score"),
                                      r_pre_post_exp = 0.6, pre_post_to_smd = "morris_dz")
  expect_equal(ty$d, c(0.5, 0.5 / sqrt(0.8)))
  # one requested standardizer per row
  mt <- es_from_paired_d_single_group(c(0.5, 0.5), 30, "change_score", r_pre_post_exp = 0.6,
                                      pre_post_to_smd = c("morris_dz", "cooper"))
  expect_equal(mt$d, c(0.5, 0.5 * sqrt(0.8)))

  expect_error(es_from_paired_d_single_group(d, c(30, 40), "dz"),
               "es_from_paired_d_single_group\\(\\): the length of the 'n_exp' argument")
  expect_error(es_from_paired_g_single_group(d, 30, c("dz", "raw")),
               "es_from_paired_g_single_group\\(\\): the length of the 'paired_d_type' argument")
  expect_error(es_from_paired_d(d, c(0.1, 0.2), 30, 30, "dz"),
               "es_from_paired_d\\(\\): the length of the 'paired_d_nexp' argument")
  expect_error(es_from_paired_g(c(0.5, 0.3), 0.2, 30, 30, c("dz", "raw", "raw")),
               "es_from_paired_g\\(\\): the length of the 'paired_g_exp' argument")
  expect_error(es_from_paired_d_single_group(d, 30, "dz", reverse_paired_d = c(TRUE, FALSE)),
               "'reverse_paired_d' argument")
})

test_that("a group of fewer than two participants gives nothing, as with a paired t", {
  for (n in c(0, 1)) for (m in c("morris_dz", "cooper")) {
    one <- .quietly(es_from_paired_d_single_group(0.5, n, "change_score", pre_post_to_smd = m))
    expect_true(is.na(one$d) && is.na(one$d_se) && is.na(one$g), info = paste(n, m))
    g1 <- .quietly(es_from_paired_g_single_group(0.5, n, "raw_score", pre_post_to_smd = m))
    expect_true(is.na(g1$d) && is.na(g1$g), info = paste(n, m))
    two <- .quietly(es_from_paired_d(0.5, 0.2, n, 30, "raw_score", pre_post_to_smd = m))
    expect_true(is.na(two$d) && is.na(two$d_se), info = paste(n, m))
  }
  # n = 2: a d has a variance (the paired t route computes it), a g has no correction
  # J(1) to divide out
  d2 <- .quietly(es_from_paired_d_single_group(0.5, 2, "change_score",
                                               pre_post_to_smd = "morris_dz"))
  expect_equal(d2$d, 0.5); expect_false(is.na(d2$d_se)); expect_true(is.na(d2$g))
  g2 <- .quietly(es_from_paired_g_single_group(0.5, 2, "change_score",
                                               pre_post_to_smd = "morris_dz"))
  expect_true(is.na(g2$d) && is.na(g2$g))
  # the warning that says g is undefined there is the paired t route's, and it is kept
  expect_warning(es_from_paired_d_single_group(0.5, 1, "change_score"),
                 "Hedges' J correction is undefined")
  # ordinary input is silent
  expect_silent(es_from_paired_d_single_group(0.5, 30, "change_score"))
  expect_silent(es_from_paired_g(0.5, 0.2, 30, 32, "raw_score"))
})

test_that("without paired_d_type there is no estimate, and a warning asks for it", {
  # no default, whichever way the type is absent
  expect_warning(a <- es_from_paired_d_single_group(0.5, 30), "'paired_d_type' is missing")
  expect_true(is.na(a$d) && is.na(a$g) && is.na(a$d_se))
  expect_warning(b <- es_from_paired_g(0.5, 0.2, 30, 32), "'paired_d_type' is missing")
  expect_true(is.na(b$d) && is.na(b$g))
  for (lab in list(NA, NA_character_, "", " ", "not reported", "NR", "unspecified")) {
    expect_warning(e <- es_from_paired_g_single_group(0.5, 30, lab), "'change_score'.*'raw_score'")
    expect_true(is.na(e$g), info = paste0("[", lab, "]"))
  }
  # row by row: the typed row is computed, the other is not
  expect_warning(m <- es_from_paired_d_single_group(c(0.5, 0.4), 30, c(NA, "change_score"),
                                                    pre_post_to_smd = "morris_dz"))
  expect_true(is.na(m$d[1])); expect_equal(m$d[2], 0.4)

  # an unreadable label is named, and gives nothing either
  expect_warning(u <- es_from_paired_d_single_group(0.5, 30, "hedges"),
                 "Unrecognised 'paired_d_type' value\\(s\\) 'hedges'")
  expect_true(is.na(u$d))

  # nothing is said about a row that reports no within-group d or g
  expect_silent(es_from_paired_d_single_group(c(NA, NA), 30))
  expect_silent(es_from_paired_g(NA_real_, NA_real_, 30, 30))
})

test_that("the labels of paired_d_type are read through the shared vocabulary", {
  chg <- c("change_score", "Change score", "change-score", "d_z", "dz", "SD of change",
           "sd change", "paired t", "SMCC", "changement")
  raw <- c("raw_score", "Raw score", "raw", "d_rm", "d_av", "baseline SD", "follow-up SD",
           "pooled SD", "average SD", "bonett", "cooper", "scores bruts")
  expect_identical(unique(.normalise_paired_d_type(chg)), "change_score")
  expect_identical(unique(.normalise_paired_d_type(raw)), "raw_score")
  # idempotent, and no level for "not reported"
  expect_identical(.normalise_paired_d_type(.normalise_paired_d_type(c(chg, raw))),
                   .normalise_paired_d_type(c(chg, raw)))
  expect_true(all(is.na(.normalise_paired_d_type(c(NA, "", "unspecified", "NR", "typo")))))
  # every key of the table is one .label_key() can produce
  expect_identical(names(.paired_d_type_map), .label_key(names(.paired_d_type_map)))
  expect_setequal(unique(unname(.paired_d_type_map)), c("change_score", "raw_score"))
  # the same d read both ways: the 37% of the help pages at r = 0.8
  a <- es_from_paired_d_single_group(1, 50, "dz", r_pre_post_exp = 0.8)$d
  b <- es_from_paired_d_single_group(1, 50, "raw", r_pre_post_exp = 0.8)$d
  expect_equal(a / b, sqrt(0.4)); expect_equal(round(1 - a / b, 2), 0.37)
})

test_that("only the two standardizers a reported d or g allows are accepted", {
  expect_identical(es_from_paired_d_single_group(0.5, 30, "dz", pre_post_to_smd = "cooper"),
                   es_from_paired_d_single_group(0.5, 30, "dz", pre_post_to_smd = "morris_drm"))
  for (m in c("bonett", "morris_dav")) {
    expect_error(es_from_paired_d_single_group(0.5, 30, "dz", pre_post_to_smd = m),
                 "Invalid 'pre_post_to_smd' argument in es_from_paired_d_single_group")
    expect_error(es_from_paired_g_single_group(0.5, 30, "dz", pre_post_to_smd = m),
                 "es_from_paired_g_single_group")
    expect_error(es_from_paired_d(0.5, 0.2, 30, 30, "dz", pre_post_to_smd = m),
                 "es_from_paired_d\\(\\)")
    expect_error(es_from_paired_g(0.5, 0.2, 30, 30, "dz", pre_post_to_smd = m),
                 "reported d or g does not carry")
  }
  # their default is the paired t routes' own
  for (fn in c("es_from_paired_d", "es_from_paired_g", "es_from_paired_d_single_group",
               "es_from_paired_g_single_group")) {
    expect_identical(formals(get(fn))$pre_post_to_smd, "cooper", info = fn)
    # and paired_d_type has no default
    expect_true(identical(formals(get(fn))$paired_d_type, quote(expr = )), info = fn)
  }
})

test_that("smd_var reaches the routes as it reaches the paired t ones", {
  for (sv in c("borenstein", "hedges_olkin")) {
    a <- es_from_paired_g_single_group(0.62, 25, "change_score", pre_post_to_smd = "morris_dz",
                                       smd_var = sv)
    b <- es_from_paired_t_single_group(0.62 / .J(24) * 5, 25, pre_post_to_smd = "morris_dz",
                                       smd_var = sv)
    expect_equal(a$g_se, b$g_se, tolerance = 1e-14); expect_equal(a$d_se, b$d_se, tolerance = 1e-14)
  }
  # the metafor form: var(g) = 1/n + g^2 / (2n)
  ho <- es_from_paired_g_single_group(0.62, 25, "change_score", pre_post_to_smd = "morris_dz",
                                      smd_var = "hedges_olkin")
  expect_equal(ho$g_se^2, 1 / 25 + 0.62^2 / 50, tolerance = 1e-13)
})
