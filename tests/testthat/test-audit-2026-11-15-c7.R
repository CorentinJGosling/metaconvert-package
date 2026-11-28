## Audit of the diff 0e78fae..0222fd2 (2026-11-15), corrector C7: the binary and correlation routes
## (person-time counts, Pearson, Fisher's z, Spearman, phi, risk difference, proportion) and their
## pages. Every block fails on tree_0222fd2 (fix/C7/proof_pre.txt). The expected values are computed
## here by hand from the formulas of the pages or of the cited sources, never by the function under
## test. The page blocks read the roxygen of the tree under test (man/ is regenerated at the end), so
## they are skipped on an installed package.
skip_on_cran()

.c7_q <- function(expr) suppressMessages(suppressWarnings(expr))
.c7_warns <- function(expr) {
  w <- character(0)
  v <- withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  })
  list(value = v, w = w)
}
.c7_root <- function() {
  r <- tryCatch(getNamespaceInfo(asNamespace("metaConvert"), "path"), error = function(e) "")
  if (length(r) == 1L && nzchar(r) && file.exists(file.path(r, "R", "es_from_stand_COR.R"))) r else NA_character_
}
# the roxygen block documenting `object` in R/<file>, "#' " removed, one element per line
.c7_block <- function(file, object) {
  root <- .c7_root()
  if (is.na(root)) return(NULL)
  L <- readLines(file.path(root, "R", file), warn = FALSE)
  rox <- grepl("^#'", L)
  r <- rle(rox); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  for (k in which(r$values)) {
    nxt <- if (ends[k] < length(L)) L[ends[k] + 1L] else ""
    if (grepl(paste0("^", object, "\\s*<-\\s*function"), nxt))
      return(sub("^#' ?", "", L[starts[k]:ends[k]]))
  }
  NULL
}
.c7_flat <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))
# the section of a block from the line starting with `from` to the next "## " heading or tag
.c7_section <- function(block, from) {
  i <- grep(from, block, fixed = TRUE)[1]
  if (is.na(i)) return(character(0))
  j <- which(grepl("^(## |@)", block) & seq_along(block) > i)[1]
  block[i:(if (is.na(j)) length(block) else j - 1L)]
}
# every \deqn{...} or \deqn{...}{...} of a text, with the position of its braces read by counting them
.c7_deqns <- function(txt) {
  out <- list()
  starts <- gregexpr("\\deqn{", txt, fixed = TRUE)[[1]]
  if (starts[1] < 0) return(out)
  close_of <- function(s, open) {
    depth <- 0L
    for (p in open:nchar(s)) {
      ch <- substr(s, p, p)
      if (ch == "{" && substr(s, p - 1L, p - 1L) != "\\") depth <- depth + 1L
      if (ch == "}" && substr(s, p - 1L, p - 1L) != "\\") { depth <- depth - 1L; if (depth == 0L) return(p) }
    }
    NA_integer_
  }
  for (s0 in starts) {
    o1 <- s0 + 5L; c1 <- close_of(txt, o1)
    second <- substr(txt, c1 + 1L, c1 + 1L) == "{"
    c2 <- if (second) close_of(txt, c1 + 1L) else c1
    out[[length(out) + 1L]] <- list(latex = substr(txt, o1 + 1L, c1 - 1L), second = second,
                                    full = substr(txt, s0, c2))
  }
  out
}
# the plain-text help (help() in a terminal, Rd2txt) of one \deqn
.c7_text_help <- function(deqn) {
  rd <- tempfile(fileext = ".Rd"); out <- tempfile()
  writeLines(c("\\name{x}", "\\alias{x}", "\\title{x}", "\\description{x}", "\\details{", deqn, "}"), rd)
  tools::Rd2txt(rd, out = out, options = list(underline_titles = FALSE, width = 300))
  paste(readLines(out, warn = FALSE), collapse = "\n")
}

test_that("jC-03: an infinite count gives no incidence rate ratio, rate difference or NNT", {
  cols <- c("logirr", "logirr_se", "logirr_ci_lo", "logirr_ci_up", "rd", "rd_se", "nnt", "nnt_se")
  for (cc in list(c(Inf, 15), c(15, Inf), c(-Inf, 15))) {
    x <- .c7_q(es_from_cases_time(n_cases_exp = cc[1], n_cases_nexp = cc[2], time_exp = 100, time_nexp = 120))
    expect_true(all(is.na(unlist(x[1, cols]))), info = paste(cc, collapse = " / "))
  }
  # a finite row beside it keeps its values (Poisson rates, the sample-derived rate difference)
  x <- .c7_q(es_from_cases_time(n_cases_exp = c(Inf, 241), n_cases_nexp = c(15, 554),
                                time_exp = c(100, 12.764), time_nexp = c(120, 19.743)))
  expect_true(is.na(x$logirr[1]) && is.na(x$rd[1]) && is.na(x$nnt[1]))
  expect_equal(x$logirr[2], log((241 / 12.764) / (554 / 19.743)), tolerance = 1e-12)
  expect_equal(x$logirr_se[2], sqrt(1 / 241 + 1 / 554), tolerance = 1e-12)
  rd2 <- 554 / 19.743 - 241 / 12.764
  expect_equal(x$rd[2], rd2, tolerance = 1e-12)
  expect_equal(x$rd_se[2], sqrt(241 / 12.764^2 + 554 / 19.743^2), tolerance = 1e-12)
  expect_equal(x$nnt[2], 1 / rd2, tolerance = 1e-12)
  # through convert_df(correct_inputs = FALSE), which keeps the flagged value: no estimate (an
  # incidence rate ratio of Inf beside an SE of 0.258, and an NNT of 0, before)
  d <- data.frame(study_id = c("a", "b"), n_cases_exp = c(Inf, 241), n_cases_nexp = c(15, 554),
                  time_exp = c(100, 12.764), time_nexp = c(120, 19.743))
  for (m in c("irr", "nnt")) {
    s <- .c7_q(summary(.c7_q(convert_df(d, measure = m, correct_inputs = FALSE, verbose = FALSE))))
    expect_true(is.na(s$es_crude[1]), info = m)
    expect_true(is.finite(s$es_crude[2]), info = m)
  }
  # the sister found by the non-finite sweep (fix/C7/04_nonfinite_sweep_c7.R): an interval of a risk
  # difference that gives no standard error (an infinite bound, two equal bounds) leaves no NNT, as a
  # missing bound does; an ordinary interval keeps it, nnt = 1 / rd and nnt_se = rd_se / rd^2 by hand
  na_bound <- es_from_rd_ci(rd = 0.15, rd_ci_lo = NA, rd_ci_up = 0.25)
  expect_true(is.na(na_bound$nnt))
  for (b in list(c(Inf, 0.25), c(0.05, Inf), c(0.15, 0.15))) {
    x <- .c7_q(es_from_rd_ci(rd = 0.15, rd_ci_lo = b[1], rd_ci_up = b[2]))
    expect_true(all(is.na(c(x$nnt, x$nnt_se, x$rd_se))), info = paste(b, collapse = " "))
  }
  x <- es_from_rd_ci(rd = 0.15, rd_ci_lo = 0.05, rd_ci_up = 0.25)
  se <- 0.2 / (2 * qnorm(0.975))
  expect_equal(x$nnt, 1 / 0.15, tolerance = 1e-12)
  expect_equal(x$nnt_se, se / 0.15^2, tolerance = 1e-12)
})

test_that("jF-03: the page gives the standard error of Fisher's z that es_from_spearman_rho() returns", {
  b <- .c7_block("es_from_spearman_COR.R", "es_from_spearman_rho")
  skip_if(is.null(b), "sources of the package not available")
  txt <- .c7_flat(b)
  expect_false(grepl("Fisher's z uses the variance", txt, fixed = TRUE))
  plain <- "z_se = (pi/3) cos(pi/6 r_s) (1 - r_s^2)/(1 - r_p^2) sqrt((1 + r_s^2/2)/(n - 3))"
  expect_true(grepl(plain, txt, fixed = TRUE))
  # the formula of the page, by hand: Bonett and Wright's variance of the Fisher z of r_s, carried by
  # the delta method to the z of r_p = 2 sin(pi r_s / 6)
  for (rs in c(0.1, 0.55, 0.8)) for (n in c(20, 100)) {
    rp <- 2 * sin(pi / 6 * rs)
    zse <- (pi / 3) * cos(pi / 6 * rs) * (1 - rs^2) / (1 - rp^2) * sqrt((1 + rs^2 / 2) / (n - 3))
    x <- es_from_spearman_rho(spearman_r = rs, n_sample = n)
    expect_equal(x$z_se, zse, tolerance = 1e-10)
    # the variance the page printed alone is not the one returned
    expect_gt(abs(x$z_se - sqrt((1 + rs^2 / 2) / (n - 3))), 1e-4)
    # under mathur with unit_type = "sd", d_se = |u| z_se / sqrt(1 - r_p^2), the square of z_se in
    # place of 1 / (n - 3), as the page says
    m <- .c7_q(es_from_spearman_rho(spearman_r = rs, n_sample = n, cor_to_smd = "mathur",
                                    unit_increase_iv = 1, unit_type = "sd"))
    expect_equal(m$d_se, zse / sqrt(1 - rp^2), tolerance = 1e-10)
  }
  expect_true(grepl("replaced by the square of `z_se` above", txt, fixed = TRUE))
})

test_that("jF-04: the formulas of the risk difference and proportion pages read in the plain-text help", {
  for (pg in list(c("es_from_stand_RD.R", "es_from_rd_pval"),
                  c("es_from_PROP.R", "es_from_prop_single_group"))) {
    b <- .c7_block(pg[1], pg[2])
    skip_if(is.null(b), "sources of the package not available")
    dq <- .c7_deqns(paste(b, collapse = "\n"))
    with_left <- Filter(function(d) grepl("\\left", d$latex, fixed = TRUE), dq)
    expect_true(length(with_left) >= 1L, info = pg[2])
    for (d in with_left) {
      expect_true(d$second, info = pg[2])
      h <- .c7_text_help(d$full)
      expect_false(grepl("<=ft", h, fixed = TRUE), info = pg[2])
      expect_false(grepl("\\left", h, fixed = TRUE), info = pg[2])
    }
  }
  # the plain text says what the functions compute (checked by hand on one row each)
  b <- .c7_flat(.c7_block("es_from_stand_RD.R", "es_from_rd_pval"))
  expect_true(grepl("{rd_se = abs(rd / qnorm(rd_pval / 2, lower.tail = FALSE))}", b, fixed = TRUE))
  expect_equal(es_from_rd_pval(rd = 0.15, rd_pval = 0.01)$rd_se,
               abs(0.15 / qnorm(0.01 / 2, lower.tail = FALSE)), tolerance = 1e-12)
  b <- .c7_flat(.c7_block("es_from_PROP.R", "es_from_prop_single_group"))
  expect_true(grepl("{FT = (asin(sqrt(x/(n + 1))) + asin(sqrt((x + 1)/(n + 1))))/2}", b, fixed = TRUE))
  x <- 30; n <- 100
  expect_equal(es_from_prop_single_group(prop = 0.30, n_sample = 100, prop_to_es = "freeman_tukey")$prop,
               (asin(sqrt(x / (n + 1))) + asin(sqrt((x + 1) / (n + 1)))) / 2, tolerance = 1e-12)
  # no \deqn of the eight files of the binary and correlation routes uses \left without a plain text
  root <- .c7_root()
  for (f in c("es_from_PHI_CHISQ.R", "es_from_stand_IRR.R", "es_from_stand_COR.R", "es_from_spearman_COR.R",
              "es_from_point_biserial_COR.R", "es_from_stand_RD.R", "es_from_PROP.R", "es_from_2x2.R")) {
    L <- sub("^#' ?", "", grep("^#'", readLines(file.path(root, "R", f), warn = FALSE), value = TRUE))
    for (d in .c7_deqns(paste(L, collapse = "\n")))
      if (grepl("\\left", d$latex, fixed = TRUE)) expect_true(d$second, info = paste(f, d$latex))
  }
})

test_that("jF-06: the page says that cooper and mathur give the same d but not the same standard error", {
  b <- .c7_block("es_from_stand_COR.R", "es_from_pearson_r")
  skip_if(is.null(b), "sources of the package not available")
  sec <- .c7_flat(.c7_section(b, "## `cor_to_smd = \"cooper\"`"))
  expect_false(grepl("It equals the result of", sec, fixed = TRUE))
  expect_true(grepl("Its d equals that of `\"mathur\"` only with `unit_type = \"sd\"` and `unit_increase_iv = 2`",
                    sec, fixed = TRUE))
  expect_true(grepl("standard errors then differ", sec, fixed = TRUE))
  # the two standard errors by hand, from the formulas of the page: cooper 2 / sqrt((1 - r^2)(n - 1)),
  # mathur at unit_type = "sd", unit_increase_iv = 2: 2 / sqrt((1 - r^2)(n - 3))
  for (n in c(10, 20, 214)) {
    r <- 0.51
    a <- es_from_pearson_r(pearson_r = r, n_sample = n, cor_to_smd = "cooper")
    m <- es_from_pearson_r(pearson_r = r, n_sample = n, cor_to_smd = "mathur", unit_type = "sd",
                           unit_increase_iv = 2)
    expect_equal(a$d, 2 * r / sqrt(1 - r^2), tolerance = 1e-10)
    expect_equal(m$d, a$d, tolerance = 1e-10)
    expect_equal(a$d_se, 2 / sqrt((1 - r^2) * (n - 1)), tolerance = 1e-10)
    expect_equal(m$d_se, 2 / sqrt((1 - r^2) * (n - 3)), tolerance = 1e-10)
  }
})

test_that("jF-10: the phi page reads a phi as a Pearson correlation only when a margin is missing", {
  b <- .c7_block("es_from_PHI_CHISQ.R", "es_from_phi")
  skip_if(is.null(b), "sources of the package not available")
  txt <- .c7_flat(b)
  expect_false(grepl("When the table cannot be rebuilt, for example without", txt, fixed = TRUE))
  # re-pinned in the broad audit of 59f8bb0 (hF-01, I-1): any member of each pair with the total
  # rebuilds the table, so the page names what is missing rather than n_cases and n_exp
  expect_true(grepl("The table cannot be rebuilt without one group size, one of `n_cases` and `n_controls`, and the total of the table",
                    txt, fixed = TRUE))
  expect_true(grepl("a phi coefficient outside the range they allow describes no table and gives no effect size",
                    txt, fixed = TRUE))
  # what the page says, checked: with n_sample 100, n_exp 50 and n_cases 10 the phi coefficient lies
  # between -1/3 and 1/3 (sqrt(p_min (1 - p_max) / ((1 - p_min) p_max)) = sqrt(0.1 x 0.5 / (0.9 x 0.5)))
  for (ph in c(0.6, -0.6)) {
    x <- .c7_q(es_from_phi(phi = ph, n_sample = 100, n_cases = 10, n_exp = 50))
    expect_true(all(is.na(c(x$r, x$d, x$g, x$logor, x$logrr, x$rd))), info = ph)
  }
  x <- .c7_q(es_from_phi(phi = 0.2, n_sample = 100, n_cases = 10, n_exp = 50))
  expect_true(is.finite(x$logor) && is.finite(x$d))
  # without n_cases, the Pearson reading: r = phi, r_se = (1 - r^2) / sqrt(n - 1), z_se = 1 / sqrt(n - 3)
  x <- .c7_q(es_from_phi(phi = 0.6, n_sample = 100, n_exp = 50))
  expect_equal(x$r, 0.6)
  expect_equal(x$r_se, (1 - 0.36) / sqrt(99), tolerance = 1e-12)
  expect_equal(x$z_se, 1 / sqrt(97), tolerance = 1e-12)
})

test_that("jH-08 (QJ15): n_sample is the second argument of es_from_pearson_r(), and an unread sd_iv is said", {
  expect_identical(names(formals(es_from_pearson_r)),
                   c("pearson_r", "n_sample", "n_exp", "n_nexp", "cor_to_smd", "sd_iv", "unit_increase_iv",
                     "unit_type", "reverse_pearson_r"))
  # the order of es_from_spearman_rho() and es_from_fisher_z() for their first two arguments
  expect_identical(names(formals(es_from_spearman_rho))[1:2], c("spearman_r", "n_sample"))
  expect_identical(names(formals(es_from_fisher_z))[1:2], c("fisher_z", "n_sample"))
  # the call of the finding, by position: the sample sizes are read as such, without a warning
  r <- c(0.60, 0.72, 0.81); n <- c(50, 80, 120)
  out <- .c7_warns(es_from_pearson_r(r, n))
  expect_length(out$w, 0)
  expect_equal(out$value$z, atanh(r), tolerance = 1e-12)
  expect_equal(out$value$z_se, 1 / sqrt(n - 3), tolerance = 1e-12)
  expect_equal(out$value$r_se, (1 - r^2) / sqrt(n - 1), tolerance = 1e-12)
  # sd_iv given under the default formula: a warning that names it, and the same output as without it
  ref <- es_from_pearson_r(pearson_r = c(0.6, 0.7), n_sample = 50)
  out <- .c7_warns(es_from_pearson_r(pearson_r = c(0.6, 0.7), n_sample = 50, sd_iv = 2))
  expect_length(out$w, 1)
  expect_match(out$w, "'sd_iv' is read only under cor_to_smd = \"mathur\"", fixed = TRUE)
  expect_match(out$w, "rows 1, 2", fixed = TRUE)
  expect_equal(out$value[, c("d", "d_se", "r_se", "z_se")], ref[, c("d", "d_se", "r_se", "z_se")])
  # unit_increase_iv alone under cooper, and nothing on a row without a correlation
  out <- .c7_warns(es_from_pearson_r(pearson_r = c(NA, 0.3), n_sample = 50, cor_to_smd = "cooper",
                                     unit_increase_iv = c(1, NA)))
  expect_length(out$w, 0)
  out <- .c7_warns(es_from_pearson_r(pearson_r = 0.3, n_sample = 50, cor_to_smd = "cooper", unit_increase_iv = 1))
  expect_match(out$w, "'unit_increase_iv' is read only under", fixed = TRUE)
  # under mathur both are read, without a warning: d = r u / (sd_iv sqrt(1 - r^2)) by hand
  out <- .c7_warns(es_from_pearson_r(pearson_r = 0.6, n_sample = 50, sd_iv = 2, unit_increase_iv = 1,
                                     cor_to_smd = "mathur"))
  expect_length(out$w, 0)
  expect_equal(out$value$d, 0.6 * 1 / (2 * sqrt(1 - 0.36)), tolerance = 1e-12)
  # the two sibling routes reach the same warning
  expect_match(.c7_warns(es_from_fisher_z(fisher_z = 0.3, n_sample = 50, sd_iv = 2))$w,
               "'sd_iv' is read only under", fixed = TRUE)
  expect_match(.c7_warns(es_from_spearman_rho(spearman_r = 0.3, n_sample = 50, sd_iv = 2))$w,
               "'sd_iv' is read only under", fixed = TRUE)
  # through convert_df(): the warning names the rows of the data, and the estimates do not change
  d <- data.frame(study_id = c("a", "b", "c"), pearson_r = c(0.3, 0.4, NA), fisher_z = c(NA, NA, 0.2),
                  n_sample = c(100, 80, 60), sd_iv = c(2, NA, 3))
  out <- .c7_warns(convert_df(d, measure = "d", verbose = FALSE))
  hit <- grep("is read only under cor_to_smd", out$w, value = TRUE)
  expect_true(any(grepl("given on row 1 is not used", hit, fixed = TRUE)))
  expect_true(any(grepl("given on row 3 is not used", hit, fixed = TRUE)))
  s <- .c7_q(summary(out$value))
  d0 <- d; d0$sd_iv <- NULL
  s0 <- .c7_q(summary(.c7_q(convert_df(d0, measure = "d", verbose = FALSE))))
  expect_equal(s$es_crude, s0$es_crude)
  expect_equal(s$se_crude, s0$se_crude)
})

test_that("jE-08: the Fisher's z and proportion pages cite each work they list", {
  b <- .c7_block("es_from_stand_COR.R", "es_from_fisher_z")
  skip_if(is.null(b), "sources of the package not available")
  expect_false(any(grepl("^@references", b)))
  b <- .c7_block("es_from_PROP.R", "es_from_prop_single_group")
  txt <- .c7_flat(b)
  expect_false(grepl("Miller", txt, fixed = TRUE))
  # Barendregt et al. (2013) stays: the table of the page cites it for the double arcsine
  expect_true(grepl("(Barendregt et al., 2013)", txt, fixed = TRUE))
  expect_true(grepl("Barendregt, J. J.", txt, fixed = TRUE))
  b <- .c7_block("es_from_PROP.R", "es_from_prop_single_group_counts")
  expect_false(any(grepl("^@references", b)))
  expect_false(grepl("Barendregt", .c7_flat(b), fixed = TRUE))
})
