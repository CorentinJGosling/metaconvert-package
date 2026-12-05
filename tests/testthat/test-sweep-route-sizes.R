# Permanent sweep (lot 1 of 2.0.2, 2026-11-30): the group sizes .route_read_sizes() gives each route are those the
# route read, read on the OUTPUTS of the routes, never on a list of names. Every exported route that takes n_sample and
# a group, and the crude user route for each type entered and each measure requested, is called on one set of values
# (test-sweep-ci-crit.R's, n_controls blank so that the total of a 2x2 table comes from n_sample) under:
#   A: n_exp 40, n_nexp NA, n_sample 100   B: n_exp 40, n_nexp 60   C: n_exp 40, n_nexp NA, n_sample NA
#   D: n_exp 40, n_nexp NA, n_sample 41    D1: n_exp 40, n_nexp 1   E: n_exp NA, n_nexp NA, n_sample 100
# The outputs constrain the rule where they depend on the group: a route whose A differs from C completed the group
# when A gives B's outputs, and .route_read_sizes() must say 60 then and NA otherwise; where a group of one entered
# gives other outputs than no group (D1 != C), the route completed a group of one when D gives D1's outputs, and
# .route_read_sizes() must say 1 then and NA otherwise; n_sample alone is never read as two groups (E). A route added
# later, or a route whose completion changes, fails here until the rule says what it reads.
skip_on_cran()

.rs_vals <- function() {
  ex <- parse(test_path("test-sweep-ci-crit.R"))
  env <- new.env()
  for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(as.character(e[[2]]), ".cc_vals")) eval(e, env)
  v <- env$.cc_vals()
  v$n_controls <- NA_real_
  v
}
.rs_numlike <- function(o) names(o)[vapply(o, function(v) is.numeric(v) || is.logical(v), TRUE)]
.rs_same <- function(a, b) {
  if (!is.data.frame(a) || !is.data.frame(b)) return(NA)
  nm <- setdiff(intersect(.rs_numlike(a), .rs_numlike(b)), c("n_exp", "n_nexp", "n_sample", "n_cases", "n_controls"))
  isTRUE(all.equal(as.numeric(unlist(a[nm])), as.numeric(unlist(b[nm])), tolerance = 1e-10))
}
.rs_check <- function(run, label, type = NA_character_) {
  q <- function(e) tryCatch(suppressWarnings(suppressMessages(e)), error = function(err) NULL)
  A <- q(run(40, NA, 100)); B <- q(run(40, 60, NA)); C <- q(run(40, NA, NA)); D <- q(run(40, NA, 41))
  D1 <- q(run(40, 1, NA))
  if (!is.data.frame(A) || !"info_used" %in% names(A)) return(invisible(NULL))
  iu <- as.character(A$info_used[1])
  rrs <- function(ne, nn, ns) {
    r <- metaConvert:::.route_read_sizes(iu, ne, nn, ns, n_cases = 31, n_controls = NA, user_type_crude = type)
    r$n_nexp
  }
  if (!isTRUE(.rs_same(A, C))) {
    completes <- isTRUE(.rs_same(A, B))
    expect_identical(rrs(40, NA, 100), if (completes) 60 else NA_real_, info = paste(label, "A"))
  }
  if (!isTRUE(.rs_same(D1, C))) {
    comp1 <- isTRUE(.rs_same(D, D1))
    expect_identical(rrs(40, NA, 41), if (comp1) 1 else NA_real_, info = paste(label, "D"))
  }
  expect_true(is.na(rrs(NA, NA, 100)), info = paste(label, "E"))
}

test_that("every exported route: .route_read_sizes() gives the sizes its outputs show it read", {
  V <- .rs_vals()
  ns <- asNamespace("metaConvert")
  routes <- sort(grep("^es_from_|^es_variab_", getNamespaceExports(ns), value = TRUE))
  n_checked <- 0L
  for (fn in setdiff(routes, c("es_from_user_crude", "es_from_user_adj"))) {
    f <- get(fn, envir = ns); fm <- names(formals(f))
    if (!("n_sample" %in% fm) || !any(c("n_exp", "n_nexp") %in% fm)) next
    a <- V[intersect(names(V), fm)]
    run <- function(ne, nn, ns_) {
      b <- a; if ("n_exp" %in% fm) b$n_exp <- ne; if ("n_nexp" %in% fm) b$n_nexp <- nn; b$n_sample <- ns_
      do.call(f, b)
    }
    .rs_check(run, fn)
    n_checked <- n_checked + 1L
  }
  # the routes of the three rules are all reached
  expect_gte(n_checked, 30L)
})

test_that("a value entered by the user: .route_read_sizes() gives the sizes the user route read, by type and measure", {
  uval <- list(md = c(2, .63), d = c(.5, .21), g = c(.5, .21), r = c(.25, .1), z = c(.26, .1), rp = c(.25, .1),
               zp = c(.26, .1), or = c(2, .4), logor = c(log(2), .4), rr = c(1.6, .25), logrr = c(log(1.6), .25),
               rd = c(.15, .08), nnt = c(6.7, 3), hr = c(1.5, .2), irr = c(1.5, .2))
  for (t in names(uval)) for (m in c("md", "d", "g", "r", "z", "or", "rr", "rd", "nnt")) {
    run <- function(ne, nn, ns_) es_from_user_crude(
      user_es_original_measure_crude = t, user_es_crude = uval[[t]][1], user_se_crude = uval[[t]][2],
      user_ci_lo_crude = NA, user_ci_up_crude = NA, user_es_target_measure_crude = m,
      n_exp = ne, n_nexp = nn, n_sample = ns_, n_cases = 31, n_controls = NA, baseline_risk = .25, measure = m)
    .rs_check(run, paste(t, "under", m), type = t)
  }
})
