## Parity sweep over the three reliability routes and their flags.
##
## Every defect found in the psychometric functions during the 2026-09 audits was
## the same shape: a fix applied on one of alpha / ICC / omega and not on its
## siblings (a reported CI handed back on the ICC route only, a near-perfect check
## for alpha and ICC but not omega, a scale gate in compute_sem() with no twin at
## Tier-1). Each route passed its own tests. This file asks the question those
## tests did not: does the same input get the same treatment on all three?
##
## Two halves. (A) calls the three routes with the same inputs and asserts the
## same output shape, the same SE-source regimes and the same interval handling.
## (B) runs one example per flag family through convert_df() for each measure and
## asserts the flag fires on all three. Deliberate asymmetries are listed
## explicitly at the top of each half, so a new one has to be added here on
## purpose rather than slipping in.

# Long-running file: run locally and by checks.R, which set NOT_CRAN = "true", and skipped on CRAN to
# keep the check time reasonable (the maintainer's answer to point 7 of the change-d batch, 2026-12-01).
skip_on_cran()

.q <- function(expr) suppressMessages(suppressWarnings(expr))

# The three routes, addressed uniformly. `k` is n_items for alpha / omega and
# n_measurements for the ICC. `coef` is the INPUT column, `out` the OUTPUT prefix:
# the alpha route reads `cronbach_alpha` and writes `alpha`, `alpha_se`, ... (the
# measure name), where the ICC and omega routes use one name in and out. A known
# asymmetry, carried here rather than hidden by it.
.rel_routes <- list(
  alpha = list(coef = "cronbach_alpha", out = "alpha", k = "n_items",
               fn = function(x, se, lo, up, n, k, scale, src) {
                 args <- list(cronbach_alpha = x, alpha_to_es = scale)
                 if (!is.null(se)) args$cronbach_alpha_se <- se
                 if (!is.null(lo)) { args$cronbach_alpha_ci_lo <- lo; args$cronbach_alpha_ci_up <- up }
                 if (!is.null(n))  { args$n_sample <- n; args$n_items <- k }
                 if (!is.null(src)) args$alpha_se_source <- src
                 do.call(es_from_cronbach_alpha, args)
               }),
  icc   = list(coef = "icc", out = "icc", k = "n_measurements",
               fn = function(x, se, lo, up, n, k, scale, src) {
                 args <- list(icc = x, icc_to_es = scale, icc_type = "consistency")
                 if (!is.null(se)) args$icc_se <- se
                 if (!is.null(lo)) { args$icc_ci_lo <- lo; args$icc_ci_up <- up }
                 if (!is.null(n))  { args$n_sample <- n; args$n_measurements <- k }
                 do.call(es_from_icc, args)
               }),
  omega = list(coef = "omega", out = "omega", k = "n_items",
               fn = function(x, se, lo, up, n, k, scale, src) {
                 args <- list(omega = x, omega_to_es = scale)
                 if (!is.null(se)) args$omega_se <- se
                 if (!is.null(lo)) { args$omega_ci_lo <- lo; args$omega_ci_up <- up }
                 if (!is.null(n))  { args$n_sample <- n; args$n_items <- k }
                 if (!is.null(src)) args$omega_se_source <- src
                 do.call(es_from_omega, args)
               })
)
.call_route <- function(m, x = 0.85, se = NULL, lo = NULL, up = NULL, n = NULL, k = 10,
                        scale = "raw", src = NULL) {
  .q(.rel_routes[[m]]$fn(x, se, lo, up, n, k, scale, src))
}
.pick <- function(e, m, what) e[[paste0(.rel_routes[[m]]$out, what)]]

# ------------------------------------------------------------------ (A) routes
#
# Deliberate asymmetries in this half:
#   * omega's closed-form SE is opt-in (omega_se_source = "closed_form"); alpha's is
#     the default; the ICC has no switch. Asserted as such.
#   * hakstian_whalen exists for alpha and omega only (there is no HW transform of
#     an ICC in the literature). Its interval handling is compared on those two.
#   * fisher_tf exists for the ICC only (lot 3, 2026-09-28): Fisher's normalising
#     transformation is a property of an intraclass correlation over k measurements,
#     and its variance needs that k for the estimate itself; alpha and omega keep the
#     Bonett / HW scales. Pinned in A5.
test_that("A1: the three routes return the same output shape", {
  for (m in names(.rel_routes)) {
    e <- .call_route(m, se = 0.02, n = 100)
    cf <- .rel_routes[[m]]$out
    want <- c(cf, paste0(cf, c("_se", "_ci_lo", "_ci_up", "_se_source")), "n_sample",
              .rel_routes[[m]]$k, "info_used")
    expect_true(all(want %in% names(e)), label = paste(m, "has", paste(want, collapse = ", ")))
    expect_equal(nrow(e), 1L)
    expect_type(.pick(e, m, "_se_source"), "character")
  }
})

test_that("A2: the same input lands in the same SE-source regime on all three routes", {
  regime <- function(m, ...) .pick(.call_route(m, ...), m, "_se_source")
  for (m in names(.rel_routes)) {
    expect_equal(regime(m, se = 0.02), "reported_se", label = paste(m, "reported_se"))
    expect_equal(regime(m, lo = 0.74, up = 0.92), "reported_ci", label = paste(m, "reported_ci"))
    expect_equal(regime(m, se = 0.02, lo = 0.74, up = 0.92), "reported_se",
                 label = paste(m, "SE outranks CI"))
    expect_true(is.na(regime(m)), label = paste(m, "nothing -> NA"))
    # a CI that does not contain the estimate is refused as an SE source everywhere
    r <- regime(m, lo = 0.90, up = 0.95)
    expect_true(is.na(r) || identical(r, "closed_form"), label = paste(m, "non-containing CI refused"))
  }
  # the closed form: alpha by default, ICC always, omega on request only
  expect_equal(regime("alpha", n = 100), "closed_form")
  expect_equal(regime("icc",   n = 100), "closed_form")
  expect_true(is.na(regime("omega", n = 100)))
  expect_equal(regime("omega", n = 100, src = "closed_form"), "closed_form")
  expect_true(is.na(regime("alpha", n = 100, src = "reported")))
})

test_that("A3: a reported interval is handed back at its own bounds on every route and scale", {
  for (m in names(.rel_routes)) {
    e <- .call_route(m, lo = 0.74, up = 0.92, scale = "raw")
    expect_equal(c(.pick(e, m, "_ci_lo"), .pick(e, m, "_ci_up")), c(0.74, 0.92), label = paste(m, "raw"))
    expect_equal(.pick(e, m, "_se"), (0.92 - 0.74) / (2 * qnorm(0.975)), label = paste(m, "raw se"))
    b <- .call_route(m, lo = 0.74, up = 0.92, scale = "bonett")
    expect_equal(c(.pick(b, m, "_ci_lo"), .pick(b, m, "_ci_up")), c(log(1 - 0.92), log(1 - 0.74)),
                 label = paste(m, "bonett swapped"))
    expect_equal(.pick(b, m, "_ci_up") - .pick(b, m, "_ci_lo"), 2 * qnorm(0.975) * .pick(b, m, "_se"),
                 tolerance = 1e-12, label = paste(m, "bonett width = 2 z se"))
    # a transposed interval is the same interval
    t <- .call_route(m, lo = 0.92, up = 0.74, scale = "raw")
    expect_equal(c(.pick(t, m, "_ci_lo"), .pick(t, m, "_ci_up")), c(0.74, 0.92), label = paste(m, "transposed"))
    # a reported SE beside a reported CI: the SE is the weight, the CI still comes back
    both <- .call_route(m, se = 0.03, lo = 0.74, up = 0.92, scale = "raw")
    expect_equal(.pick(both, m, "_se"), 0.03, label = paste(m, "SE kept"))
    expect_equal(c(.pick(both, m, "_ci_lo"), .pick(both, m, "_ci_up")), c(0.74, 0.92), label = paste(m, "CI kept"))
    # with an SE only, the Wald interval is rebuilt about the estimate
    w <- .call_route(m, se = 0.02, scale = "raw")
    expect_equal(c(.pick(w, m, "_ci_lo"), .pick(w, m, "_ci_up")), 0.85 + c(-1, 1) * qnorm(0.975) * 0.02,
                 label = paste(m, "Wald"))
  }
  for (m in c("alpha", "omega")) {
    h <- .call_route(m, lo = 0.74, up = 0.92, scale = "hakstian_whalen")
    expect_equal(c(.pick(h, m, "_ci_lo"), .pick(h, m, "_ci_up")), 1 - (1 - c(0.74, 0.92))^(1/3),
                 label = paste(m, "HW not swapped"))
  }
})

test_that("A4: the same point estimate, delta map and guards on every route", {
  for (m in names(.rel_routes)) {
    expect_equal(.pick(.call_route(m, scale = "raw"), m, ""), 0.85, label = m)
    expect_equal(.pick(.call_route(m, scale = "bonett"), m, ""), log(1 - 0.85), label = m)
    expect_equal(.pick(.call_route(m, se = 0.02, scale = "bonett"), m, "_se"), 0.02 / (1 - 0.85),
                 tolerance = 1e-12, label = paste(m, "bonett delta"))
    expect_equal(.pick(.call_route(m, se = 0.02, scale = "raw"), m, "_se"), 0.02, label = paste(m, "raw se"))
    # a non-positive SE is not an SE
    expect_true(is.na(.pick(.call_route(m, se = -0.02), m, "_se")), label = paste(m, "se < 0"))
    expect_true(is.na(.pick(.call_route(m, se = 0), m, "_se")), label = paste(m, "se = 0"))
    # a coefficient of exactly 1 has no Bonett transform on any route
    expect_true(is.na(.pick(.call_route(m, x = 1, se = 0.02, scale = "bonett"), m, "")), label = paste(m, "x = 1"))
    # a CI bound of 1 is unusable on the Bonett scale everywhere
    expect_true(is.na(.pick(.call_route(m, lo = 0.74, up = 1, scale = "bonett"), m, "_se")),
                label = paste(m, "bound = 1"))
  }
})

test_that("A5: the Fisher scale is an ICC scale only (a pinned asymmetry)", {
  e <- .call_route("icc", n = 100, k = 2, scale = "fisher_tf")
  expect_equal(e$icc, atanh(0.85), tolerance = 1e-14)
  # the helper calls a consistency ICC: since 2026-11-02 (audit D-08) its closed form on
  # this scale is the exact variance of ln(F)/2 (re-pinned from sqrt((1/99 + 1/100)/2))
  expect_equal(e$icc_se, sqrt((trigamma(99 / 2) + trigamma(99 / 2)) / 4), tolerance = 1e-14)
  expect_error(es_from_cronbach_alpha(0.85, n_sample = 100, n_items = 10, alpha_to_es = "fisher_tf"),
               "alpha_to_es")
  expect_error(es_from_omega(0.85, omega_se = 0.02, omega_to_es = "fisher_tf"), "omega_to_es")
})

# ------------------------------------------------------------------ (B) flags
#
# One example per family, run through convert_df() for each measure. Deliberate
# asymmetry: a negative omega is [INVALID] (omega is a square over itself plus a
# sum of variances, structurally >= 0; V11 bounds it at [0, 1]) where a negative
# alpha or ICC is [UNUSUAL] (both can be negative). Everything else must match.
.rel_df <- function(m, coef, n = 100, k = 5) {
  d <- data.frame(study_id = paste0("S", seq_along(coef)), n_sample = n)
  d[[.rel_routes[[m]]$coef]] <- coef
  d[[.rel_routes[[m]]$k]] <- k
  d
}
.rel_flags <- function(d, m, ...) {
  as.data.frame(.q(summary(.q(convert_df(d, measure = m, verbose = FALSE, ...)), flags = TRUE)))$flags_crude
}
.with_se <- function(d, m, se) { d[[paste0(.rel_routes[[m]]$coef, "_se")]] <- se; d }
.with_ci <- function(d, m, lo, up) {
  d[[paste0(.rel_routes[[m]]$coef, "_ci_lo")]] <- lo
  d[[paste0(.rel_routes[[m]]$coef, "_ci_up")]] <- up
  d
}

test_that("B: every reliability flag family fires on alpha, ICC and omega alike", {
  families <- list(
    out_of_range = list(rows = 1, test = function(m) .with_se(.rel_df(m, c(1.2, 0.8)), m, 0.02),
                        hit = "Out-of-range"),
    se_ceiling   = list(rows = 1, test = function(m) .with_se(.rel_df(m, c(0.9, 0.9), n = 500), m, c(0.2, 0.005)),
                        hit = "above the ceiling"),
    # V60, the floor twin of V47 (audit 2026-09-27)
    se_floor     = list(rows = 1, test = function(m) .with_se(.rel_df(m, c(0.85, 0.8), n = 200), m, c(0.002, 0.03)),
                        hit = "narrower than the sample size"),
    near_perfect = list(rows = 1, test = function(m) .with_se(.rel_df(m, c(0.995, 0.8)), m, 0.01),
                        hit = "Near-perfect"),
    # V46 on all three (audit 2026-09-27, A-11): a row that leaves the pool for want of
    # an SE says so, whether omega has no reported SE or alpha / the ICC lack the n of
    # their closed form
    silent_drop  = list(rows = 1, test = function(m) .with_se(.rel_df(m, c(0.85, 0.8), n = c(NA, 100)), m, c(NA, 0.02)),
                        hit = "reported without a standard error or confidence interval"),
    outside_ci   = list(rows = 1, test = function(m) .with_ci(.rel_df(m, c(0.85, 0.8)), m, c(0.90, 0.7), c(0.95, 0.9)),
                        hit = "outside"),
    induction    = list(rows = 1:2, test = function(m) .with_se(.rel_df(m, c(0.873, 0.873, 0.81), n = c(120, 120, 90)), m, 0.02),
                        hit = "induct|identical|same"),
    count_const  = list(rows = 4, test = function(m) .with_se(.rel_df(m, c(0.85, 0.86, 0.84, 0.83), k = c(10, 10, 10, 3)), m, 0.02),
                        hit = "n_items|n_measurements")
  )
  for (f in names(families)) for (m in names(.rel_routes)) {
    fl <- .rel_flags(families[[f]]$test(m), m)
    rows <- families[[f]]$rows
    expect_true(any(grepl(families[[f]]$hit, fl[rows], ignore.case = TRUE)),
                label = paste0(f, " fires on ", m))
    expect_false(any(grepl(families[[f]]$hit, fl[-rows], ignore.case = TRUE)),
                 label = paste0(f, " stays silent on the clean rows for ", m))
  }
  # the one deliberate asymmetry, pinned so it cannot drift silently
  neg <- function(m) .rel_flags(.with_se(.rel_df(m, c(-0.2, 0.8)), m, 0.02), m)[1]
  expect_true(grepl("[UNUSUAL]", neg("alpha"), fixed = TRUE))
  expect_true(grepl("[UNUSUAL]", neg("icc"), fixed = TRUE))
  expect_true(grepl("[INVALID]", neg("omega"), fixed = TRUE))
})

test_that("B2: the estimand-mixing flags exist for all three (V45 alpha_type, V43 icc_type, V38 omega_type)", {
  a <- .with_se(.rel_df("alpha", c(0.85, 0.80)), "alpha", 0.02); a$alpha_type <- c("covariance", "correlation")
  i <- .with_se(.rel_df("icc", c(0.85, 0.80)), "icc", 0.02); i$icc_type <- c("agreement", "consistency")
  o <- .with_se(.rel_df("omega", c(0.85, 0.80)), "omega", 0.02); o$omega_type <- c("total", "hierarchical")
  expect_true(all(grepl("mix", .rel_flags(a, "alpha"), ignore.case = TRUE)))
  expect_true(all(grepl("mix", .rel_flags(i, "icc"), ignore.case = TRUE)))
  expect_true(all(grepl("mix", .rel_flags(o, "omega"), ignore.case = TRUE)))
})

test_that("B3: the observed-vs-latent (polychoric) mix is flagged for alpha and omega; the ICC has no such axis", {
  # alpha: alpha_type = 'polychoric' is ordinal alpha (V45); omega: omega_matrix (V54).
  a <- .with_se(.rel_df("alpha", c(0.85, 0.80)), "alpha", 0.02); a$alpha_type <- c("covariance", "polychoric")
  o <- .with_se(.rel_df("omega", c(0.85, 0.80)), "omega", 0.02); o$omega_matrix <- c("pearson", "polychoric")
  expect_true(all(grepl("latent responses", .rel_flags(a, "alpha"), fixed = TRUE)))
  expect_true(all(grepl("latent responses", .rel_flags(o, "omega"), fixed = TRUE)))
  # Deliberate asymmetry: a test-retest or inter-rater ICC is computed on the observed
  # scores, and no primary literature reports a "polychoric ICC" to mix it with, so the
  # ICC route has no matrix column and no counterpart flag. Pinned so that adding one is
  # a decision rather than drift.
  expect_false("icc_matrix" %in% names(data_extraction_sheet(measure = "icc")))
})

test_that("B4: an unreadable type label is named on all three (V61 alpha_type / omega_type, V49 icc_type)", {
  # lot 3 (2026-09-28, A2). convert_df() normalises the label columns with warn = FALSE,
  # so before V61 an unreadable alpha_type or omega_type became "unspecified" with
  # nothing said, where an unreadable icc_type raised V49 -- the same shape of gap the
  # rest of this file exists to find.
  cases <- list(alpha = c("alpha_type", "covarinace", "covariance"),
                icc   = c("icc_type", "agreemnt", "consistency"),
                omega = c("omega_type", "hierarchcal", "total"))
  for (m in names(cases)) {
    d <- .with_se(.rel_df(m, c(0.85, 0.80)), m, 0.02)
    d[[cases[[m]][1]]] <- cases[[m]][2:3]
    fl <- .rel_flags(d, m)
    expect_match(fl[1], paste0("[UNUSUAL] Unrecognised '", cases[[m]][1], "' value '",
                               cases[[m]][2], "'"), fixed = TRUE, label = m)
    expect_false(grepl("Unrecognised", fl[2], fixed = TRUE), label = m)
    # a cell saying the value was not reported is a blank on all three, never a flag
    d[[cases[[m]][1]]] <- c("non precise", "not reported")
    expect_false(any(grepl("Unrecognised", .rel_flags(d, m), fixed = TRUE)),
                 label = paste(m, "not-reported cells"))
  }
})
