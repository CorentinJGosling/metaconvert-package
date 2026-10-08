# AUDIT-2026-09-07, fix plan item 3: the odds-ratio standard errors.
#
# (a) rr_to_or = "metaumbrella" (the default) returned the SELECTED table's Woolf SE
#     as logor_se, so the reported logrr_se entered only through table selection: a
#     reported 0.05 and a reported 0.10 gave the same OR SE, and with all four margins
#     the point estimate still drifted to whichever integer table matched the reported
#     variance best. The mirror image of the OR -> RR blocker fixed in 2.0.1.
# (b) es_from_or() imputed logor_se from the flat case/control enumeration even when
#     n_exp / n_nexp identified the table exactly (1.08x-1.61x too wide), which also
#     made every or + or_pval row a false [DISCORDANT] "Low CI overlap" against itself.
# Every assertion below fails on the pre-fix tree.

.quiet <- function(expr) suppressMessages(suppressWarnings(expr))
.smry <- function(df, measure, ...) {
  as.data.frame(.quiet(summary(.quiet(convert_df(df, measure = measure, ...)),
                               flags = TRUE)))
}

test_that("rr_to_or = 'metaumbrella': logor_se is linear in the reported logrr_se, and exact at the table's own SE", {
  skip_if_not_installed("metafor")
  # known table a = 40, b = 160, c = 20, d = 380: RR = 4, OR = 4.75
  a <- 40; b <- 160; cc <- 20; d <- 380
  mf_rr <- metafor::escalc(measure = "RR", ai = a, bi = b, ci = cc, di = d)
  mf_or <- metafor::escalc(measure = "OR", ai = a, bi = b, ci = cc, di = d)
  rr_hat <- exp(as.numeric(mf_rr$yi)); katz <- sqrt(as.numeric(mf_rr$vi))
  woolf <- sqrt(as.numeric(mf_or$vi))

  # all four margins: the table is solved, the point estimate is exact whatever the
  # reported SE, and the SE is k x Woolf for a reported k x Katz
  for (k in c(0.25, 0.5, 1, 2, 3)) {
    got <- .quiet(es_from_rr_se(rr = rr_hat, logrr_se = k * katz,
                                n_exp = a + b, n_nexp = cc + d,
                                n_cases = a + cc, n_controls = b + d))
    expect_equal(got$logor, as.numeric(mf_or$yi), tolerance = 1e-10, info = paste("k =", k))
    expect_equal(got$logor_se, k * woolf, tolerance = 1e-8, info = paste("k =", k))
    expect_equal(got$logor_ci_up - got$logor_ci_lo, 2 * qnorm(.975) * got$logor_se,
                 tolerance = 1e-8)
  }
  # the arm sizes with ONE case margin identify the table as well
  one <- .quiet(es_from_rr_se(rr = rr_hat, logrr_se = katz, n_exp = a + b, n_nexp = cc + d,
                              n_cases = a + cc))
  expect_equal(one$logor_se, woolf, tolerance = 1e-8)
  oth <- .quiet(es_from_rr_se(rr = rr_hat, logrr_se = katz, n_exp = a + b, n_nexp = cc + d,
                              n_controls = b + d))
  expect_equal(oth$logor_se, woolf, tolerance = 1e-8)

  # two margins only (searched table): the SE follows the reported one instead of
  # sitting at the enumeration's floor (0.05, 0.067 and 0.10 all gave 0.1218). The
  # table is still selected by the reported variance, so the Woolf / Katz ratio is
  # exactly constant only across values that select the same table: the three below
  # the smallest Katz SE any table admits (0.1095) do, and are strictly proportional.
  s_in <- c(0.05, 0.067, 0.10, 0.20)
  r <- sapply(s_in, function(s)
    .quiet(es_from_rr_se(rr = 0.8, logrr_se = s, n_cases = 300, n_controls = 2700))$logor_se)
  expect_equal(r[1:3] / s_in[1:3], rep(r[1] / s_in[1], 3), tolerance = 1e-6)
  expect_true(all(diff(r) > 0))
  expect_true(all(r / s_in > 0.9 & r / s_in < 1.3))
  expect_lt(r[1], 0.1)   # was 0.1218, the enumeration's floor
})

test_that("through convert_df(measure = 'or'), a tight and a loose RR no longer share one OR SE", {
  d <- data.frame(study_id = c("tight", "loose"), rr = 0.8, logrr_se = c(0.067, 0.10),
                  n_cases = 300, n_controls = 2700)
  s <- .smry(d, "or")
  expect_equal(as.character(s$info_used_crude), c("rr_se", "rr_se"))
  expect_equal(s$es_crude[1], s$es_crude[2])
  expect_equal(s$se_crude[2] / s$se_crude[1], 0.10 / 0.067, tolerance = 1e-6)
})

test_that("es_from_or() takes the exact SE of the identified table, and the enumeration otherwise", {
  tabs <- list(c(30, 70, 15, 85), c(40, 160, 20, 80), c(25, 75, 30, 270),
               c(180, 20, 140, 60), c(5, 495, 2, 498))
  for (t in tabs) {
    a <- t[1]; b <- t[2]; cc <- t[3]; d <- t[4]
    or <- (a * d) / (b * cc)
    exact <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
    got <- .quiet(es_from_or(or = or, n_cases = a + cc, n_controls = b + d,
                             n_sample = a + b + cc + d, n_exp = a + b, n_nexp = cc + d))
    expect_equal(got$logor_se, exact, tolerance = 1e-8, info = paste(t, collapse = "/"))
    # the RR read from the same solved table keeps its own exact SE
    expect_equal(got$logrr_se, sqrt(1 / a - 1 / (a + b) + 1 / cc - 1 / (cc + d)),
                 tolerance = 1e-8)
    # without the arm sizes the enumeration is what there is
    enum <- .quiet(es_from_or(or = or, n_cases = a + cc, n_controls = b + d))
    expect_gt(enum$logor_se, exact)
  }
})

test_that("an OR with a p-value and identifying margins raises no false CI-overlap flag", {
  set.seed(11)
  rows <- lapply(1:8, function(i) {
    n1 <- sample(60:400, 1); n2 <- sample(60:400, 1)
    p1 <- runif(1, .1, .6); p2 <- runif(1, .1, .6)
    a <- max(1, round(n1 * p1)); cc <- max(1, round(n2 * p2))
    b <- n1 - a; d <- n2 - cc
    or <- (a * d) / (b * cc); se <- sqrt(1 / a + 1 / b + 1 / cc + 1 / d)
    z <- log(or) / se
    data.frame(study_id = paste0("S", i), or = or, or_pval = 2 * pnorm(-abs(z)),
               n_exp = n1, n_nexp = n2, n_cases = a + cc, n_controls = b + d,
               n_sample = n1 + n2, baseline_risk = cc / n2)
  })
  d <- do.call(rbind, rows)
  s <- .smry(d, "or")
  expect_true(all(as.character(s$info_used_crude) == "or_pval"))
  expect_false(any(grepl("Low CI overlap", s$flags_crude)))
})
