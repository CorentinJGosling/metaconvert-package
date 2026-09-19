test_that("bias MCSE measures the paired conversion error on random targets", {
  est <- c(-2, -1, 0, 1, 2, NA_real_)
  target <- c(-1.9, -1.2, 0.3, 0.9, 2.1, 0)
  out <- performance(est, rep(1, 6), est - 2, est + 2, target)
  dev <- (est - target)[1:5]
  expect_equal(out$bias, mean(dev))
  expect_equal(out$bias_mcse, sqrt(sum((dev - mean(dev))^2) / (5 * 4)))
  expect_equal(out$emp_se, sd(est[1:5]))
  identity <- performance(est, rep(1, 6), est - 2, est + 2, est)
  expect_equal(identity$bias_mcse, 0)
  fixed <- performance(est, rep(1, 6), est - 2, est + 2, 0)
  expect_equal(fixed$bias_mcse, sd(est[1:5]) / sqrt(5))
})

test_that("dependency discovery includes functions passed to higher-order calls", {
  for (a in c("01a_smd_to_cor_r_nrep1000.csv", "01b_smd_to_cor_z_nrep1000.csv")) {
    deps <- .pkg_files_for(.study_file_for(a))
    expect_true("internal_multiple_formulas.R" %in% basename(deps), info = a)
  }
  refs <- .prov_references(quote(function(x) {
    mapply(.smd_to_cor, x)
    lapply(x, FUN = .other_helper)
    do.call(".literal_helper", list(x))
  }))
  expect_true(all(c(".smd_to_cor", ".other_helper", ".literal_helper") %in% refs))
  expect_false(".only_in_comment" %in% .prov_references(parse(text =
    "function(x) { x } # .only_in_comment(x)")))
  missing_refs <- .prov_references(quote(function(x, y = 1) {
    x[, 1]
    .call_with_empty_argument(, y)
    do.call(".literal_helper", list(x, ))
  }))
  expect_true(all(c("x", "y", ".call_with_empty_argument", ".literal_helper") %in%
                    missing_refs))
  for (f in list.files(sim_path("studies"), pattern = "[.]R$", full.names = TRUE))
    expect_no_error(.pkg_files_for(f))
  expect_true("04_or_to_rr.R" %in% basename(
    prov_dependencies("06_or_se_imputation_nrep1000.csv")))
})

test_that("dependency discovery follows aliases and shared constants", {
  root <- tempfile("provenance-fixture-")
  dir.create(file.path(root, "R"), recursive = TRUE)
  dir.create(file.path(root, "simulations"))
  on.exit({
    fixture <- normalizePath(root, winslash = "/", mustWork = FALSE)
    temp_parent <- paste0(normalizePath(tempdir(), winslash = "/"), "/")
    stopifnot(startsWith(fixture, temp_parent))
    unlink(fixture, recursive = TRUE)
  }, add = TRUE)
  writeLines(".actual <- function(x) x + .offset", file.path(root, "R", "actual.R"))
  writeLines(".alias <- .actual", file.path(root, "R", "alias.R"))
  writeLines(".offset <- 2", file.path(root, "R", "constant.R"))
  study <- file.path(root, "simulations", "study.R")
  writeLines("mapply(.alias, 1:3)", study)
  old_sim_path <- sim_path
  assign("sim_path", function(...) file.path(root, "simulations", ...),
         envir = environment(.pkg_files_for))
  on.exit(assign("sim_path", old_sim_path, envir = environment(.pkg_files_for)), add = TRUE)
  expect_setequal(basename(.pkg_files_for(study)),
                  c("actual.R", "alias.R", "constant.R"))
})

test_that("published comparisons use the same eligible conditions for every method", {
  d <- .pub_09a_slice()
  cc <- c("rho", "n", "p_exp", "p_case", "dgm")
  key <- do.call(paste, c(unname(as.list(d[cc])), list(sep = "|")))
  eligible <- is.finite(d$se_ratio) & d$se_ratio <= 2 & is.finite(d$coverage)
  common <- names(which(tapply(eligible, key, all)))
  selected <- d[key %in% common, ]
  actual <- .pub_09a_result()
  for (m in unique(d$m)) {
    x <- selected[selected$m == m, ]
    row <- actual[actual$method == m, ]
    expect_equal(row$mean_abs, round(mean(abs(x$bias)), 4), info = m)
    expect_equal(row$coverage, round(mean(x$coverage), 3), info = m)
    expect_equal(row$se_ratio, round(mean(x$se_ratio), 3), info = m)
  }
})

test_that("common-condition comparison rejects missing methods and reports MC precision", {
  d <- data.frame(rho = 0, n = c(25, 25, 50), p_exp = .5, p_case = .5,
                  dgm = "CONT", method = c("a (r)", "b (r)", "a (r)"),
                  m = c("a", "b", "a"), se_ratio = 1, coverage = .95,
                  coverage_mcse = .007, bias = 0)
  common <- .pub_09a_common(d)
  expect_equal(common$n, c(25, 25))
  expect_equal(.pub_mean_mcse(c(.006, .008)), .005)
  expect_true(is.na(.pub_mean_mcse(c(.006, NA_real_))))
  ranking <- .pub_09a_ranking()
  expect_true("coverage_mcse" %in% names(ranking))
  expect_true("conditions" %in% names(ranking))
  expect_equal(length(unique(ranking$conditions)), 1L)
})

test_that("coverage contrasts use paired replications and independent condition strata", {
  raw <- expand.grid(replication = 1:4, method = c("a (r)", "b (r)"), n = c(25, 50),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  raw$rho <- 0; raw$p_exp <- .5; raw$p_case <- .5; raw$dgm <- "CONT"
  raw$est <- 0; raw$theta_own <- 0; raw$ci_lo <- -1
  hit_a <- c(TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE)
  hit_b <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)
  raw$ci_up <- -1
  raw$ci_up[raw$method == "a (r)"] <- ifelse(hit_a, 1, -1)
  raw$ci_up[raw$method == "b (r)"] <- ifelse(hit_b, 1, -1)
  common <- unique(raw[c("rho", "n", "p_exp", "p_case", "dgm", "method")])
  common$m <- sub(" [(]r[)]", "", common$method)
  out <- .pub_09a_paired(raw, common)
  delta1 <- as.numeric(hit_a[1:4]) - as.numeric(hit_b[1:4])
  delta2 <- as.numeric(hit_a[5:8]) - as.numeric(hit_b[5:8])
  expect_equal(out$delta_coverage, mean(c(mean(delta1), mean(delta2))))
  expect_equal(out$delta_mcse, sqrt(var(delta1) / 4 + var(delta2) / 4) / 2)
  expect_equal(out$conditions, 2L)
  expect_equal(out$paired_replications, 8L)
  raw$ci_up[1] <- NA_real_
  out_missing <- .pub_09a_paired(raw, common)
  expect_equal(out_missing$paired_replications, 7L)
  expect_equal(out_missing$delta_coverage,
                mean(c(mean(delta1[-1]), mean(delta2))))
  expect_error(.pub_09a_paired(raw[raw$n == 25, ], common), "missing a common condition")
})

test_that("cross-study rank summaries keep scales separate and use shared cells", {
  d <- expand.grid(method = c("a", "b", "c"), n = c(25, 50), scale = c("r", "z"),
                    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  d$method <- paste0(d$method, " (", d$scale, ")")
  d$target <- "own"
  d$bias <- rep(c(1, 2, 3), 4)
  d$coverage <- c(rep(c(.95, .94, .93), 2), rep(c(.93, .94, .95), 2))
  d$coverage[d$n == 50 & grepl("^a", d$method)] <- NA_real_
  d$scale <- NULL
  d <- d[c("n", "method", "target", "bias", "coverage")]
  out <- .pub_rank_profile(d)
  expect_setequal(out$scale, c("r", "z"))
  expect_equal(out$conditions, c(1L, 1L))
  expect_equal(out$full_conditions, c(2L, 2L))
  expect_equal(out$k, c(3L, 3L))
  expect_equal(out$rho, c("1.00", "-1.00"))
  tied <- data.frame(n = 25, method = c("a", "b", "c"), target = "own",
                     bias = c(0, 0, 1), coverage = c(.8, .95, .9))
  expect_equal(.pub_rank_profile(tied)$coincide, "yes")
})

test_that("self-centred diagnostics do not publish unsupported MC uncertainty", {
  d <- data.frame(target = c("centred", "population"), bias = c(0, .1),
                  bias_mcse = c(.02, .03), coverage = c(.9, .95),
                  coverage_mcse = c(.01, .007), emp_se_mcse = c(.02, .02),
                  se_ratio_mcse = c(.03, .03))
  out <- .pub_11_descriptive(d)
  expect_true(is.na(out$bias_mcse[1]))
  expect_true(is.na(out$coverage_mcse[1]))
  expect_equal(out[2, ], d[2, ])
  expect_equal(out[c("bias", "coverage", "emp_se_mcse", "se_ratio_mcse")],
               d[c("bias", "coverage", "emp_se_mcse", "se_ratio_mcse")])
  paired <- data.frame(delta_coverage = .03, delta_cov_mcse = .005,
                       cov_centred_alpha = .9, cov_centred_omega = .93)
  expect_true(is.na(.pub_11_descriptive(paired)$delta_cov_mcse))
  expect_equal(.pub_11_descriptive(paired)$delta_coverage, .03)
  gate <- data.frame(coverage = .79, coverage_mcse = .01, gate_pass = TRUE)
  expect_true(is.na(.pub_11_descriptive(gate, self_centred = TRUE)$coverage_mcse))
  expect_equal(.pub_11_descriptive(gate), gate)
})

test_that("Study 11 PI containment is not labelled future-effect coverage", {
  d <- data.frame(pi_coverage = .99, cov_reml_hk = .94, cov_mcse = .005)
  out <- .pub_11_descriptive(d)
  expect_true("pi_contains_population_mean" %in% names(out))
  expect_false("pi_coverage" %in% names(out))
  expect_equal(out$pi_contains_population_mean, d$pi_coverage)
  expect_equal(out[c("cov_reml_hk", "cov_mcse")], d[c("cov_reml_hk", "cov_mcse")])
  prose <- paste(readLines(file.path(.sim_root, "README.md"), encoding = "UTF-8"), collapse = " ")
  expect_match(prose, "future-study effect coverage was not evaluated")
  expect_false(grepl("The PI over-covers", prose, fixed = TRUE))
  expect_false(grepl("the PI is too *wide*", prose, fixed = TRUE))
})
