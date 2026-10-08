## =============================================================================
## Harness libraries are attributed per study (PROVENANCE_PER_STUDY, R/07_provenance.R).
##
## The four original harness files are a dependency of EVERY aggregate. A library used
## by some studies only -- the reliability data-generating mechanisms, the
## meta-analysis-level runner -- must be a dependency of those studies' aggregates and
## of no other, or editing it would mark studies 01 to 09 stale and ask for a two-hour
## re-run that cannot move one of their numbers. The reporting module that rebuilds the
## README's tables reads aggregates only, and is excluded like the provenance module.
## =============================================================================

.dep_names <- function(agg) basename(prov_dependencies(agg))

test_that("a library is a dependency of the studies that call it, and of no other", {
  libs <- PROVENANCE_PER_STUDY
  expect_true(all(file.exists(file.path(.sim_root, "R", libs))))
  expect_false(any(libs %in% basename(.live_harness_files())))

  # study 12 draws through .rel_draw() and pools with run_meta_study()
  d12 <- .dep_names("12a_i2_paradox_reps1000.csv")
  expect_true(all(libs %in% d12))
  # and no longer reaches into study 11's file for its generator
  expect_false("11_reliability_se.R" %in% d12)
  expect_true("12_i2_paradox.R" %in% d12)

  # the conversion studies touch neither library
  for (a in c("01a_smd_to_cor_r_nrep1000.csv", "04_or_to_rr_nrep1000.csv",
              "09a_or_to_cor_CONT_nrep1000.csv"))
    expect_false(any(libs %in% .dep_names(a)), info = a)

  # the core harness stays global
  expect_true(all(c("00_config.R", "03_performance.R", "04_runner.R") %in%
                    .dep_names("01a_smd_to_cor_r_nrep1000.csv")))
})


test_that("the README-table module can never become a dependency", {
  expect_true("11_reliability_tables.R" %in% PROVENANCE_EXCLUDED)
  expect_false(any(grepl("11_reliability_tables[.]R$", .live_harness_files())))
  for (a in c("12a_i2_paradox_reps1000.csv", "14_pi_coverage_reps1000.csv"))
    expect_false("11_reliability_tables.R" %in% .dep_names(a), info = a)
})
