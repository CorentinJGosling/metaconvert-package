library(testthat)
library(metaConvert)

# Under CRAN (NOT_CRAN unset) only a short list of fast files runs, so that the whole check stays
# within CRAN's time; every file runs under NOT_CRAN = "true" (devtools::test(), checks.R, GitHub).
# A name is a test file without "test-" and ".R". A new file runs under CRAN only once it is added
# here, and only if the files of the list still take less than a minute of CPU on our machine
# (tests/testthat/test-cran-subset.R checks that every name is a file).
cran_files <- c(
  # convert_df() and summary() on the package datasets, flags and guidance
  "main-es-routes", "audit-z-saturation", "flag-delimiter", "H-duplicate-advice",
  # the routes, one family per file at least
  "metafor-agreement", "audit-2026-09-12-continuous", "audit-pre-post", "paired-t-delegation",
  "change-t-routes", "audit-or-rr", "audit-phi-chisq-2x2", "audit-rd-nnt", "cor-to-smd-d-g",
  "cor-to-smd-mathur", "audit-2026-09-07-user-g", "mann-whitney-routes", "input-guards",
  # psychometrics, es_formulas()
  "lot3-fisher-tf", "lot3-psychometric-helpers", "sem-bias-term-ci", "reliability-heterogeneity",
  # pool_arms(), aggregate_df(), compare_df()
  "pool-arms-quantiles", "audit-2026-09-12-aggregation", "compare-df",
  # the tetrachoric route without its Suggests
  "mvtnorm-guard"
)

if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  test_check("metaConvert")
} else {
  test_check("metaConvert", filter = paste0("^(", paste(cran_files, collapse = "|"), ")$"))
}
