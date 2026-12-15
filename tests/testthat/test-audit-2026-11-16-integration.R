# Integration of the corrections of the broad audit of 59f8bb0 (audit/2026-11-16-audit-large): the changes the main
# session made itself between the correctors' files. Every block fails on tree_59f8bb0 (fix/run_test_tree.R pre) and
# passes on the corrected tree, except a guard named as such.
skip_on_cran()

.int_root <- function() getNamespaceInfo(asNamespace("metaConvert"), "path")
.int_r_files <- function() {
  d <- file.path(.int_root(), "R")
  # an installed package has an R/ folder (the compiled code) without any .R file (gH-03 of the
  # verification of 2026-11-17)
  f <- if (dir.exists(d)) list.files(d, pattern = "[.]R$", full.names = TRUE) else character(0)
  if (!length(f)) skip("R sources not available")
  f
}
# the text of every roxygen @param block named `arg` in R/, one string per block
.int_param_blocks <- function(arg) {
  out <- character(0)
  for (f in .int_r_files()) {
    x <- readLines(f, warn = FALSE)
    starts <- grep(paste0("^#' @param ", arg, "\\b"), x)
    for (s in starts) {
      e <- s + 1L
      # re-pinned on 2026-12-09 (documentation audit of 2026-12-06, zC-29): a parameter can have two paragraphs,
      # so the block runs to the next tag, not to the first empty line
      while (e <= length(x) && grepl("^#'", x[e]) && !grepl("^#'\\s*@", x[e])) e <- e + 1L
      out <- c(out, paste(trimws(sub("^#'", "", x[s:(e - 1L)])), collapse = " "))
    }
  }
  out
}

test_that("hX-06 (K3 handoff): convert_df() passes pool_sd to the input checks, so the group-of-2 note follows it", {
  ch <- data.frame(study_id = "a", n_exp = 2, n_nexp = 60, mean_change_exp = 2, mean_change_nexp = .5,
                   mean_change_sd_exp = 3, mean_change_sd_nexp = 3)
  run <- function(ps) {
    out <- NULL
    invisible(capture.output(out <- suppressWarnings(suppressMessages(
      summary(convert_df(ch, measure = "g", pool_sd = ps, verbose = FALSE))))))
    out
  }
  f <- run(FALSE); t <- run(TRUE)
  expect_true(is.na(f$es_crude))
  expect_match(f$flags_crude, "'n_exp' = 2 under measure = 'g'", fixed = TRUE)
  # under pool_sd = TRUE the change SDs are pooled over 60 df, so the row has its g and no note
  expect_false(is.na(t$es_crude))
  expect_false(grepl("= 2 under measure = 'g'", t$flags_crude, fixed = TRUE))
})

test_that("hD-06: the shared text of smd_var says which standard errors the option changes", {
  b <- .int_param_blocks("smd_var")
  shared <- b[grepl("Formula of the sampling variance of a standardized mean difference", b, fixed = TRUE)]
  # 59 route pages and 4 pages with the smd_denom sentence (convert_df and the three means pages)
  expect_gte(length(shared), 63L)
  expect_false(any(grepl("It changes only the standard error", shared, fixed = TRUE)))
  # re-pinned on 2026-12-03 (the help pages in the maintainer's style): no article before the names of the measures
  expect_true(all(grepl("Cohen's d, Hedges' g and the odds ratio converted from them", shared, fixed = TRUE)))
  expect_true(all(grepl("not that of the correlations", shared, fixed = TRUE)))
  # what the text says: under hedges_olkin d, g and log OR SEs move, r and z do not
  f <- function(sv) es_from_mean_change_sd(mean_change_exp = 4, mean_change_sd_exp = 5, mean_change_nexp = 1,
                                           mean_change_sd_nexp = 4.5, n_exp = 10, n_nexp = 10,
                                           r_pre_post_exp = .6, r_pre_post_nexp = .6, smd_var = sv)
  a <- f("borenstein"); h <- f("hedges_olkin")
  expect_gt(abs(h$d_se / a$d_se - 1), 0.05)
  expect_gt(abs(h$logor_se / a$logor_se - 1), 0.05)
  expect_equal(h$r_se, a$r_se, tolerance = 1e-12)
  expect_equal(h$z_se, a$z_se, tolerance = 1e-12)
})
