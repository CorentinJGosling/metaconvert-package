# Long-running file (10 s to 2 min): run locally and by checks.R, which set
# NOT_CRAN = "true", and skipped on CRAN to keep the check time reasonable.
skip_on_cran()

## 155 rows of within-group effects from eight published before-after meta-analyses (27
## pools), entered as the reviews printed them beside the pre/post means and SDs read in
## the primary studies. Each row was audited by hand; the file gives what the checks have
## to say of it:
##   expected_discordant       no row is discordant (the effects are those of the means)
##   expected_pairing_ignored  the review analysed the two time points as two independent
##                             groups (93 rows)
##   expected_read             the entered effect is one of the estimates of the row (not
##                             the 15 effects printed without an interval)
##   expected_pool_convention  what the note of the pool states, in pools of three rows or
##                             more
## The file is not shipped with the package: the test is skipped where it is absent.

test_that("the audited rows of eight published reviews are read as the audit found them", {
  f <- test_path("fixtures", "prepost_reviews_155.csv")
  skip_if_not(file.exists(f), "fixture not available")
  fx <- utils::read.csv(f, check.names = FALSE, fileEncoding = "UTF-8", na.strings = c("", "NA"),
                        stringsAsFactors = FALSE)
  expect_identical(nrow(fx), 155L)
  expect_identical(length(unique(fx$pool)), 27L)
  in_cols <- names(fx)[match("study_id", names(fx)):match("reverse_means_pre_post", names(fx))]
  as_l <- function(v) toupper(as.character(v)) %in% c("TRUE", "T", "1")
  tok <- function(x) strsplit(ifelse(is.na(x), "", x), "; ", fixed = TRUE)
  has <- function(x, pat, ...) vapply(tok(x), function(z) any(grepl(pat, z, ...)), logical(1))
  n_pairing <- 0L
  n_read <- 0L
  for (p in unique(fx$pool)) {
    sel <- fx$pool == p
    df <- fx[sel, in_cols]
    df <- df[, colSums(!is.na(df)) > 0, drop = FALSE]
    s <- suppressWarnings(suppressMessages(as.data.frame(summary(
      convert_df(df, measure = fx$measure[sel][1], verbose = FALSE), flags = TRUE))))
    expect_identical(nrow(s), sum(sel), info = p)
    # no row is discordant
    expect_identical(has(s$flags_crude, "^\\[DISCORDANT\\]"), as_l(fx$expected_discordant[sel]), info = p)
    # the pairing was ignored: on the rows of the reviews that did, and on no other
    got_pairing <- has(s$flags_crude, "the pairing was ignored", fixed = TRUE)
    expect_identical(got_pairing, as_l(fx$expected_pairing_ignored[sel]), info = p)
    # the entered effect among the estimates of the row
    got_read <- grepl("user_input_crude", ifelse(is.na(s$info_measure_crude), "", s$info_measure_crude),
                      fixed = TRUE)
    expect_identical(got_read, as_l(fx$expected_read[sel]), info = p)
    n_pairing <- n_pairing + sum(got_pairing)
    n_read <- n_read + sum(got_read)
    # the convention of the pool
    conv <- fx$expected_pool_convention[sel][1]
    note <- unlist(lapply(tok(s$flags_crude), function(z) {
      grep("^\\[INFO\\] (Pre-post correlation implied by this pool|Standardizer implied by this pool)", z, value = TRUE)
    }))
    if (sum(sel) < 3) {
      expect_length(note, 0)
      next
    }
    want <- if (grepl("^r = 0:", conv)) {
      "agree on about 0.00, the standard error of two independent groups"
    } else if (grepl("^r = ", conv)) {
      paste0("agree on about ", sprintf("%.2f", as.numeric(sub("^r = ", "", conv))), " - ")
    } else if (grepl("^Hedges' g of two groups of n", conv)) {
      paste0("the pooled baseline and follow-up SD of two groups of n (Hedges' correction on 2n - 2) ",
             "and no pre-post correlation, the entered intervals being those of two independent groups")
    } else if (grepl("^not read", conv)) {
      # effects printed without an interval for three declared correlations: they give no
      # estimate, and are read against the means all the same
      r_decl <- c(r025 = "0.25", r050 = "0.50", r075 = "0.75")[[sub("^.*_(r0[0-9]+)$", "\\1", p)]]
      expect_true(all(has(s$flags_crude, "^\\[INFO\\] Entered effect not used: 'user_es_crude' has neither")), info = p)
      expect_false(any(has(s$flags_crude, "^\\[UNUSUAL\\] (Implied pre-post correlation|Within-group SMD of)")), info = p)
      paste0("agree on about ", r_decl, " under the change-score standardizer")
    } else NA_character_
    expect_false(is.na(want), info = paste(p, conv))
    expect_length(note, 1)
    expect_true(grepl(want, note, fixed = TRUE), info = paste(p, "|", note))
  }
  expect_identical(n_pairing, 93L)
  expect_identical(n_read, 140L)
})
