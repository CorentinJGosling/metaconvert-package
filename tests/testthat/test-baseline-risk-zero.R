## A baseline risk of 0 beside an odds ratio or a risk ratio, under rd and nnt (2026-11-28).
## A risk of 0 in the non-exposed group gives a risk of 0 in the exposed group whatever the
## ratio, so no route gives a risk difference or a number needed to treat. Before, the complete
## row was told "for a reason the input checks do not name" and offered a logistic statistic
## that gave nothing once added.

skip_on_cran()

.bz_q <- function(e) suppressWarnings(suppressMessages(e))
.bz_rows <- function(br = 0) {
  data.frame(study_id = c("or_se", "or_ci", "or_pval", "or", "logreg", "rr_se", "rr_ci", "rr_pval"),
             or = c(2, 2, 2, 2, 2, NA, NA, NA), logor_se = c(0.3, NA, NA, NA, NA, NA, NA, NA),
             or_ci_lo = c(NA, 1.1, NA, NA, NA, NA, NA, NA), or_ci_up = c(NA, 3.6, NA, NA, NA, NA, NA, NA),
             or_pval = c(NA, NA, 0.02, NA, NA, NA, NA, NA), logreg_t = c(NA, NA, NA, NA, 2.3, NA, NA, NA),
             rr = c(NA, NA, NA, NA, NA, 1.6, 1.6, 1.6), logrr_se = c(NA, NA, NA, NA, NA, 0.2, NA, NA),
             rr_ci_lo = c(NA, NA, NA, NA, NA, NA, 1.1, NA), rr_ci_up = c(NA, NA, NA, NA, NA, NA, 2.3, NA),
             rr_pval = c(NA, NA, NA, NA, NA, NA, NA, 0.02),
             n_exp = 60, n_nexp = 60, n_cases = c(30, 30, 30, 30, NA, 30, 30, 30), baseline_risk = br,
             stringsAsFactors = FALSE)
}
.bz_tail <- paste0("'baseline_risk' = 0 gives a risk of 0 in the two groups whatever the odds ratio or the risk ",
                   "ratio, so the value gives no risk difference and no number needed to treat - enter the 2x2 ",
                   "table of the study instead")

test_that("a baseline risk of 0 beside a native odds ratio or risk ratio is a named cause under rd and nnt", {
  d <- .bz_rows(0)
  methods <- list(c("or_se"), c("or_ci"), c("or", "or_pval"), "or", "logreg_t", "rr_se", "rr_ci", "rr_pval")
  for (m in c("rd", "nnt")) {
    for (lay in c("wide", "unsplit", "long")) {
      r <- .bz_q(switch(lay,
        wide = convert_df(d, measure = m, verbose = FALSE),
        unsplit = convert_df(d, measure = m, verbose = FALSE, split_adjusted = FALSE),
        long = convert_df(d, measure = m, verbose = FALSE, format_adjusted = "long")))
      s <- .bz_q(summary(r, flags = TRUE, guidance = TRUE))
      if (lay == "long") s <- s[seq_len(8), ]
      es <- if (lay == "wide") s$es_crude else s$es
      fl <- if (lay == "wide") s$flags_crude else s$flags
      gd <- if (lay == "wide") s$es_guidance_crude else s$es_guidance
      info <- paste(m, lay)
      expect_true(all(is.na(es)), info = info)
      # the record of the complete inputs without estimate names the cause, route by route
      ne <- attr(r, "no_estimate")
      ne <- ne[ne$scope %in% c("crude", "all"), ]
      expect_true(all(ne$cause == "baseline_risk_zero"), info = info)
      for (i in 1:8) {
        expect_setequal(ne$method[ne$row == i], methods[[i]])
        lead <- if (i <= 5) "'or' = 2" else "'rr' = 1.6"
        note <- sprintf("[INFO] %s under measure = '%s': %s", lead, m, .bz_tail)
        expect_identical(unique(ne$note[ne$row == i]), note, info = paste(info, i))
        expect_identical(unique(ne$cols[ne$row == i]), if (i <= 5) "or + baseline_risk" else "rr + baseline_risk")
        # the note is on the row, once
        msgs <- trimws(strsplit(fl[i], "; ", fixed = TRUE)[[1]])
        expect_identical(sum(msgs == note), 1L, info = paste(info, i))
        # the guidance says the cause for every complete method of the row, the fallback text is
        # gone, and no statistic of the same odds ratio or risk ratio is offered
        expect_match(gd[i], paste0("no effect size. ", lead, " under measure = '", m, "': 'baseline_risk' = 0 gives a risk of 0"),
                     fixed = TRUE, info = paste(info, i))
        expect_false(grepl("for a reason the input checks do not name", gd[i], fixed = TRUE), info = paste(info, i))
        expect_false(grepl(": add '|only add '", gd[i]), info = paste(info, i))
      }
    }
  }
  # the cause is one of rd and nnt: the same rows give their odds ratio and their risk ratio
  for (m in c("or", "rr")) {
    r <- .bz_q(convert_df(d, measure = m, verbose = FALSE))
    expect_identical(nrow(attr(r, "no_estimate")[attr(r, "no_estimate")$cause %in% "baseline_risk_zero", ]), 0L)
    expect_false(any(grepl("gives a risk of 0 in the two groups", unlist(attr(r, "input_validation")))))
  }
  expect_true(all(is.finite(.bz_q(summary(.bz_q(convert_df(d[1:5, ], measure = "or", verbose = FALSE))))$es_crude)))
  # a baseline risk above 0: the conversion is made, and there is no line
  r2 <- .bz_q(convert_df(.bz_rows(0.2), measure = "rd", verbose = FALSE))
  expect_true(all(is.finite(.bz_q(summary(r2))$es_crude)))
  expect_identical(nrow(attr(r2, "no_estimate")), 0L)
  # following the advice: the 2x2 table of the study gives the risk difference, and the row
  # then has no line (its counts give the estimate, whatever the baseline risk entered)
  tab <- cbind(d[1, ], n_cases_exp = 6, n_controls_exp = 54, n_cases_nexp = 0, n_controls_nexp = 60)
  r3 <- .bz_q(convert_df(tab, measure = "rd", verbose = FALSE))
  s3 <- .bz_q(summary(r3, flags = TRUE, guidance = TRUE))
  expect_true(is.finite(s3$es_crude)); expect_identical(as.character(s3$info_used_crude), "2x2")
  expect_identical(nrow(attr(r3, "no_estimate")), 0L)
  expect_false(grepl("gives a risk of 0 in the two groups", ifelse(is.na(s3$flags_crude), "", s3$flags_crude)))
})

test_that("a value entered by the user beside a baseline risk of 0 keeps its own reason", {
  # decided before this batch and unchanged: the record of the user values says "other" there.
  # The first expectation is what the batch adds on the same baseline risk (the native column
  # of the row), so that this block reads the two side by side.
  d <- data.frame(study_id = c("user", "native"), user_es_crude = c(2, NA), user_se_crude = c(0.3, NA),
                  user_es_original_measure_crude = c("or", NA), or = c(NA, 2), logor_se = c(NA, 0.3),
                  n_exp = 60, n_nexp = 60, n_cases = 30, baseline_risk = 0, stringsAsFactors = FALSE)
  r <- .bz_q(convert_df(d, measure = "rd", verbose = FALSE))
  ne <- attr(r, "no_estimate")
  expect_identical(ne$cause[ne$row == 2 & ne$method == "or_se"], "baseline_risk_zero")
  expect_identical(sum(ne$row == 1), 0L)
  rec <- attr(r, "user_no_se")
  expect_identical(as.character(rec$reason[rec$row == 1 & rec$scope == "crude"]), "other")
  expect_true(all(is.na(.bz_q(summary(r))$es_crude)))
})
