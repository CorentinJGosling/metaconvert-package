#' This function checks the input data to have the correct format and that it has no incongruencies
#'
#' @param x a data.frame passed to convert_df() to be checked for correct format and consistency
#'
#' @noRd
.check_data <- function(x, split_adjusted = TRUE, format = "wide", main_es = TRUE,
                        yates_chisq = NULL) {
  #### Check input type ----------------

  # we check if the input object is a dataframe. if it is not, we display an error message
  if (!("data.frame" %in% class(x))) {
    stop("The object passed to the convert_df() function is not a data.frame object.")
  } else if (length(class(x)) > 1 & "data.frame" %in% class(x)) { # if it is not only a dataframe, we convert it
    x <- data.frame(x)
  }

  if (length(colnames(x)) == 0) {
    stop("Dataframe passed to the convert_df() function has no column. Check format of the dataset.")
  } else if (nrow(x) == 0) {
    stop("Dataframe passed to the convert_df() function has no row. Check format of the dataset.")
  }


  #### Initialize some settings ------
  status <- "OK" # this is the general status of the whole analysis
  error_msgs <- c() # this will contain all errors and warnings for each study
  row_wrong <- c() # row of error
  col_wrong <- c() # col of error
  column_errors <- rep("", nrow(x))
  column_type_errors <- rep("", nrow(x))
  user_input_es <- user_input_se <-
    user_input_es_crd <- user_input_se_crd <-
    user_input_es_adj <- user_input_se_adj <- rep(NA_real_, nrow(x))
  x$row_id <- 1:nrow(x)

  # Backwards compatibility: map old user_es_measure column names to new names
  if ("user_es_measure_crude" %in% colnames(x) && !"user_es_original_measure_crude" %in% colnames(x)) {
    x$user_es_original_measure_crude <- x$user_es_measure_crude
  }
  if ("user_es_measure_adj" %in% colnames(x) && !"user_es_original_measure_adj" %in% colnames(x)) {
    x$user_es_original_measure_adj <- x$user_es_measure_adj
  }

  returned <- paste0("Checkings finished.") # object returned


  expected_cols <- c(
    "study_id", "author", "year", "predictor", "outcome", "info_expected",
    # sample size
    "n_sample", "n_exp", "n_nexp",
    # CRUDE input
    "user_es_original_measure_crude",
    "user_es_target_measure_crude",
    "user_es_crude",
    "user_se_crude",
    "user_ci_lo_crude",
    "user_ci_up_crude",
    # the direction of the value entered (2.0.2)
    "reverse_user_es_crude",
    # smd/g
    "reverse_d", "cohen_d", "reverse_g", "hedges_g",
    # regression
    "reverse_beta_std", "beta_std", "reverse_beta_unstd", "beta_unstd", "sd_dv",
    # regression t-statistic (partial correlation)
    "reverse_linreg_t", "linreg_t", "n_covariates",
    # regression coefficient (partial correlation)
    "reverse_linreg_b", "linreg_b", "linreg_b_se",
    "linreg_b_ci_lo", "linreg_b_ci_up",
    "linreg_b_pval",
    # md
    "reverse_md", "md", "md_sd", "md_se", "md_ci_lo", "md_ci_up",
    "md_pval",
    # quarts
    "reverse_med", "min_exp", "q1_exp", "med_exp", "q3_exp", "max_exp",
    "min_nexp", "q1_nexp", "med_nexp", "q3_nexp", "max_nexp",
    # means post
    "reverse_means", "mean_sd_pooled",
    "mean_exp", "mean_sd_exp", "mean_se_exp", "mean_ci_lo_exp", "mean_ci_up_exp",
    "mean_nexp", "mean_sd_nexp", "mean_se_nexp", "mean_ci_lo_nexp", "mean_ci_up_nexp",
    # t f eta
    "reverse_student_t", "student_t",
    "reverse_student_t_pval", "student_t_pval",
    "reverse_anova_f", "anova_f",
    "reverse_anova_f_pval", "anova_f_pval",
    "reverse_etasq", "etasq",
    "reverse_pt_bis_r", "pt_bis_r", "reverse_pt_bis_r_pval", "pt_bis_r_pval",

    # pre/post
    "reverse_means_pre_post", "mean_pre_exp", "mean_pre_nexp", "mean_pre_sd_exp", "mean_pre_sd_nexp",
    "mean_pre_se_exp", "mean_pre_se_nexp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp", "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp",
    "reverse_mean_change", "mean_change_exp", "mean_change_nexp",
    "mean_change_sd_exp", "mean_change_sd_nexp",
    "mean_change_se_exp", "mean_change_se_nexp",
    "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
    "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp",
    "mean_change_pval_exp", "mean_change_pval_exp",
    "mean_change_pval_nexp", "mean_change_pval_nexp",
    # the t or F that compares the changes of the two groups, and their p-values
    "reverse_student_t_change", "student_t_change",
    "reverse_student_t_change_pval", "student_t_change_pval",
    "reverse_anova_f_change", "anova_f_change",
    "reverse_anova_f_change_pval", "anova_f_change_pval",
    "reverse_etasq_change", "etasq_change",
    # the difference of the mean changes of the two groups with its dispersion, and a d or g that
    # compares their changes with its standardizer (R/es_from_CHANGE_D.R)
    "reverse_md_change", "md_change", "md_change_se", "md_change_ci_lo", "md_change_ci_up",
    "md_change_pval",
    "reverse_cohen_d_change", "cohen_d_change", "reverse_hedges_g_change", "hedges_g_change",
    "cohen_d_change_type",
    # the difference between the two groups in slope, with its dispersion and the length of the
    # period (R/es_from_SLOPE.R)
    "reverse_slope_md", "slope_md", "slope_md_se", "slope_md_ci_lo", "slope_md_ci_up", "slope_md_t",
    "slope_md_pval", "slope_duration",
    # the z, U and p-value of a Mann-Whitney test of two groups, and the z, U and p-value of such
    # a test on their changes (R/es_from_MANN_WHITNEY.R)
    "reverse_mann_whitney_z", "mann_whitney_z",
    "reverse_mann_whitney_u", "mann_whitney_u",
    "reverse_mann_whitney_pval", "mann_whitney_pval", "mann_whitney_pval_exact",
    "reverse_mann_whitney_z_change", "mann_whitney_z_change",
    "reverse_mann_whitney_u_change", "mann_whitney_u_change",
    "reverse_mann_whitney_pval_change", "mann_whitney_pval_change",
    "mann_whitney_pval_change_exact",

    "r_pre_post_exp", "r_pre_post_nexp",
    "paired_t_exp", "paired_t_nexp", "reverse_paired_t",
    "paired_t_pval_exp", "paired_t_pval_nexp", "reverse_paired_t_pval",
    "reverse_paired_t_pval_exp", "reverse_paired_t_pval_nexp",
    "paired_f_exp", "paired_f_nexp", "reverse_paired_f",
    "reverse_paired_f_exp", "reverse_paired_f_nexp",
    "paired_f_pval_exp", "paired_f_pval_nexp", "reverse_paired_f_pval",
    "reverse_paired_f_pval_exp", "reverse_paired_f_pval_nexp",
    # within-group d / g reported by the study, and how it was standardized
    "paired_d_exp", "paired_d_nexp", "reverse_paired_d",
    "paired_g_exp", "paired_g_nexp", "reverse_paired_g",
    "paired_d_type",
    # plot
    "reverse_plot_means",
    "plot_mean_exp", "plot_mean_nexp",
    "plot_mean_sd_lo_exp", "plot_mean_sd_lo_nexp",
    "plot_mean_sd_up_exp", "plot_mean_sd_up_nexp",
    "plot_mean_se_lo_exp", "plot_mean_se_lo_nexp",
    "plot_mean_se_up_exp", "plot_mean_se_up_nexp",
    "plot_mean_ci_lo_exp", "plot_mean_ci_lo_nexp",
    "plot_mean_ci_up_exp", "plot_mean_ci_up_nexp",
    # ADJUSTED input
    "user_es_original_measure_adj",
    "user_es_target_measure_adj",
    "user_es_adj",
    "user_se_adj",
    "user_ci_lo_adj",
    "user_ci_up_adj",
    "user_pval_adj",
    "reverse_user_es_adj",
    "cohen_d_adj",
    "etasq_adj", "reverse_etasq_adj",
    # ANCOVA
    "reverse_ancova_means", "ancova_mean_sd_pooled", "cov_outcome_r", "n_cov_ancova",
    "cov_ancova_f", "cov_ancova_t",
    "ancova_mean_exp", "ancova_mean_nexp",
    "ancova_mean_sd_exp", "ancova_mean_sd_nexp",
    "ancova_mean_se_exp", "ancova_mean_se_nexp",
    "ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp",
    "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp",
    "ancova_mean_pre_exp", "ancova_mean_pre_nexp",
    "ancova_mean_pre_se_exp", "ancova_mean_pre_se_nexp",
    "ancova_mean_pre_ci_lo_exp", "ancova_mean_pre_ci_up_exp",
    "ancova_mean_pre_ci_lo_nexp", "ancova_mean_pre_ci_up_nexp",
    "reverse_ancova_t", "ancova_t",
    "reverse_ancova_f", "ancova_f",
    "reverse_ancova_t_pval", "ancova_t_pval",
    "reverse_ancova_f_pval", "ancova_f_pval",
    "reverse_ancova_md", "ancova_md", "ancova_md_sd", "ancova_md_se",
    "ancova_md_ci_lo", "ancova_md_ci_up",
    "ancova_md_pval",
    # plot
    "reverse_plot_ancova_means",
    "plot_ancova_mean_exp", "plot_ancova_mean_nexp",
    "plot_ancova_mean_sd_lo_exp", "plot_ancova_mean_sd_lo_nexp",
    "plot_ancova_mean_sd_up_exp", "plot_ancova_mean_sd_up_nexp",
    "plot_ancova_mean_se_lo_exp", "plot_ancova_mean_se_lo_nexp",
    "plot_ancova_mean_se_up_exp", "plot_ancova_mean_se_up_nexp",
    "plot_ancova_mean_ci_lo_exp", "plot_ancova_mean_ci_lo_nexp",
    "plot_ancova_mean_ci_up_exp", "plot_ancova_mean_ci_up_nexp",

    # variability
    "reverse_means_variability", "reverse_means_change_variability",

    # 2x2 table
    "reverse_2x2", "baseline_risk", "baseline_rate", "small_margin_prop",
    "n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp",
    "reverse_prop", "prop_cases_exp", "prop_cases_nexp",
    "n_cases", "n_controls",
    # ordered categories (2026-12-29)
    "reverse_ordinal", .ordinal_cols("exp"), .ordinal_cols("nexp"), "n_cat_improved",
    # single-group proportion
    "prop",
    # or
    "reverse_or", "or", "logor", "logor_se", "or_ci_lo", "or_ci_up", "logor_ci_lo", "logor_ci_up",
    # (one direction flag per estimate column, read by every route that reads the estimate: the
    # flags of the p-value and Wald routes are gone, QH9 of the broad audit of 59f8bb0)
    "or_pval",
    "logreg_t",
    # rr
    "reverse_rr", "rr", "logrr", "logrr_se",
    "rr_ci_lo", "rr_ci_up", "logrr_ci_lo", "logrr_ci_up",
    "rr_pval",
    # rd (risk difference)
    "reverse_rd", "rd", "rd_se",
    "rd_ci_lo", "rd_ci_up",
    "rd_pval",
    # X2, PHI, COR PB
    "reverse_chisq", "chisq", "reverse_chisq_pval", "chisq_pval",
    "yates_chisq",
    "reverse_phi", "phi", #"reverse_phi_pval", "phi_pval",
    # r
    "reverse_pearson_r", "pearson_r", "reverse_fisher_z", "fisher_z",
    "unit_increase_iv",
    "unit_type",
    "sd_iv",
    # survival
    "time_exp", "time_nexp", "reverse_irr",
    # correlation (Spearman)
    "reverse_spearman_r", "spearman_r",
    # psychometrics
    "cronbach_alpha", "cronbach_alpha_se", "cronbach_alpha_ci_lo",
    "cronbach_alpha_ci_up", "n_items",
    "n_response_categories", "scale_mean", "item_min", "item_max", "scale_metric",
    # the possible range of the score the means are on, and the instrument they come from
    "score_min_possible", "score_max_possible", "instrument",
    "omega", "omega_se", "omega_ci_lo", "omega_ci_up", "omega_type", "omega_estimator",
    "omega_matrix",
    "icc", "icc_se", "icc_ci_lo", "icc_ci_up", "n_measurements", "icc_type",
    # measurement error (measure = "sem")
    "sem", "sem_se", "sem_ci_lo", "sem_ci_up", "sem_basis",
    "sdc", "sdc_level", "sdc_ci_lo", "sdc_ci_up",
    # the confidence level of every interval of the row (95 when blank)
    "ci_level",
    "sd_diff", "loa_lo", "loa_up", "scale_sd", "scale_sd_n", "retest_mean_diff",
    "alpha_type",
    "discard",
    # multi-arm trial pooling
    "pool_side"
  )

  expected_cols_type <- ifelse(grepl("study_id", expected_cols, fixed = TRUE) |
    grepl("info_expected", expected_cols, fixed = TRUE) |
    grepl("author", expected_cols, fixed = TRUE) |
    grepl("year", expected_cols, fixed = TRUE) |
    grepl("predictor", expected_cols, fixed = TRUE) |
    grepl("outcome", expected_cols, fixed = TRUE) |
    grepl("measure", expected_cols, fixed = TRUE) |
    grepl("unit_type", expected_cols, fixed = TRUE) |
    grepl("icc_type", expected_cols, fixed = TRUE) |
    grepl("discard", expected_cols, fixed = TRUE),
  "char", "numeric"
  )

  # Set reverse_* and discard columns to logical type
  expected_cols_type[grepl("reverse", expected_cols, fixed = TRUE)] <- "logical"
  expected_cols_type[grepl("discard", expected_cols, fixed = TRUE)] <- "logical"

  expected_cols_type[which(expected_cols == "cov_outcome_r")] <- "numeric"
  # n_measurements contains "measure", so the grepl above would otherwise type it
  # "char"; force it numeric. n_items matches no char-triggering grepl, so its override
  # is a harmless guard kept for symmetry.
  expected_cols_type[which(expected_cols == "n_measurements")] <- "numeric"
  expected_cols_type[which(expected_cols == "n_items")] <- "numeric"
  # V44's two inputs. Neither matches a char-triggering grepl, so these are guards like
  # n_items, but they are the columns the floor-effect flag would go dark on, without
  # saying so, if a future pattern ever started matching them.
  expected_cols_type[which(expected_cols == "n_response_categories")] <- "numeric"
  expected_cols_type[which(expected_cols == "scale_mean")] <- "numeric"
  expected_cols_type[which(expected_cols == "item_min")] <- "numeric"
  expected_cols_type[which(expected_cols == "item_max")] <- "numeric"
  expected_cols_type[which(expected_cols == "score_min_possible")] <- "numeric"
  expected_cols_type[which(expected_cols == "score_max_possible")] <- "numeric"
  # the name of the instrument (V27 compares the SDs of one instrument): text
  expected_cols_type[which(expected_cols == "instrument")] <- "char"
  # Character estimand/provenance labels. The automatic grepl() detection above types
  # anything it does not recognise as numeric, so without an override here the column
  # RAISES on first use -- "Non-numeric characters in column ..." out of the type check
  # -- naming the column. (An earlier version of this comment said "every value becomes
  # NA". Measured: it does not. A registered numeric column given text errors; it does
  # not coerce silently. Loud is the right behaviour, but the error lands on the user,
  # which is what tests/testthat/test-column-type-declarations.R exists to move to CI:
  # it derives the expected type from the sheet's own "- character" suffix, so a column
  # added later is covered without anyone remembering to update it.)
  expected_cols_type[which(expected_cols == "omega_type")] <- "char"
  expected_cols_type[which(expected_cols == "omega_estimator")] <- "char"
  expected_cols_type[which(expected_cols == "omega_matrix")] <- "char"
  expected_cols_type[which(expected_cols == "sem_basis")] <- "char"
  expected_cols_type[which(expected_cols == "alpha_type")] <- "char"
  expected_cols_type[which(expected_cols == "scale_metric")] <- "char"
  # the standardizer of a within-group d or g reported by the study ("change_score" /
  # "raw_score"): matched by none of the patterns above
  expected_cols_type[which(expected_cols == "paired_d_type")] <- "char"
  # the standardizer of a d or g comparing the changes of two groups, read with the labels of
  # paired_d_type (R/es_from_CHANGE_D.R)
  expected_cols_type[which(expected_cols == "cohen_d_change_type")] <- "char"
  # numeric already by the fall-through, forced like n_items so a future pattern cannot
  # turn the lot-3 inputs of V62 (scale_sd_n) and the agreement SEM (retest_mean_diff)
  expected_cols_type[which(expected_cols == "scale_sd_n")] <- "numeric"
  expected_cols_type[which(expected_cols == "retest_mean_diff")] <- "numeric"
  expected_cols_type[which(expected_cols == "pool_side")] <- "char"
  # per-row Yates flag for chi-square back-derivation
  expected_cols_type[which(expected_cols == "yates_chisq")] <- "logical"
  # whether a Mann-Whitney p-value is exact (question 7 of the Mann-Whitney batch, 2026-11-29):
  # matched by no pattern above, so numeric by the fall-through without this line
  expected_cols_type[which(expected_cols == "mann_whitney_pval_exact")] <- "logical"
  # and whether that of a Mann-Whitney test of the changes is (2026-12-01)
  expected_cols_type[which(expected_cols == "mann_whitney_pval_change_exact")] <- "logical"
  # View(cbind(expected_cols, expected_cols_type))
  # colnames(x) <- tolower(colnames(x))

  # The rows marked in the `discard` column are removed AFTER the logical columns are
  # read (below): the removal used to come first, with a vocabulary of its own ("yes",
  # "Yes", "remove", "removed", TRUE), so discard = 1, "YES", "y", "true" or "T" kept the
  # row in the analysis, while the same codes are read as TRUE in every reverse_* column
  # (audit 2026-11-02, G-02). The message naming the removed rows was built and never
  # shown (H-07); it is now a warning.

  # A column whose name is that of a column of the sheet up to case, dots, spaces or hyphens
  # (Mean_SD_exp, mean.sd.exp, N_exp) is not read, and nothing said so: the row took another
  # method or gave no estimate, and the guidance asked to "add" the column the user believed
  # entered (maintainer, QH15 of the broad audit of 59f8bb0, hH-06). One warning names them,
  # nothing is renamed (the column stays a moderator, as any unknown column).
  .near <- .column_near_misses(colnames(x), expected_cols)
  if (length(.near)) {
    warning("These columns are not read, because their names match a column of ",
            "data_extraction_sheet() only when case, dots, spaces and hyphens are ignored. ",
            "Rename them to be read: ",
            paste(sprintf("'%s' -> '%s'", names(.near), .near), collapse = ", "), ".",
            call. = FALSE)
  }

  # The direction flags of the p-value and Wald routes are gone: each estimate column has one
  # flag, read by every route that reads it (maintainer, QH9 of the broad audit of 59f8bb0,
  # hF-04). A sheet that still carries one with a TRUE is told where it goes, since its rows
  # would otherwise change direction with nothing said.
  for (old in intersect(names(.retired_direction_columns), colnames(x))) {
    on <- which(.read_logical_cells(x[[old]]) %in% TRUE)
    if (!length(on)) next
    warning(sprintf(paste0(
      "Column '%s' is not read: the direction of an estimate is set by its own column (%s), on ",
      "every route that reads it. Set it to TRUE on row(s) %s if the effect is to be reversed."),
      old, .retired_direction_columns[[old]], paste(on, collapse = ", ")), call. = FALSE)
  }

  # set as NA columns not included in the dataset
  for (col in expected_cols) {
    if (!(col %in% colnames(x))) {
      x[, col] <- NA
    }
  }

  #### set "na" or blank as NA
  # The missing-value spellings only. The infinity spellings used to be in this list
  # too, applied to the WHOLE frame, so a study_id of 'inf' became NA (breaking the
  # duplicate-study check and aggregate_df() grouping for that row), while +Inf in a
  # numeric cell vanished with no flag and NaN -- which was not in the list -- aborted
  # the run as a "non-numeric character". Non-finite numbers are handled in the
  # numeric branch below (AUDIT-2026-09-07).
  # Text and factor columns only: comparing the whole frame with "" stopped the run on a
  # user's Date or POSIXct column (what readxl returns for an Excel date), with base R's
  # "character string is not in a standard unambiguous format" naming no column (audit
  # 2026-11-02, G-12). A number or a date cannot hold these spellings anyway.
  for (j in which(vapply(x, function(v) is.character(v) || is.factor(v), logical(1)))) {
    .hit <- !is.na(x[[j]]) & as.character(x[[j]]) %in% .na_cell_spellings
    if (any(.hit)) x[[j]][.hit] <- NA
  }

  #### Convert numerical and logical columns to correct type
  for (j in 1:length(expected_cols)) {
    idx <- which(colnames(x) == expected_cols[j])
    x[, idx] <- as.character(x[, idx])
    if (expected_cols_type[j] == "numeric") {
      # one reading of a numeric column, shared with pool_arms() (.read_numeric_cells(), below)
      x[, idx] <- .read_numeric_cells(x[, idx], expected_cols[j])
    } else if (expected_cols_type[j] == "logical") {
      # convert logical columns to logical format. The cells were cast to character
      # above, and as.logical("1") is NA where as.logical(1) is TRUE, so a reverse_*
      # or discard column coded 1/0 or yes/no (the usual spreadsheet coding) was read
      # as all-FALSE and every requested sign reversal was dropped in silence
      # (AUDIT-2026-09-07). Map the common spellings; warn on anything else.
      raw_l <- tolower(trimws(as.character(x[, idx])))
      # the two words the discard column has always accepted besides yes / TRUE are
      # read too (one vocabulary, .read_logical_cells(), shared with pool_arms())
      lg <- .read_logical_cells(x[, idx], discard = expected_cols[j] == "discard")
      unread <- !is.na(raw_l) & is.na(lg)
      if (any(unread)) {
        # An unreadable cell is read as a blank one. In every logical column a blank is
        # FALSE, except in yates_chisq, where it takes the yates_chisq argument of
        # convert_df(): the warning said FALSE there too, while the row was computed with
        # the argument (Yates-corrected under yates_chisq = TRUE; audit 2026-11-07, mA-06).
        becomes <- if (expected_cols[j] == "yates_chisq") {
          paste0("they are read as blank cells, which take the 'yates_chisq' argument of ",
                 "convert_df()", if (length(yates_chisq) == 1L && !is.na(yates_chisq)) {
                   paste0(" (", if (isTRUE(yates_chisq)) "TRUE" else "FALSE", ")")
                 } else "")
        } else "they are treated as FALSE"
        warning("Column '", colnames(x)[idx], "' holds value(s) that cannot be read as ",
                "TRUE/FALSE ('", paste(unique(raw_l[unread]), collapse = "', '"),
                "'); ", becomes, ". Use TRUE/FALSE, 1/0 or yes/no.",
                call. = FALSE)
      }
      x[, idx] <- lg
      # Set NA values to FALSE for logical columns - except yates_chisq,
      # where NA means "use the scalar yates_chisq default supplied to convert_df()"
      # (handled downstream in main_convert_df.R).
      if (expected_cols[j] != "yates_chisq") {
        x[is.na(x[, idx]), idx] <- FALSE
      }
    }
  }

  # Remove the rows marked in the `discard` column, now read like every logical column
  # (TRUE/FALSE, 1/0, yes/no, y/n, t/f in any case, and "remove" / "removed"). The
  # warning names them by their row number in the dataset passed to convert_df().
  # row_id is then renumbered 1..n over the rows kept: .generate_df() needs
  # row_id == seq_len(nrow(x)) for its dispersion merge, so the warning says so.
  if (any(x$discard %in% TRUE)) {
    removed_rows <- which(x$discard %in% TRUE)
    warning("Row(s) ", paste(removed_rows, collapse = ", "), " of the dataset are marked ",
            "in the 'discard' column and were removed; 'row_id' numbers the ",
            nrow(x) - length(removed_rows), " row(s) kept from 1.", call. = FALSE)
    x <- x[!x$discard %in% TRUE, , drop = FALSE]
    rownames(x) <- NULL
    if (nrow(x) == 0) {
      stop("Every row of the dataset is marked in the 'discard' column: nothing is left ",
           "to convert.", call. = FALSE)
    }
    x$row_id <- seq_len(nrow(x))
  }



  # The S12 rule below holds one level down too (audit 2026-11-06, nD-10): a margin or an
  # arm size is derived only from two cells that are not negative, and an arm size only
  # from two cells that are not both zero (an arm of no participant is not an arm). A
  # cell of -5 beside 45 gave n_exp = 40, which the part-total check then named although
  # the user never entered it, and which the routes read as a known arm size (and
  # n_sample = 90 below); -5 + 10 gave a case margin of 5 that an OR -> RR conversion read.
  # A count of 0 is a valid cell, so 0 + 45 still gives an arm of 45.
  # The table is void when one of its groups is known to be empty or invalid (mA-05 of the
  # audit of 2026-11-07, the rule of the total below): an arm entered as two zero cells, a
  # negative cell (the main session's ruling on F1's question 2 of that audit), or an arm
  # size entered as 0 or fewer. Read on the cells and sizes as entered, before anything is
  # derived from them.
  # A cell that is not a finite number is no count either (audit of the diff 0e78fae..0222fd2,
  # jC-05, the rule .count_or_na() and es_from_2x2() apply): Inf passed the tests '>= 0' below
  # and gave an arm, a margin and a total of Inf, which the Tier-1 non-finite check then named
  # although the user entered only the cell. Such a cell makes the table void like a negative one.
  .cell_ok <- function(v) !is.na(v) & is.finite(v) & v >= 0
  .empty_arm_cells <- with(x, (!is.na(n_cases_exp) & !is.na(n_controls_exp) &
                                 n_cases_exp == 0 & n_controls_exp == 0) |
                             (!is.na(n_cases_nexp) & !is.na(n_controls_nexp) &
                                n_cases_nexp == 0 & n_controls_nexp == 0))
  .invalid_cell <- with(x, (!is.na(n_cases_exp) & !.cell_ok(n_cases_exp)) |
                          (!is.na(n_controls_exp) & !.cell_ok(n_controls_exp)) |
                          (!is.na(n_cases_nexp) & !.cell_ok(n_cases_nexp)) |
                          (!is.na(n_controls_nexp) & !.cell_ok(n_controls_nexp)))
  .void_cells <- .empty_arm_cells | .invalid_cell
  .void_entered_arm <- with(x, (!is.na(n_exp) & !(is.finite(n_exp) & n_exp > 0)) |
                              (!is.na(n_nexp) & !(is.finite(n_nexp) & n_nexp > 0)))
  # No margin is derived from the cells of a void table: an arm of two zero cells, a cell that
  # is negative or not finite, or an arm size entered as 0 or fewer (audit 2026-11-07b, kC-01
  # and QD = B of kC-02; jB-05 of the audit of the diff 0e78fae..0222fd2). Such margins gave no
  # total here, but the OR and RR routes completed the missing arm from them and rebuilt the
  # total (cells 0 / 0 beside 8 / 22: n_exp = 30 - 30 = 0 and N = 30, a g and a converted risk
  # ratio from a table with no exposed participant). The other margin of a table with a negative
  # cell (-2 / 30 and 10 / 40 gave n_controls = 70) was derived too, and the input check that
  # sets aside the margins beside such cells then named it as entered. The margins the user
  # entered are kept.
  .cells_give_margins <- !.void_cells & !.void_entered_arm
  # What is derived here, and from what, for the input checks of convert_df() (interface I-4 of
  # the corrections of the audit of the diff 0e78fae..0222fd2, jC-01): a check that sets an arm,
  # a margin or a cell to missing sets the sizes derived from it to missing too, and says so,
  # while a size the user entered stays. "" for a size entered or left missing.
  .was_na <- lapply(c(n_cases = "n_cases", n_controls = "n_controls", n_exp = "n_exp",
                      n_nexp = "n_nexp", n_sample = "n_sample"), function(cc) is.na(x[[cc]]))
  x$n_cases <- with(x, ifelse(is.na(n_cases) & .cell_ok(n_cases_exp) & .cell_ok(n_cases_nexp) &
                                .cells_give_margins,
    n_cases_exp + n_cases_nexp,
    n_cases
  ))
  x$n_controls <- with(x, ifelse(is.na(n_controls) & .cell_ok(n_controls_exp) &
                                   .cell_ok(n_controls_nexp) & .cells_give_margins,
    n_controls_exp + n_controls_nexp,
    n_controls
  ))
  x$n_exp <- with(x, ifelse(is.na(n_exp) & .cell_ok(n_cases_exp) & .cell_ok(n_controls_exp) &
                              n_cases_exp + n_controls_exp > 0,
    n_cases_exp + n_controls_exp,
    n_exp
  ))
  x$n_nexp <- with(x, ifelse(is.na(n_nexp) & .cell_ok(n_cases_nexp) & .cell_ok(n_controls_nexp) &
                               n_cases_nexp + n_controls_nexp > 0,
    n_cases_nexp + n_controls_nexp,
    n_nexp
  ))
  # A total is derived only from two groups with participants, or from two counts that
  # are not negative and not both zero (decided by the maintainer, 2026-11-05, S12): the
  # sum of an invalid group (0 + 50, or -10 + 50) was read by the routes as a known total,
  # and the part-total check then named a total the user never entered.
  # Nor from the margins of a table with a group known to be empty or invalid (audit
  # 2026-11-07, mA-05): an arm entered as two zero cells beside 0 / 50 kept its margins of
  # 0 and 50 (a margin of 0 is data, Q-P1-1), whose total of 50 a chi-square route then read
  # (r = 0.224 beside the message that the table gives no effect size); an n_exp of 0 or
  # fewer entered beside the margins did the same. The group is empty or invalid whether it
  # is entered as an arm size or as its two cells.
  # an arm with a negative cell is invalid too (same rule, the question 2 of F1 of the
  # audit of 2026-11-07, applied by the main session): its cells give no total
  # Two margins the user ENTERED give their total beside an arm size entered as 0 or fewer
  # (QD = B of the audit of 2026-11-07b, kC-02: the margins do not depend on the arm, and
  # n_cases 31 / n_controls 69 beside n_exp = 0 and n_nexp 60 lost the proportion 0.31 and the
  # r of a chi-square); the clause of the entered arm holds for margins drawn from the cells,
  # which are not drawn then (above). The total of the margins is read by .margin_total(),
  # which the OR and RR routes use too: margins whose total equals a known group (10 + 40
  # beside n_nexp = 50) leave the other group empty and give no total (kC-01); a total below
  # a known group is derived, for the part-total check of convert_df() to name (below = FALSE).
  # Two arms or two margins that are not finite give no total (jC-05): an n_exp of Inf gave an
  # n_sample of Inf that the non-finite check then named although the user never entered it.
  .arms_total <- with(x, !is.na(n_exp) & !is.na(n_nexp) & is.finite(n_exp) & is.finite(n_nexp) &
                         n_exp > 0 & n_nexp > 0)
  .mg_total <- with(x, .margin_total(n_cases, n_controls, n_exp, n_nexp, below = FALSE))
  .mg_total[!is.finite(.mg_total)] <- NA_real_
  x$n_sample <- with(x, ifelse(is.na(n_sample) & .arms_total,
    n_exp + n_nexp,
    ifelse(is.na(n_sample) & !.void_cells, .mg_total, n_sample)
  ))
  .derived_sizes <- data.frame(
    n_exp = ifelse(.was_na$n_exp & !is.na(x$n_exp), "cells", ""),
    n_nexp = ifelse(.was_na$n_nexp & !is.na(x$n_nexp), "cells", ""),
    n_cases = ifelse(.was_na$n_cases & !is.na(x$n_cases), "cells", ""),
    n_controls = ifelse(.was_na$n_controls & !is.na(x$n_controls), "cells", ""),
    n_sample = ifelse(.was_na$n_sample & !is.na(x$n_sample),
                      ifelse(.arms_total, "arms", "margins"), ""),
    stringsAsFactors = FALSE)

  col_names <- c(
    "all_info", "measure", "info_measure", "n_estimations", "es_selected", "info_used",
    "es", "se", "es_ci_lo", "es_ci_up",
    "min_info", "min_es_value", "min_es_se", "min_es_ci_lo", "min_es_ci_up",
    "max_info", "max_es_value", "max_es_se", "max_es_ci_lo", "max_es_ci_up",
    "diff_min_max", "overlap_min_max", "dispersion_es"
  )

  if (split_adjusted == TRUE & format == "wide" & main_es == TRUE) {
    res_crude <- data.frame(matrix(NA, nrow = nrow(x), ncol = length(col_names)))
    colnames(res_crude) <- paste0(col_names, "_crude")

    res_adjusted <- data.frame(matrix(NA, nrow = nrow(x), ncol = length(col_names)))
    colnames(res_adjusted) <- paste0(col_names, "_adjusted")

    res <- cbind(
      x[, c("row_id", "study_id", "author", "year", "predictor", "outcome", "info_expected")],
      res_crude, res_adjusted,
      subset(x, select = -c(row_id, study_id, author, year, predictor, outcome, info_expected))
    )
  } else {#if ((split_adjusted == TRUE & format == "long") | main_es == FALSE) {
    res_crude <- data.frame(matrix(NA, nrow = nrow(x), ncol = length(col_names)))
    colnames(res_crude) <- col_names
    res <- cbind(
      x[, c("row_id", "study_id", "author", "year", "predictor", "outcome", "info_expected")],
      adjusted_input = NA,
      res_crude,
      subset(x, select = -c(row_id, study_id, author, year, predictor, outcome, info_expected))
    )
  }

  # read by .validate_input_data() (I-4), which removes it from the data it returns
  attr(res, "derived_sizes") <- .derived_sizes
  return(res)
}

# The direction flags of the p-value and Wald routes, gone (QH9 of the broad audit of 59f8bb0,
# hF-04), with the column that sets the direction in their place, as the warning of .check_data()
# names it
.retired_direction_columns <- c(
  reverse_or_pval = "'reverse_or'",
  reverse_logreg_t = "'reverse_or' for an odds ratio, 'reverse_rr' for a risk ratio",
  reverse_rr_pval = "'reverse_rr'",
  reverse_rd_pval = "'reverse_rd'",
  reverse_linreg_b_pval = "'reverse_linreg_b'")

# The columns of `have` that are not columns of the sheet (`expected`) but match one once case,
# dots, spaces, hyphens and underscores runs are folded (QH15 of the broad audit of 59f8bb0,
# hH-06): a named character vector, the sheet's name for each, named by the column as entered.
.column_near_misses <- function(have, expected) {
  fold <- function(v) gsub("[._ -]+", "_", tolower(trimws(v)))
  unk <- setdiff(have, expected)
  if (!length(unk)) return(character(0))
  m <- match(fold(unk), fold(expected))
  hit <- !is.na(m)
  stats::setNames(expected[m[hit]], unk[hit])
}

# The TRUE / FALSE vocabulary of the logical columns (reverse_*, discard, ...), as
# .check_data() reads them: TRUE, 1, yes, y, t and FALSE, 0, no, n, f, in any case and
# with surrounding spaces; "remove" / "removed" count as TRUE for the discard column. NA
# for a blank or an unreadable cell. pool_arms() reads discard and the reverse flags
# with it before .check_data() has run (audit 2026-11-06, nA-13 and nA-21), so the two
# cannot read one cell two ways.
.read_logical_cells <- function(v, discard = FALSE) {
  raw_l <- tolower(trimws(as.character(v)))
  lg <- rep(NA, length(raw_l))
  lg[raw_l %in% c("1", "true", "t", "yes", "y")] <- TRUE
  lg[raw_l %in% c("0", "false", "f", "no", "n")] <- FALSE
  if (isTRUE(discard)) lg[raw_l %in% c("remove", "removed")] <- TRUE
  lg
}

# A flag argument of a route in a direct call (a reverse_* flag, mann_whitney_pval_exact): a
# logical or a number is read as R reads it; a text or a factor is read with the vocabulary of the
# logical columns, .read_logical_cells(), so a direct call reads "yes" as convert_df() reads the
# same cell. A word that is neither TRUE nor FALSE gives one warning naming the argument and is
# read as FALSE, the default, as a blank is (yC-01 and yC-03 of the verification of the change-t
# and Mann-Whitney batches, 2026-11-29: "yes" was read FALSE in silence by the routes of the two
# batches and by the four routes of a paired d or g). Returns a logical vector without NA, NULL
# for NULL.
.read_flag_argument <- function(v, arg, fn = NULL) {
  if (is.null(v)) return(NULL)
  if (is.character(v) || is.factor(v)) {
    raw <- as.character(v)
    lg <- .read_logical_cells(raw)
    bad <- which(is.na(lg) & !is.na(raw) & nzchar(trimws(raw)) &
                   !trimws(raw) %in% .na_cell_spellings)
    if (length(bad)) {
      vals <- unique(raw[bad])
      warning(sprintf(
        "%s'%s' %s %s (row%s %s) %s neither TRUE nor FALSE, so read as FALSE.",
        if (is.null(fn)) "" else paste0(fn, "(): "), arg,
        if (length(vals) > 1) "values" else "value",
        paste0("'", vals, "'", collapse = ", "),
        if (length(bad) > 1) "s" else "", paste(bad, collapse = ", "),
        if (length(vals) > 1) "are" else "is"), call. = FALSE)
    }
    v <- lg
  }
  out <- as.logical(v)
  out[is.na(out)] <- FALSE
  out
}

# The spellings of a missing cell in a text or factor column, read as NA by .check_data() (in
# every such column) and by .read_numeric_cells().
.na_cell_spellings <- c("", " ", "na", "NA", "n/a", "N/A")

# The reading of a numeric input column, as .check_data() reads every registered numeric column;
# shared with pool_arms(), which reads its columns before .check_data() has run (H-C5-2 of the
# corrections of the audit of the diff 0e78fae..0222fd2, with jC-06). A missing spelling and
# "NaN" are NA; a column with a cell holding both '.' and ',' stops the run; a decimal comma is
# converted to a point with a warning; a cell that is not a number stops the run. The messages
# name the column `col` and the rows by their position in `v`, after `prefix` (the calling
# function, "" for convert_df()). NaN is R's own numeric missing value (is.na(NaN) is TRUE) and
# arises from ordinary preprocessing (0/0, sqrt of a negative variance), so it is read as NA.
# as.numeric() parses "Inf"/"inf"/"infinity" itself: a non-finite value stays numeric, for the
# input checks of convert_df() to name ([INVALID] Non-finite input) rather than lose.
# Returns a numeric vector of the length of `v`.
.read_numeric_cells <- function(v, col, prefix = "") {
  v <- as.character(v)
  v[!is.na(v) & v %in% .na_cell_spellings] <- NA
  if (any(grepl("\\.", v) & grepl(",", v))) {
    commas_and_points <- which(grepl("\\.", v) & grepl(",", v))
    stop(prefix, "Column '", col, "' contains both '.' and ',' (row(s) ",
         paste(commas_and_points, collapse = ", "), "): use a single decimal separator.",
         call. = FALSE)
  } else if (any(grepl(",", v))) {
    commas <- which(grepl(",", v))
    warning(prefix, "A ',' has been converted to a '.' in column '", col,
            "' (row(s) ", paste(commas, collapse = ", "), ").", call. = FALSE)
    v <- gsub(",", ".", v)
  }
  v[!is.na(v) & tolower(trimws(v)) %in% c("nan", "na.n")] <- NA
  parsed <- suppressWarnings(as.numeric(v))
  not_num_i <- which(!is.na(v) & is.na(parsed) & !is.nan(parsed))
  if (length(not_num_i) > 0) {
    stop(prefix, "Non-numeric characters ('", paste(unique(v[not_num_i]), collapse = "', '"),
         "') in the numeric column '", col, "' (row(s) ",
         paste(not_num_i, collapse = ", "), ").", call. = FALSE)
  }
  parsed[is.nan(parsed)] <- NA
  parsed
}
# rio::export(data.frame(do.call(rbind, lapply(object, function(x) x[1, "info_used"]))),
#             "possible_inputs.xlsx", overwrite = TRUE)

# if (es_adj == "separate" & !is.na(es_adj)) {
#
#   # we extract information on ES already given by the users
#   if ("es_crude" %in% colnames(x) & "se_crude" %in% colnames(x)) {
#     user_input_es_crd = x$es_crude
#     user_input_se_crd = x$se_crude
#   } else {
#     es_crude = se_crude = rep(NA_real_, nrow(x))
#   }
#
#   if ("es_adjusted" %in% colnames(x) & "se_adjusted" %in% colnames(x)) {
#     user_input_es_adj = x$es_adjusted
#     user_input_se_adj = x$se_adjusted
#   } else {
#     es_adjusted = se_adjusted = rep(NA_real_, nrow(x))
#   }
#
#   res_return_crude <- data.frame(matrix(NA, nrow = nrow(x), ncol = length(col_names)))
#   colnames(res_return_crude) <- paste0(col_names, "_crude")
#
#   res_return_adjusted <- data.frame(matrix(NA, nrow = nrow(x), ncol = length(col_names)))
#   colnames(res_return_adjusted) <- paste0(col_names, "_adjusted")
#
#   res_return = cbind(res_return_crude, res_return_adjusted)
#
# } else {
#
#   # we extract information on ES already given by the users
#   if ("es" %in% colnames(x) & "se" %in% colnames(x)) {
#     user_input_es = x$es
#     user_input_se = x$se
#   } else {
#     es_crude = se_crude = rep(NA_real_, nrow(x))
#   }
#   res_return <- data.frame(matrix(NA, nrow = nrow(x), ncol = length(col_names)))
#   colnames(res_return) <- col_names
# }
#
# res = cbind(res_return, subset(x, select = -c(row_id)))
# attr(res, "user_input_es") <- user_input_es
# attr(res, "user_input_se") <- user_input_se
# attr(res, "user_input_es_crd") <- user_input_es_crd
# attr(res, "user_input_se_crd") <- user_input_se_crd
# attr(res, "user_input_es_adj") <- user_input_es_adj
# attr(res, "user_input_se_adj") <- user_input_se_adj
# attr(res, "user_input_se_adj") <- user_input_se_adj
