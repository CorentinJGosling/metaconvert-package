#' Create a data extraction sheet
#'
#' Creates an empty data extraction sheet with the column names that [convert_df()]
#' recognizes, and a description of what to enter in each. Fill
#' in one row per comparison, then pass the sheet to [convert_df()].
#'
#' @param name Name of the file to create, without its extension (default
#'   `"mcv_data_extraction"`). It is ignored when `extension = "data.frame"`
#' @param measure Effect size measure of the sheet, one of "d", "g", "md", "dw", "gw", "mdw", "r", "z", "rp", "zp", "or", "rr", "irr", "hr", "logor", "logrr", "logirr", "loghr", "logvr", "logcvr", "nnt", "rd", "prop", "alpha", "omega", "icc", "sem" (standard error of measurement), or "all" for every column (default "d")
#' @param extension `"data.frame"` (the default) returns the sheet in R. `".xlsx"`,
#'   `".csv"` or `".txt"` writes it to a file of that format in the working directory
#'   (see Details)
#' @param type_of_measure Input data to include. `"natural"` (the default) includes the input
#'   data from which `measure` is estimated directly, and `"natural+converted"` also those
#'   that metaConvert converts into `measure`, such as a 2x2 table or an odds ratio for
#'   `measure = "d"`
#' @param verbose If `TRUE` (the default), the function prints the location of the file
#'   it creates
#' @param overwrite If `TRUE`, a file of the same name that already exists is replaced. By
#'   default it is not, and the function stops with an error that names the file
#'
#' @details
#' With a specific measure, such as `measure = "g"`, the sheet contains only the columns of
#' the methods that estimate this measure directly. A sheet for `measure = "d"`, for example, has no columns for a
#' 2x2 table, because [convert_df()] converts such a table into a d only through the odds
#' ratio it estimates.
#'
#' Use `type_of_measure = "natural+converted"` to include such columns, and `measure = "all"`
#' to obtain every column. Use the sheet with the tables of input data of each measure at
#' <https://metaconvert.org/input.html>.
#'
#' ## Extension
#' With the default `extension = "data.frame"`, the sheet is returned in R and no file is
#' written. With a file extension, the sheet is written to the working directory as `name`
#' followed by the extension, so `extension = ".xlsx"` writes `mcv_data_extraction.xlsx`
#' unless you give another `name`.
#'
#' A file that already exists is replaced only with `overwrite = TRUE`.
#'
#' @return
#' With `extension = "data.frame"`, a data frame with one column per input and
#' one row describing what to enter in each column. With another extension, the
#' sheet is written to a file in the working directory.
#'
#' @md
#'
#' @export data_extraction_sheet
#'
#' @examples
#' data_extraction_sheet(measure = "md", extension = "data.frame")
data_extraction_sheet <- function(measure = c("d", "g", "md", "dw", "gw", "mdw",
                                              "r", "z", "rp", "zp",
                                              "or", "rr", "irr", "hr",
                                              "logor", "logrr", "logirr", "loghr",
                                              "logvr", "logcvr", "nnt", "rd",
                                              "prop", "alpha", "omega", "icc", "sem",
                                              "all"),
                                  type_of_measure = c("natural", "natural+converted"),
                                  name = "mcv_data_extraction",
                                  extension = c("data.frame", ".txt", ".csv", ".xlsx"),
                                  verbose = TRUE,
                                  overwrite = FALSE
                                  ) {
  # case and surrounding spaces folded, a factor read by its label, NA, a vector or an empty
  # value refused on one line naming the argument (broad audit of 59f8bb0, hX-03 / hX-04:
  # 'OR' and 'Natural' stopped, factor('alpha') gave the sheet of another measure, 3 the
  # sheet of the third)
  type_of_measure = .sheet_option(type_of_measure, "type_of_measure",
                                  c("natural", "natural+converted"), !missing(type_of_measure))
  extension = .sheet_extension(extension, !missing(extension))
  measure = .sheet_option(measure, "measure", eval(formals(data_extraction_sheet)$measure),
                          !missing(measure))
  verbose = .validate_flag_argument(verbose, "verbose")
  # a file that exists is replaced only on request (tA-01 of the submission audit of 2.0.2)
  overwrite = .validate_flag_argument(overwrite, "overwrite")
  if (extension != "data.frame") {
    .refuse_existing_file(paste0(name, extension), overwrite, "data_extraction_sheet")
  }
  # A misspelt value used to fall through to the natural+converted sheet in silence,
  # while see_input_data() refuses the same string (audit 2026-09-13, P2-15).
  if (!is.character(type_of_measure) || is.na(type_of_measure) ||
      !type_of_measure %in% c("natural", "natural+converted")) {
    stop("Incorrect type_of_measure: ", type_of_measure,
         ". Possible inputs are 'natural' and 'natural+converted'.", call. = FALSE)
  }

  # The supported set is read off the argument's own choices vector rather than
  # re-typed, so the guard at the end of the dispatch chain cannot drift away from
  # what the help page promises (the way see_input_data()'s hard-coded exclusion
  # list did).
  supported_measures = eval(formals(data_extraction_sheet)$measure)

  # "logor"/"logrr"/"logirr"/"loghr" are convert_df()'s own names for the four ratio
  # measures, so a user who starts from that vocabulary asks for them here too. They
  # take exactly the same input columns as "or"/"rr"/"irr"/"hr", so they are aliased
  # onto those blocks rather than duplicated in the chain below.
  measure = switch(measure,
                   logor = "or", logrr = "rr", logirr = "irr", loghr = "hr",
                   measure)

  # The sixth name is "info_expected", not "all_info_expected". .check_data()
  # (R/internal_check_data.R:47) and summary() (R/functions_summary.R:598) both read
  # "info_expected", and that string appears nowhere else in the package. Emitting
  # "all_info_expected" here would mean a user who filled the sheet exactly as
  # generated had the value discarded without a message: .check_data() would
  # manufacture an all-NA info_expected and functions_summary.R would drop it, so the
  # documented column (man/summary.metaConvert.Rd) would never populate for anyone using
  # the generated sheet. Pinned by tests/testthat/test-extraction-sheet-column-names.R.
  cols_req = c("study_id", "author", "year", "predictor", "outcome", "info_expected")
  inf_req = c("unique ID for each study - numeric/character",
              "first author name - numeric/character",
              "year of publication - numeric/character",
              "intervention/exposure - numeric/character",
              "outcome - numeric/character",
              "expected input data leading to an effect size estimate - character")

  cols_sample = "n_sample"
  inf_sample = c("total number of participants - numeric")

  cols_exposed = c("n_exp", "n_nexp")
  inf_exposed = c("number of participants in the exposed/experimental group - numeric",
                  "number of participants in the non-exposed/non-experimental group - numeric")

  cols_cases = c("n_cases", "n_controls")
  inf_cases = c("number of cases/events across exposed/non-exposed groups - numeric",
                "number of controls/no-event across exposed/non-exposed groups - numeric")

  cols_input_crude = c("reverse_user_es_crude",
    "user_es_original_measure_crude",
    "user_es_target_measure_crude",
    "user_es_crude",
    "user_se_crude",
    "user_ci_lo_crude",
    "user_ci_up_crude")
  inf_input_crude = c("TRUE to reverse the direction of the effect size entered and of its CI: its sign changes (a ratio becomes 1/x, a proportion 1 - p), and a reliability coefficient or an SEM is left as entered - logical",
                      "type of ES provided: d, g, or, logor, rr, logrr, r, z, rd, etc. - character",
                      "target ES of the conversion, read by es_from_user_crude() only: convert_df() uses its 'measure' argument - character",
                      "value of an effect size: an or, rr, irr or hr on its natural scale; a risk difference as control risk minus exposed risk (a protective effect is positive), the reverse of most software (set 'reverse_user_es_crude' to TRUE for a risk difference printed the other way) - numeric",
                      "standard error of the effect size; for an or, rr, irr or hr, the standard error of its logarithm - numeric",
                      "lower bound of the 95% CI of the effect size measure - numeric",
                      "upper bound of the 95% CI of the effect size measure - numeric")

  cols_input_adjusted = c(
    "reverse_user_es_adj",
    "user_es_original_measure_adj",
    "user_es_target_measure_adj",
    "user_es_adj",
    "user_se_adj",
    "user_ci_lo_adj",
    "user_ci_up_adj",
    "user_pval_adj")
  inf_input_adjusted = c("TRUE to reverse the direction of the adjusted effect size entered and of its CI: its sign changes (a ratio becomes 1/x, a proportion 1 - p), and a reliability coefficient or an SEM is left as entered - logical",
                      "type of adjusted ES provided: d, g, or, logor, rr, logrr, r, z, rd, etc. - character",
                      "target ES of the conversion, read by es_from_user_adj() only: convert_df() uses its 'measure' argument - character",
                      "value of the adjusted effect size: an or, rr, irr or hr on its natural scale; a risk difference as control risk minus exposed risk (a protective effect is positive), the reverse of most software (set 'reverse_user_es_adj' to TRUE for a risk difference printed the other way) - numeric",
                      "standard error of the adjusted effect size; for an or, rr, irr or hr, the standard error of its logarithm - numeric",
                      "adjusted lower bound of the 95% CI of the effect size measure - numeric",
                      "adjusted upper bound of the 95% CI of the effect size measure - numeric",
                      "two-sided p-value of the adjusted effect size, used for an or, rr, irr, hr or rd printed without its standard error and its 95% CI - numeric")

  cols_means_post = c(
    # means post
    "reverse_means",
    "mean_exp", "mean_sd_exp", "mean_se_exp", "mean_ci_lo_exp", "mean_ci_up_exp",
    "mean_nexp", "mean_sd_nexp", "mean_se_nexp", "mean_ci_lo_nexp", "mean_ci_up_nexp",
    "mean_sd_pooled",

    # plot
    "reverse_plot_means",
    "plot_mean_exp", "plot_mean_nexp",
    "plot_mean_sd_lo_exp", "plot_mean_sd_lo_nexp",
    "plot_mean_sd_up_exp", "plot_mean_sd_up_nexp",
    "plot_mean_se_lo_exp", "plot_mean_se_lo_nexp",
    "plot_mean_se_up_exp", "plot_mean_se_up_nexp",
    "plot_mean_ci_lo_exp", "plot_mean_ci_lo_nexp",
    "plot_mean_ci_up_exp", "plot_mean_ci_up_nexp")

  # The flag read by the variability-ratio routes only (logvr, logcvr): offered on their
  # sheets and on "all", no longer on every sheet that has endpoint means, where no
  # route read it (audit 2026-11-02, G-11).
  cols_variability = "reverse_means_variability"
  inf_variability = "whether the direction of the variability ratio generated from the means and their dispersion should be flipped - logical"

  # The instrument and the possible range of the score the means are on (metaDETECT
  # bench, 2026-11-03): read by the checks only, never by a method. The range bounds
  # the means and their SDs; the instrument lets the SDs of one instrument be compared.
  cols_score = c("instrument", "score_min_possible", "score_max_possible")
  inf_score = c(
    "name of the instrument the outcome was measured with (e.g. 'CGI-I', 'ABC irritability'): the SDs of rows with the same instrument are compared with each other - character",
    "lowest score the reported score can take, on the metric of the means entered (mean_exp, mean_pre_exp, ..., or scale_mean): 0 for the PHQ-9 total (0-27), 1 for the CGI-I (1-7). Not the lowest score observed in the sample, which is min_exp - numeric",
    "highest score the reported score can take, on the same metric: 27 for the PHQ-9 total, 7 for the CGI-I. Not the highest score observed in the sample, which is max_exp - numeric")
  # The range bounds alone, for the converted sheets of the binary and correlation
  # measures, which offer the means and SDs the range check reads under every measure
  # (audit 2026-11-06, nA-14). The instrument is left out there: only the SD comparison
  # of an SMD pool reads it.
  bounds_score <- cols_score %in% c("score_min_possible", "score_max_possible")

  # rows to leave out of the analysis (read by convert_df(), not by a method)
  cols_discard = "discard"
  inf_discard = "whether the row should be left out of the analysis: TRUE (or 1, 'yes') removes it before the calculations, with a warning naming it - logical"

  # md
  cols_med = c(    # quarts
    "reverse_med", "min_exp", "q1_exp", "med_exp", "q3_exp", "max_exp",
    "min_nexp", "q1_nexp", "med_nexp", "q3_nexp", "max_nexp"
  )
  inf_med = c(
    "whether the direction of the effect size generated from the medians/quartiles/ranges should be flipped - logical",
    "minimum value of the experimental/exposed group - numeric",
    "first quartile of the experimental/exposed group - numeric",
    "median value of the experimental/exposed group - numeric",
    "third quartile of the experimental/exposed group - numeric",
    "maximum value of the experimental/exposed group - numeric",
    "minimum value of the non-experimental/non-exposed group - numeric",
    "first quartile of the non-experimental/non-exposed group - numeric",
    "median value of the non-experimental/non-exposed group - numeric",
    "third quartile of the non-experimental/non-exposed group - numeric",
    "maximum value of the non-experimental/non-exposed  group - numeric"
  )
  # means post
  inf_means_post = c("whether the direction of the effect size generated from the means should be flipped - logical",
    "mean of participants in the experimental/exposed group - numeric",
    "standard deviation of participants in the experimental/exposed group - numeric",
    "standard error of participants in the experimental/exposed group - numeric",
    "lower bound of the 95% CI of the mean of the experimental/exposed group - numeric",
    "upper bound of the 95% CI of the mean of the experimental/exposed group - numeric",
    "mean of participants in the non-experimental/non-exposed group - numeric",
    "standard deviation of participants in the non-experimental/non-exposed group - numeric",
    "standard error of participants in the non-experimental/non-exposed group - numeric",
    "lower bound of the 95% CI of the mean of the non-experimental/non-exposed group - numeric",
    "upper bound of the 95% CI of the mean of the non-experimental/non-exposed group - numeric",
    "pooled standard deviation across both groups - numeric",

    # plot
    "whether the direction of the effect size generated from the means extracted from a plot should be flipped - logical",

    "mean of participants in the experimental/exposed group (extracted from a plot) - numeric",
    "mean of participants in the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SD from the mean of the experimental/exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SD from the mean of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SD from the mean of the experimental/exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SD from the mean of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SE from the mean of the experimental/exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SE from the mean of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SE from the mean of the experimental/exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SE from the mean of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting the 95% CI of the mean of the experimental/exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting the 95% CI of the mean of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting the 95% CI of the mean of the experimental/exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting the 95% CI of the mean of the non-experimental/non-exposed group (extracted from a plot) - numeric")

  cols_md =  c(
    "reverse_md", "md", "md_sd", "md_se", "md_ci_lo", "md_ci_up",
   "md_pval")

  inf_md = c("whether the direction of the effect size generated from the mean difference should be flipped - logical",
  "mean difference - numeric",
  "pooled standard deviation of the outcome in the two groups (the SD that standardizes the mean difference) - numeric",
  "standard error of the mean difference - numeric",
  "lower bound of the 95% CI of the mean difference - numeric",
  "upper bound of the 95% CI of the mean difference - numeric",
  "p-value of the mean difference - numeric")

  cols_anova = c(
    # smd/g
    "reverse_d", "cohen_d", "reverse_g", "hedges_g",
    # t f eta
    "reverse_student_t", "student_t",
    "reverse_student_t_pval", "student_t_pval",
    "reverse_anova_f", "anova_f",
    "reverse_anova_f_pval", "anova_f_pval",
    "reverse_etasq", "etasq",
    "reverse_pt_bis_r", "pt_bis_r", "reverse_pt_bis_r_pval", "pt_bis_r_pval")

  inf_anova = c(
    # smd/g
    "whether the direction of the cohen_d value should be flipped - logical",
    "value of the Cohen's d - numeric",
    "whether the direction of the hedges_g value should be flipped - logical",
    "value of the Hedges' g - numeric",

    # t f
    "whether the direction of the effect size generated from the Student's t-test should be flipped - logical",
    "Student's t-test value - numeric",
    "whether the direction of the effect size generated from the Student's t-test p-value should be flipped - logical",
    "two-tailed p-value of a Student's t-test - numeric",
    "whether the direction of the effect size generated from the ANOVA F should be flipped - logical",
    "F-test value of a two-group ANOVA (one numerator degree of freedom) - numeric",
    "whether the direction of the effect size generated from the ANOVA p-value should be flipped - logical",
    "p-value of a two-group ANOVA - numeric",
    "whether the direction of the effect size generated from the eta-squared should be flipped - logical",
    "eta-squared value of a two-group ANOVA - numeric",
    "whether the direction of the effect size generated from the point-biserial correlation should be flipped - logical",
    "point-biserial correlation coefficient value - numeric",
    "whether the direction of the effect size generated from the point-biserial correlation p-value should be flipped - logical",
    "p-value of a point-biserial correlation - numeric")

  cols_regression = c("reverse_beta_std", "beta_std", "reverse_beta_unstd", "beta_unstd", "sd_dv")
  inf_regression = c("whether the direction of the effect size generated from the standardized beta should be flipped - logical",
    "a standardized regression coefficient value (the predictor of interest must be binary) - numeric",
    "whether the direction of the effect size generated from the unstandardized beta should be flipped - logical",
    "a non-standardized regression coefficient value (the predictor of interest must be binary) - numeric",
    "standard deviation of the dependent variable (not the standard deviation of the regression coefficient) - numeric")

  cols_linreg = c("reverse_linreg_t", "linreg_t", "n_covariates")
  inf_linreg = c(
    "whether the direction of the effect size generated from the regression t should be flipped - logical",
    "t-statistic from a linear regression model - numeric",
    "number of covariates in the regression model (excluding predictor of interest), 0 when blank - numeric")

  cols_linreg_b = c("reverse_linreg_b", "linreg_b", "linreg_b_se",
                    "linreg_b_ci_lo", "linreg_b_ci_up",
                    "linreg_b_pval")
  inf_linreg_b = c(
    "whether the direction of the effect size generated from the regression coefficient should be flipped - logical",
    "unstandardized regression coefficient from a linear regression model - numeric",
    "standard error of the regression coefficient - numeric",
    "lower bound of the 95% CI of the regression coefficient - numeric",
    "upper bound of the 95% CI of the regression coefficient - numeric",
    "p-value of the regression coefficient (its direction is set by 'reverse_linreg_b') - numeric")

  # Names and descriptions are matched POSITIONALLY (data.frame(t(inf)) then
  # colnames <- cols), so the two vectors must be in the same order: this one had
  # mean_pre_se_nexp in position 5, and five columns carried a neighbour's
  # description (AUDIT-2026-09-07). test-audit-2026-09-07-remaining-majors.R pins it.
  cols_pre_means = c("reverse_means_pre_post", "mean_pre_exp", "mean_pre_sd_exp", "mean_pre_se_exp", "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
                     "mean_pre_nexp", "mean_pre_sd_nexp", "mean_pre_se_nexp", "mean_pre_ci_lo_nexp", "mean_pre_ci_up_nexp",
                     "reverse_mean_change", "mean_change_exp", "mean_change_nexp",
                     "mean_change_sd_exp", "mean_change_sd_nexp",
                     "mean_change_se_exp", "mean_change_se_nexp",
                     "mean_change_ci_lo_exp", "mean_change_ci_up_exp",
                     "mean_change_ci_lo_nexp", "mean_change_ci_up_nexp",
                     "mean_change_pval_exp", "mean_change_pval_nexp",
                     "r_pre_post_exp", "r_pre_post_nexp")

  inf_pre_means = c("whether the direction of the effect size generated from the pre/post means should be flipped - logical",
  "mean of the experimental/exposed group at baseline - numeric",
  "standard deviation of the experimental/exposed group at baseline - numeric",
  "standard error of the experimental/exposed group at baseline - numeric",
  "lower bound of the 95% CI of the mean of the experimental/exposed group at baseline - numeric",
  "upper bound of the 95% CI of the mean of the experimental/exposed group at baseline - numeric",
  "mean of the non-experimental/non-exposed group at baseline - numeric",
  "standard deviation of the non-experimental/non-exposed group at baseline - numeric",
  "standard error of the non-experimental/non-exposed group at baseline - numeric",
  "lower bound of the 95% CI of the mean of the non-experimental/non-exposed group at baseline - numeric",
  "upper bound of the 95% CI of the mean of the non-experimental/non-exposed group at baseline - numeric",

  "whether the direction of the effect size generated from the mean change should be flipped - logical",
  "mean change (post minus pre) of participants in the experimental/exposed group - numeric",
  "mean change (post minus pre) of participants in the non-experimental/non-exposed group - numeric",
  "standard deviation of the mean change for participants in the experimental/exposed group - numeric",
  "standard deviation of the mean change for participants in the non-experimental/non-exposed group - numeric",
  "standard error of the mean change for participants in the experimental/exposed group - numeric",
  "standard error of the mean change for participants in the non-experimental/non-exposed group - numeric",
  "lower bound of the 95% CI of the mean change for the experimental/exposed group - numeric",
  "upper bound of the 95% CI of the mean change for the experimental/exposed group - numeric",
  "lower bound of the 95% CI of the mean change for the non-experimental/non-exposed group - numeric",
  "upper bound of the 95% CI of the mean change for the non-experimental/non-exposed group - numeric",

  "p-value of the mean change for the experimental/exposed group - numeric",
  "p-value of the mean change for the non-experimental/non-exposed group - numeric",

  "pre-post correlation in the experimental/exposed group - numeric",
  "pre-post correlation in the non-experimental/non-exposed group - numeric")

  # The per-arm flags exist because a paired t or F carries no sign: when the two arms
  # move in OPPOSITE directions the whole-contrast flag cannot express it, and the
  # routes' own @details name these columns as the remedy. They must therefore be
  # reachable from the wide format, not only from a direct route call.
  cols_paired_statistics = c("reverse_paired_t", "paired_t_exp", "paired_t_nexp",
                             "reverse_paired_t_pval", "paired_t_pval_exp", "paired_t_pval_nexp",
                             "reverse_paired_t_pval_exp", "reverse_paired_t_pval_nexp",
                             "reverse_paired_f", "paired_f_exp", "paired_f_nexp",
                             "reverse_paired_f_exp", "reverse_paired_f_nexp",
                             "reverse_paired_f_pval",  "paired_f_pval_exp", "paired_f_pval_nexp",
                             "reverse_paired_f_pval_exp", "reverse_paired_f_pval_nexp",
                             # a within-group d or g that the study reports as such, and
                             # the standardizer it was computed with (no default)
                             "reverse_paired_d", "paired_d_exp", "paired_d_nexp",
                             "reverse_paired_g", "paired_g_exp", "paired_g_nexp",
                             "paired_d_type")
  inf_paired_statistics = c(
  "whether the direction of the effect size generated from the paired t-tests should be flipped - logical",
  paste("paired t-test value of the experimental/exposed group, of the follow-up minus the baseline",
        "(SPSS prints the baseline minus the follow-up when the baseline is entered first, so change its sign)",
        "- numeric"),
  paste("paired t-test value of the non-experimental/non-exposed group, of the follow-up minus the baseline",
        "(SPSS prints the baseline minus the follow-up when the baseline is entered first, so change its sign)",
        "- numeric"),

  "whether the direction of the effect size generated from the paired t-test p-values should be flipped - logical",
  "p-value of the paired t-test value of the experimental/exposed group - numeric",
  "p-value of the paired t-test value of the non-experimental/non-exposed group - numeric",
  "whether the experimental/exposed group moved down, for the paired t-test p-value route: a p-value carries no sign, so this is the only way to state that the two arms diverged - logical",
  "whether the non-experimental/non-exposed group moved down, for the paired t-test p-value route - logical",

  "whether the direction of the effect size generated from the paired F-tests should be flipped - logical",
  "paired ANOVA F value of the experimental/exposed group - numeric",
  "paired ANOVA F value of the non-experimental/non-exposed group - numeric",
  "whether the experimental/exposed group moved down, for the paired F route: an F carries no sign, so this is the only way to state that the two arms diverged - logical",
  "whether the non-experimental/non-exposed group moved down, for the paired F route - logical",

  "whether the direction of the effect size generated from the paired F-tests p-values should be flipped - logical",
  "p-value of the paired ANOVA-F of the experimental/exposed group - numeric",
  "p-value of the paired ANOVA-F of the non-experimental/non-exposed group - numeric",
  "whether the experimental/exposed group moved down, for the paired F p-value route - logical",
  "whether the non-experimental/non-exposed group moved down, for the paired F p-value route - logical",

  "whether the direction of the effect size generated from the within-group Cohen's d should be flipped - logical",
  "within-group Cohen's d of the experimental/exposed group reported by the study (its mean change divided by a standard deviation; not a d comparing two groups, which goes in cohen_d at the end of the study and in cohen_d_change for their changes) - numeric",
  "within-group Cohen's d of the non-experimental/non-exposed group reported by the study - numeric",
  "whether the direction of the effect size generated from the within-group Hedges' g should be flipped - logical",
  "within-group Hedges' g of the experimental/exposed group reported by the study (small-sample correction on n - 1 degrees of freedom; not a g comparing two groups, which goes in hedges_g at the end of the study and in hedges_g_change for their changes) - numeric",
  "within-group Hedges' g of the non-experimental/non-exposed group reported by the study - numeric",
  "standard deviation that standardizes the within-group d or g: 'change_score' (SD of the change scores, d_z) or 'raw_score' (baseline, follow-up, average or pooled SD of the raw scores, or d_rm); required, a value without it gives no effect size - character")

  # The t or F that compares the changes of the two groups, and their p-values. The routes
  # also read mean_change_exp and mean_change_nexp (cols_pre_means) when the row gives them.
  # Two groups: not offered on the within-group sheets (dw, gw, mdw).
  cols_change_t = c("reverse_student_t_change", "student_t_change",
                    "reverse_student_t_change_pval", "student_t_change_pval",
                    "reverse_anova_f_change", "anova_f_change",
                    "reverse_anova_f_change_pval", "anova_f_change_pval",
                    "reverse_etasq_change", "etasq_change")
  inf_change_t = c(
  "whether the direction of the effect size generated from the Student's t-test of the changes should be flipped - logical",
  "Student's t-test value comparing the mean changes (post minus pre) of the two groups, with equal variances (not the t-test of the post-test means, which goes in student_t, nor a paired t-test of one group) - numeric",
  "whether the direction of the effect size generated from the p-value of the Student's t-test of the changes should be flipped - logical",
  "two-tailed p-value of a Student's t-test comparing the mean changes of the two groups - numeric",
  "whether the direction of the effect size generated from the group by time interaction F should be flipped - logical",
  "F-test value of the group by time interaction of a mixed ANOVA with two groups and two time points (not the F of the main effect of the group or of the time) - numeric",
  "whether the direction of the effect size generated from the p-value of the group by time interaction F should be flipped - logical",
  "p-value of the group by time interaction of a mixed ANOVA with two groups and two time points - numeric",
  "whether the direction of the effect size generated from the partial eta-squared of the group by time interaction should be flipped - logical",
  "partial eta-squared of the group by time interaction of a mixed ANOVA with two groups and two time points (not the eta-squared of a comparison at one time point, which goes in etasq or etasq_adj) - numeric")

  # The difference of the mean changes of the two groups with its dispersion, and a d or g that
  # compares their changes with its standardizer (R/es_from_CHANGE_D.R). The routes also read
  # mean_change_exp and mean_change_nexp (cols_pre_means) when the row gives them. Two groups:
  # not offered on the within-group sheets (dw, gw, mdw).
  cols_change_d = c("reverse_md_change", "md_change", "md_change_se",
                    "md_change_ci_lo", "md_change_ci_up", "md_change_pval",
                    "reverse_cohen_d_change", "cohen_d_change",
                    "reverse_hedges_g_change", "hedges_g_change", "cohen_d_change_type",
                    # the group by time coefficient of a mixed model in which time is a number
                    # (R/es_from_SLOPE.R)
                    "reverse_slope_md", "slope_md", "slope_md_se", "slope_md_ci_lo", "slope_md_ci_up",
                    "slope_md_t", "slope_md_pval", "slope_duration")
  inf_change_d = c(
  "whether the direction of the effect size generated from the difference of the mean changes should be flipped - logical",
  "difference between the mean changes (post minus pre) of the two groups, exposed minus non-exposed, often reported as the group by time interaction of a mixed model (not a difference at the end of the study, which goes in md) - numeric",
  "standard error of the difference between the mean changes of the two groups - numeric",
  "lower bound of the 95% CI of the difference between the mean changes of the two groups - numeric",
  "upper bound of the 95% CI of the difference between the mean changes of the two groups - numeric",
  "two-tailed p-value of the difference between the mean changes of the two groups - numeric",
  "whether the direction of the effect size generated from the Cohen's d of the changes should be flipped - logical",
  "Cohen's d comparing the mean changes (post minus pre) of the two groups, as reported by the study (not a d at the end of the study, which goes in cohen_d, nor a within-group d, which goes in paired_d_exp) - numeric",
  "whether the direction of the effect size generated from the Hedges' g of the changes should be flipped - logical",
  "Hedges' g comparing the mean changes of the two groups, as reported by the study (small-sample correction on n_exp + n_nexp - 2 degrees of freedom) - numeric",
  "standard deviation that standardizes the d or g of the changes: 'change_score' (SD of the change scores) or 'raw_score' (baseline, follow-up, average or pooled SD of the raw scores, or d_rm); required, a value without it gives no effect size - character",
  "whether the direction of the effect size generated from the difference in slope should be flipped - logical",
  "difference in slope between the two groups, exposed minus non-exposed, in points per unit of time: the group by time coefficient of a mixed model in which time is a number (not a difference between the whole changes, which goes in md_change); the baseline SDs go in mean_pre_sd_exp and mean_pre_sd_nexp - numeric",
  "standard error of the difference in slope - numeric",
  "lower bound of the 95% CI of the difference in slope - numeric",
  "upper bound of the 95% CI of the difference in slope - numeric",
  "t (or z) statistic of the difference in slope - numeric",
  "two-tailed p-value of the difference in slope - numeric",
  "length of the period in the unit of time of the slope: 36 for a slope per month over 36 months, 3 for a slope per visit over four visits; required, a slope without it gives no effect size - numeric")

  # The z, U and p-value of a Mann-Whitney test of two groups, and the z of such a test on the
  # changes of the two groups (R/es_from_MANN_WHITNEY.R). No mean difference comes from them, so
  # not on the md sheet; two groups, so not on the within-group sheets (dw, gw, mdw).
  cols_mann_whitney = c("reverse_mann_whitney_z", "mann_whitney_z",
                        "reverse_mann_whitney_u", "mann_whitney_u",
                        "reverse_mann_whitney_pval", "mann_whitney_pval", "mann_whitney_pval_exact",
                        "reverse_mann_whitney_z_change", "mann_whitney_z_change",
                        "reverse_mann_whitney_u_change", "mann_whitney_u_change",
                        "reverse_mann_whitney_pval_change", "mann_whitney_pval_change",
                        "mann_whitney_pval_change_exact")
  inf_mann_whitney = c(
  "whether the direction of the effect size generated from the Mann-Whitney z should be flipped (the sign of the z is not read, so TRUE when the effect size must be negative: by default when the non-exposed group has the higher scores, and in a review that reverses its effect sizes with reverse_means or reverse_med, when the exposed group has the higher scores) - logical",
  "z statistic of a Mann-Whitney test (Wilcoxon rank-sum test) comparing the two groups at the end of the study - numeric",
  "whether the direction of the effect size generated from the Mann-Whitney U should be flipped (TRUE when the effect size must be negative: by default when the non-exposed group has the higher scores, and in a review that reverses its effect sizes with reverse_means or reverse_med, when the exposed group has the higher scores) - logical",
  "U statistic of a Mann-Whitney test comparing the two groups (the W of R's wilcox.test() is U, the Wilcoxon W of SPSS is a sum of ranks, U = W - n(n + 1)/2 with n the size of that group) - numeric",
  "whether the direction of the effect size generated from the Mann-Whitney p-value should be flipped (TRUE when the effect size must be negative: by default when the non-exposed group has the higher scores, and in a review that reverses its effect sizes with reverse_means or reverse_med, when the exposed group has the higher scores) - logical",
  "two-tailed p-value of a Mann-Whitney test comparing the two groups - numeric",
  "whether the Mann-Whitney p-value is exact, computed from the exact distribution of U (the default of R's wilcox.test() below 50 participants per group, the 'Exact Sig.' of SPSS), rather than from its normal approximation (TRUE when exact, blank or FALSE otherwise) - logical",
  "whether the direction of the effect size generated from the Mann-Whitney z of the changes should be flipped (TRUE when the effect size must be negative: by default when the non-exposed group has the larger changes, post minus pre, as its mean or median change shows, and in a review that reverses its effect sizes with reverse_mean_change, when the exposed group has the larger changes) - logical",
  "z statistic of a Mann-Whitney test comparing the changes (post minus pre) of the two groups - numeric",
  "whether the direction of the effect size generated from the Mann-Whitney U of the changes should be flipped (TRUE when the effect size must be negative: by default when the non-exposed group has the larger changes, post minus pre, as its mean or median change shows, and in a review that reverses its effect sizes with reverse_mean_change, when the exposed group has the larger changes) - logical",
  "U statistic of a Mann-Whitney test comparing the changes (post minus pre) of the two groups (the Wilcoxon W of SPSS is a sum of ranks, U = W - n(n + 1)/2 with n the size of that group) - numeric",
  "whether the direction of the effect size generated from the Mann-Whitney p-value of the changes should be flipped (TRUE when the effect size must be negative: by default when the non-exposed group has the larger changes, post minus pre, as its mean or median change shows, and in a review that reverses its effect sizes with reverse_mean_change, when the exposed group has the larger changes) - logical",
  "two-tailed p-value of a Mann-Whitney test comparing the changes of the two groups - numeric",
  "whether the Mann-Whitney p-value of the changes is exact, computed from the exact distribution of U, rather than from its normal approximation (TRUE when exact, blank or FALSE otherwise) - logical")

  cols_prop_single = c("reverse_prop", "prop", "n_cases")
  inf_prop_single = c(
    "whether the direction of the proportion should be flipped - logical",
    "proportion in single group (0-1) - numeric",
    "number of cases (alternative to proportion) - numeric")

  cols_ancova_mean = c(
    "reverse_ancova_means", "ancova_mean_sd_pooled", "cov_outcome_r", "n_cov_ancova",
     "cov_ancova_f", "cov_ancova_t",
     "ancova_mean_exp", "ancova_mean_nexp",
     "ancova_mean_sd_exp", "ancova_mean_sd_nexp",
     "ancova_mean_se_exp", "ancova_mean_se_nexp",
     "ancova_mean_ci_lo_exp", "ancova_mean_ci_up_exp",
     "ancova_mean_ci_lo_nexp", "ancova_mean_ci_up_nexp",

     # the means at baseline, adjusted for the same covariate(s)
     "ancova_mean_pre_exp", "ancova_mean_pre_nexp",
     "ancova_mean_pre_se_exp", "ancova_mean_pre_se_nexp",
     "ancova_mean_pre_ci_lo_exp", "ancova_mean_pre_ci_up_exp",
     "ancova_mean_pre_ci_lo_nexp", "ancova_mean_pre_ci_up_nexp",

     "reverse_plot_ancova_means",
     "plot_ancova_mean_exp",
     "plot_ancova_mean_sd_lo_exp", "plot_ancova_mean_sd_up_exp",
     "plot_ancova_mean_se_lo_exp", "plot_ancova_mean_se_up_exp",
     "plot_ancova_mean_ci_lo_exp",  "plot_ancova_mean_ci_up_exp",

     "plot_ancova_mean_nexp",
     "plot_ancova_mean_sd_lo_nexp", "plot_ancova_mean_sd_up_nexp",
     "plot_ancova_mean_se_lo_nexp", "plot_ancova_mean_se_up_nexp",
     "plot_ancova_mean_ci_lo_nexp", "plot_ancova_mean_ci_up_nexp")

  inf_ancova_mean = c(
    "whether the direction of the effect size generated from the ANCOVA means should be flipped - logical",
    "adjusted pooled standard deviation - numeric",
    "correlation between the outcome and covariate(s) (multiple correlation when multiple covariates are included in the ANCOVA model) - numeric",
    "number of covariates in the ANCOVA model, 0 when blank - numeric",
    "F-statistic of the covariate itself in an ANCOVA with a single covariate (n_cov_ancova = 1), from which cov_outcome_r is computed when it is blank - numeric",
    "t-statistic of the covariate itself in an ANCOVA with a single covariate (n_cov_ancova = 1), from which cov_outcome_r is computed when it is blank - numeric",

    # statistic-major, in the order of cols_ancova_mean above (positional match)
    "adjusted mean of participants in the experimental/exposed group - numeric",
    "adjusted mean of participants in the non-experimental/non-exposed group - numeric",
    "adjusted standard deviation of participants in the experimental/exposed group - numeric",
    "adjusted standard deviation of participants in the non-experimental/non-exposed group - numeric",
    "adjusted standard error of participants in the experimental/exposed group - numeric",
    "adjusted standard error of participants in the non-experimental/non-exposed group - numeric",
    "lower bound of the adjusted 95% CI of the mean of the experimental/exposed group - numeric",
    "upper bound of the adjusted 95% CI of the mean of the experimental/exposed group - numeric",
    "lower bound of the adjusted 95% CI of the mean of the non-experimental/non-exposed group - numeric",
    "upper bound of the adjusted 95% CI of the mean of the non-experimental/non-exposed group - numeric",

    "adjusted mean of the experimental/exposed group at baseline, in a model that also gives the adjusted mean at the end (ancova_mean_exp) - numeric",
    "adjusted mean of the non-experimental/non-exposed group at baseline, in a model that also gives the adjusted mean at the end (ancova_mean_nexp) - numeric",
    "standard error of the adjusted baseline mean of the experimental/exposed group - numeric",
    "standard error of the adjusted baseline mean of the non-experimental/non-exposed group - numeric",
    "lower bound of the 95% CI of the adjusted baseline mean of the experimental/exposed group - numeric",
    "upper bound of the 95% CI of the adjusted baseline mean of the experimental/exposed group - numeric",
    "lower bound of the 95% CI of the adjusted baseline mean of the non-experimental/non-exposed group - numeric",
    "upper bound of the 95% CI of the adjusted baseline mean of the non-experimental/non-exposed group - numeric",

    "whether the direction of the effect size generated from the ANCOVA means extracted from a plot should be flipped - logical",
    "adjusted mean (from ANCOVA) of participants in the experimental/exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SD from the adjusted mean (from ANCOVA) of the experimental/exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SD from the adjusted mean (from ANCOVA) of the experimental/exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SE from the adjusted mean (from ANCOVA) of the experimental/exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SE from the adjusted mean (from ANCOVA) of the experimental/exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting the 95% CI of the adjusted mean (from ANCOVA) of the experimental/exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting the 95% CI of the adjusted mean (from ANCOVA) of the experimental/exposed group (extracted from a plot) - numeric",

    "adjusted mean (from ANCOVA) of participants in the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SD from the adjusted mean (from ANCOVA) of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SD from the adjusted mean (from ANCOVA) of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting -1 SE from the adjusted mean (from ANCOVA) of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting +1 SE from the adjusted mean (from ANCOVA) of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "lower bound of an error bar depicting the 95% CI of the adjusted mean (from ANCOVA) of the non-experimental/non-exposed group (extracted from a plot) - numeric",
    "upper bound of an error bar depicting the 95% CI of the adjusted mean (from ANCOVA) of the non-experimental/non-exposed group (extracted from a plot) - numeric"
  )
    # ANCOVA
  cols_ancova_stat = c("reverse_ancova_t", "ancova_t",
    "reverse_ancova_f", "ancova_f",
    "reverse_ancova_t_pval", "ancova_t_pval",
    "reverse_ancova_f_pval", "ancova_f_pval",
    "reverse_ancova_md", "ancova_md", "ancova_md_sd",
    "ancova_md_se", "ancova_md_ci_lo", "ancova_md_ci_up",
    "ancova_md_pval",
    "cohen_d_adj",
    "etasq_adj", "reverse_etasq_adj")

  inf_ancova_stat =  c("whether the direction of the effect size generated from the ANCOVA t-test should be flipped - logical",
    "a t-statistic from an ANCOVA - numeric",
    "whether the direction of the effect size generated from the ANCOVA F-test should be flipped - logical",
    "a F-statistic from an ANCOVA - numeric",
    "whether the direction of the effect size generated from the ANCOVA t-test p-value should be flipped - logical",
    "a two-tailed p-value from an ANCOVA - numeric",
    "whether the direction of the effect size generated from the ANCOVA F-test p-value should be flipped - logical",
    "a two-tailed p-value from an ANCOVA - numeric",

    "whether the direction of the effect size generated from the ANCOVA mean difference should be flipped - logical",
    "adjusted mean difference between two independent groups - numeric",
    "covariate-adjusted pooled within-group standard deviation (the residual SD of the ANCOVA) - numeric",
    "standard error of the adjusted mean difference - numeric",
    "lower bound of the 95% CI around the adjusted mean difference - numeric",
    "upper bound of the 95% CI around the adjusted mean difference - numeric",

    "p-value of the adjusted mean difference - numeric",

    "value of an adjusted Cohen's d - numeric",
    "partial eta-squared of the group effect in an ANCOVA with two groups - numeric",
    "whether the direction of the effect size generated from the partial eta-squared should be flipped - logical")


    # 2x2 table
    cols_2x2 = c(
    "reverse_2x2", "baseline_risk", "small_margin_prop",
    "n_cases_exp", "n_cases_nexp", "n_controls_exp", "n_controls_nexp",
    "reverse_prop", "prop_cases_exp", "prop_cases_nexp",
    "reverse_chisq", "chisq", "reverse_chisq_pval", "chisq_pval",
    "yates_chisq",
    "reverse_phi", "phi")

    inf_2x2 = c(
      "whether the direction of the effect size generated from the contingency table should be flipped - logical",
      "proportion of cases/events in the non-exposed group - numeric",
      "smallest of the four marginal proportions of the 2x2 table (exposed, non-exposed, cases, non-cases), between 0 and 0.5; leave blank to have it derived from the margins - numeric",
      "number of cases/events in the exposed group - numeric",
      "number of cases/events in the non exposed group - numeric",
      "number of controls/no-event in the exposed group - numeric",
      "number of controls/no-event in the non exposed group - numeric",
      "whether the direction of the effect size generated from the two proportions should be flipped - logical",
      "proportion of cases/events in the exposed group (ranging from 0 to 1) - numeric",
      "proportion of cases/events in the non-exposed group (ranging from 0 to 1) - numeric",
      "whether the association is negative (the exposed group had fewer events than its share of the sample): the 2x2 table is then rebuilt with a negative association - logical",
      "chi-square value - numeric",
      "whether the association is negative (the exposed group had fewer events than its share of the sample): the 2x2 table is then rebuilt with a negative association - logical",
      "chi-square p-value - numeric",
      "whether the chi-square statistic/p-value reported in the primary was computed with Yates' continuity correction - logical (default FALSE)",
      "whether the direction of the effect size generated from the phi value should be flipped - logical",
      "phi value - numeric"
    )

    # ordered categories
    cols_ordinal = c("reverse_ordinal", .ordinal_cols("exp"), .ordinal_cols("nexp"), "n_cat_improved")
    inf_category = function(group) paste0(
      "number of participants of the ", group, " group in category ", 1:7,
      c(" (the most improved)", rep("", 5), " (the least improved)"),
      " of an ordered rating; enter 0 for a category without participant - numeric")
    inf_ordinal = c(
      "whether the direction of the effect size generated from the ordered categories should be flipped - logical",
      inf_category("exposed"), inf_category("non exposed"),
      "number of ordered categories, from the first one, that count as improved (2 when left blank with seven categories) - numeric"
    )

    cols_or = c(
    # or
    "reverse_or", "or", "logor", "logor_se", "or_ci_lo", "or_ci_up", "logor_ci_lo", "logor_ci_up",
    "or_pval",
    "logreg_t")

    inf_or = c(
      "whether the direction of the effect size generated from the odds ratio should be flipped - logical",
      "odds ratio value - numeric",
      "log odds ratio value - numeric",
      "standard error of the log odds ratio - numeric",
      "lower bound of the 95% CI of the odds ratio - numeric",
      "upper bound of the 95% CI of the odds ratio - numeric",
      "lower bound of the 95% CI of the log odds ratio - numeric",
      "upper bound of the 95% CI of the log odds ratio - numeric",
      "p-value of an odds ratio (its direction is set by 'reverse_or') - numeric",
      "Wald z or t statistic of the exposure coefficient, from a logistic regression (odds ratio) or a log-binomial or modified Poisson regression (risk ratio), whose direction is set by 'reverse_or' or 'reverse_rr' - numeric"
    )
    # the same column for the risk-ratio sheets that carry no odds-ratio block
    cols_logreg <- cols_or[cols_or %in% "logreg_t"]
    inf_logreg <- inf_or[cols_or %in% "logreg_t"]
    cols_rr = c(
    # rr
    "reverse_rr", "rr", "logrr", "logrr_se",
    "rr_ci_lo", "rr_ci_up", "logrr_ci_lo", "logrr_ci_up", "rr_pval")
    inf_rr = c(
      "whether the direction of the effect size generated from the risk ratio should be flipped - logical",
      "risk ratio value - numeric",
      "log risk ratio value - numeric",
      "log risk ratio standard error - numeric",
      "lower bound of the 95% CI of the risk ratio - numeric",
      "upper bound of the 95% CI of the risk ratio - numeric",
      "lower bound of the 95% CI of the log risk ratio - numeric",
      "upper bound of the 95% CI of the log risk ratio - numeric",
      "p-value of a risk ratio (its direction is set by 'reverse_rr') -  numeric"
    )

    cols_rd = c(
    # rd (risk difference)
    "reverse_rd", "rd", "rd_se",
    "rd_ci_lo", "rd_ci_up",
    "rd_pval")

    inf_rd = c(
      "whether the direction of the effect size generated from the risk difference should be flipped - logical",
      "risk difference value (control risk minus treatment risk) - numeric",
      "standard error of the risk difference - numeric",
      "lower bound of the 95% CI of the risk difference - numeric",
      "upper bound of the 95% CI of the risk difference - numeric",
      "p-value of the risk difference (its direction is set by 'reverse_rd') - numeric"
    )

    cols_r = c(
    "reverse_pearson_r", "pearson_r", "reverse_fisher_z",
    "fisher_z", "reverse_spearman_r", "spearman_r",
    "unit_increase_iv", "unit_type", "sd_iv")

    inf_r = c(
      "whether the direction of the effect size generated from the Pearson's correlation should be flipped - logical",
      "Pearson's correlation coefficient value  - numeric",
      "whether the direction of the effect size generated from the Fisher's z should be flipped - logical",
      "Fisher's r-to-z transformed correlation coefficient - numeric",
      "whether the direction of the effect size generated from the Spearman's correlation should be flipped - logical",
      "Spearman's rank correlation coefficient - numeric",
      "a value of the independent variable that will be used to estimate the Cohen's d - numeric",
      "type of unit for the unit_increase_iv variable. Must be 'sd' or 'raw_scale' ('value' and 'raw_data' are synonyms of 'raw_scale') - character",
      "standard deviation of the independent variable - numeric"
      )

    # scale_mean and the range of the item (item_min, item_max or n_response_categories)
    # or of the score (score_min_possible, score_max_possible) feed V44's floor-effect
    # check. These are dedicated columns rather than a reuse of mean_exp/mean_sd_exp, because
    # a measurement-properties review legitimately carries a known-groups validity
    # contrast on the same row. mean_exp and mean_nexp are already spoken for there,
    # so overloading them would make the two analyses collide.
    cols_alpha = c("cronbach_alpha", "cronbach_alpha_se", "cronbach_alpha_ci_lo",
                   "cronbach_alpha_ci_up", "n_items", "alpha_type",
                   "n_response_categories", "scale_mean", "item_min", "item_max",
                   "score_min_possible", "score_max_possible", "scale_metric")
    inf_alpha = c(
      "Cronbach's alpha reliability coefficient - numeric",
      "standard error of alpha, on the natural (coefficient) scale - numeric",
      "lower bound of the 95% CI of alpha (natural scale) - numeric",
      "upper bound of the 95% CI of alpha (natural scale) - numeric",
      "number of items in the scale - numeric",
      "which alpha was computed: 'covariance' (raw alpha, the covariance-matrix form), 'correlation' (standardised alpha, computed on the correlation matrix), 'polychoric' (ordinal alpha, computed on the polychoric/tetrachoric correlation matrix: the reliability of latent responses, not of the observed score) or 'observed' (an observed-score alpha, raw or standardised not stated). 'raw'/'raw_alpha', 'std'/'std.alpha'/'standardized', 'ordinal'/'ordinal_alpha' and 'observed_score'/'pearson' are accepted synonyms, so it can be filled straight from a psych::alpha() printout. Provenance only - it changes no estimate and no standard error - but a meta-analysis mixing types mixes different quantities, which no number can reveal, and summary(flags = TRUE) notes it - character",
      "number of response categories per item (e.g. 5 for a 5-point Likert); not needed when item_max is given - numeric",
      "mean of the scale score in the sample, on the metric named in scale_metric (by default the total score, not the item mean) - numeric",
      "lowest score one item can take (0 or 1; e.g. 1 for a 1-5 Likert, 0 for the PHQ-9) - numeric",
      "highest score one item can take (e.g. 5 for a 1-5 Likert, 3 for the PHQ-9) - numeric",
      "lowest score the scale score can take, on the metric of scale_mean (0 for the PHQ-9 total, 0-27); with score_max_possible it replaces the item range for the floor-effect check when scale_metric is 'sum', blank or not reported. Under 'item_mean' without item_min and item_max it is read as the range of one item when scale_mean lies inside it, unless scale_mean also lies inside this range divided by n_items (the range may then be that of the sum of the items, and the check is not run), and the check is not run either for a mean outside the range; '0-100' decides on its own. Not the lowest score observed in the sample - numeric",
      "highest score the scale score can take, on the metric of scale_mean (27 for the PHQ-9 total). Not the highest score observed in the sample - numeric",
      "metric of scale_mean: 'sum' (the sum of the item scores, the default when blank), 'item_mean' (the mean of the item scores) or '0-100' (a score rescaled to 0-100, as the WHODAS) - character")

    # n_items is not used in omega's arithmetic: unlike alpha, omega has no (n, k)
    # sampling variance, and its SE comes from the study. It is here because V37, the
    # item-count-constant check, reads the column, and without it in this template that
    # check is unreachable for an omega review.
    cols_omega = c("omega", "omega_se", "omega_ci_lo", "omega_ci_up", "omega_type",
                   "omega_estimator", "omega_matrix", "n_items",
                   "n_response_categories", "scale_mean", "item_min", "item_max",
                   "score_min_possible", "score_max_possible", "scale_metric")
    inf_omega = c(
      "McDonald's omega reliability coefficient (natural scale) - numeric",
      "standard error of omega, on the natural scale - numeric",
      "lower bound of the 95% CI of omega (natural scale) - numeric",
      "upper bound of the 95% CI of omega (natural scale) - numeric",
      "which omega: 'total' (default), 'hierarchical', 'asymptotic', 'subscale' (omega_S, the reliability of a subscale score) or 'hierarchical_subscale' (omega_HS, the specific factor's share of a subscale score, 'omega group' in psych::omega(); not a reliability to pool with the others) - character",
      "how omega was estimated: 'cfa_bifactor', 'cfa_1factor', 'cfa_correlated', 'cfa_higher_order', 'efa_schmid_leiman', 'first_pc', 'first_pf' or 'unspecified' - character",
      "which correlation matrix and metric omega was computed on: 'pearson' (linear factor model), 'polychoric' (ordinal omega from polychoric loadings: reliability of latent responses), 'categorical' (Green & Yang: polychoric model returned to the observed-score metric) or 'unspecified'. A WLSMV fit alone does not say which - character",
      "number of items in the scale - numeric (used in omega's standard error only under omega_se_source = 'closed_form'; enables the item-count check)",
      "number of response categories per item (e.g. 5 for a 5-point Likert); not needed when item_max is given - numeric",
      "mean of the scale score in the sample, on the metric named in scale_metric (by default the total score, not the item mean) - numeric",
      "lowest score one item can take (0 or 1; e.g. 1 for a 1-5 Likert, 0 for the PHQ-9) - numeric",
      "highest score one item can take (e.g. 5 for a 1-5 Likert, 3 for the PHQ-9) - numeric",
      "lowest score the scale score can take, on the metric of scale_mean (0 for the PHQ-9 total, 0-27); with score_max_possible it replaces the item range for the floor-effect check when scale_metric is 'sum', blank or not reported. Under 'item_mean' without item_min and item_max it is read as the range of one item when scale_mean lies inside it, unless scale_mean also lies inside this range divided by n_items (the range may then be that of the sum of the items, and the check is not run), and the check is not run either for a mean outside the range; '0-100' decides on its own. Not the lowest score observed in the sample - numeric",
      "highest score the scale score can take, on the metric of scale_mean (27 for the PHQ-9 total). Not the highest score observed in the sample - numeric",
      "metric of scale_mean: 'sum' (the sum of the item scores, the default when blank), 'item_mean' (the mean of the item scores) or '0-100' (a score rescaled to 0-100, as the WHODAS) - character")

    cols_icc = c("icc", "icc_se", "icc_ci_lo", "icc_ci_up",
                 "n_measurements", "icc_type")
    inf_icc = c(
      "intraclass correlation coefficient - numeric",
      "standard error of the ICC, on the natural (raw ICC) scale - numeric",
      "lower bound of the 95% CI of the ICC (natural scale) - numeric",
      "upper bound of the 95% CI of the ICC (natural scale) - numeric",
      "number of measurements or raters - numeric",
      "ICC type: 'agreement' (ICC(2,1)), 'consistency' (ICC(3,1)), or the average-measures forms 'ICC(2,k)' / 'ICC(3,k)'; a form with a number, such as 'ICC(2,3)', gives n_measurements when it is blank - character")

    # Standard error of measurement (measure = "sem"). Six routes feed it: a reported
    # SEM, a reported SDC/MDC, the SD of test-retest differences or the Bland-Altman
    # limits, and SD x sqrt(1 - reliability) from an ICC, alpha or omega. The
    # reliability columns are listed again here (the de-duplication below keeps one
    # copy under measure = "all") so that an SEM review's sheet is complete on its own.
    # scale_sd_n (V62) and retest_mean_diff (the agreement SEM) since lot 3; the estimand
    # columns V59 reads and the floor-effect inputs of V44 are listed too, so that an SEM
    # review's sheet reaches those checks on its own (they were on the alpha and omega
    # sheets only).
    cols_sem = c("sem", "sem_se", "sem_ci_lo", "sem_ci_up", "sem_basis",
                 "sdc", "sdc_level", "sdc_ci_lo", "sdc_ci_up",
                 "sd_diff", "loa_lo", "loa_up",
                 "scale_sd", "scale_sd_n", "icc", "icc_type", "n_measurements",
                 "retest_mean_diff",
                 "cronbach_alpha", "alpha_type", "omega", "omega_type", "omega_matrix",
                 "n_items", "n_response_categories", "scale_mean", "item_min", "item_max",
                 "score_min_possible", "score_max_possible", "scale_metric")
    inf_sem = c(
      "standard error of measurement reported by the study, in the instrument's score units - numeric",
      "standard error of the SEM, in score units - numeric",
      "lower bound of the 95% CI of the SEM, in score units - numeric",
      "upper bound of the 95% CI of the SEM, in score units - numeric",
      "how the study obtained its SEM: 'test_retest' (across occasions or raters: an ICC, the SD of the differences, limits of agreement) or 'internal_consistency' (SD x sqrt(1 - alpha or omega)); leave blank if not reported. It changes no number under the default sem_df = 'n' (under sem_df = 'nk' it makes n_items, not n_measurements, the k of the degrees of freedom), but summary(flags = TRUE) notes a meta-analysis that mixes the two - character",
      "smallest detectable change (also called MDC or minimal detectable change) reported by the study, in score units - numeric",
      "confidence level of the SDC: 95, 90 or 67 (0.95, 0.90, 0.67 also accepted); blank is read as 95 - numeric",
      "lower bound of the 95% CI of the SDC, in score units - numeric",
      "upper bound of the 95% CI of the SDC, in score units - numeric",
      "standard deviation of the test-retest differences - numeric",
      "lower 95% Bland-Altman limit of agreement of the test-retest differences - numeric",
      "upper 95% Bland-Altman limit of agreement of the test-retest differences - numeric",
      "standard deviation of the scale score in the sample the reliability was estimated on (for SEM = SD x sqrt(1 - reliability)) - numeric",
      "number of participants the scale_sd was computed on, when the source says it differs from n_sample (an SD from the full sample beside an ICC from a retest subsample, which summary(flags = TRUE) notes) - numeric",
      "intraclass correlation coefficient (test-retest or inter-rater) - numeric",
      "ICC type: 'agreement' (ICC(2,1)), 'consistency' (ICC(3,1)), or the average-measures forms 'ICC(2,k)' / 'ICC(3,k)', which are stepped down to one measurement; a form with a number, such as 'ICC(2,3)', gives n_measurements when it is blank - character",
      "number of measurement occasions or raters behind the ICC or the SEM - numeric",
      "mean difference between the two occasions of a test-retest ICC (either sign); with an agreement ICC over two occasions the SEM becomes sqrt(SD^2 + d^2/2) x sqrt(1 - ICC), the agreement SEM; ignored for a consistency ICC or more than two occasions - numeric",
      "Cronbach's alpha of the scale in the same sample - numeric",
      "which alpha: 'covariance', 'correlation', 'polychoric' (ordinal alpha, which gives no SEM) or 'observed' - character",
      "McDonald's omega of the scale in the same sample - numeric",
      "which omega: 'total' (default) or 'subscale' give an SEM; 'hierarchical', 'hierarchical_subscale' and 'asymptotic' do not - character",
      "correlation matrix of the omega: 'pearson', 'polychoric' (ordinal omega, which gives no SEM), 'categorical' or 'unspecified' - character",
      "number of items in the scale - numeric",
      "number of response categories per item (used by the floor-effect check; not needed when item_max is given) - numeric",
      "mean of the scale score in the sample, on the metric named in scale_metric (used by the floor-effect check) - numeric",
      "lowest score one item can take (0 or 1; used by the floor-effect check) - numeric",
      "highest score one item can take (used by the floor-effect check) - numeric",
      "lowest score the scale score can take, on the metric of scale_mean (used by the floor-effect check in place of the item range when scale_metric is 'sum', blank or not reported, and under 'item_mean' as the range of one item when item_min and item_max are blank and scale_mean lies inside it but not also inside this range divided by n_items, where the range may be that of the sum of the items). Not the lowest score observed - numeric",
      "highest score the scale score can take, on the metric of scale_mean. Not the highest score observed - numeric",
      "metric of scale_mean: 'sum' (default when blank), 'item_mean' or '0-100' - character")

    cols_irr = c(
      # survival. The event counts are what the sole IRR route (es_from_cases_time)
      # consumes; the sheet used to omit them, so it could not produce an IRR
      # (AUDIT-2026-09-07).
    "reverse_irr", "n_cases_exp", "n_cases_nexp", "time_exp", "time_nexp", "baseline_rate")

    inf_irr = c(
      "whether the direction of the effect size generated from the number of cases & times should be flipped - logical",
      "number of cases/events in the exposed group - numeric",
      "number of cases/events in the non exposed group - numeric",
      "person-time of disease-free observation in the exposed group - numeric",
      "person-time of disease-free observation in the non-exposed group - numeric",
      "incidence rate of events in the non-exposed/control group (events per person-time) - numeric"
    )


    if (measure %in% c("d", "g")) {
      if (type_of_measure == "natural") {
        dat = data.frame(t(c(inf_req, inf_exposed, inf_means_post, inf_score,
                             inf_md, inf_anova, inf_regression,
                             inf_pre_means, inf_paired_statistics, inf_change_t, inf_change_d, inf_mann_whitney,
                             inf_ancova_mean, inf_ancova_stat, inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_exposed, cols_means_post, cols_score,
                           cols_md, cols_anova, cols_regression,
                           cols_pre_means, cols_paired_statistics, cols_change_t, cols_change_d, cols_mann_whitney,
                           cols_ancova_mean, cols_ancova_stat, cols_input_crude, cols_input_adjusted)

      } else {
        dat = data.frame(t(c(inf_req, inf_exposed, inf_means_post, inf_score,
                             inf_md, inf_anova, inf_regression,
                             inf_pre_means, inf_med,
                             inf_paired_statistics, inf_change_t, inf_change_d, inf_mann_whitney,
                             inf_ancova_mean, inf_ancova_stat,
                             inf_or, inf_2x2, inf_ordinal, inf_cases,
                             inf_sample, inf_r,
                             inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_exposed, cols_means_post, cols_score,
                           cols_md, cols_anova, cols_regression,
                           cols_pre_means, cols_med,
                           cols_paired_statistics, cols_change_t, cols_change_d, cols_mann_whitney,
                           cols_ancova_mean, cols_ancova_stat,
                           cols_or ,cols_2x2, cols_ordinal, cols_cases,
                           cols_sample, cols_r,
                           cols_input_crude, cols_input_adjusted)

      }
    } else if (measure == "md") {
      if (type_of_measure == "natural") {

      dat = data.frame(t(c(inf_req, inf_exposed, inf_md, inf_means_post, inf_score,
                           inf_pre_means, inf_change_t, inf_change_d, inf_input_crude, inf_input_adjusted)))
      colnames(dat) <- c(cols_req, cols_exposed, cols_md, cols_means_post, cols_score,
                         cols_pre_means, cols_change_t, cols_change_d, cols_input_crude, cols_input_adjusted)
      } else {
        dat = data.frame(t(c(inf_req, inf_exposed, inf_md, inf_means_post, inf_score,
                             inf_pre_means, inf_change_t, inf_change_d, inf_med, inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_exposed, cols_md, cols_means_post, cols_score,
                           cols_pre_means, cols_change_t, cols_change_d, cols_med, cols_input_crude, cols_input_adjusted)

      }
    } else if (measure %in% c("dw", "gw", "mdw")) {
      # the endpoint means are needed beside the baseline ones by the top-ranked
      # within-group routes (means_*_pre_post_single_group). No route converts a
      # two-group statistic (mean difference, ANOVA, regression, ANCOVA, medians) into
      # a within-group effect, and these measures have no adjusted scope, so the
      # converted sheet is the natural one and neither offers the user_*_adj columns
      # (audit 2026-10-07).
      # The within-group routes read one group, the exposed one (`_exp`), and there is no
      # within-group route for a paired t p-value, a paired F, figure means or a pooled
      # SD: the two-group blocks offered 53 columns no route of these measures reads
      # (audit 2026-11-02, G-11). Selected by position, as on the logvr sheet, so each
      # name keeps its description.
      wg_pre <- cols_pre_means %in% c(
        "reverse_means_pre_post", "mean_pre_exp", "mean_pre_sd_exp", "mean_pre_se_exp",
        "mean_pre_ci_lo_exp", "mean_pre_ci_up_exp",
        "reverse_mean_change", "mean_change_exp", "mean_change_sd_exp", "mean_change_se_exp",
        "mean_change_ci_lo_exp", "mean_change_ci_up_exp", "mean_change_pval_exp",
        "r_pre_post_exp")
      wg_post <- cols_means_post %in% c("mean_exp", "mean_sd_exp", "mean_se_exp",
                                        "mean_ci_lo_exp", "mean_ci_up_exp")
      wg_paired <- cols_paired_statistics %in% c(
        "reverse_paired_t", "paired_t_exp", "reverse_paired_d", "paired_d_exp",
        "reverse_paired_g", "paired_g_exp", "paired_d_type")
      dat = data.frame(t(c(inf_req, inf_exposed, inf_pre_means[wg_pre], inf_means_post[wg_post], inf_score,
                           inf_paired_statistics[wg_paired], inf_input_crude)))
      colnames(dat) <- c(cols_req, cols_exposed, cols_pre_means[wg_pre], cols_means_post[wg_post], cols_score,
                         cols_paired_statistics[wg_paired], cols_input_crude)
    } else if (measure %in% c("or")) {
      if (type_of_measure == "natural") {
      dat = data.frame(t(c(inf_req, inf_exposed, inf_cases, inf_2x2, inf_ordinal,
                           inf_or, inf_rr, inf_rd,
                           inf_input_crude, inf_input_adjusted)))
      colnames(dat) <- c(cols_req, cols_exposed, cols_cases, cols_2x2, cols_ordinal,
                         cols_or, cols_rr, cols_rd,
                         cols_input_crude, cols_input_adjusted)
      } else {
        dat = data.frame(t(c(inf_req, inf_exposed, inf_cases, inf_2x2, inf_ordinal,
                             inf_or, inf_rr, inf_rd,
                             inf_means_post, inf_score[bounds_score],
                             inf_md, inf_anova, inf_regression,
                             inf_pre_means, inf_paired_statistics, inf_change_t, inf_change_d, inf_mann_whitney,
                             inf_ancova_mean, inf_ancova_stat, inf_med,
                             inf_sample, inf_r,
                             inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_exposed, cols_cases, cols_2x2, cols_ordinal,
                           cols_or, cols_rr, cols_rd,
                           cols_means_post, cols_score[bounds_score],
                           cols_md, cols_anova, cols_regression,
                           cols_pre_means, cols_paired_statistics, cols_change_t, cols_change_d, cols_mann_whitney,
                           cols_ancova_mean, cols_ancova_stat, cols_med,
                           cols_sample, cols_r,
                           cols_input_crude, cols_input_adjusted)

      }
    } else if (measure %in% c("rr", "nnt", "rd")) {
      # The person-time columns serve the NNT and the risk difference (a rate
      # difference); no route turns an incidence rate ratio into a risk ratio, so the rr
      # sheet does not offer them (audit 2026-11-02, G-11).
      irr_cols <- if (measure == "rr") character(0) else cols_irr
      irr_inf <- if (measure == "rr") character(0) else inf_irr
      if (type_of_measure == "natural") {
        dat = data.frame(t(c(inf_req, inf_exposed, inf_cases, inf_2x2, inf_ordinal,
                             inf_rr, inf_logreg, inf_rd, irr_inf,
                             inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_exposed, cols_cases, cols_2x2, cols_ordinal,
                           cols_rr, cols_logreg, cols_rd, irr_cols,
                           cols_input_crude, cols_input_adjusted)
      } else {
        dat = data.frame(t(c(inf_req, inf_exposed, inf_cases, inf_2x2, inf_ordinal,
                             inf_or, inf_rr, inf_rd, irr_inf,
                             inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_exposed, cols_cases, cols_2x2, cols_ordinal,
                           cols_or, cols_rr, cols_rd, irr_cols,
                           cols_input_crude, cols_input_adjusted)

      }
    } else if (measure %in% c("r", "z")) {
      if (type_of_measure == "natural") {

      dat = data.frame(t(c(inf_req, inf_sample, inf_r, inf_input_crude, inf_input_adjusted)))
      colnames(dat) <- c(cols_req, cols_sample, cols_r, cols_input_crude, cols_input_adjusted)
      } else {
        dat = data.frame(t(c(inf_req, inf_sample, inf_r,
                             inf_cases, inf_2x2, inf_ordinal,
                             inf_or,
                             inf_means_post, inf_score[bounds_score],
                             inf_md, inf_anova, inf_regression,
                             inf_pre_means, inf_paired_statistics, inf_change_t, inf_change_d, inf_mann_whitney,
                             inf_ancova_mean, inf_ancova_stat, inf_med,
                             inf_input_crude, inf_input_adjusted)))
        colnames(dat) <- c(cols_req, cols_sample, cols_r,
                           cols_cases, cols_2x2, cols_ordinal,
                           cols_or,
                           cols_means_post, cols_score[bounds_score],
                           cols_md, cols_anova, cols_regression,
                           cols_pre_means, cols_paired_statistics, cols_change_t, cols_change_d, cols_mann_whitney,
                           cols_ancova_mean, cols_ancova_stat, cols_med,
                           cols_input_crude, cols_input_adjusted)

      }
    } else if (measure %in% c("rp", "zp")) {

      # partial correlations have no adjusted scope: no user_*_adj columns
      dat = data.frame(t(c(inf_req, inf_sample, inf_linreg, inf_linreg_b, inf_r, inf_input_crude)))
      colnames(dat) <- c(cols_req, cols_sample, cols_linreg, cols_linreg_b, cols_r, cols_input_crude)

    } else if (measure %in% c("logvr", "logcvr")) {
      # The variability routes (es_variab_from_means_sd/_se/_ci) read each arm's mean
      # with its SD, SE or CI and their own reverse flag, and nothing else: no pooled
      # SD, no figure bars, no medians, and no other route converts to a VR. Offering
      # those columns here -- and the medians on the converted sheet -- asked extractors
      # for data no VR route can use. Selected by position so each name keeps its
      # description.
      vr_keep <- cols_means_post %in% c(
        "mean_exp", "mean_sd_exp", "mean_se_exp", "mean_ci_lo_exp", "mean_ci_up_exp",
        "mean_nexp", "mean_sd_nexp", "mean_se_nexp", "mean_ci_lo_nexp", "mean_ci_up_nexp")
      dat = data.frame(t(c(inf_req, inf_exposed, inf_means_post[vr_keep], inf_variability,
                           inf_input_crude, inf_input_adjusted)))
      colnames(dat) <- c(cols_req, cols_exposed, cols_means_post[vr_keep], cols_variability,
                         cols_input_crude, cols_input_adjusted)
    } else if (measure %in% c("irr")) {

      dat = data.frame(t(c(inf_req, inf_exposed, inf_irr, inf_input_crude, inf_input_adjusted)))
      colnames(dat) <- c(cols_req, cols_exposed, cols_irr, cols_input_crude, cols_input_adjusted)

    } else if (measure %in% c("hr")) {

      # HR can only enter via user_input_crude / user_input_adj (no raw-data
      # methods, because HR requires per-subject time-to-event data).
      dat = data.frame(t(c(inf_req, inf_input_crude, inf_input_adjusted)))
      colnames(dat) <- c(cols_req, cols_input_crude, cols_input_adjusted)

    } else if (measure %in% c("prop")) {

      # single-group measures (proportion, alpha, omega, ICC) have no adjusted scope
      dat = data.frame(t(c(inf_req, inf_sample, inf_prop_single, inf_input_crude)))
      colnames(dat) <- c(cols_req, cols_sample, cols_prop_single, cols_input_crude)

    } else if (measure == "alpha") {

      dat = data.frame(t(c(inf_req, inf_sample, inf_alpha, inf_input_crude)))
      colnames(dat) <- c(cols_req, cols_sample, cols_alpha, cols_input_crude)

    } else if (measure == "omega") {

      dat = data.frame(t(c(inf_req, inf_sample, inf_omega, inf_input_crude)))
      colnames(dat) <- c(cols_req, cols_sample, cols_omega, cols_input_crude)

    } else if (measure == "icc") {

      dat = data.frame(t(c(inf_req, inf_sample, inf_icc, inf_input_crude)))
      colnames(dat) <- c(cols_req, cols_sample, cols_icc, cols_input_crude)

    } else if (measure == "sem") {

      # No user-input columns: the SEM has no user_es route (a study's own SEM goes in
      # the `sem` column, which carries its reported SE or CI).
      dat = data.frame(t(c(inf_req, inf_sample, inf_sem)))
      colnames(dat) <- c(cols_req, cols_sample, cols_sem)

    } else if (measure %in% c("all")) {
      dat = data.frame(t(c(inf_req, inf_exposed, inf_means_post, inf_score,
                           inf_md, inf_anova, inf_regression,
                           inf_linreg, inf_linreg_b,
                           inf_med,
                           inf_pre_means, inf_paired_statistics, inf_change_t, inf_change_d, inf_mann_whitney,
                           inf_ancova_mean, inf_ancova_stat,
                           inf_cases, inf_2x2, inf_ordinal,
                           inf_or, inf_rr, inf_rd,
                           inf_sample, inf_r,
                           inf_irr,
                           inf_prop_single,
                           inf_alpha, inf_omega, inf_icc, inf_sem,
                           inf_input_crude, inf_input_adjusted,
                           inf_variability, inf_discard)))
      colnames(dat) <- c(cols_req, cols_exposed, cols_means_post, cols_score,
                         cols_md, cols_anova, cols_regression,
                         cols_linreg, cols_linreg_b,
                         cols_med,
                         cols_pre_means, cols_paired_statistics, cols_change_t, cols_change_d, cols_mann_whitney,
                         cols_ancova_mean, cols_ancova_stat,
                         cols_cases, cols_2x2, cols_ordinal,
                         cols_or, cols_rr, cols_rd,
                         cols_sample, cols_r,
                         cols_irr,
                         cols_prop_single,
                         cols_alpha, cols_omega, cols_icc, cols_sem,
                         cols_input_crude, cols_input_adjusted,
                         cols_variability, cols_discard)

    } else {
      # The chain had no terminal `else`, so an unmatched value left `dat` unassigned
      # and the function died a dozen lines below on `duplicated(colnames(dat))` with
      # the internal "object 'dat' not found" -- for a plain typo, and (before the
      # aliasing above) for the four log-scale names the @param text documents.
      # Reject by name instead, as see_input_data() does.
      stop("data_extraction_sheet(): unsupported 'measure' value \"", measure, "\". ",
           "Supported values are ",
           paste0("\"", supported_measures, "\"", collapse = ", "), ".",
           call. = FALSE)
    }

  # A column that belongs to more than one measure block appears once per block, so the
  # assembled sheet carries duplicate names: `reverse_prop` and `n_cases` under
  # measure = "all" (2.0.1 audit #25), joined by `n_items` once it was added to the
  # omega block as well as alpha. A duplicate is not harmless: the sheet is meant to be
  # filled in and re-imported, and on re-import only one of the copies is read, so a
  # user who fills in the second gets no value and no error.
  #
  # Deduplicate on the way out, keeping the first occurrence, so every block can list
  # every column it genuinely needs without the blocks having to know about each other.
  dup <- duplicated(colnames(dat))
  if (any(dup)) dat <- dat[, !dup, drop = FALSE]

  # one column for the level of every interval of the row, last on each sheet that has an interval
  if (any(grepl("_ci_(lo|up)(_|$)", colnames(dat)))) {
    dat$ci_level <- paste0("confidence level, in percent, of the CIs entered on the row when they are not 95% CIs (80, 90, 99...); ",
                           "blank for 95. It applies to every CI of the row, whatever the '95% CI' of the other columns - numeric")
  }

  if (extension == "data.frame") {
    dat
  } else if (extension != ".xlsx") {
    if (verbose) {
      message(paste0("Sheet created at location:\n\n", getwd(), "/",
                       name, extension,
                       "\n\n Good luck with your research!"))
    }
    rio::export(dat, paste0(name, extension))
  } else {
    if (verbose) {
      message(paste0("Sheet created at location:\n\n", getwd(), "/",
                       name, extension,
                       "\n\n Good luck with your research!"))
    }
    rio::export(dat, paste0(name, extension), overwrite = TRUE)
  }
}
#' List the effect sizes that each type of input data gives
#'
#' Lists the types of input data that [convert_df()] can use and the effect size
#' measures estimated or converted from each.
#'
#' @param name Name of the file to create, without its extension (default
#'   `"mcv_input_data"`). It is ignored when `extension = "data.frame"`
#' @param measure Effect size measure of the input data to list, `"all"` (the default),
#'   `"d"`, `"g"`, `"md"`, `"or"`, `"rr"`, `"nnt"`, `"rd"`, `"r"`, `"z"`, `"irr"`, `"logvr"`
#'   or `"logcvr"`
#'
#'   The table is built from the hierarchy of `measure = "d"`, so it does not list the
#'   input data of the within-group measures (dw, gw, mdw), the partial correlations (rp,
#'   zp), the hazard ratio and the psychometric measures (prop, alpha, omega, icc, sem).
#'   [data_extraction_sheet()] gives their columns. The risk difference and the number
#'   needed to treat have the same input data, so `"rd"` gives the table of `"nnt"`
#' @param extension `"data.frame"` (the default) returns the table in R. `".xlsx"`,
#'   `".csv"` or `".txt"` writes it to a file of that format in the working directory
#'   (see Details)
#' @param type_of_measure Input data to include. `"natural"` (the default) includes the input
#'   data from which `measure` is estimated directly, and `"natural+converted"` also those
#'   that metaConvert converts into `measure`. With `measure = "all"` every type of input
#'   data is listed under both settings
#' @param verbose If `TRUE` (the default), the function prints the location of the file
#'   it creates
#' @param overwrite If `TRUE`, a file of the same name that already exists is replaced. By
#'   default it is not, and the function stops with an error that names the file
#'
#' @details
#' Each row of the table is one type of input data.
#'
#' Use the table with the tables at <https://metaconvert.org/input.html>. These give the
#' exact combination of input data that each method requires.
#'
#' A median with quartiles or a range, and an odds ratio without its standard error, give
#' every measure through a conversion, so the table gives them no natural measure. For a
#' single measure they are therefore listed only under
#' `type_of_measure = "natural+converted"`.
#'
#' ## Extension
#' With the default `extension = "data.frame"`, the table is returned in R and no file is
#' written. With a file extension, the table is written to the working directory as `name`
#' followed by the extension, so `extension = ".xlsx"` writes `mcv_input_data.xlsx` unless
#' you give another `name`.
#'
#' A file that already exists is replaced only with `overwrite = TRUE`.
#'
#' @return
#' With `extension = "data.frame"`, a data frame with one row per type of input data and
#' these columns
#'
#' | Column | Content |
#' |---|---|
#' | `hierarch_name` | Name of the method in the hierarchy (the name to use in the `hierarchy` argument of [convert_df()]) |
#' | `name_input_data` | Description of the input data |
#' | `list_input_data` | Card of <https://metaconvert.org/input.html> that lists it |
#' | `corresponding_R_function` | R function that uses it |
#' | `natural_effect_size_measure` | Measures it estimates directly |
#' | `converted_effect_size_measure` | Measures it gives by conversion |
#' | `adjusted_input_data` | Whether it is adjusted input data |
#'
#' With another extension, the table is written to a file in the working directory.
#'
#' @md
#'
#' @export see_input_data
#'
#' @examples
#' see_input_data(measure = "md", extension = "data.frame")
see_input_data <- function(measure = c("all", "d", "g", "md", "or", "rr", "nnt", "rd",
                                            "r", "z", "logvr", "logcvr", "irr"),
                          type_of_measure = c("natural", "natural+converted"),
                          name = "mcv_input_data",
                          extension = c("data.frame", ".txt", ".csv", ".xlsx"),
                          verbose = TRUE,
                          overwrite = FALSE) {

  # folded and checked as in data_extraction_sheet() (hX-03 / hX-04)
  type_of_measure = .sheet_option(type_of_measure, "type_of_measure",
                                  c("natural", "natural+converted"), !missing(type_of_measure))
  extension = .sheet_extension(extension, !missing(extension))
  measure = .sheet_option(measure, "measure", eval(formals(see_input_data)$measure),
                          !missing(measure))
  verbose = .validate_flag_argument(verbose, "verbose")

  # The switch() blocks below have no default, so an unmatched value silently produced a
  # NULL 'dat' and the subsequent order() failed with "argument 1 is not a vector". The
  # measures this table does not cover are rejected here, by name, instead.
  # "rd" has the hierarchy of "nnt" in convert_df(), so it lists the same input data (zA-60 of
  # the documentation audit of 2.0.2, decided by the maintainer on 2026-12-09)
  supported_measures = c("all", "d", "g", "md", "or", "rr", "nnt", "rd",
                         "r", "z", "Z", "logvr", "logcvr", "irr")
  if (!measure %in% supported_measures) {
    # The message used to enumerate the uncovered measures by name, and the
    # enumeration was already wrong: it listed five of the eleven, omitting the
    # within-group family, the partial-correlation family and omega. A hard-coded
    # exclusion list goes stale every time a measure is added, so the message now
    # states the positive set (which is the guard's own vector) and describes the
    # remainder rather than naming it.
    stop("see_input_data(): unsupported 'measure' value \"", measure, "\". Supported ",
         "values are ", paste0("\"", setdiff(supported_measures, "Z"), "\"", collapse = ", "),
         ". This table is built from the measure = d hierarchy, so the remaining ",
         "metaConvert measures - the within-group and partial-correlation families, ",
         "the hazard ratio and the psychometric measures - are ",
         "not covered by it; use data_extraction_sheet() for those.", call. = FALSE)
  }
  # a file that exists is replaced only on request (tA-01 of the submission audit of 2.0.2)
  overwrite = .validate_flag_argument(overwrite, "overwrite")
  if (extension != "data.frame") {
    .refuse_existing_file(paste0(name, extension), overwrite, "see_input_data")
  }

  hier_list = convert_df(df.haza[1, ], measure = "d", verbose=FALSE)
  hier = as.character(sapply(hier_list, function(x) unique(x[, "info_used"])))

  dat = data.frame(
    hierarch_name = hier,
    name_input_data = rep(NA, length(hier)),
    list_input_data = rep(NA, length(hier)),
    corresponding_R_function = rep(NA, length(hier)),
    natural_effect_size_measure = rep(NA, length(hier)),
    converted_effect_size_measure = rep(NA, length(hier)),
    adjusted_input_data = rep(NA, length(hier))
  )

  dat[dat$hierarch_name == "user_input_crude",
      2:7] <- c("Crude effect size measure indicated by the user",
                "User's input. https://metaconvert.org/input.html",
                "es_from_user_crude()",
                "Any effect size measure",
                "N/A",
                "Non-adjusted")
  dat[dat$hierarch_name == "user_input_adj",
      2:7] <- c("Adjusted effect size measure indicated by the user (with its SE, its 95% CI or, for a ratio or a risk difference, its p-value)",
                "Adjusted: User's input. https://metaconvert.org/input.html",
                "es_from_user_adj()",
                "Any adjusted effect size measure", "N/A",
                "Adjusted")
  dat[dat$hierarch_name == "cohen_d",
      2:7] <- c("Cohen's d value",
                "Cohen's d or Hedges' g. https://metaconvert.org/input.html",
                "es_from_cohen_d()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "cohen_d_adj",
      2:7] <- c("Adjusted Cohen's d value",
                "Adjusted: Cohen's d. https://metaconvert.org/input.html",
                "es_from_cohen_d_adj()",
                "D+G", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "hedges_g",
      2:7] <- c("Hedges' g value",
                "Cohen's d or Hedges' g. https://metaconvert.org/input.html",
                "es_from_hedges_g()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "or",
      2:7] <- c("Odds ratio value",
                "Odds Ratio. https://metaconvert.org/input.html",
                "es_from_or()",
                "N/A", "OR+RR+NNT+D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "or_se",
      2:7] <- c("Odds ratio value + standard error",
                "Odds Ratio. https://metaconvert.org/input.html",
                "es_from_or_se()",
                "OR", "RR+NNT+D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "or_ci",
      2:7] <- c("Odds ratio value + 95% confidence interval",
                "Odds Ratio. https://metaconvert.org/input.html",
                "es_from_or_ci()",
                "OR", "RR+NNT+D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "or_pval",
      2:7] <- c("Odds ratio value + p-value",
                "Odds Ratio. https://metaconvert.org/input.html",
                "es_from_or_pval()",
                "OR", "RR+NNT+D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "logreg_t",
      2:7] <- c("OR or RR + Wald t-statistic from logistic/log-binomial regression",
                "Odds Ratio. https://metaconvert.org/input.html",
                "es_from_logreg_t()",
                "OR+RR", "NNT+D+G+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "pearson_r",
      2:7] <- c("Pearson's correlation coefficient",
                "Pearson's r or Fisher's z. https://metaconvert.org/input.html",
                "es_from_pearson_r()",
                "R+Z", "D+G+OR",
                "Non-adjusted")
  dat[dat$hierarch_name == "fisher_z",
      2:7] <- c("Fisher's r-to-z correlation coefficient",
                "Pearson's r or Fisher's z. https://metaconvert.org/input.html",
                "es_from_fisher_z()",
                "R+Z", "D+G+OR",
                "Non-adjusted")
  dat[dat$hierarch_name == "spearman_r",
      2:7] <- c("Spearman's rank correlation coefficient",
                "Pearson's r or Fisher's z. https://metaconvert.org/input.html",
                "es_from_spearman_rho()",
                "R+Z", "D+G+OR",
                "Non-adjusted")

  dat[dat$hierarch_name == "means_sd",
      2:7] <- c("Means and standard deviations of two independent groups",
                "Means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_sd()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "means_sd_pooled",
      2:7] <- c("Means and pooled standard deviation of two independent groups",
                "Means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_sd_pooled()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "means_se",
      2:7] <- c("Means and standard errors of two independent groups",
                "Means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_se()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "means_ci",
      2:7] <- c("Means and 95% confidence intervals of two independent groups",
                "Means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_ci()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")


  dat[dat$hierarch_name == "mean_change_sd",
      2:7] <- c("Mean changes from pre- to post-test and standard deviations of two independent groups",
                "Paired: Mean change and dispersion. https://metaconvert.org/input.html",
                "es_from_mean_change_sd()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mean_change_se",
      2:7] <- c("Mean changes from pre- to post-test and standard errors of two independent groups",
                "Paired: Mean change and dispersion. https://metaconvert.org/input.html",
                "es_from_mean_change_se()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mean_change_ci",
      2:7] <- c("Mean changes from pre- to post-test and 95% confidence intervals of two independent groups",
                "Paired: Mean change and dispersion. https://metaconvert.org/input.html",
                "es_from_mean_change_ci()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mean_change_pval",
      2:7] <- c("Mean changes from pre- to post-test and p-values of two independent groups",
                "Paired: Mean change and dispersion. https://metaconvert.org/input.html",
                "es_from_mean_change_pval()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "means_sd_pre_post",
      2:7] <- c("Means and standard deviations at pre- and post-test of two independent groups",
                "Paired: pre-post means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_sd_pre_post()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "means_se_pre_post",
      2:7] <- c("Means and standard errors at pre- and post-test of two independent groups",
                "Paired: pre-post means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_se_pre_post()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "means_ci_pre_post",
      2:7] <- c("Means and 95% confidence intervals at pre- and post-test of two independent groups",
                "Paired: pre-post means and dispersion. https://metaconvert.org/input.html",
                "es_from_means_ci_pre_post()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "paired_t",
      2:7] <- c("Paired t-tests of two independent groups",
                "Paired: Paired F- or t-test. https://metaconvert.org/input.html",
                "es_from_paired_t()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "paired_t_pval",
      2:7] <- c("Paired t-test p-values of two independent groups",
                "Paired: Paired F- or t-test. https://metaconvert.org/input.html",
                "es_from_paired_t_pval()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "paired_f",
      2:7] <- c("Paired F-tests of two independent groups",
                "Paired: Paired F- or t-test. https://metaconvert.org/input.html",
                "es_from_paired_f()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "paired_f_pval",
      2:7] <- c("Paired F-test p-values of two independent groups",
                "Paired: Paired F- or t-test. https://metaconvert.org/input.html",
                "es_from_paired_f_pval()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "paired_d",
      2:7] <- c("Within-group Cohen's d of two independent groups, with the type of its standardizer",
                "Paired: within-group Cohen's d or Hedges' g. https://metaconvert.org/input.html",
                "es_from_paired_d()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "paired_g",
      2:7] <- c("Within-group Hedges' g of two independent groups, with the type of its standardizer",
                "Paired: within-group Cohen's d or Hedges' g. https://metaconvert.org/input.html",
                "es_from_paired_g()",
                "D+G", "OR+R+Z",
                "Non-adjusted")

  # the t or F that compares the changes of two groups (the MD needs the two mean changes)
  dat[dat$hierarch_name == "student_t_change",
      2:7] <- c("Student t-test value comparing the mean changes of two independent groups",
                "Two groups: t or F comparing the changes. https://metaconvert.org/input.html",
                "es_from_student_t_change()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "anova_f_change",
      2:7] <- c("F-value of the group by time interaction of a mixed ANOVA (two groups, two time points)",
                "Two groups: t or F comparing the changes. https://metaconvert.org/input.html",
                "es_from_anova_f_change()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "student_t_change_pval",
      2:7] <- c("p-value of a Student t-test comparing the mean changes of two independent groups",
                "Two groups: t or F comparing the changes. https://metaconvert.org/input.html",
                "es_from_student_t_change_pval()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "anova_f_change_pval",
      2:7] <- c("p-value of the group by time interaction of a mixed ANOVA (two groups, two time points)",
                "Two groups: t or F comparing the changes. https://metaconvert.org/input.html",
                "es_from_anova_f_change_pval()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "etasq_change",
      2:7] <- c("Partial eta-squared of the group by time interaction of a mixed ANOVA (two groups, two time points)",
                "Two groups: t or F comparing the changes. https://metaconvert.org/input.html",
                "es_from_etasq_change()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  # the difference of the mean changes of two groups, and a d or g of their changes
  dat[dat$hierarch_name == "md_change_se",
      2:7] <- c("Difference between the mean changes of two independent groups, with its standard error",
                "Two groups: mean difference of the changes. https://metaconvert.org/input.html",
                "es_from_md_change_se()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "md_change_ci",
      2:7] <- c("Difference between the mean changes of two independent groups, with its 95% CI",
                "Two groups: mean difference of the changes. https://metaconvert.org/input.html",
                "es_from_md_change_ci()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "md_change_pval",
      2:7] <- c("Difference between the mean changes of two independent groups, with its p-value",
                "Two groups: mean difference of the changes. https://metaconvert.org/input.html",
                "es_from_md_change_pval()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "cohen_d_change",
      2:7] <- c("Cohen's d comparing the mean changes of two independent groups, with the type of its standardizer",
                "Two groups: Cohen's d or Hedges' g of the changes. https://metaconvert.org/input.html",
                "es_from_cohen_d_change()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "hedges_g_change",
      2:7] <- c("Hedges' g comparing the mean changes of two independent groups, with the type of its standardizer",
                "Two groups: Cohen's d or Hedges' g of the changes. https://metaconvert.org/input.html",
                "es_from_hedges_g_change()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  # the difference between the two groups in slope (group by time coefficient of a mixed model)
  dat[dat$hierarch_name == "slope_md_se",
      2:7] <- c("Difference in slope between two independent groups (group by time coefficient of a mixed model), its standard error, the length of the period and the baseline standard deviations",
                "Two groups: difference in slope. https://metaconvert.org/input.html",
                "es_from_slope_md_se()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "slope_md_ci",
      2:7] <- c("Difference in slope between two independent groups (group by time coefficient of a mixed model), its 95% confidence interval, the length of the period and the baseline standard deviations",
                "Two groups: difference in slope. https://metaconvert.org/input.html",
                "es_from_slope_md_ci()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "slope_md_t",
      2:7] <- c("Difference in slope between two independent groups (group by time coefficient of a mixed model), its t statistic, the length of the period and the baseline standard deviations",
                "Two groups: difference in slope. https://metaconvert.org/input.html",
                "es_from_slope_md_t()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "slope_md_pval",
      2:7] <- c("Difference in slope between two independent groups (group by time coefficient of a mixed model), its p-value, the length of the period and the baseline standard deviations",
                "Two groups: difference in slope. https://metaconvert.org/input.html",
                "es_from_slope_md_pval()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  # the z, U and p-value of a Mann-Whitney test, and its z on the changes (no mean difference)
  dat[dat$hierarch_name == "mann_whitney_z",
      2:7] <- c("z statistic of a Mann-Whitney test comparing two independent groups",
                "Two groups: Mann-Whitney test. https://metaconvert.org/input.html",
                "es_from_mann_whitney_z()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mann_whitney_u",
      2:7] <- c("U statistic of a Mann-Whitney test comparing two independent groups",
                "Two groups: Mann-Whitney test. https://metaconvert.org/input.html",
                "es_from_mann_whitney_u()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mann_whitney_pval",
      2:7] <- c("p-value of a Mann-Whitney test comparing two independent groups",
                "Two groups: Mann-Whitney test. https://metaconvert.org/input.html",
                "es_from_mann_whitney_pval()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mann_whitney_z_change",
      2:7] <- c("z statistic of a Mann-Whitney test comparing the changes of two independent groups",
                "Two groups: Mann-Whitney test. https://metaconvert.org/input.html",
                "es_from_mann_whitney_z_change()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mann_whitney_u_change",
      2:7] <- c("U statistic of a Mann-Whitney test comparing the changes of two independent groups",
                "Two groups: Mann-Whitney test. https://metaconvert.org/input.html",
                "es_from_mann_whitney_u_change()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "mann_whitney_pval_change",
      2:7] <- c("p-value of a Mann-Whitney test comparing the changes of two independent groups",
                "Two groups: Mann-Whitney test. https://metaconvert.org/input.html",
                "es_from_mann_whitney_pval_change()",
                "D+G", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "student_t",
      2:7] <- c("Student t-test value",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_student_t()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "student_t_pval",
      2:7] <- c("Student t-test p-values of two independent groups",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_student_t_pval()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "anova_f",
      2:7] <- c("F-value from a one-way ANOVA",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_anova_f()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "anova_f_pval",
      2:7] <- c("p-value from a one-way ANOVA",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_anova_pval()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "etasq",
      2:7] <- c("Eta-squared value from an ANOVA model",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_etasq()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "pt_bis_r",
      2:7] <- c("Point-biserial correlation coefficient value",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_pt_bis_r()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "pt_bis_r_pval",
      2:7] <- c("P-value of a point-biserial correlation",
                "ANOVA, t-test, or point-bis correlation. https://metaconvert.org/input.html",
                "es_from_pt_bis_r_pval()",
                "D+G", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "md_sd",
      2:7] <- c("Mean difference value between two independent groups and standard deviation",
                "Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_md_sd()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "md_se",
      2:7] <- c("Mean difference value between two independent groups and standard error",
                "Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_md_se()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "md_ci",
      2:7] <- c("Mean difference value between two independent groups and 95% confidence interval",
                "Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_md_ci()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "md_pval",
      2:7] <- c("Mean difference value between two independent groups and p-value",
                "Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_md_pval()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "med_quarts",
      2:7] <- c("Medians and quartiles of two independent groups",
                "Median, range and/or IQR. https://metaconvert.org/input.html",
                "es_from_med_quarts()",
                "N/A", "D+G+MD+OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "med_min_max",
      2:7] <- c("Medians and minimum+maximum values of two independent groups",
                "Median, range and/or IQR. https://metaconvert.org/input.html",
                "es_from_med_min_max()",
                "N/A", "D+G+MD+OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "med_min_max_quarts",
      2:7] <- c("Medians, quartiles and minimum+maximum values of two independent groups",
                "Median, range and/or IQR. https://metaconvert.org/input.html",
                "es_from_med_min_max_quarts()",
                "N/A", "D+G+MD+OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "means_plot",
      2:7] <- c("Means and bounds of standard deviations, standard errors, and/or 95% CIs of two independent groups extracted from a plot",
                "From a plot: Raw means. https://metaconvert.org/input.html",
                "es_from_plot_means()",
                "D+G+MD", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "ancova_means_plot",
      2:7] <- c("Adjusted means and bounds of standard deviations, standard errors, and/or 95% CIs of two independent groups extracted from a plot",
                "Adjusted: From plot: adjusted means. https://metaconvert.org/input.html",
                "es_from_plot_ancova_means()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")


  dat[dat$hierarch_name == "ancova_means_sd",
      2:7] <- c("Adjusted means and standard deviations (from an ANCOVA) of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_sd()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_se",
      2:7] <- c("Adjusted means and standard errors (from an ANCOVA) of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_se()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_ci",
      2:7] <- c("Adjusted means and 95% confidence intervals (from an ANCOVA) of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_ci()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_se_pre_post",
      2:7] <- c("Adjusted means at baseline and at the end and their standard errors (from a mixed model) of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_se_pre_post()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_ci_pre_post",
      2:7] <- c("Adjusted means at baseline and at the end and their 95% confidence intervals (from a mixed model) of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_ci_pre_post()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_sd_pooled",
      2:7] <- c("Adjusted means (from an ANCOVA) and crude pooled standard deviation of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_sd_pooled_crude()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_sd_pooled_adj",
      2:7] <- c("Adjusted means and pooled standard deviation (from an ANCOVA) of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_sd_pooled_adj()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")

  dat[dat$hierarch_name == "ancova_t",
      2:7] <- c("T-test value from an ANCOVA model",
                "Adjusted: ANCOVA statistics, eta-squared. https://metaconvert.org/input.html",
                "es_from_ancova_t()",
                "D+G", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_f",
      2:7] <- c("F-value from an ANCOVA model",
                "Adjusted: ANCOVA statistics, eta-squared. https://metaconvert.org/input.html",
                "es_from_ancova_f()",
                "D+G", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_t_pval",
      2:7] <- c("p-value of a t-test from an ANCOVA model",
                "Adjusted: ANCOVA statistics, eta-squared. https://metaconvert.org/input.html",
                "es_from_ancova_t_pval()",
                "D+G", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_f_pval",
      2:7] <- c("p-value of an F-test from an ANCOVA model",
                "Adjusted: ANCOVA statistics, eta-squared. https://metaconvert.org/input.html",
                "es_from_ancova_f_pval()",
                "D+G", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "etasq_adj",
      2:7] <- c("Partial eta-squared from an ANCOVA model",
                "Adjusted: ANCOVA statistics, eta-squared. https://metaconvert.org/input.html",
                "es_from_etasq_adj()",
                "D+G", "OR+R+Z",
                "Adjusted")

  dat[dat$hierarch_name == "ancova_md_sd",
      2:7] <- c("Adjusted mean difference value between two independent groups and standard deviation (from an ANCOVA model)",
                "Adjusted: Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_md_sd()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_md_se",
      2:7] <- c("Adjusted mean difference value between two independent groups and standard error (from an ANCOVA model)",
                "Adjusted: Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_md_se()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_md_ci",
      2:7] <- c("Adjusted mean difference value between two independent groups and 95% confidence interval (from an ANCOVA model)",
                "Adjusted: Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_md_ci()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_md_pval",
      2:7] <- c("Adjusted mean difference value between two independent groups and p-value (from an ANCOVA model)",
                "Adjusted: Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_md_pval()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_md_sd_pooled",
      2:7] <- c("Adjusted mean difference value between two independent groups (from an ANCOVA model) and crude pooled standard deviation",
                "Adjusted: Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_md_sd_pooled_crude()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_md_sd_crude",
      2:7] <- c("Adjusted mean difference value between two independent groups (from an ANCOVA model) and crude standard deviations of the two groups",
                "Adjusted: Mean difference and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_md_sd_crude()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")
  dat[dat$hierarch_name == "ancova_means_sd_crude",
      2:7] <- c("Adjusted means (from an ANCOVA) and crude standard deviations of two independent groups",
                "Adjusted: Means and dispersion. https://metaconvert.org/input.html",
                "es_from_ancova_means_sd_crude()",
                "D+G+MD", "OR+R+Z",
                "Adjusted")

  dat[dat$hierarch_name == "chisq",
      2:7] <- c("Chi-square value (obtained from a 2x2 table)",
                "Phi or chi-square. https://metaconvert.org/input.html",
                "es_from_chisq()",
                "OR+RR+RD+NNT+R+Z", "D+G",
                "Non-adjusted")
  dat[dat$hierarch_name == "chisq_pval",
      2:7] <- c("P-value of a Chi-square (obtained from a 2x2 table)",
                "Phi or chi-square. https://metaconvert.org/input.html",
                "es_from_chisq_pval()",
                "OR+RR+RD+NNT+R+Z", "D+G",
                "Non-adjusted")
  dat[dat$hierarch_name == "phi",
      2:7] <- c("Phi coefficient",
                "Phi or chi-square. https://metaconvert.org/input.html",
                "es_from_phi()",
                "OR+RR+RD+NNT+R+Z", "D+G",
                "Non-adjusted")


  dat[dat$hierarch_name == "2x2",
      2:7] <- c("Number of participants in each cell of a 2x2 table",
                "Contingency (2x2) table or proportions. https://metaconvert.org/input.html",
                "es_from_2x2()",
                "OR+RR+NNT", "D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "2x2_sum",
      2:7] <- c("Number of participants 'developing the disease' and row marginal sums",
                "Contingency (2x2) table or proportions. https://metaconvert.org/input.html",
                "es_from_2x2_sum()",
                "OR+RR+NNT", "D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "2x2_prop",
      2:7] <- c("Proportion of participants 'developing the disease' and row marginal proportions",
                "Contingency (2x2) table or proportions. https://metaconvert.org/input.html",
                "es_from_2x2_prop()",
                "OR+RR+NNT", "D+G+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "ordinal_counts",
      2:7] <- c("Number of participants in each category of an ordered rating (improved categories against the others)",
                "Contingency (2x2) table or proportions. https://metaconvert.org/input.html",
                "es_from_ordinal_counts()",
                "OR+RR+NNT", "D+G+R+Z",
                "Non-adjusted")


  dat[dat$hierarch_name == "rr_se",
      2:7] <- c("Risk ratio value + standard error",
                "Risk Ratio. https://metaconvert.org/input.html",
                "es_from_rr_se()",
                "RR", "OR+NNT",
                "Non-adjusted")
  dat[dat$hierarch_name == "rr_ci",
      2:7] <- c("Risk ratio value + 95% confidence interval",
                "Risk Ratio. https://metaconvert.org/input.html",
                "es_from_rr_ci()",
                "RR", "OR+NNT",
                "Non-adjusted")
  dat[dat$hierarch_name == "rr_pval",
      2:7] <- c("Risk ratio value + p-value",
                "Risk Ratio. https://metaconvert.org/input.html",
                "es_from_rr_pval()",
                "RR", "OR+NNT",
                "Non-adjusted")

  dat[dat$hierarch_name == "beta_std",
      2:7] <- c("Standardized regression estimate (with a dichotomous predictor)",
                "(Un-)Standardized regression coefficient. https://metaconvert.org/input.html",
                "es_from_beta_std()",
                "D+G", "OR+R+Z",
                "Non-adjusted")
  dat[dat$hierarch_name == "beta_unstd",
      2:7] <- c("Unstandardized regression estimate (with a dichotomous predictor)",
                "(Un-)Standardized regression coefficient. https://metaconvert.org/input.html",
                "es_from_beta_unstd()",
                "D+G", "OR+R+Z",
                "Non-adjusted")

  dat[dat$hierarch_name == "cases_time",
      2:7] <- c("Number of cases and disease-free observation time in two independent groups",
                "Incidence Rate Ratio. https://metaconvert.org/input.html",
                "es_from_cases_time()",
                "IRR", "RD+NNT",
                "Non-adjusted")

  dat[dat$hierarch_name == "variability_means_sd",
      2:7] <- c("Standard deviations (and means) of two independent groups",
                "Variability indices. https://metaconvert.org/input.html",
                "es_variab_from_means_sd()",
                "VR+CVR", "N/A",
                "Non-adjusted")
  dat[dat$hierarch_name == "variability_means_ci",
      2:7] <- c("95% CIs around means (and means) of two independent groups",
                "Variability indices. https://metaconvert.org/input.html",
                "es_variab_from_means_ci()",
                "VR+CVR", "N/A",
                "Non-adjusted")
  dat[dat$hierarch_name == "variability_means_se",
      2:7] <- c("Standard errors (and means) of two independent groups",
                "Variability indices. https://metaconvert.org/input.html",
                "es_variab_from_means_se()",
                "VR+CVR", "N/A",
                "Non-adjusted")

  dat[dat$hierarch_name == "rd_se",
      2:7] <- c("Risk difference value + standard error",
                "Help page: ?es_from_rd_se",
                "es_from_rd_se()",
                "RD+NNT", "OR+RR",
                "Non-adjusted")
  dat[dat$hierarch_name == "rd_ci",
      2:7] <- c("Risk difference value + 95% CI",
                "Help page: ?es_from_rd_ci",
                "es_from_rd_ci()",
                "RD+NNT", "OR+RR",
                "Non-adjusted")
  dat[dat$hierarch_name == "rd_pval",
      2:7] <- c("Risk difference value + p-value",
                "Help page: ?es_from_rd_pval",
                "es_from_rd_pval()",
                "RD+NNT", "OR+RR",
                "Non-adjusted")

  # Match whole "+"-separated measure codes: a substring test counted "IRR" as RR, and
  # pasting the two columns without a separator turned "D+G+OR" + "R+Z" into "ORR".
  .has_code <- function(cols, code) {
    vapply(cols, function(s) code %in% trimws(strsplit(s, "+", fixed = TRUE)[[1]]), logical(1))
  }
  .both <- paste(dat[, 5], dat[, 6], sep = "+")
  if (type_of_measure == "natural+converted") {
    dat = switch(measure,
                 "d" = subset(dat, .has_code(.both, "D")),
                 "g" = subset(dat, .has_code(.both, "G")),
                 "md" = subset(dat, .has_code(.both, "MD")),
                 "or" = subset(dat, .has_code(.both, "OR")),
                 "rr" = subset(dat, .has_code(.both, "RR")),
                 "nnt" = ,
                 "rd" = subset(dat, .has_code(.both, "NNT")),
                 "r" = subset(dat, .has_code(.both, "R")),
                 "z" = ,
                 "Z" = subset(dat, .has_code(.both, "Z")),
                 "irr" = subset(dat, .has_code(.both, "IRR")),
                 "logvr" = subset(dat, .has_code(.both, "VR")),
                 "logcvr" = subset(dat, .has_code(.both, "CVR")),
                 "all" = dat
    )
  } else if (type_of_measure == "natural") {
    dat = switch(measure,
                 "d" = subset(dat, .has_code(dat[, 5], "D")),
                 "g" = subset(dat, .has_code(dat[, 5], "G")),
                 "md" = subset(dat, .has_code(dat[, 5], "MD")),
                 "or" = subset(dat, .has_code(dat[, 5], "OR")),
                 "rr" = subset(dat, .has_code(dat[, 5], "RR")),
                 "nnt" = ,
                 "rd" = subset(dat, .has_code(dat[, 5], "NNT")),
                 "r" = subset(dat, .has_code(dat[, 5], "R")),
                 "z" = ,
                 "Z" = subset(dat, .has_code(dat[, 5], "Z")),
                 "irr" = subset(dat, .has_code(dat[, 5], "IRR")),
                 "logvr" = subset(dat, .has_code(dat[, 5], "VR")),
                 "logcvr" = subset(dat, .has_code(dat[, 5], "CVR")),
                 # every type of input data under measure = "all", whatever type_of_measure
                 # (audit of the diff 0e78fae..0222fd2, jD-10): the rows with no natural measure
                 # (the three median routes and an odds ratio without its standard error) were
                 # left out, so the table the help of convert_df() points to for the names of
                 # its hierarchy listed 74 of the 78 methods
                 "all" = dat
    )
  } else {
    stop(paste0("Incorrect type_of_measure: ", type_of_measure))
  }

  # an interval of another level is read with 'ci_level' (2026-12-31)
  dat$name_input_data <- gsub("95% (CIs?|confidence intervals?)( around means \\(and means\\))?",
                              "\\1\\2 (95%, or the level entered in ci_level)", dat$name_input_data)

  # list_input_data names the card of the web page that lists the input (audit 2026-11-02,
  # H-06: it pointed to numbered sections the page no longer has, and the number of the
  # mean changes and of the pre/post means were swapped), so the rows sort by card name,
  # which keeps the methods of one card together
  dat = dat[order(dat$list_input_data), ]
  dat = dat[order(dat$adjusted_input_data, decreasing=TRUE), ]

  if (extension == "data.frame") {
    dat
  } else if (extension != ".xlsx") {
    rio::export(dat, paste0(name, extension))
    if (verbose) {
      message(paste0("Sheet created at location:\n\n", getwd(), "/",
                         name, extension,
                         "\n\n Good luck with your research!"))
    }
  } else {
    rio::export(dat, paste0(name, extension), overwrite = TRUE)
    if (verbose) {
      message(paste0("Sheet created at location:\n\n", getwd(), "/",
                         name, extension,
                         "\n\n Good luck with your research!"))
    }
  }
}

# The file written by data_extraction_sheet(), see_input_data() and compare_df(output = "xlsx"):
# an existing file is replaced only with overwrite = TRUE (tA-01 of the submission audit of 2.0.2,
# decided by the maintainer on 2026-12-08). They replaced it without a word, as rio::export() and
# compareDF do. The check comes before anything is computed, so a refused call writes nothing.
.refuse_existing_file <- function(path, overwrite, fn) {
  if (!overwrite && file.exists(path)) {
    stop(fn, "(): the file '", path, "' already exists. Use overwrite = TRUE to replace it.",
         call. = FALSE)
  }
  invisible(NULL)
}

# The path a file writer shows in its message: a full path (a drive letter, a leading slash or
# backslash, or a tilde) as the user gave it, a relative one after the working directory. The
# message of compare_df(output = "xlsx") put getwd() before a full path, which named a file
# that does not exist (preparation of 2.0.3 for CRAN, the maintainer's request of 2026-12-10).
.shown_path <- function(path) {
  full <- grepl("^([A-Za-z]:|/|~)", path) || startsWith(path, "\\")
  if (full) path else paste0(getwd(), "/", path)
}

# The choice options of data_extraction_sheet() and see_input_data() (broad audit of 59f8bb0,
# hX-03 / hX-04): a single value, read as text (a factor by its label), case and surrounding
# spaces folded as for every other option of the package (Q5 of 2026-11-07, mM-01). NA, an
# empty value or a vector stops on one line naming the argument. A value outside `choices` is
# returned folded, for the function's own message (which says what each function covers). An
# argument left at its default is the first choice.
.sheet_option <- function(value, arg_name, choices, given) {
  if (!given) return(choices[1])
  v <- .fold_choice(value)
  if (length(v) != 1L || is.na(v) || !is.character(v)) .validate_choice_argument(value, arg_name, choices)
  v
}

# The extension: "data.frame", or a file extension starting with a point (".xlsx"), which
# rio::export() reads; anything else stops on one line naming the argument.
.sheet_extension <- function(value, given) {
  choices <- c("data.frame", ".txt", ".csv", ".xlsx")
  v <- .sheet_option(value, "extension", choices, given)
  if (!identical(v, "data.frame") && !grepl("^\\.[a-z0-9]+$", v)) {
    .validate_choice_argument(value, "extension", choices)
  }
  v
}
