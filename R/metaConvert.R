#' metaConvert: An R Package Dedicated to Automated Effect Size Calculations
#'
#' \pkg{metaConvert} computes effect sizes from the summary statistics reported in
#' primary studies. It estimates 23 effect size measures from a dataset in the
#' package's wide format, and offers tools to prepare that dataset, aggregate
#' dependent effect sizes and compare two extractions of the same studies. It is
#' designed for systematic reviews with meta-analysis, but any researcher who
#' needs an effect size can use it.
#'
#' # Workflow
#' 1. Prepare the dataset with \code{\link{data_extraction_sheet}()}, which lists
#'    the columns that can estimate a measure and what to enter in each.
#' 2. Compute the effect sizes with \code{\link{convert_df}()}.
#' 3. Pass the result to \code{\link{summary.metaConvert}()} to obtain one effect
#'    size per row, with quality flags, ready for meta-analysis.
#'
#' # Other tools
#' - \code{\link{see_input_data}()} lists the types of input data from which each
#'   measure can be estimated. It covers the measures of the \code{measure = "d"}
#'   hierarchy; for the others, use \code{data_extraction_sheet(measure = "all")}.
#' - \code{\link{pool_arms}()} pools or splits the arms of multi-arm trials.
#' - \code{\link{aggregate_df}()} aggregates dependent effect sizes: several subgroups or
#'   outcomes with the formulas of Borenstein et al. (2009), several time points by generalized least
#'   squares under a first-order autoregressive correlation.
#' - \code{\link{es_formulas}()} shows how much each effect size depends on the
#'   choice of conversion formula.
#' - \code{\link{compare_df}()} flags the differences between two datasets
#'   extracted by two reviewers.
#' - \code{\link{compute_sem}()}, \code{\link{compute_sdc}()},
#'   \code{\link{reliability_backtransform}()} and the other psychometric
#'   functions support reviews of measurement properties; see
#'   \code{vignette("Psychometrics", package = "metaConvert")}.
#'
#' @details
#'
#' # Format of the dataset
#' \code{\link{convert_df}()} has no arguments naming the columns of your dataset:
#' it recognises them by their names, so the dataset must use the column names of
#' the package. Two tools list them:
#' 1. \code{\link{data_extraction_sheet}()} returns a sheet with the columns used to
#'    estimate a measure and a description of what each should contain. With
#'    \code{measure = "all"} it gives every column, and \code{extension} writes the sheet
#'    to an Excel, csv or txt file.
#' 2. \code{\link{see_input_data}()} lists the types of input data and the effect
#'    size measures estimated or converted from each, and points to the
#'    corresponding tables at <https://metaconvert.org>.
#'
#' # Effect size measures available
#'
#' Twenty-three effect size measures are accepted:
#'
#' \itemize{
#'  \item \bold{"d"}: standardized mean difference (i.e., Cohen's d)
#'  \item \bold{"g"}: Hedges' g
#'  \item \bold{"md"}: mean difference
#'  \item \bold{"dw"}: within-group standardized mean difference
#'  \item \bold{"gw"}: within-group Hedges' g
#'  \item \bold{"mdw"}: within-group mean difference
#'  \item \bold{"r"}: correlation coefficient
#'  \item \bold{"z"}: Fisher's r-to-z correlation
#'  \item \bold{"rp"}: partial correlation coefficient
#'  \item \bold{"zp"}: Fisher's r-to-z transformation of the partial correlation coefficient
#'  \item \bold{"or"} or \bold{"logor"}: odds ratio or its logarithm
#'  \item \bold{"rr"} or \bold{"logrr"}: risk ratio or its logarithm
#'  \item \bold{"irr"} or \bold{"logirr"}: incidence rate ratio or its logarithm
#'  \item \bold{"hr"} or \bold{"loghr"}: hazard ratio or its logarithm (accepted only as user input)
#'  \item \bold{"rd"}: risk difference
#'  \item \bold{"nnt"}: number needed to treat
#'  \item \bold{"logcvr"}: log coefficient of variation ratio
#'  \item \bold{"logvr"}: log variability ratio
#'  \item \bold{"prop"}: single-group proportion
#'  \item \bold{"alpha"}: Cronbach's alpha
#'  \item \bold{"omega"}: McDonald's omega
#'  \item \bold{"icc"}: intraclass correlation coefficient
#'  \item \bold{"sem"}: standard error of measurement
#' }
#'
#' # Output of the calculation functions
#' Every calculation function (`es_from_*()`) returns a data frame with the
#' column \code{info_used} (the input data used to generate the effect size) and,
#' for each effect size measure it computes, four columns: the value, its
#' standard error (`_se`) and the bounds of its 95% CI (`_ci_lo`, `_ci_up`). For
#' example, a function computing Hedges' g returns \code{g}, \code{g_se},
#' \code{g_ci_lo} and \code{g_ci_up}. The columns are named after the
#' measures listed above, with the ratio measures on the log scale (\code{logor},
#' \code{logrr}, \code{logirr}, \code{loghr}). \code{prop}, \code{alpha},
#' \code{omega}, \code{icc} and \code{sem} are on the scale set by the
#' \code{prop_to_es}, \code{alpha_to_es}, \code{omega_to_es}, \code{icc_to_es}
#' and \code{sem_to_es} arguments.
#'
#' @references
#' Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R. (2009). Introduction to meta-analysis. John Wiley & Sons.
#'
#' @md
#'
#' @name metaConvert-package
"_PACKAGE"

#' @importFrom stats sd aggregate.data.frame df dnorm na.omit optimize pnorm pt qnorm qt setNames
#' @importFrom utils packageVersion
NULL
utils::globalVariables(c(
  "y", "discard", "reshape",
  "row_id", "study_id", "author", "year", "predictor",
  "outcome", "info_expected", "adjusted_input", "df.haza"
))
