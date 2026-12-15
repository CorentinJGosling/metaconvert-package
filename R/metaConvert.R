#' metaConvert: An Automatic Suite for Estimation of Various Effect Size Measures
#'
#' \pkg{metaConvert} computes effect sizes from the summary statistics reported in
#' primary studies. It estimates 23 effect size measures from a dataset in the wide
#' format of the package.
#'
#' It also offers tools to prepare that dataset, aggregate dependent effect sizes and
#' compare two extractions of the same studies. It is designed for systematic reviews
#' with meta-analysis, but any researcher who needs an effect size can use it.
#'
#' # Workflow
#' 1. Prepare the dataset with [data_extraction_sheet()] (see "Format of the dataset"
#'    below)
#' 2. Compute the effect sizes with [convert_df()]
#' 3. Pass the result to [summary.metaConvert()] to obtain one effect size per row and
#'    its quality flags
#'
#' # Other tools
#' - [see_input_data()] lists the types of input data from which each measure can be
#'   estimated. For the measures it does not cover, use
#'   `data_extraction_sheet(measure = "all")`
#' - [pool_arms()] pools or splits the arms of multi-arm trials
#' - [aggregate_df()] combines dependent effect sizes. It uses the formulas of Borenstein
#'   et al. (2009) for several subgroups or outcomes, and generalized least
#'   squares under a first-order autoregressive correlation for several time points
#' - [es_formulas()] shows how much each effect size depends on the choice of conversion
#'   formula
#' - [compare_df()] flags the differences between two datasets extracted by two
#'   reviewers
#' - [compute_sem()], [compute_sdc()], [reliability_backtransform()] and the other
#'   psychometric functions support reviews of measurement properties (see
#'   `vignette("Psychometrics", package = "metaConvert")`)
#'
#' @details
#'
#' # Format of the dataset
#' [convert_df()] has no argument that names the columns of your dataset. It finds them
#' by their names, so the dataset must use the column names of the package.
#'
#' Two tools list these names
#'
#' 1. [data_extraction_sheet()] returns a sheet with the columns used to estimate a
#'    measure and a description of what each should contain. With `measure = "all"` it
#'    gives every column, and `extension` writes the sheet to an Excel, csv or txt file
#' 2. [see_input_data()] lists the types of input data and the effect size measures
#'    estimated or converted from each, and points to the corresponding tables at
#'    <https://metaconvert.org>
#'
#' # Effect size measures available
#'
#' | `measure` | Effect size measure |
#' |---|---|
#' | `"d"` | Cohen's d |
#' | `"g"` | Hedges' g |
#' | `"md"` | Mean difference |
#' | `"dw"` | Within-group Cohen's d |
#' | `"gw"` | Within-group Hedges' g |
#' | `"mdw"` | Within-group mean difference |
#' | `"r"` | Correlation coefficient |
#' | `"z"` | Fisher's z of a correlation |
#' | `"rp"` | Partial correlation coefficient |
#' | `"zp"` | Fisher's z of a partial correlation |
#' | `"or"`, `"logor"` | Odds ratio, or its logarithm |
#' | `"rr"`, `"logrr"` | Risk ratio, or its logarithm |
#' | `"irr"`, `"logirr"` | Incidence rate ratio, or its logarithm |
#' | `"hr"`, `"loghr"` | Hazard ratio, or its logarithm (only from a value entered by the user) |
#' | `"rd"` | Risk difference |
#' | `"nnt"` | Number needed to treat |
#' | `"logvr"` | Log variability ratio |
#' | `"logcvr"` | Log coefficient of variation ratio |
#' | `"prop"` | Proportion of one group |
#' | `"alpha"` | Cronbach's alpha |
#' | `"omega"` | McDonald's omega |
#' | `"icc"` | Intraclass correlation coefficient |
#' | `"sem"` | Standard error of measurement |
#'
#' # Output of the calculation functions
#' Every calculation function (`es_from_*()`) returns a data frame with these columns
#' (here for a function that computes Hedges' g)
#'
#' | Column | Content |
#' |---|---|
#' | `info_used` | Input data used to compute the effect size |
#' | `g` | Value of the effect size |
#' | `g_se` | Its standard error |
#' | `g_ci_lo`, `g_ci_up` | Bounds of its 95% CI |
#'
#' The columns are named after the measures above, and the ratio measures are on the
#' log scale (`logor`, `logrr`, `logirr`, `loghr`). `prop`, `alpha`, `omega`, `icc` and
#' `sem` are on the scale set by the arguments `prop_to_es`, `alpha_to_es`,
#' `omega_to_es`, `icc_to_es` and `sem_to_es`.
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
