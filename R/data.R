#' Meta-analytic dataset inspired by Haza and colleagues (2024)
#'
#' Dataset of a meta-analysis on the specificity of the social functioning of children with
#' ADHD (compared with healthy controls) in case-control studies. Most of its columns use the
#' names of \code{\link{data_extraction_sheet}()}, so it can be passed directly to
#' \code{\link{convert_df}()}.
#'
#' The dataset contains
#' \enumerate{
#'   \item several effect sizes from participants who completed several outcomes
#'   \item several effect sizes from one study with several subgroups
#'   \item overlapping information for one comparison
#'   \item several types of input data that give a standardized mean difference
#' }
#'
#' The input checks of \code{\link{convert_df}()} flag three rows of this dataset as
#' invalid. In row 51 the chi-square (entered with \code{reverse_chisq = TRUE}) is larger
#' than a negative association allows with the margins of its table.
#'
#' Row 147 repeats row 78, and in both one group has a standard deviation of zero
#' (\code{ancova_mean_sd_nexp}). Several columns also contain statistics that carry no sign
#' (F, chi-square, p-values), and a warning of \code{\link{convert_df}()} reminds you to set
#' their direction with the \code{reverse_*} columns.
#'
#' @source Haza B, Gosling CJ, Ciminaghi F, Conty L & Pinabiaux C (2024). Research Review: Social cognition and everyday social skills in children and adolescents with attention-deficit/hyperactivity disorder: a meta-analysis of case-control studies. Journal of Child Psychology and Psychiatry, 65(9), 1245-1254. https://doi.org/10.1111/jcpp.14006
"df.haza"

#' Short version of the df.haza dataset
#'
#' A shorter version of the \code{\link{df.haza}} dataset, with 37 rows, used in
#' the Tutorial vignette.
#'
#' @format A data frame with 37 rows and 109 columns (the columns of \code{\link{df.haza}}
#'   and three working columns)
#'
#' @source Haza B, Gosling CJ, Ciminaghi F, Conty L & Pinabiaux C (2024). Research Review: Social cognition and everyday social skills in children and adolescents with attention-deficit/hyperactivity disorder: a meta-analysis of case-control studies. Journal of Child Psychology and Psychiatry, 65(9), 1245-1254. https://doi.org/10.1111/jcpp.14006
"df.short"


#' Fictitious dataset 1
#'
#' First fictitious dataset, to illustrate \code{\link{compare_df}}. It differs
#' slightly from \code{\link{df.compare2}}.
#'
"df.compare1"

#' Fictitious dataset 2
#'
#' Second fictitious dataset, to illustrate \code{\link{compare_df}}. It differs
#' slightly from \code{\link{df.compare1}}.
#'
"df.compare2"

#' Simulated dataset for a COSMIN systematic review
#'
#' Simulated dataset of a systematic review evaluating measurement properties
#' of a fictional patient-reported outcome measure (the Mental Health Wellbeing
#' Scale, MHWS), following the COSMIN guidance for systematic reviews of
#' measurement instruments. It was designed to demonstrate the psychometric functions of
#' metaConvert.
#'
#' The dataset contains studies that report
#' \itemize{
#'   \item Internal consistency (Cronbach's alpha)
#'   \item Test-retest reliability (ICC)
#'   \item Criterion and construct validity (Pearson and Spearman correlations)
#'   \item Responsiveness (change-score correlations)
#'   \item Floor and ceiling effects (proportions)
#' }
#'
#' Additional columns support the standalone psychometric functions (standard
#' error of measurement, smallest detectable change, correction for attenuation,
#' change-score reliability).
#'
"df.psychom"
