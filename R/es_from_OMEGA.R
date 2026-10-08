#' Convert McDonald's omega into an effect size measure
#'
#' Puts a reported omega on the analysis scale chosen by \code{omega_to_es}. The
#' default is the transformed scale of Bonett (2002), \eqn{\ln(1 - \omega)}, called
#' the Bonett scale below. The standard error comes from the study: its reported
#' standard error or confidence interval. Unlike that of alpha, it is not computed
#' from the sample size and the number of items. A row with neither keeps its
#' estimate but is not pooled, unless you set \code{omega_se_source = "closed_form"}
#' (see Details).
#'
#' @param omega McDonald's omega reliability coefficient (natural scale, usually between 0 and 1)
#' @param omega_se standard error of omega, on the natural (coefficient) scale
#' @param omega_ci_lo lower bound of the 95% confidence interval of omega (natural scale)
#' @param omega_ci_up upper bound of the 95% confidence interval of omega (natural scale)
#' @param n_sample the total number of participants who completed the scale. It
#'   enters the standard error only under \code{omega_se_source = "closed_form"},
#'   where a row without it gets \code{omega_se = NA}. Otherwise it is carried
#'   through for reporting and moderator analyses.
#' @param n_items number of items in the scale. Like \code{n_sample}, it enters the
#'   standard error only under \code{omega_se_source = "closed_form"}.
#' @param omega_type which omega is reported: \code{"total"} (default), \code{"hierarchical"},
#'   \code{"asymptotic"}, \code{"subscale"} (\eqn{\omega_S}, the reliability of a subscale
#'   score: general plus specific variance) or \code{"hierarchical_subscale"}
#'   (\eqn{\omega_{HS}}, the specific factor's share of a subscale score once the general
#'   factor is partialled out). These are different quantities and must not be pooled
#'   together (see Details).
#' @param omega_matrix which correlation matrix and metric the omega was computed on:
#'   \code{"pearson"} (a linear factor model of Pearson covariances or correlations),
#'   \code{"polychoric"} (ordinal omega: loadings from polychoric or tetrachoric
#'   correlations, the reliability of latent responses), \code{"categorical"} (Green &
#'   Yang's categorical omega: a polychoric model carried back to the observed sum-score
#'   metric) or \code{"unspecified"} (default). Case-insensitive, with common synonyms
#'   accepted. Like \code{omega_estimator}, it changes no number, but a pool mixing two
#'   known values is flagged (see Details).
#' @param omega_estimator how omega was estimated in the primary study: one of
#'   \code{"cfa_bifactor"}, \code{"cfa_1factor"}, \code{"efa_schmid_leiman"},
#'   \code{"first_pc"}, \code{"first_pf"} or \code{"unspecified"} (default).
#'   Case-insensitive, with the common synonyms accepted. It changes no number, but a
#'   pool that mixes estimators is flagged, because the estimator moves omega far more
#'   than most moderators do (see Details).
#' @param omega_se_source what to do when the study reported neither
#'   \code{omega_se} nor a confidence interval. \code{"reported"} (default) returns
#'   \code{omega_se = NA}: the row keeps its effect size and stays visible, but
#'   \code{summary()} leaves it out of the pool. \code{"closed_form"} computes it
#'   from \code{n_sample} and \code{n_items} with the formula used for alpha, on the
#'   \code{omega_to_es} scale (see Details).
#' @param omega_to_es method used to compute the effect size from omega. One of
#'   \code{"bonett"} (default), \code{"raw"} or \code{"hakstian_whalen"}, matching
#'   \code{\link{es_from_cronbach_alpha}}.
#'
#' @details
#' \strong{Where the standard error comes from.} Alpha has a sampling variance that
#' depends only on the sample size n and the number of items k (called the
#' \eqn{(n, k)} formula on this page). Bonett's \eqn{2k/((k-1)(n-2))} and the
#' Hakstian-Whalen variance both follow from the Feldt (1965) / Kristof (1963)
#' result that \eqn{(1 - r)/(1 - \alpha)} is distributed as \eqn{F}. That result holds under
#' essential tau-equivalence, compound symmetry and multivariate normality, and omega
#' exists precisely to drop tau-equivalence. Under a correct unidimensional
#' congeneric normal model, the Bonett formula of alpha, applied on the
#' \eqn{\ln(1 - \omega)} scale, gives a standard error close to the normal-theory
#' standard error of \eqn{\omega_{total}}. It is too small, however, in the
#' situations where omega is chosen over alpha: 7.6% and 25.6% narrower than
#' the two bootstrap intervals published by Flora (2020), and up to about 25%
#' narrower for a bifactor \eqn{\omega_h}
#' (most with two group factors, little with four or more). The
#' sampling variance of \eqn{\omega_h} depends on the number of group factors
#' \eqn{m} rather than on k (under normal theory,
#' \eqn{SE(\ln(1-\omega_h)) = \sqrt{2m/((m-1)n)}}). A printed table of loadings does
#' not help: Raykov's (2002) delta method, evaluated from the loadings, gives
#' essentially the same value as the \eqn{(n, k)} formula. The recommended interval
#' remains a bootstrap (BCa) interval computed from raw data (Kelley &
#' Pornprasertmanit, 2016). The standard error is therefore taken from what the
#' study reported, in this order:
#'
#' \enumerate{
#'   \item \code{omega_se}, read on the natural scale and mapped to the analysis
#'     scale by the delta method:
#'     \deqn{SE_T = SE_\omega / (1 - \omega)}  (bonett)
#'     \deqn{SE_T = SE_\omega / (3 (1 - \omega)^{2/3})}  (hakstian_whalen)
#'   \item otherwise the reported confidence interval, whose bounds are transformed
#'     and differenced. Transforming the bounds, rather than the point estimate, keeps
#'     this correct for the asymmetric bootstrap intervals that omega usually carries,
#'     since a BCa interval is transformation-respecting.
#'   \item otherwise, under the default \code{omega_se_source = "reported"}, the effect
#'     size is returned with \code{omega_se = NA}. The row stays visible and countable,
#'     but \code{summary()} leaves it out of the pool, and \code{summary(flags = TRUE)}
#'     names it
#'     (\code{[INFO] 'omega' reported without a standard error or confidence interval}).
#'     Under \code{omega_se_source = "closed_form"}, this last step uses
#'     the \eqn{(n, k)} formula of alpha on the selected scale, so \code{n_sample} and
#'     \code{n_items} become inputs to the standard error.
#' }
#'
#' \strong{The \code{"closed_form"} option.} Every published omega reliability
#' generalisation computes the variance with the \eqn{(n, k)} formula of alpha. This
#' is what \code{metafor::escalc(measure = "ABT")} returns with omega in the alpha
#' slot, and no primary study reports a standard error for omega. The option lets you
#' reproduce that literature. It is not the default because it brings rows without a
#' reported uncertainty into the pool, and so changes the pooled results. In
#' simulations, the formula was about as accurate for omega as for alpha from 8 items
#' on: for both coefficients, its standard error ranged from 0.47 to 1.09 times the
#' empirical one, depending on the items (see \code{\link{es_from_cronbach_alpha}}).
#' This does not make it safe for reliability generalisation in general: the choice
#' of estimator alone moves \eqn{\omega_h} by up to 0.40, roughly 15 of these
#' standard errors (see \code{omega_estimator} below).
#'
#' \strong{Types of omega.} \code{"total"} is the proportion of total score variance
#' due to all common factors. \code{"hierarchical"} is the proportion due to the
#' general factor only, and is systematically smaller. They answer different
#' questions and must not share a pool: \code{summary(flags = TRUE)} notes a pool
#' that mixes them.
#'
#' On a bifactor model the subscales carry two more omegas (Rodriguez, Reise &
#' Haviland, 2016). \code{"subscale"} (\eqn{\omega_S}) is the proportion of a subscale
#' score's variance due to the general and the specific factor together, that is, the
#' reliability of that subscale score. \code{"hierarchical_subscale"}
#' (\eqn{\omega_{HS}}, reported as "omega group" by \code{psych::omega()}) is the
#' proportion due to the specific factor alone. \eqn{\omega_{HS}} typically sits
#' around .05 to .30, where \eqn{\omega_S} sits around .80. It is a dimensionality
#' index (does the subscale carry reliable variance beyond the total?) rather than the
#' reliability of a score anyone uses, and it does not belong in a reliability
#' generalisation of subscale scores. Because the two share the word "subscale" in
#' most papers, a \code{"total"} or \code{"subscale"} omega at or below
#' \code{flag_options$omega_hs_suspect_max} (default .40) is flagged as a possible
#' mislabelled \eqn{\omega_{HS}} (\code{[UNUSUAL] Low omega for its label}).
#'
#' \strong{Which correlation matrix: the \code{omega_matrix} column.} An omega fitted
#' to polychoric correlations ("ordinal omega", the usual output of a WLSMV
#' categorical CFA when omega is computed from the standardised loadings) estimates the
#' reliability of the continuous latent responses assumed to underlie the categories.
#' It is not the reliability of the observed sum score, and it runs systematically
#' above a Pearson-based omega on the same data, the more so with few categories and
#' skewed items (the argument of Chalmers, 2018, about ordinal alpha carries over).
#' Green & Yang's (2009) categorical omega uses the same polychoric model but carries
#' it back to the observed sum-score metric. It therefore targets the same quantity as
#' a Pearson-based omega while fitting the ordinal items properly (Yang & Green,
#' 2015). Record which in \code{omega_matrix}. A WLSMV fit alone does not settle it,
#' since both ordinal and categorical omega can be computed from one, so
#' \code{"wlsmv"} is not accepted as a synonym. \code{summary(flags = TRUE)} notes a
#' pool in which two known values coexist (\code{[INFO] Pool mixes omega metrics});
#' \code{"unspecified"} is not counted as a value, for the reason given for
#' \code{omega_estimator} below.
#'
#' \strong{Do not pool omega with alpha.} Under a congeneric model
#' \eqn{\omega_{total} \ge \alpha}, with equality only under exact tau-equivalence, so
#' the two are different quantities and their average is neither. There is a second
#' reason, specific to this package: the standard errors of alpha are computed here
#' from n and k, while those of omega come from reported (often bootstrap) intervals.
#' The weights would then differ systematically by coefficient, so the coefficient
#' would be perfectly confounded with precision. Run two pools and report them side by
#' side. If a study reports both, estimate the gap as a within-study paired contrast
#' rather than by differencing two separately pooled means (the two coefficients are
#' computed on the same data and are near-perfectly dependent).
#'
#' \strong{Which estimator produced the number matters more than most moderators.}
#' Omega is not one computation. Zinbarg et al. (2006) applied several estimators to
#' identical data. The first principal component overestimated \eqn{\omega_h} by
#' about +0.40 on average, against about +0.02 for a hierarchical (bifactor)
#' confirmatory factor analysis. Revelle & Zinbarg (2009) record EFA returning
#' \eqn{\omega_h = .04} where CFA returns exactly 0.0 on the same data. A bias of that
#' size is larger than any moderator effect a reliability-generalization review is
#' likely to report. A pool that mixes estimators can therefore manufacture a
#' "finding" that is purely an artefact of the software each author ran. Record the
#' estimator in \code{omega_estimator}. A pool mixing two known estimators is flagged
#' (\code{[INFO] Pool mixes omega estimators}). Rows left \code{"unspecified"} are
#' not counted as mixing, or the flag would fire on nearly every real dataset.
#'
#' In practice the estimator can usually be coded from the software a paper reports:
#' \code{psych::omega()} performs an EFA with a Schmid-Leiman transformation
#' (\code{"efa_schmid_leiman"}), while \code{semTools::compRelSEM()} and
#' \code{MBESS::ci.reliability} are CFA-based (\code{"cfa_1factor"} or
#' \code{"cfa_bifactor"} according to the fitted model).
#'
#' \strong{Two extraction traps to check before copying a number.}
#'
#' \enumerate{
#'   \item \strong{Do not recompute omega from a printed loadings table unless the
#'     residual variances are printed too.} \code{lavaan}'s \code{std.lv = TRUE}
#'     fixes the factor variance to 1, not the item variances, so the "Estimate"
#'     column is unstandardised. Assuming
#'     \eqn{\theta_j = 1 - \lambda_j^2} from such a table gives 0.7725 for the
#'     worked example in Flora (2020) whose published omega is 0.5999, an error of
#'     +0.17 that nothing downstream can detect.
#'   \item \strong{On a bifactor model, the output row labelled "omega" is not
#'     \eqn{\omega_h}.} In \code{semTools} it is the total (0.97 in Flora's
#'     example) where \eqn{\omega_h} is 0.91. Copy the row you mean, and record
#'     which one in \code{omega_type}.
#' }
#'
#' \strong{Heywood cases and the bounds of omega.} An estimated \eqn{\omega \ge 1}
#' comes from an improper solution (a negative estimated error variance) and is not
#' simply a transcription error. Under the default \code{correct_inputs = TRUE},
#' \code{\link{convert_df}} sets an omega outside \eqn{[0, 1]} to \code{NA}, with an
#' \code{[INVALID] Out-of-range omega} flag, before this function is called, so a
#' Heywood omega cannot enter the pool at full weight on the raw scale. A direct
#' call to \code{es_from_omega()} keeps the value:
#' above 1 the Bonett and Hakstian-Whalen scales have no transform and return
#' \code{NA}, while \code{"raw"} returns the value so that it stays inspectable. To
#' inspect such a value through the pipeline, use
#' \code{convert_df(x, measure = "omega", omega_to_es = "raw", correct_inputs = FALSE)}.
#'
#' The lower bound of omega is 0, whereas alpha has none. Omega is
#' \eqn{(\sum \lambda)^2 / ((\sum \lambda)^2 + \sum \theta)}, a square over itself plus
#' a sum of variances, so it cannot be negative, while a negative average inter-item
#' covariance can drive alpha below zero. An omega of exactly 1 passes validation, and
#' \code{summary(flags = TRUE)} asks you to verify it. On the raw scale, with a reported
#' standard error, it is returned as \code{es = 1} with that standard error. On the
#' Bonett scale the logarithm is undefined (\code{NA}). On the
#' Hakstian-Whalen scale it returns \code{es = 1} with \code{omega_se = NA}, visible but
#' not pooled. A reported confidence limit of 1 is kept on the raw and Hakstian-Whalen
#' scales, where it is finite. On the Bonett scale it cannot give a standard error,
#' since \eqn{\ln(1 - 1)} is infinite.
#'
#' @export es_from_omega
#'
#' @references
#' Bonett, D. G. (2002). Sample size requirements for testing and estimating coefficient alpha.
#' Journal of Educational and Behavioral Statistics, 27(4), 335-340.
#'
#' Feldt, L. S. (1965). The approximate sampling distribution of Kuder-Richardson
#' reliability coefficient twenty. Psychometrika, 30(3), 357-370.
#'
#' Flora, D. B. (2020). Your coefficient alpha is probably wrong, but which coefficient
#' omega is right? A tutorial on using R to obtain better reliability estimates. Advances
#' in Methods and Practices in Psychological Science, 3(4), 484-501.
#'
#' Kelley, K., & Pornprasertmanit, S. (2016). Confidence intervals for population
#' reliability coefficients: Evaluation of methods, recommendations, and software for
#' composite measures. Psychological Methods, 21(1), 69-92.
#'
#' Kristof, W. (1963). The statistical theory of stepped-up reliability coefficients
#' when a test has been divided into several equivalent parts. Psychometrika, 28(3),
#' 221-238.
#'
#' McDonald, R. P. (1999). Test theory: A unified treatment. Lawrence Erlbaum.
#'
#' Raykov, T. (2002). Analytic estimation of standard error and confidence interval for
#' scale reliability. Multivariate Behavioral Research, 37(1), 89-103.
#'
#' Revelle, W., & Zinbarg, R. E. (2009). Coefficients alpha, beta, omega, and the glb:
#' comments on Sijtsma. Psychometrika, 74(1), 145-154.
#'
#' Chalmers, R. P. (2018). On misconceptions and the limited usefulness of ordinal alpha.
#' Educational and Psychological Measurement, 78(6), 1056-1071.
#'
#' Green, S. B., & Yang, Y. (2009). Reliability of summed item scores using structural
#' equation modeling: An alternative to coefficient alpha. Psychometrika, 74(1), 155-167.
#'
#' Rodriguez, A., Reise, S. P., & Haviland, M. G. (2016). Evaluating bifactor models:
#' Calculating and interpreting statistical indices. Psychological Methods, 21(2), 137-150.
#'
#' Yang, Y., & Green, S. B. (2015). Evaluation of structural equation modeling estimates of
#' reliability for scales with ordered categorical items. Methodology, 11(1), 23-34.
#'
#' Zinbarg, R. E., Yovel, I., Revelle, W., & McDonald, R. P. (2006). Estimating
#' generalizability to a latent variable common to all of a scale's indicators: A
#' comparison of estimators for omega_h. Applied Psychological Measurement, 30(2), 121-144.
#'
#' @md
#'
#' @return
#' A data.frame with omega on the \code{omega_to_es} scale, its standard error and
#' confidence interval, and the inputs used.
#'
#' \tabular{ll}{
#'  \code{natural effect size measure} \tab omega\cr
#'  \tab \cr
#'  \code{converted effect size measure} \tab N/A\cr
#'  \tab \cr
#'  \code{required input data} \tab omega + (omega_se OR omega_ci_lo & omega_ci_up), or omega + n_sample + n_items under omega_se_source = "closed_form"\cr
#'  \tab \cr
#' }
#'
#' The \code{omega_se_source} column says where the standard error came from:
#' \code{"reported_se"}, \code{"reported_ci"}, \code{"closed_form"}, or \code{NA}
#' when there is none (\code{summary(flags = TRUE)} then names the row). A reported
#' confidence interval is returned at its own bounds on the analysis scale (swapped
#' on the Bonett scale), so the asymmetry of a bootstrap interval is kept.
#'
#' @examples
#' # from a reported standard error (natural scale)
#' es_from_omega(omega = 0.86, omega_se = 0.021, n_sample = 300, n_items = 12)
#'
#' # from a reported (possibly asymmetric) confidence interval
#' es_from_omega(omega = 0.86, omega_ci_lo = 0.81, omega_ci_up = 0.90,
#'               n_sample = 300, n_items = 12)
#'
#' # a bare omega: kept and visible, but with no SE it cannot be pooled
#' es_from_omega(omega = 0.86)
es_from_omega <- function(omega, omega_se, omega_ci_lo, omega_ci_up,
                          n_sample, n_items, omega_type = "total",
                          omega_estimator = "unspecified",
                          omega_to_es = "bonett",
                          omega_se_source = "reported",
                          omega_matrix = "unspecified") {

  omega_se_source <- match.arg(omega_se_source, c("reported", "closed_form"))

  len <- length(omega)
  if (missing(omega_se)) omega_se <- rep(NA_real_, len)
  if (missing(omega_ci_lo)) omega_ci_lo <- rep(NA_real_, len)
  if (missing(omega_ci_up)) omega_ci_up <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_items)) n_items <- rep(NA_real_, len)
  if (missing(omega_type)) omega_type <- rep("total", len)
  if (missing(omega_estimator)) omega_estimator <- rep("unspecified", len)
  if (missing(omega_matrix)) omega_matrix <- rep("unspecified", len)

  # Same recycling contract as es_from_cronbach_alpha(): a length-1 argument beside a
  # vector of coefficients is the natural way to write an extraction sheet, and without
  # this the row-index subsetting below would silently NA every row after the first.
  rec <- function(v, nm) {
    if (length(v) == 1) v <- rep(v, len)
    if (length(v) != len)
      stop(paste0("The length of the '", nm, "' argument is incorrectly specified."))
    v
  }
  omega_se <- rec(omega_se, "omega_se")
  omega_ci_lo <- rec(omega_ci_lo, "omega_ci_lo")
  omega_ci_up <- rec(omega_ci_up, "omega_ci_up")
  n_sample <- rec(n_sample, "n_sample")
  n_items <- rec(n_items, "n_items")
  omega_type <- rec(omega_type, "omega_type")
  omega_type[is.na(omega_type)] <- "total"
  omega_estimator <- rec(omega_estimator, "omega_estimator")
  omega_matrix <- rec(omega_matrix, "omega_matrix")

  # omega_type arrives from a data column, so it is user transcription rather than an
  # API argument, and must degrade per row: the package's rule is that one bad cell
  # cannot abort a convert_df() run (compare es_from_prop_single_group). A capitalised
  # "Total", the natural way a human extractor writes it, would otherwise throw and
  # take the whole run with it. Case is folded and the common synonyms mapped; anything
  # still unrecognised falls back to the default with a warning.
  omega_type <- .normalise_omega_type(omega_type)
  omega_estimator <- .normalise_omega_estimator(omega_estimator)
  omega_matrix <- .normalise_omega_matrix(omega_matrix)
  if (!omega_to_es %in% c("bonett", "raw", "hakstian_whalen")) {
    stop(paste0("'", omega_to_es, "' not in tolerated values for the 'omega_to_es' argument. ",
                "Possible inputs are: 'bonett', 'raw', 'hakstian_whalen'"))
  }

  # A non-positive dispersion cannot be a standard error; a transposed interval is the
  # same interval (R/internal_guards.R).
  omega_se <- .positive_or_na(omega_se)
  ci_lo <- .ci_lower(omega_ci_lo, omega_ci_up)
  ci_up <- .ci_upper(omega_ci_lo, omega_ci_up)
  # A bound outside [0, 1] is arithmetically impossible for omega (V11 refuses it in the
  # pipeline); refused here on a direct call as es_from_icc() does.
  ci_lo[!is.na(ci_lo) & (ci_lo < 0 | ci_lo > 1)] <- NA_real_
  ci_up[!is.na(ci_up) & (ci_up < 0 | ci_up > 1)] <- NA_real_

  # forward transform and its derivative-based SE map
  fwd <- function(w) {
    if (identical(omega_to_es, "bonett")) return(log(1 - w))
    if (identical(omega_to_es, "hakstian_whalen")) return(1 - (1 - w)^(1 / 3))
    w
  }
  se_map <- function(w, se) {
    if (identical(omega_to_es, "bonett")) return(se / (1 - w))
    if (identical(omega_to_es, "hakstian_whalen")) return(se / (3 * (1 - w)^(2 / 3)))
    se
  }

  # omega >= 1 (a Heywood case) has no bonett/hakstian_whalen transform; keep it on the
  # raw scale so it stays inspectable rather than vanishing.
  # Route parity with es_from_cronbach_alpha() at the boundary omega = 1: kept on raw
  # and on hakstian_whalen (1 - (1 - 1)^(1/3) = 1 is defined; metafor's AHW returns
  # yi = 1), refused on bonett (log(0)). No non-raw scale has a usable variance AT the
  # boundary -- the delta map divides by zero and the closed form collapses to 0 -- so
  # the SE is refused there, as alpha's se_defined does, and the row leaves at es = 1
  # with se = NA (AUDIT-2026-09-07 round 2: omega dropped the HW row where alpha kept it).
  transformable <- if (identical(omega_to_es, "raw")) {
    !is.na(omega)
  } else if (identical(omega_to_es, "hakstian_whalen")) {
    !is.na(omega) & omega <= 1
  } else {
    !is.na(omega) & omega < 1
  }
  se_defined <- !(!is.na(omega) & omega == 1 & !identical(omega_to_es, "raw"))

  es <- rep(NA_real_, len)
  se <- rep(NA_real_, len)
  es[transformable] <- fwd(omega[transformable])

  # 1. reported SE (natural scale) -> delta method
  from_se <- which(transformable & se_defined & !is.na(omega_se))
  if (length(from_se)) se[from_se] <- se_map(omega[from_se], omega_se[from_se])

  # 2. otherwise the reported CI, transformed at the bounds so an asymmetric bootstrap
  #    interval maps correctly (BCa is transformation-respecting).
  # At a bound of exactly 1, the raw and HW transformations are finite. Only the
  # Bonett logarithm is undefined, so a reported interval ending at 1 remains usable
  # on the other two scales. The separate point-estimate boundary rule still applies.
  ci_usable <- if (identical(omega_to_es, "bonett")) (ci_lo < 1 & ci_up < 1) else rep(TRUE, len)
  ci_usable[is.na(ci_usable)] <- FALSE
  # An interval that does not bracket its own point estimate is self-contradictory, and
  # its width is not that estimate's precision. es_from_icc() already refuses it; this
  # twin did not, so the same input produced an SE here and NA there.
  contains <- !is.na(omega) & !is.na(ci_lo) & !is.na(ci_up) &
    omega >= ci_lo & omega <= ci_up
  from_ci <- which(transformable & se_defined & is.na(se) &
                     !is.na(ci_lo) & !is.na(ci_up) & ci_usable & contains)
  if (length(from_ci)) {
    t_lo <- fwd(ci_lo[from_ci])
    t_up <- fwd(ci_up[from_ci])
    se[from_ci] <- abs(t_up - t_lo) / (2 * qnorm(0.975))
  }
  # 3. Opt-in only: the (n, k) closed form borrowed from alpha. The default "reported"
  #    leaves this route off, so a bare omega keeps se = NA and stays visible but
  #    unpooled, which is the fail-loud behaviour.
  #
  #    It is offered because every published omega reliability generalisation computes
  #    its variance this way. Villacura-Herrera et al. (2025), for instance, ran 13 of
  #    them through metafor's measure = "ABT" with omega in the alpha slot, and no
  #    primary study reports an omega SE, so without this route metaConvert cannot
  #    reproduce any of that literature.
  #
  #    It is not the default because turning it on makes rows that were previously left
  #    out of the pool enter it, which changes results rather than warnings. The
  #    simulation that justifies the route (simulations/studies/11_reliability_se.R)
  #    supports one narrow claim: the closed form is no more wrong for omega than for
  #    alpha (|delta| <= 0.03 at k >= 8, against per-coefficient levels spanning 0.47
  #    to 1.10). It does not support the broader claim that the form is safe for RG
  #    generally, since estimator mixture alone moves omega_h by up to 0.40, roughly 15
  #    of these SEs, which is V38 and V39's territory rather than a variance question.
  #
  #    The formulas are alpha's, keyed on the selected scale so the SE always matches
  #    the transform the point estimate is on.
  if (identical(omega_se_source, "closed_form")) {
    nn <- which(transformable & se_defined & is.na(se) &
                  !is.na(n_sample) & n_sample > 2 &
                  !is.na(n_items) & n_items >= 2)
    if (length(nn)) {
      w <- omega[nn]; ns <- n_sample[nn]; k <- n_items[nn]
      se[nn] <- if (identical(omega_to_es, "bonett")) {
        sqrt(2 * k / ((k - 1) * (ns - 2)))
      } else if (identical(omega_to_es, "hakstian_whalen")) {
        sqrt(18 * k * (ns - 1) * (1 - w)^(2 / 3) / ((k - 1) * (9 * ns - 11)^2))
      } else {
        (1 - w) * sqrt(2 * k / ((k - 1) * (ns - 2)))
      }
    }
  }

  se <- .positive_or_na(se)

  # Provenance of the SE; NA where none was obtained (the default "reported" path
  # with nothing reported -- Tier-1 V46 names that row).
  omega_se_source <- rep(NA_character_, len)
  omega_se_source[!is.na(se)] <- "closed_form"
  omega_se_source[from_ci] <- "reported_ci"
  omega_se_source[from_se] <- "reported_se"
  omega_se_source[is.na(se)] <- NA_character_

  # A reported interval is handed back at its own bounds (swapped on the Bonett
  # scale), not rebuilt symmetrically about the estimate -- see es_from_icc() and
  # es_from_cronbach_alpha(), same rule, same reason (COLIVE audit M3 / M7). For
  # omega this matters more than for alpha: the reported interval is typically a
  # bootstrap (BCa) one whose asymmetry is the only shape information available.
  omega_ci_lo_out <- es - qnorm(0.975) * se
  omega_ci_up_out <- es + qnorm(0.975) * se
  hand_back <- transformable & !is.na(ci_lo) & !is.na(ci_up) & ci_usable & contains &
    !is.na(se)
  if (any(hand_back)) {
    lo_t <- fwd(ci_lo[hand_back]); up_t <- fwd(ci_up[hand_back])
    omega_ci_lo_out[hand_back] <- pmin(lo_t, up_t)
    omega_ci_up_out[hand_back] <- pmax(lo_t, up_t)
  }

  data.frame(
    omega = es,
    omega_se = se,
    omega_ci_lo = omega_ci_lo_out,
    omega_ci_up = omega_ci_up_out,
    n_sample = n_sample,
    n_items = n_items,
    omega_type = omega_type,
    omega_estimator = omega_estimator,
    omega_matrix = omega_matrix,
    omega_se_source = omega_se_source,
    info_used = "omega"
  )
}

# Fold case and map the common synonyms for omega_type. Unrecognised values fall
# back to "unspecified" with a warning rather than aborting the run (see the note in
# es_from_omega()); inside convert_df() the warning is off and V61 names the cell. The
# table is a constant so that .label_unrecognised() reads the same one.
.omega_type_map <- c(
  total = "total", omegat = "total", omegatotal = "total", tot = "total",
  omegatot = "total",
  hierarchical = "hierarchical", omegah = "hierarchical", hierarchique = "hierarchical",
  hier = "hierarchical", general = "hierarchical", omegahierarchical = "hierarchical",
  generalfactor = "hierarchical", omegageneral = "hierarchical",
  asymptotic = "asymptotic", omegalim = "asymptotic", asymp = "asymptotic",
  subscale = "subscale", subscales = "subscale", sub = "subscale",
  omegasubscale = "subscale",
  # omega_HS (Rodriguez, Reise & Haviland 2016): the specific factor's share of a
  # subscale score, typically .05-.30 against ~.80 for omega_S. psych::omega() prints
  # it as "omega group". Not a synonym of "subscale" -- confusing the two is the error
  # V55 exists to catch. "omega_s" is NOT mapped: "omegas" is also a plural.
  hierarchicalsubscale = "hierarchical_subscale",
  subscalehierarchical = "hierarchical_subscale",
  omegahierarchicalsubscale = "hierarchical_subscale",
  omegahs = "hierarchical_subscale", hs = "hierarchical_subscale",
  omegagroup = "hierarchical_subscale",
  # the normaliser must be IDEMPOTENT: convert_df() normalises the stored column
  # and es_from_omega() normalises again, so every output must be a valid input
  unspecified = "unspecified", unknown = "unspecified", notreported = "unspecified",
  nr = "unspecified", none = "unspecified"
)

.normalise_omega_type <- function(x, warn = TRUE) {
  r <- .label_resolve(x, .omega_type_map)
  raw <- r$raw
  out <- r$out
  if (any(r$bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised omega_type value(s): '", paste(unique(raw[r$bad]), collapse = "', '"),
      "'. Treated as 'unspecified'. Recognised values are 'total', 'hierarchical', ",
      "'asymptotic', 'subscale', 'hierarchical_subscale' (case-insensitive; ",
      "'omega_t'/'omega_h'/'omega.lim'/'omega_hs' are also accepted)."))
  }
  # Fall back to "unspecified" rather than to "total". Mapping an unrecognised value
  # onto a real estimand is worse than leaving it unknown, because it relabels a
  # hierarchical omega as a total one and disarms V38, the flag that exists for exactly
  # that error. V38 ignores "unspecified" the same way V39 does. A cell saying the type
  # was not reported ('non precise') is "unspecified" too, without the warning.
  out[is.na(out) & !is.na(raw)] <- "unspecified"
  # An ABSENT value is not an unreadable one, and must not be collapsed into it. A blank
  # cell means the extractor accepted the documented default, which for omega_type is
  # "total" (es_from_omega() resolves NA that way before it ever gets here), whereas
  # "unspecified" means the paper said something this map could not read. Folding the
  # two together was silent and consequential: convert_df() normalises the stored column
  # before validation, so every blank became "unspecified", V38's own rescue line
  # (ot[is.na(ot)] <- "total") could never fire, and a pool of blank rows beside explicit
  # 'hierarchical' rows - the ordinary way a mixed-estimand sheet looks - was pooled with
  # no flag at all. NA is therefore returned as NA, which is also what convert_df() does
  # by hand for icc_type (and why V43 fires on the identical shape). Idempotent, as the
  # note above requires: NA in, NA out.
  out
}

# Fold case and map the common synonyms for omega_estimator. Same per-row contract as
# .normalise_omega_type(): this arrives from a data column, so an unrecognised value
# warns and falls back rather than aborting the run.
#
# The fallback is "unspecified" rather than any real estimator, deliberately: guessing
# a specific one would let the mixing flag fire on a guess.
.omega_estimator_map <- c(
  cfabifactor = "cfa_bifactor", bifactor = "cfa_bifactor", bifactorcfa = "cfa_bifactor",
  hicf = "cfa_bifactor", hierarchicalcfa = "cfa_bifactor", omegahcfa = "cfa_bifactor",
  cfafactor = "cfa_1factor", cfaonefactor = "cfa_1factor", cfa = "cfa_1factor",
  onefactor = "cfa_1factor", unidimensional = "cfa_1factor", congeneric = "cfa_1factor",
  factorcfa = "cfa_1factor", sem = "cfa_1factor",
  efaschmidleiman = "efa_schmid_leiman", schmidleiman = "efa_schmid_leiman",
  sl = "efa_schmid_leiman", efa = "efa_schmid_leiman", efasl = "efa_schmid_leiman",
  hocf = "efa_schmid_leiman", higherorder = "efa_schmid_leiman", psychomega = "efa_schmid_leiman",
  # psych::omega() defaults to an EFA with a Schmid-Leiman transformation, so the
  # package name alone determines the estimator. semTools, MBESS and lavaan do not:
  # they are CFA-based, but whether the fitted model is unidimensional or bifactor is
  # the analyst's choice, so those names fall through to "unspecified" rather than
  # guessing a level the mixing flag would then act on.
  psych = "efa_schmid_leiman",
  firstpc = "first_pc", pc = "first_pc", principalcomponent = "first_pc",
  firstprincipalcomponent = "first_pc", pca = "first_pc",
  firstpf = "first_pf", pf = "first_pf", principalfactor = "first_pf",
  firstprincipalfactor = "first_pf", paf = "first_pf",
  unspecified = "unspecified", unknown = "unspecified", notreported = "unspecified",
  nr = "unspecified", na = "unspecified", none = "unspecified"
)

.normalise_omega_estimator <- function(x, warn = TRUE) {
  r <- .label_resolve(x, .omega_estimator_map)
  raw <- r$raw
  out <- r$out
  bad <- which(r$bad)
  if (length(bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised omega_estimator value(s): '", paste(unique(raw[bad]), collapse = "', '"),
      "'. Treated as 'unspecified'. Recognised values are 'cfa_bifactor', ",
      "'cfa_1factor', 'efa_schmid_leiman', 'first_pc', 'first_pf', 'unspecified' ",
      "(case-insensitive; 'bifactor', 'schmid_leiman', 'psych_omega', 'pca' and ",
      "similar synonyms are also accepted)."))
  }
  out[is.na(out)] <- "unspecified"
  out
}

# Fold case and map the common synonyms for omega_matrix. Same per-row contract as
# .normalise_omega_estimator(), and the same fallback for the same reason: there is no
# package default, so an unreadable or blank value is "unspecified" and V54 does not
# count it as a level.
#
# Three values, because the metric is what decides poolability, not the matrix alone:
#   pearson     linear factor model of Pearson covariances/correlations -> observed
#               sum-score reliability (approximate for ordinal items);
#   polychoric  "ordinal omega": loadings from polychoric/tetrachoric correlations used
#               as if continuous -> reliability of the LATENT responses, above the
#               observed-score value (the ordinal-alpha argument, Chalmers 2018);
#   categorical Green & Yang (2009): the polychoric model carried back to the observed
#               sum-score metric -> the same target as "pearson", fitted properly.
# "wlsmv" and "mplus" are deliberately unmapped: both ordinal and categorical omega are
# computed from a WLSMV fit, so the estimator name does not identify the metric, and
# guessing would let V54 fire on a guess (the psych vs semTools rule of
# .normalise_omega_estimator()). Nor is "ml": Mplus ML with categorical indicators is
# not a Pearson model. "polychorique" / "tetrachorique" are accepted because extraction
# sheets are often written in French (as "hierarchique" is for omega_type); accents are
# folded, and a cell saying the matrix was not reported ('non precisee') is
# "unspecified" without the warning it used to raise on a direct call.
.omega_matrix_map <- c(
  pearson = "pearson", pearsoncorrelation = "pearson", pearsoncorrelations = "pearson",
  pearsoncovariance = "pearson", covariance = "pearson", cov = "pearson",
  correlation = "pearson", cor = "pearson", linear = "pearson", continuous = "pearson",
  polychoric = "polychoric", polychoriccorrelation = "polychoric",
  polychoriccorrelations = "polychoric", polychoricmatrix = "polychoric",
  tetrachoric = "polychoric", ordinal = "polychoric", ordinalomega = "polychoric",
  latentresponse = "polychoric", polychorique = "polychoric", tetrachorique = "polychoric",
  categorical = "categorical", categoricalomega = "categorical", greenyang = "categorical",
  greenandyang = "categorical", nonlinearsem = "categorical",
  unspecified = "unspecified", unknown = "unspecified", notreported = "unspecified",
  nr = "unspecified", na = "unspecified", none = "unspecified"
)

.normalise_omega_matrix <- function(x, warn = TRUE) {
  r <- .label_resolve(x, .omega_matrix_map)
  raw <- r$raw
  out <- r$out
  bad <- which(r$bad)
  if (length(bad) && isTRUE(warn)) {
    warning(paste0(
      "Unrecognised omega_matrix value(s): '", paste(unique(raw[bad]), collapse = "', '"),
      "'. Treated as 'unspecified'. Recognised values are 'pearson', 'polychoric' ",
      "(ordinal omega), 'categorical' (Green & Yang) and 'unspecified' (case-insensitive; ",
      "'ordinal', 'tetrachoric', 'green_yang' and similar synonyms are also accepted). ",
      "'WLSMV' alone does not say which: both ordinal and categorical omega come from a ",
      "WLSMV fit."))
  }
  out[is.na(out)] <- "unspecified"
  out
}
