#' Convert a McDonald's omega
#'
#' @description
#' Puts a reported omega on the analysis scale chosen by `omega_to_es`. The default Bonett
#' scale is \eqn{\ln(1 - \omega)}{ln(1 - omega)} (Bonett, 2002).
#'
#' The standard error comes from the study, as a reported standard error or confidence
#' interval. A row with neither keeps its estimate but is not pooled, unless
#' `omega_se_source = "closed_form"` (see Details).
#'
#' @param omega McDonald's omega, usually between 0 and 1
#' @param omega_se Standard error of omega, on the omega scale
#' @param omega_ci_lo,omega_ci_up Bounds of the 95% confidence interval of omega, on the
#'   omega scale
#' @param n_sample Number of participants who completed the scale. It enters the standard
#'   error only under `omega_se_source = "closed_form"`
#' @param n_items Number of items of the scale. It enters the standard error only under
#'   `omega_se_source = "closed_form"`
#' @param omega_type Type of omega reported, `"total"` (the default), `"hierarchical"`,
#'   `"asymptotic"`, `"subscale"` or `"hierarchical_subscale"`. These quantities differ
#'   and must not be pooled together (see Details)
#' @param omega_matrix Correlations the omega was computed on, `"pearson"`,
#'   `"polychoric"`, `"categorical"` or `"unspecified"` (the default). It changes no
#'   number (see Details)
#' @param omega_estimator How the study estimated omega, `"cfa_bifactor"`,
#'   `"cfa_1factor"`, `"cfa_correlated"` (correlated factors), `"cfa_higher_order"`,
#'   `"efa_schmid_leiman"`, `"first_pc"`, `"first_pf"` or `"unspecified"` (the default). It
#'   changes no number (see Details)
#' @param omega_se_source What to do when the study reports neither `omega_se` nor an
#'   interval. `"reported"` (the default) returns `omega_se = NA`, so the row keeps its
#'   estimate and is not pooled. `"closed_form"` computes the standard error from
#'   `n_sample` and `n_items` with the formula of alpha
#' @param omega_to_es Analysis scale, `"bonett"` (the default), `"raw"` or
#'   `"hakstian_whalen"`, as in [es_from_cronbach_alpha()]
#' @param ci_level Confidence level, in percent, of the interval entered when it is not a 95%
#'   one (95 by default, and where it is missing). A proportion such as 0.99 is also accepted,
#'   and a level below 50 or of 100 and above gives no standard error. The intervals returned
#'   are always 95% ones
#'
#' @details
#' ## Standard error
#' The formula that gives alpha its standard error assumes items with equal loadings, and
#' omega exists to drop that assumption. The formula therefore has no theoretical basis
#' for omega, and the recommended interval is a bootstrap interval computed from the raw
#' data (Kelley & Pornprasertmanit, 2016).
#'
#' The standard error is taken from `omega_se`, then from the confidence interval. The
#' interval is transformed bound by bound, so a bootstrap interval keeps its asymmetry.
#'
#' A row with neither keeps its estimate with `omega_se = NA`, and `summary()` does not
#' pool it. `summary(flags = TRUE)` notes the row.
#'
#' `omega_se_source = "closed_form"` uses the formula of alpha instead, as the published
#' omega reliability generalizations do. It is off by default because it brings rows with
#' no reported uncertainty into the pool.
#'
#' ## Types of omega
#' Total omega is the share of score variance due to all common factors, and hierarchical
#' omega the smaller share due to the general factor alone. On a bifactor model,
#' `"subscale"` (\eqn{\omega_S}) is the reliability of a subscale score, and
#' `"hierarchical_subscale"` (\eqn{\omega_{HS}}) the share of that score due to its
#' specific factor alone (Rodriguez, Reise & Haviland, 2016).
#'
#' \eqn{\omega_{HS}} typically lies between .05 and .30, where \eqn{\omega_S} is around
#' .80. It is an index of dimensionality, not the reliability of a score, so it does not
#' belong in a reliability generalization.
#'
#' [summary.metaConvert()] flags a `"total"` or `"subscale"` omega at or below
#' `flag_options$omega_hs_suspect_max` (.40 by default) as a possible \eqn{\omega_{HS}}
#' under the wrong label
#'
#' ## Correlations and estimator
#' `omega_matrix` records the correlations the omega was fitted to. An omega from
#' polychoric correlations, called ordinal omega, is the reliability of the latent
#' responses behind the categories, and it is higher than an omega from Pearson
#' correlations on the same data (Chalmers, 2018).
#'
#' The categorical omega of Green and Yang (2009) fits the same polychoric model but
#' returns to the observed score, so it estimates the same quantity as an omega from
#' Pearson correlations (Yang & Green, 2015). Both can come from one WLSMV fit, so
#' `"wlsmv"` is not accepted as a value.
#'
#' The estimator also moves omega. On the same data, Zinbarg et al. (2006) found that the
#' first principal component overestimated \eqn{\omega_h} by about 0.40 on average,
#' against 0.02 for a bifactor confirmatory factor analysis.
#'
#' The software used usually identifies the estimator. `psych::omega()` runs an exploratory
#' factor analysis with a Schmid-Leiman transformation (`"efa_schmid_leiman"`).
#'
#' `semTools::compRelSEM()` and `MBESS::ci.reliability()` fit a confirmatory factor
#' analysis, so code the model that the paper reports (`"cfa_1factor"`, `"cfa_correlated"`,
#' `"cfa_higher_order"` or `"cfa_bifactor"`)
#'
#' None of `omega_type`, `omega_matrix` and `omega_estimator` changes a number, and all
#' three ignore case and accept common synonyms. [summary.metaConvert()] notes a pool in
#' which two known values of one of them coexist, and `"unspecified"` does not count as a
#' value.
#'
#' ## Omega and alpha
#' Do not pool omega with alpha. Total omega is at least alpha, with equality only when
#' the loadings are equal, so their average estimates neither.
#'
#' Run two pools. When a study reports both coefficients, estimate their difference within
#' that study.
#'
#' ## Two extraction errors
#' With `std.lv = TRUE` in `lavaan`, the "Estimate" column is not standardized.
#' Recomputing omega from it with \eqn{\theta_j = 1 - \lambda_j^2} gives 0.77 for the
#' one-factor example of Flora (2020), where omega is 0.61.
#'
#' On a bifactor model, the row labelled "omega" in `semTools` for the general factor
#' (0.97 in the example of Flora) excludes the specific factors from its denominator. It
#' is neither a reliability of the total score nor \eqn{\omega_h}, so do not enter it.
#'
#' \eqn{\omega_h} is in the rows "omega2" and "omega3" (0.91 in that example)
#'
#' ## Out-of-range values
#' Omega cannot be negative, and a value of 1 or more comes from an improper solution,
#' such as a negative error variance. [convert_df()] sets an omega outside 0 to 1 to `NA`
#' unless `correct_inputs = FALSE`.
#'
#' A direct call keeps it, and above 1 the Bonett and Hakstian-Whalen scales return `NA`
#' while the raw scale returns the value. An omega of exactly 1 can be pooled only on the
#' raw scale, with a reported standard error or interval.
#'
#' @export es_from_omega
#'
#' @references
#' Bonett, D. G. (2002). Sample size requirements for testing and estimating coefficient alpha.
#' Journal of Educational and Behavioral Statistics, 27(4), 335-340.
#'
#' Flora, D. B. (2020). Your coefficient alpha is probably wrong, but which coefficient
#' omega is right? A tutorial on using R to obtain better reliability estimates. Advances
#' in Methods and Practices in Psychological Science, 3(4), 484-501.
#'
#' Kelley, K., & Pornprasertmanit, S. (2016). Confidence intervals for population
#' reliability coefficients: Evaluation of methods, recommendations, and software for
#' composite measures. Psychological Methods, 21(1), 69-92.
#'
#' McDonald, R. P. (1999). Test theory: A unified treatment. Lawrence Erlbaum.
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
#' A data frame with omega on the `omega_to_es` scale, its standard error and confidence
#' interval, and the inputs used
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
#' The column `omega_se_source` gives the source of the standard error (`"reported_se"`,
#' `"reported_ci"` or `"closed_form"`), and it is `NA` when there is none. A reported
#' interval is returned at its own bounds on the analysis scale (in reverse order on the
#' Bonett scale).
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
                          omega_matrix = "unspecified",
                          ci_level = 95) {
  # an input given as text or as a factor stops the call, inputs of length 0 give a table of
  # 0 rows (lot 4 of 2.0.2)
  if (.numeric_inputs(c("omega", "omega_se", "omega_ci_lo", "omega_ci_up", "n_sample",
                        "n_items"), environment(), "es_from_omega")) {
    return(.route_empty(sys.function(), environment()))
  }

  # the two options checked under their own names, a vector or NULL included (hX-04 of the
  # broad audit of 59f8bb0: two values stopped on an internal error of R or of match.arg())
  omega_se_source <- .validate_choice_argument(omega_se_source, "omega_se_source",
                                               c("reported", "closed_form"))
  omega_to_es <- .validate_choice_argument(omega_to_es, "omega_to_es",
                                           c("bonett", "raw", "hakstian_whalen"))

  len <- length(omega)
  if (missing(omega_se)) omega_se <- rep(NA_real_, len)
  if (missing(omega_ci_lo)) omega_ci_lo <- rep(NA_real_, len)
  if (missing(omega_ci_up)) omega_ci_up <- rep(NA_real_, len)
  if (missing(n_sample)) n_sample <- rep(NA_real_, len)
  if (missing(n_items)) n_items <- rep(NA_real_, len)
  if (missing(omega_type)) omega_type <- rep("total", len)
  if (missing(omega_estimator)) omega_estimator <- rep("unspecified", len)
  if (missing(omega_matrix)) omega_matrix <- rep("unspecified", len)
  # a size given as text or as a factor stops, naming the argument (jH-03, as in
  # es_from_cronbach_alpha())
  if (!is.numeric(n_sample) && !is.logical(n_sample)) .size_or_na(n_sample)
  if (!is.numeric(n_items) && !is.logical(n_items)) .size_or_na(n_items)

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
  ci_level <- rec(ci_level, "ci_level")
  p_ci <- .ci_p(ci_level)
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
  # omega_to_es was checked, folded, at the top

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
  # An interval of zero width gives no standard error, and must leave the place to the
  # next source rather than take it: as a zero reported SE does, as es_from_sem() and
  # V63 inside convert_df() do (D-01, audit 2026-11-02).
  ci_usable <- ci_usable & is.finite(ci_lo) & is.finite(ci_up) & ci_up > ci_lo & !is.na(p_ci)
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
    se[from_ci] <- abs(t_up - t_lo) / (2 * qnorm(p_ci[from_ci]))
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
    p_ci %in% .975 &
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
  omegaasymptotic = "asymptotic",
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
#
# Zinbarg, Yovel, Revelle & McDonald (2006, pp. 125-126) name four estimators of omega_h: HO-PF,
# an exploratory higher-order analysis with the Schmid-Leiman transformation; HO-CF, a
# confirmatory higher-order model; Hi-CF, a confirmatory hierarchical (bifactor) model; and the
# first principal component. 'HO-CF' and 'higher-order' were read as the exploratory
# Schmid-Leiman estimator and 'HO-PF' was unread (jH-04 of the audit of 2026-11-15). A
# confirmatory model with correlated factors (the model of the total-score omega of a
# multidimensional scale) and a confirmatory higher-order model have their own levels (QJ10 of
# that audit), and 'CFA' or 'SEM' alone, which do not say which model was fitted, are no longer
# read as the one-factor model: they are unread, so the row is 'unspecified' and named.
.omega_estimator_map <- c(
  cfabifactor = "cfa_bifactor", bifactor = "cfa_bifactor", bifactorcfa = "cfa_bifactor",
  hicf = "cfa_bifactor", hierarchicalcfa = "cfa_bifactor", omegahcfa = "cfa_bifactor",
  cfafactor = "cfa_1factor", cfaonefactor = "cfa_1factor",
  onefactor = "cfa_1factor", unidimensional = "cfa_1factor", congeneric = "cfa_1factor",
  factorcfa = "cfa_1factor",
  cfacorrelated = "cfa_correlated", correlatedcfa = "cfa_correlated",
  correlatedfactors = "cfa_correlated", correlatedfactor = "cfa_correlated",
  correlatedfactorscfa = "cfa_correlated", correlatedfactorcfa = "cfa_correlated",
  correlatedfactorsmodel = "cfa_correlated", obliquecfa = "cfa_correlated",
  cfahigherorder = "cfa_higher_order", higherordercfa = "cfa_higher_order",
  hocf = "cfa_higher_order", higherorder = "cfa_higher_order",
  higherorderfactor = "cfa_higher_order", higherordermodel = "cfa_higher_order",
  secondorder = "cfa_higher_order", secondordercfa = "cfa_higher_order",
  efaschmidleiman = "efa_schmid_leiman", schmidleiman = "efa_schmid_leiman",
  sl = "efa_schmid_leiman", efa = "efa_schmid_leiman", efasl = "efa_schmid_leiman",
  hopf = "efa_schmid_leiman", psychomega = "efa_schmid_leiman",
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
      "'cfa_1factor', 'cfa_correlated', 'cfa_higher_order', 'efa_schmid_leiman', 'first_pc', ",
      "'first_pf', 'unspecified' (case-insensitive; 'bifactor', 'correlated factors', ",
      "'HO-CF', 'schmid_leiman', 'psych_omega', 'pca' and similar synonyms are also accepted). ",
      "'CFA' alone does not say which model was fitted."))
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
# The plurals and the 'raw (covariances)' / 'standardized (correlations)' labels of an
# extraction sheet are read like their singulars (jH-06 and QJ9 of the audit of 2026-11-15).
.omega_matrix_map <- c(
  pearson = "pearson", pearsoncorrelation = "pearson", pearsoncorrelations = "pearson",
  pearsoncovariance = "pearson", covariance = "pearson", cov = "pearson",
  correlation = "pearson", cor = "pearson", linear = "pearson", continuous = "pearson",
  covariances = "pearson", correlations = "pearson", pearsoncovariances = "pearson",
  rawcovariances = "pearson", rawcovariance = "pearson",
  standardizedcorrelations = "pearson", standardisedcorrelations = "pearson",
  standardizedcorrelation = "pearson", standardisedcorrelation = "pearson",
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
